# Operations guide

What is running where, how a deploy happens, and the
scale that shapes how a change must be written. Live values come from `python3 manage.py vg status`; this file holds
what the command cannot know. Verified against vg-test2 on 2026-09-06.

## Deployments

| Deployment | Hostname → settings file | Notes |
|---|---|---|
| vg-test2 (test.variantgrid.com) | `variantgrid/settings/env/vgtest2.py` | The lab box this repo is usually driven from; per-host rules are the "This box" table in `AGENTS.md` |
| variantgrid.com | `variantgrid/settings/env/vgaws.py` | Public instance on AWS |
| Shariant (test / demo / prod) | `variantgrid/settings/env/shariantcommon.py` + `sharianttest.py` / `shariantdemo.py` / `shariant.py` / `shariantsecurity.py` alongside it | Australian classification sharing; the analysis, pathtests, pedigree and seqauto URL apps unregistered and selected patient, gene and variant pages superuser-only (`URLS_APP_REGISTER` / `URLS_NAME_REGISTER` deny-lists in `shariantcommon.py`, so a new URL is live there unless listed); `VARIANT_GENE_LEVEL_ENABLED = False` (germline small variants only). Labs curate on their own systems (e.g. SA Pathology's VariantGrid) and send classifications in through the API, so Shariant is almost all published records from other labs: manual testing there covers API import, cross-lab viewing, discordance/overlaps and the exports labs download, not local curation |
| SA Pathology | private repo `variantgrid_sapath` (settings and site-specific apps live there) | Largest production data; clinical use |
| runx1db | `variantgrid/settings/env/runx1db2.py` | Gene-specific public database |
| CI | `variantgrid/settings/env/github_actions.py` with `config/ci/settings_config.json` | Also the canonical module for `vg map` |

Settings resolve by hostname: `variantgrid/settings/__init__.py` lowercases the short hostname, strips `-`, and imports
`env_developers/<name>.py` if it exists, else `env/<name>.py`. Each env file star-imports the components (`default_settings`,
`celery_settings`, `annotation_settings`, `seqauto_settings`, `https_settings`) then overrides. `python3 manage.py vg settings NAME`
shows the resolved value and every file that assigned it; `vg settings --diff` lists what this box's env file changes; a plain
script must set `DJANGO_SETTINGS_MODULE` itself (`variantgrid.settings.env.vgtest2`).

An optional app is turned on by the env file, which runs after `default_settings` has built `INSTALLED_APPS`, `MIDDLEWARE`
and `AUTHENTICATION_BACKENDS` and adds to them: Keycloak/OIDC in `variantgrid/settings/env/shariantcommon.py`, social login
in `variantgrid/settings/env/vgaws.py`. That keeps which deployment runs what in git, and its tables arrive with the
upgrade's `migrate`. A new optional app follows it rather than a switch in `settings_config.json`; maps
(`INSTALLED_APPS.maps` → `USE_MAPS`) is the one switched there.

Secrets (database, broker, API tokens) come from `/etc/variantgrid/settings_config.json` via
`variantgrid/settings/components/secret_settings.py:get_secret`, path overridable with `SETTINGS_CONFIG`;
`config/settings_config.json` is the template and `config/ci/settings_config.json` the CI copy.

## Services, queues, logs

systemd units, all restarted by `scripts/restart_services.sh` (`stop_services.sh` / `start_services.sh` likewise):
`gunicorn` (:8000, behind nginx/https on deployments), `celeryd_beat`, and one `celeryd_<queue>` per queue in
`variantgrid/settings/components/celery_settings.py:CELERY_TASK_QUEUES`:

| Queue | Purpose |
|---|---|
| `db_workers` (default) | database-only tasks; could run on another machine |
| `web_workers` | tasks that need the web server filesystem (uploads, images, reports) |
| `analysis_workers` | node updates and analysis runs |
| `annotation_workers` | VEP dumps / runs / uploads |
| `variant_id_single_worker` | one process: inserts new Loci/Variants so there is exactly one row per coordinate |
| `scheduling_single_worker` | one process: schedulers that must not race (annotation, node tasks) |
| `heavy_workers` | two processes: memory-hungry subprocesses (somalier, AnnotSV via `ANNOTATION_ANNOTSV_WORKER_QUEUE`), so a burst of imports or large-CNV ranges can't OOM the box. Needed wherever either is enabled, on the machine that has AnnotSV installed |

Memory: `db_workers`, `web_workers` and `analysis_workers` default to one process per CPU (~200 MB each idle), which a
many-core box with little RAM can't afford - pass `--concurrency` in its `config/celery/*.env`. Install the redis drop-in
(`config/systemd/redis-server.service.d/variantgrid.conf`) and some swap: without them a sequencing run's imports can
OOM-kill Redis, failing every in-flight task with `BusyLoadingError` (#2187). `deployment_check` warns about both
(`variantgrid/deployment_validation/memory_check.py`). The gunicorn unit (`config/systemd/gunicorn.service`) caps itself at a percentage of the box's
RAM with `OOMPolicy=continue`: a request that materialises a whole table (an unstreamed admin export was the case) gets its
one worker OOM-killed and respawned rather than swapping the box out; Postgres cannot bound a result set, and
`statement_timeout` never fires because the query itself is quick. `deployment_check` warns while the installed unit lacks it.
The units are one file per service for every install location: `/etc/variantgrid/variantgrid.env` sets `VG_INSTALL_DIR` and each
unit's own `.env` is relative to it (`config/systemd/README.txt`). `variantgrid/deployment_validation/systemd_check.py` makes
`deployment_check` invalid when an installed unit reads an env file that is missing or `VG_INSTALL_DIR` is another checkout, since
the restart after the upgrade would fail; the manual step that installs them registers only on such a box.

A task with no `queue=` or `CELERY_TASK_ROUTES` entry runs on the default queue, db_workers, which suits most tasks.
Route one elsewhere when it needs a particular worker, with `@celery.shared_task(queue=...)` or an entry in
`CELERY_TASK_ROUTES`; `claude/maps/tasks.md` lists every task with its queue and enqueuers. The broker is RabbitMQ (`CELERY.broker_url` secret), the result backend and cache Redis.
`vg status` shows per-queue depth and consumer count from a passive declare. A worker takes several seconds after a restart
to load Django and register, so a queue whose unit is active but has no consumer is re-read for up to 30 s; one still at
`0c NO CONSUMER` after that is a real fault - `celery -A variantgrid inspect active_queues` shows what each worker consumes.

Logs: `/var/log/variantgrid/` (`gunicorn.log`, `celery*.log`, `celeryd_beat.log`). Application events are also rows in
`eventlog/models.py:Event` (severity, app, name, details) - `vg status` lists the last ten ERRORs; `ViewEvent` records page views
(the `claude_agent` user's included). `ApiRequestLog` keeps one row per call (body, status, duration) to the endpoints in
`INTEGRATION_API_TRACKING`, with the API token used, kept forever unless `API_REQUEST_LOG_DAYS` is set (which also prunes
`ApiTokenUse`); admins read it at Settings → API Log.
Uncaught exceptions go to Rollbar when `ROLLBAR.access_token` is configured, and Slack notifications through `eventlog/notifications.py:AdminNotificationBuilder` when `SLACK.enabled`.

## Deploy and upgrade

`scripts/upgrade.sh <target>` on a deployment: `install_requirements.sh` (uv-managed `.venv` from `requirements.txt`, not the
dev tools in `requirements-dev.txt`; needs uv 0.9.25+ for `uv.toml`), then it execs `manage.py upgrade`
(`manual/upgrader.py:Upgrader`), which runs everything in one process. Its standard steps (`manual/upgrader.py:Upgrader.standard_steps`)
are git pull (re-execing on new code), `migrate`, `collectstatic_js_reverse`, `collectstatic_clean_compressor --clear`, `deployment_check`
and `deployed` (records the deploy in Rollbar). `deployment_check` (`variantopedia/management/commands/deployment_check.py`)
verifies the box against the settings - annotation files, VEP and tool versions, celery routes, memory - and reruns the Django
system checks on the settings themselves (`snpdb/checks.py`: a feature on without what it needs, OIDC against local account
management, thresholds out of order, dotted paths and URL names that don't resolve) plus the rows settings name
(`variantgrid/deployment_validation/settings_check.py`). An Error from either stops `--quick`; a check a deployment trips on
purpose is listed in its env file's `SILENCED_SYSTEM_CHECKS`. It also surfaces the deploy-time steps migrations registered with
`manual/operations/manual_operations.py:ManualOperation` (`manual/__manual_readme.md`).
`manage` steps auto-run once their `requires` gates (`manual/gates.py`) clear and the command still exists; `other` steps are
printed for a human. Completion is a `ManualMigrationAttempt`. `scripts/deployed.sh` records the deploy in Rollbar and runs
`manage.py deployed`. `scripts/restart_services.sh` finishes it.

A `git pull` is only the first of those steps. The one most often missed is collectstatic: once a pull adds or renames a
static file, every page that links it fails with `Missing staticfiles manifest entry` until collectstatic runs (see
Static files below). So when an agent is asked to pull or upgrade a box, it runs the whole thing without the menu:

```bash
source .venv/bin/activate && scripts/upgrade.sh --quick < /dev/null   # exit 0 = all steps passed
```

Then it restarts the services and checks the box, even when the pull brought no code (a plan or doc only): `collectstatic_clean_compressor --clear` deletes the collected files and writes them again, and a hashed name can change, while running gunicorn keeps the manifest it loaded at start. Skipping the restart leaves pages linking a file that is gone, and Rollbar fills with `UncompressableFileError: 'css/global.<hash>.css' could not be found in the COMPRESS_ROOT` until it happens. On vg-test2 that is one `sudo -n systemctl restart <unit>` per unit, for
gunicorn and each celeryd_* unit: sudoers allows exactly those commands, not `restart_services.sh` and not several units in
one call. After that it runs `vg status` (all services active, 0 manual tasks outstanding) and
`vg page /variantopedia/dashboard`. If `--quick` stops at the menu ("No input available for the menu" under `< /dev/null`, exit 1), a step failed or manual steps are outstanding: `--auto-manage`
runs the unblocked `manage` ones (carrying on past a failure, exit 1 if any failed), and anything else goes back to the user.

### Python packages <a id="python-packages"></a>

This project uses **uv**: the `.venv` is uv-created and `requirements.txt` is compiled from `requirements.in`.
Deployments install `requirements.txt` only; dev tools (ruff, mypy, pylint, the stubs) are in `requirements-dev.in`,
compiled against the production pins, and CI and developers install both (`scripts/install_requirements.sh --dev`).
After editing either `.in` file:

```bash
uv pip compile requirements.in --generate-hashes -o requirements.txt --python-version 3.12
uv pip compile requirements-dev.in --generate-hashes -o requirements-dev.txt --python-version 3.12
scripts/install_requirements.sh --dev
```

Not `uv pip sync`, which uninstalls anything unlisted - the sibling `sapath` app's `django_auth_ldap` included. uv checks
every hash on install. `uv.toml` holds a 7-day cooldown (`exclude-newer`): uv never picks or installs a release less
than a week old, except packages we publish (cdot), listed in `exclude-newer-package`; a security fix let in early
gets its own dated entry there, removed once the week has passed (`claude/runbooks/upstream_watch.md`).

Admitting a release early is a judgement call, so weigh it rather than bypassing the cooldown by default:
- Only when we are exposed: our code reaches the vulnerable path with user-controlled input. A transitive package, or
  a code path nothing calls (soupsieve's selector API, say), waits out the week.
- Shortens the wait: a very widely downloaded package (more eyes, so bad releases are pulled within hours), a patch
  release from its usual maintainers, a release already out for 48 hours.
- Lengthens it: few downloads or a new maintainer, a release that adds install scripts or new dependencies. Dev-only is
  not safer: dev tools run on developer boxes and in CI, where the credentials are.
- npm has no rolling window here: resolve with `npm install --before=<date a week ago>`.
- The commit message says why a release was let in early.

Releases are git tags `vg<major>.<minor>` (`vg3.0`, and `vg4.0` once cut). `VARIANTGRID_VERSION` is `git describe` against the
latest tag for `VARIANTGRID_MAJOR_VERSION` (`vg4.0-12-gc174556`, or `vg4-gc174556` before that major has a tag), read
once per process from the checkout and reported by the API docs and `variantgrid/views_rest.py:CapabilitiesView`. Cutting a
new major means bumping that setting in the same commit as the tag.

Pushed migrations stay as they are unless the user says an edit is safe (`AGENTS.md`); a data fix that must run on every deployment is a `ManualOperation` in a
migration, not a note in a PR.

Every app's migrations start from fresh initials plus a `seed_data` migration (the rows a fresh database starts with),
with no `replaces`, so a database from before the squash first upgrades through the dead-end branch
`migration_checkpoint`: its last migration (`manual 0009_migration_checkpoint`) depends on every app's final old
migration and refuses while manual tasks are outstanding, since their one-off commands are gone here. Back on this
branch, `manual/squashed_history.py` refuses an old history - `migrate` (`pre_migrate`), the database system check
(`deployment_check` runs it), and gunicorn and celery workers, which won't start - until the
one-off `manage.py reset_squashed_migration_history`, run by hand before `scripts/upgrade.sh`, swaps the old
django_migrations rows for the new initials.
What the squash removed - the old migrations with their data fixes and SQL, the `ManualOperation`s they registered and
the one-off commands those ran - is kept at the protected tag `pre_squash_checkpoint`. A breakage that could be a seed
row, index or data fix some deployment missed starts from #736 and `manual/__manual_readme.md#the-migration-squash`.
A seed migration is `initial = True` so that reset records it; nothing added after the squash may be. Annotation upgrades (new VEP, new columns) are their own procedure: a new
`VariantAnnotationVersion` per build via `create_new_variant_annotation_version`, then re-annotation of every variant in
`AnnotationRun` batches - hours on the big deployments.

Caches: `CACHE_VERSION` in `default_settings.py` is the Redis key version - bump it after a change that makes cached values
wrong. Process-level caches (`library/cache.py:timed_cache`, the caching model managers) only clear on restart.

Postgres statistics: after a crash or an immediate shutdown (not a clean stop or reboot) Postgres 16 discards the
cumulative stats counters, and autovacuum decides when to re-analyze from those counters. Rows written before the reset
are then invisible to it, so a table bulk-loaded shortly before keeps its old column statistics until another 10% of it
changes, and the planner misjudges it. The sign is every `stats_reset` in `pg_stat_bgwriter` / `pg_stat_io` at one moment
with `pg_stat_database.stats_reset` empty. Run a database-wide `ANALYZE` after such a restart (a plain `ANALYZE;` takes
about 25 minutes on vg-test2, most of it on the partitioned annotation tables).

Static files: `manage.py collectstatic` writes `variantgrid/sitestatic/`. Storage is `ManifestStaticFilesStorage`, so
`{% static %}` links the content-hashed names collectstatic records in its manifest, and a changed file gets a new URL - Cloudflare caches
`/static/` for 4 hours, and a shift+reload doesn't get past it. With `DEBUG=False` a deployment that hasn't run collectstatic
since a file was added 500s on any page linking it (`Missing staticfiles manifest entry`); `DEBUG=True` links the
unhashed name. Under `manage.py test` (`UNIT_TEST`) the settings pick plain `StaticFilesStorage`, so tests need no
collectstatic. The storage is set in `STORAGES["staticfiles"]`; Django 6 ignores `STATICFILES_STORAGE`. django-compressor bundles the `{% compress %}` blocks into `sitestatic/static/CACHE/`
and caches the rendered tag in Redis for 30 days under a key hashed from the source files' mtimes. With `DEBUG=True` those
are the finders' source files, so `collectstatic --clear` leaves every page linking a deleted bundle (symptom: unstyled
pages, an SVG icon filling its cell); deployments read the freshly collected copies and rebuild on their own. The migrator
runs `manage.py collectstatic_clean_compressor --clear`, collectstatic plus a clear of just the compressor's keys - use it
instead of plain collectstatic on a dev box.

## Data roots

| Setting | vg-test2 | Holds |
|---|---|---|
| `PRIVATE_DATA_ROOT` | `/opt/variantgrid/data` | uploads (`UPLOAD_DIR`), per-deployment private files; gitignored |
| `ANNOTATION_BASE_DIR` | `/data/annotation` | VEP code + caches (`ANNOTATION_VEP_BASE_DIR`), fastas, chain files, scratch, somalier |
| `MEDIA_ROOT` | `/opt/variantgrid/media_root` | generated media, served by nginx with no login check: only files behind a `SECRET_KEY`-salted name (graph PNGs, pedigree charts) belong here, which keeps that load off gunicorn; anything that needs a permission check goes in `UPLOAD_DIR` and is served by a view |
| partition dumps | `/data/database/partition_dumps/<db>/` | pg_dump archives written before a partition is dropped (#1537) |

`vg status` reports free space on each. The root filesystem on vg-test2 is small (about 30 GB) and usually above 85 %;
large scratch output belongs under `/data`.

AnnotSV (`ANNOTATION_ANNOTSV_BIN`) is built from a tag on our fork, `v<upstream version>-vg<N>` on davmlaw/AnnotSV,
rather than an upstream release: stock AnnotSV holds whole regulatory element intersects, and every split line until
the output is written, in memory, so a range with many SVs over 10 Mb is killed for memory on every retry; and it never
applies ACMG criteria 4O/2C/2F from partially overlapping benign SVs (#2841). The fork's output differs from upstream's,
so it reports its own `-version` (`<upstream>-vg<N>`), and installing it is a new pipeline version to register and
promote, which re-runs AnnotSV on every range (`annotation/pipelines/base.py:AnnotationPipelineRunner.check_tool_version`
refuses runs until then). `manage.py deployment_check` prints the install for the installed version
(`annotation/annotsv_annotation.py:get_annotsv_fork_install_instructions`): as the owner of the AnnotSV install, which is
often not the VariantGrid user, back up the code, clone the tag into a temporary directory and
`make PREFIX=<install> install` from it. `make install` replaces only the code - the annotations bundle stays - and
leaves no link to the clone. It also re-clones `share/python3/variantconvert` and prints "variantconvert not installed"
(pip refusing the system Python) and "Annotations need to be installed": harmless, as VariantGrid reads the TSV. A
deployment on a version the fork has no tag for moves to the latest tag and registers it as a new pipeline version.

AnnotSV runs go to the `heavy_workers` queue (`ANNOTATION_ANNOTSV_WORKER_QUEUE`), whose `--concurrency` caps how many
run at once; the dispatcher gives that queue its own budget (`annotation/tasks/annotation_scheduler_task.py:_dispatch_sweep`).
Run `celeryd_heavy_workers` on the machine with AnnotSV installed, or no AnnotSV run is dispatched.

`manage.py deployment_check` warns while the installed AnnotSV is not the current fork or nothing consumes its queue,
and manual migration steps ask existing deployments to switch. `claude/runbooks/upstream_watch.md` says when the fork
can go.

Installing an AnnotSV annotations bundle (`ANNOTATION_ANNOTSV_ANNOTATIONS_DIR`) ends with sorting its regulatory
element files, or every AnnotSV run on GRCh38 and T2T takes 1.4 GB more: `manage.py deployment_check` warns with
the shell to run, as the files' owner on the machine that holds them (the directory is read-only to VariantGrid on
some deployments). `annotation/annotsv_annotation.py:get_annotsv_unsorted_regulatory_element_files` has the why;
`claude/runbooks/upstream_watch.md` says when the step can go.

## Scale <a id="scale"></a>

The numbers that decide whether a design works. vg-test2 today (from `vg status`): snpdb 175 GB, 16.7 M variants, 15.8 M
loci, 53 k alleles, 211 samples, 726 classifications, 46 analyses, 200 k variant tags. Production deployments are larger;
SA Pathology holds on the order of 400,000 `VariantTag` rows (a known artefact is re-tagged in every analysis it appears in)
and many more variants and samples.

- **Whole-database operations are batched by default.** An unbatched liftover run holds every Allele, VariantCoordinate and
  AlleleLiftover in memory and takes the machine down. Page the queryset by pk range (not `.iterator()`, which holds a cursor
  open for hours), size the batch from a settings constant, and fan batches out as separate celery tasks so they run in
  parallel and one failure only loses its own batch: `snpdb/liftover.py:create_liftover_pipelines` and
  `snpdb/tasks/liftover_tasks.py:liftover_allele_batch` (`settings.LIFTOVER_BATCH_SIZE`) are the pattern. Two reasons, both
  weighed by the owner: cap resource usage, and limit how much one error destroys.
- **VEP parallelism is the worker pool, not `--fork`.** The dispatcher fills every `annotation_workers` slot while
  there is a backlog, so `--concurrency` × `ANNOTATION_VEP_FORK` CPU-bound VEPs run at once: keep that at or under the
  box's cores (`deployment_check` warns) and raise `--concurrency` in `config/celery/celeryd_annotation_workers.env`
  (~0.4 GB a standard run) before forking, which re-forks per buffer and costs ~30% more CPU per variant - the
  reasoning is on the setting in `variantgrid/settings/components/annotation_settings.py` (#2477). The annotation runs
  grid's Variants/s column is where a new plugin's cost shows up.
- **Aggregate in SQL, not Python.** Grouping, deduplicating or merging tags, genotypes or annotations belongs in
  `annotate()` / `Count` / `Min` + `update()` / `delete()` on a queryset. Streaming rows into a `set`, `dict` or `Counter` is a
  design error at these sizes, in management commands as much as in views.
- **Restrict variants to a build with an IN list on contig ids** (`Variant.get_contigs_q`); joining through GenomeBuildContig
  wrecks the planner's row estimate (#1720). To probe a pk range for any build variant, use `order_by("pk")` + `first()`,
  not `.exists()`: with a bare LIMIT 1 the planner drives from the locus contig index and walks every locus of the build
  (5 s on 7.8 M loci here) when the range holds none, where the pk-ordered probe only reads the range
  (`annotation/annotation_versions.py:get_range_lock_gaps_with_variants`, #1044).
- **Partitioned tables** - one child table per collection or version, dropped rather than deleted from:
  `CohortGenotypeCollection`, `VariantCollection`, `VariantZygosityCountCollection`
  (`library/django_utils/django_partition.py:RelatedModelsPartitionModel`) and every `SubVersionPartition` annotation table
  (`annotation_variantannotation` per VariantAnnotationVersion). Before a drop, the archive pipeline writes a pg_dump -
  restore per `claude/runbooks/restore_partition_archive.md`. Bracket any query against a partition with `temporary_db_table`.
- **Long requests** go through `library/django_utils/major_operation.py:major_operation` (per-user concurrency cap, lower
  `statement_timeout`); grids inherit `MajorOperationViewMixin`. Postgres JIT is off for every
  connection (`-c jit=off` in `DATABASES`, #3111): grid queries take seconds to compile and milliseconds to run.
  `manage.py dbshell` (psql) ignores it, so `SET jit=off` there before timing a query.
- **`EXPLAIN` on real data is what this box uniquely offers**: `manage.py profile_analysis_nodes --analysis <id> --rerun --explain`
  for analysis nodes; for anything else, `queryset.explain()` in `manage.py shell` inside a read-only transaction.

## Rate limits <a id="rate-limits"></a>

Requests without a login are limited in two places (#3041); a logged-in user and an authenticated API client never are.

- **DRF**: `REST_FRAMEWORK`'s `DEFAULT_THROTTLE_CLASSES` is `snpdb/api_throttle.py:ClientAddressAnonRateThrottle`, at
  `DEFAULT_THROTTLE_RATES['anon']` (60/minute) per client address, counted in the default (Redis) cache. Only requests DRF
  could not authenticate count: the public endpoints (Beacon, MME, capabilities, evidence keys). A token, session or
  Keycloak caller is authenticated first and skipped, so Shariant's lab upload and sync tools are unaffected; MME peers
  authenticate by their own header, not DRF, so they count as anonymous. The address is the one axes uses
  (`AXES_IPWARE_META_PRECEDENCE_ORDER`, nginx's `X-Real-IP`): DRF's own `REMOTE_ADDR` is the proxy's behind nginx, which
  would put every anonymous caller in one bucket. The suite runs unlimited (`None`), as it runs without axes.
  A throttled API call gets DRF's JSON 429 with `Retry-After`.
- **nginx**: `config/nginx.conf` is the reference. `limit_req` keys requests without Django's `sessionid` cookie by
  address in `anon_requests` (1 r/s, burst 30, enough for a page and its ajax calls) and those with one in
  `session_requests` (20 r/s, burst 100), so a made-up cookie buys a higher limit, not none. A refused page answers 429
  with `variantgrid/static_files/default_static/error_pages/429.html`, which offers sign-in. The rates, bursts and zone
  sizes are per-deployment numbers in that file, not settings. `proxy_cache public_pages` stores only cookieless GETs
  whose response sends `Cache-Control: max-age` (or `Expires`) and no `Set-Cookie`, so Django opts a page in: the public
  gene, variant and allele pages and the gene page's variants table do, through `library/django_utils/shared_page_cache.py:visitor_page_cache`.

## Testing pipeline

CI (`.github/workflows/django-tests.yml`) runs the suite with `--parallel 4 --keepdb` against Postgres 16 and Redis
service containers under `variantgrid/settings/env/github_actions.py` (no RabbitMQ: the broker is `memory://` under
tests), skipping pushes that only touch `*.md` or `claude/**`. The migrated test database is restored from an Actions cache keyed on the migrations, the `fake_data.py` seed, the test runner and the requirements; a run that changes one of those restores the newest older dump and migrates forward from it, so only the new migrations are paid for (a full rebuild is ~3 min, almost all of it Django's migration planning rather than SQL);
`.github/workflows/agent-maps.yml` generates the maps and runs `vg docs check` on every push without a database, reporting dead citations as a warning rather than failing the build. Browser regression tests live in
the private [variantgrid_autotests](https://github.com/SACGF/variantgrid_autotests) repo (Selenium, run with
`run_tests.py <instance.ini> [test | +keyword | -keyword]` against a deployed instance) - the after-deploy net, not the edit
loop. GitHub issues are closed by a human after that pipeline, never by a commit keyword.

## Authentication surface

Django's `LoginRequiredMiddleware` requires login on every view not marked `login_not_required`, redirecting to the view's
`login_url` or else `LOGIN_URL` (OIDC on Shariant). DRF marks every `APIView` and `ViewSet` `login_not_required`, so REST
endpoints skip it and DRF's `IsAuthenticated` default answers 401/403 instead - a DRF view with empty `permission_classes`
(`beacon/views_rest.py`, `mme/views_rest.py`) is public. Third-party URLconfs that must work before login (registration, OIDC)
are mounted with `library/django_utils/view_utils.py:login_not_required_include` in `variantgrid/urls.py`. Admin views name
the admin login as their `login_url`, and Django marks it `login_not_required`, so `variantgrid/urls.py` wraps
`admin.site.login` in `login_required` to keep the admin password form behind the site login. The URL path exempts nothing.
`variantgrid/views_rest.py:CapabilitiesView` (`/api/v1/capabilities`) tells a client which calls this server accepts, as VG3 and
VG4 run side by side. It is public so a client can probe before it has credentials; an anonymous caller gets no `git_hash`
and only the release tag as `version` (`vg4.0`, not `vg4.0-12-gc174556`). `API_FEATURES` is the client contract: add a name in the same change as a client-visible feature, and keep
names once added. `upload_file_types` is derived from the import task factories, so it needs no upkeep. A server too old to have
the endpoint answers 404, or on VG3 (which only exempts `^/api/v1/capabilities$`, not `^/api/.*`) a redirect to login. The
client (variantgrid_api) doesn't follow redirects and reads either as "legacy server".

`library/tests/test_anonymous_urls.py` requests every URL pattern without a login and pins the set that answers, with
`PUBLIC_PAGES` off and on (#3039): a new `login_not_required` view, a DRF view that lets an anonymous GET through
(`AllowAny`, `IsAuthenticatedOrReadOnly`) or a `public_page` / `public_fragment` view fails it until listed there. A DRF view's anonymous
GET reads `filter_for_user(AnonymousUser)`, which is whatever is shared with the `public` group.

The public gene, variant and allele pages (#1360) are the logged-in pages' own templates with `visitor` in the context,
which leaves out what is personal, writes, calls another server or has a licence against it. Their grids are separate
endpoints (`public_fragment`) with fixed columns and no search or filters. A visitor's page is cached for an hour in
Redis, and up to another in nginx, so a sample made private can stay in a page's public sample count for up to two
hours; the classification grid isn't cached. `manage.py bump_shared_page_cache` drops the Redis copy.
A visitor's search (#3044) is the logged-in one with only the receivers registered `public=True`
(`snpdb/search.py:search_receiver`), so a new receiver is private until it says otherwise. A public one finds only what
opens without a login, and checks `search_input.is_visitor` before anything that writes or asks another server: a
visitor isn't offered a variant to create, and an rsID or ClinGen allele we haven't looked up asks them to sign in. A
transcript sequence is never fetched for them either (`library/request_context.py:is_visitor_request`), so an HGVS on a
version without one resolves on another version or not at all. OMIM names are left out of results and term pages
(`ontology/models/models_ontology.py:OntologyTerm`), as are PanelApp's relations, and
`/` is a landing page (`variantgrid/views.py:_landing_page`) rather than the redirect to sign in.

Crawlers on a deployment with public pages are kept to the public pages hot set (#3040,
`variantopedia/public_hot_set.py`): `robots.txt` (`variantopedia/views_robots.py`) disallows everything but the login,
landing and tool pages and the hot set's gene and variant pages, each by exact match, and `sitemap.xml` lists them.
It disallows `/*` as well as `/`, as Cloudflare's managed `robots.txt` puts an `Allow: /` in front of ours that would
otherwise win. Unless `PUBLIC_PAGES_ALLOW_CRAWLERS` is on (variantgrid.com only) nothing is allowed, there is no sitemap, and a crawler that
names itself in its user agent gets a 403 for every public page.
The pages are listed at their citable URLs, `/genes/view_gene_symbol/<symbol>` and `/variant/<build>/<HGVS>` (#3045,
`variantopedia/citable_urls.py`), which every other URL of the same page names as canonical. `/variant/...` answers 404
where the variant page isn't public.
Every other gene or variant public page is sent with `X-Robots-Tag: noindex, nofollow`, one in the set with `nofollow`
(`variantopedia/middleware.py:PublicHotSetRobotsMiddleware`). Without public pages `robots.txt` is the static file and
`sitemap.xml` is a 404. Both come from Django, so a deployment's nginx must not alias `/robots.txt` to the static file
(`config/nginx.conf`). The set is re-chosen when a new ClinVar version has been counted per gene, or now with `manage.py update_public_hot_set`
after turning a gene or variant page on.

API clients authenticate with an `Authorization: Token <key>` header (`REST_FRAMEWORK`'s `DEFAULT_AUTHENTICATION_CLASSES`).
Every key is a `snpdb/models/models_api_token.py:ApiToken` (django-rest-knox: several per user, each with an expiry,
only a digest stored), authenticated by `snpdb/api_token_authentication.py:ApiTokenAuthentication`, which records each token's
use once an hour (`ApiTokenUse`) on every endpoint. New keys start `vg_`; the unprefixed 40-hex keys named "Legacy token" never
expire and were imported from `rest_framework.authtoken` by `snpdb/migrations/0016_api_token.py`, which knox authenticates the
same way since it looks a key up by its first characters and digest, not its prefix. Users manage their own at Settings → API Tokens when `API_TOKEN_SELF_SERVICE_ENABLED`; admins see and revoke
every user's at Settings → All API Tokens and issue one with `manage.py drf_user_api_token`. Shariant's `REST_FRAMEWORK` has
neither token class - its API authenticates through Keycloak - so the setting is off there. Brute force isn't throttled
(`axes` covers only password logins), which is acceptable for 256-bit random keys.

Sign in with Google / GitHub (#3034) is django-allauth's social accounts, `variantgrid/social_login/`, next to the
username/password login. A deployment's env file turns it on (`variantgrid/settings/env/vgaws.py`) by setting
`USE_SOCIAL_LOGIN` and adding the allauth apps, middleware and backend, the four lines in the docstring of
`variantgrid/settings/components/social_login_settings.py`; the upgrade's `migrate` then creates its tables, and with
it off none of allauth is loaded.
A provider is offered once its OAuth client is in `settings_config.json`, `"SOCIAL_LOGIN": {"google": {"client_id": ..., "secret": ...},
"github": {...}}`, registered at the provider with the callback `https://<host>/accounts/social/<provider>/login/callback/`
(a client per deployment). Only a provider with a client has its allauth app installed, so the others' urls 404
rather than fail without a client. A first login creates a normal user (so `snpdb/signals/signal_handlers.py:user_post_save_handler`
gives it its groups and private lab), but only on an email the provider has verified and no account already has: a
matching local account is never linked, because local registration doesn't verify emails, and its owner connects the
provider from Settings → Sign-in accounts instead (`variantgrid/social_login/adapters.py:SocialAccountAdapter`). Not for
OIDC deployments (`snpdb/checks.py:check_social_login`).

Privilege has two levels: a user and a superuser. `is_staff` is not a supported tier: the OIDC backend sets it from the same
flag as `is_superuser` (`oidc_auth/backend.py`), no deployment grants one without the other, and a new permission check uses
`is_superuser`. The handful of `is_staff` checks that exist (`library/django_utils/__init__.py:staff_only` on the seqauto admin
pages, ClinVar VCF import, sequencing run edits) are therefore superuser checks in practice, and a Django admin action without
`allowed_permissions` is reachable by every admin user, which today means every superuser.
