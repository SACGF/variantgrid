# library — agent notes
Owns: model-free plumbing — Guardian permissions, error reporting, previews, health checks, caching
managers, partitioning, grid filter rules/CSV export, test base classes, `library/utils/` (re-exported as `library.utils`).
Start with: `guardian_utils.py` (DjangoPermission, group getters, assign_permission_to_user_and_groups) ·
`django_utils/guardian_permissions_mixin.py` (GuardianPermissionsMixin) · `log_utils.py` (report_exc_info,
report_message) · `preview_request.py` (PreviewModelMixin, PreviewData, the preview signals) ·
`django_utils/unittest_utils.py` (URLTestCase, query profiling) · `django_utils/django_object_managers.py`
Patterns here:
- `library` sits below the apps (Imports, below). Code that needs an app's models belongs in that app
  (`snpdb/vcf_utils.py`, `snpdb/keycloak.py`, `snpdb/views/datatable_dataframe.py` are examples); the contract's
  `ignored_imports` lists the remaining exceptions, and an entry nothing matches fails the check, so delete it when you
  remove the import.
- Timestamped models inherit `model_utils.models.TimeStampedModel` (pylint bans the `django_extensions` one). Its
  `save()` adds `modified` to any `update_fields`, so a write that must leave `modified` alone (an internal fix, an
  import run with no data change) goes through `QuerySet.update()` / `bulk_update()` - `modified` drives exports and
  dashboards. Inside a tracked API call, record that row with `ChangeCollector.record`
  (`library/django_utils/change_tracking.py`).
- Give a new user-owned model permissions by inheriting
  `library/django_utils/guardian_permissions_mixin.py:GuardianPermissionsAutoInitialSaveMixin` before `models.Model`;
  it needs a `user` field and calls `library/guardian_utils.py:assign_permission_to_user_and_groups` on first save,
  which reads the user's initial read/write groups from `UserSettings`.
- A model given its owner and permissions after it has rows: the migration that adds them registers
  `manage.py assign_owner_permissions <app_label.ModelName>` as a ManualOperation
  (`snpdb/management/commands/assign_owner_permissions.py`, example
  `genes/migrations/0009_canonical_transcript_collection_owner_permissions.py`), which grants each existing
  record what the mixin grants a new one.
- Check access through `library/django_utils/guardian_permissions_mixin.py:GuardianPermissionsMixin`
  (`can_view`, `check_can_write`, `filter_for_user`, `filter_writable_for_user`, `get_for_user`) rather than guardian
  shortcuts; a model may delegate to another object's permissions via `get_permission_class` /
  `get_permission_object`, and `allow_group_permission_delete` is opt-in (default False).
- Build permission strings with `library/guardian_utils.py:DjangoPermission.perm(obj, DjangoPermission.READ|WRITE)`;
  standard groups are `library/guardian_utils.py:all_users_group` / `public_group` / `bot_group`, the system user `admin_bot`.
  Share with `public_group` only what a visitor without a login may see (reference data); anything built from a
  user's samples goes to `all_users_group` (#3038). What public pages show is decided in `variantopedia/public_access.py`.
- A page whose body is the same for every user is cached once for all of them with
  `library/django_utils/shared_page_cache.py:shared_page_cache` (#2655), not `cache_page` (which caches per session
  on any login-required page). It stores nothing when the view or its templates read `request.user`, the session, the
  CSRF token or the messages; `vg page <url> --user-reads` lists where a candidate page does. It can't see
  `request.COOKIES` or headers, so a view that reads them is not a candidate. `key_fn` may read the user - its value
  goes in the key. Entries are dropped by a new annotation version (`annotation/signals/shared_page_cache_bump.py`),
  a deploy (the key holds `GIT_HASH`) or `manage.py bump_shared_page_cache`; anything else they show waits for the timeout.
- A page a visitor without a login may see (#1360) is `library/django_utils/view_utils.py:public_page` over
  `library/django_utils/shared_page_cache.py:visitor_page_cache`, and an ajax endpoint it loads is `public_fragment`.
  The view puts `logged_in` in the context for its templates and tags (a tag takes a page without it as logged in); a
  warning goes there as `visitor_warnings`, since `messages` sets a cookie. Its grids mix in `snpdb/views/datatable_view.py:VisitorDatatableMixin`.
- `genes/hgvs/hgvs_matcher.py:HGVSMatcher.local_instance` resolves an HGVS without calling another server, for anything
  a visitor can trigger; `variantopedia/citable_urls.py:resolve_variant` wraps it with the check it needs first.
- Report caught exceptions with `library/log_utils.py:report_exc_info` (Rollbar + traceback) and non-fatal problems
  with `library/log_utils.py:report_message`; both find the current request via `library/request_context.py`.
  `report_message` and `eventlog/notifications.py:report_event` (level info) drop Rollbar messages below `ROLLBAR['min_level']` (default warning);
  pyrollbar has no threshold setting of its own.
- Make a model hover-previewable and searchable by implementing `library/preview_request.py:PreviewModelMixin`
  (`preview_category`, `preview_icon`, `preview`) and returning `library/preview_request.py:PreviewData` via
  `preview_with`; contribute extra key/values from another app with `@receiver(preview_extra_signal, sender=Model)`
  returning `library/preview_request.py:PreviewKeyValue` (use `PreviewKeyValue.count` for counts).
- Register an app health check with `@receiver(signal=health_check_signal)` returning `library/health_check.py:HealthCheckRecentActivity`
  / `HealthCheckTotalAmount` / `HealthCheckAge` stats; uptime probes go through `library/uptime_check.py:uptime_check_signal`.
- Wrap DB-heavy request handlers in `library/django_utils/major_operation.py:major_operation` (per-user concurrency cap
  plus a lower `statement_timeout`), handling `TooManyMajorOperationsError`; grids use `MajorOperationViewMixin`,
  which holds the operation until a streamed response (CSV download) has been read or closed.
- Grid column filters and FilterNode share one vocabulary: `library/django_utils/filter_rules.py:FILTER_OPERATIONS`
  and `rules_to_q`; streaming CSV downloads go through `library/django_utils/grid_export.py:grid_export_csv`.
- `library/utils/` (the `library.utils` facade) holds plain-Python helpers; anything built on Django's ORM, models or
  views lives in `library/django_utils/`. Before writing a helper, check `library/utils/`: `collection_utils.py`
  (`batch_iterator`, `group_by_key`, `first`, `get_single_element`, `sorted_nicely`, `invert_dict`, `LazyAttribute`) ·
  `text_utils.py` (`pretty_label`, `limit_str`, `format_percent`) · `html_utils.py` (`html_id_safe`, `sanitize_html`,
  `html_to_text`) · `json_utils.py` (`force_json`, `strip_json`, `JsonDiffs`) · `hash_utils.py` (`md5sum_str`,
  `sha256sum_str`, `file_sha256sum`, `stable_dict_hash`) · `file_utils.py` (`open_handle_gzip`, `mk_path_for_file`, `name_from_filename`) ·
  `date_utils.py` (`calculate_age`, `parse_yymm`) · `diff_utils.py` (`diff_text`, `MultiDiff`) · `export_utils.py`
  (`ExportRow`, `export_column`) · `class_utils.py` (`import_class`, `get_all_subclasses`) · `os_utils.py`
  (`execute_cmd`) · `timer_utils.py` (`get_timer`) · `misc_utils.py` (`empty_to_none`, `ChoicesEnum`, `iter_http_lines`)
  · `xml_utils.py` (`XmlParser`); then `library/django_utils/`: `database_utils.py` (`queryset_to_sql`, `dictfetchall`,
  `sql_delete_qs`, `pg_settings`, `get_table_row_estimates`, `IntegerFieldChoices`/`TextFieldChoices`) · `model_utils.py` (`ArrayLength`, `model_has_field`,
  `refresh_for_update`, `AuditUtils`) · `view_utils.py` (`is_ajax`, `render_ajax_view`) · `__init__.py`
  (`require_superuser`) · `django_postgres.py` (`copy_from_file`).
Gotchas:
- `library/django_utils/django_object_managers.py:ObjectManagerCachingImmutable` caches `.get()` results
  process-wide forever and `ObjectManagerCachingRequest` per request; both are plain managers under
  `settings.UNIT_TEST`, so tests see queries production never runs (GenomeBuild, GeneSymbol, FlagType, Allele, Lab,
  Organization, ResolvedVariantInfo). Put a caching manager only on tables never updated in place. Only a `get()` on the bare manager
  queryset is cached (the key is the `get()` arguments); one after `filter()`, `values()`, `select_for_update()`,
  `using()`, an annotation or through a related manager goes to the database, so call `X.objects.get(**lookup)`.
- `library/guardian_utils.py:assign_permission_to_user_and_groups` imports `snpdb.models.UserSettings` inside the
  function: `library` depends on `snpdb` at runtime. Every import of an app from `library` (four inside functions,
  plus `log_utils` -> eventlog and `preview_request` -> genes/variantgrid at module level) is listed in
  `.importlinter`'s `ignored_imports`; a new one needs an entry there and the cycle flagged.
- `library/guardian_utils.py:assign_permission_to_user_and_groups` resolves the two `Permission` rows in one
  query and writes through guardian's `assign_perm_to_many(..., ignore_conflicts=True)` rather than a
  `get_or_create` per row - a VCF import pays it per sample. Add a permission holder by extending the bulk write,
  not by calling `assign_perm` alongside it.
- `library/guardian_utils.py:admin_bot` skips its lru_cache under `UNIT_TEST` because a cached User outlives the
  test transaction rollback; do the same for any module-level cache of a model instance.
- `library/django_utils/guardian_permissions_mixin.py:GuardianPermissionsMixin.filter_for_user` resolves permitted
  pks off the bare model and applies them as `pk__in`, so pass the caller's annotated queryset as `queryset=` rather
  than the class; Guardian embeds whatever it is given in both its lookups. Override `filter_writable_for_user`
  alongside `can_write` or the two drift, and pass `pks=` through to `super()`: a grid page hands it its pks so
  Guardian's rows are read by `object_pk`, where the unscoped form reads every row the user's groups hold for the
  model (~400ms a page at 200k VariantTags, #1432).
- `library/django_utils/django_partition.py:temporary_db_table` must bracket any query against a partition table;
  swapping `_meta.db_table` by hand leaves `Field.cached_col` pointing at the partition for the life of the process.
  Writes count: a `DELETE`/`UPDATE` of rows known to live in one partition still locks every partition in the tree
  if it is issued against the base table (`snpdb/tasks/cohort_genotype_tasks.py:common_variant_classified_task`).
  Reads count too: a `SELECT` on the base table filtered to one collection locks every partition and its indexes at
  plan time, and on a page view that runs the lock table out of shared memory - read one collection through
  `get_queryset_with_transformer_hook` + `sql_partition_transformer`
  (`genes/models/models_gene_coverage.py:GeneCoverageCollection.get_canonical_transcript_coverage`, #2874).
- A model whose rows live in a partition points at its collection with `on_delete=DO_NOTHING` - dropping the partition
  in `library/django_utils/django_partition.py:RelatedModelsPartitionModel.delete_related_objects` is the delete. A
  `CASCADE` there makes Django's collector issue `DELETE FROM <base table>`, and inheritance expansion takes
  `RowExclusiveLock` on every other collection's partition before constraint exclusion prunes them (measured: 191
  relations for one no-op delete), so two concurrent VCF re-imports each holding `AccessExclusive` on the partition
  they just dropped deadlock - SACGF/variantgrid_sapath#450. `VariantZygosityCount` is the exception: nothing drops
  its partition, so its `CASCADE` is the only cleanup.
- `library/cache.py:timed_cache` keys on `(*args, sorted(kwargs.items()))` and holds results in module memory, so each celery
  and web worker process has its own copy. `clear_cached_property` there and
  `library/utils/misc_utils.py:invalidate_cached_property` do the same job — use either, add no third.
- Signal receivers under `<app>/signals/` only register when imported from the app's `ready()`;
  `library/tests/test_signal_receiver_registration.py` fails the suite if such an import is dropped, and
  `library/tests/test_decorator_audit.py` fails it on `@classmethod` stacked with `@property` (removed in 3.13).
- A plain script needs `DJANGO_SETTINGS_MODULE` set explicitly (e.g. `variantgrid.settings.env.vgtest2`);
  `variantgrid/settings/__init__.py` otherwise derives the module from the hostname (`vg-test2` → `vgtest2`,
  `env_developers/` checked before `env/`) and only logs an error when no file matches.
- `library/vg/inspect/__init__.py:inspect` opens `transaction.atomic()` and calls `set_rollback(True)` only after the
  inspector returns: marking rollback first makes Django refuse every query in the block (TransactionManagementError).
Tests: settings under `UNIT_TEST` swap `ClinGenAlleleRegistryAPI` and `TranscriptSequenceFetcher` for recorded mocks
that raise, naming the fixture to add, when asked for anything unrecorded. `TEST_RUNNER` is
`variantgrid/test_runner.py:VariantGridTestRunner`; `FastaRecordingRunner` regenerates the sparse test fastas. Page tests extend
`library/django_utils/unittest_utils.py:URLTestCase` (Celery eager, plain static storage, annotation web resources
off) and use `_test_urls` / `_test_datatable_urls` / `_test_autocomplete_urls` / `_test_datatables_grid_urls_contains_objs`.
Count queries with `library/django_utils/unittest_utils.py:production_query_count`, which drops savepoints and the
production-cached tables above. `VG_QUERY_PROFILE=<file>` makes every `URLTestCase` GET append a JSON line of query
count, duplicates and timings via `library/django_utils/unittest_utils.py:QueryProfilingClient`; `VG_QUERY_TRACE=<regex>`
also writes Python stacks for matching SQL to `<file>.trace`. Under `UNIT_TEST` the cache is in-process LocMem,
and Rollbar and axes are off. Library's own tests: `library/tests/`, `library/django_utils/tests/`.
Deep reference: __library_readme.md · claude/research/library.md

## Imports
Imports go at the top of the file (root `AGENTS.md`, Python style). Inside a package, import a name from the module
that defines it (`from snpdb.models.models_vcf import VCF`), not through the package `__init__` that re-exports it -
that is the usual cause of a cycle. Importing any submodule still runs its package `__init__` first, so a module that
an app's models import can't import anything under that `models` package. The exception is an app's enums, which live
in an `<app>/enums/` package outside `models/` (`classification/enums/`): its `__init__` star-imports each
`<topic>_enums.py`, so callers write `from classification.enums import ShareLevel`. An enums module imports only
`library`, Django and other enums packages, never an app's `models`. `scripts/vg imports cycles` (which follows those
`__init__` imports) and `lint-imports` (`.importlinter`: `library` never imports an app, and the core apps import only the apps below them -
`snpdb` < `genes` < `annotation` < `classification` < `analysis`) both gate CI. The existing upward imports are listed
there as `ignored_imports` (#3116): don't add to them - put the code in the higher app, or have that app register itself
or answer a signal. An app's tests and management commands may import any app. import-linter skips
a folder with no `__init__.py` without saying so, so CI fails on one (Ruff's `INP001`). The rule
only sees folders holding a `.py` file: give a new `management/` an `__init__.py` as well as its `commands/`.
