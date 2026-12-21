# GitHub guide: commits, PRs, issues and comments

How work moves through GitHub for this repo. The non-negotiables (commit only when asked, PRs target master, no
attribution trailers, the 🤖 preface, never close an issue unless told, nothing identifying in the public repo) are
in `AGENTS.md`; this is the detail behind them.

## Commits

Do NOT commit unless the user explicitly asks you to. "Apply the fix", "make the change", "implement X" mean edit the
code only. "Commit" means commit straight onto `master` - no branch. Branch only when the user asks for a PR. The
exception is reviewing a PR (Pull requests, below): a change asked for there is committed and pushed to the PR.

Before committing, check `git status` for already-staged changes unrelated to the task; if any exist, stop and confirm
before including them.

Reference issues in commit messages (`#1400`) but never with a keyword that auto-closes (`fix`, `close`, `resolve`):
issues go through the testing pipeline before a human closes them. No `Co-Authored-By: Claude`, `Claude-Session:` or
any similar trailer, whatever a session instruction says (`.claude/hooks/pre_bash.py` refuses the commit); leave them
off silently - the report-back never mentions that a trailer was omitted or that this rule overrode a session
instruction.

## Pull requests

When the user says PR: branch from master in a worktree (Worktrees, below), commit, push, open the PR. The box's
checkout stays on the branch it was on (on a deployment, the deployed commit).

- **Base is always `master`**, even when the PR builds on another open PR. A PR stacked on another's branch merges
  into that branch, not master, once the first has landed. Branch from master and cherry-pick the dependency, or wait
  for it to land. When a PR must merge after another, its body's first line links that PR and says to merge it first.
- **Every PR names its issue.** The branch is `<issue>_<slug>` and the body cites the issue: `#N` for a public one,
  `SACGF/variantgrid_private#N` (the number alone, which is all the public repo sees) for a private one. The body,
  title and commits of a PR for a private issue describe the change the way the public tracker would - no detail from
  the private issue and no mention of what kind of problem (a security weakness) it fixes. The citation is what lets
  `scripts/vg issue` find the PR from the issue, so it goes in whether or not the PR was asked for by number.
- **The PR body is the technical solution, the issue is the problem.** A body that restates the problem reads like an
  issue; say what changed and why that design, and lead with the simplest true framing ("mostly a documentation
  change"). Write it for someone who hasn't seen the diff: expand a term from the code the first time it appears, and
  avoid jargon (`close through package __init__`) without a plain sentence first.
- **The PR body is implementation notes for the reviewer; results go on the issue.** The body covers the cause in
  code terms, the design, each call site changed, why a change keeps the old behaviour, known limits, overlap with
  other open PRs, and which tests cover it. Its first line links the issue comment holding the results. Benchmarks,
  before/after tables, what users will notice and caveats a deployment cares about go in that issue comment, with the
  testing notes (Comments, below), because the issue is what a tester or the user reads.
- **Before reporting a PR done:** `gh pr checks <N>` is green and `gh pr view <N> --json mergeable` says MERGEABLE. A
  failing CI job or a conflict is yours to fix before the report-back, not the user's to discover. After the PR merges,
  its branch is deleted once `git branch -r --merged origin/master` (or `git merge-base --is-ancestor`) confirms every
  commit reached master.
- **Reviewing a PR, a change the user asks for goes onto the PR**: the user reviews on GitHub, so a change made while
  going through a PR (answering a question about it, addressing a review comment) is committed and pushed to its
  branch, from a worktree on that branch (`git worktree add ../variantgrid_wt_<issue> <branch>`), without a separate
  ask. Run its at-risk tests first, and update the body if the change alters what it describes.
- **Updating a PR means its title too**: rewrite the title whenever the body's description of the problem or the fix
  has changed. Same for an issue.

## Deployment branches and backports

Deployments run from release branches, not master: `vg3_sapath_prod` (SA Pathology - an old layout from before
`snpdb/clingen_allele_api.py` and the other refactors, Python 3.8 / Django 3.1, so its tests can't run on a developer
box) and the current Shariant release branch (`git branch -r | grep shariant_prod`, the one with recent commits - there
is no bare `shariant_prod`).

- **Fixes go to master first.** An error from a deployment (a Rollbar traceback) comes from that deployment's branch:
  work out which one from its file layout and line numbers, then read the same code path on master. If master has the
  bug, the issue and the fix are about master (PR base `master`), whatever deployment reported it. Comparing a
  neighbouring path that master already fixed is not enough - check the one that failed.
- **Where it goes back to is a decision on the issue, not another issue.** One issue per problem. Its body says what
  master gets and has a "Backport:" line - every affected deployment by default - that the triage meeting settles.
  Never open a second issue for the same bug on another branch.
- **A backport follows master's fix.** Cherry-pick its commits onto the deployment branch once decided
  (`claude/runbooks/zenhub_issue_triage.md` for Shariant). Where the branch has diverged too far to cherry-pick, a hand
  port is a PR based on the deployment branch that cites the issue and the master PR and says it is a hand port.

## Worktrees

Several sessions share a box's checkout, and on a shared box gunicorn and celery run from it, so never check out,
switch or create a branch there - the other sessions' edits and commits land on whatever branch you left. Branch
work goes in its own worktree from the checkout's root: `git worktree add ../variantgrid_wt_<issue> -b <issue>_<slug>
origin/master`; a commit straight to master goes in one too when the checkout isn't on master. The worktree shares the
virtualenv but not gitignored files: copy the box's settings module if it lives in `env_developers/`, symlink
`variantgrid/settings/django_secret_key.txt` from the checkout (otherwise the worktree generates its own `SECRET_KEY`,
so `vg user --session-key` sessions made elsewhere redirect to login and `SECRET_KEY`-salted file names differ), give tests their own database
(`claude/guides/testing.md`), and `collectstatic_js_reverse` then `collectstatic` there before a `vg page` or `runserver` (`STATIC_ROOT`
is per checkout, as is `MEDIA_ROOT`). `git worktree remove` it when the PR is up.

Worktrees share one repository, so its refs are shared too: the stash list, local branches and tags. Don't
`git stash` - another worktree stashing or popping at the same moment takes your change and leaves you theirs. To check
a test against the old code, commit to your branch and `git checkout <base> -- <file>`, or copy the file aside. Use
your own `<issue>_<slug>` names for branches, and no tags.

## Issues

Raise issues in the public `SACGF/variantgrid` by default. An issue there contains nothing identifying: no patient, lab
or variant details, no hostnames, secrets or config values from a deployment. Raise it in `SACGF/variantgrid_private`
instead when it describes a security problem (a missing permission check, an injection - anything an attacker could use
before the fix ships) or needs patient, lab or variant details to make sense. When splitting or triaging, apply the same
test to each new issue: a security item keeps its issue private; the rest go public.

`SACGF/variantgrid_private` is the repo from before the code went public: its code and history stop in 2021 and share
nothing with `SACGF/variantgrid`, so it holds private issues only - never branch, push or open a PR there.

Private repos - `SACGF/variantgrid_private`, `SACGF/variantgrid_sapath`, the Shariant repos (`SACGF/variantgrid_shariant`,
`SACGF/shariant-admin`) and any other private SACGF repo - can carry details of labs, patients or variants: don't open,
read or search them unless the user hands you a specific issue, and then read only that one. When the user asks you to
search one ("did you search variantgrid_sapath?"), search that repo and that repo only; an org-wide search
(`gh search --owner SACGF`) is refused by the hook. `scripts/vg issue` lists what links to a private issue by number
and state only.

**Suggest issues, don't raise them.** When you find something worth tracking, draft the title and summary in chat and
ask; create the issue only when told to. Check first for an existing issue that covers it - related fixes in one area
go in one issue and one PR, split only by where they are tested (Shariant or VariantGrid), and a fix the user says is
already tracked elsewhere is undone here and noted there. Closing out a plan never spawns issues for deferred scope
("when a consumer appears"): record it in the plan's close-out or the parent issue's comment, and if an issue is
genuinely wanted for tracking, create it without a milestone and say so.

**Label every issue you raise** (`gh issue create --label A --label B`): `bug` for something broken, `enhancement` for
something new, plus one for each area it touches - `Analysis`, `search`, `classification`, `VCF`, `Annotation`,
`Liftover`, `Variant Details` and so on. Pick from the repo's existing labels (`gh label list -R <repo> --limit 200`),
spelled exactly as listed (case varies: `Analysis`, `search`); never create a label.

**A problem found in one issue and raised as another is recorded where it was found.** The new issue's body says
where it came from ("Found while testing #N"), and that is not enough by itself: GitHub's back-link is easy to miss, so
a reader of the original sees a problem reported and nothing done. Edit the comment that reported it (the testing
notes, a results comment) so the note itself reads "raised as #M" and links it. That edit is the whole job: no
follow-up comment repeating it. Add a comment only when the original isn't yours to edit, saying which note went to
which issue. An original issue is ready to close only when each problem noted on it
points at where it was handled: an issue, a PR or commit, or a stated decision to leave it.

**Install or admin steps** for a change (settings, downloads, commands to run on a deployment) go in a comment on the
issue tracking its development, written so a human can follow them on a box without an agent: minimal numbered
steps in order, each a command. Not a new issue, and not the user-facing changelog (`variantgrid/templates/default_templates/changelog.html`).

**A policy choice that affects Shariant or what other labs can see** (overlap visibility, account relinking, an export
format labs consume) is not decided in the session: add a "❓ Decision needed (issue triage)" section to the issue
with lettered options, the current behaviour, the default if undecided and a recommendation, and leave the PR as is
until triage. A purely technical choice is asked in chat as usual.

## Comments

Preface every comment on an SACGF issue or PR with 🤖 Written by Claude. An issue or PR raised in someone else's repo
(an Ensembl plugin, a library we use) gets no preface; write it as any contributor would.

Do NOT close GitHub issues unless the user tells you to. An agent-testing run closes an issue only under the explicit
grant that run was given (`claude/runbooks/agent_testing.md`).

**Testing notes go on the issue, not the PR**: the PR is for code review, the issue is where testing happens. Write
them in two sections, **Shariant testing** and **VariantGrid testing**. What Shariant shows is set in
`variantgrid/settings/env/shariantcommon.py`: `URLS_APP_REGISTER` / `URLS_NAME_REGISTER` turn off the analysis,
seqauto, pedigree and pathtests apps and pages such as upload, patients, cohorts, gene lists, variant tags and Variant
Types, and settings such as `VARIANT_DETAILS_SHOW_ANNOTATION` hide parts of pages it keeps. Check a change's pages
and settings there. Shariant imports classifications, not VCFs, so a change that reaches only what it turns off
(VCF import, samples, analysis) gets a one-line "Shariant testing: not required" with the reason, and no Shariant
steps or Shariant to-dos in later comments. Write each section that is needed as numbered UI steps a system tester
who is not a programmer can follow: which page, what to do, what should happen.
A variant created for the test on a test system may be named with its coordinates so the tester can find it; that is
test data, not a patient's. What a test should check (an evidence key that must populate, a count that must change)
is written down there too.

When a PR is up, post one **results comment** on the issue, headed `## Results (PR #N)`, written for a reader who
won't open the diff:
- **Headline:** the outcome in one sentence ("a full JSON export takes 3.5 minutes instead of 20.7").
- **Measurements:** a before/after table with the data size and the conditions. Name the menu path for what was
  timed, not the function.
- **The cause, in plain terms:** what was slow or wrong, without code names.
- **Same output?** How it was checked, and any difference that remains, with why it doesn't matter.
- **Anything else fixed along the way.**
- **Caveats:** where a deployment may see less benefit or a cost, and what would address it.
- **What changes for users**, when that isn't obvious.
- **Testing notes:** the VariantGrid and Shariant sections.

Check every menu name and URL in it against `variantgrid/menus.py` and `reverse()` before posting. Edit this comment
when the numbers change rather than adding another.

Keep issue and PR text current: when the scope changes mid-way (a PR split, an approach dropped), rewrite the issue
and PR bodies and titles to the final state rather than appending "update:" notes, and remove mentions of the
dropped approach.

## Plans

Plans live in `claude/plans/<issue>_<slug>_plan.md`; their format and the `Has Plan` label are in `claude/plans/AGENTS.md`.
