# ZenHub issue queries and release triage

Issues for VariantGrid are spread over several GitHub repos (`SACGF/variantgrid`, `SACGF/variantgrid_private`,
`SACGF/variantgrid_shariant`, `SACGF/variantgrid_sapath`) but tracked on one ZenHub board. GitHub has the issue text and
comments (`scripts/vg issue N`, which also lists the PRs, branches and commits on it); ZenHub has the pipeline (board column) each issue is in, which GitHub cannot see.

Only `SACGF/variantgrid` is public. The others can carry private details of labs, patients or variants, so the rule in
root `AGENTS.md` (GitHub comments) applies here too: read the title, body or comments of a private-repo issue - through
`gh` or through ZenHub, which returns titles as well - only when the user has handed you that issue or explicitly asked
for triage over that repo. Otherwise query and report on `SACGF/variantgrid` alone.

The issue is the record: discussion happens in Slack, but decisions are summarised back onto the issue. A complex design
lives in a Google doc linked from the issue, which agents can't open - say so and ask, rather than treating the design as
missing.

## 1. Get a token

1. Go to https://app.zenhub.com/settings/tokens and create a **GraphQL Personal API Key** (starts with `zh_`).
2. Put it in your shell profile, e.g. `export ZENHUB_TOKEN=zh_...` in `~/.bashrc`, so agents see it as `$ZENHUB_TOKEN`.
   Keep it out of the repo and out of any command output.

## 2. The API

One GraphQL endpoint: `POST https://api.zenhub.com/public/graphql` with `Authorization: Bearer $ZENHUB_TOKEN`.
The interactive explorer is at https://developers.zenhub.com/explore.

Issues are looked up by the GitHub repo's numeric id plus the issue number. Ids (from `gh api repos/SACGF/<repo> --jq .id`):

| Repo | GitHub id |
|---|---|
| `SACGF/variantgrid` | `299486514` |

Look the others up the same way when needed.

Which pipeline is an issue in:

```bash
curl -s https://api.zenhub.com/public/graphql \
  -H "Authorization: Bearer $ZENHUB_TOKEN" -H "Content-Type: application/json" \
  -d '{"query":"query { issueByInfo(repositoryGhId: 299486514, issueNumber: 1477) { number title state pipelineIssues { nodes { pipeline { name } workspace { name } } } } }"}'
```

Every issue in a pipeline (all repos), paged 100 at a time:

```graphql
query($id: ID!, $after: String) {
  searchIssuesByPipeline(pipelineId: $id, filters: {}, first: 100, after: $after) {
    totalCount
    pageInfo { hasNextPage endCursor }
    nodes { number title state repository { name ownerName } labels { nodes { name } } }
  }
}
```

The pipelines and their ids come from the workspace, e.g. via
`issueByInfo(...) { pipelineIssues { nodes { workspace { id name pipelinesConnection(first: 50) { nodes { id name } } } } } }`.

## 3. The board

Workspace **Everything Space** (`5bb3158c4b5806bc2beae448`). Pipelines, in board order:

| Pipeline | Id |
|---|---|
| New Issues | `Z2lkOi8vcmFwdG9yL1BpcGVsaW5lLzE1MTIzMzE` |
| Icebox | `Z2lkOi8vcmFwdG9yL1BpcGVsaW5lLzE1MTI0MTM` |
| Backlog | `Z2lkOi8vcmFwdG9yL1BpcGVsaW5lLzE1MTI1NDU` |
| Work on Next | `Z2lkOi8vcmFwdG9yL1BpcGVsaW5lLzIxNzQ4OTE` |
| In Progress | `Z2lkOi8vcmFwdG9yL1BpcGVsaW5lLzE1MTI2NDI` |
| Coding Complete | `Z2lkOi8vcmFwdG9yL1BpcGVsaW5lLzE1MTI3MTM` |
| Review/QA (Shariant) | `Z2lkOi8vcmFwdG9yL1BpcGVsaW5lLzE1MTI3Nzk` |
| Post QA Discussion | `Z2lkOi8vcmFwdG9yL1BpcGVsaW5lLzE1MTI4MzU` |
| VariantGrid test | `Z2lkOi8vcmFwdG9yL1BpcGVsaW5lLzIyMzAxNTk` |
| SA Path test | `Z2lkOi8vcmFwdG9yL1BpcGVsaW5lLzIzMzEyNDU` |
| Pending Shariant Release | `Z2lkOi8vcmFwdG9yL1BpcGVsaW5lLzE1MTI4ODY` |
| Pending SA Path release | `Z2lkOi8vcmFwdG9yL1BpcGVsaW5lLzI1MzY2OTI` |
| Pending variantgrid.com release | `Z2lkOi8vcmFwdG9yL1BpcGVsaW5lLzI5ODQyNjM` |

## 4. After VariantGrid test: cherry-pick to Shariant or back to triage

When an issue in **VariantGrid test** has passed, decide where it goes next. The quick way to find the ones with a
Shariant part is to grep the last few comments for "shariant": the testing-notes comment says either
`Shariant testing not required` or names the Shariant branch it needs to reach.

```bash
gh issue view N -R SACGF/variantgrid --json comments --jq '.comments[-4:][].body' | grep -i -B1 -A2 shariant
```

- **Shariant needs it**: cherry-pick its commits onto the current Shariant release branch (`git branch -r | grep
  shariant_prod`, the one with recent commits; a release branch is master at a branch point plus cherry-picks). A
  migration in the cherry-pick usually depends on a master migration the branch lacks, so repoint its `dependencies` at
  the branch's leaf for that app and keep the filename, then `makemigrations --check` in a worktree on the branch. Push,
  move the issue to **Coding Complete**, add it to the open `Shariant <year> <Early|Late> *UPCOMING*` release (below),
  and comment: the branch commit shas, one line on why Shariant needs it, and Shariant testing steps for sharianttest.
- **Shariant doesn't need it**: close-ready once the VariantGrid test passed (section 5).
- **Undecided**: move it back to **New Issues** so it comes up at the triage meeting.
- **Failed testing**: label it `rework` and move it to **In Progress** (`claude/runbooks/agent_testing.md`, Outcome).

Releases are per workspace; the open ones (`releases(first: 100, state: {eq: OPEN})` on the workspace) include a
`Shariant <year> <Early|Late> *UPCOMING*` bucket. Assign with
`addIssuesToReleases(input: {issueIds: [...], releaseIds: [...]})`, using the ZenHub issue id from `issueByInfo`.

## 5. After a release: which issues went out

The usual job is: for each issue in Coding Complete, Review/QA (Shariant) and Post QA Discussion, did it make the release
branch (e.g. `origin/shariant_prod_2025_04`), and if so can it be closed.

1. `git fetch origin`, then list the pipelines' issues with the query above.
2. Match commits to issues by their message. References come in several shapes: `SACGF/variantgrid_private#3761`,
   `variantgrid#1222`, `issue #1206`, `SACGF/variantgrid##1136` (double hash) and a title glued to the number
   (`badly#1312`). A plain `#N` means `SACGF/variantgrid`, or `variantgrid_private` when N is above about 2000.
   Shariant and SA Path issue numbers clash with old public ones (`#187` in 2021 is a public issue), so for those,
   check the code rather than trusting a plain ref.
3. A release branch is master at a branch point plus cherry-picks, so test each commit with
   `git merge-base --is-ancestor <sha> <branch>` and also match on subject (a cherry-pick has a new sha).
   An issue with some commits in the branch and later ones only on master is only partly released.
4. For issues with no commit refs, check the change itself against the branch: `git grep` for the fix in the branch versus
   master, or compare library versions in `uicore/templates/uicore/page/base.html`. Issues reported against Shariant
   test after the branch's last commit are for the next release.
5. Read each candidate's comments (`gh issue view N -R SACGF/<repo> --json body,comments`). Close-ready means the code is in
   the branch *and* testing passed or wasn't needed. Leave for a person: an open test request, a pending decision, a
   `ManualOperation` / data fix that has to run on prod, or process-only issues (data imports, mappings, ClinVar clean-up).
   A failed test is not always a fail of this issue: testers focus on one area and find bugs there the change didn't
   cause. If the failure is outside what the issue's commits touch, or the tester notes it also happens on prod, it
   belongs in a new issue (draft it for the user) and doesn't block this one.
6. For close-ready issues: comment (prefixed `🤖 Written by Claude`) saying it went into the named prod branch and has
   been released, with the commits or the test pass as evidence, and that it is ready to close. Add no label: the
   comment is the signal. Humans close issues; an agent closes one only under the explicit per-run grant in
   `claude/runbooks/agent_testing.md`.

## 6. Triage Coding Complete into test pipelines

Move an issue with the `id` field from `searchIssuesByPipeline` (a ZenHub id, not the GitHub number):

```graphql
mutation($i: MoveIssueInput!) { moveIssue(input: $i) { issue { number } } }
# variables: {"i": {"issueId": "<zenhub id>", "pipelineId": "<target pipeline id>", "position": 0}}
```

For each issue, find its commits on `origin/master` (section 5, step 2) and send it to one of the pipelines below.
System testers are not programmers: they test through the UI on the test server, so the comment on an issue moved to a
test pipeline gives UI steps (which page, what to do, what should happen), not code references.


- **Review/QA (Shariant)**: a user-visible change in anything Shariant has: classifications, allele/variant pages, search,
  gene pages, conditions, discordance, ClinVar export, lab/user admin, Keycloak, and all shared UI/JS/CSS/grid code.
  Include checks that a feature turned off for Shariant (`shariantcommon.py`) stays off.
- **VariantGrid test**: only in features Shariant lacks (analysis, VCF/sample upload, samples, patients, seqauto, the
  annotation upgrade, since Shariant pins `columns_version` 3). Comment `Shariant testing not required: <reason>`.
- **Stay in Coding Complete**, with a comment on why no manual test is needed: dead code, a refactor with no behaviour
  change, docs, deploy tooling, or a rare-crash fix covered by a unit test. List these for the user to review.
- **Stay, no comment, raise with the user**: no commits on master. The work may be on an unmerged branch
  (`git branch -r --contains <sha>`), or the issue may still have an open decision.
