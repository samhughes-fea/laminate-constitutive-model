# D2 · Contributing and workflow

The workflow is the suite's shared one, in the
[development guidelines](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards):
[workflow](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/workflow.md),
[commits](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/commits.md),
[pull requests](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/pull-requests.md)
and [labels](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/labels.md).
This page records only how this repository fills it in.

## A change, end to end

1. Read [AGENTS.md](../../AGENTS.md) and [SCOPE.md](../../SCOPE.md). A feature that
   needs geometry, a mesh or a solver belongs downstream.
2. Branch from `main` and make one change per pull request.
3. Title the pull request as a Conventional Commit; the scopes are listed in
   `.github/workflows/pr-title.yml`. The title becomes the squash commit.
4. Add a line under `## [Unreleased]` in `CHANGELOG.md`, ending with the pull request
   number.
5. Label it: one type, its `area:` labels, and any flag (`golden-change`,
   `deprecation`, `breaking`).
6. Run the checks in [D3](D3_testing.md) and push. CI runs the same checks.
7. A theory change updates its R page; a new result gets a V check
   (`scripts/validation.py`) and a test.

## Repository-specific rules

- **Golden numbers move only on purpose.** A change to a computed result carries the
  `golden-change` label and the reason in the changelog, as the Tsai–Wu default did
  ([0001](../decisions/0001-tsai-wu-default.md)).
- **Deprecate before removing.** A public name gets a release with a
  `DeprecationWarning` first; [U6](../u/U6_stability.md) lists what is public.
- **Decisions are recorded** in [D5](../decisions/README.md) when they settle a
  question that could be reopened.
- **Defects are logged when found** in [D6](D6_bug_log.md), with an issue, before
  the fix.
