# Releasing

The rules are the shared standard's
[releasing](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/releasing.md) and
[versioning](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/versioning.md): a release is a pull request
titled `chore(release): prepare X.Y.Z`, and the synced `release.yml` tags and
releases its squash commit when it merges. Never push or move a tag by hand.

This repository's specifics:

- `__version__` lives in `src/laminate_constitutive_model/__init__.py`;
  `pyproject.toml` reads it from there.
- The release PR moves the `## [Unreleased]` notes in `CHANGELOG.md` under
  `## [X.Y.Z] - YYYY-MM-DD`.
- The tag `v0.3.0` was made while `__version__` still said 0.2.0, and the
  changelog has no 0.3.0 section; the 0.4.0 section notes what 0.3.0 contained.
- plybook, shell-fem and anisotropic-section-model pin this package by tag, so
  release here before them when they need a change. 1d-fem moves its pin only when
  it next needs new API.
- PyPI: not published. To publish, add a `publish` job to `release.yml` as the
  [releasing standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/releasing.md) describes, a PyPI trusted publisher for
  `laminate-constitutive-model` (workflow `release.yml`, environment `pypi`), and the `pypi`
  environment in the repository settings.
