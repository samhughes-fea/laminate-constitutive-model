# Typing

mypy (pinned in `requirements/lint.txt`) checks `src/laminate_constitutive_model`
in the CI `lint` job; run `mypy` from the repository root. Levels are those of the
shared [typing standard](standard/typing.md).

| Level | mypy settings | Modules |
|-------|---------------|---------|
| 3, strict | `disallow_untyped_defs`, `disallow_incomplete_defs`, `check_untyped_defs` | none yet |
| 2, checked bodies | `check_untyped_defs`, `warn_unused_ignores` | the whole package |
| 1, default | annotated functions only | none |

`composite_laminate_model` is the deprecated alias and is not checked.

## Next

1. The whole package to level 3: about 30 unannotated signatures, most in
   `laminate_failure_criteria.py` and `laminate_ply_exposure.py`.
