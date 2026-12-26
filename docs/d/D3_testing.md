# D3 · Testing and CI

The suite-wide rules are in the shared
[testing](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/testing.md) and
[CI](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/ci.md)
standards. This page says what this repository runs and where.

## Running the checks

```bash
pip install -e ".[dev]"
pip install -r requirements/lint.txt
ruff check .                    # lint (pinned ruff)
mypy                            # typecheck (pinned mypy; level in pyproject.toml)
pytest -q                       # the test suite
python ../repository-guidelines/shared/public_api.py . --repo laminate-constitutive-model   # the API record (below)
python examples/run_all.py      # every example, with its figures
```

and for the site:

```bash
pip install -e ".[docs]"
interrogate src/laminate_constitutive_model                          # docstring coverage, 100 %
python -m pytest --doctest-modules src/laminate_constitutive_model    # docstring examples
python scripts/validation.py                                          # V tables; fails over tolerance
sphinx-build -W --keep-going -b html docs docs/_build/html            # warnings are errors
```

While fixing a failure, re-run only what failed.

## The test suite

Each file tests one module and backs the R and V pages named beside it.

| File | Covers | R | V |
|---|---|---|---|
| `test_materials.py` | constants, compliance, admissibility, strengths, the library, 3D rotations | R1 | V1 |
| `test_mechanics.py` | Q̄ by both routes, transverse shear rotation, plies, laminates | R2 | V1 |
| `test_kinematics.py` | ABD, offsets, CLPT, FSDT, RZT, layerwise, generalised sections | R3–R6 | V1, V2 |
| `test_anisotropic_material.py` | general 6 × 6 stiffness, monoclinic and orthotropic checks | R1 | V1 |
| `test_damping.py` | loss factors and the loss stiffness | R1 | V1 |
| `test_hygrothermal.py` | expansion coefficients, resultants, offsets, free ply | R7 | V3 |
| `test_hygrothermal_profile.py` | per-ply profiles and eigenstrains | R7 | V3 |
| `test_layup_derivatives.py` | derivatives with ply angle and thickness | R12 | V8 |
| `test_temperature.py` | temperature tables and their limits | R7 | V3 |
| `test_ply_stress_strain.py` | ply recovery and its resultants | R8 | V6 |
| `test_failure_criteria.py` | the single-state criteria and the registry | R9 | V4 |
| `test_tsai_wu_default.py` | the textbook Tsai–Wu default (decision 0001) | R9 | V4 |
| `test_ply_exposure.py` | array exposures, Puck, the 1d-fem regression | R9 | V4, V5 |
| `test_exposure_gradients.py` | exposure gradients, Euler's identity, mode gaps | R9 | V5 |
| `test_pagano.py` | Pagano's plate: published values, tractions, continuity, thin limit | R10 | V6 |
| `test_navier.py` | the theories' Navier solutions and their errors against Pagano's plate | R10 | V7 |
| `test_edge_delamination.py` | energy release rate of an edge delamination: published mode splits, laminate-theory energy, lengths; mixed-mode toughness | R14 | V10 |
| `test_edge_onset.py` | coupled strength and energy onset: energy balance, thin and thick plies, the published singularity | R15 | V11 |
| `test_hole.py` | a circular hole: Kirsch, equilibrium and compatibility of the plate solution, published interlaminar stresses, onset | R16 | V12 |
| `test_ply_drop.py` | a square ply drop: a section mesh (`tests/data/`), Hutchinson and Suo's cracked layer, equilibrium, the corner singularity | R17 | V13 |
| `test_cohesive.py` | cohesive law of an interface: enclosed energy, onset, history, compression, tangent | R18 | V14 |
| `test_free_edge.py` | free-edge stresses: a section mesh, a published fit, equilibrium, invariance, onset | R13 | V9 |
| `test_import_boundary.py` | NumPy only, no suite imports, the old package name | [D1](D1_architecture.md) | – |
| `test_stage_log.py` | stage timing and its public contract | – | – |

The fixtures in `conftest.py` take T300/5208 and Al 6061-T6 from the default
library. A new result comes with a test that compares it with a closed form, an
independent computation or a published value, and a row in `scripts/validation.py`
so that V shows its error.

## API record

`tests/golden/public-api.json` records every name that the package, and each directory
in it, lists in its `__all__`: a function's signature, a class's members and
attributes, a constant's value. `tests/golden/doors.txt`, where there is one, lists the
imports that still go past a directory's `__all__`; it only shrinks. The suite's shared
check compares both with the code and with `main`
([API stability](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/api-stability.md#checks)).
Adding a name or an optional last parameter passes. Removing or changing a public name
needs a deprecation first, then the `breaking` label; a name that only an inner
directory lists needs the `internal-breaking` label.

A pull request that adds or changes such a name rewrites the record. With a checkout
of the guidelines beside this one, on Python 3.11 (the version CI checks with):

```bash
pip install pyyaml
python ../repository-guidelines/shared/public_api.py . --repo laminate-constitutive-model --update
```

## Typing

mypy checks the whole package in the `lint` job, at the levels of the shared
[typing standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/typing.md).
The levels are set in `pyproject.toml`; a module moves up in the pull request that
annotates it, and never moves down.

| Level | mypy settings | Modules |
|-------|---------------|---------|
| 3, strict | `disallow_untyped_defs`, `disallow_incomplete_defs`, `check_untyped_defs` | the package root, `_max_strain`, `_tsai_wu`, `laminate_cohesive`, `laminate_edge_delamination`, `laminate_edge_onset`, `laminate_elasticity_3d`, `laminate_fracture`, `laminate_free_edge`, `laminate_hole`, `laminate_hygrothermal`, `laminate_hygrothermal_profile`, `laminate_materials`, `laminate_materials_3d`, `laminate_navier`, `laminate_ply_drop`, `stage_log` |
| 2, checked bodies | `check_untyped_defs`, `warn_unused_ignores` | `laminate_analysis`, `laminate_failure_criteria`, `laminate_kinematics`, `laminate_mechanics`, `laminate_ply_exposure`, `laminate_temperature`, `laminate_theories` |
| 1, default | annotated functions only | none |

### Next

1. `laminate_mechanics` and `laminate_theories` to level 3: one unannotated signature each.
2. `laminate_temperature`, `laminate_kinematics` and `laminate_analysis` to level 3
   (three to five signatures each).
3. `laminate_failure_criteria` (14) and `laminate_ply_exposure` (20) to level 3; then
   the whole package is at level 3 and the overrides fold into the main settings.

## Workflows

| Workflow | Runs on | Jobs |
|---|---|---|
| `tests.yml` | pull requests, pushes to `main` | `lint` (ruff, mypy); `pytest` on Python 3.11 (3.12 and 3.13 nightly), with the examples; `core-install` (build, `twine check`, the wheel in a clean environment) |
| `docs.yml` | pull requests, pushes to `main`, weekly | `build` (interrogate, doctests, tracker, validation tables, `sphinx-build -W`); `linkcheck`; `deploy` to Pages from `main` only, unless the `DOCS_PUBLISH` variable is `"false"` |
| `pr-title.yml` | pull requests | the title is a Conventional Commit with a listed scope |
| `codeql.yml` | pushes to `main`, pull requests, weekly | CodeQL for Python and for the workflows |
| `label-sync.yml` | pushes to `main` | labels from `.github/labels.yml` and the shared set |
| `release.yml` | pushes to `main` | tags and releases a merged `chore(release)` pull request ([D4](D4_releases.md)) |

`pr-title`, `codeql`, `label-sync` and `release` call the shared reusable workflows
of the development guidelines, pinned to a commit by the sync; edit them there.
