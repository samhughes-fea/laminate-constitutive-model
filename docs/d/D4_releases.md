# D4 · Releases and consumers

Releases follow the shared
[releasing](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/releasing.md) and
[versioning](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/versioning.md)
standards; [RELEASING.md](../../RELEASING.md) has this repository's specifics.

## Making a release

1. Open a pull request titled `chore(release): prepare X.Y.Z`.
2. In it, set `__version__` in `src/laminate_constitutive_model/__init__.py`
   (`pyproject.toml` reads it from there), move the `## [Unreleased]` notes in
   `CHANGELOG.md` under `## [X.Y.Z] - YYYY-MM-DD`, and update the version and date in
   `CITATION.cff`.
3. When it merges, `release.yml` tags the squash commit `vX.Y.Z` and makes the
   GitHub release. Never push or move a tag by hand.

The package is not on PyPI; RELEASING.md lists what publishing would need.

## Consumers

plybook, shell-fem, anisotropic-section-model and 1d-fem pin this package by tag
([D1](D1_architecture.md) lists what each takes). A change they need
is released here first, and they move their pin in their own pull request. The
package is below 1.0.0 while its API is still being worked out; going to 1.0.0 is a
maintainer decision. Until then a deprecated name may be removed in any minor or
patch release, but only after a release that warns
([API stability](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/api-stability.md)).
A default that changes results carries the `golden-change` label and a changelog
entry.

The public names and their stability are listed in [U6](../u/U6_stability.md).

## History

| Version | Date | Notes |
|---|---|---|
| 0.14.0 | 2026-12-26 | Delamination at a point: interlaminar stresses and onset at a straight free edge (`FreeEdge`, R13), round a circular hole (`CircularHole`, R16) and at a square ply drop (`PlyDrop`, R17); the energy release rate of an edge delamination with the Benzeggagh–Kenane toughness (`DelaminatedEdge`, `InterlaminarToughness`, R14); Leguillon's coupled onset criterion (`coupled_delamination_onset`, R15); a cohesive law of a ply interface (`CohesiveLaw`, R18); interlaminar shear strength that rises under compression (R9 Section 3.6); the public names written out as a list and checked by the shared script |
| 0.13.0 | 2026-12-26 | Through-thickness stresses and strain-based failure: enrichment strains in the zig-zag and layerwise ply stresses (R8 Section 3.6), interlaminar stresses from 3D equilibrium (`interlaminar_stress`, R8 Section 3.7), a built-in maximum strain criterion (R9 Section 3.11) and array exposures per failure mode; examples 11 to 15 and published reference cases in V3 and V4. **Breaking:** the old import name `composite_laminate_model` is removed |
| 0.12.0 | 2026-12-17 | Layup derivatives of the transverse shear stiffness (`transverse_shear_derivatives`, R12 Section 3.6) for FSDT (fixed and equilibrium factor) and the CLPT penalty, for anisotropic-section-model's thin-walled Mindlin derivatives |
| 0.11.0 | 2026-12-15 | Material damping: ply loss factors on the material card (`DampingProperties`, `MaterialCard.damping`) and the loss stiffness C'' they give (R1 Section 3.10), for section damping matrices downstream |
| 0.10.0 | 2026-12-12 | The generalised section-model packages: a general anisotropic 3D ply stiffness (`AnisotropicProperties3D`), the full expansion tensor, per-ply through-thickness profiles with an eigenstrain (`ThroughThicknessProfile`) and layup derivatives with respect to ply angle and thickness (R12); plybook named as a consumer, with the hand-off contract in D1 |
| 0.9.0 | 2026-12-10 | The energy-consistent transverse shear stiffness of any stack (`equilibrium_shear_correction`, `FSDTModel("equilibrium")`, R4.13), which gives a sandwich its core's shear; `apply_operating_temperature` deprecated; examples 01 and 04 to 10 |
| 0.8.0 | 2026-12-09 | Material cards without published strengths (`MaterialCard.strength` may be `None`; `require_strength`, `has_strength`); Hashin's finite strength ratio under transverse compression below Yc (FC-001) |
| 0.7.0 | 2026-12-09 | `MaterialStrength` (per-material Tsai–Wu interaction and Puck parameters), `ElasticProperties3D.from_ply_constants`, and the general 3D rotation `ply_axes_3d`, `bond_matrix_3d`, `rotate_stiffness_to_axes`; the public-API snapshot |
| 0.6.0 | 2026-12-05 | The through-thickness theory hierarchy and its element interface (`TheoryKinematics`, `dofs_per_node`, `create_section_model`); laminate compliance, engineering constants, `solve_strains` and `first_ply_failure`; `NavierPlate` and every theory measured against Pagano (V7) |
| 0.5.0 | 2026-12-04 | Tsai–Wu defaults to the textbook interaction F12* = −½ (golden change); Hashin and Puck exposure gradients; the R, V and D manuals |
| 0.4.0 | 2026-12-03 | The documentation site, docstrings, R0–R3; ply recovery, Puck, array exposures and their first gradients |
| 0.3.0 | 2026-11-05 | Tagged while `__version__` said 0.2.0 ([#20](https://github.com/samhughes-fea/laminate-constitutive-model/issues/20)); its contents are listed under 0.4.0 |
| 0.2.0 | 2026-11-05 | The split from composite-laminate-model; NumPy only |

The [changelog](https://github.com/samhughes-fea/laminate-constitutive-model/blob/main/CHANGELOG.md)
has the full notes.
