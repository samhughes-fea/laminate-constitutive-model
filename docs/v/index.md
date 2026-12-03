# V · Validation

The V manual is the evidence that the package computes what the
[R manual](../r/index.md) derives. Each V document evaluates the code against a
closed form, an independent computation or a published solution, states the error
measured and the tolerance asserted, and names the test that keeps the check in CI.
Each R document links to the V document that checks it, and each V document links
back.

## Documents

| Key | Title | Checks | Tests | Status |
|---|---|---|---|---|
| V1 | Ply and laminate closed forms | Q̄ against the invariant form at every angle; ABD of one ply; cross-ply coupling | `test_mechanics.py`, `test_kinematics.py` | Planned |
| V2 | Through-thickness theories | Zig-zag function zero on the faces; shear continuity; layerwise condensing to RZT and projecting to CLPT | `test_kinematics.py` | Planned |
| V3 | Hygrothermal resultants | Coefficients and resultants against numerical integration | `test_hygrothermal.py` | Planned |
| V4 | Failure criteria | Index 1 at each uniaxial strength; Hoffman coefficient; Hashin modes; Puck modes A, B and C | `test_failure_criteria.py` | Planned |
| V5 | Array exposures | Against the scalar criteria and against 1d-fem's results to 1e-12 | `test_ply_exposure.py` | Planned |
| V6 | Pagano's plate and ply recovery | The exact 3D solution; recovered ply stresses | `test_ply_stress_strain.py` | Planned |

Until a document is written, the
[README's verification list](../../README.md#verification)
summarises the checks. The finite-element checks of these laws (Navier, Pagano,
free thermal warping, first-ply failure) are in
[shell-fem](https://github.com/samhughes-fea/shell-fem).
