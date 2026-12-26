# laminate-constitutive-model

[![tests](https://github.com/samhughes-fea/laminate-constitutive-model/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/samhughes-fea/laminate-constitutive-model/actions/workflows/tests.yml)
[![CodeQL](https://github.com/samhughes-fea/laminate-constitutive-model/actions/workflows/codeql.yml/badge.svg?branch=main)](https://github.com/samhughes-fea/laminate-constitutive-model/actions/workflows/codeql.yml)
[![docs](https://github.com/samhughes-fea/laminate-constitutive-model/actions/workflows/docs.yml/badge.svg?branch=main)](https://samhughes-fea.github.io/laminate-constitutive-model/)
[![docs audit](https://github.com/samhughes-fea/laminate-constitutive-model/actions/workflows/doc-audit.yml/badge.svg?branch=main)](https://github.com/samhughes-fea/laminate-constitutive-model/actions/workflows/doc-audit.yml)
[![release](https://img.shields.io/github/v/tag/samhughes-fea/laminate-constitutive-model?label=release&sort=semver)](https://github.com/samhughes-fea/laminate-constitutive-model/releases)
[![python](https://img.shields.io/python/required-version-toml?tomlFilePath=https://raw.githubusercontent.com/samhughes-fea/laminate-constitutive-model/main/pyproject.toml)](pyproject.toml)
[![licence](https://img.shields.io/github/license/samhughes-fea/laminate-constitutive-model?label=licence)](LICENSE)
[![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)](https://github.com/astral-sh/ruff)

`laminate-constitutive-model` is the ply and laminate behaviour of composites, on its
own: no mesh, no solver and no geometry. It needs NumPy alone.

**Documentation: <https://samhughes-fea.github.io/laminate-constitutive-model/>**
(use, theory, validation and development manuals, and the API reference).

- 3D orthotropic and general anisotropic ply materials and a material library, with temperature-dependent properties
- plies and laminates: Q, Q̄ and the stiffness invariants, ABD, offsets
- section stiffness for four through-thickness theories: CLPT, FSDT, refined zig-zag
  (RZT) and layerwise, written as generalised section matrices
- hygrothermal (thermal and moisture) expansion and resultants
- failure criteria: maximum stress, maximum strain, Tsai-Hill, Tsai-Wu, Hashin, Puck and a delamination
  onset check, with a registry for your own, and array exposures for many stress
  states at once
- interlaminar stresses and delamination onset next to a straight free edge
- the same round a circular hole much larger than the laminate is thick
- stresses on both sides of a square ply drop, and the energy of a delamination from it
- energy release rate of an edge delamination by mode, mixed-mode toughness, and onset by
  strength and energy together
- cohesive law of a ply interface: traction, damage and tangent as two plies separate
- Pagano's exact 3D solution for a simply supported cross-ply plate, as a benchmark

It was split out of composite-laminate-model, whose finite elements, solver, meshing
and blade models are now [shell-fem](https://github.com/samhughes-fea/shell-fem).

```
.
├── pyproject.toml                          package metadata (version from __init__)
├── src/
│   └── laminate_constitutive_model/
│       ├── __init__.py                     public API and __version__
│       ├── laminate_materials_3d.py        ElasticProperties3D, StrengthProperties3D, 3D Bond rotations
│       ├── laminate_materials.py           MaterialCard, MaterialRepository / MaterialLibrary
│       ├── laminate_hygrothermal.py        HygrothermalProperties/State, HygrothermalEngine (N_ht, M_ht)
│       ├── laminate_hygrothermal_profile.py ThroughThicknessProfile: per-ply profiles and eigenstrain
│       ├── laminate_damping.py             DampingProperties: ply loss factors, loss stiffness
│       ├── laminate_mechanics.py           Ply (Q, Q_s, Q_bar, Q_bar_s), Laminate, Reuter transforms
│       ├── laminate_temperature.py         TemperatureDependentMaterial
│       ├── laminate_kinematics.py          integrate_abd; CLPT, FSDT, RZT, layerwise section matrices
│       ├── laminate_theories.py            the theories by name, in hierarchy order (create_section_model)
│       ├── laminate_analysis.py            compliance, engineering constants, load solve, first-ply failure
│       ├── laminate_interlaminar.py        interlaminar stresses from 3D equilibrium
│       ├── laminate_derivatives.py         layup derivatives: ply angle and thickness
│       ├── laminate_failure_criteria.py    Max stress and strain, Tsai-Hill, Tsai-Wu, Hashin, Puck, delamination; registry
│       ├── laminate_ply_exposure.py        the criteria over arrays of stress states, as exposures
│       ├── laminate_free_edge.py           FreeEdge: interlaminar stresses at a free edge
│       ├── laminate_edge_delamination.py   DelaminatedEdge: energy release rate of an edge delamination
│       ├── laminate_edge_onset.py          coupled_delamination_onset: strength and energy together
│       ├── laminate_hole.py                CircularHole: stresses round a circular hole
│       ├── laminate_ply_drop.py            PlyDrop: stresses at a square ply drop
│       ├── laminate_fracture.py            InterlaminarToughness and the Benzeggagh-Kenane law
│       ├── laminate_cohesive.py            CohesiveLaw: traction against separation of a ply interface
│       ├── laminate_elasticity_3d.py       PaganoPlate: exact 3D cross-ply solution
│       └── laminate_navier.py              NavierPlate: the theories on Pagano's plate
├── docs/                                   the manual and API reference (the Pages site)
├── examples/                               worked examples with figures (see examples/README.md)
└── tests/                                  pytest suite
```

## Install

The package is not on PyPI yet. From a clone:

```bash
pip install -e .             # NumPy only
pip install -e ".[examples]" # + matplotlib for the examples
pip install -e ".[dev]"      # + pytest, build and twine
pytest                       # run the test suite
```

Python 3.11 or newer.

### Related packages

| Package | Holds | Depends on |
| --- | --- | --- |
| **laminate-constitutive-model** (this one) | materials, plies, laminates, ABD and the kinematic theories' section stiffness, hygrothermal resultants, failure criteria | numpy |
| [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) | blade and section geometry: airfoils, stations, 40 structural layouts, wall midlines and cells | numpy, shapely, numba |
| [shell-fem](https://github.com/samhughes-fea/shell-fem) | shell and solid elements, solver, stress recovery, Gmsh, CalculiX and Nastran kernels, blade shell models | this package and the geometry kernel |
| [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) | thin-walled beam-section theory: 6 × 6 and 7 × 7 section stiffness, restrained torsion, GBT | this package |

This package imports nothing from the others (`tests/test_import_boundary.py` checks
it). The old import name `composite_laminate_model` is gone; [U6](docs/u/U6_stability.md)
lists what replaces it.

## Quick start

```python
import numpy as np
from laminate_constitutive_model import (
    HashinCriterion, Laminate, create_default_library, integrate_abd, ply_stress_strain,
)

card = create_default_library().get("T300/5208")
laminate = Laminate.from_angles(card, [0, 45, -45, 90, 90, -45, 45, 0], ply_thickness=0.25e-3)

ABD = integrate_abd(laminate)                     # 6 x 6 [A B; B D]
N = np.array([200e3, 0.0, 0.0])                   # Nx = 200 kN/m
eps0 = np.linalg.solve(ABD[:3, :3], N)            # symmetric laminate: no curvature
plies = ply_stress_strain(laminate, eps0, [0.0, 0.0, 0.0], positions=("mid",))
for k, angle, stress in zip(plies.ply_index, [p.angle for p in laminate.plies], plies.stress_global):
    print(k, angle, stress / 1e6)
```

![Failure envelopes of a T300/5208 ply under four criteria](examples/01_failure_envelopes/figures/failure_envelopes.png)

## Conventions

Units, material axes, Voigt order, ply angles, stacking and shear vectors are in
[U4 · Conventions, defaults and errors](https://samhughes-fea.github.io/laminate-constitutive-model/u/U4_conventions.html).

## Theory notes

- **Q̄ transform.** `Q̄ = T⁻¹ Q R T R⁻¹`, where R is the Reuter matrix. The tests check it against the Tsai–Pagano invariant form at every angle.
- **CLPT.** The section has no transverse shear flexibility; shell-fem's C0 elements impose it with a penalty shear stiffness (1000 × Σ Q̄_s h).
- **FSDT.** A_s = k Σ Q̄_s h with k = 5/6.
- **Refined zig-zag (RZT).** u(z) = u0 + z·β + φ(z)·ψ, with the zig-zag function φ built from the ply shear moduli (Tessler, Di Sciuva and Gherlone). In shell-fem the amplitudes ψ are extra nodal DOFs. `RefinedZigZagModel(condensed=True)` ties ψ to the mean shear instead (6 DOFs per node, shear stiffness A_s = hG).
- **Layerwise.** Each internal interface carries its own in-plane displacement (hat functions in z), optionally with sub-layers inside each ply. `LayerwiseModel(condensed=True)` condenses them out into a 6-DOF section.
- **Generalised sections.** Every theory is written as ε(z) = E(z)·e and γ(z) = G(z)·s, with section matrices ∫EᵀQ̄E dz and ∫GᵀQ̄sG dz, so every theory gives its section stiffness the same way and shell-fem's elements share one formulation.

## Verification

The test suite includes:

- the Q̄ transform against the Tsai–Pagano invariant form at every angle;
- ABD against the closed form for one orthotropic ply and the coupling terms of
  cross-ply and symmetric stacks;
- the RZT and layerwise sections: zig-zag functions that vanish on the faces, shear
  stress continuous across interfaces, layerwise condensing to RZT and projecting
  back to the CLPT ABD;
- hygrothermal expansion coefficients and resultants against numerical integration;
- every failure criterion giving an index of 1 at each uniaxial strength, the Hoffman
  interaction coefficient, and Hashin's modes and 2D matrix-compression formula.
- Puck's plane-stress modes A, B and C against their closed forms, and the array
  exposures against the scalar criteria and against 1d-fem's results to 1e-12.

The finite-element checks of these laws (Navier, Pagano, free thermal warping,
first-ply failure, CalculiX) live with the elements in
[shell-fem](https://github.com/samhughes-fea/shell-fem).

## License

MIT; see [LICENSE](LICENSE).
