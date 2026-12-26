# laminate_constitutive_model

The package: ply and laminate constitutive behaviour, on NumPy alone. Import every
public name from the package itself; the module paths are internal.

```python
from laminate_constitutive_model import Laminate, create_default_library, integrate_abd
```

| Module | Holds | Theory |
|---|---|---|
| `laminate_materials_3d.py` | `ElasticMaterial3D` protocol, `ElasticProperties3D`, `AnisotropicProperties3D`, `StrengthProperties3D`, 3D rotations | R1 |
| `laminate_materials.py` | `MaterialCard`, `MaterialLibrary`, `create_default_library` | R1 |
| `laminate_mechanics.py` | `Ply`, `Laminate`, Q̄ transforms and invariants | R2, R3 |
| `laminate_theories.py` | theory registry: `create_section_model`, `available_section_models` in hierarchy order | R11 |
| `laminate_kinematics.py` | `integrate_abd`, `ply_stress_strain`, CLPT, FSDT, RZT and layerwise models | R3 to R6, R8 |
| `laminate_interlaminar.py` | `interlaminar_stress`: transverse shear and σz from 3D equilibrium | R8 |
| `laminate_hygrothermal.py` | `HygrothermalProperties`, `HygrothermalState`, `HygrothermalEngine`, `ThroughThicknessState` | R7 |
| `laminate_hygrothermal_profile.py` | `ThroughThicknessProfile`, `PlyProfile` (per-ply polynomial states with eigenstrain) | R7 |
| `laminate_temperature.py` | `TemperatureDependentMaterial` | R7 |
| `laminate_failure_criteria.py` | the criteria and their registry | R9 |
| `laminate_ply_exposure.py` | array exposures | R9 |
| `laminate_elasticity_3d.py` | `PaganoPlate` | R10 |
| `laminate_free_edge.py` | `FreeEdge`: stresses and delamination onset at a free edge | R13 |
| `laminate_edge_delamination.py` | `DelaminatedEdge`: energy release rate of an edge delamination | R14 |
| `laminate_fracture.py` | `InterlaminarToughness`, `benzeggagh_kenane` | R14 |
| `laminate_cohesive.py` | `CohesiveLaw`: traction against separation of a ply interface | R18 |
| `stage_log.py` | wall-clock stage reports (internal) | |

Manual: <https://samhughes-fea.github.io/laminate-constitutive-model/>; the API
reference is generated from the docstrings
([U5](https://samhughes-fea.github.io/laminate-constitutive-model/api/index.html)).
