# U6 · Stability, deprecation and migration

## What is public

The public API is the names in `laminate_constitutive_model.__all__`, which are the
names the package's `__init__.py` imports and the names in the
[API reference](../api/index.md). A module path such as
`laminate_constitutive_model.laminate_kinematics` and any name that starts with an
underscore are internal and may change without notice. Import from the package:

```python
from laminate_constitutive_model import Laminate, integrate_abd
```

## Versions and deprecation

The package is before 1.0, released as 0.x tags. A public name is deprecated for at
least one release, with a `DeprecationWarning` that names its replacement, before it
is removed; a removal is listed under **Removed** in the
[changelog](../../CHANGELOG.md).
The shared rules are in
[API stability](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/api-stability.md)
and [versioning](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/versioning.md).

## Currently deprecated

| Name | Since | Replacement | Removed in |
|---|---|---|---|
| The package name `composite_laminate_model` | 0.2.0 | `laminate_constitutive_model` | the next minor release |
| `apply_operating_temperature` | 0.9.0 | `shell_fem.apply_operating_temperature`, or `laminate_at_temperature` per element | a later minor release |

## Migrating from composite_laminate_model

composite-laminate-model was split in two at 0.2.0. The ply and laminate behaviour
is this package; the finite elements, solver, meshing and blade models are
[shell-fem](https://github.com/samhughes-fea/shell-fem).

| Before | After |
|---|---|
| `from composite_laminate_model import Laminate` | `from laminate_constitutive_model import Laminate` |
| `composite_laminate_model.laminate_mechanics` | `laminate_constitutive_model` (import from the package) |
| `FEAMesh`, `BladeBuilder` and the other finite-element names | `shell_fem` |

The old name still imports and re-exports this package and its modules, with a
`DeprecationWarning`; it holds no code of its own.
