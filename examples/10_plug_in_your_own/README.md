# 10 · Plug in your own criterion or theory

The package looks up failure criteria and laminate theories by name, in two
registries. Anything you register there is used exactly as a built-in is:
`first_ply_failure` takes the new criterion's name, and `create_section_model` and
the theory hierarchy take the new theory's. This example adds one of each: a
design limit on the fibre strain, and classical laminated plate theory written
from scratch.

![First-ply failure envelopes in Nx–Ny for the built-in maximum stress and maximum strain criteria and a registered fibre strain limit](figures/plug_in_your_own.png)

## The model

| Item | Value |
|---|---|
| Material | T300/5208 from `create_default_library()` |
| Laminate | [0/45/−45/90]s, 8 plies of 0.125 mm (h = 1 mm), as in example 06 |
| Criterion | Fibre strain limit: $\lvert\varepsilon_1\rvert \le 3000$ µε in every ply |
| Theory | CLPT: ABD summed over the plies, shear-rigid by a penalty of 1000 × Σ $\bar Q_s h$ |

```bash
python examples/10_plug_in_your_own/plug_in_your_own.py
```

## Walkthrough

Laminates sized for damage tolerance are often held to a design strain well below
the ply's failure strain. That rule is not built in, and it takes a few lines to add.

A criterion subclasses `FailureCriterion`, sets `name` and implements `evaluate`,
which gets the stress in material axes and the ply strengths and returns a
`FailureResult`. The strengths do not include the ply's elastic constants, which a
strain needs. For that, override `for_material`: `first_ply_failure` calls it for
every ply and uses the criterion it returns. The registry takes any zero-argument
callable, and a lambda binds the limit:

```python
class FibreStrainLimit(FailureCriterion):
    name = "FibreStrainLimit"

    def __init__(self, limit, elastic=None):
        self.limit, self.elastic = limit, elastic

    def for_material(self, material):                    # called for each ply
        return FibreStrainLimit(self.limit, material.elastic)

    def evaluate(self, stress, strength):
        e1 = self.elastic.compliance_matrix()[0] @ stress
        index = abs(e1) / self.limit
        ...
        return FailureResult(self.name, index, 1.0 / index, mode, mode_indices)

register_criterion("fibre_strain_limit", lambda: FibreStrainLimit(3000e-6))
first_ply_failure(laminate, N=[300e3, 0, 0], criterion="fibre_strain_limit")
```

Each ply gets its own constants, so the criterion also holds for a hybrid laminate.
The built-in `MaximumStrainCriterion` (`"max_strain"`) works the same way. A
criterion that needs only the stress and the strengths can leave `for_material` out.

A theory subclasses `SectionModel`. A 6-DOF theory needs only `abd_matrix` and
`transverse_shear_matrix`; `section_stiffness`, `generalized_section` and
`dofs_per_node` come with the base class. A `TheoryKinematics` record places it in
the hierarchy: the built-in ranks are 10 (CLPT), 20, 30 and 40, so rank 11 lists
the copy just after CLPT:

```python
class MyCLPT(SectionModel):
    name = "My CLPT"
    kinematics = TheoryKinematics(rank=11, family="equivalent single layer", ...)

    def abd_matrix(self, laminate):
        ...                                   # sum of Q̄ (z1 - z0), Q̄ (z1² - z0²)/2, Q̄ (z1³ - z0³)/3

    def transverse_shear_matrix(self, laminate):
        return self.penalty * sum(p.Q_bar_s * p.thickness for p in laminate.plies)

register_section_model("my-clpt", MyCLPT)
available_section_models()    # ['clpt', 'my-clpt', 'fsdt', 'rzt', 'layerwise']
```

Both registries refuse a name that is taken unless you pass `overwrite=True`.

## Reading the figure

- **The strain limit (green)** is a parallelogram inside both built-in envelopes for
  most loads. Its sides are the 0° and 90° plies reaching ±3000 µε; the ±45° plies,
  whose fibre strain is the mean of the two, govern only at the biaxial corners.
  It is symmetric in tension and compression because the limit is.
- **Maximum stress and maximum strain agree** where in-plane shear governs, as under
  $N_x$ compression: the shear strain is $\tau_{12}/G_{12}$, so the two ratios are the
  same.
- **Biaxial tension (upper right).** Maximum strain allows 384 N/mm against 299 for
  maximum stress. Under $N_x = N_y$ each ply's transverse strain is reduced by the
  Poisson contraction from its fibre stress, so it is lower than $\sigma_2/E_2$.
- **Tension–compression (lower right).** The Poisson strain now adds, and the
  90° plies fail in transverse tension at 209 N/mm under $N_x = -N_y$, where
  maximum stress gives 255 N/mm in shear.

The script also prints the governing ply and mode for five load cases, the two
registries' contents, and that the copied theory has 6 DOFs per node like CLPT.

**Reference checks.** The strain limit's first-ply $N_x$ equals the hand calculation
from the stiffness invariants: every ply has the same strain, and under $N_x$ the 0°
plies' fibre strain is the largest. The copied theory's A, B, D and A_s
equal the built-in CLPT's to round-off.

The criteria are derived in [R9](../../docs/r/R9_failure.md) and the
theory interface in [R11](../../docs/r/R11_theory_hierarchy.md).
