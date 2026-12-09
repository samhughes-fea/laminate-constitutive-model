# 10 · Plug in your own criterion or theory

The package looks up failure criteria and laminate theories by name, in two
registries. Anything you register there is used exactly as a built-in is:
`first_ply_failure` and the exposures take the new criterion's name, and
`create_section_model` and the theory hierarchy take the new theory's. This
example adds one of each: a maximum strain criterion, and classical laminated
plate theory written from scratch.

![First-ply failure envelopes in Nx–Ny for the built-in maximum stress criterion and a registered maximum strain criterion](figures/plug_in_your_own.png)

## The model

| Item | Value |
|---|---|
| Material | T300/5208 from `create_default_library()` |
| Laminate | [0/45/−45/90]s, 8 plies of 0.125 mm (h = 1 mm), as in example 06 |
| Criterion | Maximum strain, allowables = strength / modulus: $X_t/E_1$, $Y_t/E_2$, $S_{12}/G_{12}$ and so on |
| Theory | CLPT: ABD summed over the plies, shear-rigid by a penalty of 1000 × Σ $\bar Q_s h$ |

```bash
python examples/10_plug_in_your_own/plug_in_your_own.py
```

## Walkthrough

A criterion subclasses `FailureCriterion`, sets `name` and implements `evaluate`,
which gets the stress in material axes and the ply strengths and returns a
`FailureResult`. A criterion is not given the ply's elastic constants, so a
strain-based one carries them; the registry takes any zero-argument callable, and
a lambda binds them:

```python
class MaximumStrainCriterion(FailureCriterion):
    name = "MaxStrain"

    def __init__(self, elastic):
        self.elastic = elastic

    def evaluate(self, stress, strength):
        e = self.elastic.compliance_matrix() @ stress    # [e1, e2, e3, g23, g13, g12]
        ...                                              # each strain over its allowable
        return FailureResult(self.name, index, 1.0 / index, mode, mode_indices)

register_criterion("max_strain", lambda: MaximumStrainCriterion(card.elastic))
first_ply_failure(laminate, N=[300e3, 0, 0], criterion="max_strain")
```

Because the lambda binds one card, this criterion is right for laminates of that
one material. A built-in maximum strain criterion, which takes the constants from
each ply, is planned in #37.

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

- **Where they agree.** Under compression and along the shear-governed edges both
  criteria give the same load: there the governing ply strain is $\tau_{12}/G_{12}$
  or a single stress over a single modulus, and the two allowables coincide.
- **Biaxial tension (upper right).** Maximum strain allows about 380 N/mm against
  300. Under $N_x = N_y$ each ply's transverse stress is partly cancelled, in
  strain, by the Poisson contraction from its fibre stress, so the transverse
  strain is lower than $\sigma_2/E_2$.
- **Tension–compression (lower right).** The Poisson strain now adds, and the
  90° plies fail in transverse tension at 209 N/mm under $N_x = -N_y$, where
  maximum stress gives 255 N/mm in shear.

The script also prints the governing ply and mode for five load cases, the two
registries' contents, and that the copied theory has 6 DOFs per node like CLPT.

**Reference checks.** The max-strain first-ply $N_x$ equals the hand calculation
from the stiffness invariants: every ply has the same strain, so the first ply
strain to reach its allowable gives the load. The copied theory's A, B, D and A_s
equal the built-in CLPT's to round-off.

The criteria are derived in [R9](../../docs/r/R9_failure.md) and the
theory interface in [R11](../../docs/r/R11_theory_hierarchy.md).
