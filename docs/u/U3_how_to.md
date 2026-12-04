# U3 · How-to guides

Short recipes for common tasks. Each assumes

```python
import numpy as np
from laminate_constitutive_model import *

library = create_default_library()
card = library.get("T300/5208")
laminate = Laminate.from_angles(card, [0, 90, 90, 0], ply_thickness=0.25e-3)
```

## Define a material card

Give the nine 3D elastic constants (or use a factory), the strengths, and optionally
the expansion coefficients, then register the card in a library.

```python
elastic = ElasticProperties3D.transversely_isotropic(135e9, 9.5e9, 0.3, 5.0e9, 0.45)
strength = StrengthProperties3D(Xt=2000e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=80e6)
expansion = HygrothermalProperties(alpha1=-0.3e-6, alpha2=28e-6, beta1=0.0, beta2=0.4)
my_card = MaterialCard("my-cfrp", elastic, strength, expansion, density=1550.0)
library.register(my_card)
```

`transversely_isotropic(E1, E2, v12, G12, v23)` sets E3 = E2, G13 = G12 and
G23 = E2 / (2(1 + v23)). Constants that give a compliance matrix that is not
positive definite raise `ValueError`. Strengths are positive magnitudes; the
through-thickness strengths default to Zt = Yt, Zc = Yc and S13 = S23 = S12.
Registering a name twice raises `DuplicateMaterialError` unless `overwrite=True`.

## Use temperature-dependent properties

Tabulate cards at two or more temperatures; properties are interpolated linearly
between them.

```python
hot = card.with_elastic(card.elastic.with_updates(E2=8.0e9))
table = TemperatureDependentMaterial({20.0: card, 80.0: hot})
card_50 = table.at_temperature(50.0)                     # E2 = 9.15 GPa
laminate_80 = laminate_at_temperature(laminate, {"T300/5208": table}, 80.0)
```

Outside the tabulated range `at_temperature` raises `ValueError`; pass
`extrapolate=True` to hold the end cards instead.

## Apply a temperature or moisture change

```python
state = HygrothermalState(delta_temperature=-150.0)       # cool-down from cure, K
N_ht, M_ht = HygrothermalEngine().resultants(laminate, state)
```

`N_ht` and `M_ht` are the equivalent resultants [R7]: add them to the mechanical
resultants before solving for ε⁰ and κ, then pass `state=state` to
`ply_stress_strain` so the free expansion is taken off the mechanical strain.
`delta_moisture` is a change in moisture content (mass fraction), and the gradient
fields give a linear variation through the thickness.

## Choose a through-thickness theory

Every theory returns the same `SectionStiffness`: the 6 × 6 ABD and the 2 × 2
transverse shear stiffness A_s.

```python
for model in (CLPTModel(), FSDTModel(), RefinedZigZagModel(), LayerwiseModel()):
    section = model.section_stiffness(laminate)
    print(model.name, section.shear[0, 0])
```

| Theory | Use when | Notes |
|---|---|---|
| `CLPTModel` | thin laminates, in-plane and bending response | A_s is a penalty (1000 × Σ Q̄_s h) that enforces zero shear |
| `FSDTModel` | moderately thick laminates | A_s = k Σ Q̄_s h, k = 5/6 by default |
| `RefinedZigZagModel` | thick or strongly heterogeneous stacks | zig-zag amplitudes as extra DOFs; `condensed=True` gives a 6-DOF section |
| `LayerwiseModel` | interface-level shear and transverse stress | `sublayers` refines each ply; `condensed=True` gives a 6-DOF section |

The enriched theories also return `generalized_section(laminate)` with the larger
matrices that a shell element needs [R4 to R6].

## Find the first-ply failure load of a laminate

```python
state = HygrothermalState(delta_temperature=-150.0)        # cool-down after cure
fpf = first_ply_failure(laminate, N=[300e3, 0.0, 0.0], M=[0.0, 0.0, 0.0],
                        criterion="tsai_wu", state=state)
fpf.load_factor, fpf.margin, fpf.ply_index, fpf.position, fpf.mode
```

The applied `N` and `M` are multiplied by `load_factor` and the `state` is not, so
the residual stress of the cool-down is counted once. `load_factors` holds the
factor of every ply and position, and `stress_material` the stress at the critical
point at failure. Use `solve_strains(laminate, N, M, state=state)` for the strains
alone, `laminate_compliance` for abd = ABD⁻¹, and `membrane_constants` or
`bending_constants` for Ex, Ey, Gxy, νxy and the coupling coefficients [R3, R9].

## Evaluate one criterion, or add your own

```python
criterion = create_criterion("tsai_wu")
result = criterion.evaluate([300e6, 20e6, 0.0, 0.0, 0.0, 10e6], card.strength)
result.index, result.strength_ratio, result.mode
```

The stress is in material axes, plane `[σ11, σ22, τ12]` or 3D Voigt
`[σ11, σ22, σ33, τ23, τ13, τ12]`. `available_criteria()` lists the names. To add a
criterion, subclass `FailureCriterion`, return a `FailureResult`, and register it:

```python
class FibreStrain(FailureCriterion):
    name = "fibre_strain"

    def evaluate(self, stress, strength):
        s1 = float(np.asarray(stress, float)[0])
        index = abs(s1) / (strength.Xt if s1 >= 0 else strength.Xc)
        mode = FailureMode.FIBER_TENSION if s1 >= 0 else FailureMode.FIBER_COMPRESSION
        return FailureResult(self.name, index, 1.0 / index if index else np.inf, mode)

register_criterion("fibre_strain", FibreStrain)
```

## Evaluate many stress states at once

The array exposures take stresses of shape `(..., 6)` and return arrays of the same
leading shape, so a whole laminate, a whole load history or a whole model is one
call.

```python
stresses = np.random.default_rng(0).normal(0.0, 50e6, size=(1000, 8, 6))
out = ply_exposures(stresses, card.strength)
out["exposure"].shape     # (1000, 8)
```

`max_stress_exposure`, `tsai_wu_exposure`, `hashin_exposure` and `puck_exposure`
give one criterion each. The exposure is 1 / strength ratio, so it scales linearly
with the load.

## Differentiate an exposure with respect to the stress

A design sensitivity of a ply exposure splits into a ply part, `df/dσ`, and a model
part, `dσ/dp`, which a section or shell model supplies. This package gives the ply
part:

```python
out = ply_exposure_gradients(stresses, card.strength)
out["tsai_wu_gradient"].shape        # (1000, 8, 6), in 1/Pa
dsigma_dp = np.zeros_like(stresses)  # from the model, for one design parameter
df_dp = np.einsum("...i,...i->...", out["tsai_wu_gradient"], dsigma_dp)
```

All four criteria have a gradient (`GRADIENT_CRITERIA`), and each also has its own
function (`max_stress_exposure_gradient`, `tsai_wu_exposure_gradient`,
`hashin_exposure_gradient`, `puck_exposure_gradient`). Tsai-Wu is smooth, so its
gradient is exact for any non-zero state. The other three are maxima over components,
modes or (Puck) action planes: their gradients are exact while the governing one stays
the same, and `out["<criterion>_mode_gap"]`, the relative distance to the nearest
switch, warns when it is about to change. Puck's gradient is taken at the fracture
angle by the envelope theorem, after refining that angle by Newton steps, so its
exposure here can exceed `puck_exposure`'s by about 1e-8 relative.
Every exposure is degree-one homogeneous, so
`gradient · σ = exposure`; the gradient of a zero state is returned as zero.
