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
positive definite raise `ValueError`; so does an isotropic Poisson's ratio of
exactly 0.5. Strengths are positive magnitudes; the
through-thickness strengths default to Zt = Yt, Zc = Yc and S13 = S23 = S12.
Registering a name twice raises `DuplicateMaterialError` unless `overwrite=True`.

## Give a ply a general 6 × 6 stiffness

When nine constants are not enough (a homogenised block of plies, a skewed fabric, a
measured stiffness), give the matrix itself, in material axes and Voigt order
[11, 22, 33, 23, 13, 12]:

```python
C = rotate_stiffness_3d(card.elastic.stiffness_matrix(), 30.0)   # any symmetric positive-definite C
law = AnisotropicProperties3D(C)                                 # or .from_compliance(S)
is_orthotropic(C), is_monoclinic_z(C)                            # (False, True)
general = MaterialCard("general", law, None)
A = integrate_abd(Laminate([Ply(general, 1e-3, angle=15.0)]))[:3, :3]
```

- A `Ply` needs a stiffness that is monoclinic about the laminate normal, and raises
  `ValueError` otherwise. `PaganoPlate` and `NavierPlate` need an orthotropic one.
- Strengths are read in the axes of `C`. For an orthotropic ply at an angle, keep the
  card in fibre axes and turn the `Ply`; a turned `C` with the fibre strengths gives
  the right stiffness and the wrong failure load.

See [example 15](../examples/15_general_stiffness.md) and [R1, Section 3.9](../r/R1_materials.md).

## Add damping to a ply

Put loss factors on the card, one per modulus in material axes. They do not depend on
frequency.

```python
from dataclasses import replace

damping = DampingProperties.transversely_isotropic(eta_fibre=0.0015, eta_transverse=0.010, eta_shear=0.014)
damped = replace(card, damping=damping)
damped.loss_stiffness()                                    # C'' (6 x 6), material axes
Q_loss = damping.loss_reduced_stiffness(damped.elastic)    # Q'' (3 x 3), plane stress
```

`C''` and `Q''` turn with the ply angle as `C` and `Q` do. This package stops at the
ply, so sum over the plies for a laminate. The loss factor for a curvature `kappa` is
the ratio of the two energies:

```python
D_loss = sum(transform_reduced_stiffness(Q_loss, ply.angle) * (zt**3 - zb**3) / 3
             for ply, (zb, zt) in zip(laminate.plies, laminate.ply_bounds()))
D = integrate_abd(laminate)[3:, 3:]
kappa = np.linalg.solve(D, [1.0, 0.0, 0.0])
eta = (kappa @ D_loss @ kappa) / (kappa @ D @ kappa)
```

This form is for a symmetric laminate. A card with no `damping` is undamped and gives
a zero loss stiffness. See [example 13](../examples/13_ply_damping.md) and
[R1, Section 3.10](../r/R1_materials.md).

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

## Describe a profile through the thickness, or cure shrinkage

When the field is not linear through the laminate, give it ply by ply, bottom to top.
A number is uniform in the ply. A sequence holds the coefficients of 1, ζ, ζ², …, with
ζ from −1 at the bottom of the ply to +1 at its top.

```python
moisture = ThroughThicknessProfile.per_ply(moisture=[0.0, 0.001, [0.004, 0.002], [0.008, 0.002, -0.0005]])
cool = ThroughThicknessProfile.per_ply(temperature=[-150.0] * 4)
cure = ThroughThicknessProfile.per_ply(eigenstrain=[[0.0, -0.001, -0.001, 0.0, 0.0, 0.0]] * 4)
profile = cool + cure + moisture
eps0, kappa = solve_strains(laminate, state=profile)
stress = ply_stress_strain(laminate, eps0, kappa, state=profile).stress_material
```

- An eigenstrain is any free strain that is not hygrothermal, as a 6-vector in material
  axes with engineering shear.
- A profile goes wherever a `HygrothermalState` goes, `first_ply_failure` included,
  which holds it fixed while the load is scaled.
- `ThroughThicknessProfile.from_state(state, laminate)` converts a linear state, so
  that it can be added to a profile.
- There is no callable form. Fit a polynomial in each ply; a least-squares (Legendre)
  projection keeps the resultants of the original field exactly
  ([example 11](../examples/11_through_thickness_profiles.md)).
- The profile stretches with a ply whose thickness changes; a `HygrothermalState` stays
  in place [R7, R12].

## Choose a through-thickness theory

The four theories form one hierarchy: each can represent every displacement field of
the one before it [R11]. Create one by name; `available_section_models()` lists the
names in that order.

```python
available_section_models()          # ['clpt', 'fsdt', 'rzt', 'layerwise']
for name in available_section_models():
    model = create_section_model(name)
    section = model.section_stiffness(laminate)
    print(model.name, model.dofs_per_node(laminate), section.shear[0, 0])
```

| Theory | Name | Fields per node | Adds | Use when |
|---|---|---|---|---|
| `CLPTModel` | `"clpt"` | 6 | the base: membrane and bending, zero shear (a penalty) | thin laminates, in-plane and bending response |
| `FSDTModel` | `"fsdt"` | 6 | transverse shear, A_s = k Σ Q̄_s h with k = 5/6 | moderately thick laminates |
| `RefinedZigZagModel` | `"rzt"` | 8 | a ply-wise zig-zag in u; continuous shear stress, no k | thick or strongly heterogeneous stacks, sandwich |
| `LayerwiseModel` | `"layerwise"` | 6 + 2 (N − 1) | an independent in-plane displacement on each interface | interface-level shear, few plies |

Options go to the constructor: `create_section_model("rzt", condensed=True)` and
`create_section_model("layerwise", condensed=True)` give a 6-field section with the
richer theory's shear stiffness; `sublayers=n` splits each layerwise ply. Each class's
`kinematics` attribute states its displacement field, shear strain and rank.

## Get the shear stiffness of a sandwich right

The default factor, k = 5/6, is for a homogeneous section. With stiff faces on a soft core
it can overstate the shear stiffness many times. Ask for the factor from equilibrium:

```python
foam = MaterialCard("foam", ElasticProperties3D.isotropic(105e6, 0.31), None)
sandwich = Laminate([Ply(card, 1e-3), Ply(foam, 20e-3), Ply(card, 1e-3)])
A_s = FSDTModel("equilibrium").transverse_shear_matrix(sandwich)     # order [yz, xz]
k_yz, k_xz = equilibrium_shear_correction(sandwich)                  # 0.108, 0.058
```

By name it is `create_section_model("fsdt", shear_correction="equilibrium")`. In
[example 14](../examples/14_sandwich_shear.md) it brings the deflection of a sandwich
plate from a fifth of the exact value to within 1 %, at a span of ten thicknesses. It
corrects the stiffness, not the shear stress FSDT recovers [R4].

It gives 5/6 again for one material at one angle, or at ±θ. A solid stack of other mixed
angles gets its own factors: 0.71 and 0.68 for T300/5208 [0/90/90/0]. Example 14 has its
faces at 0°. No check against an exact solution covers angled plies, so compare with
another theory where their shear stiffness matters.

## Use a theory in a shell element

A shell element needs only the `SectionModel` interface, never the class behind it
[R11]:

```python
model = create_section_model("rzt")
n_dofs = model.dofs_per_node(laminate)         # 6 + 2 m
if n_dofs == 6:
    section = model.section_stiffness(laminate)    # ABD (6 x 6), A_s (2 x 2)
else:
    general = model.generalized_section(laminate)  # C_ee, C_ss, basis
```

`general.C_ee` and `general.C_ss` act on the strain measures of (R4.3) and (R4.4);
their leading blocks are ABD and the uncorrected shear stiffness. Two elements may
share the extra fields at a node only when their `general.basis.signature` values
are equal. Quadrilateral and triangular element formulations belong to the shell
element, not to this package.

To add a theory, subclass `KinematicModel`, set `name` and `kinematics`, implement
`abd_matrix`, `transverse_shear_matrix` and, for extra fields, `enrichment`, then
`register_section_model("my-theory", MyTheory)`.

## Recover ply stresses from a zig-zag or layerwise solution

The full RZT and layerwise theories carry extra in-plane strain, so ε⁰ and κ alone do
not give their ply stresses [R8]. Pass the section and the gradients of its extra
fields at the same point, one row `[a_x,x, a_x,y, a_y,x, a_y,y]` per function:

```python
general = create_section_model("rzt").generalized_section(laminate)
plies = ply_stress_strain(laminate, eps0, kappa, section=general, grad_a=grad_a)
```

`grad_a` has shape `(general.n_functions, 4)`, in the order of `general.C_ee` after ε⁰
and κ. Leaving it out raises `ValueError`. CLPT, FSDT and the condensed theories have
no extra fields and need neither argument.

## Check for delamination between plies

Interlaminar stresses come from 3D equilibrium, so they need the in-plane gradients of
the solution [R8]. From a plate or shell solution, give the gradients of
R = [Nx, Ny, Nxy, Mx, My, Mxy], and the second gradients if you need σz:

```python
dR_dx = np.array([0.0, 0.0, 0.0, 2.0e3, 0.0, 0.0])       # Mx,x = 2 kN/m
dR_dy = np.zeros(6)
d2R_dx2 = np.array([0.0, 0.0, 0.0, -50e3, 0.0, 0.0])     # Mx,xx = -50 kPa
out = interlaminar_stress_from_resultants(laminate, dR_dx, dR_dy, d2R_dx2=d2R_dx2,
                                          d2R_dxdy=np.zeros(6), d2R_dy2=np.zeros(6))
out.integrated_top                                       # [50e3, 0, 0]: the load on the top face

eps0, kappa = solve_strains(laminate, M=[20.0, 0.0, 0.0])
stress = out.with_in_plane(ply_stress_strain(laminate, eps0, kappa).stress_material)
delamination = DelaminationOnsetCriterion()
worst = max(delamination.evaluate(s, card.strength).index for s in stress)
```

- **Check `integrated_top` first.** The integration starts from the bottom face and does
  not know the load. If the top values are far from the applied `[σz, τyz, τxz]`, the
  gradients are not in equilibrium. Passing `top=` closes a small gap; it does not repair
  poor gradients.
- **Strain gradients** go to `interlaminar_stress`, which also takes the `section` of the
  full zig-zag and layerwise theories. For thick laminates those are more accurate.
- **Only the shear forces are known:** use `dR_dx = [0, 0, 0, Qx, 0, 0]` and
  `dR_dy = [0, 0, 0, 0, Qy, 0]`. This is an approximation, up to about 24 % out on the
  plates of [V6](../v/V6_pagano_recovery.md), thin ones included.
- **Without second gradients** `sigma_z` is `None`, and `with_in_plane` raises rather than
  let a missing peel stress pass as zero.
- Do not use it within about one thickness of a free edge, a hole or a ply drop. At a free
  edge, use `FreeEdge` (below).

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

## Check a free edge for delamination

```python
strain, curvature = solve_strains(laminate, N=[300e3, 0.0, 0.0])
edge = FreeEdge(laminate, edge_angle=0.0)                  # solved once per laminate and edge
field = edge.solve(strain, curvature)                      # once per load case
onset = field.delamination(averaging_distance=0.25e-3)     # yours: fitted to test data
onset.strength_ratio, onset.critical_interface
```

`edge_angle` is the direction of the edge from the laminate's x axis, with the laminate on
its left. From a shell model, pass the strain and curvature of the elements next to the
edge. The stress at the edge itself is infinite in linear elasticity, so only averages over
a distance mean anything; the distance is a property of the material system and has no
default [R13]. `field.interface_stress(distance, average=True)` gives the stresses
themselves. For averages over less than a quarter of a ply, raise `elements_per_ply` to 6
or 8.

## Check whether an edge delamination grows

```python
crack = DelaminatedEdge(laminate, interfaces=2)            # between plies 2 and 3; long
field = crack.solve(strain, curvature, state=state)        # once per load case
G = field.energy_release_rate(closure_length=0.25 * t_ply)
G.G_I, G.G_II, G.G_III, G.total                            # J/m², one value per interface

toughness = InterlaminarToughness(G_Ic=..., G_IIc=..., eta=...)   # yours: measured
G.index(toughness), G.index(toughness)**-0.5               # growth at 1; factor on the load
```

Under tension G usually rises with the length to the value of a long delamination, but on
cooling it can peak at a length of about one ply: give `length` for a few values to see. The strain is the total one: to a strain gauge reading taken after cooling, add the free
strain `solve_strains(laminate, state=state)`. Delaminate two interfaces at
once, `interfaces=[2, 4]`, for the mirror-image pair of a symmetric laminate. Between unlike
plies the split into modes depends on the closure length, so state it with the result; a
quarter to a half of a ply is the usual choice [R14]. Where `G.overlap` is true the faces
would pass through each other, and the split does not mean anything.

## Find when an edge delamination starts, without an averaging distance

```python
onset = coupled_delamination_onset(laminate, 2, toughness, strain, curvature, state=state,
                                   closure_length=0.25 * t_ply)
onset.strength_ratio, onset.length, onset.mode_ratio
```

This needs the interlaminar strengths on the material card and an `InterlaminarToughness`, and
asks for both to be exceeded over one length, which it finds [R15]. Prefer it to
`FreeEdgeField.delamination` when ply thickness or layup differs from the tests behind an averaging
distance. `strength_ratio` multiplies the whole state, cooling included. Check each interface that can delaminate.

## Check a circular hole for delamination

```python
hole = CircularHole(laminate, radius=10e-3)                 # symmetric laminate
onset = hole.delamination([Nx, Ny, Nxy], averaging_distance=t_ply, state=state)
angle, interface = onset.critical                           # where, and between which plies

strain = hole.edge_strain(angle, [Nx, Ny, Nxy], state=state)
crack = DelaminatedEdge(laminate, interface, edge_angle=hole.edge_angle(angle)).solve(strain, state=state)
```

The load is that far from the hole. Each angle is treated as a straight edge, so the radius
should be many laminate thicknesses [R16]. At 5 thicknesses the largest interlaminar shear is
good to about 13 %, and a peel stress that is small beside it can have the wrong sign
([example 16](../examples/16_circular_hole.md)). For an
unsymmetric laminate, a bent one or a hole of another shape, take the strain at the edge from a
shell model and pass it to `FreeEdge`.

## Check a ply drop

```python
drop = PlyDrop(laminate, dropped=[6, 7], front_angle=90.0)  # the top two of 8 plies stop; the front runs along y
field = drop.solve(strain, curvature, state=state)          # strain of the thick laminate at the drop
field.thick.delamination(averaging_distance=t_ply)          # as at a free edge
field.thin.interface_stress(t_ply, average=True)

crack = field.long_delamination()                           # it has run into the thick laminate
crack.energy_release_rate(closure_length=0.25 * t_ply).index(toughness)
```

`front_angle` is the direction of the front from the laminate's x axis, with the thick laminate on
its left. For a ply that stops inside the laminate pass `filler=resin`, a `MaterialCard`, and the
resin takes its place at full thickness [R17]. The ends are square: a taper or a chamfer lowers the
stresses and needs solid finite elements. Keep drops further apart than their boundary layers,
`FreeEdge(laminate).decay_length` each, or they interact ([example 17](../examples/17_ply_drop.md)).

## Follow an interface as it separates

```python
toughness = InterlaminarToughness(G_Ic=..., G_IIc=..., eta=...)       # yours: measured
law = CohesiveLaw(toughness, Zt=..., S=..., stiffness=...)            # Pa, Pa, N/m³

response = law.evaluate(separation, damage)      # (..., 3) in metres: slide, slide, open
response.traction, response.tangent              # Pa and N/m³, in the same order
damage = response.damage                         # store it for the next step
```

The law keeps no history. In an implicit solver pass the damage of the last converged step in every
iteration, and store the new one when the step converges. The tangent is not symmetric while damage
grows under mixed modes. `law.separations(mode_ratio)` gives the separations at which softening starts and
ends. `stiffness` is a numerical choice: raise it until the results stop changing, no further [R18].
Example 18 follows a point through opening, closing and sliding.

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

Maximum strain also needs the ply's elastic constants. `first_ply_failure(laminate, N,
criterion="max_strain")` takes them from each ply; for one stress state, give them:

```python
criterion = MaximumStrainCriterion(card.elastic)
criterion.evaluate([300e6, 20e6, 10e6], card.strength).mode
```

The allowable strains are strength / modulus. For measured ones, pass a
`StrengthProperties3D` of modulus times allowable. A criterion of your own that needs
more than the strengths overrides `for_material`, which receives each ply's
`MaterialCard`; [example 10](../examples/10_plug_in_your_own.md) does so.

## Count the shear strength gained under a clamp

Through-thickness compression makes an interface stronger in shear. The delamination
criterion ignores this unless you give it the measured rise in shear strength per unit
of compression [R9]:

```python
criterion = DelaminationOnsetCriterion(shear_enhancement=0.3)     # yours: measured for the material
result = criterion.evaluate([0.0, 0.0, -50e6, 0.0, 90e6, 0.0], card.strength)
```

| Material | Published value |
|---|---|
| glass/epoxy | 0.74 ({cite:t}`li2008`, as quoted by {cite:t}`gan2013`) |
| carbon/epoxy | 0.65 (the same) |
| IM7/8552 carbon/epoxy | 0.3 ({cite:t}`gan2013`, as used by {cite:t}`gordon2021`) |

The values differ by more than a factor of two, so take one from tests on your own
material, and only within the compression that was tested. If the clamping stress stays
fixed while the shear grows, use `1 / sqrt(result.index)` as the reserve on the shear:
`strength_ratio` scales both together, and is infinite when the strength rises faster than
the shear. Give the lowest clamping stress you can rely on, after any loss of bolt preload.

## Evaluate many stress states at once

The array exposures take stresses of shape `(..., 6)` and return arrays of the same
leading shape, so a whole laminate, a whole load history or a whole model is one
call.

```python
stresses = np.random.default_rng(0).normal(0.0, 50e6, size=(1000, 8, 6))
out = ply_exposures(stresses, card.strength)
out["exposure"].shape     # (1000, 8)
```

`max_stress_exposure`, `tsai_hill_exposure`, `tsai_wu_exposure`, `hashin_exposure` and
`puck_exposure` give one criterion each. `max_strain_exposure(stresses, card.strength,
card.elastic)` needs the elastic constants too, so `ply_exposures` leaves it out. `max_stress_mode_exposures` and
`hashin_mode_exposures` keep the modes apart, to report fibre and matrix failure separately. The exposure is 1 / strength ratio, so it scales linearly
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
`max_strain_exposure_gradient` gives the maximum strain gradient on its own.

## Differentiate the laminate with respect to its layup

For a gradient-based optimiser or a tolerance study, the derivatives of the laminate
matrices with respect to every ply angle and thickness come from one call each. The
first axis is the ply.

```python
state = HygrothermalState(delta_temperature=-150.0)
d_abd_angle, d_abd_thickness = abd_derivatives(laminate)                      # (4, 6, 6)
d_R_angle, d_R_thickness = free_resultant_derivatives(laminate, state)        # (4, 6)
d_As_angle, d_As_thickness = transverse_shear_derivatives(laminate, FSDTModel("equilibrium"))   # (4, 2, 2)
```

- **Angle derivatives are per degree.** Multiply by 180/π for a derivative per radian.
- **A thickness derivative holds a surface fixed:** the mid-plane by default,
  or `fixed_surface="bottom"` or `"top"` for a laminate built up from a tool face.
- `transverse_shear_derivatives` covers `FSDTModel` and `CLPTModel` only.

Chain them for any result. The strains and curvatures `x` under loads that do not
change solve `ABD x = R`, so

```python
abd = integrate_abd(laminate)
x = np.linalg.solve(abd, HygrothermalEngine().resultant_vector(laminate, state))
d_x_angle = np.linalg.solve(abd, (d_R_angle - d_abd_angle @ x).T).T           # (4, 6), per degree
```

[Example 12](../examples/12_layup_tolerances.md) uses this to find the warp caused by
each ply's misalignment. The ply-level derivatives (`rotate_stiffness_3d_derivative`,
`transform_reduced_stiffness_derivative` and others) are listed in the
[API reference](../api/derivatives.md) [R12].
