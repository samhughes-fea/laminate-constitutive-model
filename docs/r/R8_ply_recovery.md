# R8 · Ply stress and strain recovery

## 1. Problem

A shell analysis returns, at each point of the reference surface, the generalised
strains $\boldsymbol\varepsilon^0$ and $\boldsymbol\kappa$ and the shear strains
$\boldsymbol\gamma^0$. Failure is judged ply by ply, in material axes. This document
derives the in-plane strain and stress at chosen heights in each ply, in laminate
and in material axes, with the hygrothermal free strain removed, and collects the
transverse shear stress recovery of each kinematic theory. It then derives the
interlaminar stresses, the transverse shear and the through-thickness normal stress,
from 3D equilibrium.

## 2. Definitions and assumptions

1. **Inputs.** $\boldsymbol\varepsilon^0$ and $\boldsymbol\kappa$ about the reference
   surface (the pair the ABD of R3 relates to the resultants), and optionally a
   hygrothermal state (R7).
   A section with enrichment (R4, full RZT or layerwise) also has the amplitude
   gradients $\nabla\mathbf{a}_j$ of its generalised strain $\mathbf{e}$ (R4.3).
2. **Sample heights.** In ply $k$ the bottom face $z_{k-1}$, the mid-height
   $\tfrac12(z_{k-1} + z_k)$ and the top face $z_k$, or any subset of them.
3. **Assumptions.** The kinematics and plane stress of R3: the in-plane strain is
   linear through the whole stack. Section 3.6 replaces it by the enriched field of R4.
4. **Gradients** (Section 3.7 only). The first derivatives in $x$ and $y$ of the
   generalised strain $\mathbf{e}$ (R4.3), and the three second ones for
   $\sigma_z$, at one point of the reference surface. The free strain and the ply
   properties do not vary in $x$ and $y$, there are no body forces, and the plate is
   flat.

## 3. Derivation

### 3.1 In-plane strain and stress

By (R3.4) the total strain at a sample height $z$ is

\begin{equation*}
\boldsymbol\varepsilon(z) = \boldsymbol\varepsilon^0 + z\,\boldsymbol\kappa .
\tag{R8.1}
\end{equation*}

Subtracting the free strain of (R7.2), evaluated in the ply that contains $z$, gives
the mechanical strain, and (R2.5) gives the stress:

\begin{equation*}
\boldsymbol\varepsilon^{m}(z) = \boldsymbol\varepsilon(z) - \boldsymbol\varepsilon^{ht}(z),\qquad
\boldsymbol\sigma(z) = \bar{\mathbf{Q}}_k\,\boldsymbol\varepsilon^{m}(z),
\tag{R8.2}
\end{equation*}

which is (R7.4) evaluated at one height. Without a hygrothermal state,
$\boldsymbol\varepsilon^m = \boldsymbol\varepsilon$.

### 3.2 Material axes

The stress and the mechanical strain rotate to material axes with (R2.1) and (R2.2):

\begin{equation*}
\boldsymbol\sigma' = \mathbf{T}\,\boldsymbol\sigma,\qquad
\boldsymbol\varepsilon^{m\prime} = \mathbf{R}\,\mathbf{T}\,\mathbf{R}^{-1}\boldsymbol\varepsilon^{m}.
\tag{R8.3}
\end{equation*}

The failure criteria of R9 take $\boldsymbol\sigma'$. Since $\boldsymbol\sigma' =
\mathbf{Q}\,\boldsymbol\varepsilon^{m\prime}$ by (R1.16), either route gives the same
material stress.

### 3.3 Interfaces

At an interface the strain (R8.1) is continuous, but the stress (R8.2) is not:
the two plies have different $\bar{\mathbf{Q}}$ and, in general, different free
strains. Sampling the top of ply $k$ and the bottom of ply $k+1$ gives the two
one-sided values, both of which a failure check needs.

### 3.4 Consistency with the resultants

Integrating (R8.2) through the thickness reproduces the left-hand side of (R7.5):
$\int\boldsymbol\sigma\,\mathrm{d}z = \mathbf{A}\boldsymbol\varepsilon^0 +
\mathbf{B}\boldsymbol\kappa - \mathbf{N}^{ht}$. The stress is linear in each ply,
so the trapezoidal rule on the bottom and top samples of each ply integrates it
exactly, which gives a direct check of the recovery against the section.

### 3.5 Transverse shear stress

Each kinematic theory recovers the transverse shear stress from
$\boldsymbol\gamma^0$ in its own way:

| Theory | Shear stress at height $z$ in ply $k$ | Equation |
|---|---|---|
| CLPT | $\frac{3}{2h}\left(1 - 4\zeta^2/h^2\right)\mathbf{A}_s\boldsymbol\gamma^0$, the parabolic profile | (R3.12) |
| FSDT | $\bar{\mathbf{Q}}_{s,k}\boldsymbol\gamma^0$, constant in each ply | (R4.9) |
| RZT (condensed) | $\mathbf{G}\boldsymbol\gamma^0$, the same in every ply | (R5.9) |
| Layerwise (condensed) | $\bar{\mathbf{Q}}_{s,k}\boldsymbol\Gamma_k\boldsymbol\gamma^0 = \mathbf{G}\boldsymbol\gamma^0$ | (R6.10) |

### 3.6 Enriched sections

The full RZT (R5.7) and layerwise (R6.11) theories have a displacement that is
piecewise linear in $z$, and their in-plane strain is (R4.3) instead of (R8.1):

\begin{equation*}
\boldsymbol\varepsilon(z) = \boldsymbol\varepsilon^0 + z\,\boldsymbol\kappa
+ \sum_{j=1}^{m}\mathbf{M}(\mathbf{H}_j(z))\,\nabla\mathbf{a}_j
= \mathbf{E}(z)\,\mathbf{e},
\tag{R8.4}
\end{equation*}

with $\mathbf{M}$ the operator (R4.2). (R8.2) and (R8.3) then hold unchanged. Each
$\mathbf{H}_j$ is continuous, so the strain is still continuous at an interface and
Section 3.3 still holds.

The sum is not a small correction. In these theories $\boldsymbol\kappa$ is the
gradient of the rotation that is left after the zig-zag or interface displacements
are taken out, so $\boldsymbol\varepsilon^0 + z\boldsymbol\kappa$ alone is not the
strain of any theory: on the plates of [V6](../v/V6_pagano_recovery.md) it is wrong
by 57–69 % at $a/h = 4$ and about 20 % at $a/h = 10$, where (R8.4) is within 15 %
and 4 % (RZT) or 4 % and 1 % (layerwise, 4 layers per ply).

Without a free strain, the resultants conjugate to $\mathbf{e}$ follow as in Section 3.4:

\begin{equation*}
\int\mathbf{E}^\mathsf{T}\boldsymbol\sigma\,\mathrm{d}z = \mathbf{C}_{ee}\,\mathbf{e} .
\tag{R8.5}
\end{equation*}

The integrand is quadratic between tabulation heights, so Simpson's rule on the
bottom, middle and top samples is exact when each ply is one layer.

The condensed theories keep only $\boldsymbol\varepsilon^0$ and
$\boldsymbol\kappa$, and their ABD is the classical one, so (R8.1) is their strain.

### 3.7 Interlaminar stress from equilibrium

The stresses of Section 3.5 come from the ply law and a plate theory's shear strain, so
none is the true interlaminar stress, and none of the theories has a $\sigma_z$. The
in-plane stress is much more accurate, and 3D equilibrium gives the rest from it
{cite:p}`pagano1970,rolfes1997`. In the shear order $[yz, xz]$,

\begin{equation*}
\frac{\partial\boldsymbol\tau}{\partial z} = -\mathbf{d}(z),\qquad
\mathbf{d} = \begin{bmatrix}\sigma_{y,y} + \tau_{xy,x}\\ \sigma_{x,x} + \tau_{xy,y}\end{bmatrix},\qquad
\frac{\partial\sigma_z}{\partial z} = -\left(\tau_{xz,x} + \tau_{yz,y}\right).
\tag{R8.6}
\end{equation*}

Differentiating (R8.2) with (R8.4), the stress gradients are
$\boldsymbol\sigma_{,x} = \bar{\mathbf{Q}}_k\mathbf{E}(z)\,\mathbf{e}_{,x}$ and the same
in $y$; a uniform free strain drops out. Let the bottom face carry
$\boldsymbol\tau_b$ and $\sigma_b$, uniform in $x$ and $y$. Integrating (R8.6) up from
it, and differentiating the shear stress once more for $\sigma_z$,

\begin{equation*}
\boldsymbol\tau(z) = \boldsymbol\tau_b - \int_{z_0}^{z}\mathbf{d}\,\mathrm{d}z',\qquad
\sigma_z(z) = \sigma_b + \int_{z_0}^{z}\int_{z_0}^{z'} g\,\mathrm{d}z''\,\mathrm{d}z',\qquad
g = \sigma_{x,xx} + 2\tau_{xy,xy} + \sigma_{y,yy}.
\tag{R8.7}
\end{equation*}

Both are continuous in $z$ whatever the plies. $\mathbf{d}$ and $g$ are linear between
tabulation heights, so on an interval of length $L$ that starts at $z_a$, with
$t = z - z_a$ and slopes $\mathbf{d}' = (\mathbf{d}_b - \mathbf{d}_a)/L$ and
$g' = (g_b - g_a)/L$, the integrals are exact:

\begin{equation*}
\boldsymbol\tau = \boldsymbol\tau_a - \mathbf{d}_a t - \tfrac12\mathbf{d}'t^2,\qquad
\sigma_z = \sigma_a + \sigma_a' t + \tfrac12 g_a t^2 + \tfrac16 g' t^3 ,
\tag{R8.8}
\end{equation*}

where $\sigma_a'$ is $\partial\sigma_z/\partial z$ at $z_a$, carried up from zero at
$z_0$.

**The top face.** Nothing in (R8.7) refers to the top face. Without face shear, and with
(R3.6), it gives there

\begin{equation*}
\boldsymbol\tau(z_N) = -\begin{bmatrix}N_{y,y} + N_{xy,x}\\ N_{x,x} + N_{xy,y}\end{bmatrix},\qquad
\sigma_z(z_N) - \sigma_b = -\left(M_{x,xx} + 2M_{xy,xy} + M_{y,yy}\right),
\tag{R8.9}
\end{equation*}

the second when the membrane forces are in equilibrium. These are the plate's own
equilibrium equations, so gradients that satisfy them bring $\boldsymbol\tau$ back to
zero and $\sigma_z$ to the applied load. Gradients from a finite-element mesh satisfy
them only approximately, and what is left over measures their error. Given the stresses
applied on the top face, the difference
$\mathbf{r}$ can be removed by adding $\mathbf{r}\,(z - z_0)/h$, the effect of a uniform
body force. This restores the face condition; it does not repair the gradients.

**From resultants.** For the theories with only $\boldsymbol\varepsilon^0$ and
$\boldsymbol\kappa$, (R3.8) turns resultant gradients into strain gradients:

\begin{equation*}
\mathbf{e}_{,x} = \begin{bmatrix}\mathbf{A} & \mathbf{B}\\ \mathbf{B} & \mathbf{D}\end{bmatrix}^{-1}
\begin{bmatrix}\mathbf{N}_{,x}\\ \mathbf{M}_{,x}\end{bmatrix},
\tag{R8.10}
\end{equation*}

and the same for the others.

**From shear forces only.** {cite:t}`rolfes1997` neglect the membrane forces and assume
cylindrical bending about each axis. In (R8.10) that is

\begin{equation*}
M_{x,x} = Q_{xz},\qquad M_{y,y} = Q_{yz},\qquad\text{every other gradient zero},
\tag{R8.11}
\end{equation*}

which needs no differentiation of the shell solution. It satisfies the faces and
integrates to the shear forces exactly, but it leaves out the twisting moments and the
redistribution between plies, an error that does not vanish as the plate gets thin: on
the plates of [V6](../v/V6_pagano_recovery.md) it is up to about 24 % at $a/h = 100$,
where the full gradients are within 0.2 %.

## 4. Algorithm

For each ply, for each requested sample height: evaluate (R8.1), or (R8.4) when the
section has enrichment; evaluate the free
strain of (R7.2) if a state is given; form the mechanical strain and the stress
(R8.2); rotate both by (R8.3). The samples are returned in ply order, bottom to
top, with their ply index, position label and height.

For the interlaminar stresses: split the thickness at the tabulation heights; on each
interval evaluate $\mathbf{d}$ and $g$ at both ends and step (R8.8) from the bottom to
the top; evaluate (R8.8) at the samples; take off the difference at the top face if the
applied stresses are given; rotate the shear stress to material axes with (R2.3).

## 5. Implementation

| Result | Implemented in |
|---|---|
| (R8.1)–(R8.3) | {py:func}`~laminate_constitutive_model.ply_stress_strain`, returning a {py:class}`~laminate_constitutive_model.PlyStressStrain` (`strain_global`, `strain_mechanical`, `strain_material`, `stress_global`, `stress_material`) |
| (R8.3) | {py:meth}`Ply.to_material_stress <laminate_constitutive_model.Ply.to_material_stress>`, {py:meth}`Ply.to_material_strain <laminate_constitutive_model.Ply.to_material_strain>` |
| Section 3.5 | `transverse_shear_stress` of each model: {py:meth}`CLPTModel <laminate_constitutive_model.CLPTModel.transverse_shear_stress>`, {py:meth}`ThroughThicknessRecovery <laminate_constitutive_model.ThroughThicknessRecovery.transverse_shear_stress>` (FSDT, RZT and layerwise, through their `shear_strain_operator`) |
| (R8.4) | {py:func}`~laminate_constitutive_model.ply_stress_strain` with `section` (a {py:class}`~laminate_constitutive_model.SectionModel` or the {py:class}`~laminate_constitutive_model.GeneralizedSection` it gave) and `grad_a`, the $\nabla\mathbf{a}_j$ as rows |
| (R8.7)–(R8.9) | {py:func}`~laminate_constitutive_model.interlaminar_stress`, returning an {py:class}`~laminate_constitutive_model.InterlaminarStress` (`shear_global`, `shear_material`, `sigma_z`, and `integrated_top` for (R8.9)) |
| (R8.10), (R8.11) | {py:func}`~laminate_constitutive_model.interlaminar_stress_from_resultants` |

## 6. Limits

1. **Reference-surface strains.** $\boldsymbol\varepsilon^0$ and $\boldsymbol\kappa$
   must be those about the reference surface, the pair that `integrate_abd` uses;
   with an offset they differ from the mid-plane strains.
2. **Two shear stresses.** `ply_stress_strain` gives $\sigma_x, \sigma_y, \tau_{xy}$
   only. The transverse shear stresses of Section 3.5 are those of the chosen theory;
   for interlaminar failure use those of Section 3.7.
3. **Enriched sections.** `ply_stress_strain` cannot tell which theory a pair
   $\boldsymbol\varepsilon^0, \boldsymbol\kappa$ came from: called without `section`
   it uses (R8.1), which is incomplete for the full RZT and layerwise theories. With
   `section` it refuses missing gradients.
4. **Sub-layers.** With `LayerwiseModel(sublayers=n)`, $n > 1$, the strain is
   piecewise linear inside a ply and the samples stay at the ply's bottom, middle and
   top, so a kink between them is not sampled. Recover on a laminate whose plies are
   split into the same layers to sample every kink. `interlaminar_stress` integrates over
   every layer, so it is not affected.
5. **Interlaminar stress is as good as its gradients.** (R8.7) is exact for the gradients
   it is given. Second gradients do not exist inside a linear shell element, and need a
   smoothed or higher-order field; without them `sigma_z` is `None`, not zero.
6. **Not at free edges.** Within about one laminate thickness of a free edge, a hole or a
   ply drop, the 3D stress state is not that of a plate theory, and neither is what is
   recovered from it. The normal stress that curvature causes in a curved laminate, of
   order $\sigma h/R$, is not in (R8.6) either.
7. **Uniform state.** A temperature, moisture or property that varies in $x$ or $y$ adds
   stress gradients that Section 3.7 leaves out.

## 7. Verification

These results are checked by `tests/test_ply_stress_strain.py` and, for Section 3.7, `tests/test_interlaminar.py`; [V6](../v/V6_pagano_recovery.md) lists each check with its measured error and tolerance.

| Result | Check | Test |
|---|---|---|
| (R8.1)–(R8.3) | against a hand assembly of the same quantities | `test_ply_stress_strain_matches_hand_assembly` |
| Section 3.4 | integrating the recovered stress rebuilds the membrane resultants; the bottom and top samples rebuild N and M exactly | `test_membrane_resultants_rebuild_from_recovered_stress`, `test_bending_resultants_rebuild_from_face_samples` |
| (R8.2) | a hygrothermal state is taken off the mechanical strain | `test_hygrothermal_state_is_taken_off_the_mechanical_strain` |
| (R8.5) | the enriched stress of RZT and layerwise rebuilds $\mathbf{C}_{ee}\mathbf{e}$, with an offset and with sub-layers | `test_enriched_stress_rebuilds_the_generalised_resultants` |
| (R8.4) | $\sigma_x$, $\sigma_y$ and $\tau_{xy}$ in every ply of thick plates, against Pagano's solution | `test_enriched_ply_stress_against_pagano` |
| (R8.4) | a free strain adds to the enrichment strain; a section without enrichment gives (R8.1) | `test_free_strain_is_taken_off_the_enriched_strain`, `test_a_section_without_enrichment_needs_no_gradients` |
| Limit 3 | missing, misshapen or mismatched enrichment input is refused | `test_inconsistent_enrichment_input_is_refused` |
| (R8.8) | one ply: the parabolic shear stress and the cubic $\sigma_z$ | `test_homogeneous_ply_gives_the_closed_forms` |
| (R8.6) | the recovered field satisfies equilibrium in every layer, for angle plies, RZT and layerwise | `test_recovered_field_satisfies_3d_equilibrium` |
| (R8.7), (R8.10) | the shear stress integrates to the shear forces of an offset angle-ply stack | `test_shear_stress_integrates_to_the_shear_forces` |
| (R8.9) | a membrane imbalance and the load appear on the top face; the correction meets both faces | `test_membrane_imbalance_and_load_appear_on_the_top_face`, `test_top_face_correction_meets_both_faces` |
| (R8.7) | against Pagano's solution, cross-ply, and an exact 3D solution of an angle-ply strip | `test_plate_recovery_against_pagano`, `test_angle_ply_strip_against_exact_3d_solution` |
| (R8.7) | every theory's plate reaches the load; equal to (R10.14) | `test_plate_recovery_reaches_the_load_and_matches_navier` |
| (R8.11) | its error on Pagano's plates | `test_shear_forces_alone_are_an_approximation` |
| Item 2 | an unknown sample position is refused | `test_unknown_position_is_refused` |

## 8. References

Sections 3.1 to 3.6 follow from R2 to R7. Cited above: {cite:t}`pagano1970` for the
equilibrium equations of the laminate, and {cite:t}`rolfes1997` for the shear stress
from the shear forces alone. Full entries are in the [bibliography](R0_notation.md#bibliography).
