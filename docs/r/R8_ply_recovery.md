# R8 · Ply stress and strain recovery

## 1. Problem

A shell analysis returns, at each point of the reference surface, the generalised
strains $\boldsymbol\varepsilon^0$ and $\boldsymbol\kappa$ and the shear strains
$\boldsymbol\gamma^0$. Failure is judged ply by ply, in material axes. This document
derives the in-plane strain and stress at chosen heights in each ply, in laminate
and in material axes, with the hygrothermal free strain removed, and collects the
transverse shear stress recovery of each kinematic theory.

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

## 4. Algorithm

For each ply, for each requested sample height: evaluate (R8.1), or (R8.4) when the
section has enrichment; evaluate the free
strain of (R7.2) if a state is given; form the mechanical strain and the stress
(R8.2); rotate both by (R8.3). The samples are returned in ply order, bottom to
top, with their ply index, position label and height.

## 5. Implementation

| Result | Implemented in |
|---|---|
| (R8.1)–(R8.3) | {py:func}`~laminate_constitutive_model.ply_stress_strain`, returning a {py:class}`~laminate_constitutive_model.PlyStressStrain` (`strain_global`, `strain_mechanical`, `strain_material`, `stress_global`, `stress_material`) |
| (R8.3) | {py:meth}`Ply.to_material_stress <laminate_constitutive_model.Ply.to_material_stress>`, {py:meth}`Ply.to_material_strain <laminate_constitutive_model.Ply.to_material_strain>` |
| Section 3.5 | `transverse_shear_stress` of each model: {py:meth}`CLPTModel <laminate_constitutive_model.CLPTModel.transverse_shear_stress>`, {py:meth}`ThroughThicknessRecovery <laminate_constitutive_model.ThroughThicknessRecovery.transverse_shear_stress>` (FSDT, RZT and layerwise, through their `shear_strain_operator`) |

| (R8.4) | {py:func}`~laminate_constitutive_model.ply_stress_strain` with `section` (a {py:class}`~laminate_constitutive_model.SectionModel` or the {py:class}`~laminate_constitutive_model.GeneralizedSection` it gave) and `grad_a`, the $\nabla\mathbf{a}_j$ as rows |

## 6. Limits

1. **Reference-surface strains.** $\boldsymbol\varepsilon^0$ and $\boldsymbol\kappa$
   must be those about the reference surface, the pair that `integrate_abd` uses;
   with an offset they differ from the mid-plane strains.
2. **In-plane only.** The recovery gives $\sigma_x, \sigma_y, \tau_{xy}$ and their
   material-axis counterparts. $\sigma_{33}$ is not recovered, and the transverse
   shear stresses of Section 3.5 are those of the chosen theory, not an equilibrium
   recovery.
3. **Enriched sections.** `ply_stress_strain` cannot tell which theory a pair
   $\boldsymbol\varepsilon^0, \boldsymbol\kappa$ came from: called without `section`
   it uses (R8.1), which is incomplete for the full RZT and layerwise theories. With
   `section` it refuses missing gradients.
4. **Sub-layers.** With `LayerwiseModel(sublayers=n)`, $n > 1$, the strain is
   piecewise linear inside a ply and the samples stay at the ply's bottom, middle and
   top, so a kink between them is not sampled. Recover on a laminate whose plies are
   split into the same layers to sample every kink.

## 7. Verification

These results are checked by `tests/test_ply_stress_strain.py`; [V6](../v/V6_pagano_recovery.md) lists each check with its measured error and tolerance.

| Result | Check | Test |
|---|---|---|
| (R8.1)–(R8.3) | against a hand assembly of the same quantities | `test_ply_stress_strain_matches_hand_assembly` |
| Section 3.4 | integrating the recovered stress rebuilds the membrane resultants; the bottom and top samples rebuild N and M exactly | `test_membrane_resultants_rebuild_from_recovered_stress`, `test_bending_resultants_rebuild_from_face_samples` |
| (R8.2) | a hygrothermal state is taken off the mechanical strain | `test_hygrothermal_state_is_taken_off_the_mechanical_strain` |
| (R8.5) | the enriched stress of RZT and layerwise rebuilds $\mathbf{C}_{ee}\mathbf{e}$, with an offset and with sub-layers | `test_enriched_stress_rebuilds_the_generalised_resultants` |
| (R8.4) | $\sigma_x$, $\sigma_y$ and $\tau_{xy}$ in every ply of thick plates, against Pagano's solution | `test_enriched_ply_stress_against_pagano` |
| (R8.4) | a free strain adds to the enrichment strain; a section without enrichment gives (R8.1) | `test_free_strain_is_taken_off_the_enriched_strain`, `test_a_section_without_enrichment_needs_no_gradients` |
| Limit 3 | missing, misshapen or mismatched enrichment input is refused | `test_inconsistent_enrichment_input_is_refused` |
| Item 2 | an unknown sample position is refused | `test_unknown_position_is_refused` |

## 8. References

The recovery follows from R2 to R7 and cites no further sources. Full entries
are in the [bibliography](R0_notation.md#bibliography).
