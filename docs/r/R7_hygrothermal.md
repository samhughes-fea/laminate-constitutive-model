# R7 · Hygrothermal strains and resultants; temperature-dependent properties

## 1. Problem

A change of temperature or moisture content makes each ply expand freely, by
different amounts along and across the fibres, and the plies of a laminate restrain
one another. This document derives the free expansion strain of a ply in laminate
axes, the stress it causes when the laminate restrains it, the equivalent force and
moment resultants, for fields that vary linearly through the thickness about the
mid-plane and for fields given ply by ply as polynomials with an eigenstrain, and
the linear interpolation of ply properties between tabulated
temperatures.

## 2. Definitions and assumptions

1. **Expansion coefficients.** $\boldsymbol\alpha = [\alpha_1, \alpha_2, \alpha_3, \alpha_{23}, \alpha_{13}, \alpha_{12}]^\mathsf{T}$
   (1/K) and $\boldsymbol\beta = [\beta_1, \beta_2, \beta_3, \beta_{23}, \beta_{13}, \beta_{12}]^\mathsf{T}$
   (strain per unit moisture content) in material axes and Voigt order, with
   engineering shear terms; by default $\alpha_3 = \alpha_2$, $\beta_3 = \beta_2$ and
   the shear terms are zero. An orthotropic material has no free shear strain in its
   own axes; a monoclinic or general one may have.
2. **Plies are monoclinic about $z$.** A ply splits its material into the in-plane
   and transverse shear parts (R2), which needs symmetry about the 1–2 plane (R1.25). That
   symmetry makes $\alpha_{23} = \alpha_{13} = \beta_{23} = \beta_{13} = 0$, and a ply
   refuses a material with any of them non-zero. Only $\alpha_{12}$ and $\beta_{12}$
   are new on the laminate path. The full vector is still available outside a ply,
   through (R7.1) and the rotation (R1.12).
3. **Environmental change.** $\Delta T$ and $\Delta C$, the changes of temperature and
   moisture content from the stress-free state, are linear through the thickness
   about the mid-plane:
   $\Delta T(\zeta) = \Delta T_0 + T'\zeta$ and $\Delta C(\zeta) = \Delta C_0 + C'\zeta$,
   with $\zeta = z - e$ as in R3. Section 3.6 generalises this to a polynomial in
   each ply, with an eigenstrain.
4. **Assumption A1.** Linear thermo-elasticity: the free strains add to the
   mechanical strains, and the properties do not change with $\Delta T$ during an
   analysis. Temperature-dependent properties (Section 3.5) are taken at one
   operating temperature and then held fixed.
5. **Assumption A2.** The kinematics and plane stress of R3.

## 3. Derivation

### 3.1 Free strain in laminate axes

In material axes the free strain of a ply at height $z$ is

\begin{equation*}
\boldsymbol\varepsilon^{ht\prime}(z) = \boldsymbol\alpha\,\Delta T(\zeta) + \boldsymbol\beta\,\Delta C(\zeta).
\tag{R7.1}
\end{equation*}

It is a strain, so it rotates to laminate axes with the inverse of (R1.12), which by
(R1.13) is $\mathbf{T}_\sigma^\mathsf{T}$:

\begin{equation*}
\boldsymbol\varepsilon^{ht} = \mathbf{T}_\varepsilon^{-1}\boldsymbol\varepsilon^{ht\prime}
= \mathbf{T}_\sigma^\mathsf{T}\boldsymbol\varepsilon^{ht\prime}.
\tag{R7.2}
\end{equation*}

A rotation about $z$ does not mix the thickness and transverse shear components into
the in-plane ones, so the in-plane part of (R7.2) uses $\alpha_1$, $\alpha_2$ and
$\alpha_{12}$ only. Taking rows 1, 2 and 6 gives the in-plane coefficients in laminate
axes {cite:p}`jones1999`:

\begin{equation*}
\alpha_x = \alpha_1c^2 + \alpha_2s^2 - \alpha_{12}cs,\qquad
\alpha_y = \alpha_1s^2 + \alpha_2c^2 + \alpha_{12}cs,\qquad
\alpha_{xy} = 2(\alpha_1 - \alpha_2)\,cs + \alpha_{12}(c^2 - s^2),
\tag{R7.3}
\end{equation*}

and the same for $\boldsymbol\beta$. An off-axis ply therefore has a free shear strain
$\alpha_{xy}\Delta T$ in laminate axes. With $\alpha_{12} = 0$ (R7.3) is the
orthotropic result. Rows 4 and 5 of (R7.2) mix only $\alpha_{23}$ and $\alpha_{13}$,
which are zero for a ply (item 2), so a ply has no free transverse shear strain in
any axes: the FSDT, refined zigzag and layerwise sections of R4 to R6, which take the
free strain in-plane only, lose nothing by leaving it out.

### 3.2 Stress and resultants

The stress is produced by the mechanical strain, the total strain (R3.4) less the
free strain:

\begin{equation*}
\boldsymbol\sigma(z) = \bar{\mathbf{Q}}_k\left(\boldsymbol\varepsilon^0 + z\boldsymbol\kappa
- \boldsymbol\varepsilon^{ht}(z)\right).
\tag{R7.4}
\end{equation*}

Substituting (R7.4) in the resultants (R3.6) and moving the free-strain integrals to
the left gives

\begin{equation*}
\begin{bmatrix}\mathbf{N} + \mathbf{N}^{ht}\\ \mathbf{M} + \mathbf{M}^{ht}\end{bmatrix}
= \begin{bmatrix}\mathbf{A} & \mathbf{B}\\ \mathbf{B} & \mathbf{D}\end{bmatrix}
\begin{bmatrix}\boldsymbol\varepsilon^0\\ \boldsymbol\kappa\end{bmatrix},\qquad
\mathbf{N}^{ht} = \int_{z_0}^{z_N}\bar{\mathbf{Q}}\,\boldsymbol\varepsilon^{ht}\,\mathrm{d}z,\quad
\mathbf{M}^{ht} = \int_{z_0}^{z_N}\bar{\mathbf{Q}}\,\boldsymbol\varepsilon^{ht}\,z\,\mathrm{d}z,
\tag{R7.5}
\end{equation*}

where $\mathbf{N}^{ht}$ and $\mathbf{M}^{ht}$ are the hygrothermal resultants: the
loads that, applied alone, produce the same $\boldsymbol\varepsilon^0$ and
$\boldsymbol\kappa$ as the environmental change.

### 3.3 Exact integration

Within ply $k$, (R7.1) to (R7.3) make the in-plane free strain linear in $z$. Writing
$\boldsymbol\alpha_k$ and $\boldsymbol\beta_k$ for the in-plane coefficients (R7.3)
and expanding $\zeta = z - e$,

\begin{equation*}
\boldsymbol\varepsilon^{ht}(z) = \mathbf{e}_{0,k} + \mathbf{e}_{1,k}\,z,\qquad
\mathbf{e}_{1,k} = \boldsymbol\alpha_kT' + \boldsymbol\beta_kC',\qquad
\mathbf{e}_{0,k} = \boldsymbol\alpha_k\Delta T_0 + \boldsymbol\beta_k\Delta C_0 - e\,\mathbf{e}_{1,k}.
\tag{R7.6}
\end{equation*}

Substituting (R7.6) in (R7.5) and integrating the polynomials ply by ply, with the
face differences of (R3.7),

\begin{equation*}
\mathbf{N}^{ht} = \sum_k\bar{\mathbf{Q}}_k\left(\mathbf{e}_{0,k}h_{1,k} + \mathbf{e}_{1,k}h_{2,k}\right),\qquad
\mathbf{M}^{ht} = \sum_k\bar{\mathbf{Q}}_k\left(\mathbf{e}_{0,k}h_{2,k} + \mathbf{e}_{1,k}h_{3,k}\right),
\tag{R7.7}
\end{equation*}

where $h_{1,k} = z_k - z_{k-1}$, $h_{2,k} = \tfrac12(z_k^2 - z_{k-1}^2)$ and
$h_{3,k} = \tfrac13(z_k^3 - z_{k-1}^3)$. (R7.7) is exact.

### 3.4 Limiting cases and enriched sections

A free laminate ($\mathbf{N} = \mathbf{M} = \mathbf{0}$) responds with
$[\boldsymbol\varepsilon^0; \boldsymbol\kappa] = \mathbf{ABD}^{-1}[\mathbf{N}^{ht};
\mathbf{M}^{ht}]$. For a single ply about its mid-plane under a uniform change,
(R7.7) gives $\mathbf{N}^{ht} = \bar{\mathbf{Q}}\boldsymbol\alpha h\Delta T_0$ and
$\mathbf{M}^{ht} = \mathbf{0}$, so with (R3.9)

\begin{equation*}
\boldsymbol\varepsilon^0 = \boldsymbol\alpha\,\Delta T_0,\qquad \boldsymbol\kappa = \mathbf{0}:
\tag{R7.8}
\end{equation*}

a free homogeneous ply expands without bending or stress. A laminate symmetric about
its mid-plane, with no offset, under a uniform change has $\mathbf{M}^{ht} =
\mathbf{0}$, because mirrored plies contribute $h_2$ of opposite sign.

For the enriched sections of R4, the same argument with $\boldsymbol\varepsilon(z) =
\mathbf{E}(z)\mathbf{e}$ gives the generalised hygrothermal load

\begin{equation*}
\mathbf{f}^{ht} = \int_{z_0}^{z_N}\mathbf{E}^\mathsf{T}\bar{\mathbf{Q}}\,\boldsymbol\varepsilon^{ht}\,\mathrm{d}z,
\tag{R7.9}
\end{equation*}

whose first six entries are $[\mathbf{N}^{ht}; \mathbf{M}^{ht}]$. $\mathbf{E}$ is
linear on each tabulation interval, so for a linear state the integrand is
quadratic there and the three-point rule (R4.8) is exact. Section 3.6 gives the
rule for a polynomial profile.

### 3.5 Temperature-dependent properties

Ply properties fall with temperature, the matrix-dominated ones fastest. Given
material cards at temperatures $T_1 < \cdots < T_n$, the card at an operating
temperature $T_i \le T \le T_{i+1}$ interpolates every constant $\pi$ (moduli,
Poisson's ratios, strengths, expansion coefficients, density) linearly:

\begin{equation*}
\pi(T) = (1 - s)\,\pi_i + s\,\pi_{i+1},\qquad s = \frac{T - T_i}{T_{i+1} - T_i}.
\tag{R7.10}
\end{equation*}

This is an interpolation of tabulated data, not a model of the temperature
dependence; its accuracy depends on how closely the table is spaced.

### 3.6 Per-ply polynomial profiles and eigenstrain

A thin-walled section with a different state in each wall, a moisture profile
during diffusion and a cure-shrinkage or residual strain do not fit Item 3. Let
ply $k$, between $z_{k-1}$ and $z_k$, with mid-height $z_{m,k}$ and thickness
$t_k$, carry its own fields in the ply-local coordinate (`zeta` in the code)

\begin{equation*}
\xi = \frac{2z - z_{k-1} - z_k}{t_k} \in [-1, 1],\qquad
\Delta T(\xi) = \sum_{i=0}^{p} T_{k,i}\,\xi^i,\quad
\Delta C(\xi) = \sum_{i=0}^{p} C_{k,i}\,\xi^i,\quad
\boldsymbol\varepsilon^{*\prime}(\xi) = \sum_{i=0}^{p} \boldsymbol\varepsilon^{*\prime}_{k,i}\,\xi^i,
\tag{R7.11}
\end{equation*}

where the eigenstrain $\boldsymbol\varepsilon^{*\prime}$ is any free strain in
material axes (Voigt order, engineering shear) that is not hygrothermal. It adds to
(R7.1):

\begin{equation*}
\boldsymbol\varepsilon^{ht\prime}(\xi) = \boldsymbol\alpha\,\Delta T(\xi)
+ \boldsymbol\beta\,\Delta C(\xi) + \boldsymbol\varepsilon^{*\prime}(\xi),
\tag{R7.12}
\end{equation*}

and rotates by (R7.2). Its in-plane part in laminate axes is
$\boldsymbol\varepsilon^{ht}(\xi) = \sum_i \mathbf{c}_{k,i}\xi^i$ with
$\mathbf{c}_{k,i}$ rows 1, 2 and 6 of
$\mathbf{T}_\varepsilon^{-1}(\boldsymbol\alpha T_{k,i} + \boldsymbol\beta C_{k,i}
+ \boldsymbol\varepsilon^{*\prime}_{k,i})$. Because $\xi$ runs across the ply, a
profile does not change when a ply thickness changes; it stretches with the ply.

With $z = z_{m,k} + \tfrac12 t_k\xi$ and the moments
$I_i = \int_{-1}^{1}\xi^i\,\mathrm{d}\xi$ ($2/(i+1)$ for even $i$, 0 for odd),
(R7.5) integrates exactly:

\begin{equation*}
\mathbf{N}^{ht} = \sum_k \bar{\mathbf{Q}}_k\,\tfrac{t_k}{2}\sum_i \mathbf{c}_{k,i} I_i,\qquad
\mathbf{M}^{ht} = \sum_k \bar{\mathbf{Q}}_k\,\tfrac{t_k}{2}\sum_i \mathbf{c}_{k,i}
\left(z_{m,k} I_i + \tfrac{t_k}{2} I_{i+1}\right).
\tag{R7.13}
\end{equation*}

The linear state of Item 3 is the case $p = 1$, $T_{k,0} = \Delta T_0 + T'(z_{m,k} - e)$,
$T_{k,1} = \tfrac12 T' t_k$ (and the same for $C$), with no eigenstrain; then
(R7.13) equals (R7.7). An eigenstrain $\boldsymbol\varepsilon^{*\prime}_k =
\boldsymbol\alpha\,\Delta T$ gives what the temperature change $\Delta T$ gives.

In an enriched section, the integrand of (R7.9) on a basis interval has degree
$1 + p$, so Gauss–Legendre with $n = \max(3, \lceil (p + 2)/2\rceil)$ points, exact
to degree $2n - 1$, keeps (R7.9) exact. A general function of $z$ cannot be
integrated exactly; a caller fits a polynomial in each ply instead.

The stress (R7.4) and first-ply failure (R9) use the free strain (R7.12)
unchanged: the whole non-mechanical part, hygrothermal and eigenstrain, is held
unscaled while the mechanical load is scaled.

## 4. Algorithm

1. For each ply, rotate $\boldsymbol\alpha$ and $\boldsymbol\beta$ to laminate axes
   by (R7.2) and keep rows 1, 2 and 6.
2. Form $\mathbf{e}_{0,k}$ and $\mathbf{e}_{1,k}$ by (R7.6) and accumulate (R7.7).
3. Enriched sections: integrate (R7.9) with (R4.8) on the basis intervals, or for
   a profile of degree $p$ with the Gauss rule of Section 3.6.
4. Per-ply profiles: form $\mathbf{c}_{k,i}$ from (R7.11) and (R7.12) and
   accumulate (R7.13).
5. Temperature: find the bracketing pair of cards and interpolate (R7.10); the
   result is an ordinary material card, validated as any other.

## 5. Implementation

| Result | Implemented in |
|---|---|
| Item 1, (R7.1) | {py:class}`~laminate_constitutive_model.HygrothermalProperties` (and {py:meth}`from_vectors <laminate_constitutive_model.HygrothermalProperties.from_vectors>`), {py:meth}`HygrothermalEngine.material_free_strain <laminate_constitutive_model.HygrothermalEngine.material_free_strain>` |
| Item 2 | {py:attr}`HygrothermalProperties.is_monoclinic_about_z <laminate_constitutive_model.HygrothermalProperties.is_monoclinic_about_z>`, checked by {py:class}`~laminate_constitutive_model.Ply` |
| Item 3 | {py:class}`~laminate_constitutive_model.HygrothermalState` (`temperature_at`, `moisture_at`) |
| (R7.2) | {py:meth}`HygrothermalEngine.global_free_strain_3d <laminate_constitutive_model.HygrothermalEngine.global_free_strain_3d>`, {py:meth}`global_free_strain <laminate_constitutive_model.HygrothermalEngine.global_free_strain>` |
| (R7.3) | {py:meth}`HygrothermalEngine.global_expansion_coefficients <laminate_constitutive_model.HygrothermalEngine.global_expansion_coefficients>` |
| (R7.4) | {py:func}`~laminate_constitutive_model.ply_stress_strain` (R8) |
| (R7.6), (R7.7) | {py:meth}`HygrothermalEngine.resultants <laminate_constitutive_model.HygrothermalEngine.resultants>`, {py:meth}`resultant_vector <laminate_constitutive_model.HygrothermalEngine.resultant_vector>` |
| (R7.9) | `laminate_kinematics.generalized_hygrothermal` |
| (R7.11), (R7.12) | {py:class}`~laminate_constitutive_model.ThroughThicknessProfile`, {py:class}`~laminate_constitutive_model.PlyProfile`, the {py:class}`~laminate_constitutive_model.ThroughThicknessState` protocol; {py:meth}`HygrothermalEngine.free_strain_polynomial <laminate_constitutive_model.HygrothermalEngine.free_strain_polynomial>` |
| (R7.13) | {py:meth}`HygrothermalEngine.resultants <laminate_constitutive_model.HygrothermalEngine.resultants>` for a profile; the Gauss order in `laminate_kinematics.generalized_hygrothermal` |
| (R7.10) | {py:meth}`TemperatureDependentMaterial.at_temperature <laminate_constitutive_model.TemperatureDependentMaterial.at_temperature>`; {py:func}`~laminate_constitutive_model.laminate_at_temperature` applies it to every matching ply |

## 6. Limits

1. **Polynomial fields.** {py:class}`~laminate_constitutive_model.HygrothermalState`
   is linear through the thickness; a
   {py:class}`~laminate_constitutive_model.ThroughThicknessProfile` is a polynomial in
   each ply (Section 3.6). A general function of $z$, such as a diffusion profile, has
   to be fitted by a polynomial per ply; there is no callable form.
2. **No transverse shear or thickness loads.** Only the in-plane free strains enter
   the plate resultants; $\alpha_3$ and $\beta_3$ appear only in the 3D free strain.
   The free transverse shear strain is zero for a ply by item 2, so nothing is
   dropped; a material with $\alpha_{23}$, $\alpha_{13}$, $\beta_{23}$ or $\beta_{13}$
   can be described but not laid up as a ply. The eigenstrain of Section 3.6 is not
   restricted this way: its components 33, 23 and 13 are carried by the state but
   do not enter the plate resultants or the in-plane ply stresses.
3. **Out-of-table temperatures.** Outside $[T_1, T_n]$ the table raises an error; with
   `extrapolate=True` it holds the end card's values (it clamps rather than
   extrapolates).
4. **Interpolated constants.** Each interpolated card is checked for admissibility
   (R1.4) when it is built; a widely spaced table whose Poisson's ratios change a lot
   can, in principle, interpolate to an inadmissible set, which raises an error.
5. **Shell-fem coupling.** Setting each element of a shell model to its operating
   temperature belongs to shell-fem (`shell_fem.apply_operating_temperature`),
   which calls `laminate_at_temperature` per element. The copy here is deprecated.

## 7. Verification

These results are checked by `tests/test_hygrothermal.py`, `tests/test_hygrothermal_profile.py`, `tests/test_temperature.py`
and `tests/test_ply_stress_strain.py`; [V3](../v/V3_hygrothermal.md) lists each check with its measured error and tolerance.

| Result | Check | Test |
|---|---|---|
| (R7.3) | the rotated coefficients at 30° | `test_global_expansion_coefficients` |
| Item 1 | $\alpha_3 = \alpha_2$ and $\beta_3 = \beta_2$ by default | `test_properties_defaults` |
| Item 1 | the 6-vector form round-trips; zero shear terms give the old vectors bit for bit | `test_from_vectors_round_trip`, `test_three_coefficient_form_unchanged` |
| (R7.2) | a rotated expansion tensor gives the rotated free strain, against `strain_rotation_3d` | `test_rotated_expansion_tensor_gives_rotated_free_strain` |
| (R7.3) | an $\alpha_{12}$ term gives the resultants of the matching rotated orthotropic ply | `test_alpha12_matches_rotated_orthotropic_ply`, `test_alpha12_with_rotated_stiffness_matches_rotated_ply` |
| Item 2 | a ply refuses $\alpha_{23}$, $\alpha_{13}$, $\beta_{23}$, $\beta_{13}$ | `test_ply_refuses_transverse_shear_expansion` |
| (R7.7) | against numerical integration of (R7.5), with gradients | `test_resultants_match_numerical_integration` |
| (R7.6) | with an offset, the gradients act about the mid-plane | `test_offset_laminate_gradients_act_about_the_mid_plane` |
| (R7.8) | a free ply expands by $\boldsymbol\alpha\Delta T$ without curvature | `test_free_single_ply_expands_without_curvature` |
| (R7.7), (R7.8) | Hyer's published curvature of $[0_n/90_n]$ laminates after cure | `test_cured_curvature_matches_hyer` |
| Section 3.4 | a symmetric laminate has no thermal moment | `test_symmetric_laminate_uniform_state_has_no_thermal_moment` |
| (R7.4) | the free strain is taken off the mechanical strain | `test_hygrothermal_state_is_taken_off_the_mechanical_strain` |
| (R7.13) | a linear profile reproduces the linear state; piecewise-constant equals the sum of uniform plies; quadratic against the closed form in CLPT and RZT; degree 6 against a 12-point rule; eigenstrain $\boldsymbol\alpha\Delta T$ against $\Delta T$; first-ply failure holds the eigenstrain fixed | `tests/test_hygrothermal_profile.py` |
| (R7.10) | linear interpolation, the table limits, and ply replacement | `test_interpolation_is_linear_between_cards`, `test_outside_the_table`, `test_laminate_at_temperature_replaces_matching_plies` |
| (R7.10) | the shear terms interpolate too | `test_temperature_table_interpolates_shear_terms` |

## 8. References

Cited above: {cite:t}`jones1999` for the hygrothermal strains and resultants of
laminates. Full entries are in the [bibliography](R0_notation.md#bibliography).
