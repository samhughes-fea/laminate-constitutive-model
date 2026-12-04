# R5 · Refined zig-zag theory

## 1. Problem

In a laminate whose plies differ in transverse shear stiffness, the in-plane
displacement through the thickness is not straight, as FSDT assumes, but bends at
every interface (a zig-zag), so that the transverse shear stress can be continuous
where the shear modulus jumps. The refined zig-zag theory (RZT) of
{cite:t}`tessler2010` adds one piecewise-linear zig-zag function, built from the
ply shear moduli, to the first-order field. This document derives that function in
the matrix form the package uses, which also covers plies at any angle, its
properties, the section it gives as an enrichment of R4, and the condensed
six-degree-of-freedom section with $\mathbf{A}_s = h\,\mathbf{G}$.

## 2. Definitions and assumptions

1. **Ply shear compliance.** $\mathbf{S}_k = \bar{\mathbf{Q}}_{s,k}^{-1}$, the
   inverse of (R2.7) for ply $k$, in shear order $[yz, xz]$.
2. **Zig-zag function** $\boldsymbol\phi(z)$: a 2 x 2 matrix function of $z$,
   continuous, linear within each ply, with slope $\boldsymbol\phi'(z) =
   \mathbf{b}_k$ in ply $k$. Its amplitudes $\boldsymbol\psi(x, y) =
   [\psi_{yz}, \psi_{xz}]^\mathsf{T}$ are the zig-zag degrees of freedom.
3. **Effective shear stiffness** $\mathbf{G}$, a symmetric positive definite
   2 x 2 matrix fixed in Section 3.3.
4. **Assumptions.** Those of R4: $w$ constant through the thickness, plies in
   plane stress, perfectly bonded and linear elastic.

## 3. Derivation

### 3.1 Kinematics

The RZT field is the first-order field of (R4.1) plus the zig-zag term
{cite:p}`tessler2010`. In shear order it reads

\begin{equation*}
\mathbf{P}\begin{bmatrix} u \\ v \end{bmatrix}
= \mathbf{P}\begin{bmatrix} u_0 \\ v_0 \end{bmatrix} + z\,\mathbf{P}\boldsymbol\beta
+ \boldsymbol\phi(z)\,\boldsymbol\psi,\qquad w = w_0,
\tag{R5.1}
\end{equation*}

with $\mathbf{P}$ the swap of (R4.4). Differentiating in $z$ as in Section 3.3 of
R4 gives the shear strain in ply $k$:

\begin{equation*}
\boldsymbol\gamma(z) = \boldsymbol\gamma^0 + \mathbf{b}_k\,\boldsymbol\psi,
\qquad z_{k-1} < z < z_k .
\tag{R5.2}
\end{equation*}

### 3.2 Slopes from uniform shear stress

The slopes are chosen so that, when $\boldsymbol\psi = \boldsymbol\gamma^0$, the
transverse shear stress is the same in every ply. Substituting (R5.2) with that
choice in the ply law (R2.7) and requiring the result to equal
$\mathbf{G}\boldsymbol\gamma^0$ for every $\boldsymbol\gamma^0$:

\begin{equation*}
\bar{\mathbf{Q}}_{s,k}\left(\mathbf{I} + \mathbf{b}_k\right) = \mathbf{G}
\qquad\Longrightarrow\qquad
\mathbf{b}_k = \mathbf{S}_k\,\mathbf{G} - \mathbf{I}.
\tag{R5.3}
\end{equation*}

For plies with $\bar{\mathbf{Q}}_s$ diagonal this is Tessler's scalar slope
$\beta_k = G/G_k - 1$ for each shear component.

### 3.3 Zig-zag function and the effective modulus

Integrating the slopes upwards from $\boldsymbol\phi(z_0) = \mathbf{0}$ at the bottom
face gives the values at the interfaces,

\begin{equation*}
\boldsymbol\phi(z_k) = \sum_{j=1}^{k}\mathbf{b}_j h_j
= \Bigl(\sum_{j=1}^{k}\mathbf{S}_j h_j\Bigr)\mathbf{G} - (z_k - z_0)\,\mathbf{I},
\tag{R5.4}
\end{equation*}

using (R5.3). The function must also vanish on the top face, so that the zig-zag
term does not change the face displacements. Setting $k = N$ in (R5.4) and
$\boldsymbol\phi(z_N) = \mathbf{0}$ fixes $\mathbf{G}$:

\begin{equation*}
\mathbf{G} = \left(\frac1h\sum_{k=1}^{N}\mathbf{S}_k\,h_k\right)^{-1},
\tag{R5.5}
\end{equation*}

the inverse of the thickness-weighted mean shear compliance: the plies act in
series, as springs carrying the same shear stress. Between interfaces
$\boldsymbol\phi$ is linear. The slope changes at interface $k$ by

\begin{equation*}
\mathbf{b}_{k+1} - \mathbf{b}_k = \left(\mathbf{S}_{k+1} - \mathbf{S}_k\right)\mathbf{G},
\tag{R5.6}
\end{equation*}

so the zig-zag bends only where the shear compliance jumps. A laminate whose plies
all have the same $\bar{\mathbf{Q}}_s$ has $\mathbf{G} = \bar{\mathbf{Q}}_s$,
$\mathbf{b}_k = \mathbf{0}$ and no zig-zag: RZT reduces to FSDT with $k = 1$.

### 3.4 Full RZT as an enrichment

With $\boldsymbol\psi$ kept as two extra degrees of freedom per node, RZT is the
generalised section of R4 with $m = 1$. Matching (R5.1) to (R4.1), with
$\mathbf{a}_1 = \mathbf{P}\boldsymbol\psi$, gives

\begin{equation*}
\mathbf{H}_1(z) = \mathbf{P}\,\boldsymbol\phi(z)\,\mathbf{P},
\tag{R5.7}
\end{equation*}

tabulated at the ply interfaces with the values (R5.4), and then
$\mathbf{P}\mathbf{H}_1'\mathbf{a}_1 = \mathbf{b}_k\boldsymbol\psi$ as in (R5.2). The
section matrices follow from (R4.6) with no shear correction factor. Their
zig-zag blocks are

\begin{equation*}
\mathbf{B}_\phi = \int\bar{\mathbf{Q}}\,\boldsymbol\Phi\,\mathrm{d}z,\qquad
\mathbf{D}_\phi = \int\bar{\mathbf{Q}}\,\boldsymbol\Phi\,z\,\mathrm{d}z,\qquad
\mathbf{D}_{\phi\phi} = \int\boldsymbol\Phi^\mathsf{T}\bar{\mathbf{Q}}\,\boldsymbol\Phi\,\mathrm{d}z,
\qquad \boldsymbol\Phi = \mathbf{M}\bigl(\mathbf{P}\boldsymbol\phi(z)\bigr),
\tag{R5.8}
\end{equation*}

the couplings of the zig-zag membrane strains to the membrane strains, to the
curvatures and to themselves, with $\mathbf{M}$ from (R4.2).

### 3.5 Condensed RZT

A six-degree-of-freedom shell cannot carry $\boldsymbol\psi$. Tying it to the mean
shear strain, $\boldsymbol\psi = \boldsymbol\gamma^0$, gives in ply $k$, by (R5.2)
and (R5.3),

\begin{equation*}
\boldsymbol\gamma_k = (\mathbf{I} + \mathbf{b}_k)\,\boldsymbol\gamma^0 = \mathbf{S}_k\mathbf{G}\,\boldsymbol\gamma^0,
\qquad
\boldsymbol\tau_k = \bar{\mathbf{Q}}_{s,k}\boldsymbol\gamma_k = \mathbf{G}\,\boldsymbol\gamma^0,
\tag{R5.9}
\end{equation*}

a shear stress that is the same in every ply and therefore continuous across
interfaces. Integrating it through the thickness gives the shear resultant
$\mathbf{q} = h\,\mathbf{G}\,\boldsymbol\gamma^0$, so the condensed section has

\begin{equation*}
\mathbf{A}_s = h\,\mathbf{G},
\tag{R5.10}
\end{equation*}

and the ABD of (R3.8) unchanged, since tying $\boldsymbol\psi$ to a shear strain
adds no membrane stiffness to the 6 x 6 section. (R5.10) is the series (Reuss)
bound of the shear stiffness, never stiffer than the uncorrected
$\sum\bar{\mathbf{Q}}_s h$, the parallel (Voigt) bound.

## 4. Algorithm

1. Invert each $\bar{\mathbf{Q}}_{s,k}$ and form $\mathbf{G}$ by (R5.5).
2. Form the slopes (R5.3) and the interface values (R5.4).
3. Condensed: return ABD from (R3.8) and $\mathbf{A}_s$ from (R5.10).
4. Full: if every slope is zero (to $10^{-10}$), return no enrichment, since the
   section is then FSDT with $k = 1$; otherwise tabulate (R5.7) at the interfaces
   and integrate (R4.6) as in R4.

## 5. Implementation

| Result | Implemented in |
|---|---|
| (R5.3) | {py:meth}`RefinedZigZagModel.zigzag_slopes <laminate_constitutive_model.RefinedZigZagModel.zigzag_slopes>` |
| (R5.4) | {py:meth}`RefinedZigZagModel.zigzag_interface_values <laminate_constitutive_model.RefinedZigZagModel.zigzag_interface_values>`, {py:meth}`zigzag_function <laminate_constitutive_model.RefinedZigZagModel.zigzag_function>` |
| (R5.5) | {py:meth}`RefinedZigZagModel.effective_shear_modulus <laminate_constitutive_model.RefinedZigZagModel.effective_shear_modulus>` (`laminate_kinematics.harmonic_shear_stiffness`) |
| (R5.6) | {py:meth}`RefinedZigZagModel.slope_discontinuities <laminate_constitutive_model.RefinedZigZagModel.slope_discontinuities>`, with the compliance jumps from {py:meth}`compliance_jumps <laminate_constitutive_model.RefinedZigZagModel.compliance_jumps>` |
| (R5.7) | {py:meth}`RefinedZigZagModel.enrichment <laminate_constitutive_model.RefinedZigZagModel.enrichment>` |
| (R5.8) | {py:meth}`RefinedZigZagModel.zigzag_stiffness <laminate_constitutive_model.RefinedZigZagModel.zigzag_stiffness>` |
| (R5.9) | {py:meth}`RefinedZigZagModel.shear_strain_operator <laminate_constitutive_model.RefinedZigZagModel.shear_strain_operator>` and `transverse_shear_stress` |
| (R5.10) | {py:meth}`RefinedZigZagModel.transverse_shear_matrix <laminate_constitutive_model.RefinedZigZagModel.transverse_shear_matrix>` |

`RefinedZigZagModel(condensed=True)` gives the six-degree-of-freedom section; the
default, `condensed=False`, keeps $\boldsymbol\psi$ as two extra degrees of
freedom per node.

## 6. Limits

1. **Condensed shear stress.** (R5.9) is uniform through the thickness, including
   the faces, where equilibrium requires zero. It is continuous at interfaces but
   is a mean value, not the equilibrium profile.
2. **One zig-zag function.** The theory has a single $\boldsymbol\phi$ for the whole
   stack. Stacks whose plies have strongly different in-plane stiffnesses, where
   the in-plane displacement varies differently in each ply, need the layerwise
   theory of R6.
3. **Angle-ply stacks.** With off-axis plies, $\bar{\mathbf{Q}}_s$ is not diagonal,
   and the matrix slopes (R5.3) couple the two shear components. This is the
   natural extension of the scalar theory, not a result of {cite:t}`tessler2010`.

## 7. Verification

These results are checked by `tests/test_kinematics.py`; [V2](../v/V2_through_thickness.md) lists each check with its measured error and tolerance.

| Result | Check | Test |
|---|---|---|
| Section 3.3 | a laminate of identical plies has no zig-zag and $\mathbf{A}_s = \sum\bar{\mathbf{Q}}_s h$ | `test_rzt_homogeneous_laminate_has_no_zigzag` |
| (R5.4)–(R5.6) | $\boldsymbol\phi$ vanishes on both faces, and the slope jumps equal $(\mathbf{S}_{k+1} - \mathbf{S}_k)\mathbf{G}$ | `test_rzt_zigzag_vanishes_on_faces_and_slope_jumps_follow_compliance` |
| (R5.9) | the shear stress is continuous across interfaces and equal to $\mathbf{G}\boldsymbol\gamma^0$ | `test_rzt_shear_stress_is_continuous_and_uniform` |
| (R5.8) | $\mathbf{D}_{\phi\phi}$ is symmetric positive semi-definite | `test_rzt_generalised_stiffness_shapes` |
| (R5.7) | the full section's leading blocks are ABD and $\sum\bar{\mathbf{Q}}_s h$ | `test_generalised_section_contains_the_classical_blocks` |
| (R5.10) | equals the condensed layerwise $\mathbf{A}_s$ of R6 | `test_layerwise_condensation_matches_rzt` |

## 8. References

Cited above: {cite:t}`tessler2010` for the refined zig-zag kinematics and the
definition of the zig-zag slopes and the effective shear modulus. Full entries are
in the [bibliography](R0_notation.md#bibliography).
