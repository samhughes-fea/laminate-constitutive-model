# R4 · Generalised section matrices and first-order shear deformation

## 1. Problem

CLPT (R3) neglects transverse shear deformation. The shear-deformable theories of
this package, first-order shear deformation (FSDT), refined zig-zag (R5) and
layerwise (R6), all add terms to the in-plane displacement through the thickness.
This document writes them in one form, the generalised section, so that a shell
element computes every theory's section stiffness the same way. It then derives
FSDT as the case with no added terms, including its shear correction factor
$k = 5/6$ and its transverse shear stress.

## 2. Definitions and assumptions

1. **Rotations.** $\boldsymbol\beta = [\beta_x, \beta_y]^\mathsf{T}$ are the rotations
   of the normal, defined so that $u = u_0 + z\beta_x$ and $v = v_0 + z\beta_y$. In
   CLPT $\boldsymbol\beta = -\nabla w_0$.
2. **Enrichment.** $m$ functions of the thickness coordinate, $\mathbf{H}_j(z)$,
   $j = 1, \ldots, m$, each a 2 x 2 matrix, with amplitudes
   $\mathbf{a}_j(x, y) = [a_{jx}, a_{jy}]^\mathsf{T}$ that become extra degrees of
   freedom of the shell element. A theory may use none ($m = 0$).
3. **Tabulation.** Each $\mathbf{H}_j$ is continuous and linear between tabulation
   heights (the ply interfaces, or finer). Its derivative $\mathbf{H}_j'$ is
   constant between them and may jump at a tabulated height; at such a height the
   package takes the interval above or below as asked.
4. **Assumption A1.** $w = w_0(x, y)$ does not vary through the thickness, so
   $\varepsilon_{33}$ is not modelled and each ply stays in plane stress (R1,
   Section 3.6).
5. **Assumption A2.** Plies are linear elastic and perfectly bonded, as in R3.

## 3. Derivation

### 3.1 Displacement field

Adding the enrichment to the first-order field of definition 1 gives

\begin{equation*}
\begin{bmatrix} u \\ v \end{bmatrix}
= \begin{bmatrix} u_0 \\ v_0 \end{bmatrix} + z\,\boldsymbol\beta
+ \sum_{j=1}^{m}\mathbf{H}_j(z)\,\mathbf{a}_j,\qquad w = w_0 .
\tag{R4.1}
\end{equation*}

### 3.2 In-plane strain

Differentiating (R4.1) in $x$ and $y$ as in (R3.3), the first two terms give
$\boldsymbol\varepsilon^0 + z\boldsymbol\kappa$ with
$\boldsymbol\kappa = [\partial\beta_x/\partial x,\ \partial\beta_y/\partial y,\
\partial\beta_x/\partial y + \partial\beta_y/\partial x]^\mathsf{T}$. Each enrichment
term contributes $\mathbf{M}(\mathbf{H}_j)\,\nabla\mathbf{a}_j$, where
$\nabla\mathbf{a}_j = [\partial a_{jx}/\partial x,\ \partial a_{jx}/\partial y,\
\partial a_{jy}/\partial x,\ \partial a_{jy}/\partial y]^\mathsf{T}$ and

\begin{equation*}
\mathbf{M}(\mathbf{H}) =
\begin{bmatrix}
H_{11} & 0 & H_{12} & 0\\
0 & H_{21} & 0 & H_{22}\\
H_{21} & H_{11} & H_{22} & H_{12}
\end{bmatrix}
\tag{R4.2}
\end{equation*}

collects $\partial u/\partial x$, $\partial v/\partial y$ and
$\partial u/\partial y + \partial v/\partial x$. Stacking the terms gives the
in-plane strain as a product of a matrix of $z$ and a vector of the section's
generalised strains,

\begin{equation*}
\boldsymbol\varepsilon(z) = \mathbf{E}(z)\,\mathbf{e},\qquad
\mathbf{E}(z) = \left[\ \mathbf{I}\ \ z\mathbf{I}\ \ \mathbf{M}(\mathbf{H}_1)\ \cdots\ \mathbf{M}(\mathbf{H}_m)\ \right],\qquad
\mathbf{e} = \left[\boldsymbol\varepsilon^0;\ \boldsymbol\kappa;\ \nabla\mathbf{a}_1;\ \ldots;\ \nabla\mathbf{a}_m\right],
\tag{R4.3}
\end{equation*}

with $\mathbf{E}$ of size $3 \times (6 + 4m)$.

### 3.3 Transverse shear strain

With A1, $\gamma_{xz} = \partial u/\partial z + \partial w/\partial x$ and
$\gamma_{yz} = \partial v/\partial z + \partial w/\partial y$. Differentiating
(R4.1) in $z$ and writing the result in the shear order $[yz, xz]$ of R0 gives

\begin{equation*}
\boldsymbol\gamma(z) = \mathbf{E}_s(z)\,\mathbf{s},\qquad
\mathbf{E}_s(z) = \left[\ \mathbf{I}\ \ \mathbf{P}\mathbf{H}_1'(z)\ \cdots\ \mathbf{P}\mathbf{H}_m'(z)\ \right],\qquad
\mathbf{s} = \left[\boldsymbol\gamma^0;\ \mathbf{a}_1;\ \ldots;\ \mathbf{a}_m\right],
\tag{R4.4}
\end{equation*}

where $\boldsymbol\gamma^0 = [\beta_y + \partial w_0/\partial y,\
\beta_x + \partial w_0/\partial x]^\mathsf{T}$ is the shear strain of the first-order
field, $\mathbf{P} = \left[\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right]$
swaps the displacement order $[x, y]$ into the shear order $[yz, xz]$, and
$\mathbf{E}_s$ is of size $2 \times (2 + 2m)$.

### 3.4 Section matrices

The strain energy per unit area of the plate is the integral through the thickness
of the ply energy densities. Substituting (R4.3), (R4.4) and the ply laws (R2.5),
(R2.7) gives

\begin{equation*}
\mathcal{U} = \frac12\int_{z_0}^{z_N}\left(\boldsymbol\varepsilon^\mathsf{T}\bar{\mathbf{Q}}\,\boldsymbol\varepsilon
+ \boldsymbol\gamma^\mathsf{T}\bar{\mathbf{Q}}_s\boldsymbol\gamma\right)\mathrm{d}z
= \frac12\,\mathbf{e}^\mathsf{T}\mathbf{C}_{ee}\,\mathbf{e} + \frac12\,\mathbf{s}^\mathsf{T}\mathbf{C}_{ss}\,\mathbf{s},
\tag{R4.5}
\end{equation*}

which defines the generalised section matrices

\begin{equation*}
\mathbf{C}_{ee} = \int_{z_0}^{z_N}\mathbf{E}^\mathsf{T}\bar{\mathbf{Q}}\,\mathbf{E}\,\mathrm{d}z,\qquad
\mathbf{C}_{ss} = \int_{z_0}^{z_N}\mathbf{E}_s^\mathsf{T}\bar{\mathbf{Q}}_s\mathbf{E}_s\,\mathrm{d}z .
\tag{R4.6}
\end{equation*}

Both are symmetric. No shear correction factor appears: in the enriched theories
the functions $\mathbf{H}_j$ carry the warping of the section that a correction
factor otherwise approximates (Section 3.6).

With $m = 0$, $\mathbf{E} = [\mathbf{I}\ \ z\mathbf{I}]$ and $\mathbf{E}_s = \mathbf{I}$,
and (R4.6) evaluates to

\begin{equation*}
\mathbf{C}_{ee} = \int_{z_0}^{z_N}\begin{bmatrix}\bar{\mathbf{Q}} & z\bar{\mathbf{Q}}\\ z\bar{\mathbf{Q}} & z^2\bar{\mathbf{Q}}\end{bmatrix}\mathrm{d}z
= \begin{bmatrix}\mathbf{A} & \mathbf{B}\\ \mathbf{B} & \mathbf{D}\end{bmatrix},\qquad
\mathbf{C}_{ss} = \sum_k \bar{\mathbf{Q}}_{s,k}\,h_k,
\tag{R4.7}
\end{equation*}

the ABD of (R3.8) and the uncorrected shear stiffness. For $m > 0$ the leading
blocks of $\mathbf{C}_{ee}$ and $\mathbf{C}_{ss}$ are the same matrices, because
the first columns of $\mathbf{E}$ and $\mathbf{E}_s$ do not change.

### 3.5 Exact integration

Between two consecutive tabulation heights, $\mathbf{E}$ is linear in $z$ and
$\mathbf{E}_s$ constant, and $\bar{\mathbf{Q}}$ and $\bar{\mathbf{Q}}_s$ are constant
provided the tabulation includes the ply interfaces. The integrands of (R4.6) are
then polynomials of degree at most 2 on each interval, and three-point
Gauss–Legendre quadrature, exact to degree 5, integrates them without error:

\begin{equation*}
\int_{z_a}^{z_b} f(z)\,\mathrm{d}z = \frac{z_b - z_a}{2}\sum_{g=1}^{3} w_g\,
f\!\left(\frac{z_a + z_b}{2} + \frac{z_b - z_a}{2}\,\xi_g\right),\quad
\xi_g \in \{-\sqrt{3/5},\ 0,\ \sqrt{3/5}\},\quad w_g \in \{\tfrac59, \tfrac89, \tfrac59\}.
\tag{R4.8}
\end{equation*}

### 3.6 First-order shear deformation theory

FSDT is the generalised section with $m = 0$ {cite:p}`reissner1945,mindlin1951,reddy2004`.
By (R4.4) its shear strain $\boldsymbol\gamma = \boldsymbol\gamma^0$ is uniform
through the thickness, so in ply $k$

\begin{equation*}
\boldsymbol\tau_k = \bar{\mathbf{Q}}_{s,k}\,\boldsymbol\gamma^0,
\tag{R4.9}
\end{equation*}

which is constant in each ply, jumps at interfaces where $\bar{\mathbf{Q}}_s$
changes, and is not zero on the faces. Equilibrium requires the opposite on all
three counts, and the uniform strain overestimates the shear stiffness. FSDT
corrects the stiffness, not the profile, with a factor $k$:

\begin{equation*}
\mathbf{A}_s = k\sum_k \bar{\mathbf{Q}}_{s,k}\,h_k .
\tag{R4.10}
\end{equation*}

The value of $k$ follows from equating two expressions of the shear strain energy
of a homogeneous plate, of shear modulus $G$ (a scalar here), carrying a shear resultant $q$
{cite:p}`reddy2004`. With the parabolic stress (R3.12), which satisfies
equilibrium, the energy per unit area is

\begin{equation*}
\mathcal{U}_s = \frac12\int_{-h/2}^{h/2}\frac{\tau^2}{G}\,\mathrm{d}\zeta
= \frac{9q^2}{8h^2G}\int_{-h/2}^{h/2}\left(1 - \frac{4\zeta^2}{h^2}\right)^2\mathrm{d}\zeta
= \frac{9q^2}{8h^2G}\cdot\frac{8h}{15} = \frac{3q^2}{5hG},
\tag{R4.11}
\end{equation*}

while the uniform strain of FSDT, with $q = A_s\gamma^0$, stores
$\mathcal{U}_s = q^2/(2A_s)$. Equating the two gives

\begin{equation*}
A_s = \frac56\,hG,\qquad k = \frac56 .
\tag{R4.12}
\end{equation*}

The derivation holds for a homogeneous section; for a laminate $k = 5/6$ is an
approximation, and the zig-zag and layerwise theories of R5 and R6 replace it.

**Energy-consistent factor.** The same argument works for any stack
{cite:p}`whitney1973`. In cylindrical bending along $y$, the bending stress is
$\sigma_{yy} = E(z)(z - z_n)\kappa$ with $E = \bar Q_{22}$ of each ply, the neutral
axis $z_n = \int E z\,dz / \int E\,dz$ and $D = \int E (z - z_n)^2 dz$. Equilibrium
with a shear resultant $q$ gives $\tau(z) = \frac{q}{D}\int_{z_b}^{z} E(\zeta)
(\zeta - z_n)\,d\zeta$, which stores $\tfrac12 q^2 \int \tau^2/(q^2 G)\,dz$ with
$G = \bar Q_{s,11}$ (the $yz$ entry). Matching $q^2/(2A)$:

\begin{equation*}
A_{yz} = \Big(\int \frac{\hat\tau^2}{G}\,dz\Big)^{-1},\qquad
k_{yz} = \frac{A_{yz}}{\int G\,dz},\qquad
A_{s,ij} = \sqrt{k_i k_j}\sum \bar Q_{s,ij} h ,
\tag{R4.13}
\end{equation*}

with $\hat\tau = \tau/q$, and $k_{xz}$ the same with $\bar Q_{11}$ and the $xz$ entry.
$\hat\tau$ is quadratic in each ply, so three Gauss points per ply integrate it
exactly. A homogeneous section gives $k = 5/6$ again. A sandwich with thin faces at
distance $d$ on a core of thickness $t_c$ gives $A \approx G_c d^2/t_c$, the
classical sandwich shear stiffness, where $k = 5/6$ is dominated by the faces and can
overstate it several times.

### 3.7 The condensed section

A shell element with six degrees of freedom per node uses only the leading blocks:
the 6 x 6 ABD and a 2 x 2 shear stiffness $\mathbf{A}_s$, relating
$\mathbf{q} = \mathbf{A}_s\boldsymbol\gamma^0$. Every theory provides this condensed
section: CLPT with the penalty (R3.11), FSDT with (R4.10), R5 and R6 by condensing
their enrichment.

## 4. Algorithm

1. Ask the theory for its condensed section (ABD and $\mathbf{A}_s$) and its
   enrichment. With no enrichment, the generalised section is the condensed one.
2. Otherwise, split the thickness at the tabulation heights of the enrichment and,
   on each interval, find the ply it lies in.
3. On each interval, evaluate $\mathbf{E}$ and $\mathbf{E}_s$ at the three Gauss
   points of (R4.8) and accumulate (R4.6).
4. Symmetrise the sums, $\tfrac12(\mathbf{C} + \mathbf{C}^\mathsf{T})$, to remove
   round-off asymmetry.

## 5. Implementation

| Result | Implemented in |
|---|---|
| (R4.1), item 3 | {py:class}`~laminate_constitutive_model.ThroughThicknessBasis` and its {py:meth}`evaluate <laminate_constitutive_model.ThroughThicknessBasis.evaluate>` |
| (R4.2) | `laminate_kinematics.membrane_operator` |
| (R4.3), (R4.4) | `laminate_kinematics.strain_operators_at` |
| (R4.6), (R4.8) | `laminate_kinematics.generalized_section`, returning a {py:class}`~laminate_constitutive_model.GeneralizedSection`; also `SectionModel.generalized_section` |
| (R4.7) | {py:func}`~laminate_constitutive_model.integrate_abd`, `laminate_kinematics.integrate_shear` |
| (R4.9) | {py:meth}`ThroughThicknessRecovery.transverse_shear_stress <laminate_constitutive_model.ThroughThicknessRecovery.transverse_shear_stress>`, which `FSDTModel` inherits |
| (R4.10), (R4.12) | {py:meth}`FSDTModel.transverse_shear_matrix <laminate_constitutive_model.FSDTModel.transverse_shear_matrix>`, with `shear_correction` (default 5/6) |
| (R4.13) | {py:func}`~laminate_constitutive_model.equilibrium_shear_correction`; `FSDTModel(shear_correction="equilibrium")` |
| Section 3.7 | {py:meth}`SectionModel.section_stiffness <laminate_constitutive_model.SectionModel.section_stiffness>`, returning a {py:class}`~laminate_constitutive_model.SectionStiffness` |

## 6. Limits

1. **No thickness stretch.** A1 omits $\varepsilon_{33}$ and $\sigma_{33}$ in every
   theory here; Pagano's solution (R10) includes them.
2. **FSDT stresses.** (R4.9) is not the interlaminar shear stress: it is
   discontinuous at interfaces and non-zero on the faces. Use the
   equilibrium recovery of R8 Section 3.7 for interlaminar shear.
3. **The value of $k$.** $5/6$ is exact in energy only for a homogeneous section.
   For sandwich or strongly graded stacks it can be far from the energetically
   consistent value; `shear_correction` accepts any value in $(0, 1]$, or
   `"equilibrium"` for (R4.13). (R4.13) assumes cylindrical bending in each
   direction separately; the off-diagonal entry is scaled by $\sqrt{k_i k_j}$. It is
   compared with an exact solution for 0° faces on a foam core only (V7), not for
   angled plies.
4. **Tabulation must include the interfaces.** (R4.8) is exact only if no interval
   spans two plies; every basis in the package is tabulated at the ply interfaces
   or a refinement of them.

## 7. Verification

These results are checked by `tests/test_kinematics.py`; [V2](../v/V2_through_thickness.md) lists each check with its measured error and tolerance.

| Result | Check | Test |
|---|---|---|
| (R4.7) | the leading blocks of $\mathbf{C}_{ee}$ and $\mathbf{C}_{ss}$ of the enriched theories are ABD and $\sum\bar{\mathbf{Q}}_s h$ | `test_generalised_section_contains_the_classical_blocks` |
| (R4.10) | $\mathbf{A}_s$ equals $k\sum\bar{\mathbf{Q}}_s h$, for $k = 5/6$ and $k = 1$ | `test_fsdt_shear_correction` |
| (R4.11), (R4.12) | the parabolic-stress energy of one ply equals the energy of FSDT with $k = 5/6$ | `test_shear_correction_matches_parabolic_shear_energy` |
| (R4.9) | FSDT shear stress jumps at interfaces | `test_fsdt_shear_stress_jumps_at_interfaces` |
| (R4.13) | $k = 5/6$ for one angled ply; a thin-faced sandwich within 2 % of $G_c d^2/t_c$; a mixed unsymmetric stack against an independent fine-grid integration to $10^{-5}$ | `test_equilibrium_shear_correction_of_a_homogeneous_section_is_five_sixths`, `test_equilibrium_shear_of_a_sandwich_is_the_core_over_the_face_distance`, `test_equilibrium_shear_correction_matches_quadrature` |

## 8. References

Cited above: {cite:t}`reissner1945` and {cite:t}`mindlin1951` for first-order shear
deformation plate theory, and {cite:t}`reddy2004` for its laminated form and the
shear correction factor, and {cite:t}`whitney1973` for the energy-consistent factor
of a laminate. Full entries are in the
[bibliography](R0_notation.md#bibliography).
