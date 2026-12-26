# R3 · Classical laminate theory and the ABD matrix, with offsets

## 1. Problem

A shell element needs the laminate as a section: a relation between the resultant
forces and moments per unit width and the strains and curvatures of a reference
surface. This document derives that relation, the ABD matrix of classical
laminated plate theory (CLPT), for a stack of plies whose reference surface need
not be the mid-plane. It then derives how an offset changes the matrix, and the
two shear quantities the package attaches to the otherwise shear-rigid CLPT
section: a penalty shear stiffness and a parabolic transverse shear stress.

## 2. Definitions and assumptions

1. **Stack.** $N$ plies, numbered $k = 1, \ldots, N$ from the bottom, of thickness
   $h_k$ and laminate thickness $h = \sum_k h_k$. Ply $k$ has the stiffness
   $\bar{\mathbf{Q}}_k$ of (R2.5) and $\bar{\mathbf{Q}}_{s,k}$ of (R2.7).
2. **Reference surface and offset.** The coordinate $z$ is measured along the
   laminate normal from the reference surface. The mid-plane lies at $z = e$, where
   $e$ is the offset (`Laminate.offset`, zero by default). $\zeta = z - e$ is the
   height above the mid-plane.
3. **Ply faces.** Ply $k$ occupies $z_{k-1} \le z \le z_k$, with
   $z_0 = e - h/2$, $z_N = e + h/2$ and, in between, the interfaces of (R3.1).
4. **Assumption A1 (Kirchhoff).** Straight lines normal to the reference surface
   stay straight, normal to it and of unchanged length. The transverse shear
   strains are therefore zero, and $w$ does not vary through the thickness.
5. **Assumption A2.** Each ply is in plane stress (R1, Section 3.6), linear elastic,
   and perfectly bonded to its neighbours, so the displacements are continuous
   across interfaces.

## 3. Derivation

### 3.1 Ply faces

Stacking the plies upwards from the bottom face, $z_0 = e - h/2$, gives

\begin{equation*}
z_k = e - \frac{h}{2} + \sum_{j=1}^{k} h_j,\qquad k = 0, \ldots, N.
\tag{R3.1}
\end{equation*}

### 3.2 Kinematics

Let $u_0, v_0, w_0$ be the displacements of the reference surface. By A1 a normal
rotates rigidly with the slopes of the deflected surface, so a point at height $z$
moves by

\begin{equation*}
u = u_0 - z\,\frac{\partial w_0}{\partial x},\qquad
v = v_0 - z\,\frac{\partial w_0}{\partial y},\qquad
w = w_0 .
\tag{R3.2}
\end{equation*}

Differentiating (R3.2) with the small-strain definitions
$\varepsilon_x = \partial u/\partial x$, $\varepsilon_y = \partial v/\partial y$ and
$\gamma_{xy} = \partial u/\partial y + \partial v/\partial x$ gives

\begin{equation*}
\varepsilon_x = \frac{\partial u_0}{\partial x} - z\frac{\partial^2 w_0}{\partial x^2},\quad
\varepsilon_y = \frac{\partial v_0}{\partial y} - z\frac{\partial^2 w_0}{\partial y^2},\quad
\gamma_{xy} = \frac{\partial u_0}{\partial y} + \frac{\partial v_0}{\partial x}
- 2z\frac{\partial^2 w_0}{\partial x\,\partial y},
\tag{R3.3}
\end{equation*}

while $\gamma_{xz} = \gamma_{yz} = 0$ by A1. Collecting the terms that do not depend
on $z$ and those that do gives the strain field

\begin{equation*}
\boldsymbol\varepsilon(z) = \boldsymbol\varepsilon^0 + z\,\boldsymbol\kappa,\qquad
\boldsymbol\varepsilon^0 =
\begin{bmatrix}
\partial u_0/\partial x\\ \partial v_0/\partial y\\
\partial u_0/\partial y + \partial v_0/\partial x
\end{bmatrix},\qquad
\boldsymbol\kappa =
\begin{bmatrix}
-\partial^2 w_0/\partial x^2\\ -\partial^2 w_0/\partial y^2\\
-2\,\partial^2 w_0/\partial x\,\partial y
\end{bmatrix},
\tag{R3.4}
\end{equation*}

linear in $z$ and continuous through the whole stack {cite:p}`reddy2004`.

### 3.3 Stresses and resultants

Within ply $k$ the stress follows from (R2.5) and (R3.4):

\begin{equation*}
\boldsymbol\sigma(z) = \bar{\mathbf{Q}}_k\left(\boldsymbol\varepsilon^0 + z\,\boldsymbol\kappa\right),
\qquad z_{k-1} \le z \le z_k,
\tag{R3.5}
\end{equation*}

which is piecewise linear and, unlike the strain, jumps at interfaces where
$\bar{\mathbf{Q}}$ changes. The resultants per unit width are the force and the
moment about the reference surface of this stress:

\begin{equation*}
\mathbf{N} = \int_{z_0}^{z_N}\boldsymbol\sigma\,\mathrm{d}z,\qquad
\mathbf{M} = \int_{z_0}^{z_N}\boldsymbol\sigma\,z\,\mathrm{d}z,
\tag{R3.6}
\end{equation*}

with $\mathbf{N} = [N_x, N_y, N_{xy}]^\mathsf{T}$ and
$\mathbf{M} = [M_x, M_y, M_{xy}]^\mathsf{T}$. Substituting (R3.5), splitting the
integrals ply by ply and integrating the polynomials in $z$ exactly gives

\begin{equation*}
\begin{aligned}
\mathbf{N} &= \sum_{k=1}^{N}\bar{\mathbf{Q}}_k\left[(z_k - z_{k-1})\,\boldsymbol\varepsilon^0
+ \tfrac12(z_k^2 - z_{k-1}^2)\,\boldsymbol\kappa\right],\\
\mathbf{M} &= \sum_{k=1}^{N}\bar{\mathbf{Q}}_k\left[\tfrac12(z_k^2 - z_{k-1}^2)\,\boldsymbol\varepsilon^0
+ \tfrac13(z_k^3 - z_{k-1}^3)\,\boldsymbol\kappa\right].
\end{aligned}
\tag{R3.7}
\end{equation*}

Collecting the coefficients of $\boldsymbol\varepsilon^0$ and $\boldsymbol\kappa$
defines the ABD matrix {cite:p}`jones1999`:

\begin{equation*}
\begin{bmatrix}\mathbf{N}\\ \mathbf{M}\end{bmatrix}
=
\begin{bmatrix}\mathbf{A} & \mathbf{B}\\ \mathbf{B} & \mathbf{D}\end{bmatrix}
\begin{bmatrix}\boldsymbol\varepsilon^0\\ \boldsymbol\kappa\end{bmatrix},\quad
\mathbf{A} = \sum_k \bar{\mathbf{Q}}_k h_k,\quad
\mathbf{B} = \tfrac12\sum_k \bar{\mathbf{Q}}_k (z_k^2 - z_{k-1}^2),\quad
\mathbf{D} = \tfrac13\sum_k \bar{\mathbf{Q}}_k (z_k^3 - z_{k-1}^3).
\tag{R3.8}
\end{equation*}

$\mathbf{A}$ is the extensional stiffness (N/m), $\mathbf{B}$ the
extension–bending coupling (N) and $\mathbf{D}$ the bending stiffness (N·m). Each
is symmetric because every $\bar{\mathbf{Q}}_k$ is, so the 6 x 6 matrix is
symmetric. (R3.8) is exact under A1 and A2: no quadrature is involved.

### 3.4 Limiting cases

For a single ply of thickness $h$ about its own mid-plane ($N = 1$, $e = 0$,
$z_0 = -h/2$, $z_1 = h/2$), (R3.8) reduces to

\begin{equation*}
\mathbf{A} = \bar{\mathbf{Q}}\,h,\qquad \mathbf{B} = \mathbf{0},\qquad
\mathbf{D} = \bar{\mathbf{Q}}\,\frac{h^3}{12}.
\tag{R3.9}
\end{equation*}

Three further cases follow from (R3.8) by inspection:

- a stack symmetric about its mid-plane, with $e = 0$, has $\mathbf{B} = \mathbf{0}$,
  because the contributions of mirrored plies to $z_k^2 - z_{k-1}^2$ cancel;
- a balanced stack, in which every $+\theta$ ply has a $-\theta$ ply of the same
  material and thickness, has $A_{16} = A_{26} = 0$, because $\bar Q_{16}$ and
  $\bar Q_{26}$ in (R2.11) are odd in $\theta$;
- a two-ply $[0/90]$ stack of ply thickness $t$ about its mid-plane has
  $B_{11} = \tfrac12(Q_{22} - Q_{11})\,t^2$, from the two terms of (R3.8) with
  $z = -t, 0, t$.

### 3.5 Offset reference surface

Write the faces as $z_k = \zeta_k + e$, where $\zeta_k$ are the faces measured from
the mid-plane, and let $\mathbf{A}_0$, $\mathbf{B}_0$ and $\mathbf{D}_0$ be (R3.8)
evaluated with the $\zeta_k$. Expanding
$z_k^2 - z_{k-1}^2 = (\zeta_k^2 - \zeta_{k-1}^2) + 2e\,h_k$ and
$z_k^3 - z_{k-1}^3 = (\zeta_k^3 - \zeta_{k-1}^3) + 3e(\zeta_k^2 - \zeta_{k-1}^2) + 3e^2h_k$
and substituting in (R3.8) gives the parallel-axis rule

\begin{equation*}
\mathbf{A} = \mathbf{A}_0,\qquad
\mathbf{B} = \mathbf{B}_0 + e\,\mathbf{A}_0,\qquad
\mathbf{D} = \mathbf{D}_0 + 2e\,\mathbf{B}_0 + e^2\mathbf{A}_0 .
\tag{R3.10}
\end{equation*}

An offset laminate therefore has $\mathbf{B} \neq \mathbf{0}$ even when the stack is
symmetric. The package does not apply (R3.10); it evaluates (R3.8) with the offset
faces of (R3.1) directly, and (R3.10) is the check.

### 3.6 Shear: penalty stiffness and parabolic stress

A1 makes CLPT shear-rigid, so it has no transverse shear law. A C0 shell element
cannot impose $\gamma_{xz} = \gamma_{yz} = 0$ exactly, and imposes it instead with a
penalty: a shear stiffness much larger than the physical one,

\begin{equation*}
\mathbf{A}_s = p\sum_k \bar{\mathbf{Q}}_{s,k}\,h_k,
\tag{R3.11}
\end{equation*}

where $p$ is the penalty factor (default 1000) and the sum is the shear stiffness
of R4 without a shear correction factor. The shear resultants
$\mathbf{q} = [Q_{yz}, Q_{xz}]^\mathsf{T} = \mathbf{A}_s\boldsymbol\gamma^0$ then
carry the shear force the element transmits.

The transverse shear stress cannot be recovered from a shear strain that A1 sets to
zero. For a homogeneous plate, integrating the in-plane equilibrium equations
through the thickness with traction-free faces gives a parabolic profile
{cite:p}`reddy2004`, which the package uses for every CLPT section:

\begin{equation*}
\boldsymbol\tau(\zeta) = \frac{3}{2h}\left(1 - \frac{4\zeta^2}{h^2}\right)\mathbf{q},
\qquad \zeta = z - e .
\tag{R3.12}
\end{equation*}

This is an approximation for a laminate: the exact equilibrium profile is
piecewise polynomial and depends on the stack. (R3.12) is zero on both faces and
integrates to the resultant,

\begin{equation*}
\int_{-h/2}^{h/2}\frac{3}{2h}\left(1 - \frac{4\zeta^2}{h^2}\right)\mathrm{d}\zeta
= \frac{3}{2h}\left(h - \frac{h}{3}\right) = 1,
\tag{R3.13}
\end{equation*}

so it is statically consistent with $\mathbf{q}$ whatever the stack.

### 3.7 Compliance, engineering constants and the load-to-strain solve

The ABD matrix is symmetric and, for any stack of plies with positive definite
$\mathbf{Q}$, positive definite, so it has an inverse, the laminate compliance

\begin{equation*}
\begin{bmatrix}\mathbf{a} & \mathbf{b}\\ \mathbf{b}^\mathsf{T} & \mathbf{d}\end{bmatrix}
= \begin{bmatrix}\mathbf{A} & \mathbf{B}\\ \mathbf{B} & \mathbf{D}\end{bmatrix}^{-1} .
\tag{R3.14}
\end{equation*}

With the hygrothermal resultants $\mathbf{N}^{ht}$, $\mathbf{M}^{ht}$ of (R7.7), the
constitutive law (R3.8) becomes $[\mathbf{N}; \mathbf{M}] = \mathbf{ABD}\,
[\boldsymbol\varepsilon^0; \boldsymbol\kappa] - [\mathbf{N}^{ht}; \mathbf{M}^{ht}]$,
so the reference-surface strains under applied resultants are

\begin{equation*}
\begin{bmatrix}\boldsymbol\varepsilon^0\\ \boldsymbol\kappa\end{bmatrix}
= \begin{bmatrix}\mathbf{a} & \mathbf{b}\\ \mathbf{b}^\mathsf{T} & \mathbf{d}\end{bmatrix}
\begin{bmatrix}\mathbf{N} + \mathbf{N}^{ht}\\ \mathbf{M} + \mathbf{M}^{ht}\end{bmatrix} .
\tag{R3.15}
\end{equation*}

These are total strains; R8 takes the free expansion off them before forming the
ply stress.

**Engineering constants.** Load the laminate by a uniform $N_x$ alone, with the
moments zero. By (R3.15) $\varepsilon^0_x = a_{11}N_x$, and the average stress is
$N_x/h$, so the effective modulus is $E_x = 1/(h\,a_{11})$. The same argument for
each load gives {cite:p}`jones1999`

\begin{equation*}
E_x = \frac{1}{h a_{11}},\quad E_y = \frac{1}{h a_{22}},\quad
G_{xy} = \frac{1}{h a_{66}},\quad
\nu_{xy} = -\frac{a_{12}}{a_{11}},\quad \nu_{yx} = -\frac{a_{12}}{a_{22}},
\tag{R3.16}
\end{equation*}

with Lekhnitskii's coupling coefficients $\eta_{xy,x} = a_{16}/a_{11}$,
$\eta_{xy,y} = a_{26}/a_{22}$, $\eta_{x,xy} = a_{16}/a_{66}$ and
$\eta_{y,xy} = a_{26}/a_{66}$. The flexural constants follow in the same way from a
moment $M_x$ alone and the bending stress $12 M_x z/h^3$ of a homogeneous plate:

\begin{equation*}
E^f_x = \frac{12}{h^3 d_{11}},\quad E^f_y = \frac{12}{h^3 d_{22}},\quad
G^f_{xy} = \frac{12}{h^3 d_{66}},\quad \nu^f_{xy} = -\frac{d_{12}}{d_{11}},
\tag{R3.17}
\end{equation*}

and so on. Both sets use the compliance about the laminate mid-plane ($e = 0$), so
they are properties of the stack and do not change with the offset. When
$\mathbf{B} \neq \mathbf{0}$ about the mid-plane, $\mathbf{a}$ and $\mathbf{d}$ are
blocks of the full inverse (R3.14), not $\mathbf{A}^{-1}$ and $\mathbf{D}^{-1}$: the
membrane constants are those of a laminate free to bend, and the flexural ones of a
laminate free to stretch. For a symmetric stack the two coincide.

Two limiting cases check (R3.16). For one ply at 0° it returns $E_1$, $E_2$,
$G_{12}$ and $\nu_{12}$, and the flexural constants equal the membrane ones. For a
quasi-isotropic stack $\mathbf{A} = h\,[[U_1, U_4, 0], [U_4, U_1, 0], [0, 0, U_5]]$
with the invariants of (R2.10), so $E_x = E_y = (U_1^2 - U_4^2)/U_1$,
$\nu_{xy} = U_4/U_1$ and $G_{xy} = U_5$ {cite:p}`tsai1968`.

## 4. Algorithm

(R3.1) is evaluated once, when the laminate is built. `integrate_abd` then loops
over the plies once, adding each term of (R3.8) with the exact differences of the
powers of the face heights. The penalty matrix (R3.11) is a sum over plies, and
(R3.12) is evaluated pointwise at the requested height. The compliance (R3.14) and
the solve (R3.15) use a dense LU factorisation of the 6 × 6 ABD matrix; the
constants (R3.16), (R3.17) invert the ABD of a copy of the laminate with zero offset.

## 5. Implementation

| Result | Implemented in |
|---|---|
| (R3.1) | {py:class}`~laminate_constitutive_model.Laminate` (on construction); `Laminate.z_interfaces`, {py:meth}`Laminate.ply_bounds <laminate_constitutive_model.Laminate.ply_bounds>`, {py:meth}`Laminate.with_offset <laminate_constitutive_model.Laminate.with_offset>` |
| (R3.4), (R3.5) | {py:func}`~laminate_constitutive_model.ply_stress_strain`, derived in R8 |
| (R3.8) | {py:func}`~laminate_constitutive_model.integrate_abd`; {py:meth}`CLPTModel.abd_matrix <laminate_constitutive_model.CLPTModel.abd_matrix>`; {py:class}`~laminate_constitutive_model.SectionStiffness` splits it into `A`, `B` and `D` |
| Section 3.4 | {py:meth}`Laminate.is_symmetric <laminate_constitutive_model.Laminate.is_symmetric>`, {py:meth}`Laminate.is_balanced <laminate_constitutive_model.Laminate.is_balanced>` (which tests $A_{16}$ and $A_{26}$) |
| (R3.11) | {py:meth}`CLPTModel.transverse_shear_matrix <laminate_constitutive_model.CLPTModel.transverse_shear_matrix>` |
| (R3.12) | {py:meth}`CLPTModel.transverse_shear_stress <laminate_constitutive_model.CLPTModel.transverse_shear_stress>` |
| (R3.14) | {py:func}`~laminate_constitutive_model.laminate_compliance` |
| (R3.15) | {py:func}`~laminate_constitutive_model.solve_strains` |
| (R3.16), (R3.17) | {py:func}`~laminate_constitutive_model.membrane_constants`, {py:func}`~laminate_constitutive_model.bending_constants`, {py:class}`~laminate_constitutive_model.EngineeringConstants` |

## 6. Limits

1. **Thin laminates.** A1 neglects transverse shear deformation, which matters when
   the span-to-thickness ratio is below about 20 or the plies differ strongly in
   shear stiffness; R4 to R6 relax it, and R10 gives the exact solution against
   which they are compared.
2. **No free-edge or interlaminar stresses.** Plane stress (A2) excludes
   $\sigma_{33}$, and (R3.12) is not the interlaminar shear of a laminate. R8 Section 3.7 recovers
   both from equilibrium, away from free edges.
3. **Penalty conditioning.** A large $p$ in (R3.11) enforces the Kirchhoff
   constraint more closely but worsens the conditioning of the element stiffness;
   the default is a compromise, not a converged value.
4. **Offsets.** The offset is a rigid shift of the reference surface. Plies of
   different reference surfaces (ply drops with a fixed outer mould line, for
   example) are not modelled: each laminate has one offset.

## 7. Verification

These results are checked by `tests/test_kinematics.py` and, from (R3.14) on, `tests/test_laminate_analysis.py`; [V1](../v/V1_ply_laminate.md) and [V2](../v/V2_through_thickness.md) list each check with its measured error and tolerance.

| Result | Check | Test |
|---|---|---|
| (R3.9) | ABD of one ply against the closed form | `test_abd_of_single_orthotropic_ply_matches_closed_form` |
| Section 3.4 | a symmetric stack has $\mathbf{B} = \mathbf{0}$ and a symmetric ABD | `test_abd_of_symmetric_laminate_has_no_coupling` |
| Section 3.4 | $B_{11}$ of a $[0/90]$ stack | `test_cross_ply_coupling_b11` |
| (R3.10) | ABD of an offset stack against the parallel-axis rule | `test_offset_moves_b_and_d_by_the_parallel_axis_rule` |
| (R3.11) | the penalty shear matrix | `test_clpt_shear_is_penalty` |
| (R3.12), (R3.13) | the parabolic stress vanishes on the faces and integrates to $\mathbf{q}$ | `test_clpt_parabolic_shear_integrates_to_resultant` |
| (R3.1) | interface heights and ply lookup | `test_laminate_geometry` (`tests/test_mechanics.py`) |
| (R3.14), (R3.15) | the compliance inverts ABD; the solve recovers the applied and hygrothermal resultants | `test_compliance_is_the_inverse_of_abd`, `test_solve_strains_inverts_abd`, `test_solve_strains_adds_hygrothermal_resultants` |
| (R3.15) | Kaw's free thermal strains and ply stresses of a cooled $[0/90/0]$ | `test_free_thermal_strain_of_kaw_laminate` |
| (R3.16), (R3.17) | one ply on and off axis, balanced symmetric stacks, the quasi-isotropic invariants, the bending constants, and offset independence | `test_single_ply_constants_are_the_ply_constants`, `test_off_axis_ply_constants_match_closed_form`, `test_balanced_symmetric_constants_match_closed_form`, `test_quasi_isotropic_constants_match_invariants`, `test_bending_constants_of_symmetric_laminate_match_d`, `test_constants_do_not_depend_on_the_offset` |

## 8. References

Cited above: {cite:t}`reddy2004` for the Kirchhoff kinematics and the parabolic
shear profile, {cite:t}`jones1999` for the ABD matrix and the laminate engineering
constants, and {cite:t}`tsai1968` for the quasi-isotropic constants. Full entries are in the
[bibliography](R0_notation.md#bibliography).
