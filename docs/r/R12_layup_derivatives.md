# R12 · Layup derivatives: ply angle and ply thickness

## 1. Problem

A design or section solver that changes a layup needs the rate at which the ply and
laminate law change with each ply's angle and thickness: the rotated ply stiffness
$\bar{\mathbf{C}}$ and $\bar{\mathbf{Q}}$, the rotated free strain, the ABD matrix
(R3) and the free resultants $\mathbf{N}^{ht}$, $\mathbf{M}^{ht}$ (R7). This document
differentiates each of them in closed form. Together with the stress gradients of
the exposures (R9) they give a layup sensitivity by the chain rule.

## 2. Definitions and assumptions

1. **Angles and units.** $\theta$ is the ply angle of R1 and R2, given in degrees.
   **Every angle derivative is per degree**:
   $\mathrm{d}/\mathrm{d}\theta_{\deg} = (\pi/180)\,\mathrm{d}/\mathrm{d}\theta_{\mathrm{rad}}$.
   Multiply by $180/\pi$ for a derivative per radian. A prime on a rotation matrix,
   $\mathbf{T}'$, is its derivative per degree.
2. **Thickness.** $t_k$ is the thickness of ply $k$ (0 at the bottom), $z_i$ the
   $n + 1$ interface heights from the reference surface (R3.1) and $e$ the offset,
   the mid-plane height (R3, Section 3.5).
3. **Fixed surface.** A change of $t_k$ moves every interface above ply $k$, so a
   derivative must say what stays in place. The default, `"mid-plane"`, keeps the
   offset $e$: the reference surface ($z = 0$) and the mid-plane ($z = e$) both stay
   put and the faces move apart by $\tfrac12\,\mathrm{d}t_k$ each. `"bottom"` and
   `"top"` keep that face instead, and $e$ moves with the mid-plane; `"bottom"` is a
   skin laid up on a tool.
4. **Environmental fields.** A {py:class}`~laminate_constitutive_model.HygrothermalState`
   is defined in laminate coordinates about the mid-plane (R7, item 2). Under a
   thickness change the plies move through a field that stays in place, which is the
   derivative of the resultants as R7 defines them. A
   {py:class}`~laminate_constitutive_model.ThroughThicknessProfile` (R7, Section 3.6)
   is written in each ply's own coordinate $\zeta$ and carries no thickness, so it
   stretches with its ply. Its eigenstrain enters like any other free strain.
5. **Assumption A1.** The stiffness and expansion of each ply's material do not
   depend on $\theta$ or $t$; only the rotation and the geometry do.

## 3. Derivation

### 3.1 Rotations

The Bond matrices of R1 are a representation of the rotation about the thickness
axis, so a rotation by $-\theta$ undoes one by $\theta$:

\begin{equation*}
\mathbf{T}_\sigma(\theta)^{-1} = \mathbf{T}_\sigma(-\theta),\qquad
\mathbf{T}_\varepsilon(\theta)^{-1} = \mathbf{T}_\varepsilon(-\theta).
\tag{R12.1}
\end{equation*}

Differentiating (R1.10) entry by entry, with $c_2 = \cos 2\theta$ and
$s_2 = \sin 2\theta$,

\begin{equation*}
\mathbf{T}_\sigma' = \frac{\pi}{180}
\begin{bmatrix}
-s_2 & s_2 & 0 & 0 & 0 & 2c_2\\
s_2 & -s_2 & 0 & 0 & 0 & -2c_2\\
0 & 0 & 0 & 0 & 0 & 0\\
0 & 0 & 0 & -s & -c & 0\\
0 & 0 & 0 & c & -s & 0\\
-c_2 & c_2 & 0 & 0 & 0 & -2s_2
\end{bmatrix},
\tag{R12.2}
\end{equation*}

and, since the Reuter matrix does not depend on $\theta$, (R1.12) gives

\begin{equation*}
\mathbf{T}_\varepsilon' = \mathbf{R}\,\mathbf{T}_\sigma'\,\mathbf{R}^{-1}.
\tag{R12.3}
\end{equation*}

Rows and columns 1, 2 and 6 of (R12.2) are the derivative of the plane rotation
$\mathbf{T}$ (R2.1); rows and columns 4 and 5 are that of $\mathbf{T}_s$ (R2.3).

### 3.2 Rotated stiffness and free strain

Writing the rotated stiffness of R1 as
$\bar{\mathbf{C}} = \mathbf{T}_\sigma(-\theta)\,\mathbf{C}\,\mathbf{T}_\varepsilon(\theta)$
by (R12.1) and differentiating the product,

\begin{equation*}
\frac{\mathrm{d}\bar{\mathbf{C}}}{\mathrm{d}\theta} =
-\mathbf{T}_\sigma'(-\theta)\,\mathbf{C}\,\mathbf{T}_\varepsilon(\theta)
+\mathbf{T}_\sigma(-\theta)\,\mathbf{C}\,\mathbf{T}_\varepsilon'(\theta).
\tag{R12.4}
\end{equation*}

Nothing in (R12.4) assumes $\mathbf{C}$ is orthotropic; it holds for any $6\times6$
stiffness. A material-axes strain $\boldsymbol\varepsilon'$, a free strain or an
expansion vector with all six components, rotates to
$\boldsymbol\varepsilon = \mathbf{T}_\varepsilon(-\theta)\boldsymbol\varepsilon'$, so

\begin{equation*}
\frac{\mathrm{d}\boldsymbol\varepsilon}{\mathrm{d}\theta} =
-\mathbf{T}_\varepsilon'(-\theta)\,\boldsymbol\varepsilon'.
\tag{R12.5}
\end{equation*}

The plane-stress stiffness (R2.5),
$\bar{\mathbf{Q}} = \mathbf{T}(-\theta)\,\mathbf{Q}\,\mathbf{R}\,\mathbf{T}(\theta)\,\mathbf{R}^{-1}$,
differentiates the same way:

\begin{equation*}
\frac{\mathrm{d}\bar{\mathbf{Q}}}{\mathrm{d}\theta} =
-\mathbf{T}'(-\theta)\,\mathbf{Q}\,\mathbf{R}\,\mathbf{T}(\theta)\,\mathbf{R}^{-1}
+\mathbf{T}(-\theta)\,\mathbf{Q}\,\mathbf{R}\,\mathbf{T}'(\theta)\,\mathbf{R}^{-1},
\tag{R12.6}
\end{equation*}

again for any $\mathbf{Q}$, including one with $Q_{16}$ and $Q_{26}$ in material axes.
For an orthotropic $\mathbf{Q}$ the invariant form of R2 gives an independent closed
form, with $U_1 \ldots U_5$ of {cite:t}`tsai1968`:

\begin{equation*}
\frac{180}{\pi}\frac{\mathrm{d}}{\mathrm{d}\theta}
\begin{bmatrix}\bar Q_{11}\\ \bar Q_{22}\\ \bar Q_{12}\\ \bar Q_{66}\\ \bar Q_{16}\\ \bar Q_{26}\end{bmatrix}
=
\begin{bmatrix}
-2U_2\sin2\theta - 4U_3\sin4\theta\\
2U_2\sin2\theta - 4U_3\sin4\theta\\
4U_3\sin4\theta\\
4U_3\sin4\theta\\
U_2\cos2\theta + 4U_3\cos4\theta\\
U_2\cos2\theta - 4U_3\cos4\theta
\end{bmatrix}.
\tag{R12.7}
\end{equation*}

The transverse shear stiffness (R2.7) gives

\begin{equation*}
\frac{\mathrm{d}\bar{\mathbf{Q}}_s}{\mathrm{d}\theta} =
\mathbf{T}_s'^\mathsf{T}\mathbf{Q}_s\mathbf{T}_s + \mathbf{T}_s^\mathsf{T}\mathbf{Q}_s\mathbf{T}_s'.
\tag{R12.8}
\end{equation*}

### 3.3 Interfaces

The interfaces are $z_i = z_0 + \sum_{j<i} t_j$, and the fixed surface of item 3 sets
how the bottom face $z_0$ moves. Hence

\begin{equation*}
\frac{\partial z_i}{\partial t_k} = [\,i > k\,] + s,\qquad
s = \begin{cases}-\tfrac12 & \text{mid-plane}\\ 0 & \text{bottom}\\ -1 & \text{top}\end{cases},
\qquad
\frac{\partial e}{\partial t_k} = s + \tfrac12,
\tag{R12.9}
\end{equation*}

with $[\cdot]$ equal to 1 when true and 0 otherwise.

### 3.4 ABD

Each ply enters (R3.7) only through $\bar{\mathbf{Q}}_j$ and its face integrals
$h_{1,j}, h_{2,j}, h_{3,j}$. The angle of ply $k$ moves only $\bar{\mathbf{Q}}_k$:

\begin{equation*}
\frac{\partial\mathbf{ABD}}{\partial\theta_k} =
\begin{bmatrix}
h_{1,k}\,\bar{\mathbf{Q}}_k' & h_{2,k}\,\bar{\mathbf{Q}}_k'\\
h_{2,k}\,\bar{\mathbf{Q}}_k' & h_{3,k}\,\bar{\mathbf{Q}}_k'
\end{bmatrix},
\tag{R12.10}
\end{equation*}

with $\bar{\mathbf{Q}}_k'$ from (R12.6). The thickness of ply $k$ moves every face,
so with $v_i = \partial z_i/\partial t_k$ from (R12.9)

\begin{equation*}
\frac{\partial\mathbf{ABD}}{\partial t_k} = \sum_j
\begin{bmatrix}
(v_{j+1} - v_j)\bar{\mathbf{Q}}_j & (z_{j+1}v_{j+1} - z_jv_j)\bar{\mathbf{Q}}_j\\
(z_{j+1}v_{j+1} - z_jv_j)\bar{\mathbf{Q}}_j & (z_{j+1}^2v_{j+1} - z_j^2v_j)\bar{\mathbf{Q}}_j
\end{bmatrix}.
\tag{R12.11}
\end{equation*}

A symmetric stack has $\mathbf{B} = \mathbf{0}$, but $\partial\mathbf{B}/\partial t_k$
is not zero: thickening one ply breaks the symmetry.

### 3.5 Free resultants

In ply $j$ write $z = z_{m,j} + \zeta\,t_j/2$ with $\zeta\in[-1, 1]$ and
$z_{m,j} = \tfrac12(z_j + z_{j+1})$, and the in-plane free strain in laminate axes
as a polynomial $\boldsymbol\varepsilon_j(\zeta) = \sum_i \mathbf{e}_{i,j}\zeta^i$.
With $m_i = \int_{-1}^{1}\zeta^i\,\mathrm{d}\zeta$ ($2/(i+1)$ for even $i$, 0 for
odd), (R7.5) becomes

\begin{equation*}
\mathbf{N}_j = \bar{\mathbf{Q}}_j\frac{t_j}{2}\sum_i \mathbf{e}_{i,j}m_i,\qquad
\mathbf{M}_j = \bar{\mathbf{Q}}_j\frac{t_j}{2}\sum_i \mathbf{e}_{i,j}
\left(z_{m,j}m_i + \frac{t_j}{2}m_{i+1}\right),
\tag{R12.12}
\end{equation*}

exactly, and $\mathbf{N}^{ht} = \sum_j\mathbf{N}_j$, $\mathbf{M}^{ht} = \sum_j\mathbf{M}_j$.
For the linear field of R7, $\mathbf{e}_{0,j} = \mathbf{e}_0 + \mathbf{e}_1(z_{m,j} - e)$
and $\mathbf{e}_{1,j} = \mathbf{e}_1 t_j/2$ in the notation of (R7.6), each the rows
1, 2 and 6 of the material coefficients rotated by (R7.2).

The angle of ply $k$ moves $\bar{\mathbf{Q}}_k$ and the rotation of
$\mathbf{e}_{i,k}$:

\begin{equation*}
\frac{\partial\mathbf{N}^{ht}}{\partial\theta_k} =
\bar{\mathbf{Q}}_k'\,\frac{t_k}{2}\sum_i\mathbf{e}_{i,k}m_i
+ \bar{\mathbf{Q}}_k\,\frac{t_k}{2}\sum_i\mathbf{e}_{i,k}'m_i,
\tag{R12.13}
\end{equation*}

with $\mathbf{e}_{i,k}'$ from (R12.5) and the same weights as (R12.12) for
$\mathbf{M}^{ht}$. The thickness of ply $k$ moves the half-thickness and mid-height of
every ply, $\partial(t_j/2)/\partial t_k = \tfrac12(v_{j+1} - v_j)$ and
$\partial z_{m,j}/\partial t_k = \tfrac12(v_j + v_{j+1})$, and, because the state is
fixed in laminate coordinates, the coefficients
$\partial\mathbf{e}_{0,j}/\partial t_k = \mathbf{e}_1(\partial z_{m,j}/\partial t_k - \partial e/\partial t_k)$
and $\partial\mathbf{e}_{1,j}/\partial t_k = \mathbf{e}_1\,\partial(t_j/2)/\partial t_k$.
Differentiating (R12.12) by the product rule:

\begin{equation*}
\frac{\partial\mathbf{N}^{ht}}{\partial t_k} = \sum_j\bar{\mathbf{Q}}_j\sum_i
\left(\frac{\partial(t_j/2)}{\partial t_k}m_i\,\mathbf{e}_{i,j}
+ \frac{t_j}{2}m_i\frac{\partial\mathbf{e}_{i,j}}{\partial t_k}\right),
\tag{R12.14}
\end{equation*}

and the same for $\mathbf{M}^{ht}$ with the weight
$w_i = \tfrac{t_j}{2}(z_{m,j}m_i + \tfrac{t_j}{2}m_{i+1})$ and its derivative
$\tfrac{\partial(t_j/2)}{\partial t_k}(z_{m,j}m_i + t_jm_{i+1}) + \tfrac{t_j}{2}\tfrac{\partial z_{m,j}}{\partial t_k}m_i$.
A profile written in $\zeta$ and independent of $t_j$ stretches with its ply, and
then $\partial\mathbf{e}_{i,j}/\partial t_k = \mathbf{0}$; (R12.12) to (R12.14) carry
over unchanged.

### 3.6 Transverse shear stiffness

The transverse shear matrix of FSDT (R4) is $\mathbf{A}_s = \mathbf{K}\circ\mathbf{I}_s$
with $\mathbf{I}_s = \sum_j\bar{\mathbf{Q}}_{s,j}t_j$ and $K_{ab} = \sqrt{k_ak_b}$ for the
correction factors $k_a$ (a fixed $k$, or the energy-consistent factors of R4.13). The
sum does not see where the plies sit, so

\begin{equation*}
\frac{\partial\mathbf{I}_s}{\partial\theta_k} = \bar{\mathbf{Q}}_{s,k}'\,t_k,\qquad
\frac{\partial\mathbf{I}_s}{\partial t_k} = \bar{\mathbf{Q}}_{s,k},
\tag{R12.15}
\end{equation*}

with $\bar{\mathbf{Q}}_{s,k}'$ from (R12.8). A fixed factor (and CLPT's penalty) scales
these. The equilibrium factor of direction $a$ is $k_a = 1/(f_a\sum_j G_jt_j)$, with
$f_a = \int\tau^2/G\,\mathrm{d}z$ the flexibility of the shear stress that equilibrates a
unit shear force in cylindrical bending, $\tau(z) = \frac{1}{D}\int_{z_b}^{z}E(\zeta - z_n)\,\mathrm{d}\zeta$
($E$ the ply's $\bar Q_{11}$ or $\bar Q_{22}$, $G$ its $\bar Q_{s}$ diagonal, $z_n$ the
neutral axis, $D = \int E(z - z_n)^2\,\mathrm{d}z$). Every quantity in it is an explicit
function of the plies' $E$, $G$ and interfaces, so its rate under $\theta_k$ ($E_k'$,
$G_k'$ from (R12.6) and (R12.8)) or $t_k$ (the interfaces by (R12.9)) follows by the
chain rule in the order of evaluation: $z_n'$, $D'$, then $\tau'$ at the same three
Gauss points per ply that integrate $\tau^2$ exactly, and

\begin{equation*}
k_a' = -k_a\left(\frac{f_a'}{f_a} + \frac{\sum_j(G_jt_j)'}{\sum_jG_jt_j}\right),\qquad
K_{ab}' = \tfrac12K_{ab}\left(\frac{k_a'}{k_a} + \frac{k_b'}{k_b}\right).
\tag{R12.16}
\end{equation*}

$f_a$ and $z_n$ do not change when the whole stack moves, so the fixed surface of a
thickness change does not enter: every choice gives the same derivative.

## 4. Algorithm

1. Ply level: form $\mathbf{T}_\sigma'$ by (R12.2) and $\mathbf{T}_\varepsilon'$ by
   (R12.3), then (R12.4), (R12.5), (R12.6) and (R12.8).
2. Interfaces: (R12.9) as an $n\times(n+1)$ table of rates.
3. ABD: (R12.10) per ply for the angles; accumulate (R12.11) over the plies for every
   $k$ at once.
4. Free resultants: per ply, the material coefficients of the free strain in
   $\zeta$, rotated and differentiated by (R12.5); then (R12.13) and (R12.14).
5. Transverse shear: (R12.15) per ply, and for the equilibrium factor (R12.16) after
   the factor's own evaluation carried forward with its rate.

## 5. Implementation

| Result | Implemented in |
|---|---|
| (R12.2), (R12.3) | {py:func}`~laminate_constitutive_model.stress_rotation_3d_derivative`, {py:func}`~laminate_constitutive_model.strain_rotation_3d_derivative` |
| (R12.4) | {py:func}`~laminate_constitutive_model.rotate_stiffness_3d_derivative` |
| (R12.5) | {py:func}`~laminate_constitutive_model.rotate_strain_3d_derivative` |
| (R12.6) | {py:func}`~laminate_constitutive_model.transform_reduced_stiffness_derivative` |
| (R12.8) | {py:func}`~laminate_constitutive_model.transform_shear_stiffness_derivative` |
| (R12.9), item 3 | {py:func}`~laminate_constitutive_model.interface_derivatives`, {py:data}`~laminate_constitutive_model.FIXED_SURFACES` |
| (R12.10), (R12.11) | {py:func}`~laminate_constitutive_model.abd_derivatives` |
| (R12.12) to (R12.14) | {py:func}`~laminate_constitutive_model.free_resultant_derivatives` |
| (R12.15), (R12.16) | {py:func}`~laminate_constitutive_model.transverse_shear_derivatives` |

## 6. Limits

1. **Per degree.** Every angle derivative is per degree, item 1.
2. **Two kinds of field.** A
   {py:class}`~laminate_constitutive_model.HygrothermalState` stays fixed in laminate
   coordinates and a {py:class}`~laminate_constitutive_model.ThroughThicknessProfile`
   stretches with its plies (item 4). The two agree at a given layup, and so do their
   angle derivatives, but their thickness derivatives differ; pick the state that
   describes the physics.
3. **Section matrices.** CLPT's ABD and the transverse shear matrix of FSDT (fixed or
   equilibrium factor) and CLPT (penalty) are differentiated here. The zig-zag and
   layerwise section matrices (R5, R6), whose shear lives in extra fields, are not.
4. **Material constants.** Derivatives with respect to the material's own constants
   or the expansion coefficients are not given (assumption A1).

## 7. Verification

These results are checked by `tests/test_layup_derivatives.py`;
[V8](../v/V8_layup_derivatives.md) lists the checks with their measured errors. Each derivative is
compared with a central difference (step $10^{-2}$° for angles, $10^{-4}t_k$ for
thicknesses) under the mixed tolerance
$|d - d_{fd}| \le 10^{-6}(|d_{fd}| + \mathrm{scale})$, with scale the largest entry of
the block (A, B, D, or N, M) over every ply, so that entries which are exactly zero
are judged against the block.

| Result | Check | Test |
|---|---|---|
| (R12.2), (R12.3), item 1 | central differences; per radian is $180/\pi$ times | `test_bond_matrix_derivatives_match_central_differences`, `test_angle_derivatives_are_per_degree` |
| (R12.4) | orthotropic $\mathbf{C}$ and three random SPD $6\times6$ $\mathbf{C}$ | `test_rotated_6x6_stiffness_derivative_orthotropic`, `test_rotated_6x6_stiffness_derivative_general_c` |
| (R12.6), (R12.7) | central differences; the invariant closed form; a $\mathbf{Q}$ with $Q_{16}$, $Q_{26}$ | `test_q_bar_derivative_matches_central_differences`, `test_q_bar_derivative_matches_invariant_closed_form`, `test_q_bar_derivative_with_coupling_terms` |
| (R12.8) | diagonal and coupled $\mathbf{Q}_s$ | `test_shear_stiffness_derivative` |
| (R12.5) | six-component strains, shear terms included | `test_rotated_free_strain_derivative` |
| (R12.9) | every fixed surface | `test_interface_derivatives`, `test_fixed_surface_meaning` |
| (R12.10), (R12.11) | symmetric, offset hybrid and skin stacks, every fixed surface | `test_abd_angle_derivative`, `test_abd_thickness_derivative` |
| (R12.13), (R12.14) | uniform, gradient and moisture states on the same stacks | `test_free_resultant_angle_derivative`, `test_free_resultant_thickness_derivative` |
| (R12.4), (R12.6), (R12.8), (R12.10) to (R12.14) | plies of a monoclinic {py:class}`~laminate_constitutive_model.AnisotropicProperties3D` (Q16, Q26 and a coupled Q_s in material axes) | `test_general_c_ply_level_derivatives`, `test_general_c_laminate_derivatives` |
| (R12.5), (R12.13), (R12.14) | a full expansion tensor with $\alpha_{12}$ and $\beta_{12}$ ({py:meth}`HygrothermalProperties.from_vectors <laminate_constitutive_model.HygrothermalProperties.from_vectors>`) | `test_full_expansion_tensor_free_resultant_derivatives` |
| (R12.12) to (R12.14), item 4 | a per-ply profile of degree up to 3 with moisture and eigenstrain, every fixed surface; a linear profile against the state it came from | `test_profile_free_resultant_angle_derivative`, `test_profile_free_resultant_thickness_derivative`, `test_linear_profile_differs_from_state_only_in_the_thickness_derivative` |
| (R12.15), (R12.16) | FSDT 5/6, FSDT equilibrium and the CLPT penalty on the three stacks and a foam-core sandwich, every fixed surface; the field theories refused | `test_transverse_shear_angle_derivative`, `test_transverse_shear_thickness_derivative`, `test_transverse_shear_derivatives_refuse_field_theories` |

## 8. References

Cited above: {cite:t}`tsai1968` for the stiffness invariants. Full entries are in the
[bibliography](R0_notation.md#bibliography).
