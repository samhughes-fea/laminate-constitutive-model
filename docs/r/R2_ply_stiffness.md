# R2 · Ply stiffness: Q, Q̄, the Reuter matrix and the stiffness invariants

## 1. Problem

A ply in a laminate carries its reduced stiffness $\mathbf{Q}$ and transverse shear
stiffness $\mathbf{Q}_s$ in material axes (R1.17), (R1.18), but the laminate is
analysed in its own axes $x, y, z$. This document derives the plane rotations of
stress and strain, the ply stiffness in laminate axes, $\bar{\mathbf{Q}}$ and
$\bar{\mathbf{Q}}_s$, and the invariant form of $\bar{\mathbf{Q}}$ of
{cite:t}`tsai1968`, which the tests use as an independent check of the rotation.

## 2. Definitions and assumptions

1. **Plane vectors.** In laminate axes
   $\boldsymbol\sigma = [\sigma_x, \sigma_y, \tau_{xy}]^\mathsf{T}$ and
   $\boldsymbol\varepsilon = [\varepsilon_x, \varepsilon_y, \gamma_{xy}]^\mathsf{T}$;
   in material axes the same with indices $1, 2, 12$. Transverse shear vectors are
   $[\tau_{yz}, \tau_{xz}]^\mathsf{T}$ and $[\tau_{23}, \tau_{13}]^\mathsf{T}$, and the
   same for $\gamma$.
2. **Ply angle** $\theta$, $c$ and $s$ as in [R1](R1_materials.md), Section 2.
3. **Assumption A1.** Each ply is in plane stress (R1, Section 3.6), so the in-plane
   and transverse shear components are rotated separately.

## 3. Derivation

### 3.1 Plane rotations

With $\sigma_{33} = \sigma_{23} = \sigma_{13} = 0$, rows and columns 1, 2 and 6 of
(R1.10) map the in-plane stresses on their own:

\begin{equation*}
\boldsymbol\sigma' = \mathbf{T}\boldsymbol\sigma,\qquad
\mathbf{T} =
\begin{bmatrix}
c^2 & s^2 & 2cs\\
s^2 & c^2 & -2cs\\
-cs & cs & c^2 - s^2
\end{bmatrix},
\tag{R2.1}
\end{equation*}

where the prime marks material axes. The plane form of (R1.12), with the Reuter
matrix $\mathbf{R} = \mathrm{diag}(1, 1, 2)$, rotates the engineering strains:

\begin{equation*}
\boldsymbol\varepsilon' = \mathbf{R}\,\mathbf{T}\,\mathbf{R}^{-1}\boldsymbol\varepsilon.
\tag{R2.2}
\end{equation*}

Rows and columns 4 and 5 of (R1.10) rotate the transverse shear stresses:

\begin{equation*}
\begin{bmatrix}\tau_{23}\\ \tau_{13}\end{bmatrix}
= \mathbf{T}_s
\begin{bmatrix}\tau_{yz}\\ \tau_{xz}\end{bmatrix},\qquad
\mathbf{T}_s =
\begin{bmatrix} c & -s\\ s & c \end{bmatrix}.
\tag{R2.3}
\end{equation*}

Both shear strains are doubled by $\mathbf{R}$ in (R1.11), so the Reuter matrix
cancels and the shear strains rotate with the same $\mathbf{T}_s$. $\mathbf{T}_s$ is
a proper rotation, $\mathbf{T}_s^{-1} = \mathbf{T}_s^\mathsf{T}$.

### 3.2 Reduced stiffness in laminate axes

The constitutive law (R1.16) holds in material axes,
$\boldsymbol\sigma' = \mathbf{Q}\boldsymbol\varepsilon'$. Substituting (R2.1) on the
left and (R2.2) on the right gives

\begin{equation*}
\mathbf{T}\boldsymbol\sigma = \mathbf{Q}\,\mathbf{R}\,\mathbf{T}\,\mathbf{R}^{-1}
\boldsymbol\varepsilon,
\tag{R2.4}
\end{equation*}

and multiplying by $\mathbf{T}^{-1}$ defines the transformed reduced stiffness

\begin{equation*}
\boldsymbol\sigma = \bar{\mathbf{Q}}\boldsymbol\varepsilon,\qquad
\bar{\mathbf{Q}} = \mathbf{T}^{-1}\,\mathbf{Q}\,\mathbf{R}\,\mathbf{T}\,\mathbf{R}^{-1},
\tag{R2.5}
\end{equation*}

the form of {cite:t}`reuter1971`, which avoids writing a separate strain rotation.
Expanding (R2.5) with $Q_{16} = Q_{26} = 0$ gives the entries in the form of
{cite:t}`jones1999`:

\begin{equation*}
\begin{aligned}
\bar Q_{11} &= Q_{11}c^4 + 2(Q_{12} + 2Q_{66})s^2c^2 + Q_{22}s^4,\\
\bar Q_{22} &= Q_{11}s^4 + 2(Q_{12} + 2Q_{66})s^2c^2 + Q_{22}c^4,\\
\bar Q_{12} &= (Q_{11} + Q_{22} - 4Q_{66})s^2c^2 + Q_{12}(s^4 + c^4),\\
\bar Q_{66} &= (Q_{11} + Q_{22} - 2Q_{12} - 2Q_{66})s^2c^2 + Q_{66}(s^4 + c^4),\\
\bar Q_{16} &= (Q_{11} - Q_{12} - 2Q_{66})sc^3 + (Q_{12} - Q_{22} + 2Q_{66})s^3c,\\
\bar Q_{26} &= (Q_{11} - Q_{12} - 2Q_{66})s^3c + (Q_{12} - Q_{22} + 2Q_{66})sc^3,
\end{aligned}
\tag{R2.6}
\end{equation*}

with $\bar{\mathbf{Q}}$ symmetric. The coupling terms $\bar Q_{16}$ and
$\bar Q_{26}$, zero in material axes, are non-zero at every angle that is not a
multiple of $90°$.

### 3.3 Transverse shear stiffness in laminate axes

The same steps applied to (R1.18), with (R2.3) for both stress and strain and
$\mathbf{T}_s^{-1} = \mathbf{T}_s^\mathsf{T}$, give

\begin{equation*}
\begin{bmatrix}\tau_{yz}\\ \tau_{xz}\end{bmatrix}
= \bar{\mathbf{Q}}_s
\begin{bmatrix}\gamma_{yz}\\ \gamma_{xz}\end{bmatrix},\qquad
\bar{\mathbf{Q}}_s = \mathbf{T}_s^\mathsf{T}\,\mathbf{Q}_s\,\mathbf{T}_s,
\tag{R2.7}
\end{equation*}

and, multiplying out with $\mathbf{Q}_s = \mathrm{diag}(G_{23}, G_{13})$,

\begin{equation*}
\bar{\mathbf{Q}}_s =
\begin{bmatrix}
G_{23}c^2 + G_{13}s^2 & (G_{13} - G_{23})cs\\
(G_{13} - G_{23})cs & G_{13}c^2 + G_{23}s^2
\end{bmatrix}.
\tag{R2.8}
\end{equation*}

### 3.4 The stiffness invariants

The powers of $c$ and $s$ in (R2.6) can be replaced by multiple angles with the
power-reduction identities

\begin{equation*}
c^4 = \tfrac18(3 + 4\cos 2\theta + \cos 4\theta),\quad
s^4 = \tfrac18(3 - 4\cos 2\theta + \cos 4\theta),\quad
s^2c^2 = \tfrac18(1 - \cos 4\theta).
\tag{R2.9}
\end{equation*}

Substituting (R2.9) in the first line of (R2.6) and collecting the constant, the
$\cos 2\theta$ and the $\cos 4\theta$ terms gives
$\bar Q_{11} = U_1 + U_2\cos 2\theta + U_3\cos 4\theta$, with coefficients that do
not depend on $\theta$. Doing the same for every line, and using
$sc^3 \pm s^3c = \tfrac12\sin 2\theta\,(c^2 \pm s^2)$ for the coupling terms,
defines the five invariants of {cite:t}`tsai1968`:

\begin{equation*}
\begin{aligned}
U_1 &= \tfrac18(3Q_{11} + 3Q_{22} + 2Q_{12} + 4Q_{66}), &
U_2 &= \tfrac12(Q_{11} - Q_{22}),\\
U_3 &= \tfrac18(Q_{11} + Q_{22} - 2Q_{12} - 4Q_{66}), &
U_4 &= \tfrac18(Q_{11} + Q_{22} + 6Q_{12} - 4Q_{66}),\\
U_5 &= \tfrac18(Q_{11} + Q_{22} - 2Q_{12} + 4Q_{66}), &&
\end{aligned}
\tag{R2.10}
\end{equation*}

of which only four are independent, since $U_5 = \tfrac12(U_1 - U_4)$. In terms of
them,

\begin{equation*}
\begin{aligned}
\bar Q_{11} &= U_1 + U_2\cos 2\theta + U_3\cos 4\theta, &
\bar Q_{22} &= U_1 - U_2\cos 2\theta + U_3\cos 4\theta,\\
\bar Q_{12} &= U_4 - U_3\cos 4\theta, &
\bar Q_{66} &= U_5 - U_3\cos 4\theta,\\
\bar Q_{16} &= \tfrac12 U_2\sin 2\theta + U_3\sin 4\theta, &
\bar Q_{26} &= \tfrac12 U_2\sin 2\theta - U_3\sin 4\theta.
\end{aligned}
\tag{R2.11}
\end{equation*}

(R2.11) is an independent route to $\bar{\mathbf{Q}}$: it uses neither $\mathbf{T}$
nor $\mathbf{R}$. As limiting cases, $\theta = 0$ gives $\bar{\mathbf{Q}} =
\mathbf{Q}$, and $\theta = 90°$ swaps $Q_{11}$ and $Q_{22}$ with
$\bar Q_{16} = \bar Q_{26} = 0$.

## 4. Algorithm

Every result is a closed form evaluated once per ply. A {py:class}`~laminate_constitutive_model.Ply`
computes $\mathbf{Q}$, $\mathbf{Q}_s$, $\mathbf{T}$, $\mathbf{T}_s$,
$\bar{\mathbf{Q}}$ by (R2.5) and $\bar{\mathbf{Q}}_s$ by (R2.7) when it is built and
stores them read-only; (R2.11) is used only to check (R2.5).

## 5. Implementation

| Result | Implemented in |
|---|---|
| (R2.1) | {py:func}`~laminate_constitutive_model.stress_transformation`; `Ply.T`; {py:meth}`Ply.to_material_stress <laminate_constitutive_model.Ply.to_material_stress>` |
| (R2.2) | {py:func}`~laminate_constitutive_model.reuter_matrix`, {py:func}`~laminate_constitutive_model.strain_transformation`; `Ply.T_strain`; {py:meth}`Ply.to_material_strain <laminate_constitutive_model.Ply.to_material_strain>` |
| (R2.3) | {py:func}`~laminate_constitutive_model.shear_transformation`; `Ply.T_s`; {py:meth}`Ply.to_material_shear <laminate_constitutive_model.Ply.to_material_shear>` |
| (R2.5) | {py:func}`~laminate_constitutive_model.transform_reduced_stiffness`; `Ply.Q_bar` |
| (R2.7) | `laminate_mechanics.transform_shear_stiffness`; `Ply.Q_bar_s` |
| (R2.10) | {py:func}`~laminate_constitutive_model.stiffness_invariants` |
| (R2.11) | {py:func}`~laminate_constitutive_model.q_bar_from_invariants` |

## 6. Limits

1. **Plane stress.** $\bar{\mathbf{Q}}$ inherits the approximation of (R1.15); the
   in-plane and transverse shear parts are rotated independently, which is exact
   only because the rotation is about $z$.
2. **Sign of $\theta$.** The angle is counter-clockwise about $+z$ from $x$ to the
   fibre. A laminate whose $z$ axis points the other way, or a mesh whose $x$ axis
   differs from the intended one, changes the sign of $\bar Q_{16}$ and
   $\bar Q_{26}$; [U4](../u/U4_conventions.md) states how shell-fem sets $x$.

## 7. Verification

These results are checked by `tests/test_mechanics.py`; [V1](../v/V1_ply_laminate.md) lists each check with its measured error and tolerance.

| Result | Check | Test |
|---|---|---|
| (R2.5), (R2.11) | the Reuter form equals the invariant form at every angle tested | `test_q_bar_reuter_equals_invariant_form` |
| (R2.5) | $\theta = 0$ and $\theta = 90°$ limiting cases | `test_q_bar_special_angles` |
| (R2.5), (R1.14) | $\bar{\mathbf{Q}}$ equals the plane-stress condensation of the rotated 3D stiffness | `test_q_bar_matches_rotated_3d_stiffness` |
| (R2.8) | entries of $\bar{\mathbf{Q}}_s$ at $35°$ | `test_transverse_shear_rotation` |
| (R2.1) | material stress rotated back to laminate axes recovers the input | `test_stress_round_trip` |

## 8. References

Cited above: {cite:t}`tsai1968` for the stiffness invariants, {cite:t}`reuter1971`
for the transformation written with the Reuter matrix, and {cite:t}`jones1999` for
the expanded entries of $\bar{\mathbf{Q}}$. Full entries are in the
[bibliography](R0_notation.md#bibliography).
