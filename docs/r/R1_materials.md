# R1 · Orthotropic materials in 3D: stiffness, compliance and rotations

## 1. Problem

A ply material is described by nine engineering constants in its own axes. This
document derives the three-dimensional compliance and stiffness matrices built from
those constants, the condition under which a set of constants is admissible, the two
special cases the package constructs directly, the rotation of stress, strain and
stiffness from laminate axes to material axes about the thickness direction, and the
reduced stiffness used when the ply is in plane stress. Everything in R2 and later
documents starts from these results.

## 2. Definitions and assumptions

1. **Material axes** $1, 2, 3$: 1 along the fibre, 2 transverse to it in the plane
   of the ply, 3 through the thickness. **Laminate axes** $x, y, z$, with $z$ along
   the laminate normal and $z = x_3$.
2. **Ply angle** $\theta$: the rotation about $z$, counter-clockwise seen from $+z$,
   that takes $x$ onto the fibre direction 1. We write $c = \cos\theta$ and
   $s = \sin\theta$.
3. **Voigt vectors.** $\boldsymbol\sigma = [\sigma_{11}, \sigma_{22}, \sigma_{33},
   \sigma_{23}, \sigma_{13}, \sigma_{12}]^\mathsf{T}$ and
   $\boldsymbol\varepsilon = [\varepsilon_{11}, \varepsilon_{22}, \varepsilon_{33},
   \gamma_{23}, \gamma_{13}, \gamma_{12}]^\mathsf{T}$, with engineering shear strains
   $\gamma_{ij} = 2\varepsilon_{ij}$. Shear stresses are also written $\tau_{ij}$.
4. **Engineering constants** {cite:p}`jones1999`: Young's moduli $E_1, E_2, E_3$;
   shear moduli $G_{23}, G_{13}, G_{12}$; and Poisson's ratios $\nu_{ij}$, the
   contraction along $j$ per unit extension along $i$ under a uniaxial stress along
   $i$. The package stores $\nu_{12}$, $\nu_{13}$ and $\nu_{23}$.
5. **Assumption A1.** Linear elasticity and small strains.
6. **Assumption A2.** The material is orthotropic, with its three planes of symmetry
   normal to the material axes, so normal stresses do not produce shear strains in
   material axes and the shear components are uncoupled.
7. **Assumption A3.** Plies are rotated about $z$ only; the 3 axis of every ply is
   the laminate normal.

## 3. Derivation

### 3.1 Compliance

By A1 the strain is a linear function of the stress, $\boldsymbol\varepsilon =
\mathbf{S}\boldsymbol\sigma$, and by A2 the only non-zero couplings in material axes
are between the normal components. Applying each stress component on its own and
using the definitions of item 4 gives the compliance column by column:

\begin{equation*}
\boldsymbol\varepsilon = \mathbf{S}\,\boldsymbol\sigma,
\tag{R1.1}
\end{equation*}

\begin{equation*}
\mathbf{S} =
\begin{bmatrix}
1/E_1 & -\nu_{21}/E_2 & -\nu_{31}/E_3 & 0 & 0 & 0 \\
-\nu_{12}/E_1 & 1/E_2 & -\nu_{32}/E_3 & 0 & 0 & 0 \\
-\nu_{13}/E_1 & -\nu_{23}/E_2 & 1/E_3 & 0 & 0 & 0 \\
0 & 0 & 0 & 1/G_{23} & 0 & 0 \\
0 & 0 & 0 & 0 & 1/G_{13} & 0 \\
0 & 0 & 0 & 0 & 0 & 1/G_{12}
\end{bmatrix}.
\tag{R1.2}
\end{equation*}

A linear elastic material has a strain energy density
$W = \tfrac12 \boldsymbol\sigma^\mathsf{T}\mathbf{S}\boldsymbol\sigma$, and the
existence of $W$ requires $\mathbf{S}$ to be symmetric {cite:p}`jones1999`. Equating
the off-diagonal pairs of (R1.2) gives the reciprocal relations

\begin{equation*}
\frac{\nu_{21}}{E_2} = \frac{\nu_{12}}{E_1},\qquad
\frac{\nu_{31}}{E_3} = \frac{\nu_{13}}{E_1},\qquad
\frac{\nu_{32}}{E_3} = \frac{\nu_{23}}{E_2},
\tag{R1.3}
\end{equation*}

so nine constants define $\mathbf{S}$, and the package writes every off-diagonal
term with the stored ratios: $S_{12} = -\nu_{12}/E_1$, $S_{13} = -\nu_{13}/E_1$ and
$S_{23} = -\nu_{23}/E_2$. The minor ratios follow from (R1.3), for example
$\nu_{21} = \nu_{12}E_2/E_1$.

### 3.2 Admissibility and stiffness

The strain energy must be positive for every non-zero stress state, so

\begin{equation*}
\boldsymbol\sigma^\mathsf{T}\mathbf{S}\,\boldsymbol\sigma > 0
\quad\text{for all}\quad \boldsymbol\sigma \neq \mathbf{0},
\qquad\text{that is,}\qquad \lambda_{\min}(\mathbf{S}) > 0,
\tag{R1.4}
\end{equation*}

where $\lambda_{\min}$ is the smallest eigenvalue of the symmetric matrix
$\mathbf{S}$. Condition (R1.4) contains the familiar restrictions $E_i > 0$,
$G_{ij} > 0$, $|\nu_{ij}| < (E_i/E_j)^{1/2}$ and the determinant condition of
{cite:t}`jones1999`, so the package checks it directly rather than term by term. A
positive definite $\mathbf{S}$ is invertible, and the stiffness is

\begin{equation*}
\boldsymbol\sigma = \mathbf{C}\,\boldsymbol\varepsilon,\qquad
\mathbf{C} = \mathbf{S}^{-1}.
\tag{R1.5}
\end{equation*}

### 3.3 Isotropic and transversely isotropic materials

An isotropic material has one modulus $E$ and one Poisson's ratio $\nu$ in every
direction, and the shear modulus follows from the invariance of $W$ under rotation
{cite:p}`jones1999`:

\begin{equation*}
E_1 = E_2 = E_3 = E,\qquad \nu_{12} = \nu_{13} = \nu_{23} = \nu,\qquad
G_{12} = G_{13} = G_{23} = \frac{E}{2(1+\nu)}.
\tag{R1.6}
\end{equation*}

A unidirectional ply is commonly modelled as transversely isotropic, with the 2–3
plane a plane of isotropy. Then directions 2 and 3 are interchangeable, and the
2–3 plane behaves as an isotropic plane, so (R1.6) applies within it:

\begin{equation*}
E_3 = E_2,\qquad \nu_{13} = \nu_{12},\qquad G_{13} = G_{12},\qquad
G_{23} = \frac{E_2}{2(1+\nu_{23})}.
\tag{R1.7}
\end{equation*}

Five constants, $E_1, E_2, \nu_{12}, G_{12}, \nu_{23}$, then define the material.

### 3.4 Rotation of stress and strain about the thickness direction

By A3 the material axes are the laminate axes turned by $\theta$ about $z$. Their
unit vectors have laminate components $\mathbf{e}_1 = (c, s, 0)$,
$\mathbf{e}_2 = (-s, c, 0)$ and $\mathbf{e}_3 = (0, 0, 1)$; stacking them as rows
gives the direction-cosine matrix

\begin{equation*}
\mathbf{a} =
\begin{bmatrix} c & s & 0 \\ -s & c & 0 \\ 0 & 0 & 1 \end{bmatrix}.
\tag{R1.8}
\end{equation*}

Stress is a second-order tensor, so its components in material axes are

\begin{equation*}
\sigma_{ij}' = a_{ik}\,a_{jl}\,\sigma_{kl},
\qquad\text{that is,}\qquad
\boldsymbol\sigma' = \mathbf{a}\,\boldsymbol\sigma\,\mathbf{a}^\mathsf{T}
\ \text{(as 3 x 3 tensors)},
\tag{R1.9}
\end{equation*}

where a prime marks material axes and summation over repeated indices is implied.
Expanding (R1.9) for each of the six independent components, for example
$\sigma_{11}' = c^2\sigma_{xx} + s^2\sigma_{yy} + 2cs\,\sigma_{xy}$ and
$\sigma_{23}' = c\,\sigma_{yz} - s\,\sigma_{xz}$, and collecting them in Voigt order
gives the stress rotation of {cite:t}`bond1943`:

\begin{equation*}
\boldsymbol\sigma' = \mathbf{T}_\sigma\boldsymbol\sigma,\qquad
\mathbf{T}_\sigma =
\begin{bmatrix}
c^2 & s^2 & 0 & 0 & 0 & 2cs \\
s^2 & c^2 & 0 & 0 & 0 & -2cs \\
0 & 0 & 1 & 0 & 0 & 0 \\
0 & 0 & 0 & c & -s & 0 \\
0 & 0 & 0 & s & c & 0 \\
-cs & cs & 0 & 0 & 0 & c^2 - s^2
\end{bmatrix}.
\tag{R1.10}
\end{equation*}

The tensor strain $\varepsilon_{ij}$ obeys the same law (R1.9), so its Voigt vector
of tensor components also rotates with $\mathbf{T}_\sigma$. The engineering strain
vector doubles the shear components,

\begin{equation*}
\boldsymbol\varepsilon = \mathbf{R}\,\boldsymbol\varepsilon^{t},\qquad
\mathbf{R} = \mathrm{diag}(1, 1, 1, 2, 2, 2),
\tag{R1.11}
\end{equation*}

where $\boldsymbol\varepsilon^{t}$ holds the tensor components and $\mathbf{R}$ is
the Reuter matrix {cite:p}`reuter1971`. Rotating $\boldsymbol\varepsilon^{t}$ with
$\mathbf{T}_\sigma$ and substituting (R1.11) on both sides gives the strain rotation

\begin{equation*}
\boldsymbol\varepsilon' = \mathbf{T}_\varepsilon\boldsymbol\varepsilon,\qquad
\mathbf{T}_\varepsilon = \mathbf{R}\,\mathbf{T}_\sigma\mathbf{R}^{-1}.
\tag{R1.12}
\end{equation*}

The work density $\boldsymbol\sigma^\mathsf{T}\boldsymbol\varepsilon$ is a scalar and
cannot depend on the axes, so
$\boldsymbol\sigma^\mathsf{T}\mathbf{T}_\sigma^\mathsf{T}\mathbf{T}_\varepsilon
\boldsymbol\varepsilon = \boldsymbol\sigma^\mathsf{T}\boldsymbol\varepsilon$ for all
pairs, which gives

\begin{equation*}
\mathbf{T}_\varepsilon^{-1} = \mathbf{T}_\sigma^\mathsf{T}.
\tag{R1.13}
\end{equation*}

### 3.5 Stiffness in laminate axes

The constitutive law (R1.5) holds in material axes, $\boldsymbol\sigma' =
\mathbf{C}\boldsymbol\varepsilon'$. Substituting (R1.10) on the left and (R1.12) on
the right, and multiplying by $\mathbf{T}_\sigma^{-1}$, gives the stiffness in
laminate axes:

\begin{equation*}
\boldsymbol\sigma = \bar{\mathbf{C}}\,\boldsymbol\varepsilon,\qquad
\bar{\mathbf{C}} = \mathbf{T}_\sigma^{-1}\,\mathbf{C}\,\mathbf{T}_\varepsilon
= \mathbf{T}_\varepsilon^\mathsf{T}\,\mathbf{C}\,\mathbf{T}_\varepsilon,
\tag{R1.14}
\end{equation*}

where the second form follows from (R1.13) and shows that $\bar{\mathbf{C}}$ is
symmetric. Rotating back by $-\theta$ recovers $\mathbf{C}$.

### 3.6 Plane stress: the reduced stiffness

A thin ply is taken to be in plane stress,
$\sigma_{33} = \sigma_{23} = \sigma_{13} = 0$. This is an approximation: it neglects
the through-thickness normal stress, which is small away from free edges, load
introductions and ply drops in plates whose span is large compared with their
thickness. With those three components zero, rows 1, 2 and 6 of (R1.1) give the
in-plane strains from the in-plane stresses alone,

\begin{equation*}
\begin{bmatrix}\varepsilon_{11}\\ \varepsilon_{22}\\ \gamma_{12}\end{bmatrix}
=
\begin{bmatrix}
1/E_1 & -\nu_{12}/E_1 & 0\\
-\nu_{12}/E_1 & 1/E_2 & 0\\
0 & 0 & 1/G_{12}
\end{bmatrix}
\begin{bmatrix}\sigma_{11}\\ \sigma_{22}\\ \tau_{12}\end{bmatrix},
\tag{R1.15}
\end{equation*}

while $\varepsilon_{33} = S_{31}\sigma_{11} + S_{32}\sigma_{22}$ is left free.
Inverting the matrix of (R1.15) defines the reduced stiffness

\begin{equation*}
\begin{bmatrix}\sigma_{11}\\ \sigma_{22}\\ \tau_{12}\end{bmatrix}
= \mathbf{Q}
\begin{bmatrix}\varepsilon_{11}\\ \varepsilon_{22}\\ \gamma_{12}\end{bmatrix},
\tag{R1.16}
\end{equation*}

and inverting the 2 x 2 normal block, whose determinant is
$(1 - \nu_{12}\nu_{21})/(E_1E_2)$ by (R1.3), gives its entries

\begin{equation*}
Q_{11} = \frac{E_1}{1-\nu_{12}\nu_{21}},\quad
Q_{22} = \frac{E_2}{1-\nu_{12}\nu_{21}},\quad
Q_{12} = \frac{\nu_{12}E_2}{1-\nu_{12}\nu_{21}},\quad
Q_{66} = G_{12},
\tag{R1.17}
\end{equation*}

with $Q_{16} = Q_{26} = 0$. $\mathbf{Q}$ is not the in-plane block of $\mathbf{C}$,
which would describe plane strain. The transverse shear components keep their own
law from rows 4 and 5 of (R1.1),

\begin{equation*}
\begin{bmatrix}\tau_{23}\\ \tau_{13}\end{bmatrix}
= \mathbf{Q}_s
\begin{bmatrix}\gamma_{23}\\ \gamma_{13}\end{bmatrix},\qquad
\mathbf{Q}_s = \mathrm{diag}(G_{23}, G_{13}),
\tag{R1.18}
\end{equation*}

which the shear-deformable theories of R4 to R6 use.

### 3.7 Rotation into any axes

A ply in the wall of a beam section is turned twice: by the ply angle about its
normal, and then into the section's axes. Let $\mathbf{R}$ hold the material axes
$\mathbf{e}_1, \mathbf{e}_2, \mathbf{e}_3$ as columns in the target axes. For a ply at
angle $\theta$ in the plane of two orthonormal directions $\mathbf{d}_1$ (0 degrees)
and $\mathbf{d}_2$ (90 degrees),

\begin{equation*}
\mathbf{e}_1 = \cos\theta\,\mathbf{d}_1 + \sin\theta\,\mathbf{d}_2,\quad
\mathbf{e}_2 = -\sin\theta\,\mathbf{d}_1 + \cos\theta\,\mathbf{d}_2,\quad
\mathbf{e}_3 = \mathbf{d}_1 \times \mathbf{d}_2.
\tag{R1.19}
\end{equation*}

Stress transforms as $\sigma'_{ij} = R_{ik}R_{jm}\sigma_{km}$. In Voigt form
$\boldsymbol{\sigma}' = \mathbf{T}\boldsymbol{\sigma}$, with the pair $I = (i, j)$ and
$J = (k, m)$ of the order [11, 22, 33, 23, 13, 12],

\begin{equation*}
T_{IJ} = R_{ik}R_{jk}\ \ (k = m),\qquad
T_{IJ} = R_{ik}R_{jm} + R_{im}R_{jk}\ \ (k \ne m).
\tag{R1.20}
\end{equation*}

Engineering strains transform with $\mathbf{T}^{-\mathsf{T}}$, so the stiffness in the
target axes is $\mathbf{C}' = \mathbf{T}\mathbf{C}\mathbf{T}^{\mathsf{T}}$ (R1.21), and
$\mathbf{T}^{-1}$ is (R1.20) for $\mathbf{R}^{\mathsf{T}}$. With $\mathbf{d}_1 = x$ and
$\mathbf{d}_2 = y$, $\mathbf{T} = \mathbf{T}_\sigma^{-1}$ of (R1.10) and (R1.21) is
(R1.14).

### 3.8 3D constants from ply constants

A wall laminate uses $E_1, E_2, \nu_{12}, G_{12}$ and the transverse shear moduli
$G_{13}, G_{23}$ only. A 3D card for it takes the out-of-plane constants of a
transversely isotropic ply (R1.7), keeping the given $G_{13}$:

\begin{equation*}
E_3 = E_2,\quad \nu_{13} = \nu_{12},\quad \nu_{23} = \frac{E_2}{2G_{23}} - 1.
\tag{R1.22}
\end{equation*}

Where (R1.4) fails for these, $\nu_{23} = 0$ is taken, and then $\nu_{13} = 0$. None
of (R1.17) and (R1.18) depends on $E_3$, $\nu_{13}$ or $\nu_{23}$, so the wall's
$\mathbf{Q}$ and transverse shear stiffness are the given ones whichever is taken.

## 4. Algorithm

All results are closed forms. $\mathbf{C}$ is computed by inverting $\mathbf{S}$
numerically, and (R1.4) is checked once, when the constants are stored, from the
eigenvalues of $\mathbf{S}$. Angles are converted from degrees on entry.

## 5. Implementation

| Result | Implemented in |
|---|---|
| (R1.2), (R1.3) | {py:meth}`~laminate_constitutive_model.ElasticProperties3D.compliance_matrix`; the minor ratios are `ElasticProperties3D.v21`, `v31` and `v32` |
| (R1.4) | {py:class}`~laminate_constitutive_model.ElasticProperties3D`, on construction (raises `ValueError`) |
| (R1.5) | {py:meth}`~laminate_constitutive_model.ElasticProperties3D.stiffness_matrix` |
| (R1.6) | {py:meth}`ElasticProperties3D.isotropic <laminate_constitutive_model.ElasticProperties3D.isotropic>` |
| (R1.7) | {py:meth}`ElasticProperties3D.transversely_isotropic <laminate_constitutive_model.ElasticProperties3D.transversely_isotropic>` |
| (R1.10) | {py:func}`~laminate_constitutive_model.stress_rotation_3d` |
| (R1.11) | `laminate_materials_3d.reuter_matrix_3d` |
| (R1.12) | {py:func}`~laminate_constitutive_model.strain_rotation_3d` |
| (R1.14) | {py:func}`~laminate_constitutive_model.rotate_stiffness_3d` (first form) |
| (R1.17) | {py:meth}`~laminate_constitutive_model.ElasticProperties3D.reduced_stiffness` |
| (R1.18) | {py:meth}`~laminate_constitutive_model.ElasticProperties3D.transverse_shear_stiffness` |
| (R1.19) | {py:func}`~laminate_constitutive_model.ply_axes_3d` |
| (R1.20) | {py:func}`~laminate_constitutive_model.bond_matrix_3d` |
| (R1.21) | {py:func}`~laminate_constitutive_model.rotate_stiffness_to_axes` |
| (R1.22) | {py:meth}`ElasticProperties3D.from_ply_constants <laminate_constitutive_model.ElasticProperties3D.from_ply_constants>` |

## 6. Limits

1. **Linear elastic only.** No plasticity, viscoelasticity or damage; progressive
   damage is outside the package's scope.
2. **Plane stress discards $\sigma_{33}$.** $\mathbf{Q}$ uses $E_1$, $E_2$,
   $\nu_{12}$ and $G_{12}$ only; $E_3$, $\nu_{13}$ and $\nu_{23}$ enter only through
   the 3D matrices, which [R10](index.md) (Pagano's solution) uses.
3. **Rotation about $z$ only.** Off-axis rotations of the 3 axis (A3) are not
   provided.
4. **Admissibility is checked, plausibility is not.** (R1.4) rejects constants with
   no positive strain energy, but not constants that are admissible and wrong.

## 7. Verification

These results are checked by `tests/test_materials.py` and
`tests/test_mechanics.py`; [V1](../v/V1_ply_laminate.md) lists each check with its measured error and tolerance.

| Result | Check | Test |
|---|---|---|
| (R1.2), (R1.5) | $\mathbf{S}$ symmetric and $\mathbf{S}\mathbf{C} = \mathbf{I}$ | `test_compliance_is_symmetric_and_inverse_of_stiffness` |
| (R1.4) | inadmissible constants are rejected | `test_invalid_elastic_constants_are_rejected` |
| (R1.6) | $\mathbf{C}$ equals the Lamé form | `test_isotropic_stiffness_matches_lame_constants` |
| (R1.7) | $G_{23} = E_2/(2(1+\nu_{23}))$ | `test_transversely_isotropic_shear_modulus` |
| (R1.13), (R1.14) | $\mathbf{T}_\varepsilon^{-1} = \mathbf{T}_\sigma^\mathsf{T}$; rotating by $\theta$ then $-\theta$ recovers $\mathbf{C}$ | `test_3d_rotations_are_consistent` |
| (R1.15)–(R1.17) | $\mathbf{Q}$ equals the closed form and the inverse of the condensed compliance | `test_reduced_stiffness_matches_closed_form`, `test_reduced_stiffness_equals_condensed_3d_compliance` |
| (R1.14), (R1.17) | the plane-stress condensation of $\bar{\mathbf{C}}$ equals $\bar{\mathbf{Q}}$ of (R2.5) | `test_q_bar_matches_rotated_3d_stiffness` |

## 8. References

Cited above: {cite:t}`jones1999` for the engineering constants, the reciprocal
relations and the restrictions on them, {cite:t}`bond1943` for the rotation of
stress in Voigt form, and {cite:t}`reuter1971` for the Reuter matrix. Full entries
are in the [bibliography](R0_notation.md#bibliography).
