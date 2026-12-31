# R1 · Ply materials in 3D: stiffness, compliance and rotations

## 1. Problem

A ply material is described by nine engineering constants in its own axes, or by a
general anisotropic stiffness (Section 3.9). This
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

The check is made on the normal-stress block scaled to a unit diagonal, with
off-diagonal terms $-\nu_{ij}(E_j/E_i)^{1/2}$. The scaling does not change whether the
matrix is positive definite, and the shear terms are positive already. The smallest
eigenvalue must exceed $10^{-12}$, because at the limit it is zero and rounding would
decide its sign. For an isotropic material it is $1 - 2\nu$, so $\nu = 0.5$ is always
refused and any $\nu$ below $0.5 - 5\times10^{-13}$ passes. A compliance given to
`AnisotropicProperties3D.from_compliance` is checked in the same way, over all six
components.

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

Where (R1.4) fails for these, that is for $\nu_{23} \ge 1 - 2\nu_{12}^2E_2/E_1$ or a
$G_{23}$ from just above $E_2/4$ down, $\nu_{23} = 0$ is taken, and then $\nu_{13} = 0$. As
$\nu_{23}$ rises to that limit, $C_{22}$, $C_{33}$ and $C_{23}$ grow without bound: with
$E_1 = 40$, $E_2 = 10$ GPa and $\nu_{12} = 0.3$, $C_{33}$ is 13 GPa at $G_{23} = 3.57$ GPa and
95 GPa at 2.63 GPa. An analysis with the full $6 \times 6$ needs a measured $\nu_{23}$ there. None
of (R1.17) and (R1.18) depends on $E_3$, $\nu_{13}$ or $\nu_{23}$, so the wall's
$\mathbf{Q}$ and transverse shear stiffness are the given ones whichever is taken.

### 3.9 A general anisotropic stiffness

Assumption A2 is dropped here: a ply may be given by any symmetric positive-definite
$6 \times 6$ stiffness $\mathbf{C}$ in its material axes, in the Voigt order and with
the engineering shear strains of item 3, for example an orthotropic $\mathbf{C}$
already turned into other axes, or a measured or homogenised one. Admissibility is
(R1.4) for $\mathbf{C}$ itself: symmetric, with every eigenvalue positive. With
$\mathbf{S} = \mathbf{C}^{-1}$, plane stress $\sigma_{33} = 0$ together with
$\sigma_{23} = \sigma_{13} = 0$ leaves rows 1, 2 and 6 of (R1.1) as in (R1.15), now
with a full $3 \times 3$ block, and rows 4 and 5 give the transverse shear law with the
in-plane stresses zero:

\begin{equation*}
\mathbf{Q} = \left(\mathbf{S}_{[11,22,12]}\right)^{-1},
\tag{R1.23}
\end{equation*}

\begin{equation*}
\mathbf{Q}_s = \left(\mathbf{S}_{[23,13]}\right)^{-1}.
\tag{R1.24}
\end{equation*}

For an orthotropic $\mathbf{C}$ the blocks of (R1.2) give (R1.17) and (R1.18) back.

A ply is used through the split into $\mathbf{Q}$ and $\mathbf{Q}_s$, and the theories
of R3 to R6 assume the in-plane and transverse shear parts are uncoupled. That holds
when $\mathbf{C}$ is **monoclinic about the 3 axis** (symmetric under $z \to -z$):

\begin{equation*}
C_{14} = C_{15} = C_{24} = C_{25} = C_{34} = C_{35} = C_{64} = C_{65} = 0,
\tag{R1.25}
\end{equation*}

in the 1-based Voigt numbering. Then $\mathbf{S}$ has the same zeros, (R1.23) is the
static condensation of $\varepsilon_{33}$,
$Q_{ij} = C_{ij} - C_{i3}C_{3j}/C_{33}$ for $i, j \in \{1, 2, 6\}$, and (R1.24) is the
$[23, 13]$ block of $\mathbf{C}$. $Q_{16}$, $Q_{26}$ and the off-diagonal of
$\mathbf{Q}_s$ need not vanish; (R2.5) and the rotation of $\mathbf{Q}_s$ are
general in them. An orthotropic $\mathbf{C}$ turned about $z$ by (R1.14) is monoclinic
about $z$, so it can be given as a material at 0 degrees, and it gives the stiffness of
the ply turned by the same angle.

A material is **orthotropic in its own axes** when, in addition,
$C_{16} = C_{26} = C_{36} = C_{45} = 0$. Pagano's solution (R10) and the Navier
solution keep only the orthotropic terms, so both need this. An entry counts as zero
when $|C_{ij}| \le 10^{-10}\sqrt{C_{ii}C_{jj}}$.

Strengths are read in the axes of $\mathbf{C}$. A turned $\mathbf{C}$ given as a
material has the right stiffness, but a failure criterion then compares the stress in
the turned axes with strengths that belong to the fibre axes. Give the material in its
fibre axes and turn the ply instead.

### 3.10 Material damping: loss factors and the loss stiffness

Assumption A1 is widened here to linear viscoelasticity under steady harmonic strain.
By the correspondence principle the stress amplitude is
$\boldsymbol\sigma = \mathbf{C}^*\boldsymbol\varepsilon$ with a complex stiffness
$\mathbf{C}^* = \mathbf{C}' + i\,\mathbf{C}''$: the storage stiffness $\mathbf{C}'$
and the **loss stiffness** $\mathbf{C}''$. The energy dissipated per cycle at a real
strain amplitude $\boldsymbol\varepsilon$ is
$\pi\,\boldsymbol\varepsilon^\mathsf{T}\mathbf{C}''\boldsymbol\varepsilon$, so
$\mathbf{C}''$ must be symmetric and positive semi-definite. The damping is hysteretic:
$\mathbf{C}^*$ does not depend on the frequency. A stiffness-proportional viscous
coefficient $\beta$ at circular frequency $\omega$ dissipates the same energy per
cycle when $\beta = \eta/\omega$.

A **loss factor** $\eta_k$ is given for each Voigt component $k$ in material axes:
$\eta_{11}, \eta_{22}, \eta_{33}$ for $E_1, E_2, E_3$ and $\eta_{23}, \eta_{13},
\eta_{12}$ for $G_{23}, G_{13}, G_{12}$. The complex compliance scales the storage
compliance $\mathbf{S}$ of (R1.2), or of Section 3.9 for a general law, symmetrically:

\begin{equation*}
S^*_{kl} = \frac{S_{kl}}{\sqrt{(1 + i\eta_k)(1 + i\eta_l)}},
\tag{R1.26}
\end{equation*}

so a diagonal term, the inverse of a modulus, becomes $1/(E_k(1 + i\eta_k))$, each
modulus taking its own loss factor, and a coupling term (a Poisson term) takes the
geometric mean of the two. $\mathbf{S}^*$ is symmetric, so reciprocity holds. Then

\begin{equation*}
\mathbf{C}^* = (\mathbf{S}^*)^{-1}, \qquad \mathbf{C}'' = \operatorname{Im}\mathbf{C}^*.
\tag{R1.27}
\end{equation*}

With one loss factor $\eta$ on every component, $\mathbf{S}^* = \mathbf{S}/(1 + i\eta)$
and $\mathbf{C}^* = (1 + i\eta)\mathbf{C}$ exactly: $\mathbf{C}' = \mathbf{C}$ and
$\mathbf{C}'' = \eta\,\mathbf{C}$. Otherwise $\mathbf{C}'$ differs from $\mathbf{C}$
at second order in the loss factors, and $\mathbf{C}''$ is first order in them. For an
orthotropic law the shear terms are uncoupled, so $C''_{44} = \eta_{23}G_{23}$, and so
on, exactly.

For a law that is isotropic in the 2-3 plane, $\mathbf{C}''$ is isotropic there only when
$\eta_{22} = \eta_{33} = \eta_{23}$: isotropy needs $S^*_{44} = 2(S^*_{22} - S^*_{23})$, and
(R1.26) gives $S^*_{23}$ the loss factor of $E_2$.

The plane-stress loss stiffnesses follow from the blocks of $\mathbf{S}^*$ as (R1.23)
and (R1.24) follow from those of $\mathbf{S}$:

\begin{equation*}
\mathbf{Q}'' = \operatorname{Im}\left(\mathbf{S}^*_{[11,22,12]}\right)^{-1}, \qquad
\mathbf{Q}_s'' = \operatorname{Im}\left(\mathbf{S}^*_{[23,13]}\right)^{-1}.
\tag{R1.28}
\end{equation*}

Each is refused when it is indefinite, as $\mathbf{C}''$ is.

$\mathbf{C}''$ is a fourth-order tensor in Voigt form, like $\mathbf{C}$, so it turns
into laminate or section axes by (R1.14) and (R1.21) unchanged. A structural code
weights its strain energy with it: an element or section damping matrix is the
stiffness integral with $\mathbf{C}''$ in place of $\mathbf{C}$, taken over the
undamped (elastic) deformation, which is exact to first order in the loss factors.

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
| Section 3.9 | {py:class}`~laminate_constitutive_model.AnisotropicProperties3D` (admissibility on construction, raises `ValueError`); both it and `ElasticProperties3D` satisfy the {py:class}`~laminate_constitutive_model.ElasticMaterial3D` protocol, the type of `MaterialCard.elastic` |
| (R1.23) | {py:meth}`AnisotropicProperties3D.reduced_stiffness <laminate_constitutive_model.AnisotropicProperties3D.reduced_stiffness>` |
| (R1.24) | {py:meth}`AnisotropicProperties3D.transverse_shear_stiffness <laminate_constitutive_model.AnisotropicProperties3D.transverse_shear_stiffness>` |
| Section 3.10 | {py:class}`~laminate_constitutive_model.DampingProperties` (loss factors, non-negative, checked on construction), carried by `MaterialCard.damping` and interpolated by `TemperatureDependentMaterial` |
| (R1.26) | {py:meth}`DampingProperties.complex_compliance <laminate_constitutive_model.DampingProperties.complex_compliance>` |
| (R1.27) | {py:meth}`DampingProperties.complex_stiffness <laminate_constitutive_model.DampingProperties.complex_stiffness>`, {py:meth}`DampingProperties.loss_stiffness <laminate_constitutive_model.DampingProperties.loss_stiffness>` (refuses an indefinite $\mathbf{C}''$), `MaterialCard.loss_stiffness` |
| (R1.28) | {py:meth}`DampingProperties.loss_reduced_stiffness <laminate_constitutive_model.DampingProperties.loss_reduced_stiffness>`, {py:meth}`DampingProperties.loss_transverse_shear_stiffness <laminate_constitutive_model.DampingProperties.loss_transverse_shear_stiffness>` |
| (R1.25) | {py:func}`~laminate_constitutive_model.is_monoclinic_z`, checked by `Ply` (raises `ValueError`); {py:func}`~laminate_constitutive_model.is_orthotropic`, checked by `PaganoPlate` and `NavierPlate` |

## 6. Limits

1. **Linear elastic only, with hysteretic damping.** No plasticity, damage or
   time-domain viscoelasticity (creep, relaxation); progressive damage is outside the
   package's scope. Damping is frequency-independent loss factors (Section 3.10); a
   frequency-dependent loss factor is a card per frequency.
2. **Plane stress discards $\sigma_{33}$.** $\mathbf{Q}$ uses $E_1$, $E_2$,
   $\nu_{12}$ and $G_{12}$ only; $E_3$, $\nu_{13}$ and $\nu_{23}$ enter only through
   the 3D matrices, which [R10](index.md) (Pagano's solution) uses.
3. **Plies turn about $z$ only** (A3). A `Ply` takes one angle about the laminate
   normal. Rotations that tilt the 3 axis are provided for a $6 \times 6$ stiffness or
   a stress vector (Section 3.7), but a laminate cannot hold the tilted ply (limit 5).
4. **Admissibility is checked, plausibility is not.** (R1.4) rejects constants with
   no positive strain energy, but not constants that are admissible and wrong.
5. **A ply needs $\mathbf{C}$ monoclinic about $z$** (R1.25). A general
   $\mathbf{C}$, such as one with its 3 axis tilted out of the laminate normal, is
   refused by `Ply`; it can still be used as a full $6 \times 6$.
6. **Strengths stay in the axes of $\mathbf{C}$** (Section 3.9). A temperature table
   with a general $\mathbf{C}$ interpolates $\mathbf{C}$ entry by entry, not the
   engineering constants.

## 7. Verification

These results are checked by `tests/test_materials.py`, `tests/test_mechanics.py`,
`tests/test_anisotropic_material.py` and `tests/test_damping.py`; [V1](../v/V1_ply_laminate.md) lists each check with its measured error and tolerance.

| Result | Check | Test |
|---|---|---|
| (R1.2), (R1.5) | $\mathbf{S}$ symmetric and $\mathbf{S}\mathbf{C} = \mathbf{I}$ | `test_compliance_is_symmetric_and_inverse_of_stiffness` |
| (R1.4) | inadmissible constants are rejected | `test_invalid_elastic_constants_are_rejected`, `test_rounding_does_not_decide_a_poisson_ratio_of_one_half`, `test_widely_different_moduli_stay_admissible` |
| (R1.6) | $\mathbf{C}$ equals the Lamé form | `test_isotropic_stiffness_matches_lame_constants` |
| (R1.7) | $G_{23} = E_2/(2(1+\nu_{23}))$ | `test_transversely_isotropic_shear_modulus` |
| (R1.13), (R1.14) | $\mathbf{T}_\varepsilon^{-1} = \mathbf{T}_\sigma^\mathsf{T}$; rotating by $\theta$ then $-\theta$ recovers $\mathbf{C}$ | `test_3d_rotations_are_consistent` |
| (R1.15)–(R1.17) | $\mathbf{Q}$ equals the closed form and the inverse of the condensed compliance | `test_reduced_stiffness_matches_closed_form`, `test_reduced_stiffness_equals_condensed_3d_compliance` |
| (R1.14), (R1.17) | the plane-stress condensation of $\bar{\mathbf{C}}$ equals $\bar{\mathbf{Q}}$ of (R2.5) | `test_q_bar_matches_rotated_3d_stiffness` |
| Section 3.9 | an orthotropic $\mathbf{C}$ given as general gives the same $\mathbf{C}$, $\mathbf{S}$, $\mathbf{Q}$, $\mathbf{Q}_s$, ABD, FSDT section, first-ply failure and Pagano and Navier results, to round-off; a non-symmetric or indefinite $\mathbf{C}$ is refused | `tests/test_anisotropic_material.py` |
| (R1.23), (R1.24) | for a monoclinic $\mathbf{C}$, $\mathbf{Q}$ equals the condensation $C_{ij} - C_{i3}C_{3j}/C_{33}$ and $\mathbf{Q}_s$ the $[23, 13]$ block of $\mathbf{C}$ | `test_reduced_stiffness_of_monoclinic_c_matches_closed_form` |
| (R1.14), (R1.25) | a turned orthotropic $\mathbf{C}$ given as a material gives the laminate stiffness of the turned ply; `Ply` refuses a $\mathbf{C}$ not monoclinic about $z$, Pagano and Navier one not orthotropic | `test_rotated_c_as_material_gives_the_rotated_ply_stiffness`, `test_ply_refuses_a_stiffness_not_monoclinic_about_z`, `test_pagano_and_navier_refuse_a_stiffness_that_is_not_orthotropic` |
| (R1.26), (R1.27) | a uniform loss factor gives $\eta\mathbf{C}$, $\eta\mathbf{Q}$ and $\eta\mathbf{Q}_s$ with $\operatorname{Re}\mathbf{C}^* = \mathbf{C}$; each modulus carries its own loss factor; the shear terms give $\eta_{23}G_{23}$ exactly; $\mathbf{C}''$ is symmetric, positive definite and first order in the loss factors; it turns as $\mathbf{C}$ does | `tests/test_damping.py` |

## 8. References

Cited above: {cite:t}`jones1999` for the engineering constants, the reciprocal
relations and the restrictions on them, {cite:t}`bond1943` for the rotation of
stress in Voigt form, and {cite:t}`reuter1971` for the Reuter matrix. Full entries
are in the [bibliography](R0_notation.md#bibliography).
