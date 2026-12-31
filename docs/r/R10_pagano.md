# R10 · Pagano's exact solution for a cross-ply plate

## 1. Problem

The plate theories of R3 to R6 all assume how the displacement varies through the
thickness. To judge them, the package carries one problem solved without that
assumption: a rectangular cross-ply plate, simply supported on all four edges,
under a doubly sinusoidal transverse load. {cite:t}`pagano1970` showed that the 3D
elasticity equations then reduce to ordinary differential equations in $z$, which
are solved exactly ply by ply. This document derives that system and its solution
by transfer matrices, and the normalised quantities used to compare theories.

## 2. Definitions and assumptions

1. **Plate.** $0 \le x \le a$, $0 \le y \le b$, plies stacked from $z_0$ to $z_N$ as
   in R3. Every ply is at $0°$ or $90°$, so its 3D stiffness in laminate axes,
   $\bar{\mathbf{C}}$ of (R1.14), is orthotropic in $x, y, z$: the entries
   $\bar C_{16}$, $\bar C_{26}$, $\bar C_{36}$ and $\bar C_{45}$ are zero.
2. **Load.** The top face carries the normal traction
   $\sigma_z = q_0\sin px\,\sin qy$, the bottom face is free, and both faces are free
   of shear traction. Here $p = m\pi/a$ and $q = n\pi/b$ for half-wave numbers $m$
   and $n$; positive $q_0$ acts in $+z$.
3. **Edges.** Simply supported with diaphragms: on $x = 0, a$,
   $\sigma_x = v = w = 0$; on $y = 0, b$, $\sigma_y = u = w = 0$.
4. **Assumptions.** Linear 3D elasticity (R1) with perfectly bonded plies; no
   plane-stress or kinematic assumption through the thickness.
5. **Voigt order** $[11, 22, 33, 23, 13, 12]$ as in R1, so $\bar C_{44}$ is the
   $yz$ shear stiffness and $\bar C_{55}$ the $xz$ one.

## 3. Derivation

### 3.1 Separation of variables

The displacement field

\begin{equation*}
u = U(z)\cos px\,\sin qy,\qquad
v = V(z)\sin px\,\cos qy,\qquad
w = W(z)\sin px\,\sin qy
\tag{R10.1}
\end{equation*}

satisfies the edge conditions of item 3 for any amplitudes $U, V, W$
{cite:p}`pagano1970`: $v$, $w$ and (through (R10.3)) $\sigma_x$ vanish with
$\sin px$ at $x = 0, a$, and likewise in $y$. Differentiating (R10.1) gives the
strains

\begin{equation*}
\begin{aligned}
\varepsilon_x &= -pU\,\mathrm{s}\mathrm{s}, &
\varepsilon_y &= -qV\,\mathrm{s}\mathrm{s}, &
\varepsilon_z &= W'\,\mathrm{s}\mathrm{s},\\
\gamma_{yz} &= (V' + qW)\,\mathrm{s}\mathrm{c}, &
\gamma_{xz} &= (U' + pW)\,\mathrm{c}\mathrm{s}, &
\gamma_{xy} &= (qU + pV)\,\mathrm{c}\mathrm{c},
\end{aligned}
\tag{R10.2}
\end{equation*}

where a prime is $\mathrm{d}/\mathrm{d}z$ and $\mathrm{s}\mathrm{s}$,
$\mathrm{s}\mathrm{c}$, $\mathrm{c}\mathrm{s}$ and $\mathrm{c}\mathrm{c}$ abbreviate
$\sin px\sin qy$, $\sin px\cos qy$, $\cos px\sin qy$ and $\cos px\cos qy$.

### 3.2 Stresses

With item 1, Hooke's law gives stresses with the same mode shapes. Writing $T_x$,
$T_y$ and $Z$ for the amplitudes of $\tau_{xz}$, $\tau_{yz}$ and $\sigma_z$:

\begin{equation*}
\begin{aligned}
\sigma_x &= \left(-p\bar C_{11}U - q\bar C_{12}V + \bar C_{13}W'\right)\mathrm{s}\mathrm{s}, &
\sigma_y &= \left(-p\bar C_{12}U - q\bar C_{22}V + \bar C_{23}W'\right)\mathrm{s}\mathrm{s},\\
Z &= -p\bar C_{13}U - q\bar C_{23}V + \bar C_{33}W', &
\tau_{xy} &= \bar C_{66}(qU + pV)\,\mathrm{c}\mathrm{c},\\
T_x &= \bar C_{55}(U' + pW), &
T_y &= \bar C_{44}(V' + qW).
\end{aligned}
\tag{R10.3}
\end{equation*}

### 3.3 The first-order system

Solving the last row and the expression for $Z$ in (R10.3) for the derivatives gives

\begin{equation*}
U' = \frac{T_x}{\bar C_{55}} - pW,\qquad
V' = \frac{T_y}{\bar C_{44}} - qW,\qquad
W' = \frac{Z + p\bar C_{13}U + q\bar C_{23}V}{\bar C_{33}}.
\tag{R10.4}
\end{equation*}

The three equilibrium equations, $\partial_x\sigma_x + \partial_y\tau_{xy} +
\partial_z\tau_{xz} = 0$ and its two companions, after substituting (R10.3) and
cancelling the mode shapes, give

\begin{equation*}
\begin{aligned}
T_x' &= \left(p^2\bar C_{11} + q^2\bar C_{66}\right)U + pq\left(\bar C_{12} + \bar C_{66}\right)V - p\bar C_{13}W',\\
T_y' &= pq\left(\bar C_{12} + \bar C_{66}\right)U + \left(p^2\bar C_{66} + q^2\bar C_{22}\right)V - q\bar C_{23}W',\\
Z' &= pT_x + qT_y .
\end{aligned}
\tag{R10.5}
\end{equation*}

Substituting $W'$ from (R10.4) into (R10.5), the state vector
$\mathbf{X} = [U, V, W, T_x, T_y, Z]^\mathsf{T}$ obeys, within ply $k$,

\begin{equation*}
\mathbf{X}'(z) = \mathbf{A}_k\,\mathbf{X}(z),
\tag{R10.6}
\end{equation*}

a linear system with the constant 6 x 6 matrix $\mathbf{A}_k$ whose rows are
(R10.4) and (R10.5).

### 3.4 Transfer matrices and the face conditions

Across a ply (or a sub-layer) of thickness $\Delta z$, (R10.6) integrates exactly to

\begin{equation*}
\mathbf{X}(z + \Delta z) = \exp\left(\mathbf{A}_k\,\Delta z\right)\mathbf{X}(z).
\tag{R10.7}
\end{equation*}

The plies are perfectly bonded, so the displacements and the tractions on planes
$z = \text{const}$, which are all six entries of $\mathbf{X}$, are continuous at
interfaces. Split $\mathbf{X}$ into the displacements $\mathbf{u} = [U, V, W]^\mathsf{T}$
and the tractions $\mathbf{t} = [T_x, T_y, Z]^\mathsf{T}$, and write the transfer matrix of
sub-layer $i$, from height $z_i$ to $z_{i+1}$, in 3 x 3 blocks $\mathbf{P}_{uu}$,
$\mathbf{P}_{ut}$, $\mathbf{P}_{tu}$ and $\mathbf{P}_{tt}$. At every height the tractions are
$\mathbf{t}_i = \mathbf{R}_i\mathbf{u}_i$, where $\mathbf{R}_i$ is the stiffness of the part
of the plate below. The bottom face is free of traction, so $\mathbf{R}_0 = \mathbf{0}$, and
(R10.7) gives

\begin{equation*}
\mathbf{u}_{i+1} = \mathbf{F}_i\mathbf{u}_i,\qquad
\mathbf{F}_i = \mathbf{P}_{uu} + \mathbf{P}_{ut}\mathbf{R}_i,\qquad
\mathbf{R}_{i+1} = \left(\mathbf{P}_{tu} + \mathbf{P}_{tt}\mathbf{R}_i\right)\mathbf{F}_i^{-1}.
\tag{R10.8}
\end{equation*}

The top face has $T_x = T_y = 0$ and $Z = q_0$, so its displacements follow from a 3 x 3
system, and those below from (R10.8) on the way down:

\begin{equation*}
\mathbf{R}_N\,\mathbf{u}_N = \begin{bmatrix}0\\ 0\\ q_0\end{bmatrix},\qquad
\mathbf{u}_i = \mathbf{F}_i^{-1}\mathbf{u}_{i+1},\qquad
\mathbf{t}_i = \mathbf{R}_i\mathbf{u}_i .
\tag{R10.9}
\end{equation*}

(R10.7) then gives $\mathbf{X}$ at any height from the state at the bottom of its sub-layer,
and (R10.3) every stress. No approximation has been made: the solution is exact to
round-off. Multiplying the transfer matrices of the whole plate together gives the same
equations, but the state grows exponentially with $z$, and for a load wavelength shorter
than the thickness the product loses every digit.

### 3.5 Normalised results

For $m = n = 1$ and a span-to-thickness ratio $S = a/h$, the comparison quantities
of {cite:t}`pagano1970` are

\begin{equation*}
\bar w = \frac{100\,E_2h^3}{q_0a^4}\,w\!\left(\tfrac a2, \tfrac b2, e\right),\qquad
\bar\sigma_x = \frac{\sigma_x}{q_0S^2},\quad
\bar\sigma_y = \frac{\sigma_y}{q_0S^2},\quad
\bar\tau_{xz} = \frac{\tau_{xz}}{q_0S},\quad
\bar\tau_{yz} = \frac{\tau_{yz}}{q_0S},
\tag{R10.10}
\end{equation*}

with the normal stresses at $(a/2, b/2)$ on the faces, $\tau_{xz}$ at $(0, b/2)$ and
$\tau_{yz}$ at $(a/2, 0)$ on the mid-plane, and $E_2$ that of the first ply. As
$S \to \infty$, $\bar w$ tends to the thin-plate (CLPT) value: the Navier solution
of $D_{11}w_{,xxxx} + 2(D_{12} + 2D_{66})w_{,xxyy} + D_{22}w_{,yyyy} = q$,

\begin{equation*}
w_{\mathrm{CLPT}} = \frac{q_0}{D_{11}p^4 + 2(D_{12} + 2D_{66})p^2q^2 + D_{22}q^4},
\tag{R10.11}
\end{equation*}

and the excess of the exact deflection over (R10.11), due to transverse shear and
thickness deformation, falls as $1/S^2$.

### 3.6 The plate theories on the same plate

To measure a theory's error, the same plate is solved under the theory's own
kinematics. The fields of its generalised section (R4.1) are taken with the mode
shapes of (R10.1),

\begin{equation*}
u_0,\ \beta_x,\ a_{jx} \propto \mathrm{c}\mathrm{s},\qquad
v_0,\ \beta_y,\ a_{jy} \propto \mathrm{s}\mathrm{c},\qquad
w_0 \propto \mathrm{s}\mathrm{s},
\tag{R10.12}
\end{equation*}

which meet the edge conditions of item 3 in the theory's sense ($w_0$, the tangential
displacement and the normal resultants vanish on each edge). Then every entry of
$\mathbf{e}$ (R4.3) and $\mathbf{s}$ (R4.4) is an amplitude times one of
$\mathrm{s}\mathrm{s}$, $\mathrm{c}\mathrm{c}$, $\mathrm{c}\mathrm{s}$ or
$\mathrm{s}\mathrm{c}$: $\mathbf{e} = \mathbf{B}_e\mathbf{d}$ and
$\mathbf{s} = \mathbf{B}_s\mathbf{d}$ for the amplitude vector
$\mathbf{d} = [U, V, W, X, Y, A_{1x}, A_{1y}, \ldots]$, with the signs of the mode
shapes' derivatives in $\mathbf{B}_e$ and $\mathbf{B}_s$. Over the plate each of the
four products integrates against itself to $ab/4$ and against any other to zero, so
the total potential energy of (R4.5) less the work of the load is

\begin{equation*}
\Pi = \frac{ab}{4}\left[\frac12\,\mathbf{d}^\mathsf{T}\left(\mathbf{B}_e^\mathsf{T}(\mathbf{C}_{ee}\circ\mathbf{M}_e)\mathbf{B}_e
+ \mathbf{B}_s^\mathsf{T}(\mathbf{C}_{ss}\circ\mathbf{M}_s)\mathbf{B}_s\right)\mathbf{d} - q_0W\right],
\tag{R10.13}
\end{equation*}

where $\mathbf{M}$ has a one where two entries share a product and a zero elsewhere,
and $\circ$ multiplies entry by entry. Setting $\partial\Pi/\partial\mathbf{d} = 0$
gives a linear system of size $5 + 2m$. For cross-ply laminates the section matrices
have no 16 or 26 terms, $\mathbf{M}$ removes nothing, and its solution is the exact
Navier solution of the theory's plate equations. CLPT is solved with
$X = -pW$, $Y = -qW$ (so $\boldsymbol\gamma^0 = 0$) instead of its penalty, which
recovers (R10.11) exactly.

The in-plane stress at height $z$ is $\bar{\mathbf{Q}}\,\mathbf{E}(z)\mathbf{B}_e\mathbf{d}$,
enrichment strains included. The theories give transverse shear stress that is
constant through each ply (or each layer), so for comparison it is recovered from
the first two equilibrium equations of 3D elasticity, integrated up from the
traction-free bottom face:

\begin{equation*}
T_x(z) = -\int_{z_0}^{z}\left(p\,\sigma_x - q\,\tau_{xy}\right)\mathrm{d}z,\qquad
T_y(z) = -\int_{z_0}^{z}\left(q\,\sigma_y - p\,\tau_{xy}\right)\mathrm{d}z,
\tag{R10.14}
\end{equation*}

with the amplitudes of $\sigma_x, \sigma_y$ ($\mathrm{s}\mathrm{s}$) and
$\tau_{xy}$ ($\mathrm{c}\mathrm{c}$). The integrand is linear between tabulation
heights, so the midpoint rule on each interval is exact. Plate equilibrium,
$N_{x,x} + N_{xy,y} = 0$, makes both vanish again at the top face.

## 4. Algorithm

1. Reject any ply not at $0°$ or $90°$.
2. Rotate each ply's 3D stiffness to laminate axes by (R1.14).
3. Split each ply into `sublayers` equal layers (default 8), or more where a state would
   grow by more than $e^2$ across one, from the largest real part of the eigenvalues of
   $\mathbf{A}_k$. The tractions are divided by one stiffness, so that both halves of
   $\mathbf{X}$ have the same size.
4. Compute the exponentials with SciPy when it is installed, else by scaling and
   squaring with a Taylor series; carry $\mathbf{R}$ up by (R10.8), solve (R10.9), and
   store the state at the bottom of each sub-layer.
5. On request, propagate to any height by (R10.7) and evaluate (R10.3).

## 5. Implementation

| Result | Implemented in |
|---|---|
| Items 1, 2, (R10.6) | {py:class}`~laminate_constitutive_model.PaganoPlate` (constructor; the system matrix is `_system`) |
| (R10.7)–(R10.9) | `PaganoPlate`, on construction |
| (R10.7) | {py:meth}`PaganoPlate.state_at <laminate_constitutive_model.PaganoPlate.state_at>` |
| (R10.3) | {py:meth}`PaganoPlate.profile <laminate_constitutive_model.PaganoPlate.profile>`, returning a {py:class}`~laminate_constitutive_model.PaganoProfile` |
| (R10.10) | {py:meth}`PaganoPlate.centre_deflection <laminate_constitutive_model.PaganoPlate.centre_deflection>`, {py:meth}`PaganoPlate.nondimensional <laminate_constitutive_model.PaganoPlate.nondimensional>` |
| (R10.12), (R10.13) | {py:class}`~laminate_constitutive_model.NavierPlate` (constructor), {py:meth}`NavierPlate.in_plane_stress <laminate_constitutive_model.NavierPlate.in_plane_stress>` |
| (R10.14) | {py:meth}`NavierPlate.equilibrium_shear_stress <laminate_constitutive_model.NavierPlate.equilibrium_shear_stress>`, {py:meth}`NavierPlate.nondimensional <laminate_constitutive_model.NavierPlate.nondimensional>` |

## 6. Limits

1. **Cross-ply, simply supported, sinusoidal.** Angle plies couple the modes and
   break the separation (R10.1); other edge conditions are not diaphragms. Other
   loads need a Fourier series of such solutions, which the package does not sum.
2. **Normalisation.** $\bar w$ uses $E_2$ of the first ply; compare with published
   tables only for laminates of one material.
3. **Round-off.** The solution is exact to round-off for any wavelength; about 14 digits agree
   with 900-digit arithmetic at $a/h = 1000$ and 13 at $a/h = 0.2$.

## 7. Verification

These results are checked by `tests/test_pagano.py` and `tests/test_navier.py`; [V6](../v/V6_pagano_recovery.md) and [V7](../v/V7_theories_vs_pagano.md) list each check with its measured error and tolerance.

| Result | Check | Test |
|---|---|---|
| (R10.9) | $\sigma_z = 0$ at the bottom and $q_0$ at the top; no shear traction on either face | `test_face_tractions` |
| (R10.7) | displacements and $z$-tractions continuous at every interface | `test_interface_continuity` |
| (R10.11) | $\bar w$ tends to the CLPT Navier value, with an excess falling as $1/S^2$ | `test_thin_plate_limit_approaches_clpt` |
| (R10.10) | the published exact values of a $[0/90/90/0]$ plate at $a/h = 4$, 10 and 100 | `test_four_layer_plate_matches_published_values` |
| Item 1 | an angle-ply laminate is refused | `test_angle_ply_is_refused` |
| (R10.13) | CLPT against (R10.11); FSDT against a hand-assembled system and the values of {cite:t}`reddy1981` | `test_clpt_matches_closed_form`, `test_fsdt_matches_hand_assembled_system`, `test_fsdt_matches_published_values` |
| (R10.14) | the recovered shear stress vanishes on the top face | `test_equilibrium_shear_vanishes_on_top_face` |
| Section 3.6 | each theory's error against (R10.9) stays within its envelope, and below 1 % at $a/h = 100$ | `test_theory_error_envelopes`, `test_theories_converge_in_the_thin_limit` |

## 8. References

Cited above: {cite:t}`pagano1970` for the exact solution and its normalised results;
{cite:t}`reddy1981` for the FSDT values that check Section 3.6.
Full entries are in the [bibliography](R0_notation.md#bibliography).
