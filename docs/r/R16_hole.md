# R16 · Stresses round a circular hole

## 1. Problem

The edge of a hole is a free edge (R13), but the strain along it changes from point to point, and
so does the direction of the edge against the plies.

Given a laminate with a circular hole and the in-plane load far from it, this document derives the
strain along the hole edge at every angle, and from it the interlaminar stresses there.

## 2. Definitions and assumptions

1. The hole has radius $R$ and its centre at the origin. $\theta$ is measured from the laminate's $x$ axis
   and $r$ from the centre. $\boldsymbol N^\infty = (N_x^\infty, N_y^\infty, N_{xy}^\infty)$ is the load far away.
2. $\boldsymbol a = \boldsymbol A^{-1}$, with entries numbered 1, 2 and 6, is the membrane compliance (R3).
3. **Assumption H1.** The laminate is symmetric, $\boldsymbol B = \boldsymbol 0$, and is not bent.
4. **Assumption H2.** The laminate is infinite.
5. **Assumption H3.** The radius is much larger than the laminate thickness: $R \gg \ell$, with $\ell$ the
   boundary layer of (R13.6).
6. The edge of the hole carries no load.

## 3. Derivation

### 3.1 The thin plate

The resultants derive from a stress function, and compatibility of the strains
$\boldsymbol a\boldsymbol N$ gives a fourth-order equation for it. Its solutions are functions of
$z_k = x + \mu_k y$ {cite:p}`lekhnitskii1968`:

\begin{equation*}
N_x = 2\,\mathrm{Re}\sum_{k=1}^2 \mu_k^2\,\varphi_k'(z_k),\quad
N_y = 2\,\mathrm{Re}\sum_{k=1}^2 \varphi_k'(z_k),\quad
N_{xy} = -2\,\mathrm{Re}\sum_{k=1}^2 \mu_k\,\varphi_k'(z_k),
\tag{R16.1}
\end{equation*}

where $\mu_1, \mu_2$ are the two roots with positive imaginary part of

\begin{equation*}
a_{11}\mu^4 - 2a_{16}\mu^3 + (2a_{12} + a_{66})\mu^2 - 2a_{26}\mu + a_{22} = 0 .
\tag{R16.2}
\end{equation*}

### 3.2 The hole

The function

\begin{equation*}
\zeta_k = \frac{z_k + \sqrt{z_k^2 - R^2(1 + \mu_k^2)}}{R(1 - \mathrm{i}\mu_k)}
\tag{R16.3}
\end{equation*}

maps the plate outside the hole to $|\zeta_k| \ge 1$, and equals $\mathrm e^{\mathrm i\theta}$ on the edge
for both $k$. Of the two signs of the root, the one with $|\zeta_k| \ge 1$ is meant. A disturbance
$\varphi_k = C_k/\zeta_k$ dies out far away, and it cancels the load of $\boldsymbol N^\infty$ on the edge
when

\begin{equation*}
C_1 + C_2 = -\tfrac{R}{2}\big(N_y^\infty - \mathrm i N_{xy}^\infty\big),\qquad
\mu_1 C_1 + \mu_2 C_2 = -\tfrac{R}{2}\big(\mathrm i N_x^\infty - N_{xy}^\infty\big) .
\tag{R16.4}
\end{equation*}

The resultants are then

\begin{equation*}
\boldsymbol N = \boldsymbol N^\infty + 2\,\mathrm{Re}\sum_{k=1}^2
\begin{pmatrix}\mu_k^2 \\ 1 \\ -\mu_k\end{pmatrix}\varphi_k',\qquad
\varphi_k' = \frac{-C_k}{\zeta_k\sqrt{z_k^2 - R^2(1 + \mu_k^2)}} .
\tag{R16.5}
\end{equation*}

**Equal roots.** In a quasi-isotropic laminate $\mu_1 = \mu_2 = \mathrm i$, and (R16.4) has no solution. The roots
are then moved apart by $10^{-4}$. Equilibrium and the free edge remain exact, and the error in
compatibility is of the order of the square of that distance, $10^{-8}$.

### 3.3 The strain at the edge

A uniform temperature or moisture state that does not bend the laminate expands it freely, hole
included, and causes no resultants. With $\boldsymbol N^{\mathrm{free}}$ the resultants of the
restrained free strain (R7), the total strain at the edge is

\begin{equation*}
\boldsymbol\varepsilon^0(\theta) = \boldsymbol a\,\big[\boldsymbol N(R, \theta) + \boldsymbol N^{\mathrm{free}}\big] .
\tag{R16.6}
\end{equation*}

### 3.4 The interlaminar stresses

At each $\theta$ the edge is taken as straight, with its tangent at $\theta - 90°$, so that $n$ of R13 is
the outward radius, and with the strain (R16.6) uniform. R13 then gives the interlaminar stresses, R14 the energy
release rate and R15 the onset. {cite:t}`raju1982` proposed this and compared it with
three-dimensional finite elements.

### 3.5 What is left out

Three effects are smaller than the terms kept by the factor $\ell/R$: the change of strain along
the radius, the change of the edge field along the hole, and the hoop stress of each ply, which acts like a
force $\sigma_\theta/R$ per unit volume towards the centre.

They matter where the straight-edge stress is itself small. At $\theta = 90°$ in a cross-ply laminate
under $N_x$, the hoop stress is largest, while only the difference between Poisson's ratios drives the edge
field. There $\sigma_z$ and $\tau_{zr}$ can be wrong in sign at $R$ of 5 thicknesses (Section 6).

## 4. Algorithm

1. Form $\boldsymbol a$, solve (R16.2), and separate equal roots.
2. At each angle evaluate (R16.5) at $r = R$ and (R16.6).
3. Solve the free edge at $\theta - 90°$ (R13), once per angle for all loads, and evaluate the strain. Angles
   180° apart have the same solution, solved with an edge direction between 0 and 180°. For $\theta$ from −90° up to
   90° that is the direction at the opposite position, so $\tau_{23}$ and $\tau_{13}$ in ply axes have the sign they have
   there; stresses in edge axes and the onset check are the same.

## 5. Implementation

| Result | Implemented in |
|---|---|
| (R16.1) to (R16.5) | {py:meth}`CircularHole.resultants <laminate_constitutive_model.CircularHole.resultants>` |
| (R16.6) | {py:meth}`CircularHole.edge_strain <laminate_constitutive_model.CircularHole.edge_strain>` |
| Section 3.4 | {py:meth}`CircularHole.edge_field <laminate_constitutive_model.CircularHole.edge_field>`, {py:meth}`CircularHole.delamination <laminate_constitutive_model.CircularHole.delamination>` |

## 6. Limits

1. **Radius.** With $R$ of 5 laminate thicknesses, against the three-dimensional finite elements of
   {cite:t}`raju1982` ([V12](../v/V12_hole.md)):
   - $\tau_{z\theta}$, the largest interlaminar stress in their laminates, is right to 3 % of its peak up to 60° and
     12 % too high at its peak at 75°;
   - $\sigma_z$ close to the edge is right to 0.04 of the gross stress up to 75°. At 90° in [0/90]s it is
     three times too high;
   - at 90°, a quarter of a ply and more from the edge, $\sigma_z$ and $\tau_{zr}$ have the wrong sign. An averaged
     peel stress there is not to be relied on, in either direction.

   Expect these errors to go with the thickness over the radius.
2. **Small holes.** A hole with a radius near the laminate thickness, such as most bolt holes in thick laminates, needs solid
   finite elements.
3. **Finite width.** The strain concentration of a plate of finite width is higher. Scale the load to match.
4. **Bolts.** The edge is unloaded; bearing and clamping are not covered.
5. **Other loads and shapes.** For bending, an unsymmetric laminate or another shape of hole, take the strain at the edge from a
   shell model and give it to R13 directly.

## 7. Verification

The measured errors are in [V12](../v/V12_hole.md); the tests are in `tests/test_hole.py`.

| Result | Check | Test |
|---|---|---|
| (R16.5) | the isotropic solution of Kirsch; a published stress concentration | `test_quasi_isotropic_plate_is_kirsch`, `test_published_stress_concentration` |
| (R16.5) | free edge, far load, equilibrium and compatibility in an unbalanced laminate | `test_plate_solution_is_exact` |
| (R16.6) | free expansion | `test_free_expansion_adds_no_load` |
| Section 3.4 | published straight-edge estimates | `test_published_straight_edge_estimates` |
| Section 3.5 | published three-dimensional finite elements | `test_published_three_dimensional_shear`, `test_published_three_dimensional_peel` |
| Onset | the scan against single angles; the half-turn | `test_delamination_scans_the_hole`, `test_opposite_positions_agree` |

## 8. References

Cited above: {cite:t}`lekhnitskii1968` for the plate; {cite:t}`raju1982` for the interlaminar stresses. Full entries are in
the [bibliography](R0_notation.md#bibliography).
