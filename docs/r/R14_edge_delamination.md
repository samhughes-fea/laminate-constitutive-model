# R14 · Energy release rate of an edge delamination

## 1. Problem

The averaged stress of R13 tells whether a delamination may start at a free edge. Whether
one that exists will grow is a question of energy: growth by a unit area releases an elastic
energy $G$, the energy release rate, and the interface needs its toughness $G_c$ to
separate. The toughness is several times higher when the faces slide than when they open,
so the opening, sliding and tearing parts of $G$ are needed as well as the total.

Given a laminate, the direction of its edge, the delaminated interfaces, their length and
the strain near the edge, this document derives $G_\mathrm{I}$, $G_\mathrm{II}$ and
$G_\mathrm{III}$ at the front of the delamination, and the toughness to compare them with.

## 2. Definitions and assumptions

1. **Edge axes** $t, n, z$ are those of R13, and so are assumptions E1 to E4 on the
   laminate and its edge.
2. **Assumption D1, a straight front.** The delamination covers $0 < n < s$ at one or more
   interfaces, all of the same length $s$. Its front is the line $n = s$. A *long*
   delamination has $s$ much larger than the thickness.
3. **Assumption D2, fixed strain.** While the delamination grows, $\varepsilon_t$,
   $\kappa_t$ and $\kappa_{tn}$ stay the same in every part of the laminate: the intact
   laminate far ahead of the front holds them.
4. **Assumption D3, free faces.** The faces of the delamination carry no traction. Contact,
   friction and bridging fibres are left out.
5. **Parts.** Behind the front the delaminations cut the laminate into sublaminates
   $i = 1, 2, \dots$, listed from the bottom.
6. **Modes** refer to the front: $\mathrm{I}$ opens the faces along $z$, $\mathrm{II}$ slides
   them along $n$, across the front, and $\mathrm{III}$ slides them along $t$, parallel to it.

## 3. Derivation

### 3.1 The classical fields on the two sides

Ahead of the front the classical strain is that of (R13.1) for the whole laminate,
$\mathbf{e} = [\boldsymbol\varepsilon^0, \boldsymbol\kappa]$. Behind it each part is a laminate
with two free sides of its own, so (R13.1) applies to each with its own ABD matrix and free
resultants, and gives a strain $\mathbf{e}_i$. Under D2 only three components change:

\begin{equation*}
\mathbf{d}_i = \mathbf{e}_i - \mathbf{e} = [0,\ d\varepsilon_n,\ d\gamma_{tn},\ 0,\ d\kappa_n,\ 0].
\tag{R14.1}
\end{equation*}

Subtract the classical field of the intact laminate everywhere. It is free of interlaminar
stress, so the faces of the delamination stay free. What is left behind the front, at the
distance $r = s - n$ from it, is the elastic field of the strain $\mathbf{d}_i$,

\begin{equation*}
\begin{gathered}
u_t = -r\,d\gamma_{tn},\qquad u_n = -r\,(d\varepsilon_n + z\,d\kappa_n), \\
u_z = -\tfrac{1}{2}r^2\,d\kappa_n + \int_{z_i}^{z}\varepsilon_z\,\mathrm{d}z',\qquad
\varepsilon_z = -\frac{\bar C_{z\beta}}{\bar C_{zz}}\,(\mathbf{d}\boldsymbol\varepsilon + z'\,\mathbf{d}\boldsymbol\kappa)_\beta ,
\end{gathered}
\tag{R14.2}
\end{equation*}

with $z_i$ the bottom of the part and $\beta$ over $tt, nn, tn$. A temperature or moisture
state causes the same free strain on both sides, so it drops out of (R14.2) and acts only
through $\mathbf{e}_i$ and $\mathbf{e}$.

### 3.2 The fields that decay from the front

To (R14.2) come solutions $\mathbf{U}e^{\lambda n}$ of (R13.5): ahead of the front, those of
the whole laminate that decay with $n$; behind it, those of each part that decay with $r$,
which means that they grow with $n$. These need no second eigenproblem. Half a turn about
$z$ maps a laminate on itself and reverses $t$ and $n$, so every solution
$(\lambda, \mathbf{U}, \mathbf{F})$ has a partner

\begin{equation*}
\left(-\lambda,\quad \operatorname{diag}(-1, -1, 1)\,\mathbf{U},\quad
\operatorname{diag}(1, 1, -1)\,\mathbf{F}\right)
\tag{R14.3}
\end{equation*}

at every node, in the order $t, n, z$. Each part may also move as a rigid body: three
translations and the rotation $u_n = \omega z$, $u_z = \omega r$. If the delamination has a
finite length, solutions that decay from the edge $n = 0$ into each part are needed too.

### 3.3 Joining the two sides

At the front the displacements of each part equal those of the plies ahead of it, and the
nodal forces balance. With $\mathbf{a}$ the amplitudes ahead, $\mathbf{b}_i$ those of the growing
and $\mathbf{c}_i$ those of the edge solutions of part $i$, $\mathbf{R}_i$ its rigid motions with
amplitudes $\mathbf{r}_i$, and $\mathbf{f}(\cdot)$ the nodal forces (R13.7) of a classical stress,

\begin{equation*}
\begin{aligned}
\mathbf{U}\mathbf{a} - \mathbf{U}_i^{+}\mathbf{b}_i - \mathbf{U}_i^{-}\mathbf{E}_i\mathbf{c}_i - \mathbf{R}_i\mathbf{r}_i
&= \mathbf{u}_i(\mathbf{d}_i) && \text{at the nodes of each part}, \\
\mathbf{F}\mathbf{a} - \textstyle\sum_i\left(\mathbf{F}_i^{+}\mathbf{b}_i + \mathbf{F}_i^{-}\mathbf{E}_i\mathbf{c}_i\right)
&= \textstyle\sum_i\mathbf{f}(\mathbf{d}_i) && \text{at the nodes of the laminate}, \\
\mathbf{F}_i^{+}\mathbf{E}_i\mathbf{b}_i + \mathbf{F}_i^{-}\mathbf{c}_i &= -\mathbf{f}(\mathbf{e}_i)
&& \text{on the edge face},
\end{aligned}
\tag{R14.4}
\end{equation*}

where $\mathbf{E}_i = \operatorname{diag}(e^{-|\lambda|s})$ with $|\lambda|$ short for the decay rate.
The last row and $\mathbf{c}_i$ are absent for a long delamination. At a delaminated interface
the first row holds twice, once for each face. There are more equations than unknowns, for the
reason given at (R13.7): the resultants of all these forces vanish by themselves. The system is
consistent and its solution unique.

### 3.4 The total from laminate theory

For a long delamination the total needs no field at the front. When the front moves by a unit
length, a unit area of laminate changes from intact to split at fixed $\varepsilon_t$,
$\kappa_t$ and $\kappa_{tn}$. With the potential energy per unit area

\begin{equation*}
\Pi(\mathbf{e}) = \tfrac{1}{2}\,\mathbf{e}^\mathsf{T}\begin{bmatrix}\mathbf{A} & \mathbf{B}\\ \mathbf{B} & \mathbf{D}\end{bmatrix}\mathbf{e}
- \mathbf{e}^\mathsf{T}\begin{bmatrix}\mathbf{N}^{ht}\\ \mathbf{M}^{ht}\end{bmatrix},
\tag{R14.5}
\end{equation*}

up to a constant that is the same on both sides,

\begin{equation*}
G_\text{all} = \Pi(\mathbf{e}) - \sum_i\Pi_i(\mathbf{e}_i),
\tag{R14.6}
\end{equation*}

the sum over all the fronts. For in-plane tension of a symmetric laminate this is the
stiffness lost by delaminating, the form in common use for the edge-delamination test
{cite:p}`raju1987`.

### 3.5 The modes from the closure of the crack

Let the delamination grow by a small length $\ell_c$. The energy released is the work that
would close it again {cite:p}`rybicki1977`: the traction $\mathbf{q}(x)$ at a distance $x$ ahead
of the front, against the opening

\begin{equation*}
\boldsymbol\delta(r) = \mathbf{u}^\text{upper} - \mathbf{u}^\text{lower}
\tag{R14.7}
\end{equation*}

at $r = \ell_c - x$ behind it. The traction comes from the equilibrium of the plies below,
(R13.8). As at the edge in (R13.9), the mesh keeps a part of the singular traction in a nodal
force $\mathbf{c}$ at the front, here the force of the plies below ahead of the front less their
force behind it, and that part closes the opening $\boldsymbol\delta(\ell_c)$:

\begin{equation*}
G_m = \frac{1}{2\ell_c}\left(\int_0^{\ell_c} q_m(x)\,\delta_m(\ell_c - x)\,\mathrm{d}x -
c_m\,\delta_m(\ell_c)\right),\qquad
\begin{aligned} m = z &: G_\mathrm{I}\\ m = n &: G_\mathrm{II}\\ m = t &: G_\mathrm{III}\end{aligned}
\tag{R14.8}
\end{equation*}

For a long delamination the sum $G = G_\mathrm{I} + G_\mathrm{II} + G_\mathrm{III}$ does not
depend on $\ell_c$; with $\mathbf{c}$ included it equals (R14.6) to rounding, whatever the mesh.
The field moves along with the front without changing, so the opening behind the present
front is also the opening after growth.

That is not so for a short one, whose opening changes as it grows. The sum then drifts with
$\ell_c$: by under 1 % up to a quarter of the length $s$, but by 0.5 to 13 % at $\ell_c = s$ in the
laminates tried. Its limit for $\ell_c \to 0$ exists and is $G$, so at a finite length the
three parts are scaled by one factor to sum to the value at $10^{-4}\,\ell_c$. Only the split keeps
the closure length.

The parts do depend on $\ell_c$ when the plies on the two sides differ. The stress at the front
then behaves as $x^{-1/2 \pm i\gamma}$, which turns opening into sliding and back ever faster as
$x \to 0$, so the parts have no limit as $\ell_c \to 0$ {cite:p}`raju1987`. This belongs to
the model of a crack between two plies with no resin in between, and not to the mesh. A real
interface has a thin resin layer; with it modelled, {cite:t}`raju1987` found a definite split,
and the plain interface with $\ell_c$ of a quarter to a half of a ply came within 4
percentage points of it in $G_\mathrm{I}$ and 2 in $G_\mathrm{II}$. The code takes $\ell_c$ from
the caller and returns it with the result. A small negative $G_\mathrm{III}$ or
$G_\mathrm{II}$ is a product of this split and not an error.

### 3.6 Toughness under mixed modes

The shear share of the energy release rate is

\begin{equation*}
B = \frac{G_\mathrm{II} + G_\mathrm{III}}{G_\mathrm{I} + G_\mathrm{II} + G_\mathrm{III}} .
\tag{R14.9}
\end{equation*}

{cite:t}`benzeggagh1996` fitted the toughness of a glass/epoxy at all mixtures of modes I and
II by one exponent $\eta$:

\begin{equation*}
G_c(B) = G_{\mathrm{I}c} + (G_{\mathrm{II}c} - G_{\mathrm{I}c})\,B^\eta .
\tag{R14.10}
\end{equation*}

Their tests have no mode III. Counting it as shear with the toughness $G_{\mathrm{II}c}$ follows
{cite:t}`camanho2002`, who note that no mixed-mode data with mode III were available. It
is an assumption, and matters most between $+\theta$ and $-\theta$ plies, which tear.

A toughness from edge-delamination tests needs care. The usual data reduction counts one
delaminated area at each edge even when two interfaces are taken as delaminated
{cite:p}`obrien1981`, which gives twice the $G$ of each front in (R14.8). Halve such a value before
comparing.

$G_{\mathrm{I}c}$ should be the value at the start of growth. In a double cantilever beam test
the apparent toughness rises as fibres bridge the faces, which an edge delamination between
plies of different angle need not repeat.

### 3.7 Growth

The delamination grows when

\begin{equation*}
\frac{G}{G_c(B)} \ge 1 .
\tag{R14.11}
\end{equation*}

$G$ is quadratic in the loads and $B$ does not change when they grow together, thermal part
included, so growth starts when they are multiplied by $\left(G/G_c\right)^{-1/2}$.

## 4. Algorithm

1. Solve steps 1 to 3 of R13 for the laminate and for each part, the parts keeping their own
   height in the laminate and hence the same nodes.
2. Form the partners (R14.3) and the matrix of (R14.4), and factorise it by QR. This and step 1
   are done once for a laminate, an edge direction and a length.
3. For each load case, solve (R13.1) for the laminate and the parts, form the right side of
   (R14.4) from (R14.2), and solve. Stop if the equations are not met.
4. For a long delamination evaluate (R14.6).
5. For a closure length evaluate (R14.8) by 32 Gauss points in $c$, with $x = \ell_c c^3$ to
   gather them at the front. At a finite length, scale the parts to the limit of their sum.

## 5. Implementation

| Result | Implemented in |
|---|---|
| (R14.3), (R14.4) | {py:class}`~laminate_constitutive_model.DelaminatedEdge` |
| (R14.1), (R14.2), (R14.4) | {py:meth}`DelaminatedEdge.solve <laminate_constitutive_model.DelaminatedEdge.solve>` |
| (R14.5), (R14.6) | {py:attr}`DelaminatedEdgeField.classical_total <laminate_constitutive_model.DelaminatedEdgeField.classical_total>` |
| (R14.7) | {py:meth}`DelaminatedEdgeField.opening <laminate_constitutive_model.DelaminatedEdgeField.opening>` |
| (R14.8) | {py:meth}`DelaminatedEdgeField.energy_release_rate <laminate_constitutive_model.DelaminatedEdgeField.energy_release_rate>` |
| (R14.9), (R14.11) | {py:class}`~laminate_constitutive_model.EnergyReleaseRate` |
| (R14.10) | {py:func}`~laminate_constitutive_model.benzeggagh_kenane`, {py:class}`~laminate_constitutive_model.InterlaminarToughness` |

## 6. Limits

1. **Fixed strain.** $G$ is for given total $\varepsilon_t$, $\kappa_t$, $\kappa_{tn}$. A strain
   measured on a specimen that has already cooled is mechanical only: add the laminate's free
   contraction, `solve_strains(laminate, state=state)`. Where the
   delaminated strip is wide enough to soften the part, its strain rises as it grows; give
   the solver the strain of the softened part.
2. **Contact.** Where the solution makes the faces pass through each other, they would
   press together instead. `overlap` marks this. $G_\mathrm{I}$ is then the product of a
   compression and an overlap, positive without any opening, and the split means nothing.
3. **Closure length.** See Section 3.5. Largest change of a mode's share, in percentage points
   of $G$, from the value at 12 elements per ply, for long delaminations in [0/35/−35/90]s,
   [0/90]s, [30/−60/90/0] and [45/0/−45/90]s in T300/5208:

   | Elements per ply | $\ell_c$ = 1 ply | 1/4 ply | 1/10 ply | 1/20 ply |
   |---|---|---|---|---|
   | 2 | 1.5 | 4.0 | 6.2 | 7.4 |
   | 4 (default) | 0.5 | 1.5 | 3.6 | 5.3 |
   | 6 | 0.2 | 0.5 | 1.3 | 2.6 |
   | 8 | 0.05 | 0.15 | 0.4 | 0.8 |

   The total of a long delamination has no such error: it agrees with (R14.6) to rounding.
4. **Cost.** About 0.15 s for 8 plies at the default mesh, 0.7 s for 16 and 9 s for 48; a
   further load case takes much less.
5. **A length must exist.** $G$ goes to zero with $s$, so energy alone never starts a
   delamination from a sound edge. R13's stress check and this one are two halves of that
   question.
6. **Growth only.** Nothing follows the delamination as it grows
   ([decision 0003](../decisions/0003-no-progressive-damage.md)). Delaminations of different
   lengths, curved fronts, matrix cracks that feed a delamination, and fronts near a
   corner are not covered.

## 7. Verification

The measured errors are in [V10](../v/V10_edge_delamination.md); the tests are in
`tests/test_edge_delamination.py`.

| Result | Check | Test |
|---|---|---|
| (R14.8), modes | the finite elements of {cite:t}`raju1987`, a carbon/epoxy laminate | `test_modes_match_raju_crews_and_aminpour` |
| (R14.8), with and without the oscillation | their two pairs of isotropic materials | `test_isotropic_pair_matches_raju_crews_and_aminpour` |
| (R14.8), cooled | the finite elements of {cite:t}`obrien1985` | `test_cooled_laminate_matches_obrien` |
| (R14.8) against (R14.6) | total, all load types | `test_modes_sum_to_the_energy_of_laminate_theory` |
| (R14.6) | the axial stiffness lost, from ABD matrices | `test_classical_total_is_the_axial_stiffness_lost` |
| (R14.4) at a finite length | the derivative of the energy released by the whole delamination | `test_finite_length_is_the_derivative_of_the_energy` |
| (R14.4), long | the limit of a finite length | `test_long_delamination_is_the_limit` |
| Modes | pure opening at a plane of symmetry; tearing of an angle-ply | `test_mid_plane_of_a_symmetric_laminate_opens`, `test_angle_ply_tears` |
| Edge axes, offset, load | invariance and scaling | `test_edge_angle_and_reference_surface_do_not_matter`, `test_modes_scale_with_the_square_of_the_load` |
| No mismatch | one ply angle | `test_one_material_direction_releases_nothing` |
| (R14.8) | refinement | `test_modes_converge` |
| (R14.9) to (R14.11) | hand evaluation | `test_benzeggagh_kenane`, `test_index_uses_the_shear_of_both_modes` |

## 8. References

Cited above: {cite:t}`rybicki1977` for the closure integral; {cite:t}`raju1987` for the
dependence on the closure length and the values that check it; {cite:t}`benzeggagh1996` for
the toughness law; {cite:t}`obrien1981` and {cite:t}`obrien1985` for the edge-delamination test; {cite:t}`camanho2002` for mode III in it. Full entries are in the
[bibliography](R0_notation.md#bibliography).
