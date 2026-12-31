# R13 · Interlaminar stresses at a straight free edge

## 1. Problem

Classical laminate theory (R3) gives each ply its own in-plane stress. On a free edge
the resultants of these stresses vanish, but the stress in each ply does not: a 0° ply
and a 90° ply under the same strain want to contract by different amounts, and each
puts a traction on the edge face that the other cancels. The true face carries no
traction at all, so next to the edge a three-dimensional stress field replaces the
classical one {cite:p}`pipes1970`. It holds the plies together by interlaminar stresses
$\sigma_z$, $\tau_{nz}$ and $\tau_{tz}$, which can start a delamination well below the
first-ply failure load.

Given a laminate, the direction of its edge and its strain near the edge, this document
derives that field, its average over a distance from the edge, and the check for
delamination onset.

## 2. Definitions and assumptions

1. **Edge axes.** $t$ runs along the edge at the angle $\alpha$ from the laminate's $x$
   axis, $n = z \times t$ points from the edge into the laminate, and $z$ is the
   laminate normal; $n = 0$ is the edge face. $\alpha = 0$ is the edge $y = 0$ of a
   laminate that fills $y > 0$. Vectors in edge axes are ordered
   $[tt, nn, zz, nz, tz, tn]$, the order of R1 with $t, n$ for $x, y$. A ply at angle
   $\theta$ has the angle $\theta - \alpha$ in edge axes.
2. **Assumption E1, a long straight edge.** Stresses and strains do not change along
   $t$. The strain $\varepsilon_t$, the curvature $\kappa_t$ and the twist
   $\kappa_{tn}$ are constant.
3. **Assumption E2, a wide laminate.** Nothing else (another edge, a hole, a ply drop, a
   load) lies within the boundary layer, whose length the solution gives (item 1 of
   Section 6). Far from the edge the stress is classical (R3, R8).
4. **Assumption E3.** Plies are linear elastic and perfectly bonded, and the faces
   $z = z_0$ and $z = z_N$ carry no load next to the edge.
5. **Hygrothermal state.** Any state of R7 that is uniform in the plane.

## 3. Derivation

### 3.1 The field far from the edge

Write the total field as the classical one plus a field that decays with $n$. A free
edge carries no resultants $N_n$, $N_{tn}$ and $M_n$, and under E1 and E2 they are
constant along $n$, so they vanish in the whole classical field. With the laminate's ABD
matrix (R3.8) and free resultants (R7.5) turned into edge axes, the three strains that
are not fixed by the length direction follow from

\begin{equation*}
\begin{aligned}
\begin{bmatrix}\mathbf{N}\\ \mathbf{M}\end{bmatrix} &=
\begin{bmatrix}\mathbf{A} & \mathbf{B}\\ \mathbf{B} & \mathbf{D}\end{bmatrix}
\begin{bmatrix}\boldsymbol\varepsilon^0\\ \boldsymbol\kappa\end{bmatrix} -
\begin{bmatrix}\mathbf{N}^{ht}\\ \mathbf{M}^{ht}\end{bmatrix}, \\
N_n &= N_{tn} = M_n = 0 \;\Rightarrow\; \varepsilon_n,\ \gamma_{tn},\ \kappa_n .
\end{aligned}
\tag{R13.1}
\end{equation*}

The classical stress of ply $k$ is then

\begin{equation*}
\boldsymbol\sigma^\infty_k(z) = \bar{\mathbf{Q}}_k\left(\boldsymbol\varepsilon^0 +
z\boldsymbol\kappa - \boldsymbol\varepsilon^{ht}_k(z)\right),\qquad
\sigma_z = \tau_{nz} = \tau_{tz} = 0 .
\tag{R13.2}
\end{equation*}

It satisfies three-dimensional equilibrium and continuity, so it is exact away from the
edge. The twisting moment $M_{tn}$ need not vanish: at a free edge under twist it is the
decaying field that turns it into a transverse shear force along the edge.

The strain at the edge of a shell model satisfies (R13.1) only approximately. Only its
$\varepsilon_t$, $\kappa_t$ and $\kappa_{tn}$ are used, and the resultants of the given
strain are reported so that the difference can be judged.

### 3.2 The decaying field

The decaying displacement $\mathbf{u}(n, z) = [u_t, u_n, u_z]$ does not depend on $t$, so
its strain is

\begin{equation*}
\boldsymbol\varepsilon = \mathbf{L}_n\,\frac{\partial\mathbf{u}}{\partial n} +
\mathbf{L}_z\,\frac{\partial\mathbf{u}}{\partial z},
\tag{R13.3}
\end{equation*}

where $\mathbf{L}_n$ puts $u_n, u_z, u_t$ into the rows $nn, nz, tn$ and $\mathbf{L}_z$
puts $u_z, u_n, u_t$ into $zz, nz, tz$. Through the thickness $\mathbf{u}$ is
interpolated by quadratic finite elements with nodal values $\mathbf{U}(n)$; along $n$
it stays exact. With $\mathbf{N}_n$ and $\mathbf{N}_z$ the element operators of
(R13.3), the principle of virtual work over a slice of the laminate gives

\begin{equation*}
\begin{gathered}
\mathbf{F} = \mathbf{K}_0\mathbf{U}' + \mathbf{K}_1\mathbf{U},\qquad
\mathbf{F}' = \mathbf{K}_1^\mathsf{T}\mathbf{U}' + \mathbf{K}_2\mathbf{U}, \\
\mathbf{K}_0 = \int\mathbf{N}_n^\mathsf{T}\bar{\mathbf{C}}\mathbf{N}_n\,\mathrm{d}z,\quad
\mathbf{K}_1 = \int\mathbf{N}_n^\mathsf{T}\bar{\mathbf{C}}\mathbf{N}_z\,\mathrm{d}z,\quad
\mathbf{K}_2 = \int\mathbf{N}_z^\mathsf{T}\bar{\mathbf{C}}\mathbf{N}_z\,\mathrm{d}z,
\end{gathered}
\tag{R13.4}
\end{equation*}

where a prime is $\mathrm{d}/\mathrm{d}n$ and $\mathbf{F}$ holds the nodal forces on a
face $n = $ constant. Solutions $\mathbf{U}\,e^{\lambda n}$ follow from one eigenproblem:

\begin{equation*}
\lambda\begin{bmatrix}\mathbf{U}\\ \mathbf{F}\end{bmatrix} =
\begin{bmatrix}
-\mathbf{K}_0^{-1}\mathbf{K}_1 & \mathbf{K}_0^{-1}\\
\mathbf{K}_2 - \mathbf{K}_1^\mathsf{T}\mathbf{K}_0^{-1}\mathbf{K}_1 &
\mathbf{K}_1^\mathsf{T}\mathbf{K}_0^{-1}
\end{bmatrix}
\begin{bmatrix}\mathbf{U}\\ \mathbf{F}\end{bmatrix}.
\tag{R13.5}
\end{equation*}

The eigenvalues come in pairs $\pm\lambda$. Eight are zero: the three translations, the
rotation about $t$, and the four states with a constant $N_n$, $N_{tn}$, $M_n$ or
transverse shear force $Q_n$. These belong to the far field and are left out. Of the rest, the half
with $\operatorname{Re}\lambda < 0$ decays away from the edge. The boundary layer has the
length

\begin{equation*}
\ell = \frac{1}{\min_j |\operatorname{Re}\lambda_j|} .
\tag{R13.6}
\end{equation*}

### 3.3 The condition at the edge

The amplitudes $a_j$ make the decaying forces cancel the classical tractions on the edge
face, $[\tau_{tn}^\infty, \sigma_n^\infty, 0]$, as consistent nodal forces:

\begin{equation*}
\sum_j a_j\,\mathbf{F}_j = -\mathbf{f}^\infty,\qquad
\mathbf{f}^\infty = \int \boldsymbol\Phi^\mathsf{T}(z)
\begin{bmatrix}\tau_{tn}^\infty\\ \sigma_n^\infty\\ 0\end{bmatrix}\mathrm{d}z,
\tag{R13.7}
\end{equation*}

with $\boldsymbol\Phi$ the shape functions. There are four more equations than
amplitudes. Every decaying $\mathbf{F}_j$ has zero $N_n$, $N_{tn}$, $M_n$ and $Q_n$, and so has
$\mathbf{f}^\infty$ by (R13.1), so the system is consistent and least squares solves it
exactly.

### 3.4 The stress at an interface

A displacement-based $\sigma_z$ is discontinuous between elements. The traction that
holds the plies below an interface in equilibrium is not. Take (R13.4) for those plies
alone, marked $b$, and read its rows at the interface node:

\begin{equation*}
\mathbf{q}(n) = \left[\mathbf{K}_2^b\mathbf{U} +
\left(\mathbf{K}_1^{b\mathsf{T}} - \mathbf{K}_1^b\right)\mathbf{U}' -
\mathbf{K}_0^b\mathbf{U}''\right]_{\text{interface}} =
\begin{bmatrix}\tau_{tz}\\ \tau_{nz}\\ \sigma_z\end{bmatrix}.
\tag{R13.8}
\end{equation*}

It is one value for both plies. The in-plane stresses of each ply come from (R13.3).

Averages over a distance $d$ from the edge need care. The equations (R13.7) hold for the
whole laminate, not for the plies below the interface: these keep a nodal force

$$
\mathbf{c} = \left[\mathbf{f}^{\infty,b} + \sum_j a_j\left(\lambda_j\mathbf{K}_0^b +
\mathbf{K}_1^b\right)\mathbf{U}_j\right]_{\text{interface}}
$$

at the corner itself, which stands for the part of the singular traction the mesh cannot
resolve. The balance of the plies below, from the edge to $d$, includes it:

\begin{equation*}
\bar{\mathbf{q}}(d) = \frac{1}{d}\left(\int_0^d\mathbf{q}\,\mathrm{d}n -
\mathbf{c}\right),\qquad
\frac{1}{d}\int_0^d e^{\lambda n}\,\mathrm{d}n = \frac{e^{\lambda d} - 1}{\lambda d}.
\tag{R13.9}
\end{equation*}

With $d \to \infty$ the average times $d$ is the resultant of $\boldsymbol\sigma^\infty$
over the plies below, to rounding, whatever the mesh.

### 3.5 Delamination onset

Where an interface between unlike plies meets the edge, the elastic stress is singular;
{cite:t}`raju1980` found it to grow as about $r^{-0.17}$ for carbon/epoxy. A stress at the
edge is therefore a property of the mesh. Following {cite:t}`brewer1988`, the check uses
the stress averaged over a distance $d$:

\begin{equation*}
I = \left(\frac{\langle\bar\sigma_z\rangle_+}{Z_t}\right)^2 +
\left(\frac{\bar\tau_{13}}{S_{13}}\right)^2 +
\left(\frac{\bar\tau_{23}}{S_{23}}\right)^2,\qquad \text{onset at } I = 1 ,
\tag{R13.10}
\end{equation*}

evaluated for the ply on each side in its own material axes (R9). The distance $d$ is
fitted to measured onset loads for a material system, together with the strengths. It is
often of the order of a ply thickness, but it is not a universal constant and the code has
no default for it.

## 4. Algorithm

1. Turn every ply stiffness into edge axes (R1.14). Scale lengths by the laminate
   thickness and stiffnesses by the largest entry.
2. Divide each ply into elements that shrink towards its faces, each 0.35 of its
   neighbour, and assemble (R13.4) with four Gauss points per element.
3. Solve (R13.5), drop the eight eigenvalues of smallest modulus and keep those with
   $\operatorname{Re}\lambda < 0$. Stop if the eight are not clearly smaller than the
   rest, or if the count is wrong.
4. For each load case, solve (R13.1), form $\mathbf{f}^\infty$ from (R13.2), and solve
   (R13.7).
5. Evaluate (R13.8), or its average (R13.9), at every interface; add the classical stress
   to the in-plane components.

Steps 1 to 3 are done once for a laminate and an edge direction.

## 5. Implementation

| Result | Implemented in |
|---|---|
| (R13.3) to (R13.6) | {py:class}`~laminate_constitutive_model.FreeEdge`, {py:attr}`FreeEdge.decay_length <laminate_constitutive_model.FreeEdge.decay_length>` |
| (R13.1), (R13.2), (R13.7) | {py:meth}`FreeEdge.solve <laminate_constitutive_model.FreeEdge.solve>` |
| (R13.3) | {py:meth}`FreeEdgeField.stress <laminate_constitutive_model.FreeEdgeField.stress>` |
| (R13.8), (R13.9) | {py:meth}`FreeEdgeField.interface_stress <laminate_constitutive_model.FreeEdgeField.interface_stress>` |
| (R13.10) | {py:meth}`FreeEdgeField.delamination <laminate_constitutive_model.FreeEdgeField.delamination>` |

## 6. Limits

1. **Boundary layer.** The solution holds where E2 does. $\ell$ is about one laminate
   thickness for carbon/epoxy; a sandwich with a soft core has a longer one. A strip
   narrower than a few $\ell$ has edges that interact. The strain of a narrow strip also
   differs from classical theory, because its edges carry less: in the [45/−45]s strip of
   [V9](../v/V9_free_edge.md), 4 thicknesses wide, by 2 % in tension and 28 % on cooling.
   Give the solver the strip's own strain.
2. **Curved edges.** A hole or a curved edge can be treated point by point with the local
   strain while its radius is much larger than the laminate thickness. R16 does so for a circular hole.
3. **Close to the edge.** The stress at a point nearer than the smallest element, or an
   average over a small fraction of a ply, depends on `elements_per_ply`. Largest relative
   change of the averaged traction from the value at 12 elements per ply, over
   [45/−45]s, [0/90]s and [30/−60/90/0] in T300/5208:

   | Elements per ply | Average over 1 ply | over 1/4 ply | over 1/10 ply |
   |---|---|---|---|
   | 2 | 0.6 % | 11 % | 45 % |
   | 4 (default) | 0.04 % | 1.1 % | 7 % |
   | 6 | 0.01 % | 0.05 % | 0.7 % |
   | 8 | under 0.01 % | 0.01 % | 0.03 % |

   Inside a ply more elements do not help beyond 4: they gather at the faces, and the two middle ones always span
   a third of the ply each. At mid-ply the interlaminar components of a point stress stay 2 to 4 % of
   their largest value in the laminate off in [45/−45]s and [30/−60/90/0]. Splitting each ply into two
   of the same angle brings that under 1 %.
4. **Cost.** The eigenproblem grows as the cube of the number of elements: at the default
   mesh about 0.03 s for 4 plies, 0.1 s for 8, 0.5 s for 16 and 5 s for 50.
5. **Onset only.** Nothing is computed after a delamination starts
   ([decision 0003](../decisions/0003-no-progressive-damage.md)). The averaged stress
   alone does not capture every effect of ply thickness; an energy release rate is the
   usual complement.
6. **Not covered.** Corners, bevelled or stitched edges, load on the faces next to the
   edge, ply drops, and stresses that change along the edge.

## 7. Verification

The measured errors are in [V9](../v/V9_free_edge.md); the tests are in
`tests/test_free_edge.py`.

| Result | Check | Test |
|---|---|---|
| (R13.8), tension and cooling | a two-dimensional finite-element model of the cross-section | `test_tension_and_cooling_match_a_section_mesh` |
| (R13.8), bending and torsion | the same model | `test_bending_and_twist_match_a_section_mesh` |
| (R13.8) close to the edge | the power law of {cite:t}`raju1980` | `test_matches_raju_and_crews` |
| (R13.7) | no net force on the edge face | `test_edge_face_carries_no_force` |
| (R13.9) | equilibrium of the plies below each interface | `test_traction_balances_the_plies_below` |
| (R13.9) | refinement; Gauss quadrature along $n$ | `test_averages_converge`, `test_average_is_the_mean_along_the_ply` |
| (R13.1), (R13.2) | classical stress far from the edge | `test_far_from_the_edge_is_classical` |
| (R13.3) against (R13.8) | half a ply from the edge | `test_traction_agrees_with_the_displacement_field` |
| Edge axes, offset | rotation, opposite edges, moved reference surface | `test_edge_angle_is_a_rotation_of_the_laminate`, `test_opposite_edges_match`, `test_reference_surface_does_not_matter` |
| No mismatch, no field | one ply angle; an isotropic laminate, cooled | `test_one_material_direction_has_no_edge_field` |
| (R13.5) | faces 10 000 times stiffer than the core | `test_soft_core_sandwich` |
| (R13.10) | hand evaluation; proportional loading | `test_delamination_uses_the_averaged_stress`, `test_load_scales_the_strength_ratio` |

## 8. References

Cited above: {cite:t}`pipes1970` for the free-edge problem; {cite:t}`raju1980` for the
singularity and the values that check it; {cite:t}`brewer1988` for the averaged-stress
criterion. Full entries are in the [bibliography](R0_notation.md#bibliography).
