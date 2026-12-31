# R17 · Stresses at a square ply drop

## 1. Problem

Where plies stop, the load they carried passes to the plies that continue. It does so over about one laminate
thickness, by interlaminar shear and peel that classical theory does not contain and that are singular
at the end of the ply.

Given a laminate, the plies that stop, and the strain of the thick laminate at the drop, this
document derives the stresses on both sides, and the energy release rate of a delamination that has
run from the drop.

## 2. Definitions and assumptions

1. The front of the drop is the line $n = 0$. The axes are those of R13: $t$ along the front, $n$ into the thick
   laminate, $z$ up. The thick laminate A fills $n > 0$ and the thin one B fills $n < 0$. Both use the
   same reference surface.
2. **Assumption P1.** Plies stop square. Their end faces are free, or are bonded to a filler of the same
   thickness that continues for more than its boundary layer.
3. **Assumption P2.** The front is straight, nothing changes along $t$ but what the curvature and the twist
   prescribe, and both laminates continue for more than their boundary layers (R13.6).
4. **Assumption P3.** The transverse shear force $Q_n$ is left out.
5. Subscripts $f$ (find) and $k$ (keep) are those of (R13.1): $f = \{N_n, N_{tn}, M_n\}$ and the strains that go with them.

## 3. Derivation

### 3.1 The two classical states

Displacements are continuous along the front, so $\varepsilon_t$, $\kappa_t$ and $\kappa_{tn}$ are the same in A and B.
Equilibrium makes $N_n$, $N_{tn}$ and $M_n$ the same. With $\boldsymbol R^A$ those three of the given strain
of A, the other strains of B follow from its own stiffness and free resultants:

\begin{equation*}
\boldsymbol K^B_{ff}\,\boldsymbol e^B_f = \boldsymbol R^A + \boldsymbol R^{\mathrm{free},B}_f - \boldsymbol K^B_{fk}\,\boldsymbol e_k .
\tag{R17.1}
\end{equation*}

For $\boldsymbol R^A = \boldsymbol 0$ this is the free edge, (R13.1).

The classical state has $\sigma_z = 0$, so each side also changes in thickness, by

\begin{equation*}
w(z) = \int \Big[\varepsilon_z^{\mathrm{free}} - \frac{\boldsymbol C_{zp}}{C_{zz}}\big(\boldsymbol\varepsilon_p - \boldsymbol\varepsilon_p^{\mathrm{free}}\big)\Big]\mathrm{d}z ,
\tag{R17.2}
\end{equation*}

with $p$ the in-plane components. The two sides differ in it. An eigenstrain with transverse shear components also moves
the layers sideways, by $u_t = \int\gamma_{tz}^{\mathrm{free}}\,\mathrm{d}z$ and
$u_n = \int\gamma_{nz}^{\mathrm{free}}\,\mathrm{d}z$. These enter (R17.3) beside $w$; they matter only next to a filler.

### 3.2 The joint

Each side adds its solutions that decay away from the front: (R13.5) in A, and their
half-turn images (R14.3) in B. At $n = 0$, with $\boldsymbol u$ and $\boldsymbol F$ the nodal displacements and forces,

- on the nodes of the plies that continue, or of all plies with a filler,
  $\boldsymbol u^A = \boldsymbol u^B$, up to the four rigid motions of B;
- on every node, $\boldsymbol F^A = \boldsymbol F^B$, with $\boldsymbol F^B = \boldsymbol 0$ where B has no ply.

With $\boldsymbol L$ the nodal forces of the classical stress (R13.7), $\boldsymbol P$ the selection of the
continuing nodes and $\boldsymbol r$ the rigid motions:

\begin{equation*}
\begin{bmatrix}
\boldsymbol P\boldsymbol U^A & -\boldsymbol U^B & -\boldsymbol r \\
\boldsymbol F^A & -\boldsymbol P^{\mathsf T}\boldsymbol F^B & \boldsymbol 0
\end{bmatrix}
\begin{Bmatrix}\boldsymbol a \\ \boldsymbol b \\ \boldsymbol c\end{Bmatrix}
=
\begin{Bmatrix}\boldsymbol w^B - \boldsymbol P\boldsymbol w^A \\ \boldsymbol P^{\mathsf T}\boldsymbol L^B - \boldsymbol L^A\end{Bmatrix} .
\tag{R17.3}
\end{equation*}

There are four more equations than unknowns. They are the four resultants of the forces, which (R17.1) already
satisfies, so the system has an exact solution.

### 3.3 Stresses and averages

On each side the stresses are those of R13 with its own amplitudes, and the traction on an interface is (R13.8). The average
over a distance needs the force that the discrete field passes at the front itself (R13.9). Here
the thin side carries part of it. For the interface above ply $j$ it is

\begin{equation*}
\boldsymbol f_j = \boldsymbol F^A_{j,\mathrm{top}} - \boldsymbol F^B_{j,\mathrm{top}} ,
\tag{R17.4}
\end{equation*}

the forces on its node from the elements of ply $j$ on either side. An interface that exists on one side only
gets all of it. One that exists on both divides it, component by component, in proportion to the
stiffness of its softer ply on each side. The division is a choice, because the force belongs to the front. It vanishes with refinement,
and with this choice the averages beside a resin filler converge about seven times faster than with equal halves.

### 3.4 A long delamination from the drop

The end of a dropped ply peels off first. A delamination that has run far into the thick laminate leaves a
front like that of R14, with one difference: the plies that continue carry all of $\boldsymbol R^A$, and those
that have come off carry nothing but what $\boldsymbol e_k$ and the free strains give them. For part $i$

\begin{equation*}
\boldsymbol K^i_{ff}\,\boldsymbol e^i_f = \boldsymbol R^i + \boldsymbol R^{\mathrm{free},i}_f - \boldsymbol K^i_{fk}\,\boldsymbol e_k ,
\qquad \boldsymbol R^i = \boldsymbol R^A \text{ or } \boldsymbol 0 .
\tag{R17.5}
\end{equation*}

At fixed resultants and fixed $\boldsymbol e_k$ the total is the difference of the potentials of (R14.7), each with the
work of $\boldsymbol R^i$ taken off:

\begin{equation*}
G = \Pi^A - \sum_i \Pi^i,\qquad
\Pi^i = \tfrac12\boldsymbol e^{i\mathsf T}\boldsymbol K^i\boldsymbol e^i - \boldsymbol e^{i\mathsf T}\boldsymbol R^{\mathrm{free},i} - \boldsymbol e^{i\mathsf T}_f\boldsymbol R^i .
\tag{R17.6}
\end{equation*}

The modes follow from (R14.8).

## 4. Algorithm

1. Solve the decaying solutions of both laminates (R13), and factorise (R17.3), once.
2. For each load evaluate (R17.1), (R17.2) and the right side of (R17.3), and solve it.
3. Stop if (R17.3) is not met to $10^{-6}$ of its size.
4. Evaluate stresses, averages (R17.4) and onset on each side as in R13.

## 5. Implementation

| Result | Implemented in |
|---|---|
| (R17.1) to (R17.3) | {py:meth}`PlyDrop.solve <laminate_constitutive_model.PlyDrop.solve>` |
| (R17.4), stresses and onset | {py:attr}`PlyDropField.thick <laminate_constitutive_model.PlyDropField.thick>`, {py:attr}`PlyDropField.thin <laminate_constitutive_model.PlyDropField.thin>` |
| (R17.5), (R17.6) | {py:meth}`PlyDropField.long_delamination <laminate_constitutive_model.PlyDropField.long_delamination>` |

## 6. Limits

1. **Shape.** A chamfered or tapered end has lower stresses than a square one. Tapers, and a resin pocket shorter than its
   boundary layer, need solid finite elements.
2. **Spacing.** Two drops closer than the sum of their boundary layers interact.
3. **Transverse shear.** The stresses that $Q_n$ causes are not included. Where it matters, add those of R8 away from the
   drop.
4. **Averages only.** The stress is singular at the end of the ply, more strongly than at a free edge: for one isotropic
   material it goes with $r^{-0.46}$ {cite:p}`williams1952`. At the default 4 elements per ply
   the average over 1 ply is within 1.3 % of the largest traction, over a quarter of a ply within 4 %, and over a tenth
   within 13 % ([45/−45/30/−60], against 16 elements per ply). Use 8 below a quarter of a ply.
5. **Delamination.** The energy release rate is that of a long delamination between the plies that stop and those that
   continue. A short one, one that runs into the thin laminate, and a drop with a filler are not covered.

## 7. Verification

The measured errors are in [V13](../v/V13_ply_drop.md); the tests are in `tests/test_ply_drop.py`.

| Result | Check | Test |
|---|---|---|
| (R17.1) to (R17.3) | an independent section mesh, four loads, with and without a filler | `test_matches_a_section_mesh` |
| (R17.1) | resultants and strains of each side | `test_far_from_the_drop_each_side_is_classical` |
| (R17.2) | a filler equal to the ply; a ply-by-ply state | `test_filler_of_the_same_ply_changes_nothing`, `test_profile_state_equals_the_linear_one` |
| (R17.2), transverse shear | an independent section mesh | `test_transverse_shear_eigenstrain_matches_a_section_mesh` |
| (R17.3) | the singularity of a 270° corner; the mirror image | `test_corner_has_the_singularity_of_williams`, `test_mirror_image` |
| (R17.4) | the load each interface passes; refinement | `test_interface_carries_the_load_of_the_dropped_ply`, `test_both_sides_balance_the_plies_below_an_interface`, `test_averages_converge` |
| (R17.5), (R17.6) | a published solution for a cracked layer; plies dropped on both faces | `test_long_delamination_is_hutchinson_and_suo`, `test_drop_on_both_faces` |

## 8. References

Cited above: {cite:t}`williams1952` for the corner; {cite:t}`hutchinson1992` for the cracked layer in V13. Full entries are in
the [bibliography](R0_notation.md#bibliography).
