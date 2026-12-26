# R11 · The theory hierarchy and the section interface

## 1. Problem

The package has four through-thickness theories: classical laminated plate theory
(R3), first-order shear deformation (R4), refined zig-zag (R5) and layerwise (R6).
A shell element should be able to use any of them without knowing which one it has.
This document shows that the four are one hierarchy, each containing the one below
it, states what each adds and what it costs in degrees of freedom, and defines the
interface, {py:class}`~laminate_constitutive_model.SectionModel`, through which an
element uses them. Element topology (quadrilaterals, triangles) and the element
formulation belong to the shell element, not to this package.

## 2. Definitions and assumptions

1. **Common field.** Every theory writes the displacement in the form (R4.1),
   $\mathbf{u}(z) = \mathbf{u}_0 + z\boldsymbol\beta + \sum_{j=1}^{m}\mathbf{H}_j(z)\,\mathbf{a}_j$,
   $w = w_0$, with $m \ge 0$ enrichment functions $\mathbf{H}_j$.
2. **Kinematic freedom.** Theory T2 *contains* theory T1 when every displacement
   field that T1 can represent, T2 can also represent. The hierarchy orders the
   theories by this relation.
3. **Rank.** An integer sort key that follows containment. The built-in ranks are
   10, 20, 40 and 50, spaced so that another theory can be placed between two.
4. **Degrees of freedom per node.** A shell node carries 6 fields: $u_0$, $v_0$,
   $w_0$, $\beta_x$, $\beta_y$ and a drilling rotation. A theory with $m$ enrichment
   functions adds the $2m$ amplitudes $\mathbf{a}_j$, so it has $6 + 2m$.
5. **Assumptions.** A1 ($w$ constant through the thickness, plane stress in each
   ply) and A2 (linear elastic, perfectly bonded plies) of R4 hold for every theory
   here.

## 3. Derivation

### 3.1 Each theory as a case of the common field

| Theory | $\boldsymbol\beta$ | $m$ | $\mathbf{H}_j(z)$ | Source |
|---|---|---|---|---|
| CLPT (Kirchhoff–Love) | $-\nabla w_0$ | 0 | none | (R3.2) |
| FSDT (Mindlin–Reissner) | independent | 0 | none | (R4.1) with $m = 0$ |
| RZT | independent | 1 | the zig-zag function $\phi(z)$, piecewise linear, zero on both faces | R5 |
| Layerwise | independent | $L - 1$ | a hat function at each internal interface of the $L$ layers | (R6.11) |

### 3.2 Containment

*CLPT in FSDT.* CLPT is FSDT with the constraint $\boldsymbol\beta = -\nabla w_0$,
that is, with zero transverse shear strain. Removing the constraint can only add
fields.

*FSDT in RZT.* Setting the zig-zag amplitude to zero in RZT leaves the FSDT field.

*RZT in layerwise.* On the ply interfaces $z_0 < z_1 < \cdots < z_L$, the zig-zag
function is linear between interfaces and zero at $z_0$ and $z_L$ (R5). The layerwise
hat function $\mathbf{N}_I(z)$ is linear between interfaces, equal to the identity at
$z_I$ and zero at every other interface (R6). A function with these properties is
fixed by its interface values, so

\begin{equation*}
\phi(z) = \sum_{I=1}^{L-1}\mathbf{N}_I(z)\,\phi(z_I),
\tag{R11.1}
\end{equation*}

and the zig-zag field $\phi(z)\boldsymbol\psi$ is the layerwise field with interface
amplitudes $\mathbf{a}_I = \phi(z_I)\boldsymbol\psi$. With sub-layers the layerwise
nodes include the ply interfaces, so (R11.1) still holds.

The ranks of Section 2 follow this chain: CLPT (10) ⊂ FSDT (20) ⊂ RZT (40) ⊂
layerwise (50).

### 3.3 The hierarchy

| Rank | Theory | In-plane displacement | $w$ | Transverse shear strain | Fields per node | Adds to the one below |
|---|---|---|---|---|---|---|
| 10 | CLPT | linear in $z$, $\boldsymbol\beta = -\nabla w_0$ | constant | zero (penalty) | 6 | the base: membrane and bending |
| 20 | FSDT | linear in $z$, $\boldsymbol\beta$ free | constant | constant, scaled by $k$ | 6 | transverse shear deformation |
| 40 | RZT | linear plus one ply-wise zig-zag | constant | piecewise constant per ply | 8 (6 if condensed or uniform shear stiffness) | a zig-zag that makes the shear stress continuous, with no $k$ |
| 50 | Layerwise | piecewise linear, free at each interface | constant | piecewise constant, free per layer | $6 + 2(L - 1)$ (6 if condensed) | independent interface displacements |

Rank 30 is free for an equivalent-single-layer theory with a higher-order
in-plane displacement, such as Reddy's third-order theory {cite:p}`reddy2004`. It
would contain FSDT but not RZT: a smooth cubic cannot follow the slope changes of
$\phi(z)$ at the interfaces. The package does not implement one, by decision
[0004](../decisions/0004-no-third-order-theory.md).

### 3.4 Condensed sections

Every theory also gives a 6-field section (ABD and $\mathbf{A}_s$, as in (R4.7) and
(R4.10)). For CLPT and FSDT it is the theory itself. For RZT and layerwise it ties or
condenses the extra fields (R5, R6), so the same 6-field element can use the shear
stiffness of a richer theory without carrying its fields.

## 4. Algorithm

The contract between a theory and a shell element:

1. **Choose.** The element takes a {py:class}`~laminate_constitutive_model.SectionModel`,
   or a name and options for {py:func}`~laminate_constitutive_model.create_section_model`.
2. **Size.** {py:meth}`~laminate_constitutive_model.SectionModel.dofs_per_node` gives
   $6 + 2m$ for the laminate.
3. **Integrate.** With 6 fields per node, the element uses
   {py:meth}`~laminate_constitutive_model.SectionModel.section_stiffness` (ABD and
   $\mathbf{A}_s$). With more, it uses
   {py:meth}`~laminate_constitutive_model.SectionModel.generalized_section`, whose
   $\mathbf{C}_{ee}$ and $\mathbf{C}_{ss}$ act on the strain measures of (R4.3) and
   (R4.4), and whose `basis` gives $\mathbf{H}_j(z)$ for recovery.
4. **Share.** Two elements may share enriched fields at a node only when their
   `basis.signature` values are equal, since the signature fixes what the amplitudes
   mean.
5. **Recover.** In-plane ply stresses come from
   {py:func}`~laminate_constitutive_model.ply_stress_strain` (R8), given the section
   and its $\nabla\mathbf{a}_j$ when it has enriched fields (R8.4); transverse shear
   stress from the theory's `transverse_shear_stress`.

No step names a theory, so an element written to this contract takes a new theory
without change.

## 5. Implementation

| Result | Implemented in |
|---|---|
| Section 3.3 (per theory) | the `kinematics` attribute, a {py:class}`~laminate_constitutive_model.TheoryKinematics`, of {py:class}`~laminate_constitutive_model.CLPTModel`, {py:class}`~laminate_constitutive_model.FSDTModel`, {py:class}`~laminate_constitutive_model.RefinedZigZagModel` and {py:class}`~laminate_constitutive_model.LayerwiseModel` |
| Section 3.3 (order) | {py:func}`~laminate_constitutive_model.available_section_models` |
| Item 4 of Section 2 | {py:meth}`SectionModel.dofs_per_node <laminate_constitutive_model.SectionModel.dofs_per_node>` |
| Section 4 | {py:class}`~laminate_constitutive_model.SectionModel`, {py:func}`~laminate_constitutive_model.create_section_model`, {py:func}`~laminate_constitutive_model.register_section_model` |

A new theory subclasses `SectionModel` (or `KinematicModel`, which adds shear
recovery), sets `name` and `kinematics`, implements `abd_matrix`,
`transverse_shear_matrix` and, if it has extra fields, `enrichment`, and registers
itself with `register_section_model`.

## 6. Limits

1. **No thickness stretch.** $w$ is constant in every theory here, so none models
   $\varepsilon_{33}$ or the transverse normal stress directly.
2. **Piecewise-linear enrichment.**
   {py:class}`~laminate_constitutive_model.ThroughThicknessBasis` tabulates
   $\mathbf{H}_j$ as piecewise linear. A theory with a smooth higher-order
   function, such as a cubic, would need the basis extended or the function
   tabulated on sub-layers.
3. **Containment is of fields, not of accuracy.** A richer theory can represent
   more, but its condensed 6-field section is not always closer to the exact
   solution than a poorer theory's; the V manual measures that.

## 7. Verification

These results are checked by `tests/test_theories.py`.

| Result | Check | Test |
|---|---|---|
| Section 3.3 (order) | the built-in names are listed by rank, and the ranks are distinct and increasing | `test_built_in_theories_are_listed_in_hierarchy_order` |
| Section 3.3 (fields per node) | the count for each theory and option on a four-ply laminate | `test_dofs_per_node`, `test_rzt_of_a_homogeneous_laminate_has_six_dofs` |
| (R11.1) | the RZT enrichment is rebuilt exactly from the layerwise hat functions | `test_layerwise_spans_the_zigzag_field` |
| Section 3.2 | with no zig-zag, RZT's section equals FSDT's with $k = 1$ | `test_rzt_and_fsdt_agree_when_there_is_no_zigzag` |
| Section 4 | every theory answers the same calls, with consistent shapes and field counts | `test_section_interface_is_the_same_for_every_theory` |
| Section 4 | registration, ordering, options and errors of the registry | `test_create_passes_options_and_ignores_case`, `test_registered_theory_takes_its_place_by_rank` and three more |

## 8. References

Cited above: {cite:t}`reddy2004` for the higher-order and layerwise theories. The
theories themselves are referenced in R3 to R6. Full entries are in the
[bibliography](R0_notation.md#bibliography).
