# V10 · Energy release rate of an edge delamination

## Scope

Checks the energy release rate of a delamination at a straight free edge, its split into
modes and its value at a finite length, as derived in [R14](../r/R14_edge_delamination.md).

## Method

- **Published mode splits.** {cite:t}`raju1987` solved a [0/±35/90]s carbon/epoxy laminate in
  tension, delaminated 20 plies deep at both −35/90 interfaces, with quadratic finite
  elements and the crack-closure technique (their Table 1), and an eight-ply laminate of two
  isotropic materials (Tables 2 and 3). One pair of isotropic materials was chosen so that the
  stress does not oscillate at the front; the other was not. The closure length is the
  size of their element at the front. The comparison is with their non-singular elements, and in percentage points of $G$.
- **A cooled laminate.** {cite:t}`obrien1985` tested [±35/0/90]s T300/5208 and gives $G$ at the mean
  onset strain, 0.471 % for dry specimens, with and without the residual stress of cooling by
  156 K, and its mode I part from finite elements a quarter of a ply long at the front.
  $\nu_{23}$ and $G_{23}$ are not printed; 0.292 and 5.73 GPa, the in-plane values, are assumed.
- **Published totals count one front per edge.** Both papers delaminate two interfaces and give twice
  the energy release rate of each. {cite:t}`obrien1981` says why: the delaminations he saw
  moved between the two interfaces and never covered both, so he counts one
  delaminated area at each edge and doubles the finite-element values to match. `EnergyReleaseRate`
  counts each front by itself, and the axial stiffness lost confirms its values; the tables compare twice its total.
- **Laminate theory.** The modes must sum to the energy that classical theory says a long
  delamination releases (R14.6).
- **Finite length.** The energy released by a delamination of length $s$ that appears at once
  is half the work of its opening against the stress it removes, which R13 gives. The
  derivative of that energy with $s$ must be $G$ at the front.

## Results

```{include} measured/V10.md
```

## Reading the results

- **Isotropic pairs.** The split agrees to 0.2 points at every closure length, including the
  drift of the second pair.
- **Carbon/epoxy laminate.** The difference is below 1 point, and our $G_\mathrm{I}$ is
  the lower at each closure length. Our split is converged there to about 0.2 points, so most
  of the difference is likely their mesh, with one or two elements in each closure length.
- **Cooled laminate.** Without cooling the mode I share agrees to 0.4 points and the total to
  1.8 %; with it, 2 points and 5.6 %. The published ply thickness has two digits and the moduli
  three, which accounts for the first; the rest is not explained.
- **Total.** It agrees with laminate theory to rounding, on any mesh and at any closure length,
  because (R14.8) includes the nodal force at the front.

## Limits

The published splits are for tension of symmetric laminates. Bending, twist and cooling are checked
through the total only. The measured onset strains enter only as loads; no measured delamination load is predicted yet. The toughness law is
checked by hand evaluation; how well it fits a material is for the tests that give its constants.

## References

Full entries are in the [bibliography](../r/R0_notation.md#bibliography).
