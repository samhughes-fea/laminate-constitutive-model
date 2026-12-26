# V8 · Stresses at a straight free edge

## Scope

Checks the interlaminar stresses next to a free edge, their averages and the limits they
must meet, as derived in [R13](../r/R13_free_edge.md).

## Method

- **Material.** The carbon/epoxy of the free-edge literature: $E_1 = 137.9$ GPa,
  $E_2 = E_3 = 14.48$ GPa, $G = 5.86$ GPa and $\nu = 0.21$ in all three planes
  ($20$, $2.1$ and $0.85 \times 10^6$ psi). Plies are 1 mm thick.
- **Section mesh.** A [45/−45]s strip, 16 plies wide and 4 thick, solved by an
  independent two-dimensional finite-element model of its cross-section with quadratic
  elements graded to the free edge (7501 nodes). It is loaded in
  tension, bending and torsion, and cooled by 100 K. The edge solution is given the strain
  or curvature of that model, not of classical theory: the edges of so narrow a strip carry
  less, so its strain is 2 % larger in tension and its free contraction 28 % larger on
  cooling. The tractions are compared at 0.1 and 1 ply from the edge, on the upper ±45
  interface, relative to the largest traction at that point.
- **Published values.** {cite:t}`raju1980` fit $\tau_{xz} = A\,r^{-\alpha}$ to a
  finite-element solution of the [45/−45]s laminate at $\varepsilon_x = 0.001$, with
  $A = 7.95$ MPa and $\alpha = 0.170$ for $r$ between 0.0015 and 0.01 plies from the edge.
- **Equilibrium and limits.** The traction on an interface, integrated from the edge, must
  equal the force that classical theory puts in the plies below. Far from the edge the
  stress must be that of `ply_stress_strain`.

## Results

```{include} measured/V8.md
```

## Reading the results

- **Against the section mesh** the two methods share no code and no mesh. The larger
  difference in bending and torsion comes with the strip's width: a uniform twist and
  curvature are not quite what a strip only 4 thicknesses wide takes up.
- **Against the published fit** the difference is about 1 %. The authors call their exponent
  approximate.
- **Equilibrium** holds to rounding because (R13.9) includes the corner force. Without it
  the average would converge slowly.

## Limits

The published value covers in-plane tension of one laminate. The other loads rest on the
section mesh. No measured delamination load is compared yet: this needs an averaging
distance fitted to the same material.

## References

Full entries are in the [bibliography](../r/R0_notation.md#bibliography).
