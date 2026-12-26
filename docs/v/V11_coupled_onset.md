# V11 · Onset of an edge delamination by strength and energy

## Scope

Checks the coupled criterion for the onset of a delamination at a free edge, as derived in
[R15](../r/R15_coupled_onset.md). The stress and the energy release rate it combines are checked in
[V9](V9_free_edge.md) and [V10](V10_edge_delamination.md).

## Method

- **Material.** The carbon/epoxy of V9, with interlaminar strengths of 40 MPa (tension and $\tau_{23}$)
  and 68 MPa ($\tau_{13}$), and toughnesses of 150 and 500 J/m² with $\eta = 1.5$, chosen as plausible and not measured.
- **Energy balance.** The energy a delamination releases is half the work of its opening against
  the stress it removes, computed from the sound edge and one solution at the final length. The mean of the energy release rate over the
  length must equal it.
- **Thin plies.** The load must go with $h^{-1/2}$.
- **Singularity.** {cite:t}`raju1980` found $\tau_{xz} \propto r^{-0.170}$ between 0.0015 and 0.01 plies
  from the edge of a [45/−45]s laminate. The energy release rate of delaminations of those lengths
  must then go with the power $1 - 2 \times 0.170$ of the length.

## Results

```{include} measured/V11.md
```

## Reading the results

- **Energy balance** compares two routes to the same energy. The difference is that of
  integrating over trial lengths a third apart.
- **Singularity.** The local exponent falls from 0.71 to 0.64 over the range, so the single published
  exponent is a fit to a slightly curved line, as its authors say of their stress.

## Limits

No measured onset load is compared. That needs strengths, toughnesses and onset loads at several ply thicknesses
for one material.

## References

Full entries are in the [bibliography](../r/R0_notation.md#bibliography).
