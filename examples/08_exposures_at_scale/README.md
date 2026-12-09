# 08 · Exposures at scale, and their gradients

The criterion objects of example 01 take one stress state per call. A shell or
section model has a stress state at every ply sample of every element, so the
package also has array functions. They evaluate every criterion on stresses of any
shape at once, and give the gradient of each exposure with respect to the stress.

![Puck exposure over the σ2–τ12 plane, and a finite-difference check of the gradients](figures/exposures_at_scale.png)

## The model

| Item | Value |
|---|---|
| Strengths | T300/5208 |
| Field | 200 × 200 grid of the σ2–τ12 plane, one call |
| Timing | 2000 random plane-stress states within ±1.2 times the strengths, 4 criteria |
| Gradient check | Central differences at σ = [200, 20, 0, 0, 0, 40] MPa, steps from 0.01 Pa to 100 MPa |

```bash
python examples/08_exposures_at_scale/exposures_at_scale.py
```

## Walkthrough

The exposure $f$ is the inverse of the load factor to failure: $f = 1$ is failure,
and $f$ scales linearly with a proportional load. `ply_exposures` takes stresses of
shape `(..., 6)` and returns every criterion's exposure with the same leading shape:

```python
out = ply_exposures(stress, strength)        # stress: (200, 200, 6)
out["puck"], out["puck_mode"]                # (200, 200) each
out["exposure"], out["margin"]               # the worst criterion, and 1/f - 1
```

`ply_exposure_gradients` adds $\partial f/\partial\sigma$ for maximum stress,
Tsai-Wu, Hashin and Puck. A section or shell model supplies
$\partial\sigma/\partial p$ for a design variable $p$ and forms
$\partial f/\partial p = \partial f/\partial\sigma \cdot \partial\sigma/\partial p$:

```python
g = ply_exposure_gradients(stress, strength, criteria=("tsai_wu", "puck"))
g["puck_gradient"]                           # (..., 6)
g["puck_mode_gap"]                           # how close the state is to a kink
```

## Reading the figure

- **The envelope as a field (left).** The $f = 1$ contour is Puck's envelope from
  example 01, but every point inside also has its exposure. That is what a contour
  plot over a structure shows.
- **The gradients are exact (right).** The finite-difference error falls as $h^2$
  from large steps until round-off takes over below about 100 Pa, reaching
  $10^{-11}$. That V shape is what an exact analytic gradient gives; a wrong one
  would level off at its own error.

**Where the gradient is not unique.** At a kink, the exposure has no single
gradient. That happens when two modes give the same $f$, or when Puck's fracture
plane at $+\theta$ and $-\theta$ tie, as it does under transverse compression with no
out-of-plane shear. There the function returns the gradient of one branch, and a
central difference averages the two. `*_mode_gap` measures how close a state is to
such a tie: the check state here has a gap of 0.62, while one at
σ = [600, −80, 0, 0, 0, 40] MPa has $5\times10^{-8}$, and its $\tau_{23}$ and
$\tau_{13}$ components differ from a central difference for that reason.

**Speed.** The script also prints the time per state: the array call evaluates
four criteria about 10× faster than a loop over the criterion objects (roughly 15
against 125 µs per state). The timing depends on the machine, so it is printed
rather than drawn, and the committed figure stays the same on every run.

**Reference check.** The array exposures equal $1/$`strength_ratio` from
`MaximumStressCriterion`, `TsaiWuCriterion`, `HashinCriterion("3d")` and
`PuckCriterion` for all 2000 states, to round-off.

The exposures and gradients are derived in [R9](../../docs/r/R9_failure.md) and
checked in [V5](../../docs/v/V5_exposures.md).
