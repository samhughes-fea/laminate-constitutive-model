# 18 · Cohesive law of a ply interface

A cohesive law gives the traction between two plies as they open and slide apart. It joins the
strength of the interface, which says when it starts to fail, to its toughness, which says how
much energy it takes to separate. This example follows one material point, with no mesh.

![Traction against separation at five mode ratios, the energy they enclose, and sliding after damage in opening](figures/cohesive_law.png)

## The model

| Item | Value |
|---|---|
| Toughness | $G_{\mathrm{I}c}$ = 212.5 J/m², $G_{\mathrm{II}c}$ = 1150 J/m², $\eta$ = 1.12 |
| Strength | $Z_t$ = 45 MPa in opening, $S$ = 75 MPa in sliding |
| Normal stiffness | 10¹⁴ N/m³ |
| Source | Harper and Hallett (2015), Table 1 |

```bash
python examples/18_cohesive_law/cohesive_law.py
```

## Walkthrough

Every constant is stated; the law has no defaults:

```python
law = CohesiveLaw(InterlaminarToughness(G_Ic=212.5, G_IIc=1150.0, eta=1.12), Zt=45e6, S=75e6, stiffness=1e14)
onset, failure = law.separations(0.5)        # where softening starts and ends, half shear
```

The law remembers nothing. Store the damage it returns and pass it to the next step:

```python
damage = 0.0
for separation in path:                      # [slide, slide, open], in metres
    response = law.evaluate(separation, damage)
    damage = response.damage
```

`response.tangent` is the stiffness an implicit solver needs at that step.

## Reading the figure

- **Traction (left).** $B$ is the share of the energy that is shear. The peak rises from 45 MPa in
  pure opening to 75 MPa in pure sliding.
- **Energy (centre).** The area under each curve is the toughness at its mode ratio.
- **History (right).** Opening to 4.72 µm, half-way to failure, leaves a damage of 0.95 and
  23.6 MPa. Closing returns to zero along a straight line, and under compression the faces press on
  each other with the full stiffness. Sliding then peaks at 39 MPa in place of 75 and takes
  604 J/m² in place of 1150.

A damage of 0.95 sounds close to failure, but it measures lost stiffness, not energy: half of the
toughness is still left.

**Reference check.** The energy enclosed at 21 mode ratios matches the Benzeggagh–Kenane toughness
([R18](../../docs/r/R18_cohesive_law.md)) to round-off.
