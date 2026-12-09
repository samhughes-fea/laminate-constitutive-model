# 07 · Hot/wet knockdown

Composite properties fall as the temperature rises. The matrix-dominated ones
($E_2$, $G_{12}$, $Y_t$, $Y_c$, $S_{12}$) fall fastest. A part is designed at its worst
operating condition, so the cards must follow the temperature. This example builds a
temperature table for IM7/8552 and recomputes a laminate's first-ply failure load
across its operating range. It then adds the residual stress of the cool-down from
cure, and the swelling of absorbed moisture, which turn out to matter more.

![Matrix-dominated constants against temperature, and the first-ply failure load of a quasi-isotropic laminate under Nx](figures/hot_wet_knockdown.png)

## The model

| Item | Value |
|---|---|
| Material | IM7/8552 from `create_default_library()` at 20 °C, and two knocked-down cards at 80 and 120 °C |
| Knockdowns at 80 / 120 °C | $E_2$ 0.92 / 0.80, $G_{12}$ 0.88 / 0.70, $Y_t$ 0.93 / 0.85, $Y_c$ and $S_{12}$ 0.85 / 0.70, $X_c$ 0.93 / 0.85; illustrative, not allowables |
| Laminate | $[0/45/{-45}/90]_s$, 8 plies of 0.125 mm |
| Load | $N_x$ scaled to first-ply failure, Tsai-Wu |
| Residual stress | Stress-free at the 177 °C cure, so $\Delta T = T - 177$ °C; moisture 1 % by mass |

```bash
python examples/07_hot_wet_knockdown/hot_wet_knockdown.py
```

## Walkthrough

A `TemperatureDependentMaterial` holds cards keyed by temperature and interpolates
every elastic, strength and expansion constant linearly between them. Outside the
table it raises, unless you pass `extrapolate=True`, which holds the end card.
`laminate_at_temperature` swaps each ply whose material has a table for the card at
that temperature:

```python
table = TemperatureDependentMaterial({20.0: base, 80.0: card_80, 120.0: card_120})
table.at_temperature(100.0)                        # MaterialCard 'IM7/8552 [T=100]'
hot = laminate_at_temperature(lam, {"IM7/8552": table}, 100.0)
first_ply_failure(hot, N=[1e3, 0, 0], state=HygrothermalState(delta_temperature=100.0 - 177.0))
```

The analysis stays linear. The properties are taken at the operating temperature
and held fixed, and the residual stress comes from the hygrothermal state of
example 05.

## Reading the figure

| T [°C] | Properties only | + cure residual stress | + 1 % moisture |
|---|---|---|---|
| 20 | 394 | 128 | 292 |
| 80 | 385 | 225 | 384 |
| 120 | 381 | 293 | 442 |

First-ply failure Nx in N/mm. The 90° plies fail first in every case.

- **The knockdown alone costs little here (blue).** Under $N_x$ the 90° plies fail
  in transverse tension. Their $\sigma_2$ is set by the laminate strain times $E_2$,
  so when $E_2$ falls with $Y_t$ the stress falls with the strength. The net loss is
  3 % at 120 °C. Under shear, $N_{xy}$, the same table loses 11 %: the knockdown
  depends on the load as much as on the factors.
- **The cure stress costs two thirds (orange).** Cooling 157 °C from the cure puts
  the 90° plies in transverse tension before any load. At room temperature the
  laminate carries only 128 N/mm. Heating closes the gap to the stress-free
  temperature, so the failure load *rises* with temperature, from 128 to 293 N/mm.
- **Moisture swells the matrix back (green).** 1 % moisture offsets much of the
  thermal shrinkage, so here the wet laminate is stronger than the dry one. The
  table carries temperature only, so this curve shows the swelling alone. The
  extra loss of wet properties would need cards measured wet, kept as a second
  table, and passed to `laminate_at_temperature` for the wet case.

**Reference check.** At 20 °C the table gives back the base card's first-ply load
exactly. At 120 °C it gives that of a card knocked down by hand. Both agree to
round-off. This checks that `laminate_at_temperature` swaps the cards and nothing
else.

The interpolation is in [R7](../../docs/r/R7_hygrothermal.md); the residual stress is
example 05.
