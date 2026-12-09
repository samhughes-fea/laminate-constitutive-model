# 06 · First-ply failure envelopes of a laminate

Example 01 compares the failure criteria for one ply, in stress. A designer works
with a laminate and its running loads, so this example draws the same criteria as
envelopes in force resultants. Each point is the load at which the first ply,
anywhere through the thickness, reaches the criterion.

![First-ply failure envelopes in the Nx–Ny and Nx–Nxy planes for five criteria](figures/laminate_failure_envelopes.png)

## The model

| Item | Value |
|---|---|
| Laminate | T300/5208 $[0/45/{-45}/90]_s$, 8 plies of 0.125 mm ($h$ = 1 mm) |
| Criteria | `"max_stress"`, `"tsai_hill"`, `"tsai_wu"` (textbook $F_{12}^* = -1/2$), `"hashin_2d"`, `"puck"` |
| Load paths | 180 radial directions in each plane; bottom, middle and top of every ply checked |
| Residual stress | None (no thermal state) |

```bash
python examples/06_laminate_failure_envelopes/laminate_failure_envelopes.py
```

## Walkthrough

`first_ply_failure` takes the resultants and a criterion name, recovers the ply
stresses at every sample and returns the smallest load factor, with the critical
ply and mode:

```python
r = first_ply_failure(laminate, N=[1e3, 0, 0], criterion="tsai_wu")   # 1 N/mm along x
r.load_factor     # 276: first-ply failure at Nx = 276 N/mm
r.ply_index       # 3, a 90° ply
r.mode            # FailureMode.INTERACTIVE: Tsai-Wu names no mode
```

Scaling a unit load direction by `load_factor` gives a point on the envelope, as
example 01 does with `strength_ratio` for one ply. Passing a `HygrothermalState`
would add the cure residual stress, which is held fixed while the load is scaled.

## Reading the figure

First-ply failure load [N/mm], critical ply and mode:

| Load | Max stress | Tsai-Hill | Tsai-Wu | Hashin 2D | Puck |
|---|---|---|---|---|---|
| $+N_x$ | 294, 90° matrix | 290, 90° | 276, 90° | 294, 90° matrix | 294, 90° matrix |
| $-N_x$ | 510, 45° shear | 483, 45° | 565, 0° | 578, 0° fibre | 578, 0° fibre |
| $+N_{xy}$ | 255, 0° shear | 242, −45° | 203, −45° | 255, 0° | 255, 0° |
| $N_x = N_y$ | 299, 0° matrix | 281, 0° | 302, 0° | 299, 0° matrix | 299, 0° matrix |

- **In tension the criteria agree.** Under $+N_x$ the 90° plies crack in
  transverse tension at 276–294 N/mm. That is about half the 578 N/mm at which
  the 0° fibres fail, so first-ply failure is a conservative design point for a
  quasi-isotropic stack.
- **Tsai-Wu has a long lobe in biaxial compression** (down to about
  −1960 N/mm along $N_x = N_y$), where the others close at 760–800 N/mm. This is the interaction
  term at work: with $F_{12}^* = -1/2$, equal transverse and longitudinal
  compression strengthens the ply on paper. The other criteria have no such
  coupling. Treat that corner with care.
- **In shear, Tsai-Wu is the most conservative.** It reaches 203 N/mm against
  242–255 for the others.
- **Mode-based criteria name the failure.** Hashin and Puck report fibre or
  matrix modes; the interactive criteria only report a governing index.

**Reference check.** The maximum stress $+N_x$ point, 294 N/mm, matches a hand
calculation: $A$ from the stiffness invariants ($A_{11} = A_{22} = hU_1$,
$A_{12} = hU_4$), the strain under $N_x$, and $\sigma_2 = Y_t$ in the 90° ply.

The single-ply envelopes are example 01; the criteria are derived in
[R9](../../docs/r/R9_failure.md).
