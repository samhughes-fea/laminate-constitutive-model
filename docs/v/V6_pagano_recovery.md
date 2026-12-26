# V6 · Pagano's plate and ply recovery

## Scope

Checks the exact 3D solution of [R10](../r/R10_pagano.md) against published values,
its boundary and interface conditions and its thin-plate limit, and the ply
recovery of [R8](../r/R8_ply_recovery.md).

## Method

- **Published values.** A square $[0/90/90/0]$ plate with equal plies, under a
  doubly sinusoidal load, with $E_1/E_2 = 25$, $G_{12} = G_{13} = 0.5E_2$,
  $G_{23} = 0.2E_2$ and $\nu = 0.25$: the normalised stresses and deflection
  (R10.10) at $a/h = 4$, 10 and 100 against the exact values of
  {cite:t}`pagano1972`, as tabulated by {cite:t}`natarajan2013` (Table 2) and
  {cite:t}`lohani2007` (Tables 3 and 4). $\sigma_x$ is at the top face,
  $\sigma_y$ at $z = h/4$, $\tau_{xz}$ and $\tau_{yz}$ on the mid-plane at the edge
  centres. The published values have three or four digits, so the tolerance is 1 %.
- **Independent exact solution.** A rectangular $[0/90/0]$ plate with equal plies
  and $b = 3a$, same material, against the exact state-space solution of
  {cite:t}`loredo2014`, as tabulated to five digits by {cite:t}`loredo2013`
  (Table 2): the normalised centre deflection at $a/h = 2$, 4, 10 and 100. It is
  computed by a different method, so it checks thick plates to 0.01 %.
- **Boundary and interface conditions.** The face tractions of a $[0/90/0]$ plate,
  and the continuity of $u, v, w, \sigma_z, \tau_{xz}, \tau_{yz}$ at every
  interface of a $[0/90/90/0]$ plate.
- **Thin-plate limit.** The centre deflection of a $[0/90/0]$ plate at
  $a/h = 200$ against the Navier CLPT solution (R10.11), and the order of the
  approach: halving $h/a$ must divide the excess over CLPT by 4.
- **Ply recovery.** (R8.1)–(R8.3) against a hand assembly at the bottom, middle and
  top of each ply; and the bottom and top samples of the unsymmetric
  $[0/30/{-60}/90]$ stack, integrated exactly as linear functions, against
  $\mathbf{N}$ and $\mathbf{M}$ from the ABD matrix (R8 Section 3.4).
- **Enriched ply recovery.** (R8.4) for the full RZT and layerwise theories. With
  arbitrary generalised strains, the recovered stress integrated through an offset
  $[0/30/{-60}/90]$ stack must give $\mathbf{C}_{ee}\mathbf{e}$ (R8.5). On the
  $[0/90/90/0]$ and $[0/90/0]$ plates of [V7](V7_theories_vs_pagano.md) at $a/h = 4$
  and 10, the Navier solution's generalised strains give $\sigma_x$ and $\sigma_y$ at
  the centre and $\tau_{xy}$ at a corner, at the bottom, middle and top of every ply;
  each is compared with the exact profile, relative to its largest value through the
  thickness. The tolerances record what each theory gives, as in V7.

## Results

```{include} measured/V6.md
```

The largest difference from the published values is in $\sigma_y$ at $a/h = 10$,
0.401 against 0.403. The thin-plate check measures the shear-deformation excess,
about $8\times10^{-4}$ at $a/h = 200$, not an error.

The enriched recovery differs from the exact plate by the error of the theory itself.
Leaving the enrichment strains out of the same solutions gives 57–69 % at $a/h = 4$
and 19–20 % at $a/h = 10$, which `test_enriched_ply_stress_against_pagano` also
asserts as lower bounds of 50 % and 15 %.

## The four-layer deflection

Published tables list the centre deflection $\bar w$ of the four-layer plate as
1.954 at $a/h = 4$, 0.743 at $a/h = 10$ and 0.517 at $a/h = 20$. The code gives
1.937, 0.737 and 0.513, 0.8–0.9 % lower, while it matches 0.4347 at $a/h = 100$
and every tabulated stress. These three values are left out of the check because
they do not follow from the stated material: the same solution reproduces the
independent exact values of {cite:t}`loredo2014` to five digits at every $a/h$,
thick plates included. Neither the bottom, middle nor top value of $w$, nor a
change of sub-layer count or of the split of the load between the faces, gives
1.954 (LM-001 in the
[bug log](../d/D6_bug_log.md#lm-001)). The original table of {cite:t}`pagano1972`
has not been read, so the source of the difference is not known.

## Limits

Pagano's solution covers cross-ply plates under a sinusoidal load only. The
finite-element checks of complete plates (Navier, Pagano, free thermal warping,
first-ply failure) are in [shell-fem](https://github.com/samhughes-fea/shell-fem).

## References

Full entries are in the [bibliography](../r/R0_notation.md#bibliography).
