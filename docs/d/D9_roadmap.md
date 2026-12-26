# D9 · Roadmap

**Audience: internal.** What is planned, in rough order. GitHub Issues ([D8](D8_tracker.md))
holds the live state; this page says why.

## Next

- **Move plybook's pin.** plybook still pins `v0.8.0`. Its release gate (P8) and design
  map (P10) build on what 0.10.0 added: the general anisotropic ply stiffness, the full
  expansion tensor, per-ply through-thickness profiles with an eigenstrain and the
  layup derivatives ([R12](../r/R12_layup_derivatives.md)). It should move to the
  latest release ([D4](D4_releases.md)). shell-fem, anisotropic-section-model and
  1d-fem already pin `v0.12.0`. [D1](D1_architecture.md) states what each consumer
  takes.
- **Remove the old package name.** `composite_laminate_model` has warned since 0.2.0
  and says it goes "in the next minor release"; 0.4.0 kept it. Removing it needs only
  a check that no consumer still imports it ([D1](D1_architecture.md)).

## Later

- **One home for ply behaviour.** Other repositories of the suite still carry their
  own copies of parts of this package (ply stiffness, failure checks). Moving them onto
  this package's public API keeps one definition of each law in the suite.
  anisotropic-section-model now uses `MaterialStrength` and the general 3D rotation
  (0.7.0) and has deprecated its own `PlyStrength`.
- **More published checks in V.** Every strength criterion and the curvature after cure
  now have a published reference case ([V3](../v/V3_hygrothermal.md),
  [V4](../v/V4_failure_criteria.md)). Delamination onset still has closed forms only.

## Not planned

Out of scope by decision; see [D5](../decisions/README.md):

- Fatigue and constant-life diagrams ([0002](../decisions/0002-no-fatigue.md)).
- Progressive damage and stiffness degradation ([0003](../decisions/0003-no-progressive-damage.md)).
- A higher-order equivalent-single-layer theory such as Reddy's third-order ([0004](../decisions/0004-no-third-order-theory.md)).
