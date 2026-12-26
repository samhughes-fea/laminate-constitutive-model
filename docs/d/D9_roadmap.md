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
- **Edges and ply drops.** The straight free edge ([R13](../r/R13_free_edge.md)) and its
  energy release rate with a mixed-mode toughness ([R14](../r/R14_edge_delamination.md)) and a
  coupled strength and energy criterion for onset ([R15](../r/R15_coupled_onset.md)) are in,
  and so are circular holes ([R16](../r/R16_hole.md)) and square ply drops
  ([R17](../r/R17_ply_drop.md)) ([0005](../decisions/0005-edge-stress-fields.md)).
- **Move the other pins when they need 0.13.0 or 0.14.0.** 0.13.0 adds enriched and
  interlaminar ply stresses ([R8](../r/R8_ply_recovery.md)), the maximum strain criterion
  and exposures per failure mode ([R9](../r/R9_failure.md)). Removing the old import name
  affects no consumer: none imports it. 0.14.0 adds the edge, hole and ply-drop stresses,
  the delamination criteria and the cohesive law, and makes public the three names
  shell-fem takes by module path (`NULL_STATE`, `generalized_hygrothermal`,
  `strain_operators_at`).

## Later

- **One home for ply behaviour.** Other repositories of the suite still carry their
  own copies of parts of this package (ply stiffness, failure checks). Moving them onto
  this package's public API keeps one definition of each law in the suite.
  anisotropic-section-model now uses `MaterialStrength` and the general 3D rotation
  (0.7.0) and has deprecated its own `PlyStrength`.
- **More published checks in V.** Every strength criterion and the curvature after cure
  now have a published reference case ([V3](../v/V3_hygrothermal.md),
  [V4](../v/V4_failure_criteria.md)). Delamination onset has one for the shear strength
  under compression only.
- **Cohesive elements.** The cohesive law of a ply interface is in
  ([R18](../r/R18_cohesive_law.md), [0006](../decisions/0006-cohesive-law.md)). Nothing uses
  it until shell-fem has cohesive elements, which its own scope must allow first. A measured
  delamination load can be predicted only then.

## Not planned

Out of scope by decision; see [D5](../decisions/README.md):

- Fatigue of any kind, constant-life diagrams included ([0002](../decisions/0002-no-fatigue.md)). Delamination
  fatigue onset and growth rate belong in a separate fatigue repository
  ([0006](../decisions/0006-cohesive-law.md)).
- Progressive damage and stiffness degradation of plies ([0003](../decisions/0003-no-progressive-damage.md)).
- A higher-order equivalent-single-layer theory such as Reddy's third-order ([0004](../decisions/0004-no-third-order-theory.md)).
