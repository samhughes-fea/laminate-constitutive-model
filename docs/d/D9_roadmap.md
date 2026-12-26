# D9 · Roadmap

**Audience: internal.** What is planned, in rough order. GitHub Issues ([D8](D8_tracker.md))
holds the live state; this page says why.

## Next

- **Move the pins.** 0.12.0 adds the layup derivatives of the transverse shear
  stiffness (R12 Section 3.6), which anisotropic-section-model's thin-walled Mindlin
  GBT derivatives (its package B3.5) pin. 0.11.0 adds ply loss factors and the loss stiffness
  (R1 Section 3.10), which anisotropic-section-model's section damping matrix (its
  parity package A4) pins. 0.10.0 adds the general anisotropic ply stiffness, the full
  expansion tensor, per-ply through-thickness profiles with an eigenstrain and the
  layup derivatives ([R12](../r/R12_layup_derivatives.md)), which plybook's release
  gate (P8) and design map (P10) and anisotropic-section-model's generalised section
  build on. plybook, anisotropic-section-model and shell-fem move their pins to
  `v0.10.0` ([D4](D4_releases.md)); [D1](D1_architecture.md) states what each
  consumer takes. 1d-fem uses none of 0.10.0 and moves only when it next needs new
  API.
- **Edges and ply drops.** The straight free edge ([R13](../r/R13_free_edge.md)) comes
  first; its energy release rate with a mixed-mode toughness, holes and square ply drops
  follow ([0005](../decisions/0005-edge-stress-fields.md)).
- **Remove the old package name.** `composite_laminate_model` has warned since 0.2.0
  and says it goes "in the next minor release"; 0.4.0 kept it. Removing it needs only
  a check that no consumer still imports it ([D1](D1_architecture.md)).

## Later

- **One home for ply behaviour.** Other repositories of the suite still carry their
  own copies of parts of this package (ply stiffness, failure checks). Moving them onto
  this package's public API keeps one definition of each law in the suite.
  Under way for anisotropic-section-model: `MaterialStrength`, `from_ply_constants`
  and the general 3D rotation (#72) replace its `PlyStrength`, `card_from_constants`
  and wall rotation; it moves onto them after the next release.
- **More published checks in V.** Each criterion and theory should have a published
  reference case beside its closed-form checks, as AGENTS.md asks of new failure
  criteria.

## Not planned

Out of scope by decision; see [D5](../decisions/README.md):

- Fatigue and constant-life diagrams ([0002](../decisions/0002-no-fatigue.md)).
- Progressive damage and stiffness degradation ([0003](../decisions/0003-no-progressive-damage.md)).
- A higher-order equivalent-single-layer theory such as Reddy's third-order ([0004](../decisions/0004-no-third-order-theory.md)).
