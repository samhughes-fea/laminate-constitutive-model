# D9 · Roadmap

**Audience: internal.** What is planned, in rough order. GitHub Issues ([D8](D8_tracker.md))
holds the live state; this page says why.

## Next

- **Move the pins.** 0.9.0 adds the energy-consistent shear stiffness of a sandwich
  (R4.13), which anisotropic-section-model's Mindlin walls use; 0.8.0 lets a material card carry no strengths, which plybook
  needs to read a windIO materials table; 0.7.0 added `MaterialStrength`,
  `from_ply_constants` and the general 3D rotation, which anisotropic-section-model
  moves onto; 0.6.0 added the theory hierarchy ([R11](../r/R11_theory_hierarchy.md)),
  which shell-fem needs. plybook and shell-fem move their pins to `v0.8.0` or later,
  anisotropic-section-model to `v0.9.0` ([D4](D4_releases.md)).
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
