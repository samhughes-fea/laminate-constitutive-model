# D9 · Roadmap

**Audience: internal.** What is planned, in rough order. GitHub Issues ([D8](D8_tracker.md))
holds the live state; this page says why.

## Next

- **Close LM-001.** Find where the published $\bar w$ of Pagano's four-layer plate
  is taken, then check it or fix the code ([D6](D6_bug_log.md)).
- **Move the pins.** 0.5.0 changes the Tsai–Wu default
  ([0001](../decisions/0001-tsai-wu-default.md)) and adds the Hashin and Puck
  gradients; shell-fem and anisotropic-section-model move their pins to `v0.5.0`
  ([D4](D4_releases.md)).
- **Remove the old package name.** `composite_laminate_model` has warned since 0.2.0
  and says it goes "in the next minor release"; 0.4.0 kept it. Removing it needs only
  a check that no consumer still imports it ([D1](D1_architecture.md)).

## Later

- **One home for ply behaviour.** Other repositories of the suite still carry their
  own copies of parts of this package (ply stiffness, failure checks). Moving them onto
  this package's public API keeps one definition of each law in the suite.
- **Choose the theory hierarchy.** [V7](../v/V7_theories_vs_pagano.md) measures
  each theory against Pagano's plate; it informs whether a higher-order theory is
  worth adding (#46).
- **More published checks in V.** Each criterion and theory should have a published
  reference case beside its closed-form checks, as AGENTS.md asks of new failure
  criteria.

## Not planned

Out of scope by decision; see [D5](../decisions/README.md):

- Fatigue and constant-life diagrams ([0002](../decisions/0002-no-fatigue.md)).
- Progressive damage and stiffness degradation ([0003](../decisions/0003-no-progressive-damage.md)).
