# 0002. Fatigue and constant-life diagrams are not part of the suite

*Decided by the maintainer on 2026-12-03, for every repository of the suite.*

**Decision.** No repository of the suite carries a fatigue model or constant-life
diagram (CLD) for now. This package evaluates static first-ply failure only.

**Why.** Fatigue needs material data, load spectra and damage-summation choices
that the suite's current work does not use, and an unused model is a maintenance
cost and a source of wrong results.

**Follows.** A request for fatigue is answered with this record. Reopening it takes
a new record that supersedes this one, with the data and validation cases the model
would need.
