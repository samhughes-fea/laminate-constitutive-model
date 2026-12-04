# 0003. Progressive damage and degradation models are not part of the suite

*Decided by the maintainer on 2026-12-03, for every repository of the suite.*

**Decision.** No progressive damage or stiffness degradation model is kept in the
suite for now. This package stays linear elastic up to first-ply failure, which
[R1](../r/R1_materials.md) and [U7](../u/U7_limitations.md) already state.

**Why.** Degradation models are beyond the current scope: they need their own
theory, calibration data and validation, and the suite's work uses first-ply
failure.

**Follows.** A ply's properties are never reduced after failure. The failure
criteria report an exposure and a mode; what to do with them is the caller's
choice.
