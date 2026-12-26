# 0005. Stress fields at edges and ply drops belong here

*Decided by the maintainer on 2026-12-26, for this repository (#149).*

**Decision.** This package may hold solutions that depend on the distance from a
laminate's edge, when their only inputs are laminates, the direction of the edge and the
local strains or resultants. They are built in this order, each as its own change: a
straight free edge ([R13](../r/R13_free_edge.md)), the energy release rate at that edge,
holes, and square ply drops. Tapered drops, holes of a radius similar to the thickness
and corners stay with solid finite elements.

**Why.**

- Interlaminar stresses at edges and drops start delamination, and classical laminate
  theory says nothing about them.
- The solution needs no geometry of the part and no mesh in the plane, much like
  Pagano's plate, which was already in scope. NumPy is enough.
- Shell and section solvers both build on this package and not on each other, so this is
  the one place where each can call the same solution.

**Follows.** `SCOPE.md` names these fields. They report the onset of a delamination and
nothing after it; what else the package may hold about delamination is for other records
([0002](0002-no-fatigue.md), [0003](0003-no-progressive-damage.md)).
