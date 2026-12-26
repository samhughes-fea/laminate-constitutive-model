# 0006. The cohesive law of a ply interface belongs here, at a point

*Decided by the maintainer on 2026-12-26, for this repository (#151). Supersedes
[0003](0003-no-progressive-damage.md) for the interface between plies only.*

**Decision.** This package may hold a cohesive law for the interface between two plies:
traction against opening and sliding, with a damage variable, evaluated at a point. It
follows the energy release rate at a free edge and its mixed-mode toughness, which it
shares. Until then it is not built.

**What stays out.**

- *Delamination fatigue.* The laws for fatigue onset and for crack growth rate (a Paris
  law) belong in a separate fatigue repository of the suite, which takes the energy
  release rates and the mixed-mode toughness from here. For this package
  [0002](0002-no-fatigue.md) stands: it carries no fatigue model.
- *Ply damage.* The rest of 0003 stands: a ply's stiffness is never reduced.
- *Elements.* Cohesive elements and the simulation of a growing crack need a mesh and a
  solver, so they belong in shell-fem.

**Why.**

- A cohesive law needs only local values and measured constants, so it is constitutive
  behaviour like the failure criteria.
- 0003 gives missing theory, calibration data and validation as its reasons. For an
  interface, [Harper and Hallett (2015)](https://doi.org/10.1016/j.oceaneng.2014.12.025)
  give the law and its constants for a carbon/epoxy used in tidal blades, and the area
  under the curve must equal the toughness at every mode ratio, which is an exact check.

**Follows.** The caller stores the damage and passes it in; this package keeps no
history. Measured constants have no defaults. [D9](../d/D9_roadmap.md) gives the checks.
Damage models in shell-fem are still ruled out by its own decision 0001, which needs a
new record before cohesive elements are built there.
