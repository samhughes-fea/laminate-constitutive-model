# 0006. Delamination growth and fatigue laws belong here, at a point

*Decided by the maintainer on 2026-12-26, for this repository (#151). Supersedes
[0002](0002-no-fatigue.md) for delamination fatigue only, and
[0003](0003-no-progressive-damage.md) for the interface between plies only.*

**Decision.** This package may hold three laws for the interface between two plies,
each evaluated at a point:

- fatigue onset: cycles until a delamination starts to grow, against energy release rate;
- crack growth rate against energy release rate (a Paris law);
- a cohesive law: traction against opening and sliding, with a damage variable.

They follow the energy release rate at a free edge and its mixed-mode toughness, which
supply their inputs. Until then none of them is built.

**What stays out.** The rest of 0002 and 0003 stands. There is no stiffness degradation
of a ply, no ply fatigue or constant-life diagram, and no load spectrum or damage sum.

**Why.**

- Delamination at edges and ply drops is a main way thick laminates fail, and under
  cyclic load static onset alone does not say how long one takes to start or how fast it
  grows.
- Each law needs only local values and measured constants, so it is constitutive
  behaviour like the failure criteria. Cohesive elements and the simulation of a growing
  crack need a mesh and a solver, so they belong in shell-fem.
- 0002 asks a record that reopens fatigue to name its data and validation cases, and 0003
  gives the lack of them as its reason. They are now
  [Ratcliffe and Johnston (2014)](https://ntrs.nasa.gov/citations/20140016383), with
  static, onset and growth data for IM7/8552 at five mode ratios, and
  [Harper and Hallett (2015)](https://doi.org/10.1016/j.oceaneng.2014.12.025), with
  cohesive and Paris-law constants for a carbon/epoxy used in tidal blades.

**Follows.** The caller stores the damage of a cohesive law and passes it in; this
package keeps no history. Measured constants have no defaults. [D9](../d/D9_roadmap.md)
gives the build order. Damage models in shell-fem are still ruled out by its own decision
0001, which needs a new record before cohesive elements are built there.
