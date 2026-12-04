# 0004. No higher-order equivalent-single-layer theory for now

*Decided by the maintainer on 2026-12-04, for this repository (#46).*

**Decision.** The through-thickness hierarchy stays CLPT, FSDT, refined zig-zag
(RZT) and layerwise ([R11](../r/R11_theory_hierarchy.md)). Reddy's third-order
theory, or any other higher-order equivalent-single-layer theory, is not added for
now. Rank 30 of the hierarchy stays free for one.

**Why.**

- Reddy's theory in its usual form puts $\nabla w_0$ in the in-plane displacement,
  so it needs $C^1$ continuity of $w$, which the C0 shell elements that build on
  this package do not have. A C0 variant needs two extra fields per node, the same
  cost as full RZT.
- At that cost RZT is more accurate for laminates. For Pagano's simply supported
  [0/90/90/0] plate at a/h = 10, the published third-order results (Reddy 1984, as
  tabulated by Natarajan et al. 2013) are 3.0 % low in centre deflection and 2.4 %
  low in σx. The Pagano comparison of the theories here measures full RZT at 1.0 %
  and 1.9 % low on the same case.
- The enrichment basis is piecewise linear
  ([R11](../r/R11_theory_hierarchy.md), Section 6), so a cubic theory would also
  need that basis extended.

**Follows.** A request for a higher-order ESL theory is answered with this record.
Reopening it takes a record that supersedes this one, with the case the theory is
needed for and a published reference to check it against. It would register
through `register_section_model` at rank 30.
