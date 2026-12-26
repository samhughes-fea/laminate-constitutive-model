# D5 · Decisions

Short records of choices the maintainer has made for this repository, so they are
not reopened by accident. Each says what was decided, why, and what follows. To
change one, add a record that supersedes it; do not edit history. Decisions shared
by every repository are in the
[development guidelines](https://github.com/samhughes-fea/repository-guidelines/blob/main/decisions/README.md).

| No. | Decision | Date |
|-----|----------|------|
| [0001](0001-tsai-wu-default.md) | The Tsai–Wu default is the textbook interaction, F12* = −1/2 | 2026-12-03 |
| [0002](0002-no-fatigue.md) | Fatigue and constant-life diagrams are not part of the suite | 2026-12-03 |
| [0003](0003-no-progressive-damage.md) | Progressive damage and degradation models are not part of the suite (superseded by 0006 for the interface between plies) | 2026-12-03 |
| [0004](0004-no-third-order-theory.md) | No higher-order equivalent-single-layer theory (such as Reddy's third-order) for now | 2026-12-04 |
| [0005](0005-edge-stress-fields.md) | Stress fields at free edges, holes and square ply drops belong in this package | 2026-12-26 |
| [0006](0006-cohesive-law.md) | The cohesive law of a ply interface belongs in this package, as a law at a point; delamination fatigue does not | 2026-12-26 |

```{toctree}
:hidden:
:glob:

0*
```
