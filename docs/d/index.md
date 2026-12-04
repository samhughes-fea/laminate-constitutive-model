# D · Development

The D manual is for anyone who changes the package or wants to know how it is
built, tested, released and governed. It also holds the project's running record:
the bug log, the feature log and the tracker. Anything shared by every repository
of the suite is in the
[development guidelines](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards)
and is linked, not restated.

## Documents

| Key | Title | Holds |
|---|---|---|
| [D1](D1_architecture.md) | Architecture | Modules and their layers, the NumPy-only and down-only rules, extension points |
| [D2](D2_workflow.md) | Contributing and workflow | A change end to end; this repository's rules |
| [D3](D3_testing.md) | Testing and CI | The checks, the test files and what they back, the workflows |
| [D4](D4_releases.md) | Releases and consumers | Making a release, version rules, the consumers' pins, history |
| [D5](../decisions/README.md) | Decisions | This repository's decision records |
| [D6](D6_bug_log.md) | Bug log | Defects by area, from discovery to fix |
| [D7](D7_feature_log.md) | Feature log | Features since the split, with their R and V pages |
| [D8](D8_tracker.md) | Tracker | GitHub Issues, written at each build |
| [D9](D9_roadmap.md) | Roadmap | What is next, later and not planned |

## Tracking

GitHub Issues is the one live tracker; D8 shows its state at each build. D6 and D7
keep the curated technical record of defects and features.

```{toctree}
:maxdepth: 1
:caption: D documents

D1_architecture
D2_workflow
D3_testing
D4_releases
../decisions/README
D6_bug_log
D7_feature_log
D8_tracker
D9_roadmap
```
