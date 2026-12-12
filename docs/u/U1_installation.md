# U1 · Installation

## Requirements

| Requirement | Version | Why |
|---|---|---|
| Python | 3.11, 3.12 or 3.13 (all three in CI) | |
| NumPy | 1.22 or newer | Arrays; the only runtime dependency |

## Install a release

The package is not on PyPI. Install a release tag from GitHub and pin it:

```bash
pip install "laminate-constitutive-model @ git+https://github.com/samhughes-fea/laminate-constitutive-model@v0.10.0"
```

A package that depends on this one pins it the same way in its `pyproject.toml`;
shell-fem and anisotropic-section-model do.

## Install from a clone

```bash
git clone https://github.com/samhughes-fea/laminate-constitutive-model
cd laminate-constitutive-model
pip install -e .
```

## Optional extras

| Extra | Adds | Needed for |
|---|---|---|
| `examples` | Matplotlib | The worked examples and their figures |
| `docs` | Sphinx and its extensions | Building this site |
| `dev` | pytest, Matplotlib, build, twine, interrogate | Contributing: the checks in [D3](../d/index.md) |

```bash
pip install -e ".[examples]"
```

## Check the install

```bash
python -c "import laminate_constitutive_model as lcm; print(lcm.__version__)"
```

The old import name `composite_laminate_model` still works with a deprecation
warning ([U6](U6_stability.md)).
