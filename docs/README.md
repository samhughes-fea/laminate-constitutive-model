# Documentation

The documentation of laminate-constitutive-model is its site,
<https://samhughes-fea.github.io/laminate-constitutive-model/>, built from the
Markdown in this folder and the docstrings. This file is a map of the folder; it is
not part of the site.

| Path | Holds |
|---|---|
| `index.md` | The landing page |
| `u/` | U manual: use (installation, tutorial, how-to guides, conventions, limits) |
| `r/` | R manual: reference theory, derivations |
| `v/` | V manual: validation against closed forms and published solutions |
| `d/` | D manual: development (architecture, testing, releases, logs, tracker) |
| `api/` | API reference pages, generated from the docstrings by autodoc |
| `decisions/` | Decision records of this repository |
| `references.bib` | The bibliography, printed once in R0 |
| `conf.py`, `_ext/`, `_static/` | Sphinx configuration, extensions and styles |

Build it locally:

```bash
pip install -e ".[docs]"
sphinx-build -W --keep-going -b html docs docs/_build/html
```

The rules for writing the manual are in the shared
[documentation standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md).
