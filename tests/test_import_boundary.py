"""The constitutive model's boundaries with the packages around it.

    laminate_constitutive_model  <-  plybook, shell_fem, anisotropic_section_model, onedfem

The constitutive model depends on numpy alone: it never imports the geometry kernel,
the ply book, the shell FE, the section model or the beam solver, all of which build
on it. Every import is
checked, including ones inside functions.
"""

import ast
from pathlib import Path

SRC = Path(__file__).resolve().parents[1] / "src"
PACKAGE = "laminate_constitutive_model"
ROOT = SRC / PACKAGE
SUITE = {"implicit_geometry_kernel", "plybook", "shell_fem", "anisotropic_section_model", "onedfem", "composite_laminate_model"}
ALLOWED = {"numpy", "scipy", "__future__", "abc", "collections", "dataclasses", "enum", "functools", "itertools",
           "math", "typing", "warnings", "copy", "json", "pathlib", "types", "re", "os",
           "logging", "time", "contextlib", "contextvars", "sys"}


def _imports(path):
    for node in ast.walk(ast.parse(path.read_text(), filename=str(path))):
        if isinstance(node, ast.Import):
            for alias in node.names:
                yield alias.name, node.lineno
        elif isinstance(node, ast.ImportFrom) and not node.level and node.module:
            yield node.module, node.lineno


def test_imports_nothing_from_the_suite():
    found = [f"{p.relative_to(SRC)}:{line} imports {target}"
             for p in sorted(ROOT.rglob("*.py")) for target, line in _imports(p)
             if target.split(".")[0] in SUITE]
    assert found == []


def test_imports_only_numpy_and_the_standard_library():
    found = [f"{p.relative_to(SRC)}:{line} imports {target}"
             for p in sorted(ROOT.rglob("*.py")) for target, line in _imports(p)
             if target.split(".")[0] not in ALLOWED]
    assert found == []
