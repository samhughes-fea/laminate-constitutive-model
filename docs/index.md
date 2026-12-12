---
myst:
  html_meta:
    description: Ply and laminate constitutive behaviour of composites, with NumPy alone.
---

# laminate-constitutive-model

<div class="lcm-hero">
<p class="lead">The constitutive behaviour of composite plies and laminates, on its
own: orthotropic materials and a material library, plies and laminates with Q, Q̄
and ABD, the section stiffness of four through-thickness theories, hygrothermal
resultants and failure criteria. No mesh, no solver and no geometry; it needs
NumPy alone.</p>
</div>

![Failure envelopes of a carbon/epoxy ply under five criteria](../examples/01_failure_envelopes/figures/failure_envelopes.png)

```bash
pip install "laminate-constitutive-model @ git+https://github.com/samhughes-fea/laminate-constitutive-model@v0.10.0"
```

The documentation is four manuals and a set of worked examples, after the structure used by large open-source
engineering codes: **U** says how to use the package, **R** derives what it
computes, **V** shows the evidence that it computes it correctly, and **D** records
how it is developed. Pages are cited by key, for example [R2], and equations by
number, (R2.4).

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} U · Use
:link: u/index
:link-type: doc

Installation, a tutorial, how-to guides, conventions, defaults and errors, and the
API reference.
:::

:::{grid-item-card} R · Reference theory
:link: r/index
:link-type: doc

Materials, ply stiffness, ABD, the through-thickness theories, hygrothermal loads
and the failure criteria, derived equation by equation.
:::

:::{grid-item-card} V · Validation
:link: v/index
:link-type: doc

Closed forms, the through-thickness theories, failure criteria and Pagano's exact
solution, each with its tolerance and the test that keeps it in CI.
:::

:::{grid-item-card} Examples
:link: examples/index
:link-type: doc

Runnable scripts with their figures: failure envelopes, stiffness polars and more,
each checked against a reference value.
:::

:::{grid-item-card} D · Development
:link: d/index
:link-type: doc

Architecture, workflow, testing, releases, decisions, the bug and feature logs and
the tracker.
:::

::::

```{toctree}
:hidden:
:maxdepth: 2

u/index
examples/index
r/index
v/index
d/index
```
