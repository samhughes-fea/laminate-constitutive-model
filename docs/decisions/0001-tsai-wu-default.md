# 0001. The Tsai–Wu default is the textbook interaction, F12* = −1/2

*Decided by the maintainer on 2026-12-03, for every repository of the suite.*

**Decision.** `TsaiWuCriterion`, `tsai_wu_exposure`, `ply_exposures` and the exposure
gradients default to `interaction="tsai-wu"`: every normal interaction term is
$F_{ij} = -\tfrac12\sqrt{F_{ii}F_{jj}}$. The Hoffman terms, the previous default,
stay available as `interaction="hoffman"`, and a number sets $F_{ij}^*$ directly.

**Why.** The textbook form is what readers of Tsai and Wu, and of most composite
handbooks, expect "Tsai–Wu" to mean, and one definition across the suite keeps the
repositories' results comparable.

**Follows.** The default changes results wherever $\sigma_1$ and $\sigma_2$ (or
$\sigma_3$) act together; uniaxial strengths and the $\sigma_2$–$\tau_{12}$ plane are
unchanged. The change carries the `golden-change` label and a changelog entry.
Callers that need the old behaviour pass `interaction="hoffman"`. The R manual's
failure document (R9) derives both forms.
