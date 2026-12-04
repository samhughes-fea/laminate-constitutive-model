# R6 · Layerwise theory and condensation

## 1. Problem

The layerwise theory gives every interface of the stack its own in-plane
displacement, so the displacement through the thickness is an arbitrary
piecewise-linear function rather than a line (FSDT) or a line plus one fixed
zig-zag (RZT). This document derives its thickness matrices, shows that it
reproduces the CLPT ABD exactly for a planar field, derives the condensed shear
stiffness by minimising the shear energy for a given mean shear strain, proves that
the result equals the condensed RZT stiffness of R5, and describes the enrichment
the full theory adds to a shell element, with optional sub-layers.

## 2. Definitions and assumptions

1. **Layers.** The stack is divided into $L$ numerical layers with interfaces
   $z_0 < z_1 < \cdots < z_L$. By default the layers are the plies ($L = N$); with
   $n_s$ sub-layers per ply, each ply is split into $n_s$ equal layers and
   $L = n_s N$. Layer $\ell$ has thickness $h_\ell$ and the stiffness of the ply it
   lies in.
2. **Interface displacements** $\mathbf{U}_I(x, y)$, $I = 0, \ldots, L$, the in-plane
   displacement of interface $I$.
3. **Hat functions** $\Phi_I(z)$: continuous, piecewise linear, equal to 1 at
   $z_I$ and 0 at every other interface.
4. **Assumptions.** Those of R4: $w = w_0$ through the thickness, plies in plane
   stress, perfectly bonded and linear elastic.

## 3. Derivation

### 3.1 Kinematics

The in-plane displacement interpolates the interface displacements linearly
{cite:p}`reddy2004`:

\begin{equation*}
\begin{bmatrix} u \\ v \end{bmatrix} = \sum_{I=0}^{L}\Phi_I(z)\,\mathbf{U}_I,
\qquad w = w_0 .
\tag{R6.1}
\end{equation*}

Within layer $\ell$, between $z_{\ell-1}$ and $z_\ell$, only $\Phi_{\ell-1}$ and
$\Phi_\ell$ are non-zero:

\begin{equation*}
\Phi_{\ell-1}(z) = \frac{z_\ell - z}{h_\ell},\qquad
\Phi_\ell(z) = \frac{z - z_{\ell-1}}{h_\ell}.
\tag{R6.2}
\end{equation*}

### 3.2 Membrane thickness matrix

The in-plane strain is $\boldsymbol\varepsilon(z) = \sum_I\Phi_I(z)\,\boldsymbol\varepsilon_I$,
where $\boldsymbol\varepsilon_I$ is the membrane strain of $\mathbf{U}_I$. Its
energy, as in (R4.5), is $\tfrac12\sum_{I,J}\boldsymbol\varepsilon_I^\mathsf{T}
\mathbf{A}^{IJ}\boldsymbol\varepsilon_J$ with

\begin{equation*}
\mathbf{A}^{IJ} = \sum_\ell\int_{z_{\ell-1}}^{z_\ell}\bar{\mathbf{Q}}_\ell\,\Phi_I\Phi_J\,\mathrm{d}z .
\tag{R6.3}
\end{equation*}

Integrating products of (R6.2) gives, for each layer, the contributions

\begin{equation*}
\mathbf{A}^{\ell-1,\ell-1} \mathrel{+}= \frac{h_\ell}{3}\bar{\mathbf{Q}}_\ell,\quad
\mathbf{A}^{\ell,\ell} \mathrel{+}= \frac{h_\ell}{3}\bar{\mathbf{Q}}_\ell,\quad
\mathbf{A}^{\ell-1,\ell} = \mathbf{A}^{\ell,\ell-1} \mathrel{+}= \frac{h_\ell}{6}\bar{\mathbf{Q}}_\ell,
\tag{R6.4}
\end{equation*}

a block-tridiagonal matrix $\mathbf{A}_{LW}$ of size $3(L+1)$.

### 3.3 Planar fields reproduce the ABD

A planar field, $\mathbf{U}_I = \mathbf{u}_0 + z_I\boldsymbol\beta$, has interface
strains

\begin{equation*}
\boldsymbol\varepsilon_I = \boldsymbol\varepsilon^0 + z_I\,\boldsymbol\kappa,
\qquad\text{that is,}\qquad
[\boldsymbol\varepsilon_0; \ldots; \boldsymbol\varepsilon_L] = \mathbf{P}_{LW}
\begin{bmatrix}\boldsymbol\varepsilon^0\\ \boldsymbol\kappa\end{bmatrix},
\tag{R6.5}
\end{equation*}

where block $I$ of the $3(L+1) \times 6$ projection $\mathbf{P}_{LW}$ is
$[\mathbf{I}\ \ z_I\mathbf{I}]$. Linear interpolation of a field that is linear in
$z$ is exact, so (R6.1) then reproduces $\boldsymbol\varepsilon^0 + z\boldsymbol\kappa$
everywhere, and the energies are equal:

\begin{equation*}
\mathbf{P}_{LW}^\mathsf{T}\,\mathbf{A}_{LW}\,\mathbf{P}_{LW}
= \begin{bmatrix}\mathbf{A} & \mathbf{B}\\ \mathbf{B} & \mathbf{D}\end{bmatrix},
\tag{R6.6}
\end{equation*}

the ABD of (R3.8). This is the ABD of the condensed layerwise section.

### 3.4 Shear energy

Differentiating (R6.1) in $z$ with (R6.2), the shear strain in layer $\ell$ is
uniform:

\begin{equation*}
\boldsymbol\gamma_\ell = \mathbf{P}\,\frac{\mathbf{U}_\ell - \mathbf{U}_{\ell-1}}{h_\ell}
+ \mathbf{P}\,\nabla w_0,
\tag{R6.7}
\end{equation*}

in shear order, with $\mathbf{P}$ the swap of (R4.4). The shear energy per unit area
is $\tfrac12\sum_\ell h_\ell\,\boldsymbol\gamma_\ell^\mathsf{T}\bar{\mathbf{Q}}_{s,\ell}
\boldsymbol\gamma_\ell$, a quadratic form $\tfrac12\mathbf{x}^\mathsf{T}\mathbf{K}\mathbf{x}$
in the unknowns $\mathbf{x} = [\mathbf{U}_0; \ldots; \mathbf{U}_L; \nabla w_0]$ (in
shear order). A rigid in-plane translation, the same $\mathbf{U}_I$ at every
interface with $\nabla w_0 = \mathbf{0}$, gives $\boldsymbol\gamma_\ell = \mathbf{0}$
and so lies in the null space of $\mathbf{K}$.

### 3.5 Condensed shear stiffness

A six-degree-of-freedom shell knows only the mean shear strain
$\boldsymbol\gamma^0 = \frac1h\sum_\ell h_\ell\boldsymbol\gamma_\ell$. With
$\mathbf{U}_0 = \mathbf{0}$ to remove the rigid translation and $\nabla w_0 =
\mathbf{0}$, the mean strain is fixed by the top interface alone:

\begin{equation*}
\mathbf{J}\,\mathbf{x} = \boldsymbol\gamma^0,\qquad
\mathbf{J}\,\mathbf{x} \equiv \frac{\mathbf{P}\mathbf{U}_L}{h},
\tag{R6.8}
\end{equation*}

where $\mathbf{x}$ now holds $\mathbf{U}_1, \ldots, \mathbf{U}_L$ and $\mathbf{K}$
the matching rows and columns. Static condensation takes the interface
displacements that minimise the shear energy subject to (R6.8). With a Lagrange
multiplier $\boldsymbol\lambda$, stationarity gives
$\mathbf{K}\mathbf{x} = \mathbf{J}^\mathsf{T}\boldsymbol\lambda$, so
$\mathbf{x} = \mathbf{K}^{-1}\mathbf{J}^\mathsf{T}\boldsymbol\lambda$; substituting in
(R6.8) gives $\boldsymbol\lambda$, and the minimum energy is
$\tfrac12\boldsymbol\gamma^{0\mathsf{T}}\mathbf{A}_s\boldsymbol\gamma^0$ with

\begin{equation*}
\mathbf{A}_s = \left(\mathbf{J}\,\mathbf{K}^{-1}\mathbf{J}^\mathsf{T}\right)^{-1},\qquad
\mathbf{x} = \mathbf{K}^{-1}\mathbf{J}^\mathsf{T}\mathbf{A}_s\,\boldsymbol\gamma^0 .
\tag{R6.9}
\end{equation*}

The second expression gives the interface displacements, and through (R6.7) the
shear strain of each layer, per unit mean shear strain:
$\boldsymbol\gamma_\ell = \boldsymbol\Gamma_\ell\,\boldsymbol\gamma^0$.

### 3.6 Equivalence with condensed RZT

The minimisation of Section 3.5 can be done in closed form. Writing the energy as
$\tfrac12\sum_\ell h_\ell\boldsymbol\gamma_\ell^\mathsf{T}\bar{\mathbf{Q}}_{s,\ell}
\boldsymbol\gamma_\ell$ and the constraint as
$\sum_\ell h_\ell\boldsymbol\gamma_\ell = h\boldsymbol\gamma^0$, stationarity with a
multiplier $\boldsymbol\lambda$ gives $\bar{\mathbf{Q}}_{s,\ell}\boldsymbol\gamma_\ell =
\boldsymbol\lambda$ in every layer: the shear stress is the same in all of them.
Then $\boldsymbol\gamma_\ell = \mathbf{S}_\ell\boldsymbol\lambda$, the constraint
gives $\boldsymbol\lambda = \mathbf{G}\boldsymbol\gamma^0$ with $\mathbf{G}$ of
(R5.5), and

\begin{equation*}
\mathbf{A}_s = h\,\mathbf{G},\qquad
\boldsymbol\gamma_\ell = \mathbf{S}_\ell\,\mathbf{G}\,\boldsymbol\gamma^0,
\tag{R6.10}
\end{equation*}

exactly the condensed RZT results (R5.9) and (R5.10). Splitting a ply into
sub-layers of the same stiffness changes neither, so the condensed section does not
depend on $n_s$.

### 3.7 Full layerwise theory as an enrichment

Kept as degrees of freedom, the interface displacements enrich the shell. The span
of $\{\Phi_0, \ldots, \Phi_L\}$, all continuous piecewise-linear functions on the
layers, equals the span of $\{1, z\}$ together with the hats of the $L - 1$ internal
interfaces. In the form of (R4.1), the field is therefore $\mathbf{u}_0 +
z\boldsymbol\beta$ plus

\begin{equation*}
\mathbf{H}_j(z) = \Phi_j(z)\,\mathbf{I},\qquad \mathbf{a}_j = \mathbf{U}_j,
\qquad j = 1, \ldots, L - 1,
\tag{R6.11}
\end{equation*}

so the full theory adds $2(L - 1)$ degrees of freedom per node, and its section
matrices follow from (R4.6), tabulated at the $L + 1$ layer interfaces. A single
layer ($L = 1$) adds nothing: $\mathbf{u}_0 + z\boldsymbol\beta$ already spans it.

## 4. Algorithm

1. Build the layer interfaces from the plies and $n_s$.
2. Condensed section: assemble (R6.4) and $\mathbf{K}$ over the plies, return the
   ABD from (R6.6) and $\mathbf{A}_s$ from (R6.9), symmetrised. The ply layers
   suffice, by Section 3.6.
3. Full section: tabulate the internal hats (R6.11) at the layer interfaces and
   integrate (R4.6) as in R4.
4. Shear stress: $\boldsymbol\tau_\ell = \bar{\mathbf{Q}}_{s,\ell}\boldsymbol\Gamma_\ell
   \boldsymbol\gamma^0$ from the per-ply shear strains of (R6.9).

## 5. Implementation

| Result | Implemented in |
|---|---|
| Item 1 | {py:meth}`LayerwiseModel.layer_heights <laminate_constitutive_model.LayerwiseModel.layer_heights>` |
| (R6.4), (R6.5), Section 3.4 | {py:meth}`LayerwiseModel.thickness_matrices <laminate_constitutive_model.LayerwiseModel.thickness_matrices>`, returning {py:class}`~laminate_constitutive_model.LayerwiseThicknessMatrices` (`membrane`, `shear`, `projection`) |
| (R6.6) | {py:meth}`LayerwiseModel.abd_matrix <laminate_constitutive_model.LayerwiseModel.abd_matrix>` |
| (R6.9) | {py:meth}`LayerwiseModel.transverse_shear_matrix <laminate_constitutive_model.LayerwiseModel.transverse_shear_matrix>`; the per-ply strains in {py:meth}`shear_strain_operator <laminate_constitutive_model.LayerwiseModel.shear_strain_operator>` |
| (R6.11) | {py:meth}`LayerwiseModel.enrichment <laminate_constitutive_model.LayerwiseModel.enrichment>` |

`LayerwiseModel(condensed=True)` gives the six-degree-of-freedom section; the
default keeps the internal interface displacements as degrees of freedom.

## 6. Limits

1. **Linear in each layer.** Within a layer the displacement is linear, so the
   shear strain is constant per layer; thick plies need sub-layers for the full
   theory to resolve the variation through them.
2. **Condensed section equals RZT.** By Section 3.6 the condensed layerwise section
   adds nothing to condensed RZT; the layerwise theory differs only when its
   interface displacements are kept as degrees of freedom.
3. **No thickness stretch.** $w$ is constant through the thickness, as in R4; this
   is not the full layerwise theory with layerwise $w$.
4. **Cost.** The full theory adds $2(L - 1)$ degrees of freedom per node, which
   grows with the number of plies and sub-layers.

## 7. Verification

These results are checked by `tests/test_kinematics.py`; [V2](../v/V2_through_thickness.md) lists each check with its measured error and tolerance.

| Result | Check | Test |
|---|---|---|
| (R6.6) | the projected layerwise membrane matrix equals the CLPT ABD | `test_layerwise_projection_reproduces_clpt_abd` |
| (R6.4), Section 3.4 | matrix shapes, symmetry, and no shear energy in a rigid translation | `test_layerwise_thickness_matrix_layout` |
| (R6.10) | the condensed $\mathbf{A}_s$ and per-ply shear strains equal those of condensed RZT | `test_layerwise_condensation_matches_rzt` |
| (R6.10) | the condensed $\mathbf{A}_s$ is no stiffer than $\sum\bar{\mathbf{Q}}_s h$ | `test_layerwise_shear_is_softer_than_uncorrected_fsdt` |
| (R6.11) | the full section's leading blocks are ABD and $\sum\bar{\mathbf{Q}}_s h$, with and without sub-layers | `test_generalised_section_contains_the_classical_blocks` |

## 8. References

Cited above: {cite:t}`reddy2004` for the layerwise displacement field. Full entries
are in the [bibliography](R0_notation.md#bibliography).
