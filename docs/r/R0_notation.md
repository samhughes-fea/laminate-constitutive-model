# R0 · Notation and bibliography

This document fixes the symbols, units and typographic rules used by every R
document, and holds the bibliography for all four manuals. A symbol defined here
keeps its meaning everywhere; a document that needs a new symbol adds it to the
table in the same change.

## Conventions

1. **Units.** Any consistent set; the default material library is SI, so moduli and
   stresses are in Pa, lengths in m, force resultants in N/m and moment resultants
   in N·m/m. Ply angles are given in degrees to every public function and converted
   to radians on entry; angles in equations are radians.
2. **Vectors and matrices.** Bold lower case for column vectors
   ($\boldsymbol\sigma$, $\boldsymbol\varepsilon$), bold upper case for matrices
   ($\mathbf{Q}$, $\mathbf{T}$). A bar marks a quantity in laminate (global) axes,
   $\bar{\mathbf{Q}}$; no bar means material axes.
3. **Voigt order.** Three-dimensional stress and strain vectors are ordered
   $[11, 22, 33, 23, 13, 12]$; plane vectors $[11, 22, 12]$ in material axes and
   $[x, y, xy]$ in laminate axes; transverse shear vectors $[23, 13]$ and
   $[yz, xz]$. Strain vectors carry engineering shear strains,
   $\gamma_{ij} = 2\varepsilon_{ij}$ for $i \neq j$. [U4](../u/U4_conventions.md)
   lists the same conventions for users.
4. **Equation numbers.** Equations are numbered within their document and carry the
   document key: (R2.4) is the fourth numbered equation of R2. Other documents cite
   it by that number.
5. **Figures.** Figures are numbered the same way (Figure R1.1). Each caption states
   what is shown and names the script that draws it.
6. **Citations.** Author and year, for example {cite:t}`jones1999`. Full entries are
   listed at the end of this document.

## Symbols

| Symbol | Meaning | Unit | Defined in |
|---|---|---|---|
| $1, 2, 3$ | Material axes: fibre, in-plane transverse, thickness | – | [R1](R1_materials.md) |
| $x, y, z$ | Laminate axes; $z$ is normal to the laminate, $z = x_3$ | m | R1 |
| $E_1, E_2, E_3$ | Young's moduli in material axes | Pa | R1 |
| $G_{23}, G_{13}, G_{12}$ | Shear moduli in material axes | Pa | R1 |
| $\nu_{ij}$ | Poisson's ratio: contraction along $j$ under stress along $i$ | – | (R1.2) |
| $\boldsymbol\sigma, \boldsymbol\varepsilon$ | Stress and engineering-strain vectors (3D, 6 components) | Pa, – | R1 |
| $\mathbf{S}, \mathbf{C}$ | 3D compliance and stiffness, $\mathbf{C} = \mathbf{S}^{-1}$ | 1/Pa, Pa | (R1.2), (R1.5) |
| $\theta$ | Ply angle, counter-clockwise about $z$ from $x$ to the fibre | rad | R1 |
| $c, s$ | $\cos\theta$, $\sin\theta$ | – | R1 |
| $\mathbf{a}$ | Direction-cosine matrix of the material axes | – | (R1.8) |
| $\mathbf{T}_\sigma, \mathbf{T}_\varepsilon$ | 3D stress and strain rotations, laminate to material axes | – | (R1.10), (R1.12) |
| $\mathbf{R}$ | Reuter matrix, tensor to engineering strain | – | (R1.11) |
| $\bar{\mathbf{C}}$ | 3D stiffness in laminate axes | Pa | (R1.14) |
| $\mathbf{Q}$ | Reduced (plane-stress) stiffness in material axes, $[11, 22, 12]$ | Pa | (R1.17) |
| $\mathbf{Q}_s$ | Transverse shear stiffness, $\mathrm{diag}(G_{23}, G_{13})$ | Pa | (R1.18) |
| $\mathbf{T}, \mathbf{T}_s$ | Plane stress rotation and transverse shear rotation | – | (R2.1), (R2.3) |
| $\bar{\mathbf{Q}}, \bar{\mathbf{Q}}_s$ | $\mathbf{Q}$ and $\mathbf{Q}_s$ in laminate axes | Pa | (R2.5), (R2.7) |
| $U_1, \ldots, U_5$ | Stiffness invariants of $\mathbf{Q}$ | Pa | (R2.10) |
| $N$ | Number of plies; ply $k = 1, \ldots, N$ from the bottom | – | [R3](R3_clpt_abd.md) |
| $h_k, h$ | Ply thickness; laminate thickness $\sum_k h_k$ | m | R3 |
| $z_{k-1}, z_k$ | Bottom and top faces of ply $k$, measured from the reference surface | m | (R3.1) |
| $e$ | Offset: height of the mid-plane above the reference surface | m | (R3.1) |
| $u_0, v_0, w_0$ | Displacements of the reference surface | m | (R3.2) |
| $\boldsymbol\varepsilon^0, \boldsymbol\kappa$ | Reference-surface strains and curvatures, $[x, y, xy]$ | –, 1/m | (R3.4) |
| $\mathbf{N}, \mathbf{M}$ | Force and moment resultants per unit width | N/m, N·m/m | (R3.6) |
| $\mathbf{A}, \mathbf{B}, \mathbf{D}$ | Extensional, coupling and bending stiffness | N/m, N, N·m | (R3.8) |
| $\zeta$ | Height above the mid-plane, $z - e$ | m | (R3.12) |
| $\boldsymbol\gamma^0$ | Section transverse shear strains $[\gamma_{yz}, \gamma_{xz}]$ | – | (R3.11) |
| $\mathbf{q}$ | Transverse shear resultants $[Q_{yz}, Q_{xz}]$ | N/m | (R3.12) |
| $\mathbf{A}_s$ | Transverse shear stiffness of a section | N/m | (R3.11) |
| $p$ | Penalty factor on the CLPT shear stiffness | – | (R3.11) |
| $\boldsymbol\beta$ | Rotations of the normal, $[\beta_x, \beta_y]$ | rad | [R4](R4_generalised_fsdt.md), (R4.1) |
| $m$; $\mathbf{H}_j$, $\mathbf{a}_j$ | Number of enrichment functions; function $j$ (2 x 2) and its amplitudes | –; –, m | (R4.1) |
| $\mathbf{M}(\mathbf{H})$ | Membrane operator of an enrichment function | – | (R4.2) |
| $\mathbf{E}(z)$, $\mathbf{e}$ | In-plane strain operator; generalised membrane strains | – | (R4.3) |
| $\mathbf{E}_s(z)$, $\mathbf{s}$ | Shear strain operator; generalised shear strains | – | (R4.4) |
| $\mathbf{P}$ | Swap from displacement order $[x, y]$ to shear order $[yz, xz]$ | – | (R4.4) |
| $\mathcal{U}$ | Strain energy per unit area | J/m² | (R4.5) |
| $\mathbf{C}_{ee}, \mathbf{C}_{ss}$ | Generalised section matrices | N/m, N, N·m | (R4.6) |
| $k$ | Shear correction factor (in R4 only; elsewhere the ply index) | – | (R4.10) |
| $\mathbf{S}_k$ | Ply transverse shear compliance, $\bar{\mathbf{Q}}_{s,k}^{-1}$ | 1/Pa | [R5](R5_refined_zigzag.md) |
| $\boldsymbol\phi(z)$, $\boldsymbol\psi$ | Zig-zag function (2 x 2); zig-zag amplitudes | m, – | (R5.1) |
| $\mathbf{b}_k$ | Zig-zag slope in ply $k$ | – | (R5.3) |
| $\mathbf{G}$ | Effective (series) transverse shear stiffness | Pa | (R5.5) |
| $L$, $n_s$ | Number of numerical layers; sub-layers per ply | – | [R6](R6_layerwise.md) |
| $\mathbf{U}_I$, $\Phi_I(z)$ | Displacement of interface $I$; its hat function | m, – | (R6.1), (R6.2) |
| $\mathbf{A}_{LW}$, $\mathbf{P}_{LW}$ | Layerwise membrane thickness matrix; planar-field projection | N/m, m | (R6.4), (R6.5) |
| $\mathbf{K}$, $\mathbf{J}$ | Layerwise shear energy matrix; mean-shear constraint | –, 1/m | (R6.7), (R6.8) |
| $\boldsymbol\Gamma_\ell$ | Shear strain of layer $\ell$ per unit mean shear strain | – | (R6.9) |
| $\boldsymbol\alpha, \boldsymbol\beta$ | Thermal and moisture expansion coefficients, material axes, 6-vectors with engineering shear terms (in R7 and R8; in R4 $\boldsymbol\beta$ is the rotation of the normal) | 1/K, – | [R7](R7_hygrothermal.md), (R7.1) |
| $\Delta T, \Delta C$; $T', C'$ | Changes of temperature and moisture content; their through-thickness gradients | K, –; K/m, 1/m | R7 |
| $\boldsymbol\varepsilon^{ht}$ | Free (hygrothermal) strain, laminate axes | – | (R7.2) |
| $\mathbf{N}^{ht}, \mathbf{M}^{ht}$ | Hygrothermal force and moment resultants | N/m, N·m/m | (R7.5) |
| $\mathbf{f}^{ht}$ | Generalised hygrothermal load | N/m, N | (R7.9) |
| $\boldsymbol\varepsilon^m$ | Mechanical strain, $\boldsymbol\varepsilon - \boldsymbol\varepsilon^{ht}$ | – | [R8](R8_ply_recovery.md), (R8.2) |
| $\boldsymbol\sigma'$ | Stress in material axes, $[\sigma_1, \sigma_2, \sigma_3, \tau_{23}, \tau_{13}, \tau_{12}]$ | Pa | (R8.3), [R9](R9_failure.md) |
| $\boldsymbol\tau$; $\sigma_z$ | Interlaminar shear stress $[\tau_{yz}, \tau_{xz}]$; through-thickness normal stress | Pa | (R8.6) |
| $\mathbf{d}$; $g$ | Divergence of the in-plane stress; its own divergence (in R8; in R10 $\mathbf{d}$ holds the amplitudes) | Pa/m; Pa/m² | (R8.6), (R8.7) |
| $X_t, X_c, Y_t, Y_c, Z_t, Z_c$ | Tensile and compressive strengths along 1, 2 and 3 | Pa | R9 |
| $S_{12}, S_{13}, S_{23}$ | Shear strengths | Pa | R9 |
| $p$; $\eta$ | Through-thickness compression $\langle-\sigma_3\rangle_+$; rise in interlaminar shear strength per unit of it | Pa; – | (R9.21) |
| $I$; $R$; $f$ | Failure index; strength ratio; exposure $1/R$ | – | (R9.1) |
| $F_i, F_{ij}$ | Tsai–Wu strength tensors | 1/Pa, 1/Pa² | (R9.6) |
| $\tilde{\boldsymbol\sigma}$; $\mathbf{P}$ | Equivalent stress of the maximum strain criterion; its matrix $s_{ij}/s_{ii}$, from the entries $s_{ij}$ of $\mathbf{S}$ | Pa; – | (R9.19) |
| $\theta$; $\sigma_n, \tau_{nt}, \tau_{n1}$ | Puck action-plane angle; stresses on that plane | rad; Pa | (R9.11) |
| $p_{\perp\parallel}^\pm, p_{\perp\perp}$ | Puck inclination parameters | – | (R9.13) |
| $a, b$; $q_0$; $m, n$ | Plate dimensions; load amplitude; half-wave numbers (in R10; $p$ and $q$ there are $m\pi/a$ and $n\pi/b$) | m; Pa; – | [R10](R10_pagano.md) |
| $\mathbf{X}$; $\mathbf{A}_k$ | Pagano state vector $[U, V, W, T_x, T_y, Z]$; its system matrix in ply $k$ | m, Pa; 1/m | (R10.6) |
| $S$ | Span-to-thickness ratio $a/h$ | – | (R10.10) |
| $t, n$; $\alpha$ | Along a free edge and into the laminate; edge direction from $x$ (in R13) | m; rad | [R13](R13_free_edge.md) |
| $\mathbf{U}, \mathbf{F}$; $\lambda_j, a_j$ | Nodal displacements and forces of the edge field; decay rates and amplitudes | m, N/m; 1/m, – | (R13.4), (R13.5) |
| $\mathbf{K}_0, \mathbf{K}_1, \mathbf{K}_2$ | Through-thickness stiffness matrices of the edge field | N/m, Pa, Pa/m | (R13.4) |
| $\ell$; $d$ | Length of the edge field; averaging distance | m | (R13.6), (R13.9) |
| $\mathbf{q}, \bar{\mathbf{q}}$ | Interface traction $[\tau_{tz}, \tau_{nz}, \sigma_z]$ and its average (in R13) | Pa | (R13.8), (R13.9) |
| $s$; $\ell_c$; $\boldsymbol\delta$ | Length of a delamination; closure length; opening of its faces (in R14) | m | (R14.2), (R14.8) |
| $G_\mathrm{I}, G_\mathrm{II}, G_\mathrm{III}$; $G$ | Energy release rate in opening, shear and tearing; their sum | J/m² | (R14.8) |
| $B$ | Shear share of the energy release rate | – | (R14.9) |
| $\bar G$; $R_\sigma^*, R_G$ | Mean energy release rate over a length; load factors of the stress and energy conditions (in R15) | J/m²; – | (R15.1) to (R15.3) |
| $R$; $\theta$; $\mu_k$ | Radius of a hole; position round it from $x$; characteristic roots of the plate (in R16) | m; rad; – | (R16.1), (R16.2) |
| $G_c, G_{\mathrm{I}c}, G_{\mathrm{II}c}$; $\eta$ | Toughness, mixed and pure-mode; Benzeggagh–Kenane exponent | J/m²; – | (R14.10) |
| $\boldsymbol\delta = [\delta_1, \delta_2, \delta_n]$; $\delta_s$ | Separation of an interface: sliding, sliding, opening; total sliding (in R18) | m | [R18](R18_cohesive_law.md) |
| $\mathbf{T}$; $K_n, K_s$ | Traction of an interface; initial stiffness, normal and shear | Pa; N/m³ | (R18.2), (R18.4) |
| $d$; $f$; $\rho$; $D$ | Damage; onset index; onset energy over toughness; share of the toughness spent (in R18) | – | (R18.5) to (R18.9) |
| $\psi, \psi_0$ | Stored energy of an interface, damaged and undamaged | J/m² | (R18.1) |
| $\lambda_c, \lambda_f$ | Length of the separation at onset and at failure (in R18) | m | (R18.8) |

## Bibliography

```{bibliography}
:all:
```
