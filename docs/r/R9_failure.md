# R9 · Failure criteria, strength ratio and exposure

## 1. Problem

Given the stress at a point of a ply in material axes (R8), decide how far the ply
is from first-ply failure, and by which mechanism. This document states each
failure criterion the package evaluates, derives its coefficients from the uniaxial
strengths, and derives the two measures that put the criteria on one scale: the
strength ratio along a proportional load path and its inverse, the exposure. It
ends with the stress gradient of the exposure, which a design sensitivity needs.

## 2. Definitions and assumptions

1. **Stress.** $\boldsymbol\sigma' = [\sigma_1, \sigma_2, \sigma_3, \tau_{23},
   \tau_{13}, \tau_{12}]^\mathsf{T}$ in material axes, Voigt order. A plane stress
   input $[\sigma_1, \sigma_2, \tau_{12}]$ is read with $\sigma_3 = \tau_{23} =
   \tau_{13} = 0$.
2. **Strengths.** Nine positive magnitudes: $X_t, X_c$ along the fibres; $Y_t,
   Y_c$ across them in the plane; $Z_t, Z_c$ through the thickness; $S_{12}$,
   $S_{13}$, $S_{23}$ in shear. By default $Z_t = Y_t$, $Z_c = Y_c$ and
   $S_{13} = S_{23} = S_{12}$ (transverse isotropy).
3. **Failure index.** Each criterion is a scalar function $I(\boldsymbol\sigma')$
   with $I < 1$ inside the failure surface and $I = 1$ on it.
4. **Proportional loading.** The stress grows as $\lambda\boldsymbol\sigma'$ with
   one load factor $\lambda > 0$, as it does in a linear analysis under one load
   case.
5. **Assumption.** Failure is first-ply failure at a point: there is no
   degradation after it and no averaging over a volume.

## 3. Derivation

### 3.1 Strength ratio and exposure

The strength ratio $R$ is the load factor that brings the stress to the failure
surface, and the exposure $f$ is its inverse:

\begin{equation*}
I(R\,\boldsymbol\sigma') = 1,\qquad f = \frac{1}{R},\qquad
\text{reserve factor} = R,\qquad \text{margin of safety} = R - 1 .
\tag{R9.1}
\end{equation*}

A zero stress state has $R = \infty$ and $f = 0$. Whatever the degree of $I$,
the exposure is positively homogeneous of degree one, $f(\lambda\boldsymbol\sigma')
= \lambda f(\boldsymbol\sigma')$, so exposures of different criteria compare on one
scale and scale with the load. The criteria of this document have one of three
forms along the load path:

- **Linear**, $I(\lambda\boldsymbol\sigma') = \lambda I$: then $f = I$.
- **Homogeneous quadratic**, $I(\lambda\boldsymbol\sigma') = \lambda^2 I$: then
  $f = \sqrt{I}$.
- **Quadratic with a linear part**, $I(\lambda\boldsymbol\sigma') = a\lambda^2 +
  b\lambda$ with $a \ge 0$: setting $\lambda = R$ and $I = 1$ gives $aR^2 + bR = 1$,
  whose positive root, inverted, is

\begin{equation*}
f = \tfrac12\left(b + \sqrt{b^2 + 4a}\right).
\tag{R9.2}
\end{equation*}

With $a = 0$ this is $f = \max(b, 0)$, and with $b = 0$ it is $\sqrt{a}$, so it
covers the two simpler forms.

### 3.2 Maximum stress

Each stress component is compared with its own strength, the normal ones by sign:

\begin{equation*}
I = \max\!\left(\frac{\langle\sigma_1\rangle_+}{X_t}, \frac{\langle-\sigma_1\rangle_+}{X_c},
\frac{\langle\sigma_2\rangle_+}{Y_t}, \frac{\langle-\sigma_2\rangle_+}{Y_c},
\frac{\langle\sigma_3\rangle_+}{Z_t}, \frac{\langle-\sigma_3\rangle_+}{Z_c},
\frac{|\tau_{23}|}{S_{23}}, \frac{|\tau_{13}|}{S_{13}}, \frac{|\tau_{12}|}{S_{12}}\right),
\tag{R9.3}
\end{equation*}

with $\langle x\rangle_+ = \max(x, 0)$. The index is linear, so $f = I$, and the
governing term names the mode. The same comparison in strains is Section 3.11.

### 3.3 Tsai–Hill

Hill's quadratic yield function for an orthotropic solid {cite:p}`hill1948`,
used as a failure criterion with sign-dependent strengths {cite:p}`azzi1965`, is

\begin{equation*}
I = g_1(\sigma_2 - \sigma_3)^2 + g_2(\sigma_3 - \sigma_1)^2 + g_3(\sigma_1 - \sigma_2)^2
+ \left(\frac{\tau_{23}}{S_{23}}\right)^2 + \left(\frac{\tau_{13}}{S_{13}}\right)^2
+ \left(\frac{\tau_{12}}{S_{12}}\right)^2 .
\tag{R9.4}
\end{equation*}

Let $X$ be $X_t$ or $X_c$ by the sign of $\sigma_1$, and $Y$ be $Y_t$ or $Y_c$ by
the sign of $\sigma_2 + \sigma_3$. Requiring $I = 1$ under $\sigma_1 = X$ alone, under
$\sigma_2 = Y$ alone and, with transverse isotropy, under $\sigma_3 = Y$ alone gives
$g_2 + g_3 = 1/X^2$, $g_1 + g_3 = 1/Y^2$ and $g_1 + g_2 = 1/Y^2$, so

\begin{equation*}
g_2 = g_3 = \frac{1}{2X^2},\qquad g_1 = \frac{1}{Y^2} - \frac{1}{2X^2}.
\tag{R9.5}
\end{equation*}

In plane stress (R9.4) becomes the familiar $(\sigma_1/X)^2 - \sigma_1\sigma_2/X^2 +
(\sigma_2/Y)^2 + (\tau_{12}/S_{12})^2$. Along a load path the signs do not change,
so $I$ is a homogeneous quadratic and $R = 1/\sqrt{I}$.

### 3.4 Tsai–Wu

The tensor polynomial criterion {cite:p}`tsai1971` is

\begin{equation*}
I = F_i\,\sigma_i + F_{ij}\,\sigma_i\sigma_j ,\qquad i, j = 1, \ldots, 6,
\tag{R9.6}
\end{equation*}

summed over repeated indices, with $\sigma_i$ the Voigt components of
$\boldsymbol\sigma'$. A shear strength does not depend on the sign of the shear
stress, so the linear shear terms and the normal–shear couplings vanish.
Uniaxial tension and compression to failure along axis 1 give $F_1X_t + F_{11}X_t^2
= 1$ and $-F_1X_c + F_{11}X_c^2 = 1$; solving these, and their counterparts on the
other axes,

\begin{equation*}
F_1 = \frac{1}{X_t} - \frac{1}{X_c},\quad F_{11} = \frac{1}{X_tX_c},\quad
F_2 = \frac{1}{Y_t} - \frac{1}{Y_c},\quad F_{22} = \frac{1}{Y_tY_c},\quad
F_3 = \frac{1}{Z_t} - \frac{1}{Z_c},\quad F_{33} = \frac{1}{Z_tZ_c},
\tag{R9.7}
\end{equation*}

and $F_{44} = 1/S_{23}^2$, $F_{55} = 1/S_{13}^2$, $F_{66} = 1/S_{12}^2$. The normal
interaction terms $F_{12}, F_{13}, F_{23}$ need a biaxial test, which is rarely
available; the `interaction` argument picks one of three closures:

- **Textbook (`"tsai-wu"`)**, $F_{ij} = -\tfrac12\sqrt{F_{ii}F_{jj}}$, which makes
  the quadratic form that of a von Mises criterion in scaled stresses
  {cite:p}`tsai1971`.
- **A number $f^*$ in $(-1, 1)$**, $F_{ij} = f^*\sqrt{F_{ii}F_{jj}}$ for every pair;
  the bound keeps the surface closed in plane stress; in 3D that needs $f^* \ge -\tfrac12$.
- **Hoffman (`"hoffman"`)** {cite:p}`hoffman1967`. Hoffman's criterion has the
  quadratic part $C_1(\sigma_2 - \sigma_3)^2 + C_2(\sigma_3 - \sigma_1)^2 +
  C_3(\sigma_1 - \sigma_2)^2$. Matching its $\sigma_1^2$, $\sigma_2^2$ and
  $\sigma_3^2$ coefficients to (R9.7) gives

\begin{equation*}
C_2 + C_3 = F_{11},\quad C_1 + C_3 = F_{22},\quad C_1 + C_2 = F_{33}
\;\Rightarrow\;
C_3 = \tfrac12(F_{11} + F_{22} - F_{33}),
\tag{R9.8}
\end{equation*}

  with $C_2 = F_{11} - C_3$ and $C_1 = F_{22} - C_3$, and its cross terms give
  $F_{12} = -C_3$, $F_{13} = -C_2$, $F_{23} = -C_1$. With the default
  $Z_t = Y_t$, $Z_c = Y_c$, $F_{33} = F_{22}$ and so $F_{12} = -1/(2X_tX_c)$.

The default closure is the textbook one, for consistency across the repositories
that use these criteria ([decision 0001](../decisions/0001-tsai-wu-default.md)).
Along a load path
(R9.6) has the third form of Section 3.1, with $a = F_{ij}\sigma_i\sigma_j$ and
$b = F_i\sigma_i$, so the exposure is (R9.2). Since $a \ge 0$ for a closed surface,
the root is real; the code clamps $a$ at zero, against round-off and for an open surface
(Section 6, item 12).

### 3.5 Hashin

{cite:t}`hashin1980` separates fibre and matrix failure. With the longitudinal
shear term $e_L = (\tau_{12}/S_{12})^2 + (\tau_{13}/S_{13})^2$, the transverse normal
stress $\sigma_n = \sigma_2 + \sigma_3$ and the transverse shear invariant
$\tau_T^2 = \tau_{23}^2 - \sigma_2\sigma_3$, the 3D modes are

\begin{equation*}
\begin{aligned}
I_{FT} &= \left(\frac{\sigma_1}{X_t}\right)^2 + e_L
  && \sigma_1 \ge 0, \\
I_{FC} &= \left(\frac{\sigma_1}{X_c}\right)^2 && \sigma_1 < 0, \\
I_{MT} &= \left(\frac{\sigma_n}{Y_t}\right)^2 + \frac{\tau_T^2}{S_{23}^2} + e_L
  && \sigma_n \ge 0, \\
I_{MC} &= \left[\left(\frac{Y_c}{2S_{23}}\right)^2 - 1\right]\frac{\sigma_n}{Y_c}
  + \frac{\sigma_n^2}{4S_{23}^2} + \frac{\tau_T^2}{S_{23}^2} + e_L
  && \sigma_n < 0 .
\end{aligned}
\tag{R9.9}
\end{equation*}

Hashin takes the ply as transversely isotropic, with one axial shear strength; here each
shear stress is divided by its own strength, which is the same for the default
$S_{13} = S_{12}$. $S_{23}$ plays the part of his transverse shear strength $S_T$. The plane
stress variant is (R9.9) with $\sigma_3 = \tau_{13} = \tau_{23} = 0$, and the 3D
variant of {py:class}`~laminate_constitutive_model.HashinCriterion` adds the
interlaminar mode (R9.10) with $Z = Z_t$ or $Z_c$ by the sign of $\sigma_3$ and
both signs of $\sigma_3$ counted. $I_{FT}$, $I_{FC}$ and $I_{MT}$ are homogeneous
quadratics. $I_{MC}$ has a linear part, so its exposure is (R9.2) with $b$ the
coefficient of $\sigma_n$. The criterion's strength ratio is the smallest of the
modes' strength ratios; its index is the largest mode index.

### 3.6 Delamination onset

The quadratic interlaminar criterion of {cite:t}`brewer1988` is

\begin{equation*}
I = \left(\frac{\langle\sigma_3\rangle_+}{Z_t}\right)^2
+ c\left(\frac{\langle-\sigma_3\rangle_+}{Z_c}\right)^2
+ \left(\frac{\tau_{13}}{S_{13}}\right)^2 + \left(\frac{\tau_{23}}{S_{23}}\right)^2 .
\tag{R9.10}
\end{equation*}

Only through-thickness tension opens an interface, so the compression weight $c$
is zero by default. $I$ is a homogeneous quadratic.

Compression also makes an interface stronger in shear, as friction would. Tests show a
rise close to linear under moderate compression {cite:p}`li2008,gan2013`, so with
$p = \langle-\sigma_3\rangle_+$ the shear strengths in (R9.10) become

\begin{equation*}
S_{13}(p) = S_{13} + \eta\,p,\qquad S_{23}(p) = S_{23} + \eta\,p .
\tag{R9.21}
\end{equation*}

The enhancement coefficient $\eta$ is a measured material property and is zero by
default. With $\eta p > 0$ the index is no longer homogeneous, because the strength grows
along the load path too. With $x = 1/R$, the condition $I(R\boldsymbol\sigma') = 1$ is

\begin{equation*}
\left(\frac{\tau_{13}}{xS_{13} + \eta p}\right)^2 + \left(\frac{\tau_{23}}{xS_{23} + \eta p}\right)^2
+ c\left(\frac{p}{xZ_c}\right)^2 = 1 .
\tag{R9.22}
\end{equation*}

Its left side falls as $x$ grows, so there is at most one positive root. With one shear
stress and $c = 0$ it gives $R = S/(|\tau| - \eta p)$. There is no root, and $R = \infty$, when
$c = 0$ and $\tau_{13}^2 + \tau_{23}^2 \le (\eta p)^2$: the strength then rises at least as fast as
the shear.

### 3.7 Puck

{cite:t}`puck2002` judges inter-fibre failure on an action plane parallel to the
fibres, whose normal makes the angle $\theta$ with axis 2 in the 2–3 plane. The
stresses on that plane are

\begin{equation*}
\begin{aligned}
\sigma_n(\theta) &= \sigma_2\cos^2\theta + \sigma_3\sin^2\theta + 2\tau_{23}\sin\theta\cos\theta, \\
\tau_{nt}(\theta) &= (\sigma_3 - \sigma_2)\sin\theta\cos\theta + \tau_{23}(\cos^2\theta - \sin^2\theta), \\
\tau_{n1}(\theta) &= \tau_{13}\sin\theta + \tau_{12}\cos\theta .
\end{aligned}
\tag{R9.11}
\end{equation*}

The action-plane resistances are $R_\perp^{+} = Y_t$, $R_{\perp\parallel} = S_{12}$
and

\begin{equation*}
R_{\perp\perp}^{A} = \frac{Y_c}{2\,(1 + p_{\perp\perp})},
\tag{R9.12}
\end{equation*}

and with $\cos^2\psi = \tau_{nt}^2/(\tau_{nt}^2 + \tau_{n1}^2)$ the inclination
parameters blend as $p^\pm/R = (p_{\perp\perp}/R_{\perp\perp}^A)\cos^2\psi +
(p_{\perp\parallel}^\pm/R_{\perp\parallel})\sin^2\psi$, where $p^+$ uses
$p_{\perp\parallel}^{+}$ and $p^-$ uses $p_{\perp\parallel}^{-}$; with no shear on the
plane, $\sin^2\psi = 1$. The inter-fibre exposure on the plane is

\begin{equation*}
f_{IFF}(\theta) =
\begin{cases}
\sqrt{\left[\left(\dfrac{1}{R_\perp^+} - \dfrac{p^+}{R}\right)\sigma_n\right]^2
 + \left(\dfrac{\tau_{nt}}{R_{\perp\perp}^A}\right)^2
 + \left(\dfrac{\tau_{n1}}{R_{\perp\parallel}}\right)^2} + \dfrac{p^+}{R}\,\sigma_n,
 & \sigma_n \ge 0, \\[2ex]
\sqrt{\left(\dfrac{\tau_{nt}}{R_{\perp\perp}^A}\right)^2
 + \left(\dfrac{\tau_{n1}}{R_{\perp\parallel}}\right)^2
 + \left(\dfrac{p^-}{R}\,\sigma_n\right)^2} + \dfrac{p^-}{R}\,\sigma_n,
 & \sigma_n < 0,
\end{cases}
\tag{R9.13}
\end{equation*}

which is already of degree one, so it is an exposure. The fracture plane is the
one that maximises it, $f_{IFF} = \max_\theta f_{IFF}(\theta)$, and fibre failure is
$f_{FF} = \sigma_1/X_t$ or $-\sigma_1/X_c$. The Puck exposure is
$\max(f_{FF}, f_{IFF})$. The inter-fibre modes are named as in plane stress: A
for $\sigma_n \ge 0$ on the fracture plane, B for compression on the plane at
$\theta = 0$, C for compression on an inclined plane.

### 3.8 Envelope

For an array of states, the envelope exposure is the largest of the maximum
stress, Tsai–Wu, Hashin and Puck exposures, and the margin of safety is $1/f - 1$
by (R9.1).

The Tsai–Wu interaction and Puck's inclination parameters are properties of a
material, like its strengths. A `MaterialStrength` carries all three, and every
exposure function takes it in place of the strengths alone.

### 3.9 Stress gradient of the exposure

Because $f$ has degree one, Euler's theorem gives, wherever $f$ is smooth,

\begin{equation*}
\frac{\partial f}{\partial\boldsymbol\sigma'}\cdot\boldsymbol\sigma' = f .
\tag{R9.14}
\end{equation*}

For Tsai–Wu, $f$ solves $f^2 - bf - a = 0$ with $a = \boldsymbol\sigma'\cdot
\mathbf{F}_2\boldsymbol\sigma'$ and $b = \mathbf{F}_1\cdot\boldsymbol\sigma'$, where
$\mathbf{F}_1 = [F_i]$ and $\mathbf{F}_2 = [F_{ij}]$. Differentiating,
$(2f - b)\,\mathrm{d}f = f\,\mathrm{d}b + \mathrm{d}a$, so

\begin{equation*}
\frac{\partial f}{\partial\boldsymbol\sigma'} =
\frac{f\,\mathbf{F}_1 + 2\,\mathbf{F}_2\boldsymbol\sigma'}{2f - b},\qquad
2f - b = \sqrt{b^2 + 4a} > 0 \text{ for } \boldsymbol\sigma' \ne \mathbf{0}.
\tag{R9.15}
\end{equation*}

The other criteria are maxima over modes, so their gradient is that of the
governing mode:

- **Maximum stress.** The gradient of the governing ratio in (R9.3): $1/X_t$,
  $-1/X_c$ and so on in the governing component, zero elsewhere.
- **Maximum strain.** The gradient of the governing strain ratio, (R9.20).
- **Hashin.** For a mode with $f = \sqrt{I}$, $\partial f/\partial\boldsymbol\sigma'
  = (\partial I/\partial\boldsymbol\sigma')/(2f)$; matrix compression, of the form
  (R9.2), is differentiated implicitly as in (R9.15), with $\mathbf{F}_1$ and
  $\mathbf{F}_2\boldsymbol\sigma'$ replaced by the gradients of its $b$ and $a/2$.
- **Puck.** $f_{IFF}$ is a maximum over $\theta$, and at the fracture angle
  $\theta^*$ the derivative $\partial f_{IFF}/\partial\theta$ vanishes. By the
  envelope theorem the gradient is therefore the partial derivative of (R9.13) at
  fixed $\theta = \theta^*$, taken through (R9.11) and the blend of the inclination
  parameters by the chain rule.

Each of these jumps where the governing mode, the sign of a stress or (Puck) the
fracture plane changes. The code returns, with each gradient, the relative gap in
exposure to the nearest such switch, so a caller can tell when a finite step would
cross one; maximum strain, which is not in `ply_exposure_gradients`, has no gap. A design sensitivity is then $\mathrm{d}f/\mathrm{d}p =
(\partial f/\partial\boldsymbol\sigma')\cdot(\mathrm{d}\boldsymbol\sigma'/\mathrm{d}p)$,
with the second factor from the section or shell model.

### 3.10 First-ply failure of a laminate

A laminate carries resultants $\mathbf{N}$, $\mathbf{M}$ and a hygrothermal state
that is set by the environment, not by the load. Scale the mechanical resultants by
$\lambda$ and keep the state fixed. By (R3.15) and (R8.2) the ply stress is linear
in the resultants, so at every point of every ply

\begin{equation*}
\boldsymbol\sigma'(\lambda) = \lambda\,\boldsymbol\sigma'_{m} + \boldsymbol\sigma'_{ht},
\tag{R9.16}
\end{equation*}

where $\boldsymbol\sigma'_m$ is the stress under $\mathbf{N}$, $\mathbf{M}$ alone and
$\boldsymbol\sigma'_{ht}$ the residual stress the state leaves in the unloaded
laminate. The load factor of a point is the smallest $\lambda \ge 0$ at which the
criterion reaches 1 there, and the first-ply failure load factor is the least over
the laminate:

\begin{equation*}
\lambda_{FPF} = \min_{k,\,z}\ \min\left\{\lambda \ge 0 : I\left(\lambda\boldsymbol\sigma'_m
+ \boldsymbol\sigma'_{ht}\right) \ge 1\right\},\qquad
\mathrm{MS} = \lambda_{FPF} - 1 .
\tag{R9.17}
\end{equation*}

$\mathrm{MS}$ is the margin of safety of the applied loads. Without a hygrothermal
state, $\boldsymbol\sigma'_{ht} = \mathbf{0}$ and the inner minimum is the strength
ratio $R$ of (R9.1). With one, $R$ of the total stress is not the answer, because
scaling the total stress would scale the residual stress too. For Tsai–Wu the
inner minimum is the positive root of
$a\lambda^2 + b\lambda + c = 0$ with $a = \boldsymbol\sigma_m'^\mathsf{T}\mathbf{F}_2\boldsymbol\sigma'_m$,
$b = \mathbf{F}_1\cdot\boldsymbol\sigma'_m + 2\boldsymbol\sigma_{ht}'^\mathsf{T}\mathbf{F}_2\boldsymbol\sigma'_m$ and
$c = \mathbf{F}_1\cdot\boldsymbol\sigma'_{ht} + \boldsymbol\sigma_{ht}'^\mathsf{T}\mathbf{F}_2\boldsymbol\sigma'_{ht} - 1$,
which is how {cite:t}`kaw2006` finds the first-ply failure of a cooled cross-ply.
The package solves every criterion the same way, by bisection on $\lambda$. As long as
no stress component changes sign, a closed built-in envelope bounds a convex set of
stresses, so on that part of the line (R9.16) the safe states form one interval. They need
not over the whole line: Hashin's fibre mode (R9.9) counts the shear stress for
$\sigma_1 \ge 0$ only, so a ply can fail before $\sigma_1$ falls through zero and be safe
again after it. The line is therefore split where a component changes sign, and the first
part that fails is bisected. A state that already fails at $\lambda = 0$ gives
$\lambda_{FPF} = 0$.

In a CLPT laminate the stress is linear in $z$ within a ply. For maximum stress and maximum strain the
largest exposure in a ply is therefore at a face; the quadratic criteria can peak
inside a ply only when the linear terms dominate, so the faces and the mid-plane of
each ply are sampled.

### 3.11 Maximum strain

Each strain component is compared with its own allowable. The strain that counts is
the one the stress causes, $\boldsymbol\varepsilon^{m\prime} = \mathbf{S}\boldsymbol\sigma'$
with $\mathbf{S}$ the ply's compliance (R1.2): a free thermal or moisture strain
loads nothing. Taking the ply as linear elastic to failure, the allowable strain is
the strength over the modulus, and since the modulus in component $i$ is $1/s_{ii}$, with
$s_{ij}$ the entries of $\mathbf{S}$ ($S_{12}$, $S_{13}$ and $S_{23}$ stay the shear strengths),

\begin{equation*}
\varepsilon^{u}_{1t} = \frac{X_t}{E_1},\quad
\varepsilon^{u}_{1c} = \frac{X_c}{E_1},\quad
\varepsilon^{u}_{2t} = \frac{Y_t}{E_2},\quad \ldots,\quad
\gamma^{u}_{12} = \frac{S_{12}}{G_{12}} .
\tag{R9.18}
\end{equation*}

Dividing each strain by its allowable gives the maximum stress index of an
equivalent stress:

\begin{equation*}
I = I_{\text{max stress}}(\tilde{\boldsymbol\sigma}),\qquad
\tilde{\boldsymbol\sigma} = \mathbf{P}\,\boldsymbol\sigma',\qquad
P_{ij} = \frac{s_{ij}}{s_{ii}},
\tag{R9.19}
\end{equation*}

with $I_{\text{max stress}}$ of (R9.3). For an orthotropic ply the in-plane terms are
$\tilde\sigma_1 = \sigma_1 - \nu_{12}\sigma_2 - \nu_{13}\sigma_3$ and $\tilde\sigma_2 =
\sigma_2 - \nu_{21}\sigma_1 - \nu_{23}\sigma_3$, and the shear terms are the shear
stresses themselves. The criterion therefore differs from maximum stress only by the
Poisson terms. The index is linear, so $f = I$, and the governing term names the
mode. The envelope is an intersection of half-spaces, so it is convex. By the
chain rule the gradient is

\begin{equation*}
\frac{\partial f}{\partial\boldsymbol\sigma'} = \mathbf{P}^\mathsf{T}\,
\frac{\partial f_{\text{max stress}}}{\partial\tilde{\boldsymbol\sigma}} .
\tag{R9.20}
\end{equation*}

**The through-thickness strain.** In plane stress $\varepsilon_3$ is not zero but the
Poisson strain $s_{31}\sigma_1 + s_{32}\sigma_2$. Under $\sigma_2 = -Y_c$ alone it is
$\nu_{23}Y_c/E_2$, which exceeds $Z_t/E_3$ for a typical ply because $Y_c$ is several
times $Z_t$, so checking it would fail the ply well below its measured strength $Y_c$.
By default the criterion therefore leaves $\varepsilon_3$ out (the third row of
$\mathbf{P}$ is zero), as the usual lamina form does {cite:p}`kaw2006`. With
`through_thickness=True` it is checked against $Z_t/E_3$ and $Z_c/E_3$.

## 4. Algorithm

**One state.** A criterion object takes one stress and the strengths, and returns
its index, its strength ratio, the governing mode and the index of each mode. The
strength ratio is $1/I$ for a linear index, $1/\sqrt{I}$ for a homogeneous
quadratic, and the positive root of $aR^2 + bR = 1$ otherwise. Hashin fits $a$ and
$b$ of each mode exactly from its index at $\lambda = 1$ and $\lambda = 2$, and
takes the smallest positive root over the modes. Delamination onset with $\eta p > 0$
solves (R9.22) by Newton steps from a lower bound of the root; the left side is convex,
so they rise to it without overshoot.

**Arrays of states.** The exposure functions take stresses of shape $(\ldots, 6)$
and return exposures of shape $(\ldots)$, with modes. Puck searches $\theta$ in 1°
steps over $[-90°, 90°)$, then refines the best step by a parabola through it and
its two neighbours, keeping the larger of the refined and the grid value.
The gradient functions return $\partial f/\partial\boldsymbol\sigma'$ in the same
Voigt order, zero for a zero state. Because the Puck gradient is only as accurate as
$\theta^*$, the Puck gradient first refines the angle by Newton steps on
$\partial f_{IFF}/\partial\theta = 0$, each limited to 1°, and evaluates the
exposure and the gradient there; that exposure can exceed the one from the search
alone by a small amount.

**First-ply failure.** Solve (R3.15) twice, for the mechanical resultants alone and
for the hygrothermal state alone, and recover the material-axis ply stresses of
each at the bottom, middle and top of every ply (R8). At each sample the load
factor is the strength ratio when there is no residual stress. Otherwise it is 0 if
the residual stress alone fails the ply; else the bracket $[0, \lambda]$ is doubled,
starting from the strength ratio of $\boldsymbol\sigma'_m$, until the far end fails,
and bisected to a relative width of $10^{-13}$. The criterion is then tested on both sides
of each sign change below that factor, and the first one that fails gives a new bracket. The smallest factor, its ply,
position, criterion and the mode at the failure stress are returned.

## 5. Implementation

| Result | Implemented in |
|---|---|
| (R9.1) | {py:class}`~laminate_constitutive_model.FailureResult` (`index`, `strength_ratio`, `mode`, `mode_indices`) |
| (R9.2) | `laminate_ply_exposure._quadratic_exposure` |
| (R9.3) | {py:class}`~laminate_constitutive_model.MaximumStressCriterion`, {py:func}`~laminate_constitutive_model.max_stress_exposure`, {py:func}`~laminate_constitutive_model.max_stress_mode_exposures` |
| (R9.4), (R9.5) | {py:class}`~laminate_constitutive_model.TsaiHillCriterion`, {py:func}`~laminate_constitutive_model.tsai_hill_exposure` |
| (R9.6)–(R9.8) | {py:class}`~laminate_constitutive_model.TsaiWuCriterion` and its {py:meth}`coefficients <laminate_constitutive_model.TsaiWuCriterion.coefficients>`, {py:func}`~laminate_constitutive_model.tsai_wu_exposure` |
| (R9.9) | {py:class}`~laminate_constitutive_model.HashinCriterion` (`"2d"`, `"3d"`), {py:func}`~laminate_constitutive_model.hashin_exposure`, {py:func}`~laminate_constitutive_model.hashin_mode_exposures` |
| (R9.10) | {py:class}`~laminate_constitutive_model.DelaminationOnsetCriterion` |
| (R9.21), (R9.22) | the same class with `shear_enhancement` |
| (R9.11)–(R9.13) | {py:func}`~laminate_constitutive_model.puck_exposure`, {py:class}`~laminate_constitutive_model.PuckCriterion`, {py:class}`~laminate_constitutive_model.PuckParameters` and its {py:meth}`R_TT <laminate_constitutive_model.PuckParameters.R_TT>` |
| Section 3.8 | {py:func}`~laminate_constitutive_model.ply_exposures`, {py:class}`~laminate_constitutive_model.MaterialStrength` |
| (R9.14), (R9.15), Section 3.9 | {py:func}`~laminate_constitutive_model.max_stress_exposure_gradient`, {py:func}`~laminate_constitutive_model.tsai_wu_exposure_gradient`, {py:func}`~laminate_constitutive_model.hashin_exposure_gradient`, {py:func}`~laminate_constitutive_model.puck_exposure_gradient`, and all four with their mode gaps in {py:func}`~laminate_constitutive_model.ply_exposure_gradients` |
| (R9.16), (R9.17) | {py:func}`~laminate_constitutive_model.first_ply_failure`, returning a {py:class}`~laminate_constitutive_model.FirstPlyFailure` (`load_factor`, `margin`, `ply_index`, `position`, `mode`) |
| (R9.18), (R9.19) | {py:class}`~laminate_constitutive_model.MaximumStrainCriterion`, {py:func}`~laminate_constitutive_model.max_strain_exposure` |
| (R9.20) | {py:func}`~laminate_constitutive_model.max_strain_exposure_gradient` |
| A ply's constants for a criterion | {py:meth}`~laminate_constitutive_model.FailureCriterion.for_material`, called for each ply by {py:func}`~laminate_constitutive_model.first_ply_failure` |
| Registry | {py:func}`~laminate_constitutive_model.create_criterion`, {py:func}`~laminate_constitutive_model.register_criterion`, {py:func}`~laminate_constitutive_model.available_criteria` |

## 6. Limits

1. **Index scales differ.** `FailureResult.index` is the criterion's own $I$:
   linear for maximum stress, maximum strain and Puck, quadratic for Tsai–Hill, Hashin and
   delamination onset, and neither for Tsai–Wu or for delamination onset with
   $\eta p > 0$. Compare criteria by
   `strength_ratio` or by exposure, not by index.
2. **Two Hashin forms.** `HashinCriterion("3d")` has the interlaminar mode (R9.10)
   with both signs of $\sigma_3$; `hashin_exposure` and so `ply_exposures` do not.
3. **Transverse isotropy in Tsai–Hill.** (R9.5) uses $Y$ for the through-thickness
   direction; $Z_t$ and $Z_c$ are not used.
4. **Strengths that Puck ignores.** Puck uses $Y_t$, $Y_c$ and $S_{12}$ as the
   action-plane resistances; $S_{13}$, $S_{23}$, $Z_t$ and $Z_c$ are not used, and
   fibre failure has no shear or $\sigma_2$ weakening. The default inclination
   parameters are glass–epoxy values.
5. **Search resolution.** The Puck fracture angle is found by a 1° grid and a
   parabolic refinement; a very sharp maximum may be underestimated slightly.
6. **Gradients at switches.** Only Tsai–Wu is smooth everywhere but the zero state.
   The other exposures are not differentiable where the governing mode, a stress
   sign or the Puck fracture plane changes; there the gradient is that of one side,
   and the mode gap is zero.
7. **Through-thickness stresses.** `ply_stress_strain` (R8) gives no $\sigma_3$, and
   the transverse shear stresses of R8 Section 3.5 are those of the kinematic theory. For
   delamination onset take the through-thickness stresses from the equilibrium
   recovery of R8 Section 3.7 (`interlaminar_stress`) or from R10.
8. **First-ply failure is in plane stress.** `first_ply_failure` uses the CLPT ply
   stresses of R8, so 3D criteria see $\sigma_3 = \tau_{23} = \tau_{13} = 0$ and
   delamination onset never governs. It predicts the first ply to fail, not the
   ultimate load; progressive failure is out of scope
   ([decision 0003](../decisions/0003-no-progressive-damage.md)).
9. **Maximum strain and $\sigma_3$.** By default $\varepsilon_3$ is not checked, so
   $\sigma_3$ enters only through its Poisson strains: a ply pulled apart through the
   thickness does not register at $Z_t$. For a 3D stress state set
   `through_thickness=True`, or add delamination onset. With it set, transverse
   compression below $Y_c$ fails the ply through its Poisson strain (Section 3.11).
10. **Linear to failure.** (R9.18) derives the strain allowables. A measured
   allowable, such as a shear strain of a ply that softens in shear, is used by
   giving a strength of modulus times allowable. `ply_exposures` and
   `ply_exposure_gradients` do not include maximum strain, because it needs the
   elastic constants too.
11. **Shear strength under compression.** (R9.21) has no upper limit, so it holds only
    over the compression that was tested. The strength ratio scales the compression with
    the shear. Under a fixed clamping stress use the index instead: with $c = 0$ the shear
    alone can grow by $1/\sqrt{I}$. One $\eta$ serves both shear directions. The interlaminar
    mode of `HashinCriterion("3d")` does not have this term.
12. **Open Tsai–Wu surfaces.** With `"hoffman"`, through-thickness strengths unlike the
    transverse ones can make the quadratic form of (R9.6) indefinite, in plane stress too:
    10 % on each of $Z_t$ and $Z_c$ is enough for T300/5208. A number $f^* < -\tfrac12$ does
    the same in 3D. The surface is then open. Where $a < 0$ the code uses $a = 0$, so
    $R = 1/b$ for $b > 0$. That is below the load factor at which $I = 1$, or finite where $I$
    never reaches 1, so it is conservative, and $I(R\boldsymbol\sigma') < 1$. The default
    interaction, and `"hoffman"` with the default $Z_t$ and $Z_c$, are not affected.

## 7. Verification

These results are checked by `tests/test_failure_criteria.py`,
`tests/test_ply_exposure.py`, `tests/test_exposure_gradients.py` and
`tests/test_laminate_analysis.py`; [V4](../v/V4_failure_criteria.md) and [V5](../v/V5_exposures.md) list each check with its measured error and tolerance.

| Result | Check | Test |
|---|---|---|
| (R9.3)–(R9.9) | each uniaxial strength gives $I = 1$ and $R = 1$ for every criterion | `test_uniaxial_strengths_give_unit_index` |
| (R9.1) | the stress scaled by $R$ lies on the failure surface | `test_strength_ratio_scales_to_failure_surface` |
| (R9.3) | the governing mode and its index | `test_max_stress_reports_governing_mode`, `test_max_stress_matches_the_criterion_index` |
| (R9.5) | the plane stress form of Tsai–Hill | `test_tsai_hill_reduces_to_plane_stress_form` |
| (R9.2), (R9.5) | the Tsai–Hill exposure is $1/R$ | `test_tsai_hill_is_the_inverse_strength_ratio` |
| (R9.3), (R9.9) | the largest mode exposure is the exposure, and a mode with the other stress sign is 0 | `test_modes_envelope_to_the_exposure` |
| (R9.8) | the Hoffman and textbook interaction terms | `test_hoffman_interaction_coefficient` |
| (R9.2) | the Tsai–Wu exposure is $1/R$ for each interaction | `test_tsai_wu_is_the_inverse_strength_ratio` |
| (R9.9) | the Hashin modes, the plane stress compression mode, and the array form | `test_hashin_mode_identification`, `test_hashin_2d_matrix_compression_formula`, `test_hashin_tension_modes_match_the_3d_criterion` |
| (R9.10) | compression is ignored by default and weighted by $c$ | `test_delamination_onset_ignores_compression_by_default` |
| (R9.21) | compression raises both shear strengths; no change in tension or with $\eta = 0$; measured strengths between two fitted end points | `test_shear_enhancement_raises_both_shear_strengths_under_compression`, `test_shear_enhancement_matches_measured_strengths` |
| (R9.22) | $R$ for one shear stress, no failure when the strength outgrows the shear, and $I(R\boldsymbol\sigma') = 1$ | `test_shear_enhancement_strength_ratio` |
| (R9.12), (R9.13) | Puck at the uniaxial strengths, mode B in plane stress, and mode C with its fracture angle under transverse compression | `test_puck_uniaxial_strengths`, `test_puck_plane_stress_mode_b_and_c` |
| (R9.3), (R9.5) | Kaw's published loads on a 60° lamina, by maximum stress and Tsai–Hill | `test_max_stress_matches_kaw_lamina`, `test_tsai_hill_matches_kaw_lamina` |
| (R9.9) | the matrix modes on a published envelope of E-glass/LY556 | `test_hashin_matrix_modes_match_nasa_envelope` |
| (R9.11)–(R9.13) | published exposures and fracture planes of three 3D states | `test_puck_matches_published_3d_states` |
| Section 3.1 | every exposure scales linearly with the load | `test_exposures_scale_linearly_with_load` |
| Section 3.8 | regression against stored exposures, modes and fracture angles of eight 3D states (from 1d-fem's ply failure module) | `test_matches_onedfem_reference` |
| (R9.14) | Euler's identity for every gradient | `test_euler_identity`, `test_euler_identity_hashin_puck` |
| (R9.15), Section 3.9 | the gradients against central differences | `test_tsai_wu_gradient_matches_central_differences`, `test_max_stress_gradient_matches_central_differences`, `test_hashin_gradient_matches_central_differences_within_a_mode`, `test_puck_gradient_matches_central_differences` |
| (R9.17) | Kaw's Tsai–Wu first-ply failure of a $[0/90/0]$ cooled by 75 K under $N_x$ | `test_first_ply_failure_of_kaw_laminate` |
| (R9.16), (R9.17) | without a state it is the least strength ratio; with one, the Tsai–Wu quadratic root; only the mechanical part scales | `test_first_ply_failure_without_state_is_the_least_strength_ratio`, `test_first_ply_failure_with_bisection_matches_tsai_wu_quadratic`, `test_first_ply_failure_scales_mechanical_load_only` |
| (R9.17) | a unidirectional laminate fails at $X_t h$ in tension and $X h^2/6$ in bending | `test_first_ply_failure_of_unidirectional_ply_is_fibre_strength`, `test_first_ply_failure_under_bending` |
| Section 3.9 | the Puck gradient at a fixed angle is exact; the gaps flag a switch | `test_puck_iff_gradient_at_fixed_angle_is_exact`, `test_mode_gap_detects_a_tie`, `test_hashin_gap_flags_the_fibre_sign_switch` |

| (R9.18), (R9.19) | each strain allowable, applied as a pure strain, gives $I = 1$ and its own mode | `test_max_strain_gives_unit_index_at_each_strain_allowable` |
| (R9.19) | Kaw's 30° glass/epoxy lamina fails at $S = 21.66$ MPa in transverse compression | `test_max_strain_matches_kaw_example` |
| (R9.19) | $\varepsilon_3$ is left out by default; the array form equals the index | `test_max_strain_leaves_out_the_poisson_strain_through_the_thickness`, `test_max_strain_matches_the_criterion_index` |
| (R9.17), (R9.19) | first-ply $N_x$ of $[0/45/-45/90]_s$ against the invariants; a carbon/glass hybrid uses each ply's constants; a free thermal strain does not count | `test_first_ply_failure_under_max_strain_matches_hand_calculation`, `test_max_strain_uses_each_plys_own_constants`, `test_max_strain_ignores_the_free_thermal_strain` |
| (R9.20) | the gradient against central differences, and Euler's identity | `test_max_strain_gradient_matches_central_differences` |

## 8. References

Cited above: {cite:t}`hill1948` and {cite:t}`azzi1965` for Tsai–Hill;
{cite:t}`tsai1971` for the tensor polynomial; {cite:t}`hoffman1967` for its
interaction terms; {cite:t}`hashin1980`; {cite:t}`brewer1988` for delamination
onset; {cite:t}`li2008` and {cite:t}`gan2013` for the shear strength under compression;
{cite:t}`puck2002` for the action-plane criterion; {cite:t}`kaw2006` for maximum
strain and for the first-ply failure of a thermally loaded laminate. Full entries are in the
[bibliography](R0_notation.md#bibliography).
