# R18 · Cohesive law of a ply interface

## 1. Problem

The strength check of R13 says where a delamination may start, and the energy release rate of
R14 whether one that exists grows. A cohesive law does both at one point of an interface: it gives
the traction $\mathbf{T}$ for a separation $\boldsymbol\delta$ of the two faces, reaches the strength,
then softens to zero over a distance that makes the work done equal the toughness $G_c$.

Given the pure-mode toughnesses, two interlaminar strengths and a stiffness, this document derives
the traction, the damage and the tangent stiffness for any separation and any damage reached before.
It is a law at a point: cohesive elements and the growth of a delamination through a structure are for
a finite-element code ([decision 0006](../decisions/0006-cohesive-law.md)).

## 2. Definitions and assumptions

1. **Separation.** $\boldsymbol\delta = [\delta_1, \delta_2, \delta_n]$ is the displacement of the upper
   face from the lower: two sliding components in the interface, then the opening, positive apart.
   $\delta_s = (\delta_1^2 + \delta_2^2)^{1/2}$, and $\langle x \rangle = \max(x, 0)$.
2. **Assumption C1, no thickness.** The interface is a surface. Its initial stiffness $K_n$ stands for
   a perfect bond, and is a numerical choice rather than a property.
3. **Assumption C2, one damage variable.** A single $d$, from 0 to 1, reduces the stiffness of all
   components, and never decreases.
4. **Assumption C3, one shear strength.** The strength $S$ and the toughness $G_{\mathrm{II}c}$ are the
   same in every direction of the interface, so mode III counts as shear, as in (R14.9).
5. **Assumption C4, contact.** Compression neither damages the interface nor is reduced by damage.
   There is no friction.
6. **Assumption C5, linear softening.** At a fixed mode ratio the traction falls linearly with the
   separation.
7. **Assumption C6, rate.** The law depends on the separation reached, not on speed or on the number
   of cycles.

## 3. Derivation

### 3.1 Traction and stored energy

With $K_s$ the initial shear stiffness, the energy stored in a unit area is

\begin{equation*}
\psi = (1 - d)\,\psi_0 + \tfrac{1}{2}K_n\langle -\delta_n\rangle^2,\qquad
\psi_0 = \tfrac{1}{2}K_s\delta_s^2 + \tfrac{1}{2}K_n\langle\delta_n\rangle^2 .
\tag{R18.1}
\end{equation*}

The traction is its derivative at constant damage:

\begin{equation*}
T_{1,2} = (1-d)K_s\,\delta_{1,2},\qquad
T_n = (1-d)K_n\langle\delta_n\rangle - K_n\langle-\delta_n\rangle .
\tag{R18.2}
\end{equation*}

What is not stored is dissipated at the rate $\psi_0\,\dot d$, which is never negative, because
$\psi_0 \ge 0$ and $d$ never falls. No path, whatever its changes of mode, returns energy that was spent.

### 3.2 Mode ratio

The share of shear in $\psi_0$ is the mode ratio

\begin{equation*}
B = \frac{K_s\delta_s^2}{K_s\delta_s^2 + K_n\langle\delta_n\rangle^2} .
\tag{R18.3}
\end{equation*}

At a fixed direction of $\boldsymbol\delta$ it is also the share of shear in the work done, since both
components keep their proportion as $d$ grows. It is therefore the $B$ of (R14.9) at which the
toughness is to be read.

### 3.3 Shear stiffness

The elastic energy at the strength is $Z_t^2/2K_n$ in opening and $S^2/2K_s$ in sliding. Take
$K_s$ so that both are the same fraction of their toughness {cite:p}`davila2018`:

\begin{equation*}
K_s = K_n\,\frac{G_{\mathrm{I}c}}{G_{\mathrm{II}c}}\left(\frac{S}{Z_t}\right)^2 .
\tag{R18.4}
\end{equation*}

Then a given damage means the same fraction of the energy spent in either pure mode, which
Section 3.6 uses. Free choice of $K_s$ would lose this.

### 3.4 Onset

Damage starts when the elastic tractions meet the quadratic criterion of
{cite:t}`camanho2002`, the one of the delamination onset criterion in [R9](R9_failure.md):

\begin{equation*}
f^2 = \left(\frac{K_n\langle\delta_n\rangle}{Z_t}\right)^2 + \left(\frac{K_s\delta_s}{S}\right)^2 = 1 .
\tag{R18.5}
\end{equation*}

Write $\psi_0 = \psi_0[(1-B) + B]$: the opening part gives $(K_n\langle\delta_n\rangle/Z_t)^2 =
2K_n(1-B)\psi_0/Z_t^2$, and the shear part likewise. With (R18.4), the energy at $f = 1$ as a fraction of
the toughness $G_c(B)$ of (R14.10) is

\begin{equation*}
\rho(B) = \frac{\psi_0|_{f=1}}{G_c(B)}
= \frac{Z_t^2}{2K_nG_{\mathrm{I}c}}
\left[\left(\frac{1-B}{G_{\mathrm{I}c}} + \frac{B}{G_{\mathrm{II}c}}\right)G_c(B)\right]^{-1} .
\tag{R18.6}
\end{equation*}

The bracket is 1 at $B = 0$ and $B = 1$. The interface can soften only if $\rho < 1$ at every $B$, which
sets the lowest stiffness the law accepts.

### 3.5 Damage

At a fixed mode ratio let $\lambda = |\boldsymbol\delta|$, with $\lambda_c$ at onset and $\lambda_f$ at
separation. The triangle under the curve has the area $G_c = \tfrac{1}{2}T_c\lambda_f$, its elastic part up to
$\lambda_c$ has $\tfrac{1}{2}T_c\lambda_c = \rho G_c$, so $\lambda_c/\lambda_f = \rho$. A traction that falls
linearly from $\lambda_c$ to $\lambda_f$ needs $(1-d)\lambda = \lambda_c(\lambda_f-\lambda)/(\lambda_f-\lambda_c)$.
As $f = \lambda/\lambda_c$, this and the irreversibility of C2 give

\begin{equation*}
d = \max\left(d_\text{before},\ \min\left(1,\ \frac{1 - 1/f}{1 - \rho(B)}\right)\right)
\quad\text{for } f > 1 .
\tag{R18.7}
\end{equation*}

The two lengths follow from $\psi_0 = \rho G_c$ at onset:

\begin{equation*}
\lambda_c = \left[2\rho G_c\left(\frac{1-B}{K_n} + \frac{B}{K_s}\right)\right]^{1/2},\qquad
\lambda_f = \frac{\lambda_c}{\rho} .
\tag{R18.8}
\end{equation*}

In pure opening they are $Z_t/K_n$ and $2G_{\mathrm{I}c}/Z_t$; in pure sliding $S/K_s$ and $2G_{\mathrm{II}c}/S$. The
separation at failure does not depend on the stiffness.

### 3.6 Energy spent when the mode changes

Loading at a fixed $B$ up to a damage $d$ and unloading again spends the share

\begin{equation*}
D(d, B) = \frac{\rho\,d}{1 - d\,(1-\rho)}
\tag{R18.9}
\end{equation*}

of $G_c(B)$. If the mode ratio changes from $B_1$ to $B_2$ at a damage $d$, the total is
$G_c(B_1)D(d,B_1) + G_c(B_2)[1 - D(d,B_2)]$. Where $\rho(B_1) = \rho(B_2)$, the two shares are equal and the
total is the mean of the two toughnesses weighted by the share spent in each mode. Condition (R18.4) gives
this for a change between pure opening and pure sliding. It does not hold exactly through a mixed ratio;
see Section 6.

### 3.7 Tangent

While the damage does not grow, the tangent is the diagonal secant stiffness of (R18.2). While it grows,

\begin{equation*}
\begin{gathered}
\frac{\partial T_i}{\partial\delta_j} = (1-d)K_i\,\delta_{ij} - K_i\delta_i^{+}\,\frac{\partial d}{\partial\delta_j}, \\
\frac{\partial d}{\partial\delta_j} = \frac{1}{f^2(1-\rho)}\frac{\partial f}{\partial\delta_j}
+ \frac{1 - 1/f}{(1-\rho)^2}\,\frac{\mathrm{d}\rho}{\mathrm{d}B}\,\frac{\partial B}{\partial\delta_j},
\end{gathered}
\tag{R18.10}
\end{equation*}

where $\delta_{ij}$ is the Kronecker delta, $\boldsymbol\delta^{+} = [\delta_1, \delta_2, \langle\delta_n\rangle]$, and
a component in compression keeps its full stiffness. The derivatives of $f$, $B$ and $\rho$ are those of
(R18.5), (R18.3) and (R18.6). The tangent is not symmetric when the damage grows under
mixed modes, so an implicit solver needs an unsymmetric factorisation or accepts slower convergence.

## 4. Algorithm

1. When the law is built, find the largest $\rho$ over 1001 mode ratios and stop if it reaches 1.
2. Scale each component by its onset separation; $f$ is the length of the scaled vector (R18.5).
3. Find $B$ and $\rho$ from its direction (R18.3), (R18.6). With nothing open or sliding, $B = 0$.
4. Update the damage (R18.7), then the traction (R18.2) and the tangent (R18.10).

All steps work on arrays of points. The caller stores $d$, and in an implicit solver passes the value of
the last converged step, not of the last iteration.

## 5. Implementation

| Result | Implemented in |
|---|---|
| (R18.2), (R18.3), (R18.5), (R18.7), (R18.10) | {py:meth}`CohesiveLaw.evaluate <laminate_constitutive_model.CohesiveLaw.evaluate>` |
| (R18.4) | {py:attr}`CohesiveLaw.shear_stiffness <laminate_constitutive_model.CohesiveLaw.shear_stiffness>` |
| (R18.6), the lowest stiffness | {py:class}`~laminate_constitutive_model.CohesiveLaw`, on construction |
| (R18.8) | {py:meth}`CohesiveLaw.separations <laminate_constitutive_model.CohesiveLaw.separations>` |
| (R14.10) | {py:func}`~laminate_constitutive_model.benzeggagh_kenane` |

## 6. Limits

1. **Changes of mode through a mixed ratio.** {cite:t}`turon2006` keep $\rho$ the same at every $B$ by giving
   the onset the shape of the Benzeggagh–Kenane law. Here the onset is the quadratic criterion,
   which other parts of this package and {cite:t}`harper2015` use, so $\rho$ varies between the pure modes. The energy at a
   fixed mode ratio is still exact, and none is ever returned, but after a change of ratio the total departs from
   the weighted mean of Section 3.6. The largest departures over all pairs of ratios and all damages, for
   $Z_t$ = 45 MPa and $S$ = 75 MPa, are:

   | $G_{\mathrm{I}c}$, $G_{\mathrm{II}c}$ [J/m²], $\eta$ | From the weighted mean | Outside the range of the two toughnesses |
   |---|---|---|
   | 212.5, 1150, 1.12 | 27 % | 3.5 % |
   | 200, 900, 0.8 | 26 % | 4.7 % |
   | 240, 740, 2.1 | 4.9 % | 0.7 % |
   | 277, 788, 1.63 | 4.4 % | 0.1 % |

   They barely change with the stiffness. The worst case for the first row opens the interface first,
   then loads it at $B$ = 0.61.
2. **Stiffness.** Too low a $K_n$ softens the laminate; too high a one spoils the conditioning of a solver
   and makes the traction oscillate. The choice depends on the elements, so none is recommended here.
3. **Strengths and mesh.** The softening length ahead of a front must span several elements. A coarser mesh
   needs a lower strength or another formulation, which belongs with the elements.
4. **Shear stiffness.** (R18.4) makes the sliding stiffness differ from $K_n$. Published analyses that use
   one stiffness for both have another separation at onset in sliding; the strength, the toughness and
   the separation at failure are the same.
5. **Not covered.** Fibre bridging, which would need a second softening branch; friction; a shear strength
   raised by compression (R9 Section 3.6); different strengths along and across the fibres; rate and fatigue
   ([decision 0002](../decisions/0002-no-fatigue.md)).
6. **Tangent next to pure opening.** For $\eta < 1$ the derivative of $\rho$ with $B$ is unbounded at
   $B = 0$. For $\eta = 0.5$ the tangent then jumps there, and for a smaller exponent it is unbounded; at $B = 0$ exactly the term is set to zero.

## 7. Verification

The measured errors are in [V14](../v/V14_cohesive_law.md); the tests are in `tests/test_cohesive.py`.

| Result | Check | Test |
|---|---|---|
| (R18.6) to (R18.8) | energy enclosed at eleven mode ratios, three materials | `test_enclosed_energy_is_the_toughness` |
| (R18.4), (R18.8) | pure modes of {cite:t}`harper2015` | `test_pure_modes_match_harper_and_hallett` |
| (R18.5) | the delamination onset criterion | `test_onset_is_the_quadratic_criterion` |
| (R18.7) | linear softening; the same in every direction of the interface | `test_softening_is_linear_and_isotropic_in_the_plane` |
| C2 | unloading to the origin; random paths | `test_unloading_returns_to_the_origin`, `test_damage_never_falls_on_a_random_path` |
| (R18.9) | opening, then sliding, by the work done | `test_switching_pure_modes_costs_the_weighted_toughness` |
| Limit 1 | the worst case of the first row | `test_passing_through_a_mixed_ratio_misses_the_weighted_toughness` |
| Dissipation | paths through every mode ratio | `test_changing_the_mix_never_returns_energy` |
| C4 | compression, sound and separated | `test_compression_is_elastic_even_when_separated`, `test_compression_does_not_change_the_shear` |
| (R18.10) | central differences | `test_tangent_matches_central_differences` |

## 8. References

Cited above: {cite:t}`camanho2002` for the quadratic onset with a mixed-mode toughness;
{cite:t}`turon2006` for the condition on changes of mode; {cite:t}`davila2018` for the shear stiffness
(his Eq. 15); {cite:t}`benzeggagh1996` for the toughness; {cite:t}`harper2015` for the constants of the check.
Full entries are in the [bibliography](R0_notation.md#bibliography).
