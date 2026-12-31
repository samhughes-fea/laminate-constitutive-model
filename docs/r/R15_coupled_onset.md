# R15 · Onset of an edge delamination by strength and energy

## 1. Problem

Neither a strength nor a toughness alone tells when a delamination starts at a sound free
edge. The elastic stress there is singular, so it exceeds any strength at once; and a
delamination of no length releases no energy (R14), so it never pays for its faces. R13
averages the stress over a distance that must be fitted to onset tests, and that distance is not the same for
every ply thickness and layup.

{cite:t}`leguillon2002` proposed that a crack appears at once over a finite length, and only
when both conditions hold over that length. The length follows from the strength, the
toughness and the stiffnesses.

Given a laminate, its strain near the edge, the interlaminar strengths and the toughness,
this document derives the load at which a delamination starts and its first length.

## 2. Definitions and assumptions

1. Axes, laminate and edge are those of R13, the delamination that of R14, with their
   assumptions E1 to E4 and D1 to D4. In particular the strain along the edge does not
   change while the delamination appears.
2. **Load factor.** The strain and the temperature or moisture state are multiplied together
   by one factor $R$. Stresses go with $R$ and energies with $R^2$.
3. **Assumption C1, sudden onset.** The delamination appears over $0 < n < s$ at once, along the whole
   edge.
4. **Assumption C2.** The stress condition uses the stress of the sound edge.

## 3. Derivation

### 3.1 The stress condition

Let $R_\sigma(n)$ be the strength ratio at the distance $n$ from the edge: the factor at which
the criterion, by default (R13.10), reaches 1 for the point stress (R13.8). The strength must be exceeded all along the
length:

\begin{equation*}
R_\sigma^*(s) = \max_{0 < n \le s} R_\sigma(n) .
\tag{R15.1}
\end{equation*}

It rises with $s$, because the stress falls away from the edge. The alternative of finite
fracture mechanics {cite:p}`cornetti2006` puts the average over $s$ (R13.9) in place of the
point stress, and needs no maximum.

### 3.2 The energy condition

A delamination that appears at once over $s$ releases the energy that growth from nothing to
$s$ would. Per unit area, and by mode, that is the mean of (R14.8),

\begin{equation*}
\bar G_m(s) = \frac{1}{s}\int_0^s G_m(a)\,\mathrm{d}a,\qquad m = \mathrm{I}, \mathrm{II}, \mathrm{III}.
\tag{R15.2}
\end{equation*}

It must equal the toughness (R14.10) at its own shear share, so with
$\bar B = (\bar G_\mathrm{II} + \bar G_\mathrm{III})/\bar G$ and $\bar G$ the sum,

\begin{equation*}
R_G(s) = \sqrt{\frac{G_c\big(\bar B(s)\big)}{\bar G(s)}} .
\tag{R15.3}
\end{equation*}

The total $\bar G$ is a difference of two energies and involves no choice. The split does.
Averaging each mode over the length, as {cite:t}`burhan2025` do, keeps the meaning of the modes at
the front. The other candidate, the opening of the final delamination against the stress it removes, gives
the same total but drifts towards shear as $s$ grows. When several interfaces $j$
delaminate together, both sides are sums over them, and each interface pays the toughness of its own mode ratio:
$R_G^2 = \sum_j G_c(\bar B_j) / \sum_j \bar G_j$.

### 3.3 Onset

The delamination appears at the lowest load for which some length meets both conditions:

\begin{equation*}
R = \min_s\ \max\big(R_\sigma^*(s),\ R_G(s)\big) .
\tag{R15.4}
\end{equation*}

Usually this is where the two curves cross. If $R_G$ has its lowest point where the strength
is already exceeded, onset is there and the energy alone decides.

### 3.4 Thin and thick plies

Scale all plies by one factor, with thickness $h$. The stress at $n/h$ does not change and $\bar G$ at
$s/h$ is proportional to $h$. For thin plies energy is scarce, so it governs: $s/h$ is fixed and

\begin{equation*}
R \propto h^{-1/2} .
\tag{R15.5}
\end{equation*}

For thick plies $s/h$ becomes small and only the singular stress $\sigma \propto (n/h)^{-\lambda}$
matters. Then $\bar G \propto h\,(s/h)^{1 - 2\lambda}$, both conditions are power laws, and

\begin{equation*}
s \to \text{constant},\qquad R \propto h^{-\lambda} .
\tag{R15.6}
\end{equation*}

With $\lambda = 0.17$ for ±45 carbon/epoxy {cite:p}`raju1980`, thick plies lose strength with thickness far more slowly
than thin ones. The energy
release rate of a long delamination alone would give (R15.5) at every thickness.

## 4. Algorithm

1. Solve the sound edge (R13) and the parts of the split laminate (R14), once.
2. Take trial lengths from a quarter of the smallest element to six boundary-layer lengths (R13.6),
   each at most 1.35 times the last.
3. At each length evaluate $R_\sigma$ and (R15.1), and join the two sides of the front at that length
   to get $G_m$. The closure length is the caller's, or the trial length where that is shorter.
4. Integrate (R15.2) by the trapezoidal rule, with a power law through the first two points below the shortest length.
5. Find (R15.4) with both curves linear in $\log R$ against $\log s$ between trial lengths.
6. Stop if the length found is shorter than the smallest element.

## 5. Implementation

| Result | Implemented in |
|---|---|
| (R15.1) to (R15.4) | {py:func}`~laminate_constitutive_model.coupled_delamination_onset` |
| Load factor, length, mode ratio, both curves | {py:class}`~laminate_constitutive_model.CoupledOnset` |

## 6. Limits

1. **Load factor.** The whole state is scaled, cooling included. For a fixed cooling and a growing
   strain, repeat the call with larger strain until the ratio is 1.
2. **Strengths.** The interlaminar strengths should come from tests without a singularity. The default
   criterion ignores compression; its option for raising the shear strength under compression applies
   here too.
3. **Contact.** Where the faces would pass through each other the energy is not to be trusted; `overlap` marks this
   (R14, Section 6).
4. **Interfaces.** Each call checks the interfaces it is given. Check all that can delaminate, and the
   mirror-image pair of a symmetric laminate both alone and together.
5. **Accuracy.** Going from 4 to 8 elements per ply changes the load by under 0.6 % and the length by
   under 1 % in [45/−45]s, [30/−60/90/0] and [0/90]s laminates of 0.125 mm plies; the step between trial lengths adds up to
   0.8 % for plies of 0.02 to 0.2 mm, and up to 1.3 % at the mid-plane of a symmetric laminate of thinner ones, where
   the peel stress falls to zero soon after the onset length. Its error raises the load. Thick plies need more elements, because their first length is a small part of a ply.
6. **Cost.** About 25 solutions at a finite length: 0.5 s for 4 plies and 3 to 4 s for 10.
7. **No measured load is compared yet.** The criterion has been compared with onset tests of
   angle-ply laminates by {cite:t}`martin2010`; this implementation has not.

## 7. Verification

The measured errors are in [V11](../v/V11_coupled_onset.md); the tests are in
`tests/test_edge_onset.py`.

| Result | Check | Test |
|---|---|---|
| (R15.2), (R15.3) | the work of the opening against the stress removed | `test_energy_condition_is_an_energy_balance` |
| (R15.3), unlike interfaces | the energy of each interface, integrated along the growth | `test_unlike_interfaces_pay_their_own_toughness` |
| (R15.4) | both conditions met, and nowhere at a lower load | `test_onset_meets_both_conditions` |
| (R15.5) | thickness 1 and 10 µm | `test_thin_plies_are_governed_by_energy` |
| (R15.6) | the exponent of $\bar G$; the trend of $R$ | `test_short_delaminations_release_energy_as_the_singularity_says`, `test_thick_plies_approach_the_strength_of_the_singularity` |
| Load factor | proportional loading | `test_load_scales_the_ratio` |
| Mirror images | the two interfaces of a symmetric laminate | `test_mirror_images_agree` |
| Averaged stress | a longer length and a lower load than the point stress | `test_averaged_stress_is_met_over_a_longer_length` |
| Refinement | 4 against 8 elements per ply | `test_converges` |
| No edge field, compression | no onset | `test_nothing_starts_without_an_edge_field`, `test_compressed_interface_is_flagged` |

## 8. References

Cited above: {cite:t}`leguillon2002` for the criterion; {cite:t}`cornetti2006` for the averaged form;
{cite:t}`martin2010` and {cite:t}`burhan2025` for free edges; {cite:t}`raju1980` for the singularity. Full entries are in
the [bibliography](R0_notation.md#bibliography).
