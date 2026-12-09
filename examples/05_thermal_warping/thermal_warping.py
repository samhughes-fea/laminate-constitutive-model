"""Thermal warping of an unsymmetric cross-ply laminate after cure.

A [0_4/90_4] T300/5208 laminate is cured flat and cooled by 150 K. The 0° half
shrinks little along x and a lot along y; the 90° half does the opposite. Bonded
together, they bend in opposite senses about the two axes: the plate becomes a
saddle. A symmetric [0_2/90_2]s laminate of the same plies stays flat.

* Left, the out-of-plane shape of a 150 mm square plate after cool-down (CLPT).
* Right, the curvature against moisture uptake at the same cool-down: swelling of
  the matrix works against thermal shrinkage and takes most of the warp out.

The script ends with a reference check of the curvature against the closed form of
a two-layer cross-ply.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from _shared.checks import reference_check
from _shared.plotting import DIVERGING, SERIES, TEXT_SECONDARY, plt, save
from laminate_constitutive_model import (
    HygrothermalState,
    Laminate,
    create_default_library,
    integrate_abd,
    laminate_compliance,
    solve_strains,
)

PLY_T = 0.125e-3
UNSYMMETRIC = [0] * 4 + [90] * 4
SYMMETRIC = [0, 0, 90, 90, 90, 90, 0, 0]
DELTA_T = -150.0  # cure temperature to room temperature [K]
SIDE = 0.150  # plate size for the shape plot [m]


def closed_form_curvature(card, t, delta_t, delta_m=0.0):
    """kappa_x of [0_n/90_n], each half of thickness t, by hand from (R1.17) and (R7).

    By symmetry eps0_x = eps0_y = e and kappa_x = -kappa_y = k, so the ABD system
    reduces to two equations in e and k.
    """
    el, ht = card.elastic, card.hygrothermal
    d = 1.0 - el.v12 * el.v12 * el.E2 / el.E1
    Q11, Q22, Q12 = el.E1 / d, el.E2 / d, el.v12 * el.E2 / d
    e1 = ht.alpha1 * delta_t + ht.beta1 * delta_m  # free strain along the fibres
    e2 = ht.alpha2 * delta_t + ht.beta2 * delta_m  # and across them
    a, b = Q11 * e1 + Q12 * e2, Q12 * e1 + Q22 * e2  # Q e_free of the 0° ply, [x, y]
    N_T = t * (a + b)
    M_T = 0.5 * t * t * (b - a)
    system = np.array([[t * (Q11 + Q22 + 2 * Q12), 0.5 * t * t * (Q22 - Q11)],
                       [0.5 * t * t * (Q22 - Q11), t**3 / 3.0 * (Q11 + Q22 - 2 * Q12)]])
    _, k = np.linalg.solve(system, [N_T, M_T])
    return k


def main():
    card = create_default_library().get("T300/5208")
    unsym = Laminate.from_angles(card, UNSYMMETRIC, PLY_T)
    sym = Laminate.from_angles(card, SYMMETRIC, PLY_T)
    _, kappa = solve_strains(unsym, state=HygrothermalState(delta_temperature=DELTA_T))
    _, kappa_sym = solve_strains(sym, state=HygrothermalState(delta_temperature=DELTA_T))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), gridspec_kw={"width_ratios": [1.0, 1.2]})
    x = np.linspace(-SIDE / 2, SIDE / 2, 121)
    X, Y = np.meshgrid(x, x)
    W = -0.5 * (kappa[0] * X**2 + kappa[1] * Y**2 + kappa[2] * X * Y) * 1e3  # mm
    lim = np.abs(W).max()
    im = ax1.contourf(X * 1e3, Y * 1e3, W, levels=np.linspace(-lim, lim, 17), cmap=DIVERGING)
    ax1.contour(X * 1e3, Y * 1e3, W, levels=[0.0], colors=TEXT_SECONDARY, linewidths=0.8)
    fig.colorbar(im, ax=ax1, label="w [mm]", shrink=0.85)
    ax1.set_aspect("equal")
    ax1.grid(False)
    ax1.set_xlabel("x, along the 0° fibres [mm]")
    ax1.set_ylabel("y [mm]")
    ax1.set_title(f"[0₄/90₄] after ΔT = {DELTA_T:.0f} K: a saddle")

    moisture = np.linspace(0.0, 0.008, 33)
    for lam, name, style in ((unsym, "[0₄/90₄]", dict(color=SERIES[0])),
                             (sym, "[0₂/90₂]s", dict(color=SERIES[1], ls=(0, (5, 2))))):
        k = [solve_strains(lam, state=HygrothermalState(delta_temperature=DELTA_T, delta_moisture=m))[1][0]
             for m in moisture]
        ax2.plot(moisture * 100, k, label=name, **style)
    flat = -kappa[0] / (solve_strains(unsym, state=HygrothermalState(delta_moisture=1.0))[1][0])
    ax2.axhline(0, color=TEXT_SECONDARY, lw=0.8)
    ax2.set_xlabel("moisture uptake [% by mass]")
    ax2.set_ylabel("κx [1/m]")
    ax2.set_title(f"{flat * 100:.2f} % moisture cancels the thermal warp")
    ax2.legend()
    fig.text(0.0, -0.04, f"T300/5208, 8 plies of 0.125 mm, CLPT. α1 = {card.hygrothermal.alpha1:.1e}, "
             f"α2 = {card.hygrothermal.alpha2:.2e} 1/K, β2 = {card.hygrothermal.beta2} per unit moisture.",
             fontsize=7.5, color=TEXT_SECONDARY)
    fig.tight_layout()
    save(fig, __file__, "thermal_warping.png")

    w_x = -0.5 * kappa[0] * (SIDE / 2) ** 2 * 1e3  # midpoints of the edges x = ±L/2
    w_y = -0.5 * kappa[1] * (SIDE / 2) ** 2 * 1e3  # and y = ±L/2
    print(f"[0_4/90_4]: kappa = {kappa} 1/m, radius {1 / abs(kappa[0]) * 1e3:.0f} mm; "
          f"edge midpoints at w = {w_x:+.1f} mm (x = ±L/2) and {w_y:+.1f} mm (y = ±L/2)")
    print(f"[0_2/90_2]s: kappa = {kappa_sym} 1/m (flat)")
    print(f"moisture uptake that cancels the warp: {flat * 100:.2f} % by mass")
    for m in (0.005,):
        _, km = solve_strains(unsym, state=HygrothermalState(delta_temperature=DELTA_T, delta_moisture=m))
        print(f"with {m * 100:.1f} % moisture: kappa_x = {km[0]:.3f} 1/m ({km[0] / kappa[0] * 100:.0f} % of the dry value)")

    # the same coupling under a mechanical load: abd = ABD^-1 has a b block
    print("\nPulled with Nx = 100 N/mm, no temperature change:")
    for lam, name in ((unsym, "[0_4/90_4]"), (sym, "[0_2/90_2]s")):
        abd = laminate_compliance(lam)
        response = abd @ np.array([100e3, 0, 0, 0, 0, 0])
        print(f"  {name:12s} eps_x = {response[0] * 1e6:6.0f} µε, kappa_x = {round(response[3], 3) + 0.0:6.3f} 1/m, "
              f"max|b| = {np.abs(abd[:3, 3:]).max():.1e} 1/N")
    A, B, D = (lambda m: (m[:3, :3], m[:3, 3:], m[3:, 3:]))(integrate_abd(unsym))
    print(f"  [0_4/90_4] a11 is {laminate_compliance(unsym)[0, 0] * A[0, 0]:.2f} times 1/A11: "
          "the coupling makes the plate softer in tension than A alone says")
    reference_check("[0_4/90_4] a block of laminate_compliance against (A - B D^-1 B)^-1",
                    laminate_compliance(unsym)[:3, :3] * 1e9, np.linalg.inv(A - B @ np.linalg.solve(D, B)) * 1e9, 1e-10)

    k_closed = closed_form_curvature(card, 4 * PLY_T, DELTA_T)
    reference_check("[0_4/90_4] kappa_x and -kappa_y against the two-layer closed form",
                    [kappa[0], -kappa[1]], [k_closed, k_closed], 1e-10)


if __name__ == "__main__":
    main()
