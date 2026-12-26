"""How much a ply laid a degree off, or a little thick, warps a symmetric laminate.

A [0/45/-45/90]s T300/5208 laminate is flat after cool-down only because its layup is
exactly symmetric. Real plies are laid within a degree or so and vary in thickness.
The layup derivatives give the warp each error causes, from one call each:

    ABD x = R(T),   so   dx/dp = ABD^-1 (dR/dp - dABD/dp x),   x = [eps0; kappa]

* Left, the curvature per degree of misalignment of each ply.
* Right, the spread of the twist for random misalignment of every ply (1 degree
  standard deviation): the first-order estimate from the derivatives against a
  Monte Carlo that rebuilds the laminate each time.

The reference check is an exact scaling law. Making every ply thicker by the same
factor divides the free curvature by it, so sum_k t_k dkappa/dt_k = -kappa.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from _shared.checks import reference_check
from _shared.plotting import SERIES, TEXT_SECONDARY, plt, save
from laminate_constitutive_model import (
    HygrothermalEngine,
    HygrothermalState,
    Laminate,
    Ply,
    abd_derivatives,
    create_default_library,
    free_resultant_derivatives,
    integrate_abd,
    solve_strains,
)

ANGLES = [0, 45, -45, 90, 90, -45, 45, 0]
PLY_T = 0.125e-3
STATE = HygrothermalState(delta_temperature=-150.0)  # cure temperature to room temperature
ANGLE_SD = 1.0  # standard deviation of a ply's misalignment [deg]
THICKNESS_SD = 0.02  # and of its thickness, as a fraction
SAMPLES = 4000


def free_shape_derivatives(laminate, state):
    """d[eps0; kappa] of the free laminate with every ply angle (per degree) and thickness."""
    abd = integrate_abd(laminate)
    x = np.linalg.solve(abd, HygrothermalEngine().resultant_vector(laminate, state))
    pairs = zip(free_resultant_derivatives(laminate, state), abd_derivatives(laminate))
    d_angle, d_thickness = (np.linalg.solve(abd, (dR - dABD @ x).T).T for dR, dABD in pairs)
    return x, d_angle, d_thickness


def main():
    card = create_default_library().get("T300/5208")
    lam = Laminate.from_angles(card, ANGLES, PLY_T)
    x, d_angle, d_thickness = free_shape_derivatives(lam, STATE)
    n = lam.n_plies

    rng = np.random.default_rng(1)
    errors = rng.normal(0.0, ANGLE_SD, size=(SAMPLES, n))
    sampled = np.array([solve_strains(Laminate.from_angles(card, np.add(ANGLES, e), PLY_T), state=STATE)[1]
                        for e in errors])
    sd = ANGLE_SD * np.sqrt((d_angle[:, 3:] ** 2).sum(axis=0))
    sd_t = THICKNESS_SD * PLY_T * np.sqrt((d_thickness[:, 3:] ** 2).sum(axis=0))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), layout="constrained")
    ply = np.arange(1, n + 1)
    for i, name in enumerate(("κx", "κy", "κxy")):
        ax1.bar(ply + 0.26 * (i - 1), d_angle[:, 3 + i], width=0.24, color=SERIES[i], label=name)
    ax1.axhline(0.0, color=TEXT_SECONDARY, lw=0.8)
    ax1.set_xticks(ply, [f"{k}\n{a}°" for k, a in zip(ply, ANGLES)])
    ax1.set_xlabel("ply, bottom to top")
    ax1.set_ylabel("curvature per degree [1/m/°]")
    ax1.set_title("What one ply laid 1° off does")
    ax1.legend()

    ax2.hist(sampled[:, 2], bins=50, density=True, color=SERIES[0], alpha=0.35, label=f"{SAMPLES} random layups")
    k = np.linspace(-4 * sd[2], 4 * sd[2], 201)
    ax2.plot(k, np.exp(-0.5 * (k / sd[2]) ** 2) / (sd[2] * np.sqrt(2 * np.pi)), color=SERIES[1],
             label="from the derivatives")
    ax2.set_xlabel("twist κxy after cool-down [1/m]")
    ax2.set_ylabel("probability density [m]")
    ax2.set_title("Every ply laid to ±1°: the spread of the twist")
    ax2.legend()
    fig.supxlabel("T300/5208 [0/45/−45/90]s, plies of 0.125 mm, ΔT = −150 K. Misalignment of each ply independent, "
                  "standard deviation 1°.", fontsize=7.5, color=TEXT_SECONDARY, x=0.01, ha="left")
    save(fig, __file__, "layup_tolerances.png")

    print(f"free curvature of the exact layup: {np.abs(x[3:]).max():.1e} 1/m")
    for i, name in enumerate(("kappa_x", "kappa_y", "kappa_xy")):
        worst = int(np.argmax(np.abs(d_angle[:, 3 + i])))
        print(f"{name:8s} per degree: largest {d_angle[worst, 3 + i]:+.4f} 1/m (ply {worst + 1}, {ANGLES[worst]}°); "
              f"sd at 1°: derivatives {sd[i]:.4f}, Monte Carlo {sampled[:, i].std():.4f}; "
              f"sd at 2 % thickness: {sd_t[i]:.4f} 1/m")

    unsym = Laminate([Ply(card, t, a) for t, a in ((0.10e-3, 0), (0.15e-3, 30), (0.125e-3, -60), (0.20e-3, 90))])
    x_u, _, dt_u = free_shape_derivatives(unsym, STATE)
    t = np.array([p.thickness for p in unsym.plies])
    reference_check("sum of t_k dkappa/dt_k against -kappa, unsymmetric [0/30/-60/90]", t @ dt_u[:, 3:], -x_u[3:],
                    1e-10)


if __name__ == "__main__":
    main()
