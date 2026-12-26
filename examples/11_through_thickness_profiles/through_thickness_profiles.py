"""Moisture soaking into one face of a laminate, with the cure shrinkage it already carries.

A symmetric [0/90]2s T300/5208 laminate has been cured (its matrix shrank) and cooled
by 150 K. It is then wetted on its top face only, with the bottom face sealed. The
moisture follows Fick's law, so it is not linear through the thickness, and a
``HygrothermalState`` cannot describe it. A ``ThroughThicknessProfile`` can: a
polynomial in each ply, plus an eigenstrain for the cure shrinkage.

* Left, the moisture through the thickness at four times: Fick's series and the
  quadratic fitted in each ply.
* Middle, the curvature against time. The symmetric plate warps while the moisture
  is uneven and goes flat again once it is soaked through.
* Right, the transverse stress in the plies: after cool-down, with the cure
  shrinkage added, and with the moisture added on top.

The fit is a Legendre projection, which keeps the integrals of c and c z in each ply.
The resultants are therefore those of the exact field, and the reference check
compares them with Fick's series integrated term by term.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
from numpy.polynomial import legendre

from _shared.checks import reference_check
from _shared.plotting import SERIES, TEXT_SECONDARY, plt, save
from laminate_constitutive_model import (
    HygrothermalEngine,
    Laminate,
    ThroughThicknessProfile,
    create_default_library,
    ply_stress_strain,
    solve_strains,
)

ANGLES = [0, 90, 0, 90, 90, 0, 90, 0]
PLY_T = 0.25e-3
DELTA_T = -150.0  # cure temperature to room temperature [K]
CURE = [0.0, -0.001, -0.001, 0.0, 0.0, 0.0]  # cure shrinkage of a ply, material axes [-]
C_SAT = 0.01  # moisture at the wet face [mass fraction]
D_Z = 1.0e-13  # through-thickness diffusivity [m^2/s], illustrative
DAY = 86400.0
TERMS = 200


def fick_terms(t, h):
    """Decay rate factor and wavenumber of each term of the one-sided series."""
    n = np.arange(TERMS)
    k = (2 * n + 1) * np.pi / (2 * h)
    return C_SAT * 4.0 * (-1.0) ** n / ((2 * n + 1) * np.pi) * np.exp(-D_Z * k**2 * t), k


def fick(x, t, h):
    """Moisture at distance x from the sealed face at time t (Fick, wet face held at C_SAT)."""
    a, k = fick_terms(t, h)
    return C_SAT - np.cos(np.multiply.outer(x, k)) @ a


def fick_integrals(x0, x1, t, h):
    """Exact integrals of c and c x over [x0, x1], term by term."""
    a, k = fick_terms(t, h)
    i0 = C_SAT * (x1 - x0) - np.sum(a * (np.sin(k * x1) - np.sin(k * x0)) / k)
    i1 = C_SAT * (x1**2 - x0**2) / 2 - np.sum(
        a * ((x1 * np.sin(k * x1) - x0 * np.sin(k * x0)) / k + (np.cos(k * x1) - np.cos(k * x0)) / k**2))
    return i0, i1


def fit_plies(field, laminate, degree=2):
    """Coefficients in powers of zeta of the Legendre projection of ``field(z)`` in each ply."""
    zeta, w = legendre.leggauss(24)
    fits = []
    for zb, zt in laminate.ply_bounds():
        values = field(0.5 * (zb + zt) + 0.5 * (zt - zb) * zeta)
        c = [(2 * i + 1) / 2 * np.sum(w * values * legendre.legval(zeta, np.eye(degree + 1)[i]))
             for i in range(degree + 1)]
        fits.append(legendre.leg2poly(c))
    return fits


def moisture_profile(laminate, t):
    """The moisture at time t as a per-ply profile."""
    h = laminate.thickness
    return ThroughThicknessProfile.per_ply(moisture=fit_plies(lambda z: fick(z + h / 2, t, h), laminate))


def exact_resultants(laminate, t):
    """N and M of the exact Fick field, with beta rotated by hand (R7.3)."""
    h = laminate.thickness
    N, M = np.zeros(3), np.zeros(3)
    for ply, (zb, zt) in zip(laminate.plies, laminate.ply_bounds()):
        b = ply.material.hygrothermal
        c, s = np.cos(np.radians(ply.angle)), np.sin(np.radians(ply.angle))
        beta = np.array([b.beta1 * c * c + b.beta2 * s * s, b.beta1 * s * s + b.beta2 * c * c,
                         2 * (b.beta1 - b.beta2) * c * s])
        i0, i1 = fick_integrals(zb + h / 2, zt + h / 2, t, h)
        N += ply.Q_bar @ beta * i0
        M += ply.Q_bar @ beta * (i1 - h / 2 * i0)
    return N, M


def main():
    card = create_default_library().get("T300/5208")
    lam = Laminate.from_angles(card, ANGLES, PLY_T)
    n, h = lam.n_plies, lam.thickness
    cool = ThroughThicknessProfile.per_ply(temperature=[DELTA_T] * n)
    cure = ThroughThicknessProfile.per_ply(eigenstrain=[CURE] * n)

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.0, 4.6), layout="constrained")
    for days, colour in zip((10, 40, 150, 600), SERIES):
        profile = moisture_profile(lam, days * DAY)
        z = np.linspace(-h / 2, h / 2, 401)
        ax1.plot(100 * fick(z + h / 2, days * DAY, h), z * 1e3, color=colour, label=f"{days} days")
        mids = np.concatenate([np.linspace(zb, zt, 7)[1:-1:2] for zb, zt in lam.ply_bounds()])
        ax1.plot([100 * profile.moisture_at(zi, lam) for zi in mids], mids * 1e3, "o", ms=3.5, color=colour)
    for zi in lam.z_interfaces[1:-1]:
        ax1.axhline(zi * 1e3, color=TEXT_SECONDARY, lw=0.4)
    ax1.set_xlabel("moisture [% by mass]")
    ax1.set_ylabel("z [mm], wet face at the top")
    ax1.set_title("Fick's law (lines), per-ply fit (dots)")
    ax1.legend(loc="lower right", bbox_to_anchor=(0.92, 0.02))

    days = np.linspace(0.0, 35.0, 71) ** 2
    kappa = np.array([solve_strains(lam, state=cure + cool + moisture_profile(lam, d * DAY))[1] if d > 0
                      else solve_strains(lam, state=cure + cool)[1] for d in days])
    for i, name in enumerate(("κx", "κy")):
        ax2.plot(np.sqrt(days), kappa[:, i], color=SERIES[i], label=name)
    ticks = [0, 10, 40, 150, 400, 800, 1200]
    ax2.set_xticks(np.sqrt(ticks), [str(d) for d in ticks])
    ax2.set_xlabel("time in water [days], square-root scale")
    ax2.set_ylabel("curvature [1/m]")
    ax2.set_title("A symmetric plate warps, then recovers")
    ax2.legend()

    wet = moisture_profile(lam, 40 * DAY)
    cases = (("cool-down", cool), ("+ cure shrinkage", cool + cure), ("+ 40 days of moisture", cool + cure + wet))
    peak = {}
    for (name, state), colour in zip(cases, SERIES):
        eps0, kap = solve_strains(lam, state=state)
        out = ply_stress_strain(lam, eps0, kap, positions=("bottom", "mid", "top"), state=state)
        s2 = out.stress_material[:, 1] / 1e6
        ax3.plot(s2, out.z * 1e3, color=colour, label=name)
        peak[name] = (s2.max(), s2.min())
    ax3.axvline(card.strength.Yt / 1e6, color=TEXT_SECONDARY, lw=1.0, ls=(0, (5, 2)))
    ax3.text(card.strength.Yt / 1e6, h / 2 * 1e3, "Yt ", fontsize=8.5, color=TEXT_SECONDARY, va="top", ha="right")
    ax3.set_xlabel("transverse stress σ2 [MPa]")
    ax3.set_ylabel("z [mm]")
    ax3.set_title("Residual stress in the plies")
    ax3.legend(loc="lower left")
    fig.supxlabel(f"T300/5208 [0/90]₂s, plies of 0.25 mm, bottom face sealed. ΔT = {DELTA_T:.0f} K, cure shrinkage "
                  f"0.1 % across the fibres, 1 % moisture at the wet face, D = {D_Z:.0e} m²/s (illustrative).",
                  fontsize=7.5, color=TEXT_SECONDARY, x=0.01, ha="left")
    save(fig, __file__, "through_thickness_profiles.png")

    for i, name in enumerate(("kappa_x", "kappa_y")):
        j = int(np.argmax(np.abs(kappa[:, i])))
        print(f"largest {name} = {kappa[j, i]:+.3f} 1/m at {days[j]:.0f} days; "
              f"at {days[-1]:.0f} days {kappa[-1, i]:+.4f} 1/m")
    for name, (hi, lo) in peak.items():
        print(f"{name:24s} sigma_2 from {lo:6.1f} to {hi:6.1f} MPa (Yt = {card.strength.Yt / 1e6:.0f} MPa)")

    engine = HygrothermalEngine()
    errors = []
    for d in (10, 40, 150):
        N, M = engine.resultants(lam, moisture_profile(lam, d * DAY))
        N_ref, M_ref = exact_resultants(lam, d * DAY)
        errors += [np.abs(N - N_ref).max() / np.abs(N_ref).max(), np.abs(M - M_ref).max() / np.abs(M_ref).max()]
    reference_check("N and M of the per-ply moisture profile against Fick's series integrated term by term",
                    errors, np.zeros(len(errors)), 1e-9)


if __name__ == "__main__":
    main()
