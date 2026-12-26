"""Damping of a laminate from the loss factors of its ply.

A carbon/epoxy ply damps little along the fibres and much more across them and in
shear. ``DampingProperties`` holds those loss factors, and the loss stiffness it
gives is integrated through the thickness exactly as the stiffness is:

    eta = kappa^T D'' kappa / (kappa^T D kappa),   kappa = D^-1 M

the energy lost per cycle over 2 pi times the energy stored.

* Left, the flexural loss factor of a bent strip against ply angle, for an off-axis
  ply and a symmetric angle-ply laminate.
* Right, the trade between bending stiffness and damping for a few stacks.

The loss factors are illustrative, not data of record. The reference check compares
the complex modulus of an off-axis ply, from the rotated complex stiffness, with the
off-axis formula written by hand from the complex ply moduli.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from dataclasses import replace

import numpy as np

from _shared.checks import reference_check
from _shared.plotting import SERIES, TEXT_SECONDARY, plt, save
from laminate_constitutive_model import (
    DampingProperties,
    Laminate,
    bending_constants,
    create_default_library,
    integrate_abd,
    transform_reduced_stiffness,
)

PLY_T = 0.125e-3
DAMPING = DampingProperties.transversely_isotropic(eta_fibre=0.0015, eta_transverse=0.010, eta_shear=0.014)


def loss_bending_stiffness(laminate):
    """D'' = sum of the rotated Q'' of each ply times its (z_t^3 - z_b^3) / 3."""
    out = np.zeros((3, 3))
    for ply, (zb, zt) in zip(laminate.plies, laminate.ply_bounds()):
        Q_loss = ply.material.damping.loss_reduced_stiffness(ply.material.elastic)
        out += transform_reduced_stiffness(Q_loss, ply.angle) * (zt**3 - zb**3) / 3.0
    return out


def flexural_loss_factor(laminate, M=(1.0, 0.0, 0.0)):
    """Loss factor of a symmetric laminate bent by M."""
    D = integrate_abd(laminate)[3:, 3:]
    kappa = np.linalg.solve(D, np.asarray(M, dtype=float))
    return kappa @ loss_bending_stiffness(laminate) @ kappa / (kappa @ D @ kappa)


def off_axis_modulus_by_rotation(card, theta):
    """Complex Ex of a ply at theta: rotate Q*, invert, 1 / S_xx."""
    S = card.damping.complex_compliance(card.elastic)[np.ix_([0, 1, 5], [0, 1, 5])]
    Q = np.linalg.inv(S)
    turned = transform_reduced_stiffness(Q.real, theta) + 1j * transform_reduced_stiffness(Q.imag, theta)
    return 1.0 / np.linalg.inv(turned)[0, 0]


def off_axis_modulus_by_hand(card, theta):
    """The off-axis formula with each modulus made complex, E (1 + i eta) (R1.26)."""
    el, d = card.elastic, card.damping
    c, s = np.cos(np.radians(theta)), np.sin(np.radians(theta))
    f1, f2 = 1 + 1j * d.eta11, 1 + 1j * d.eta22
    return 1.0 / (c**4 / (el.E1 * f1) + s**4 / (el.E2 * f2)
                  + (1 / (el.G12 * (1 + 1j * d.eta12)) - 2 * el.v12 / (el.E1 * np.sqrt(f1 * f2))) * s**2 * c**2)


def main():
    card = replace(create_default_library().get("T300/5208"), damping=DAMPING)
    theta = np.arange(0.0, 90.1, 1.0)
    ud = [flexural_loss_factor(Laminate.from_angles(card, [t] * 8, PLY_T)) for t in theta]
    pm = [flexural_loss_factor(Laminate.from_angles(card, [t, -t, t, -t, -t, t, -t, t], PLY_T)) for t in theta]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), layout="constrained")
    ax1.plot(theta, 100 * np.array(ud), color=SERIES[0], label="off-axis ply [θ]")
    ax1.plot(theta, 100 * np.array(pm), color=SERIES[1], label="angle-ply [±θ]₂s")
    ax1.set_xticks(np.arange(0, 91, 15))
    ax1.set_ylim(0, None)
    ax1.set_xlabel("ply angle θ [°]")
    ax1.set_ylabel("flexural loss factor [%]")
    ax1.set_title("Damping rises as the matrix takes the load")
    ax1.legend()

    stacks = {"[0]₈": [0] * 8, "[0/90]₂s": [0, 90, 0, 90, 90, 0, 90, 0],
              "[0/45/−45/90]s": [0, 45, -45, 90, 90, -45, 45, 0],
              "[45/−45/0/90]s": [45, -45, 0, 90, 90, 0, -45, 45], "[±30]₂s": [30, -30, 30, -30, -30, 30, -30, 30],
              "[±45]₂s": [45, -45, 45, -45, -45, 45, -45, 45], "[90]₈": [90] * 8}
    print("stack              Ex, bending [GPa]   loss factor [%]")
    for (name, angles), colour in zip(stacks.items(), SERIES):
        lam = Laminate.from_angles(card, angles, PLY_T)
        ex, eta = bending_constants(lam).Ex / 1e9, 100 * flexural_loss_factor(lam)
        ax2.plot(ex, eta, "o", ms=8, color=colour)
        right = ex > 150
        ax2.annotate(name, (ex, eta), xytext=(-8 if right else 8, 5), textcoords="offset points", fontsize=8.5,
                     ha="right" if right else "left")
        print(f"{name:18s} {ex:10.1f} {eta:18.2f}")
    ax2.set_ylim(0, 1.4)
    ax2.set_xlabel("flexural modulus Ex [GPa]")
    ax2.set_ylabel("flexural loss factor [%]")
    ax2.set_title("Stiffness against damping")
    fig.supxlabel("T300/5208, 8 plies of 0.125 mm, bent about y. Loss factors (illustrative): 0.15 % along the fibres, "
                  "1.0 % across, 1.4 % in shear.", fontsize=7.5, color=TEXT_SECONDARY, x=0.01, ha="left")
    save(fig, __file__, "ply_damping.png")

    peak = int(np.argmax(ud))
    print(f"off-axis ply: largest loss factor {100 * ud[peak]:.2f} % at {theta[peak]:.0f}°")
    exact = [e.imag / e.real for e in (off_axis_modulus_by_hand(card, t) for t in theta)]
    print(f"energy ratio against the exact Im/Re of the complex modulus: within {np.abs(np.subtract(ud, exact)).max():.1e}")

    by_hand = np.array([off_axis_modulus_by_hand(card, t) for t in theta])
    turned = np.array([off_axis_modulus_by_rotation(card, t) for t in theta])
    reference_check("complex off-axis modulus from the rotated Q* against the off-axis formula (loss part)",
                    turned.imag / 1e9, by_hand.imag / 1e9, 1e-10)


if __name__ == "__main__":
    main()
