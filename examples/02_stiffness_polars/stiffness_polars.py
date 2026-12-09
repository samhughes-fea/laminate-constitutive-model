"""Directional stiffness of laminates: polar plots of Ex, Gxy and nu_xy.

Rotating the load direction by phi relative to a laminate is the same as rotating
every ply by -phi. For each direction ``membrane_constants`` gives the in-plane
engineering constants from the compliance a = A^-1: Ex = 1 / (h a11),
Gxy = 1 / (h a66), nu_xy = -a12 / a11.

Four stacks of T300/5208 are compared. A quasi-isotropic stack has the same
in-plane stiffness in every direction, a cross-ply is stiff along the fibres and
soft at 45 degrees, and a +-45 stack is the opposite: soft in tension but stiff
in shear, with a Poisson's ratio well above 0.5.

The lower panels show where that comes from and what the membrane constants miss:
the ply stiffness Q-bar against ply angle, built from the five stiffness
invariants, and the membrane against the flexural modulus of each stack
(``bending_constants``), which depends on where the plies sit, not only on how
many there are.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from _shared.checks import reference_check
from _shared.plotting import SERIES, TEXT_SECONDARY, plt, save
from laminate_constitutive_model import (
    Laminate,
    bending_constants,
    create_default_library,
    membrane_constants,
    q_bar_from_invariants,
    stiffness_invariants,
    transform_reduced_stiffness,
)

PLY_T = 0.125e-3
STACKS = {
    "[0]8": [0] * 8,
    "[0/90]2s": [0, 90, 0, 90, 90, 0, 90, 0],
    "[0/45/-45/90]s": [0, 45, -45, 90, 90, -45, 45, 0],
    "[±45]2s": [45, -45, 45, -45, -45, 45, -45, 45],
}


def constants(card, angles, phi):
    c = membrane_constants(Laminate.from_angles(card, [a - phi for a in angles], PLY_T))
    return c.Ex, c.Gxy, c.nu_xy


def main():
    card = create_default_library().get("T300/5208")
    Q = card.elastic.reduced_stiffness()
    phi = np.radians(np.arange(0, 361, 2.5))
    fig = plt.figure(figsize=(13.0, 9.0), layout="constrained")
    grid = fig.add_gridspec(2, 6, height_ratios=[1.0, 0.8])
    axes = [fig.add_subplot(grid[0, 2 * i:2 * i + 2], projection="polar") for i in range(3)]
    ax_q = fig.add_subplot(grid[1, 0:3])
    ax_b = fig.add_subplot(grid[1, 3:6])

    titles = ("Ex [GPa]", "Gxy [GPa]", "νxy")
    print(f"{'stack':<16}{'Ex 0':>8}{'Ex 45':>8}{'Gxy 0':>8}{'nu 0':>7}{'Ex flex':>9}   [GPa]")
    membrane, flexural = [], []
    for colour, (name, angles) in zip(SERIES, STACKS.items()):
        values = np.array([constants(card, angles, np.degrees(p)) for p in phi])
        ex, gxy, nu = values[:, 0] / 1e9, values[:, 1] / 1e9, values[:, 2]
        flex = bending_constants(Laminate.from_angles(card, angles, PLY_T)).Ex / 1e9
        membrane.append(ex[0])
        flexural.append(flex)
        i45 = int(np.argmin(np.abs(np.degrees(phi) - 45)))
        print(f"{name:<16}{ex[0]:8.1f}{ex[i45]:8.1f}{gxy[0]:8.1f}{nu[0]:7.2f}{flex:9.1f}")
        style = dict(color=colour, label=name)
        if name == "[0/45/-45/90]s":
            style.update(ls=(0, (5, 2)))
        for ax, v in zip(axes, (ex, gxy, nu)):
            ax.plot(phi, v, **style)
    for ax, title in zip(axes, titles):
        ax.set_title(title, pad=14, loc="center")
        ax.set_theta_zero_location("E")
        ax.tick_params(labelsize=7.5)
        ax.set_rlabel_position(100)
    axes[2].set_ylim(0, None)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside upper center", ncol=4)

    theta = np.arange(-90, 91, 2.5)
    qbar = np.array([q_bar_from_invariants(Q, t) for t in theta]) / 1e9
    terms = ((0, 0, "Q̄11", 20), (1, 1, "Q̄22", -75), (0, 1, "Q̄12", -45), (2, 2, "Q̄66", 45), (0, 2, "Q̄16", 30))
    for (i, j, label, at), colour in zip(terms, SERIES):
        ax_q.plot(theta, qbar[:, i, j], color=colour)
        k = int(np.argmin(np.abs(theta - at)))
        ax_q.annotate(label, (theta[k], qbar[k, i, j]), xytext=(4, 6), textcoords="offset points", color=colour,
                      fontsize=8.5, fontweight="bold")
    U1, U2, U3, U4, U5 = (u / 1e9 for u in stiffness_invariants(Q))
    ax_q.axhline(U1, color=TEXT_SECONDARY, lw=0.8, ls=":")
    ax_q.text(-88, U1 + 4, f"U1 = {U1:.0f} GPa, the mean of Q̄11", fontsize=7.5, color=TEXT_SECONDARY)
    ax_q.set_xticks(np.arange(-90, 91, 45))
    ax_q.set_xlabel("ply angle θ [°]")
    ax_q.set_ylabel("[GPa]")
    ax_q.set_title("Ply stiffness: Q̄(θ) = invariants + cos 2θ and cos 4θ terms")

    x = np.arange(len(STACKS))
    ax_b.bar(x - 0.2, membrane, width=0.38, color=SERIES[0], label="membrane Ex")
    ax_b.bar(x + 0.2, flexural, width=0.38, color=SERIES[1], label="flexural Ex")
    ax_b.set_xticks(x, labels=list(STACKS))
    ax_b.set_ylabel("Ex [GPa]")
    ax_b.set_title("Bending stiffness depends on where the 0° plies sit")
    ax_b.legend()
    ax_b.grid(axis="x", visible=False)

    fig.supxlabel("T300/5208, 8 plies of 0.125 mm. Polar angle = load direction from the 0° fibres. "
             "Membrane constants from A⁻¹, flexural from the bending compliance.", fontsize=7.5, color=TEXT_SECONDARY,
                   x=0.02, ha="left")
    save(fig, __file__, "stiffness_polars.png")

    # a [0/45/-45/90]s stack is in-plane isotropic: Ex is the same in every direction
    quasi = np.array([constants(card, STACKS["[0/45/-45/90]s"], np.degrees(p))[0] for p in phi])
    reference_check("quasi-isotropic Ex at every angle against Ex at 0°", quasi, np.full_like(quasi, quasi[0]), 1e-9)
    # the invariant form of Q-bar is the rotation written another way
    rotated = np.array([transform_reduced_stiffness(Q, t) for t in theta]) / 1e9
    reference_check("Q̄ from the invariants against Q̄ from the rotation, every angle", qbar, rotated, 1e-12)


if __name__ == "__main__":
    main()
