"""Cohesive law of a ply interface: the traction as two plies open and slide apart.

The interface is elastic up to its strength, then softens and separates once it has
taken an energy equal to its toughness. The constants are those Harper and Hallett
(2015, Table 1) give for a carbon/epoxy interface.

* Left, traction against separation at five mode ratios.
* Centre, the energy each curve encloses, on the Benzeggagh-Kenane law.
* Right, a history: open the interface half-way to failure, close it and press it
  together, then slide it. The script stores the damage and hands it back.

The reference check compares the enclosed energy with the toughness.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from _shared.checks import reference_check
from _shared.plotting import REFERENCE, SEQUENTIAL, SERIES, TEXT_SECONDARY, plt, save
from laminate_constitutive_model import CohesiveLaw, InterlaminarToughness, benzeggagh_kenane

LAW = CohesiveLaw(InterlaminarToughness(G_Ic=212.5, G_IIc=1150.0, eta=1.12), Zt=45e6, S=75e6, stiffness=1e14)
UM, MPA = 1e6, 1e-6


def direction(ratio):
    """Unit separation whose energy has the shear share ``ratio``."""
    u = np.array([np.sqrt(ratio / LAW.shear_stiffness), 0.0, np.sqrt((1.0 - ratio) / LAW.stiffness)])
    return u / np.linalg.norm(u)


def pull_apart(ratio):
    """Length of the separation, size of the traction and energy taken, from nothing to separation."""
    onset, failure = LAW.separations(ratio)
    length = np.concatenate([[0.0], np.linspace(onset, failure, 201)])
    traction = LAW.evaluate(length[:, None] * direction(ratio)).traction
    along = traction @ direction(ratio)
    return length, np.linalg.norm(traction, axis=1), np.sum(0.5 * (along[1:] + along[:-1]) * np.diff(length))


def follow(path):
    """Tractions and damage along a path; the damage is kept here, not in the law."""
    damage, tractions, history = 0.0, [], []
    for separation in path:
        response = LAW.evaluate(separation, damage)
        damage = response.damage
        tractions.append(response.traction)
        history.append(float(damage))
    return np.array(tractions), np.array(history)


def main():
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.5, 4.4), layout="constrained")
    print("B      onset [um]   failure [um]   peak [MPa]   energy [J/m2]   toughness [J/m2]")
    for ratio in (0.0, 0.25, 0.5, 0.75, 1.0):
        length, size, energy = pull_apart(ratio)
        colour = SEQUENTIAL(0.15 + 0.85 * ratio)
        ax1.plot(length * UM, size * MPA, color=colour, label=f"B = {ratio:g}")
        ax2.plot(ratio, energy, "o", color=colour, ms=8, zorder=3)
        print(f"{ratio:<6g}{length[1] * UM:11.3f}{length[-1] * UM:15.2f}{size.max() * MPA:13.1f}{energy:16.1f}"
              f"{benzeggagh_kenane(ratio, LAW.toughness):19.1f}")
    ax1.set_xlabel("separation [µm]")
    ax1.set_ylabel("traction [MPa]")
    ax1.set_title("Sliding takes more to separate")
    ax1.legend()

    ratios = np.linspace(0.0, 1.0, 21)
    toughness = benzeggagh_kenane(ratios, LAW.toughness)
    ax2.plot(ratios, toughness, color=REFERENCE, lw=1.2, ls=(0, (5, 2)), label="Benzeggagh–Kenane")
    ax2.set_ylim(0.0, None)
    ax2.set_xlabel("shear share of the energy, B")
    ax2.set_ylabel("energy enclosed [J/m²]")
    ax2.set_title("Each curve encloses the toughness")
    ax2.legend()

    opened = 0.5 * LAW.separations(0.0)[1]
    normal = np.concatenate([np.linspace(0.0, opened, 101), np.linspace(opened, -0.3e-6, 101)[1:]])
    shear = np.linspace(0.0, LAW.separations(1.0)[1], 201)[1:]
    path = np.zeros((normal.size + shear.size, 3))
    path[:normal.size, 2] = normal
    path[normal.size:, 0] = shear
    path[normal.size:, 2] = normal[-1]
    traction, damage = follow(path)
    ax3.plot(normal * UM, traction[:normal.size, 2] * MPA, color=SERIES[0], label="1. open, close and press")
    ax3.plot(shear * UM, traction[normal.size:, 0] * MPA, color=SERIES[1], label="2. then slide, still pressed")
    length, size, _ = pull_apart(1.0)
    ax3.plot(length * UM, size * MPA, color=REFERENCE, lw=1.2, ls=(0, (5, 2)), label="slide only, undamaged")
    ax3.set_xlabel("opening, then sliding [µm]")
    ax3.set_ylabel("traction [MPa]")
    ax3.set_title("Damage from opening weakens sliding")
    ax3.legend()
    fig.supxlabel("$G_{Ic}$ = 212.5 J/m², $G_{IIc}$ = 1150 J/m², η = 1.12, $Z_t$ = 45 MPa, S = 75 MPa "
                  "(Harper and Hallett 2015, Table 1).", fontsize=7.5, color=TEXT_SECONDARY, x=0.01, ha="left")
    save(fig, __file__, "cohesive_law.png")

    work = np.sum(0.5 * (traction[1:] + traction[:-1]) * np.diff(path, axis=0), axis=1)
    print(f"opened to {opened * UM:.2f} um: damage {damage[100]:.4f}, normal traction there {traction[100, 2] * MPA:.1f} MPa")
    print(f"sliding afterwards: peak {traction[normal.size:, 0].max() * MPA:.1f} MPa against {LAW.S * MPA:.0f}, "
          f"energy {work[normal.size - 1:].sum():.0f} J/m2 "
          f"against {LAW.toughness.G_IIc:.0f}")
    reference_check("energy enclosed at 21 mode ratios against the Benzeggagh-Kenane toughness",
                    [pull_apart(b)[2] for b in ratios], toughness, 1e-10)


if __name__ == "__main__":
    main()
