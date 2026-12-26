"""Interlaminar stresses at a ply drop, and the price of dropping plies in blocks.

A glass/epoxy laminate of 20 plies in tension along the fibres loses plies from both
faces at one station, with square ends.

* Left, shear and peel under the ply that stops, away from its end on both sides, for one
  ply dropped from each face.
* Right, the tension at which a delamination that has started from the drop goes on
  growing, against the number of plies dropped together from each face.

The reference check: the energy release rate of that delamination against the closed form
for two plates in tension, G = N^2 (1/A_thin - 1/A_thick) / 4 for each of the two cracks.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from _shared.checks import reference_check
from _shared.plotting import REFERENCE, SERIES, TEXT_SECONDARY, plt, save
from laminate_constitutive_model import (
    InterlaminarToughness,
    Laminate,
    PlyDrop,
    create_default_library,
    integrate_abd,
)

PLIES, PLY_T = 20, 0.9e-3
N = 1e6  # [N/m]
# illustrative, not measured
TOUGHNESS = InterlaminarToughness(G_Ic=300.0, G_IIc=1500.0, eta=1.8)


def main():
    ply = create_default_library().get("E-glass/epoxy")
    thick = Laminate.from_angles(ply, [0] * PLIES, PLY_T)
    A_thick = integrate_abd(thick)[0, 0]
    strain = [N / A_thick, 0.0, 0.0]  # no strain along the front

    drops = np.arange(1, 6)
    fields, computed, closed, load = [], [], [], []
    for n in drops:
        drop = PlyDrop(thick, [*range(n), *range(PLIES - n, PLIES)], front_angle=90.0)
        field = drop.solve(strain)
        G = field.long_delamination().energy_release_rate(closure_length=0.25 * PLY_T)
        fields.append(field)
        computed.append(G.total[1])
        closed.append(N**2 * (1.0 / integrate_abd(drop.thin_laminate)[0, 0] - 1.0 / A_thick) / 4.0)
        load.append(N * G.index(TOUGHNESS)[1] ** -0.5)
        print(f"{n} plies from each face: G = {computed[-1]:6.1f} J/m^2, shear share {G.mode_ratio[1]:.2f}, "
              f"growth at Nx = {load[-1] / 1e6:.2f} MN/m")

    x = np.linspace(0.05, 6.0, 240) * PLY_T
    applied = N / thick.thickness
    top = PLIES - 2  # the interface under the top ply
    # t and n of the thick side, shear positive where the ply end pulls on the plies below
    ahead = np.array([fields[0].thick.interface_stress(d).traction[top] for d in x]) / applied
    behind = np.array([fields[0].thin.interface_stress(d).traction[top - 2] for d in x]) / applied

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), layout="constrained")
    ax1.plot(x / PLY_T, np.abs(ahead[:, 1]), color=SERIES[0], label="shear under the ply that stops")
    ax1.plot(x / PLY_T, ahead[:, 0], color=SERIES[1], label="peel under the ply that stops")
    ax1.plot(-x / PLY_T, np.abs(behind[:, 1]), color=SERIES[0], ls=(0, (5, 2)), label="shear one ply below, thin side")
    ax1.plot(-x / PLY_T, behind[:, 0], color=SERIES[1], ls=(0, (5, 2)), label="peel one ply below, thin side")
    ax1.axhline(0.0, color=TEXT_SECONDARY, lw=0.8)
    ax1.axvline(0.0, color=TEXT_SECONDARY, lw=0.8)
    ax1.set_ylim(-0.1, 0.4)
    ax1.set_xlabel("distance from the drop into the thick side [plies]")
    ax1.set_ylabel("stress over the applied stress")
    ax1.set_title("The load transfers within a few plies")
    ax1.legend()
    ax2.plot(drops, np.array(load) / 1e6, "o-", color=SERIES[0], label="PlyDrop")
    ax2.plot(drops, load[0] / 1e6 * drops**-0.5, color=REFERENCE, lw=1.2, ls=(0, (5, 2)), label="$n^{-1/2}$, with $n$ the plies dropped")
    ax2.set_xticks(drops)
    ax2.set_ylim(0, None)
    ax2.set_xlabel("plies dropped together from each face")
    ax2.set_ylabel("Nx at delamination growth [MN/m]")
    ax2.set_title("Plies dropped in blocks delaminate earlier")
    ax2.legend()
    fig.supxlabel("E-glass/epoxy at 0°, 20 plies of 0.9 mm, square ends. Toughness 300 and 1500 J/m², η = 1.8, illustrative.",
                  fontsize=7.5, color=TEXT_SECONDARY, x=0.01, ha="left")
    save(fig, __file__, "ply_drop.png")
    reference_check("energy release rate against two plates in tension", computed, closed, 1e-3)


if __name__ == "__main__":
    main()
