"""Interlaminar stresses and delamination onset round a circular hole.

Every point of a hole edge is a free edge, with its own direction against the plies and
its own strain. ``CircularHole`` finds both from the exact solution of a thin plate, and
solves the free edge at each angle.

* Left, the interlaminar stresses next to a hole in a [0/90]s laminate under tension,
  against the three-dimensional finite elements of Raju and Crews (1982).
* Right, the tension at which each interface of a quasi-isotropic laminate delaminates,
  beside the hole, and at a plain straight edge.

The reference check: the interlaminar shear at 75 degrees, where it is largest, against
the straight-edge finite elements of the same report.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from _shared.checks import reference_check
from _shared.plotting import REFERENCE, SERIES, TEXT_SECONDARY, plt, save
from laminate_constitutive_model import (
    CircularHole,
    ElasticProperties3D,
    FreeEdge,
    Laminate,
    MaterialCard,
    create_default_library,
    solve_strains,
)

# Raju and Crews, NASA TM-83300, Figs 12(a) and 13(a): 0.002 plies from the hole, over the applied stress
ANGLES = np.arange(0, 91, 15)
SOLID_PEEL = [-0.02, 0.02, -0.015, -0.135, -0.19, -0.08, 0.065]
SOLID_SHEAR = [0.0, 0.25, -0.12, -0.57, -1.13, -1.62, 0.0]
STRAIGHT_SHEAR_75 = -1.82


def published_case():
    """sigma_z and tau_z-theta at the 0/90 interface over the applied stress, every 5 degrees."""
    ply = MaterialCard("graphite/epoxy", ElasticProperties3D(
        E1=138e9, E2=14.5e9, E3=14.5e9, v12=0.21, v13=0.21, v23=0.21, G12=5.86e9, G13=5.86e9, G23=5.86e9), None)
    h = 1e-3
    hole = CircularHole(Laminate.from_angles(ply, [0, 90, 90, 0], h), radius=20 * h, elements_per_ply=16)
    angles = np.arange(0, 91, 5)
    stress = np.array([hole.edge_field(a, [4 * h, 0.0, 0.0]).interface_stress(0.002 * h).traction[2] for a in angles])
    # the field's t axis runs clockwise, against theta
    return angles, stress[:, 0], -stress[:, 2]


def main():
    angles, peel, shear = published_case()

    ply, h, radius = create_default_library().get("T300/5208"), 0.125e-3, 10e-3
    lam = Laminate.from_angles(ply, [45, 0, -45, 90, 90, -45, 0, 45], h)
    N = np.array([1e5, 0.0, 0.0])
    onset = CircularHole(lam, radius).delamination(N, averaging_distance=h, angles=np.arange(45, 136, 2.5))
    straight = FreeEdge(lam).solve(*solve_strains(lam, N)).delamination(averaging_distance=h)
    load = onset.strength_ratio * N[0] / 1e3
    plain = straight.strength_ratio.min() * N[0] / 1e3

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), layout="constrained")
    ax1.plot(angles, shear, color=SERIES[0], label="shear τzθ")
    ax1.plot(angles, peel, color=SERIES[1], label="peel σz")
    ax1.plot(ANGLES, SOLID_SHEAR, "o", color=REFERENCE, mfc="none", label="3D finite elements (1982)")
    ax1.plot(ANGLES, SOLID_PEEL, "o", color=REFERENCE, mfc="none")
    ax1.axhline(0.0, color=TEXT_SECONDARY, lw=0.8)
    ax1.set_xticks(ANGLES)
    ax1.set_xlabel("angle from the load [°]")
    ax1.set_ylabel("stress over the applied stress")
    ax1.set_title("[0/90]s: shear peaks at 75°")
    ax1.legend()
    # the laminate is symmetric: the interfaces below the mid-plane repeat those above
    for k, name, colour in zip(range(3), ("45/0", "0/−45", "−45/90"), SERIES):
        ax2.plot(onset.angles, np.minimum(load[:, k], load[:, 6 - k]), color=colour, label=name)
    ax2.plot(onset.angles, load[:, 3], color=SERIES[3], label="90/90")
    ax2.axhline(plain, color=REFERENCE, lw=1.2, ls=(0, (5, 2)), label="plain straight edge")
    ax2.set_ylim(0, 1.5 * plain)
    ax2.set_xticks(np.arange(45, 136, 15))
    ax2.set_xlabel("angle from the load [°]")
    ax2.set_ylabel("Nx at delamination onset [kN/m]")
    ax2.set_title("[45/0/−45/90]s: the hole delaminates first")
    ax2.legend(loc="upper center", ncols=3)
    fig.supxlabel("Left: radius 20 plies, 0.002 plies from the hole. Right: T300/5208, plies of 0.125 mm, radius 10 mm; "
                  "stress averaged over one ply, an assumed distance.",
                  fontsize=7.5, color=TEXT_SECONDARY, x=0.01, ha="left")
    save(fig, __file__, "circular_hole.png")

    where, k = onset.critical
    print(f"onset at the hole: Nx = {load.min():.0f} kN/m at {where:.0f}°, interface {k}")
    print(f"onset at a straight edge: Nx = {plain:.0f} kN/m, interface {straight.critical_interface}")
    print("peel at 90° over the applied stress: "
          f"{peel[-1]:.2f}, three-dimensional {SOLID_PEEL[-1]:.2f}: the straight-edge approximation fails there")
    reference_check("interlaminar shear at 75° against straight-edge finite elements", shear[15], STRAIGHT_SHEAR_75, 0.02)


if __name__ == "__main__":
    main()
