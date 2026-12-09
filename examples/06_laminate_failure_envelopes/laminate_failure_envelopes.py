"""First-ply failure envelopes of a quasi-isotropic laminate.

Example 01 draws failure envelopes of one ply in stress. A designer works with a
laminate and its running loads, so this example draws the envelopes in force
resultants: for each load direction, ``first_ply_failure`` scales the load until
the first ply, anywhere through the thickness, reaches the criterion.

* Left, the Nx-Ny plane (no shear).
* Right, the Nx-Nxy plane (no transverse load).

The script prints the critical ply and mode for six load cases, and ends with a
reference check of the uniaxial Nx point against a hand calculation.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from _shared.checks import reference_check
from _shared.plotting import SERIES, TEXT_SECONDARY, plt, save
from laminate_constitutive_model import Laminate, create_default_library, first_ply_failure

PLY_T = 0.125e-3
ANGLES = [0, 45, -45, 90, 90, -45, 45, 0]
CRITERIA = {"max_stress": "Maximum stress", "tsai_hill": "Tsai-Hill", "tsai_wu": "Tsai-Wu",
            "hashin_2d": "Hashin 2D", "puck": "Puck"}
STYLES = {"max_stress": dict(color=SERIES[0]), "tsai_hill": dict(color=SERIES[1]), "tsai_wu": dict(color=SERIES[2]),
          "hashin_2d": dict(color=SERIES[3], ls=(0, (5, 2))), "puck": dict(color=SERIES[4])}


def envelope(laminate, criterion, components, n=180):
    """Failure resultants along n radial directions in the plane of two components of N [N/mm]."""
    theta = np.linspace(0.0, 2.0 * np.pi, n + 1)
    points = []
    for t in theta:
        N = np.zeros(3)
        N[components[0]], N[components[1]] = np.cos(t), np.sin(t)
        N *= 1e3  # 1 N/mm
        points.append(first_ply_failure(laminate, N=N, criterion=criterion).load_factor * np.array([np.cos(t), np.sin(t)]))
    return np.array(points)


def hand_uniaxial_nx(card, h):
    """Nx at first-ply failure under maximum stress, by hand from the stiffness invariants.

    A quasi-isotropic laminate has A11 = A22 = h U1, A12 = h U4. Under Nx alone the
    90° plies fail first in transverse tension: their sigma2 is along x.
    """
    el, st = card.elastic, card.strength
    d = 1.0 - el.v12 * el.v12 * el.E2 / el.E1
    Q11, Q22, Q12, Q66 = el.E1 / d, el.E2 / d, el.v12 * el.E2 / d, el.G12
    U1 = (3 * Q11 + 3 * Q22 + 2 * Q12 + 4 * Q66) / 8
    U4 = (Q11 + Q22 + 6 * Q12 - 4 * Q66) / 8
    det = (h * U1) ** 2 - (h * U4) ** 2
    ex, ey = h * U1 / det, -h * U4 / det  # strain per unit Nx
    sigma2 = Q12 * ey + Q22 * ex  # 90° ply: fibres along y, so e1 = ey and e2 = ex
    return st.Yt / sigma2


def main():
    card = create_default_library().get("T300/5208")
    lam = Laminate.from_angles(card, ANGLES, PLY_T)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 5.0))
    for key, name in CRITERIA.items():
        e1 = envelope(lam, key, (0, 1))
        e2 = envelope(lam, key, (0, 2))
        ax1.plot(e1[:, 0], e1[:, 1], label=name, **STYLES[key])
        ax2.plot(e2[:, 0], e2[:, 1], label=name, **STYLES[key])
    ax1.set_xlabel("Nx [N/mm]")
    ax1.set_ylabel("Ny [N/mm]")
    ax1.set_title("Nx–Ny: Tsai-Wu alone has a long biaxial-compression lobe")
    ax2.set_xlabel("Nx [N/mm]")
    ax2.set_ylabel("Nxy [N/mm]")
    ax2.set_title("Nx–Nxy: Tsai-Wu is the most conservative in shear")
    for ax in (ax1, ax2):
        ax.axhline(0, color=TEXT_SECONDARY, lw=0.8)
        ax.axvline(0, color=TEXT_SECONDARY, lw=0.8)
        ax.set_aspect("equal", adjustable="datalim")
    handles, labels = ax1.get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=5, bbox_to_anchor=(0.5, 1.05))
    fig.text(0.0, -0.03, "T300/5208 [0/45/-45/90]s, 8 plies of 0.125 mm (h = 1 mm). First-ply failure, bottom, "
             "middle and top of every ply; no thermal residual stress.", fontsize=7.5, color=TEXT_SECONDARY)
    fig.tight_layout()
    save(fig, __file__, "laminate_failure_envelopes.png")

    cases = {"+Nx": [1, 0, 0], "-Nx": [-1, 0, 0], "+Ny": [0, 1, 0], "+Nxy": [0, 0, 1],
             "Nx = Ny": [1, 1, 0], "Nx = -Ny": [1, -1, 0]}
    print(f"{'case':<10}" + "".join(f"{n:>16}" for n in CRITERIA.values()) + "   [N/mm, ply angle, mode]")
    for case, direction in cases.items():
        cells = []
        for key in CRITERIA:
            r = first_ply_failure(lam, N=np.array(direction, float) * 1e3, criterion=key)
            cells.append(f"{r.load_factor:6.0f} {ANGLES[r.ply_index]:>3}° {r.mode.value[:5]}")
        print(f"{case:<10}" + "".join(f"{c:>16}" for c in cells))

    computed = first_ply_failure(lam, N=np.array([1e3, 0.0, 0.0]), criterion="max_stress").load_factor
    reference_check("maximum stress first-ply Nx against the hand calculation from the invariants",
                    computed, hand_uniaxial_nx(card, lam.thickness) / 1e3, 1e-10)


if __name__ == "__main__":
    main()
