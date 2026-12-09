"""Ply stress and strain through the thickness of a quasi-isotropic laminate.

A [0/45/-45/90]s T300/5208 laminate carries a membrane force Nx and a bending moment
Mx together. ``solve_strains`` turns the resultants into mid-plane strain and
curvature through the ABD matrix, and ``ply_stress_strain`` recovers the stress and
strain at the bottom, middle and top of every ply.

* Left, the strain ex: continuous and linear through the thickness.
* Middle, the stress sx: linear within each ply but jumping at every interface,
  because each ply has its own stiffness in the x direction.
* Right, the stress in material axes (s1, s2, t12): what a failure criterion sees.

The script ends with a reference check: the recovered ply stresses, integrated
through the thickness, give back the applied Nx and Mx.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from _shared.checks import reference_check
from _shared.plotting import SERIES, TEXT_SECONDARY, plt, save
from laminate_constitutive_model import (
    Laminate,
    create_default_library,
    ply_stress_strain,
    reuter_matrix,
    solve_strains,
    strain_transformation,
    stress_transformation,
)

PLY_T = 0.125e-3
ANGLES = [0, 45, -45, 90, 90, -45, 45, 0]
N = np.array([100e3, 0.0, 0.0])  # Nx = 100 N/mm
M = np.array([10.0, 0.0, 0.0])  # Mx = 10 N mm/mm


def resultants(rec, laminate):
    """Integrate the recovered stress through the thickness, exactly (linear in each ply)."""
    N_out, M_out = np.zeros(3), np.zeros(3)
    for k in range(laminate.n_plies):
        rows = np.flatnonzero(rec.ply_index == k)
        bottom, top = rows[np.argmin(rec.z[rows])], rows[np.argmax(rec.z[rows])]
        zb, zt = rec.z[bottom], rec.z[top]
        sb, st = rec.stress_global[bottom], rec.stress_global[top]
        N_out += 0.5 * (sb + st) * (zt - zb)
        M_out += (zt - zb) / 6.0 * (sb * (2 * zb + zt) + st * (zb + 2 * zt))
    return N_out, M_out


def main():
    card = create_default_library().get("T300/5208")
    lam = Laminate.from_angles(card, ANGLES, PLY_T)
    eps0, kappa = solve_strains(lam, N, M)
    rec = ply_stress_strain(lam, eps0, kappa, positions=("bottom", "top"))
    z_mm = rec.z * 1e3

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(12.5, 4.6), sharey=True)
    ax1.plot(rec.strain_global[:, 0] * 1e6, z_mm, color=SERIES[0])
    ax1.set_xlabel("εx [µε]")
    ax1.set_ylabel("z [mm]")
    ax1.set_title("Strain is continuous")
    ax2.plot(rec.stress_global[:, 0] / 1e6, z_mm, color=SERIES[0])
    ax2.set_xlabel("σx [MPa]")
    ax2.set_title("Stress jumps at every interface")
    for i, (label, colour) in enumerate(zip(("σ1", "σ2", "τ12"), SERIES)):
        ax3.plot(rec.stress_material[:, i] / 1e6, z_mm, color=colour, label=label)
    ax3.set_xlabel("stress in ply axes [MPa]")
    ax3.set_title("The fibres carry the load")
    ax3.legend(loc="lower right")
    for ax in (ax1, ax2, ax3):
        ax.axvline(0, color=TEXT_SECONDARY, lw=0.8)
        for z in lam.z_interfaces[1:-1] * 1e3:
            ax.axhline(z, color=TEXT_SECONDARY, lw=0.5, ls=":")
    for k, (zb, zt) in enumerate(lam.ply_bounds()):
        ax1.text(0.98, 0.5 * (zb + zt) * 1e3, (f"{ANGLES[k]:+d}°" if abs(ANGLES[k]) == 45 else f"{ANGLES[k]}°"), transform=ax1.get_yaxis_transform(),
                 ha="right", va="center", fontsize=7.5, color=TEXT_SECONDARY)
    fig.text(0.0, -0.04, "T300/5208 [0/45/-45/90]s, 8 plies of 0.125 mm, under Nx = 100 N/mm and Mx = 10 N·mm/mm.",
             fontsize=7.5, color=TEXT_SECONDARY)
    fig.tight_layout()
    save(fig, __file__, "ply_stress_through_thickness.png")

    print(f"eps0 = {eps0 * 1e6} µε, kappa = {kappa} 1/m")
    print(f"{'ply':>4}{'angle':>7}{'pos':>8}{'z [mm]':>9}{'sx':>9}{'s1':>9}{'s2':>9}{'t12':>9}   [MPa]")
    for i in range(len(rec.z)):
        k = int(rec.ply_index[i])
        print(f"{k:4d}{ANGLES[k]:7d}{rec.position[i]:>8}{z_mm[i]:9.3f}" +
              "".join(f"{v / 1e6:9.1f}" for v in (rec.stress_global[i, 0], *rec.stress_material[i])))

    # the same rotation by hand, for the top of the +45° ply (sample 3)
    i = 3
    T, R = stress_transformation(ANGLES[1]), reuter_matrix()
    by_hand_stress = T @ rec.stress_global[i]                        # {s1, s2, t12} = T {sx, sy, txy}
    by_hand_strain = R @ T @ np.linalg.inv(R) @ rec.strain_global[i]  # engineering shear strain needs Reuter's R
    print(f"\n+45° ply, top: T sigma_xy = {by_hand_stress / 1e6} MPa, "
          f"R T R^-1 eps_xy = {by_hand_strain * 1e6} µε")
    print("strain_transformation(45) equals R T R^-1:",
          np.allclose(strain_transformation(ANGLES[1]), R @ T @ np.linalg.inv(R), rtol=0, atol=1e-15))
    reference_check("stress and strain rotated by hand with T and R T R^-1 against ply_stress_strain (+45° ply)",
                    np.concatenate([by_hand_stress / 1e6, by_hand_strain * 1e6]),
                    np.concatenate([rec.stress_material[i] / 1e6, rec.strain_material[i] * 1e6]), 1e-12)

    N_out, M_out = resultants(rec, lam)
    reference_check("integrated ply stresses give back the applied N and M",
                    np.concatenate([N_out / 1e3, M_out]), np.concatenate([N / 1e3, M]), 1e-12)


if __name__ == "__main__":
    main()
