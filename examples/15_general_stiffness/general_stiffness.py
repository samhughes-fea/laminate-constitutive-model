"""A repeating block of plies smeared into one material with a general stiffness.

A thick laminate that repeats [0/30] many times can be modelled as one homogeneous
material. Its effective stiffness is not orthotropic: it is monoclinic, with C16, C26
and C45 terms that nine engineering constants cannot hold. ``AnisotropicProperties3D``
takes the 6 x 6 stiffness itself.

* Left, the shear a tension Nx causes in the block turned to each angle: the smeared
  material and the plies agree, while an orthotropic card built from the block's own
  moduli misses the coupling at 0°.
* Right, the error of the smeared bending stiffness against the number of repeats.

The smearing assumes that every ply shares the in-plane strains and the out-of-plane
stresses. The reference check: the membrane stiffness A of the smeared material is
that of the plies, for one block or many.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from _shared.checks import reference_check
from _shared.plotting import SERIES, TEXT_SECONDARY, plt, save
from laminate_constitutive_model import (
    AnisotropicProperties3D,
    ElasticProperties3D,
    Laminate,
    MaterialCard,
    Ply,
    create_default_library,
    integrate_abd,
    is_monoclinic_z,
    is_orthotropic,
    laminate_compliance,
    ply_axes_3d,
    rotate_stiffness_3d,
)

BLOCK = [0, 30]
PLY_T = 0.125e-3
IN, OUT = [0, 1, 5], [2, 3, 4]  # Voigt rows [11, 22, 12] and [33, 23, 13]


def smear(stiffnesses, fractions):
    """Effective C of thin layers that share eps_in and sigma_out."""
    ii = io = oo = 0.0
    for C, v in zip(stiffnesses, fractions):
        inv = np.linalg.inv(C[np.ix_(OUT, OUT)])
        C_io = C[np.ix_(IN, OUT)]
        ii = ii + v * (C[np.ix_(IN, IN)] - C_io @ inv @ C_io.T)
        io = io + v * C_io @ inv
        oo = oo + v * inv
    C_oo = np.linalg.inv(oo)
    C = np.zeros((6, 6))
    C[np.ix_(OUT, OUT)] = C_oo
    C[np.ix_(IN, OUT)] = io @ C_oo
    C[np.ix_(OUT, IN)] = (io @ C_oo).T
    C[np.ix_(IN, IN)] = ii + io @ C_oo @ io.T
    return C


def main():
    ply = create_default_library().get("T300/5208")
    C = smear([rotate_stiffness_3d(ply.elastic.stiffness_matrix(), a) for a in BLOCK], [0.5, 0.5])
    law = AnisotropicProperties3D(C)
    # no strengths: those of the plies belong to the fibre axes, not to the block
    block = MaterialCard("smeared [0/30]", law, None, density=ply.density)
    print(f"monoclinic about z: {is_monoclinic_z(C)}, orthotropic: {is_orthotropic(C)}")
    print("C [GPa], order [11, 22, 33, 23, 13, 12]:")
    print(np.array2string(C / 1e9, precision=2, suppress_small=True))
    S = law.compliance_matrix()
    ortho = MaterialCard("orthotropic fit", ElasticProperties3D(
        E1=1 / S[0, 0], E2=1 / S[1, 1], E3=1 / S[2, 2], v12=-S[0, 1] / S[0, 0], v13=-S[0, 2] / S[0, 0],
        v23=-S[1, 2] / S[1, 1], G12=1 / S[5, 5], G13=1 / S[4, 4], G23=1 / S[3, 3]), None)

    def coupling(laminate):
        """gamma_xy / eps_x under Nx, curvature held at zero."""
        a = np.linalg.inv(integrate_abd(laminate)[:3, :3])
        return a[2, 0] / a[0, 0]

    phi = np.arange(-90, 91, 3)
    h = PLY_T * len(BLOCK)
    curves = {
        "plies [0/30]": [coupling(Laminate.from_angles(ply, [a + p for a in BLOCK], PLY_T)) for p in phi],
        "smeared, general C": [coupling(Laminate([Ply(block, h, p)])) for p in phi],
        "orthotropic fit": [coupling(Laminate([Ply(ortho, h, p)])) for p in phi],
    }
    repeats = np.array([1, 2, 4, 8, 16, 32])
    errors = []
    for n in repeats:
        exact = np.linalg.inv(laminate_compliance(Laminate.from_angles(ply, BLOCK * n, PLY_T))[3:, 3:])
        smeared = integrate_abd(Laminate([Ply(block, n * h)]))[3:, 3:]
        errors.append(np.abs(smeared - exact).max() / np.abs(exact).max())

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), layout="constrained")
    ax1.plot(phi, curves["plies [0/30]"], "o", ms=5, color=SERIES[0], label="plies [0/30]")
    ax1.plot(phi, curves["smeared, general C"], color=SERIES[1], label="smeared, general C")
    ax1.plot(phi, curves["orthotropic fit"], color=SERIES[2], ls=(0, (5, 2)), label="orthotropic fit")
    ax1.axhline(0.0, color=TEXT_SECONDARY, lw=0.8)
    ax1.set_xticks(np.arange(-90, 91, 45))
    ax1.set_xlabel("angle of the block [°]")
    ax1.set_ylabel("γxy / εx under Nx")
    ax1.set_title("Tension shears the block, even at 0°")
    ax1.legend()
    ax2.loglog(repeats, 100 * np.array(errors), "o-", color=SERIES[1], label="smeared against the plies")
    ax2.loglog(repeats, 100 * errors[-1] * (repeats[-1] / repeats) ** 2, color=TEXT_SECONDARY, lw=1.0,
               ls=(0, (5, 2)), label="slope −2")
    ax2.set_xticks(repeats, [str(n) for n in repeats])
    ax2.minorticks_off()
    ax2.set_xlabel("repeats of [0/30]")
    ax2.set_ylabel("error of the bending stiffness [%]")
    ax2.set_title("Bending needs a few repeats")
    ax2.legend()
    fig.supxlabel("T300/5208, plies of 0.125 mm. Bending stiffness of the plies with N = 0, (d block of ABD⁻¹)⁻¹.",
                  fontsize=7.5, color=TEXT_SECONDARY, x=0.01, ha="left")
    save(fig, __file__, "general_stiffness.png")

    at_zero = {k: v[len(phi) // 2] for k, v in curves.items()}
    print("gamma_xy / eps_x at 0°: " + ", ".join(f"{k} {v:+.3f}" for k, v in at_zero.items()))
    print("bending stiffness error [%]: " + ", ".join(f"{n}: {100 * e:.2f}" for n, e in zip(repeats, errors)))

    # a block tilted out of the laminate plane couples in-plane and transverse shear: refused as a ply
    tilt = law.rotated_to_axes(ply_axes_3d(0.0, [1, 0, 0], [0, np.cos(0.3), np.sin(0.3)]))
    try:
        Ply(MaterialCard("tilted block", tilt, None), h)
    except ValueError as err:
        print(f"tilted by 0.3 rad -> ValueError: {err}")

    A_ply = integrate_abd(Laminate.from_angles(ply, BLOCK * 3, PLY_T))[:3, :3]
    A_smeared = integrate_abd(Laminate([Ply(block, 3 * h)]))[:3, :3]
    reference_check("membrane stiffness A of the smeared [0/30] against the plies", A_smeared, A_ply, 1e-12)


if __name__ == "__main__":
    main()
