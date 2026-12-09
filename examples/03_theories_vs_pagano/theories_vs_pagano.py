"""Four through-thickness theories against Pagano's exact 3D solution.

A simply supported square [0/90/90/0] plate carries a doubly sinusoidal load. The
exact solution (``PaganoPlate``) makes no assumption through the thickness; each
theory is put on the same plate with its Navier solution (``NavierPlate``), so the
difference is the theory's error alone.

* Left, the normalised centre deflection against span-to-thickness ratio a/h.
* Middle, sigma_x through the thickness of the thick plate (a/h = 4).
* Right, tau_xz through the thickness at a/h = 4, recovered from equilibrium.

The script ends with the delamination-onset load of each interface at a/h = 4 and a
reference check against the published exact deflection of the thin plate.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from _shared.checks import reference_check
from _shared.plotting import MODEL_COLOURS, REFERENCE, TEXT_SECONDARY, plt, save
from laminate_constitutive_model import (
    DelaminationOnsetCriterion,
    ElasticProperties3D,
    Laminate,
    MaterialCard,
    NavierPlate,
    PaganoPlate,
    create_default_library,
    create_section_model,
)

E2 = 1e9  # the results are normalised, so only the ratios of the constants matter
CARD = MaterialCard(
    name="Pagano",
    elastic=ElasticProperties3D(E1=25 * E2, E2=E2, E3=E2, v12=0.25, v23=0.25, v13=0.25,
                                G12=0.5 * E2, G23=0.2 * E2, G13=0.5 * E2),
    # a real ply's strengths, so the delamination check has numbers to work with
    strength=create_default_library().get("T300/5208").strength,
)
LAMINATE = Laminate.from_angles(CARD, [0, 90, 90, 0], 0.25)  # h = 1
THEORIES = {
    "CLPT": create_section_model("clpt"),
    "FSDT": create_section_model("fsdt"),
    "RZT": create_section_model("rzt"),
    "Layerwise": create_section_model("layerwise", sublayers=4),
}
SPANS = np.array([4, 5, 7, 10, 15, 20, 30, 50, 100])
THICK = 4
PUBLISHED_W_100 = 0.4347  # Pagano and Hatfield (1972), a/h = 100


def deflections():
    exact = np.array([PaganoPlate(LAMINATE, S, S).nondimensional()["w"] for S in SPANS])
    theory = {name: np.array([NavierPlate(model, LAMINATE, S, S).nondimensional()["w"] for S in SPANS])
              for name, model in THEORIES.items()}
    return exact, theory


def profiles(S):
    """sigma_x / (q0 S^2) at the centre and tau_xz / (q0 S) at x = 0, through the thickness."""
    exact = PaganoPlate(LAMINATE, S, S).profile(41)
    out = {"Exact": (exact.z, exact.sigma_x / S**2, exact.tau_xz / S)}
    for name, model in THEORIES.items():
        plate = NavierPlate(model, LAMINATE, S, S)
        zs, sx, txz = [], [], []
        for k, (zb, zt) in enumerate(LAMINATE.ply_bounds()):
            for z in np.linspace(zb, zt, 21):
                side = "below" if z == zt else "above"
                zs.append(z)
                sx.append(plate.in_plane_stress(z, side)[0] / S**2)
                txz.append(plate.equilibrium_shear_stress(z)[0] / S)
        out[name] = (np.array(zs), np.array(sx), np.array(txz))
    return out


def delamination_onset(S, q0=1e6):
    """Load q0 at which each 0/90 interface reaches delamination onset at (0, b/2), exact solution.

    At the edge centre sigma_z is zero and tau_yz vanishes, so the interface carries
    tau_xz alone and the Brewer-Lagace index is (tau_xz / S13)^2.
    """
    plate = PaganoPlate(LAMINATE, S, S, q0=q0)
    criterion = DelaminationOnsetCriterion()
    out = []
    plies = LAMINATE.plies
    for k, z in enumerate(LAMINATE.z_interfaces[1:-1]):
        if plies[k].angle == plies[k + 1].angle:
            continue  # the 90/90 mid-plane is not an interface between different plies
        X, _ = plate.state_at(float(z))
        stress = np.array([0.0, 0.0, 0.0, 0.0, X[3], 0.0])  # [s11, s22, s33, t23, t13, t12]
        out.append((float(z), criterion.evaluate(stress, CARD.strength).strength_ratio * q0))
    return out


def main():
    exact, theory = deflections()
    prof = profiles(THICK)
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.0, 4.4), gridspec_kw={"width_ratios": [1.2, 1, 1]})

    ax1.plot(SPANS, exact, color=REFERENCE, ls=(0, (4, 2)), label="Exact (Pagano)")
    for name, w in theory.items():
        ax1.plot(SPANS, w, color=MODEL_COLOURS[name], label=name)
    ax1.set_xscale("log")
    ax1.set_xticks(SPANS[[0, 3, 5, 7, 8]], labels=[str(s) for s in SPANS[[0, 3, 5, 7, 8]]])
    ax1.set_xlabel("a/h")
    ax1.set_ylabel("w̄ = 100 E2 h³ w / (q0 a⁴)")
    ax1.set_title("CLPT misses most of the thick-plate deflection")

    for name, (z, sx, txz) in prof.items():
        style = dict(color=REFERENCE, ls=(0, (4, 2))) if name == "Exact" else dict(color=MODEL_COLOURS[name])
        ax2.plot(sx, z, **style)
        ax3.plot(txz, z, **style)
    ax2.set_xlabel("σx / (q0 S²) at the centre")
    ax2.set_title(f"σx at a/h = {THICK}")
    ax3.set_xlabel("τxz / (q0 S) at x = 0, from equilibrium")
    ax3.set_title(f"τxz at a/h = {THICK}")
    for ax in (ax2, ax3):
        ax.set_ylabel("z / h")
        for zi in LAMINATE.z_interfaces[1:-1]:
            ax.axhline(zi, color=TEXT_SECONDARY, lw=0.6, ls=":")
    handles, labels = ax1.get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=5, bbox_to_anchor=(0.5, 1.06))
    fig.text(0.0, -0.04, "Square [0/90/90/0] plate, simply supported, q = q0 sin(πx/a) sin(πy/a). E1/E2 = 25, "
             "G12 = G13 = 0.5 E2, G23 = 0.2 E2, ν = 0.25. FSDT k = 5/6; layerwise with 4 layers per ply.",
             fontsize=7.5, color=TEXT_SECONDARY)
    fig.tight_layout()
    save(fig, __file__, "theories_vs_pagano.png")

    print(f"{'a/h':>5}{'exact':>9}" + "".join(f"{n:>11}" for n in THEORIES))
    for i, S in enumerate(SPANS):
        print(f"{S:5d}{exact[i]:9.4f}" + "".join(f"{theory[n][i]:11.4f}" for n in THEORIES))
    for z, q in delamination_onset(THICK):
        print(f"a/h = {THICK}: interface z/h = {z:+.2f} reaches delamination onset at q0 = {q / 1e6:.1f} MPa")

    reference_check("exact w̄ at a/h = 100 against Pagano and Hatfield (1972)", exact[-1], PUBLISHED_W_100, 1e-3)


if __name__ == "__main__":
    main()
