"""Transverse shear of a foam-core sandwich plate: which shear correction to use.

First-order theory multiplies the shear stiffness of the section by a correction
factor. The usual 5/6 is right for a homogeneous section, but in a sandwich it counts the
stiff faces, which carry almost no transverse shear. ``FSDTModel("equilibrium")``
takes the factor from the shear stress that balances the bending stress instead.

* Left, the transverse shear stiffness against core thickness for both factors, with
  the classical sandwich value G_c d^2 / t_c.
* Right, the centre deflection of a simply supported square plate against its
  span-to-thickness ratio, relative to Pagano's exact 3D solution.

The reference checks compare the equilibrium stiffness with the energy of the shear
stress in a symmetric three-layer section, integrated by hand, and the deflection it
gives with the exact one.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from _shared.checks import reference_check
from _shared.plotting import MODEL_COLOURS, REFERENCE, SERIES, TEXT_SECONDARY, plt, save
from laminate_constitutive_model import (
    CLPTModel,
    ElasticProperties3D,
    FSDTModel,
    Laminate,
    MaterialCard,
    NavierPlate,
    PaganoPlate,
    Ply,
    RefinedZigZagModel,
    create_default_library,
    equilibrium_shear_correction,
)

FOAM = MaterialCard("foam core", ElasticProperties3D.isotropic(105e6, 0.31), None, density=80.0,
                    description="Illustrative structural foam")
FACE_T = 1.0e-3
CORE_T = 20.0e-3


def sandwich(face, core_t, face_t=FACE_T):
    """One 0° ply each side of the core."""
    return Laminate([Ply(face, face_t), Ply(FOAM, core_t), Ply(face, face_t)])


def shear_stiffness_by_hand(E_f, G_f, E_c, G_c, face_t, core_t):
    """A = 1 / int(tau^2 / G) of a symmetric three-layer section under a unit shear resultant."""
    a, b = core_t / 2, core_t / 2 + face_t
    D = 2 / 3 * (E_c * a**3 + E_f * (b**3 - a**3))
    # core: tau = (p - q z^2) / D; faces: tau = E_f (b^2 - z^2) / (2 D)
    p, q = E_f * (b**2 - a**2) / 2 + E_c * a**2 / 2, E_c / 2
    core = p**2 * a - 2 * p * q * a**3 / 3 + q**2 * a**5 / 5
    face = E_f**2 / 4 * (b**4 * (b - a) - 2 * b**2 * (b**3 - a**3) / 3 + (b**5 - a**5) / 5)
    return D**2 / (2 * core / G_c + 2 * face / G_f)


def main():
    face = create_default_library().get("T300/5208")
    G_c = FOAM.elastic.G13

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), layout="constrained")
    cores = np.geomspace(1e-3, 60e-3, 40)
    stiffness = {name: np.array([model.transverse_shear_matrix(sandwich(face, c))[1, 1] for c in cores])
                 for name, model in (("k = 5/6", FSDTModel()), ("equilibrium", FSDTModel("equilibrium")))}
    ax1.loglog(cores * 1e3, stiffness["k = 5/6"] / 1e6, color=SERIES[1], label="FSDT, k = 5/6")
    ax1.loglog(cores * 1e3, stiffness["equilibrium"] / 1e6, color=SERIES[4], label="FSDT, equilibrium")
    ax1.loglog(cores * 1e3, G_c * (cores + FACE_T) ** 2 / cores / 1e6, color=REFERENCE, lw=1.2, ls=(0, (5, 2)),
               label="sandwich theory, $G_c d^2/t_c$")
    ax1.set_xlabel("core thickness [mm]")
    ax1.set_ylabel("shear stiffness $A_{xz}$ [MN/m]")
    ax1.set_title("5/6 counts the faces; equilibrium does not")
    ax1.legend()

    lam = sandwich(face, CORE_T)
    ratios = np.array([4, 6, 10, 15, 20, 30, 50, 100])
    exact = np.array([PaganoPlate(lam, r * lam.thickness, r * lam.thickness).nondimensional()["w"] for r in ratios])
    models = (("CLPT", CLPTModel(), MODEL_COLOURS["CLPT"]), ("FSDT, k = 5/6", FSDTModel(), MODEL_COLOURS["FSDT"]),
              ("FSDT, equilibrium", FSDTModel("equilibrium"), SERIES[4]),
              ("RZT", RefinedZigZagModel(), MODEL_COLOURS["RZT"]))
    print("a/h   " + "".join(f"{name:>20s}" for name, _, _ in models) + "   (w / exact)")
    curves = {}
    for name, model, colour in models:
        w = [NavierPlate(model, lam, r * lam.thickness, r * lam.thickness).nondimensional()["w"] for r in ratios]
        curves[name] = np.array(w) / exact
        ax2.semilogx(ratios, curves[name], color=colour, marker="o", ms=4, label=name)
    for i, r in enumerate(ratios):
        print(f"{r:<6d}" + "".join(f"{curves[name][i]:20.3f}" for name, _, _ in models))
    ax2.axhline(1.0, color=REFERENCE, lw=1.2, ls=(0, (5, 2)))
    ax2.set_xticks(ratios, [str(r) for r in ratios])
    ax2.minorticks_off()
    ax2.set_ylim(0, 1.15)
    ax2.set_xlabel("span over thickness, a/h")
    ax2.set_ylabel("centre deflection / exact")
    ax2.set_title("20 mm core: 5/6 is far too stiff")
    ax2.legend(loc="lower right")
    fig.supxlabel("0° T300/5208 faces of 1 mm on an isotropic foam core (E = 105 MPa, ν = 0.31, illustrative). "
                  "Square plate, simply supported, sinusoidal load.", fontsize=7.5, color=TEXT_SECONDARY, x=0.01,
                  ha="left")
    save(fig, __file__, "sandwich_shear.png")

    k_yz, k_xz = equilibrium_shear_correction(lam)
    A = FSDTModel("equilibrium").transverse_shear_matrix(lam)[1, 1]
    print(f"20 mm core: k_yz = {k_yz:.4f}, k_xz = {k_xz:.4f}; A_xz = {A / 1e6:.3f} MN/m, "
          f"G_c d^2/t_c = {G_c * (CORE_T + FACE_T) ** 2 / CORE_T / 1e6:.3f}, "
          f"k = 5/6 gives {FSDTModel().transverse_shear_matrix(lam)[1, 1] / 1e6:.3f}")
    by_hand = shear_stiffness_by_hand(face.elastic.reduced_stiffness()[0, 0], face.elastic.G13,
                                      FOAM.elastic.reduced_stiffness()[0, 0], G_c, FACE_T, CORE_T)
    reference_check("equilibrium shear stiffness of the sandwich against the three-layer integral", A, by_hand, 1e-10)
    thin = ratios >= 10
    reference_check("centre deflection with the equilibrium factor against Pagano, a/h = 10 to 100",
                    curves["FSDT, equilibrium"][thin], np.ones(thin.sum()), 1e-2)


if __name__ == "__main__":
    main()
