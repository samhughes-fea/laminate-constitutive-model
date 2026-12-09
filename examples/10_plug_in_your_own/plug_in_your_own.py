"""Plug in your own failure criterion and your own laminate theory.

The package finds criteria and theories by name, through two registries. Anything
registered there works everywhere a built-in name does: ``first_ply_failure``
takes the new criterion's name, and ``create_section_model`` the new theory's.

* A maximum strain criterion, written as a ``FailureCriterion`` subclass and
  registered as ``"max_strain"``. The figure compares its first-ply failure
  envelope with the built-in maximum stress one.
* A copy of classical laminated plate theory written from scratch as a
  ``SectionModel`` subclass, registered as ``"my-clpt"``, which reproduces the
  built-in ``"clpt"``.

The script ends with two reference checks: the max-strain first-ply Nx against a
hand calculation, and the copy's ABD and shear stiffness against the built-in.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from _shared.checks import reference_check
from _shared.plotting import SERIES, TEXT_SECONDARY, plt, save
from laminate_constitutive_model import (
    FailureCriterion,
    FailureMode,
    FailureResult,
    Laminate,
    SectionModel,
    TheoryKinematics,
    available_criteria,
    available_section_models,
    create_default_library,
    create_section_model,
    first_ply_failure,
    register_criterion,
    register_section_model,
)

PLY_T = 0.125e-3
ANGLES = [0, 45, -45, 90, 90, -45, 45, 0]


# ---------------------------------------------------------------------------
# 1. A criterion: maximum strain
# ---------------------------------------------------------------------------
class MaximumStrainCriterion(FailureCriterion):
    """Maximum strain: each ply strain against its allowable, strength / modulus.

    A criterion sees the stress and the strengths only, so a strain-based one
    carries the ply's elastic constants itself. The allowables are the strengths
    divided by the moduli, the usual choice when strain allowables are not tested.
    """

    name = "MaxStrain"

    def __init__(self, elastic):
        self.elastic = elastic

    def evaluate(self, stress, strength):
        s = np.asarray(stress, dtype=float)
        if s.shape == (3,):
            s = np.array([s[0], s[1], 0.0, 0.0, 0.0, s[2]])
        if s.shape != (6,):
            raise ValueError("stress must have 3 or 6 components")
        e = self.elastic.compliance_matrix() @ s  # [e1, e2, e3, g23, g13, g12]
        el = self.elastic
        ratios = {
            FailureMode.FIBER_TENSION if e[0] >= 0 else FailureMode.FIBER_COMPRESSION:
                e[0] * el.E1 / strength.Xt if e[0] >= 0 else -e[0] * el.E1 / strength.Xc,
            FailureMode.MATRIX_TENSION if e[1] >= 0 else FailureMode.MATRIX_COMPRESSION:
                e[1] * el.E2 / strength.Yt if e[1] >= 0 else -e[1] * el.E2 / strength.Yc,
            FailureMode.IN_PLANE_SHEAR: abs(e[5]) * el.G12 / strength.S12,
            FailureMode.DELAMINATION: max(abs(e[4]) * el.G13 / strength.S13, abs(e[3]) * el.G23 / strength.S23),
        }
        mode, index = max(ratios.items(), key=lambda kv: kv[1])
        index = float(index)
        return FailureResult(self.name, index, 1.0 / index if index > 0 else np.inf,
                             mode if index > 0 else FailureMode.NONE,
                             {m.value: float(v) for m, v in ratios.items()})


# ---------------------------------------------------------------------------
# 2. A theory: classical laminated plate theory, from scratch
# ---------------------------------------------------------------------------
class MyCLPT(SectionModel):
    """Classical laminated plate theory, written out: ABD by summing over the plies.

    A shell element asks a theory for ABD and the transverse shear stiffness A_s
    only, so these two methods are all a 6-DOF theory needs. Like the built-in, it
    is shear-rigid, imposed by a penalty on sum Qbar_s h.
    """

    name = "My CLPT"
    kinematics = TheoryKinematics(
        rank=11,
        family="equivalent single layer",
        inplane="u0 + z beta, linear in z, with beta = -grad w0",
        transverse="w0, constant",
        shear_strain="zero (imposed by a penalty)",
        extra_fields="0",
        adds="nothing: a copy of CLPT written for this example",
    )

    def __init__(self, penalty=1.0e3):
        self.penalty = float(penalty)

    def abd_matrix(self, laminate):
        A, B, D = np.zeros((3, 3)), np.zeros((3, 3)), np.zeros((3, 3))
        z = laminate.z_interfaces
        for ply, z0, z1 in zip(laminate.plies, z[:-1], z[1:]):
            A += ply.Q_bar * (z1 - z0)
            B += ply.Q_bar * (z1**2 - z0**2) / 2.0
            D += ply.Q_bar * (z1**3 - z0**3) / 3.0
        return np.block([[A, B], [B, D]])

    def transverse_shear_matrix(self, laminate):
        return self.penalty * sum(ply.Q_bar_s * ply.thickness for ply in laminate.plies)


def envelope(laminate, criterion, n=180):
    """First-ply failure resultants along n radial directions in the Nx-Ny plane [N/mm]."""
    theta = np.linspace(0.0, 2.0 * np.pi, n + 1)
    unit = np.column_stack([np.cos(theta), np.sin(theta)])
    factors = [first_ply_failure(laminate, N=[1e3 * c, 1e3 * s, 0.0], criterion=criterion).load_factor
               for c, s in unit]
    return unit * np.array(factors)[:, None]


def hand_uniaxial_nx(card, h):
    """Nx at first-ply failure under maximum strain, by hand [N/mm].

    A quasi-isotropic laminate has A11 = A22 = h U1 and A12 = h U4, and the same
    strain in every ply. Under Nx alone the 0° plies see e1 = ex, e2 = ey, the 90°
    plies the reverse, and the ±45° plies e1 = e2 = (ex + ey)/2 and |g12| = ex - ey.
    The first of these to reach its allowable gives the load.
    """
    el, st = card.elastic, card.strength
    d = 1.0 - el.v12 * el.v12 * el.E2 / el.E1
    Q11, Q22, Q12, Q66 = el.E1 / d, el.E2 / d, el.v12 * el.E2 / d, el.G12
    U1 = (3 * Q11 + 3 * Q22 + 2 * Q12 + 4 * Q66) / 8
    U4 = (Q11 + Q22 + 6 * Q12 - 4 * Q66) / 8
    det = (h * U1) ** 2 - (h * U4) ** 2
    ex, ey = h * U1 / det, -h * U4 / det  # strain per unit Nx [1/(N/m)]
    allowable = min(st.Xt / el.E1 / ex,                     # 0°: fibre tension
                    -st.Yc / el.E2 / ey,                    # 0°: transverse compression
                    st.Yt / el.E2 / ex,                     # 90°: transverse tension
                    -st.Xc / el.E1 / ey,                    # 90°: fibre compression
                    st.Yt / el.E2 / ((ex + ey) / 2),        # ±45°: transverse tension
                    st.S12 / el.G12 / (ex - ey))            # ±45°: in-plane shear
    return allowable / 1e3


def blocks(section):
    """A, B, D and A_s, each scaled to order 1, so a small error in D is not lost against A."""
    A, B, D = section.abd[:3, :3], section.abd[:3, 3:], section.abd[3:, 3:]
    a, d = np.abs(A).max(), np.abs(D).max()
    return np.concatenate([(A / a).ravel(), (B / np.sqrt(a * d)).ravel(), (D / d).ravel(),
                           (section.shear / np.abs(section.shear).max()).ravel()])


def main():
    card = create_default_library().get("T300/5208")
    lam = Laminate.from_angles(card, ANGLES, PLY_T)

    # The factory is any zero-argument callable; a lambda binds the card's constants.
    register_criterion("max_strain", lambda: MaximumStrainCriterion(card.elastic), overwrite=True)
    register_section_model("my-clpt", MyCLPT, overwrite=True)
    print("criteria:      ", ", ".join(available_criteria()))
    print("section models:", ", ".join(available_section_models()), "(hierarchy order)")

    fig, ax = plt.subplots(figsize=(6.4, 5.6), layout="constrained")
    for key, name, style in (("max_stress", "Maximum stress (built-in)", dict(color=SERIES[0])),
                             ("max_strain", "Maximum strain (registered here)", dict(color=SERIES[1], ls=(0, (5, 2))))):
        e = envelope(lam, key)
        ax.plot(e[:, 0], e[:, 1], label=name, **style)
    ax.axhline(0, color=TEXT_SECONDARY, lw=0.8)
    ax.axvline(0, color=TEXT_SECONDARY, lw=0.8)
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_xlabel("Nx [N/mm]")
    ax.set_ylabel("Ny [N/mm]")
    ax.set_title("First-ply failure: a registered criterion beside a built-in")
    ax.legend(loc="upper left", fontsize=8)
    fig.supxlabel("T300/5208 [0/45/-45/90]s, h = 1 mm; strain allowables = strength / modulus.",
                  fontsize=7.5, color=TEXT_SECONDARY)
    save(fig, __file__, "plug_in_your_own.png")

    print(f"\n{'case':<10}{'max stress':>30}{'max strain':>30}   [N/mm, ply angle, mode]")
    for case, direction in {"+Nx": [1, 0, 0], "-Nx": [-1, 0, 0], "Nx = Ny": [1, 1, 0],
                            "Nx = -Ny": [1, -1, 0], "+Nxy": [0, 0, 1]}.items():
        cells = []
        for key in ("max_stress", "max_strain"):
            r = first_ply_failure(lam, N=np.array(direction, float) * 1e3, criterion=key)
            cells.append(f"{r.load_factor:6.0f} {ANGLES[r.ply_index]:>3}° {r.mode.value}")
        print(f"{case:<10}" + "".join(f"{c:>30}" for c in cells))

    mine, builtin = create_section_model("my-clpt"), create_section_model("clpt")
    print(f"\n{mine.name}: {mine.dofs_per_node(lam)} DOFs per node, like {builtin.name}")

    computed = first_ply_failure(lam, N=[1e3, 0.0, 0.0], criterion="max_strain").load_factor
    reference_check("registered maximum strain first-ply Nx against the hand calculation",
                    computed, hand_uniaxial_nx(card, lam.thickness), 1e-10)
    reference_check("registered CLPT copy's A, B, D and A_s against the built-in CLPT",
                    blocks(mine.section_stiffness(lam)), blocks(builtin.section_stiffness(lam)), 1e-12)


if __name__ == "__main__":
    main()
