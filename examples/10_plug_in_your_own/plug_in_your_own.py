"""Plug in your own failure criterion and your own laminate theory.

The package finds criteria and theories by name, through two registries. Anything
registered there works everywhere a built-in name does: ``first_ply_failure``
takes the new criterion's name, and ``create_section_model`` the new theory's.

* A design strain limit: failure when the fibre strain of any ply passes 3000
  microstrain, written as a ``FailureCriterion`` subclass and registered as
  ``"fibre_strain_limit"``. The figure compares its first-ply failure envelope
  with the built-in maximum stress and maximum strain ones.
* A copy of classical laminated plate theory written from scratch as a
  ``SectionModel`` subclass, registered as ``"my-clpt"``, which reproduces the
  built-in ``"clpt"``.

The script ends with two reference checks: the strain-limit first-ply Nx
against a hand calculation, and the copy's ABD and shear stiffness against the built-in.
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
STRAIN_LIMIT = 3000e-6


# ---------------------------------------------------------------------------
# 1. A criterion: a design limit on the fibre strain
# ---------------------------------------------------------------------------
class FibreStrainLimit(FailureCriterion):
    """Fibre strain against one design limit, the same in tension and compression.

    Laminates sized for damage tolerance are often held to a design strain well below
    the ply's failure strain. A criterion sees the stress and the strengths only, so a
    strain-based one also needs the ply's elastic constants. ``first_ply_failure``
    asks ``for_material`` for the criterion to use in each ply; it returns a copy that
    carries that ply's constants, so the criterion also holds for a hybrid laminate.
    """

    name = "FibreStrainLimit"

    def __init__(self, limit, elastic=None):
        self.limit = float(limit)
        self.elastic = elastic

    def for_material(self, material):
        return FibreStrainLimit(self.limit, material.elastic)

    def evaluate(self, stress, strength):
        s = np.asarray(stress, dtype=float)
        if s.shape == (3,):
            s = np.array([s[0], s[1], 0.0, 0.0, 0.0, s[2]])
        if s.shape != (6,):
            raise ValueError("stress must have 3 or 6 components")
        e1 = self.elastic.compliance_matrix()[0] @ s
        index = float(abs(e1)) / self.limit
        if index == 0.0:
            return FailureResult(self.name, 0.0, np.inf, FailureMode.NONE)
        mode = FailureMode.FIBER_TENSION if e1 > 0 else FailureMode.FIBER_COMPRESSION
        return FailureResult(self.name, index, 1.0 / index, mode, {mode.value: index})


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
    """Nx at which the first fibre strain reaches the limit, by hand [N/mm].

    A quasi-isotropic laminate has A11 = A22 = h U1 and A12 = h U4, and the same
    strain in every ply. Under Nx alone the fibre strain is ex in the 0° plies, ey in
    the 90° ones and (ex + ey)/2 at ±45°. ex is the largest, so the 0° plies govern.
    """
    el = card.elastic
    d = 1.0 - el.v12 * el.v12 * el.E2 / el.E1
    Q11, Q22, Q12, Q66 = el.E1 / d, el.E2 / d, el.v12 * el.E2 / d, el.G12
    U1 = (3 * Q11 + 3 * Q22 + 2 * Q12 + 4 * Q66) / 8
    U4 = (Q11 + Q22 + 6 * Q12 - 4 * Q66) / 8
    ex = U1 / (h * (U1**2 - U4**2))  # strain per unit Nx [1/(N/m)]
    return STRAIN_LIMIT / ex / 1e3


def blocks(section):
    """A, B, D and A_s, each scaled to order 1, so a small error in D is not lost against A."""
    A, B, D = section.abd[:3, :3], section.abd[:3, 3:], section.abd[3:, 3:]
    a, d = np.abs(A).max(), np.abs(D).max()
    return np.concatenate([(A / a).ravel(), (B / np.sqrt(a * d)).ravel(), (D / d).ravel(),
                           (section.shear / np.abs(section.shear).max()).ravel()])


def main():
    card = create_default_library().get("T300/5208")
    lam = Laminate.from_angles(card, ANGLES, PLY_T)

    # The factory is any zero-argument callable; a lambda binds the limit.
    register_criterion("fibre_strain_limit", lambda: FibreStrainLimit(STRAIN_LIMIT), overwrite=True)
    register_section_model("my-clpt", MyCLPT, overwrite=True)
    print("criteria:      ", ", ".join(available_criteria()))
    print("section models:", ", ".join(available_section_models()), "(hierarchy order)")

    fig, ax = plt.subplots(figsize=(6.4, 5.6), layout="constrained")
    for key, name, style in (
            ("max_stress", "Maximum stress (built-in)", dict(color=SERIES[0])),
            ("max_strain", "Maximum strain (built-in)", dict(color=SERIES[1], ls=(0, (5, 2)))),
            ("fibre_strain_limit", "Fibre strain limit, 3000 µε (registered here)", dict(color=SERIES[2], lw=2.2))):
        e = envelope(lam, key)
        ax.plot(e[:, 0], e[:, 1], label=name, **style)
    ax.axhline(0, color=TEXT_SECONDARY, lw=0.8)
    ax.axvline(0, color=TEXT_SECONDARY, lw=0.8)
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_xlabel("Nx [N/mm]")
    ax.set_ylabel("Ny [N/mm]")
    ax.set_title("First-ply failure: a registered criterion beside two built-in")
    ax.legend(loc="lower right", fontsize=8)
    fig.supxlabel("T300/5208 [0/45/-45/90]s, h = 1 mm; maximum strain allowables = strength / modulus.",
                  fontsize=7.5, color=TEXT_SECONDARY)
    save(fig, __file__, "plug_in_your_own.png")

    keys = ("max_stress", "max_strain", "fibre_strain_limit")
    print(f"\n{'case':<10}" + "".join(f"{k:>30}" for k in keys) + "   [N/mm, ply angle, mode]")
    for case, direction in {"+Nx": [1, 0, 0], "-Nx": [-1, 0, 0], "Nx = Ny": [1, 1, 0],
                            "Nx = -Ny": [1, -1, 0], "+Nxy": [0, 0, 1]}.items():
        cells = []
        for key in keys:
            r = first_ply_failure(lam, N=np.array(direction, float) * 1e3, criterion=key)
            cells.append(f"{r.load_factor:6.0f} {ANGLES[r.ply_index]:>3}° {r.mode.value}")
        print(f"{case:<10}" + "".join(f"{c:>30}" for c in cells))

    mine, builtin = create_section_model("my-clpt"), create_section_model("clpt")
    print(f"\n{mine.name}: {mine.dofs_per_node(lam)} DOFs per node, like {builtin.name}")

    computed = first_ply_failure(lam, N=[1e3, 0.0, 0.0], criterion="fibre_strain_limit").load_factor
    reference_check("registered fibre strain limit's first-ply Nx against the hand calculation",
                    computed, hand_uniaxial_nx(card, lam.thickness), 1e-10)
    reference_check("registered CLPT copy's A, B, D and A_s against the built-in CLPT",
                    blocks(mine.section_stiffness(lam)), blocks(builtin.section_stiffness(lam)), 1e-12)


if __name__ == "__main__":
    main()
