"""Measure the error of every V-manual check and write the tables in docs/v/measured/.

    python scripts/validation.py            # measure and rewrite the tables
    python scripts/validation.py --check    # exit 1 if a measured error exceeds its tolerance

Each check evaluates the package against a closed form, an independent computation
or a published value, and reports the error as a relative norm,
max|computed - reference| / max|reference|, unless its row says otherwise. The
tolerance is the one the named test asserts. The docs workflow runs this script
before the build, so the published tables show the errors of the code being
documented.
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Callable, Dict, List

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from laminate_constitutive_model import (  # noqa: E402
    CircularHole,
    AnisotropicProperties3D,
    CLPTModel,
    CohesiveLaw,
    DampingProperties,
    DelaminatedEdge,
    DelaminationOnsetCriterion,
    ElasticProperties3D,
    FailureCriterion,
    FailureMode,
    FailureResult,
    FreeEdge,
    FSDTModel,
    HashinCriterion,
    HygrothermalEngine,
    HygrothermalProperties,
    HygrothermalState,
    InterlaminarToughness,
    Laminate,
    LayerwiseModel,
    MaterialCard,
    MaximumStrainCriterion,
    MaximumStressCriterion,
    NavierPlate,
    PaganoPlate,
    PuckCriterion,
    Ply,
    PlyDrop,
    PuckParameters,
    RefinedZigZagModel,
    SectionModel,
    StrengthProperties3D,
    TemperatureDependentMaterial,
    ThroughThicknessProfile,
    TsaiHillCriterion,
    TsaiWuCriterion,
    abd_derivatives,
    bending_constants,
    benzeggagh_kenane,
    coupled_delamination_onset,
    create_default_library,
    equilibrium_shear_correction,
    first_ply_failure,
    free_resultant_derivatives,
    hashin_exposure,
    hashin_mode_exposures,
    integrate_abd,
    interlaminar_stress,
    interlaminar_stress_from_resultants,
    laminate_at_temperature,
    laminate_compliance,
    max_strain_exposure,
    max_strain_exposure_gradient,
    max_stress_exposure,
    membrane_constants,
    ply_axes_3d,
    ply_exposure_gradients,
    ply_exposures,
    ply_stress_strain,
    puck_exposure,
    q_bar_from_invariants,
    rotate_stiffness_3d,
    rotate_stiffness_to_axes,
    solve_strains,
    stiffness_invariants,
    strain_rotation_3d,
    stress_rotation_3d,
    transform_reduced_stiffness,
    transform_reduced_stiffness_derivative,
    transverse_shear_derivatives,
    tsai_wu_exposure,
)
from laminate_constitutive_model.laminate_elasticity_3d import _expm  # noqa: E402
from laminate_constitutive_model.laminate_kinematics import strain_operators_at  # noqa: E402

OUT = ROOT / "docs" / "v" / "measured"
trapezoid = getattr(np, "trapezoid", None) or np.trapz  # type: ignore[attr-defined]

CFRP = create_default_library().get("T300/5208")
UNSYM = Laminate.from_angles(CFRP, [0, 30, -60, 90], 0.25e-3)


def rel(computed, reference) -> float:
    """max|computed - reference| / max|reference| (absolute when the reference is zero)."""
    c, r = np.asarray(computed, dtype=float), np.asarray(reference, dtype=float)
    scale = np.abs(r).max()
    return float(np.abs(c - r).max() / (scale if scale > 0 else 1.0))


@dataclass
class Check:
    key: str
    check: str
    reference: str
    measure: Callable[[], float]
    tolerance: float
    test: str
    unit: str = "rel."


CHECKS: List[Check] = []


def check(key, text, reference, tolerance, test, unit="rel."):
    def register(fn):
        CHECKS.append(Check(key, text, reference, fn, tolerance, test, unit))
        return fn
    return register


# --- V1 Ply and laminate closed forms ---------------------------------------------------

@check("V1", "Q against (R1.17)", "closed form", 1e-12, "test_reduced_stiffness_matches_closed_form")
def _():
    e = CFRP.elastic
    d = 1 - e.v12 * e.v21
    Q = np.array([[e.E1 / d, e.v12 * e.E2 / d, 0], [e.v12 * e.E2 / d, e.E2 / d, 0], [0, 0, e.G12]])
    return rel(e.reduced_stiffness(), Q)


@check("V1", "Q equals the inverse of the condensed 3D compliance", "independent computation", 1e-8,
       "test_reduced_stiffness_equals_condensed_3d_compliance")
def _():
    S = np.linalg.inv(CFRP.elastic.stiffness_matrix())
    idx = [0, 1, 5]
    return rel(np.linalg.inv(S[np.ix_(idx, idx)]), CFRP.elastic.reduced_stiffness())


@check("V1", "3D rotations: T_eps^-1 = T_sigma^T, -90° to 90°", "identity", 1e-8, "test_3d_rotations_are_consistent")
def _():
    return max(rel(np.linalg.inv(strain_rotation_3d(t)), stress_rotation_3d(t).T) for t in np.linspace(-90, 90, 37))


@check("V1", "Q̄ by the Reuter matrix against the invariant form, -90° to 90°", "closed form (R2.10)", 1e-8,
       "test_q_bar_reuter_equals_invariant_form")
def _():
    return max(rel(Ply(CFRP, 1e-3, t).Q_bar, q_bar_from_invariants(Ply(CFRP, 1e-3, t).Q, t))
               for t in np.linspace(-90, 90, 37))


@check("V1", "Q̄ against the plane stress condensation of the rotated 3D stiffness, 30°", "independent computation",
       1e-8, "test_q_bar_matches_rotated_3d_stiffness")
def _():
    S_bar = np.linalg.inv(rotate_stiffness_3d(CFRP.elastic.stiffness_matrix(), 30.0))
    idx = [0, 1, 5]
    return rel(transform_reduced_stiffness(CFRP.elastic.reduced_stiffness(), 30.0),
               np.linalg.inv(S_bar[np.ix_(idx, idx)]))


@check("V1", "ABD of one ply: A = Qh, B = 0, D = Qh³/12", "closed form", 1e-12,
       "test_abd_of_single_orthotropic_ply_matches_closed_form")
def _():
    h = 1e-3
    abd = integrate_abd(Laminate.from_angles(CFRP, [0], h))
    Q = CFRP.elastic.reduced_stiffness()
    ref = np.block([[Q * h, np.zeros((3, 3))], [np.zeros((3, 3)), Q * h**3 / 12]])
    return rel(abd, ref)


@check("V1", "[0/90] coupling B11 = (Q22 - Q11) h_k² / 2", "closed form", 1e-12, "test_cross_ply_coupling_b11")
def _():
    t = 0.5e-3
    lam = Laminate.from_angles(CFRP, [0, 90], t)
    Q = CFRP.elastic.reduced_stiffness()
    return rel(integrate_abd(lam)[0, 3], (Q[1, 1] - Q[0, 0]) * t**2 / 2)


@check("V1", "offset e: B + eA and D + 2eB + e²A", "closed form (parallel-axis rule)", 1e-12,
       "test_offset_moves_b_and_d_by_the_parallel_axis_rule")
def _():
    e = 0.7e-3
    base = integrate_abd(UNSYM)
    A, B, D = base[:3, :3], base[:3, 3:], base[3:, 3:]
    shifted = integrate_abd(Laminate.from_angles(CFRP, [0, 30, -60, 90], 0.25e-3, offset=e))
    ref = np.block([[A, B + e * A], [B + e * A, D + 2 * e * B + e * e * A]])
    return rel(shifted, ref)


@check("V1", "compliance abd times ABD is the identity", "identity", 1e-10, "test_compliance_is_the_inverse_of_abd")
def _():
    return rel(laminate_compliance(UNSYM) @ integrate_abd(UNSYM), np.eye(6))


@check("V1", "constants of one 0° ply: E1, E2, G12, ν12, membrane and bending", "closed form", 1e-12,
       "test_single_ply_constants_are_the_ply_constants")
def _():
    e = CFRP.elastic
    lam = Laminate.from_angles(CFRP, [0], 1e-3)
    ref = [e.E1, e.E2, e.G12, e.v12]
    return max(rel([c.Ex, c.Ey, c.Gxy, c.nu_xy], ref) for c in (membrane_constants(lam), bending_constants(lam)))


@check("V1", "Ex, Ey, Gxy, νxy of one 30° ply against the off-axis formulae", "closed form (Jones 1999)", 1e-12,
       "test_off_axis_ply_constants_match_closed_form")
def _():
    e = CFRP.elastic
    c, s = np.cos(np.radians(30.0)), np.sin(np.radians(30.0))
    inv_ex = c**4 / e.E1 + (1 / e.G12 - 2 * e.v12 / e.E1) * s**2 * c**2 + s**4 / e.E2
    inv_ey = s**4 / e.E1 + (1 / e.G12 - 2 * e.v12 / e.E1) * s**2 * c**2 + c**4 / e.E2
    inv_g = 2 * (2 / e.E1 + 2 / e.E2 + 4 * e.v12 / e.E1 - 1 / e.G12) * s**2 * c**2 + (s**4 + c**4) / e.G12
    nu = (e.v12 / e.E1 * (s**4 + c**4) - (1 / e.E1 + 1 / e.E2 - 1 / e.G12) * s**2 * c**2) / inv_ex
    got = membrane_constants(Laminate.from_angles(CFRP, [30.0], 1e-3))
    return max(rel(a, b) for a, b in
               [(got.Ex, 1 / inv_ex), (got.Ey, 1 / inv_ey), (got.Gxy, 1 / inv_g), (got.nu_xy, nu)])


@check("V1", "quasi-isotropic [0/45/-45/90]s: E = (U1² - U4²)/U1, ν = U4/U1, G = U5", "closed form (Tsai and Pagano 1968)",
       1e-12, "test_quasi_isotropic_constants_match_invariants")
def _():
    U1, _, _, U4, U5 = stiffness_invariants(CFRP.elastic.reduced_stiffness())
    got = membrane_constants(Laminate.from_angles(CFRP, [0, 45, -45, 90, 90, -45, 45, 0], 0.125e-3))
    E = (U1**2 - U4**2) / U1
    return max(rel(got.Ex, E), rel(got.Ey, E), rel(got.nu_xy, U4 / U1), rel(got.Gxy, U5))


@check("V1", "Kaw's [0/90/0] cooled by 75 K: mid-plane strains", "published (Kaw 2006)", 1e-9,
       "test_free_thermal_strain_of_kaw_laminate")
def _():
    lam = Laminate.from_angles(CFRP, [0, 90, 0], 5e-3)
    eps0, _ = solve_strains(lam, state=HygrothermalState(delta_temperature=-75.0))
    return rel(eps0[:2], [-6.97695513817e-5, -1.94969027119e-4])


@check("V3", "example 05: [0_4/90_4] cooled by 150 K, κx and -κy against the two-layer closed form",
       "closed form", 1e-10, "examples/05_thermal_warping")
def _():
    el, ht, t, dT = CFRP.elastic, CFRP.hygrothermal, 0.5e-3, -150.0
    d = 1.0 - el.v12 * el.v12 * el.E2 / el.E1
    Q11, Q22, Q12 = el.E1 / d, el.E2 / d, el.v12 * el.E2 / d
    a = Q11 * ht.alpha1 * dT + Q12 * ht.alpha2 * dT
    b = Q12 * ht.alpha1 * dT + Q22 * ht.alpha2 * dT
    system = np.array([[t * (Q11 + Q22 + 2 * Q12), 0.5 * t * t * (Q22 - Q11)],
                       [0.5 * t * t * (Q22 - Q11), t**3 / 3.0 * (Q11 + Q22 - 2 * Q12)]])
    _, k = np.linalg.solve(system, [t * (a + b), 0.5 * t * t * (b - a)])
    _, kappa = solve_strains(Laminate.from_angles(CFRP, [0] * 4 + [90] * 4, 0.125e-3),
                             state=HygrothermalState(delta_temperature=dT))
    return rel([kappa[0], -kappa[1]], [k, k])


@check("V1", "example 10: a CLPT written as a SectionModel subclass against the built-in CLPT (A, B, D, A_s)",
       "independent computation", 1e-12, "examples/10_plug_in_your_own")
def _():
    class MyCLPT(SectionModel):
        name = "My CLPT"

        def abd_matrix(self, laminate):
            z, out = laminate.z_interfaces, np.zeros((6, 6))
            for ply, z0, z1 in zip(laminate.plies, z[:-1], z[1:]):
                A, B, D = ply.Q_bar * (z1 - z0), ply.Q_bar * (z1**2 - z0**2) / 2, ply.Q_bar * (z1**3 - z0**3) / 3
                out += np.block([[A, B], [B, D]])
            return out

        def transverse_shear_matrix(self, laminate):
            return 1.0e3 * sum(ply.Q_bar_s * ply.thickness for ply in laminate.plies)

    errs = []
    for angles in ([0, 45, -45, 90, 90, -45, 45, 0], [0, 90], [30, -60, 15]):
        lam = Laminate.from_angles(CFRP, angles, 0.125e-3)
        a, b = MyCLPT().section_stiffness(lam), CLPTModel().section_stiffness(lam)
        for i, j in ((slice(0, 3), slice(0, 3)), (slice(0, 3), slice(3, 6)), (slice(3, 6), slice(3, 6))):
            errs.append(rel(a.abd[i, j], b.abd[i, j]))
        errs.append(rel(a.shear, b.shear))
    return max(errs)


@check("V1", "example 09: condensed rotated 3D stiffness against Q̄, flat-wall rotation against the in-plane one",
       "independent computation", 1e-12, "examples/09_material_card_3d")
def _():
    el = ElasticProperties3D.from_ply_constants(E1=42e9, E2=11e9, v12=0.28, G12=4.2e9, G13=4.2e9, G23=3.8e9)
    C, Q, idx = el.stiffness_matrix(), el.reduced_stiffness(), [0, 1, 5]
    errs = []
    for t in np.arange(-90.0, 91.0, 2.5):
        Cr = rotate_stiffness_3d(C, t)
        errs.append(rel(np.linalg.inv(np.linalg.inv(Cr)[np.ix_(idx, idx)]), transform_reduced_stiffness(Q, t)))
        errs.append(rel(rotate_stiffness_to_axes(C, ply_axes_3d(t, [1, 0, 0], [0, 1, 0])), Cr))
    return max(errs)


@check("V1", "example 02: quasi-isotropic [0/45/-45/90]s Ex at every angle equals Ex at 0°", "in-plane isotropy",
       1e-9, "examples/02_stiffness_polars")
def _():
    def ex(phi):
        lam = Laminate.from_angles(CFRP, [a - phi for a in (0, 45, -45, 90, 90, -45, 45, 0)], 0.125e-3)
        return 1.0 / (lam.thickness * np.linalg.inv(integrate_abd(lam)[:3, :3])[0, 0])
    values = np.array([ex(phi) for phi in np.arange(0.0, 361.0, 2.5)])
    return rel(values, np.full_like(values, values[0]))


def _turned_card(theta: float) -> MaterialCard:
    """T300/5208 with its stiffness turned by theta and given as a material (monoclinic about z)."""
    C = rotate_stiffness_3d(CFRP.elastic.stiffness_matrix(), theta)
    return MaterialCard(f"turned {theta}", AnisotropicProperties3D(C), None)


@check("V1", "orthotropic C given as a general stiffness: C, S, Q and Q_s against the engineering constants",
       "independent computation", 1e-12, "test_orthotropic_c_gives_the_same_matrices")
def _():
    e, a = CFRP.elastic, AnisotropicProperties3D(CFRP.elastic.stiffness_matrix())
    return max(rel(getattr(a, m)(), getattr(e, m)()) for m in
               ("stiffness_matrix", "compliance_matrix", "reduced_stiffness", "transverse_shear_stiffness"))


@check("V1", "monoclinic C: Q against C_ij - C_i3 C_3j / C_33, and Q_s against the [23, 13] block of C",
       "closed form (Section 3.9)", 1e-12, "test_reduced_stiffness_of_monoclinic_c_matches_closed_form")
def _():
    law = _turned_card(25.0).elastic
    C, ip = law.stiffness_matrix(), [0, 1, 5]
    return max(rel(law.reduced_stiffness(), C[np.ix_(ip, ip)] - np.outer(C[ip, 2], C[2, ip]) / C[2, 2]),
               rel(law.transverse_shear_stiffness(), C[3:5, 3:5]))


@check("V1", "C turned by θ given as a material against the ply turned by θ: ABD and Q̄_s at 30°, -45°, 72.5°",
       "independent computation", 1e-11, "test_rotated_c_as_material_gives_the_rotated_ply_stiffness")
def _():
    errs = []
    for t in (30.0, -45.0, 72.5):
        material, ply = Laminate([Ply(_turned_card(t), 0.5e-3)]), Laminate([Ply(CFRP, 0.5e-3, t)])
        errs += [rel(integrate_abd(material), integrate_abd(ply)), rel(material.plies[0].Q_bar_s, ply.plies[0].Q_bar_s)]
    return max(errs)


@check("V1", "example 15: smeared [0/30] block as a general stiffness, membrane stiffness A against the plies",
       "independent computation", 1e-12, "examples/15_general_stiffness")
def _():
    # layers that share the in-plane strains and the out-of-plane stresses
    i, o = [0, 1, 5], [2, 3, 4]
    layers = [rotate_stiffness_3d(CFRP.elastic.stiffness_matrix(), a) for a in (0.0, 30.0)]
    inv = [np.linalg.inv(C[np.ix_(o, o)]) for C in layers]
    C_oo = np.linalg.inv(sum(inv) / 2)
    P = sum(C[np.ix_(i, o)] @ v for C, v in zip(layers, inv)) / 2
    C = np.zeros((6, 6))
    C[np.ix_(o, o)], C[np.ix_(i, o)], C[np.ix_(o, i)] = C_oo, P @ C_oo, (P @ C_oo).T
    C[np.ix_(i, i)] = P @ C_oo @ P.T + sum(
        c[np.ix_(i, i)] - c[np.ix_(i, o)] @ v @ c[np.ix_(o, i)] for c, v in zip(layers, inv)) / 2
    block = MaterialCard("block", AnisotropicProperties3D(C), None)
    return rel(integrate_abd(Laminate([Ply(block, 0.75e-3)]))[:3, :3],
               integrate_abd(Laminate.from_angles(CFRP, [0, 30] * 3, 0.125e-3))[:3, :3])


UD_DAMPING = DampingProperties.transversely_isotropic(0.002, 0.010, 0.015)


@check("V1", "one loss factor η on every modulus: C'' = ηC, Q'' = ηQ, Q_s'' = ηQ_s", "closed form (Section 3.10)", 1e-12,
       "test_uniform_loss_factor_gives_eta_times_c")
def _():
    e, d = CFRP.elastic, DampingProperties.uniform(0.02)
    return max(rel(d.loss_stiffness(e), 0.02 * e.stiffness_matrix()),
               rel(d.loss_reduced_stiffness(e), 0.02 * e.reduced_stiffness()),
               rel(d.loss_transverse_shear_stiffness(e), 0.02 * e.transverse_shear_stiffness()))


@check("V1", "each modulus carries its own loss factor: 1/S*_kk = E_k (1 + iη_k)", "closed form (R1.26)", 1e-13,
       "test_each_modulus_carries_its_own_loss_factor")
def _():
    e = CFRP.elastic
    moduli = np.array([e.E1, e.E2, e.E3, e.G23, e.G13, e.G12])
    got, ref = 1.0 / np.diag(UD_DAMPING.complex_compliance(e)), moduli * (1.0 + 1j * UD_DAMPING.loss_vector())
    return float((np.abs(got - ref) / np.abs(ref)).max())


@check("V1", "example 13: loss part of the complex off-axis modulus, 0° to 90°, against the off-axis formula",
       "closed form (Jones 1999, complex moduli)", 1e-10, "examples/13_ply_damping")
def _():
    e, d = CFRP.elastic, UD_DAMPING
    f1, f2, f12 = 1 + 1j * d.eta11, 1 + 1j * d.eta22, 1 + 1j * d.eta12
    Q = np.linalg.inv(d.complex_compliance(e)[np.ix_([0, 1, 5], [0, 1, 5])])
    got, ref = [], []
    for t in np.arange(0.0, 91.0, 5.0):
        c, s = np.cos(np.radians(t)), np.sin(np.radians(t))
        turned = transform_reduced_stiffness(Q.real, t) + 1j * transform_reduced_stiffness(Q.imag, t)
        got.append((1.0 / np.linalg.inv(turned)[0, 0]).imag)
        ref.append((1.0 / (c**4 / (e.E1 * f1) + s**4 / (e.E2 * f2)
                           + (1 / (e.G12 * f12) - 2 * e.v12 / (e.E1 * np.sqrt(f1 * f2))) * s**2 * c**2)).imag)
    return rel(got, ref)


# --- V2 Through-thickness theories ------------------------------------------------------

@check("V2", "parabolic CLPT shear integrates to A_s γ0 (trapezoid, 2001 points)", "numerical integration", 1e-5,
       "test_clpt_parabolic_shear_integrates_to_resultant")
def _():
    clpt = CLPTModel()
    g0 = np.array([1e-9, 3e-9])
    z = np.linspace(-0.5e-3, 0.5e-3, 2001)
    tau = np.array([clpt.transverse_shear_stress(UNSYM, zi, g0) for zi in z])
    return rel(trapezoid(tau, z, axis=0), clpt.transverse_shear_matrix(UNSYM) @ g0)


@check("V2", "k = 5/6: uniform and parabolic shear energies agree (one ply)", "numerical integration", 1e-6,
       "test_shear_correction_matches_parabolic_shear_energy")
def _():
    lam = Laminate.from_angles(CFRP, [0], 2e-3)
    q = np.array([150.0, 400.0])
    z = np.linspace(-1e-3, 1e-3, 4001)
    clpt = CLPTModel()
    g0 = np.linalg.solve(clpt.transverse_shear_matrix(lam), q)
    tau = np.array([clpt.transverse_shear_stress(lam, zi, g0) for zi in z])
    S = np.linalg.inv(lam.plies[0].Q_bar_s)
    parabolic = 0.5 * trapezoid(np.einsum("ni,ij,nj->n", tau, S, tau), z)
    uniform = 0.5 * q @ np.linalg.solve(FSDTModel().transverse_shear_matrix(lam), q)
    return rel(parabolic, uniform)


@check("V2", "generalised section: C_ee and C_ss hold ABD and Σ Q̄_s h (RZT, layerwise)", "independent computation",
       1e-10, "test_generalised_section_contains_the_classical_blocks")
def _():
    abd = integrate_abd(UNSYM)
    raw = sum(p.Q_bar_s * p.thickness for p in UNSYM.plies)
    errs = []
    for model in (RefinedZigZagModel(), LayerwiseModel(), LayerwiseModel(sublayers=3)):
        gs = model.generalized_section(UNSYM)
        errs += [rel(gs.C_ee[:6, :6], abd), rel(gs.C_ss[:2, :2], raw)]
    return max(errs)


@check("V2", "RZT zig-zag function on both faces, per unit of the thickness", "zero", 1e-12,
       "test_rzt_zigzag_vanishes_on_faces_and_slope_jumps_follow_compliance", unit="abs.")
def _():
    phi = RefinedZigZagModel().zigzag_interface_values(UNSYM)
    return float(max(np.abs(phi[0]).max(), np.abs(phi[-1]).max()) / UNSYM.thickness)


@check("V2", "RZT slope jumps equal (S_k - S_{k-1}) G", "closed form (R5.3)", 1e-8,
       "test_rzt_zigzag_vanishes_on_faces_and_slope_jumps_follow_compliance")
def _():
    rzt = RefinedZigZagModel()
    jumps = rzt.slope_discontinuities(UNSYM)
    G = rzt.effective_shear_modulus(UNSYM)
    S = [np.linalg.inv(p.Q_bar_s) for p in UNSYM.plies]
    return max(rel(jumps[k - 1], (S[k] - S[k - 1]) @ G) for k in range(1, UNSYM.n_plies))


@check("V2", "RZT shear stress continuous and equal to Gγ0 at every interface", "closed form (R5.9)", 1e-8,
       "test_rzt_shear_stress_is_continuous_and_uniform")
def _():
    rzt = RefinedZigZagModel()
    g0 = np.array([1e-4, -2e-4])
    ref = rzt.effective_shear_modulus(UNSYM) @ g0
    errs = []
    for z in UNSYM.z_interfaces[1:-1]:
        for side in ("below", "above"):
            errs.append(rel(rzt.transverse_shear_stress(UNSYM, z, g0, side), ref))
    return max(errs)


@check("V2", "layerwise membrane projection reproduces the CLPT ABD", "independent computation", 1e-12,
       "test_layerwise_projection_reproduces_clpt_abd")
def _():
    return rel(LayerwiseModel().abd_matrix(UNSYM), integrate_abd(UNSYM))


@check("V2", "condensed layerwise shear stiffness equals condensed RZT", "closed form (R6.10)", 1e-10,
       "test_layerwise_condensation_matches_rzt")
def _():
    return rel(LayerwiseModel().transverse_shear_matrix(UNSYM), RefinedZigZagModel().transverse_shear_matrix(UNSYM))


FOAM = MaterialCard("foam", ElasticProperties3D.isotropic(105e6, 0.31), None)


def _sandwich(face_t: float, core_t: float) -> Laminate:
    return Laminate([Ply(CFRP, face_t), Ply(FOAM, core_t), Ply(CFRP, face_t)])


@check("V2", "equilibrium shear correction of one 30° ply: k = 5/6 in both directions", "closed form (R4.12)", 1e-12,
       "test_equilibrium_shear_correction_of_a_homogeneous_section_is_five_sixths")
def _():
    return rel(equilibrium_shear_correction(Laminate.from_angles(CFRP, [30.0], 2e-3)), [5 / 6, 5 / 6])


@check("V2", "equilibrium shear stiffness of a mixed unsymmetric stack (midpoint rule, 4000 points per ply)",
       "numerical integration of (R4.13)", 1e-5, "test_equilibrium_shear_correction_matches_quadrature")
def _():
    alu = create_default_library().get("Al-6061-T6")
    lam = Laminate([Ply(CFRP, 0.3e-3, 0), Ply(CFRP, 0.5e-3, 45), Ply(alu, 1e-3), Ply(CFRP, 0.2e-3, -30)])
    As, n, errs = FSDTModel("equilibrium").transverse_shear_matrix(lam), 4000, []
    dz = np.repeat([p.thickness / n for p in lam.plies], n)
    z = lam.z_interfaces[0] + np.cumsum(dz) - dz / 2
    for bend, shear in ((1, 0), (0, 1)):
        E = np.repeat([p.Q_bar[bend, bend] for p in lam.plies], n)
        G = np.repeat([p.Q_bar_s[shear, shear] for p in lam.plies], n)
        arm = z - np.sum(E * z * dz) / np.sum(E * dz)
        tau = (np.cumsum(E * arm * dz) - 0.5 * E * arm * dz) / np.sum(E * arm**2 * dz)
        errs.append(rel(As[shear, shear], 1.0 / np.sum(tau**2 / G * dz)))
    return max(errs)


@check("V2", "thin-faced foam sandwich (0.5 mm on 20 mm): shear stiffness against G_c d²/t_c",
       "classical sandwich theory (approximate)", 2e-2,
       "test_equilibrium_shear_of_a_sandwich_is_the_core_over_the_face_distance")
def _():
    As, ref = FSDTModel("equilibrium").transverse_shear_matrix(_sandwich(0.5e-3, 20e-3)), 20.5e-3**2 / 20e-3
    return max(rel(As[i, i], FOAM.elastic.G13 * ref) for i in (0, 1))


@check("V2", "example 14: sandwich shear stiffness against the three-layer shear energy integrated by hand",
       "closed form", 1e-10, "examples/14_sandwich_shear")
def _():
    a, b = 10e-3, 11e-3
    Ef, Gf = CFRP.elastic.reduced_stiffness()[0, 0], CFRP.elastic.G13
    Ec, Gc = FOAM.elastic.reduced_stiffness()[0, 0], FOAM.elastic.G13
    D = 2 / 3 * (Ec * a**3 + Ef * (b**3 - a**3))
    p, q = Ef * (b**2 - a**2) / 2 + Ec * a**2 / 2, Ec / 2
    core = p**2 * a - 2 * p * q * a**3 / 3 + q**2 * a**5 / 5
    face = Ef**2 / 4 * (b**4 * (b - a) - 2 * b**2 * (b**3 - a**3) / 3 + (b**5 - a**5) / 5)
    return rel(FSDTModel("equilibrium").transverse_shear_matrix(_sandwich(1e-3, 20e-3))[1, 1],
               D**2 / (2 * core / Gc + 2 * face / Gf))


# --- V3 Hygrothermal --------------------------------------------------------------------

def _numerical_resultants(lam, state, engine):
    N, M = np.zeros(3), np.zeros(3)
    for ply, (zb, zt) in zip(lam.plies, lam.ply_bounds()):
        z = np.linspace(zb, zt, 401)
        s = np.array([ply.Q_bar @ engine.global_free_strain(ply, state, zi, lam.offset) for zi in z])
        N += trapezoid(s, z, axis=0)
        M += trapezoid(s * z[:, None], z, axis=0)
    return N, M


@check("V3", "rotated expansion coefficients at 30° against (R7.3)", "closed form", 1e-12,
       "test_global_expansion_coefficients")
def _():
    c, s = np.cos(np.radians(30.0)), np.sin(np.radians(30.0))
    hp = CFRP.hygrothermal
    alpha, _ = HygrothermalEngine().global_expansion_coefficients(Ply(CFRP, 1e-3, 30.0))
    a1, a2 = hp.alpha1, hp.alpha2
    return rel(alpha, [a1 * c * c + a2 * s * s, a1 * s * s + a2 * c * c, 2 * (a1 - a2) * c * s])


@check("V3", "N^ht against numerical integration, with gradients (trapezoid, 401 points per ply)",
       "numerical integration", 1e-6, "test_resultants_match_numerical_integration")
def _():
    lam = Laminate.from_angles(CFRP, [0, 45, 90, -30], 0.3e-3)
    state = HygrothermalState(-120.0, 0.01, temperature_gradient=2e4, moisture_gradient=-3.0)
    engine = HygrothermalEngine()
    return rel(engine.resultants(lam, state)[0], _numerical_resultants(lam, state, engine)[0])


@check("V3", "M^ht against numerical integration, with gradients", "numerical integration", 1e-5,
       "test_resultants_match_numerical_integration")
def _():
    lam = Laminate.from_angles(CFRP, [0, 45, 90, -30], 0.3e-3)
    state = HygrothermalState(-120.0, 0.01, temperature_gradient=2e4, moisture_gradient=-3.0)
    engine = HygrothermalEngine()
    return rel(engine.resultants(lam, state)[1], _numerical_resultants(lam, state, engine)[1])


@check("V3", "N^ht and M^ht with an offset, gradients about the mid-plane", "numerical integration", 1e-5,
       "test_offset_laminate_gradients_act_about_the_mid_plane")
def _():
    lam = Laminate.from_angles(CFRP, [0, 45, 90, -30], 0.3e-3, offset=0.8e-3)
    state = HygrothermalState(-80.0, 0.005, temperature_gradient=1.5e4, moisture_gradient=2.0)
    engine = HygrothermalEngine()
    N, M = engine.resultants(lam, state)
    Nn, Mn = _numerical_resultants(lam, state, engine)
    return max(rel(N, Nn), rel(M, Mn))


@check("V3", "free ply: ε0 = αΔT", "closed form (R7.8)", 1e-10, "test_free_single_ply_expands_without_curvature")
def _():
    lam = Laminate.from_angles(CFRP, [30.0], 1e-3)
    engine = HygrothermalEngine()
    N, M = engine.resultants(lam, HygrothermalState(-100.0))
    response = np.linalg.solve(integrate_abd(lam), np.concatenate([N, M]))
    alpha, _ = engine.global_expansion_coefficients(lam.plies[0])
    return rel(response[:3], -100.0 * alpha)


@check("V3", "free ply: κ = 0, in 1/m per unit ΔT", "zero", 1e-12, "test_free_single_ply_expands_without_curvature",
       unit="abs.")
def _():
    lam = Laminate.from_angles(CFRP, [30.0], 1e-3)
    N, M = HygrothermalEngine().resultants(lam, HygrothermalState(-100.0))
    return float(np.abs(np.linalg.solve(integrate_abd(lam), np.concatenate([N, M]))[3:]).max() / 100.0)


@check("V3", "Hyer's [0_2/90_2] and [0_4/90_4] after cure: κx = -κy, 6.05 and 3.05 1/m",
       "published (Hyer 1981, Figs. 2 and 3, read from the plots)", 2e-2, "test_cured_curvature_matches_hyer")
def _():
    card = replace(CFRP, hygrothermal=HygrothermalProperties(alpha1=-0.106e-6, alpha2=25.6e-6))
    state = HygrothermalState(delta_temperature=21.0 - 177.0)
    return max(rel(solve_strains(Laminate.from_angles(card, [0] * n + [90] * n, 0.125e-3), state=state)[1],
                   [-ref, ref, 0.0]) for n, ref in ((2, 6.05), (4, 3.05)))


@check("V3", "symmetric [0/90]s under uniform ΔT: M^ht = 0, in N·m/m", "zero", 1e-9,
       "test_symmetric_laminate_uniform_state_has_no_thermal_moment", unit="abs.")
def _():
    lam = Laminate.from_angles(CFRP, [0, 90, 90, 0], 0.25e-3)
    return float(np.abs(HygrothermalEngine().resultants(lam, HygrothermalState(-100.0))[1]).max())


@check("V3", "example 07: first-ply Nx from a temperature table at 20 and 120 °C against the base and hand-knocked-down cards",
       "independent computation", 1e-12, "examples/07_hot_wet_knockdown")
def _():

    base = create_default_library().get("IM7/8552")
    f = dict(E2=0.80, G12=0.70)
    s = dict(Yt=0.85, Zt=0.85, Yc=0.70, Zc=0.70, S12=0.70, S13=0.70, Xc=0.85)
    hot = MaterialCard(base.name, base.elastic.with_updates(**{k: v * getattr(base.elastic, k) for k, v in f.items()}),
                       replace(base.strength, **{k: v * getattr(base.strength, k) for k, v in s.items()}),
                       base.hygrothermal, base.density)
    table = {base.name: TemperatureDependentMaterial({20.0: base, 120.0: hot})}
    lam = Laminate.from_angles(base, [0, 45, -45, 90, 90, -45, 45, 0], 0.125e-3)

    def nx(laminate):
        return first_ply_failure(laminate, N=[1.0, 0.0, 0.0], criterion="tsai_wu").load_factor

    computed = [nx(laminate_at_temperature(lam, table, t)) for t in (20.0, 120.0)]
    return rel(computed, [nx(lam), nx(Laminate.from_angles(hot, [0, 45, -45, 90, 90, -45, 45, 0], 0.125e-3))])


@check("V3", "α12 term: rotated full expansion tensor at 0° against the orthotropic ply at 35°, 3D free strain",
       "independent computation", 1e-12, "test_rotated_expansion_tensor_gives_rotated_free_strain")
def _():

    T_inv = np.linalg.inv(strain_rotation_3d(35.0))
    hp = CFRP.hygrothermal
    card = replace(CFRP, hygrothermal=HygrothermalProperties.from_vectors(T_inv @ hp.alpha_vector(),
                                                                          T_inv @ hp.beta_vector()))
    state = HygrothermalState(-120.0, 0.01, temperature_gradient=2e4)
    engine = HygrothermalEngine()
    return rel(engine.global_free_strain_3d(Ply(card, 1e-3, -20.0), state, 2e-4),
               engine.global_free_strain_3d(Ply(CFRP, 1e-3, 15.0), state, 2e-4))


@check("V3", "α12 term: N^ht and M^ht of an isotropic-stiffness [0/45/-60/90] against the orthotropic plies at +30°",
       "independent computation", 1e-12, "test_alpha12_matches_rotated_orthotropic_ply")
def _():
    elastic = ElasticProperties3D.isotropic(70e9, 0.3)
    ortho = HygrothermalProperties(2e-6, 3e-5, beta2=0.25)
    T_inv = np.linalg.inv(strain_rotation_3d(30.0))
    sheared = HygrothermalProperties.from_vectors(T_inv @ ortho.alpha_vector(), T_inv @ ortho.beta_vector())
    state = HygrothermalState(-150.0, 0.012, temperature_gradient=3e4, moisture_gradient=-2.0)
    engine = HygrothermalEngine()
    angles = [0.0, 45.0, -60.0, 90.0]
    ref = engine.resultant_vector(
        Laminate.from_angles(MaterialCard("o", elastic, None, ortho), [a + 30.0 for a in angles], 0.4e-3), state)
    got = engine.resultant_vector(Laminate.from_angles(MaterialCard("s", elastic, None, sheared), angles, 0.4e-3), state)
    return rel(got, ref)


@check("V3", "temperature table: linear interpolation at 25 % of an interval", "closed form (R7.10)", 1e-12,
       "test_interpolation_is_linear_between_cards")
def _():
    e = CFRP.elastic
    hot = CFRP.with_elastic(e.with_updates(E2=0.6 * e.E2, G12=0.5 * e.G12))
    table = TemperatureDependentMaterial({20.0: CFRP, 120.0: hot}, name=CFRP.name)
    card = table.at_temperature(70.0)
    return rel([card.elastic.E2, card.elastic.G12], [0.8 * e.E2, 0.75 * e.G12])


PROFILE_LAMINATE = Laminate.from_angles(CFRP, [0, 45, 90, -30], 0.3e-3, offset=0.8e-3)


@check("V3", "a linear state written as a per-ply profile: N^ht and M^ht against the state itself",
       "independent computation", 1e-12, "test_linear_profile_reproduces_the_linear_state")
def _():
    state = HygrothermalState(-120.0, 0.01, temperature_gradient=2e4, moisture_gradient=-3.0)
    engine, lam = HygrothermalEngine(), PROFILE_LAMINATE
    profile = ThroughThicknessProfile.from_state(state, lam)
    return max(rel(a, b) for a, b in zip(engine.resultants(lam, profile), engine.resultants(lam, state)))


@check("V3", "quadratic ΔT in each ply: N^ht and M^ht against the integrals by hand", "closed form (R7.13)", 1e-12,
       "test_quadratic_profile_matches_the_closed_form_clpt")
def _():
    coeffs = [[-80.0, 10.0, 30.0], [5.0, -4.0, -12.0], [-20.0, 0.0, 50.0], [0.0, 7.0, -9.0]]
    engine, lam = HygrothermalEngine(), PROFILE_LAMINATE
    N, M = np.zeros(3), np.zeros(3)
    for (a, b, c), ply, (zb, zt) in zip(coeffs, lam.plies, lam.ply_bounds()):
        s = ply.Q_bar @ engine.global_expansion_coefficients(ply)[0]
        half, mid, mean = 0.5 * (zt - zb), 0.5 * (zt + zb), 2 * a + 2 * c / 3
        N += s * half * mean
        M += s * half * (mid * mean + half * 2 * b / 3)
    got = engine.resultants(lam, ThroughThicknessProfile.per_ply(temperature=coeffs))
    return max(rel(got[0], N), rel(got[1], M))


@check("V3", "eigenstrain αΔT against the temperature change ΔT: N^ht and M^ht", "independent computation", 1e-11,
       "test_eigenstrain_equal_to_alpha_dT_matches_the_temperature_change")
def _():
    engine, lam = HygrothermalEngine(), PROFILE_LAMINATE
    profile = ThroughThicknessProfile.per_ply(eigenstrain=[CFRP.hygrothermal.alpha_vector() * -150.0] * lam.n_plies)
    return max(rel(a, b) for a, b in
               zip(engine.resultants(lam, profile), engine.resultants(lam, HygrothermalState(-150.0))))


@check("V3", "example 11: moisture entering one face, a quadratic per ply, N^ht and M^ht against Fick's series",
       "closed form (series integrated term by term)", 1e-9, "examples/11_through_thickness_profiles")
def _():
    from numpy.polynomial import legendre

    lam, ht = Laminate.from_angles(CFRP, [0, 90, 0, 90, 90, 0, 90, 0], 0.25e-3), CFRP.hygrothermal
    h, m = lam.thickness, 2 * np.arange(200) + 1
    k = m * np.pi / (2 * h)
    zeta, w = legendre.leggauss(24)
    errs = []
    for days in (10, 40, 150):
        a = 0.01 * 4 * (-1.0) ** ((m - 1) // 2) / (m * np.pi) * np.exp(-1e-13 * k**2 * days * 86400.0)
        fits, N, M = [], np.zeros(3), np.zeros(3)
        for ply, (zb, zt) in zip(lam.plies, lam.ply_bounds()):
            x0, x1 = zb + h / 2, zt + h / 2  # from the sealed face
            c = 0.01 - np.cos(np.multiply.outer(0.5 * (x0 + x1) + 0.5 * (x1 - x0) * zeta, k)) @ a
            fits.append(legendre.leg2poly([(2 * i + 1) / 2 * np.sum(w * c * legendre.legval(zeta, np.eye(3)[i]))
                                           for i in range(3)]))
            s0, s1, c0, c1 = np.sin(k * x0), np.sin(k * x1), np.cos(k * x0), np.cos(k * x1)
            i0 = 0.01 * (x1 - x0) - np.sum(a * (s1 - s0) / k)
            i1 = 0.01 * (x1**2 - x0**2) / 2 - np.sum(a * ((x1 * s1 - x0 * s0) / k + (c1 - c0) / k**2))
            beta = np.array([ht.beta1, ht.beta2, 0.0] if ply.angle == 0 else [ht.beta2, ht.beta1, 0.0])
            N += ply.Q_bar @ beta * i0
            M += ply.Q_bar @ beta * (i1 - h / 2 * i0)
        got = HygrothermalEngine().resultants(lam, ThroughThicknessProfile.per_ply(moisture=fits))
        errs += [rel(got[0], N), rel(got[1], M)]
    return max(errs)


# --- V4 Failure criteria ----------------------------------------------------------------

S9 = StrengthProperties3D(Xt=1500e6, Xc=1200e6, Yt=40e6, Yc=200e6, S12=70e6, Zt=45e6, Zc=210e6, S13=75e6, S23=50e6)
SCALAR = [MaximumStressCriterion(), TsaiHillCriterion(), TsaiWuCriterion(), TsaiWuCriterion("hoffman"),
          HashinCriterion("2d"), HashinCriterion("3d")]


def _voigt(**kw):
    order = ("s1", "s2", "s3", "t23", "t13", "t12")
    return np.array([kw.get(k, 0.0) for k in order])


@check("V4", "index and strength ratio 1 at Xt, Xc, Yt, Yc and S12, six criteria", "definition (R9.1)", 1e-9,
       "test_uniaxial_strengths_give_unit_index")
def _():
    states = [_voigt(s1=1500e6), _voigt(s1=-1200e6), _voigt(s2=40e6), _voigt(s2=-200e6), _voigt(t12=70e6)]
    return max(max(abs(r.index - 1), abs(r.strength_ratio - 1))
               for c in SCALAR for r in (c.evaluate(s, S9) for s in states))


@check("V4", "index at R σ is 1 for a combined state, six criteria", "definition (R9.1)", 1e-8,
       "test_strength_ratio_scales_to_failure_surface")
def _():
    s = _voigt(s1=300e6, s2=12e6, t12=-25e6, t13=5e6)
    return max(abs(c.evaluate(c.evaluate(s, S9).strength_ratio * s, S9).index - 1) for c in SCALAR)


E9 = ElasticProperties3D(E1=140e9, E2=10e9, E3=9e9, v12=0.3, v23=0.4, v13=0.28, G12=5e9, G23=3.4e9, G13=4.5e9)


@check("V4", "maximum strain: index 1 at each of the nine strain allowables", "definition (R9.18)", 1e-12,
       "test_max_strain_gives_unit_index_at_each_strain_allowable")
def _():
    allowables = np.array([S9.Xt / E9.E1, -S9.Xc / E9.E1, S9.Yt / E9.E2, -S9.Yc / E9.E2, S9.Zt / E9.E3, -S9.Zc / E9.E3,
                           S9.S23 / E9.G23, S9.S13 / E9.G13, S9.S12 / E9.G12])
    strains = np.zeros((9, 6))
    strains[np.arange(9), [0, 0, 1, 1, 2, 2, 3, 4, 5]] = allowables
    criterion = MaximumStrainCriterion(E9, through_thickness=True)
    return max(abs(criterion.evaluate(E9.stiffness_matrix() @ e, S9).index - 1) for e in strains)


@check("V4", "maximum strain: Kaw's 30° glass/epoxy lamina under σx = 2S, σy = -3S, τxy = 4S fails at S = 21.66 MPa",
       "published (Kaw 2006)", 2.4e-4, "test_max_strain_matches_kaw_example")
def _():
    card = create_default_library().get("E-glass/epoxy")
    stress = stress_rotation_3d(30.0) @ _voigt(s1=2e6, s2=-3e6, t12=4e6)
    return rel(MaximumStrainCriterion(card.elastic).evaluate(stress, card.strength).strength_ratio, 21.66)


@check("V4", "Hoffman and textbook F12 against (R9.7), (R9.8)", "closed form", 1e-12,
       "test_hoffman_interaction_coefficient, test_default_interaction_is_textbook")
def _():
    _, FF = TsaiWuCriterion("hoffman").coefficients(S9)
    _, FT = TsaiWuCriterion().coefficients(S9)
    hoff = -0.5 * (1 / (S9.Xt * S9.Xc) + 1 / (S9.Yt * S9.Yc) - 1 / (S9.Zt * S9.Zc))
    return max(rel(FF[0, 1], hoff), rel(FT[0, 1], -0.5 * np.sqrt(FT[0, 0] * FT[1, 1])))


@check("V4", "Tsai–Hill in plane stress against its textbook form", "closed form", 1e-12,
       "test_tsai_hill_reduces_to_plane_stress_form")
def _():
    s1, s2, t12 = 500e6, 15e6, 30e6
    plane = StrengthProperties3D(S9.Xt, S9.Xc, S9.Yt, S9.Yc, S9.S12)
    ref = (s1 / S9.Xt) ** 2 - s1 * s2 / S9.Xt**2 + (s2 / S9.Yt) ** 2 + (t12 / S9.S12) ** 2
    return rel(TsaiHillCriterion().evaluate([s1, s2, t12], plane).index, ref)


@check("V4", "Hashin plane stress matrix compression against (R9.9)", "closed form", 1e-12,
       "test_hashin_2d_matrix_compression_formula")
def _():
    s2, t12 = -120e6, 30e6
    ref = (s2 / (2 * S9.S23)) ** 2 + ((S9.Yc / (2 * S9.S23)) ** 2 - 1) * s2 / S9.Yc + (t12 / S9.S12) ** 2
    return rel(HashinCriterion("2d").evaluate(_voigt(s2=s2, t12=t12), S9).mode_indices["matrix_compression"], ref)


@check("V4", "delamination onset with and without the compression weight, against (R9.10)", "closed form", 1e-12,
       "test_delamination_onset_ignores_compression_by_default")
def _():
    shear = (30 / 75) ** 2 + (20 / 50) ** 2
    a = DelaminationOnsetCriterion().evaluate(_voigt(s3=22.5e6, t13=30e6, t23=20e6), S9).index
    b = DelaminationOnsetCriterion(0.5).evaluate(_voigt(s3=-105e6, t13=30e6, t23=20e6), S9).index
    return max(rel(a, 0.25 + shear), rel(b, 0.125 + shear))


@check("V4", "shear strength raised by compression: index at R σ is 1, and R = S13 / (τ13 - η p) for one shear",
       "closed form (R9.21)", 1e-12, "test_shear_enhancement_strength_ratio")
def _():
    criterion = DelaminationOnsetCriterion(shear_enhancement=0.3)
    single = criterion.evaluate(_voigt(s3=-50e6, t13=60e6), S9).strength_ratio
    both = _voigt(s3=-20e6, t13=60e6, t23=-35e6)
    at_failure = criterion.evaluate(criterion.evaluate(both, S9).strength_ratio * both, S9).index
    return max(rel(single, 75 / 45), rel(at_failure, 1.0))


@check("V4", "shear strength raised by compression: three measured strengths, with S13 and η from the two end points",
       "Li et al. (2020), Table 4", 5e-2, "test_shear_enhancement_matches_measured_strengths")
def _():
    compression = np.array([0.8575, 5.928, 13.5426, 20.6275, 26.3866])
    shear = np.array([35.4505, 37.4642, 41.0625, 44.6023, 49.4291])
    eta = (shear[-1] - shear[0]) / (compression[-1] - compression[0])
    s13 = (shear[0] - eta * compression[0]) * 1e6
    strength = StrengthProperties3D(1500e6, 1200e6, 40e6, 200e6, 70e6, S13=s13, S23=s13)
    criterion = DelaminationOnsetCriterion(shear_enhancement=eta)
    states = [_voigt(s3=-p * 1e6, t13=t * 1e6) for p, t in zip(compression[1:-1], shear[1:-1], strict=True)]
    return max(abs(criterion.evaluate(s, strength).index ** 0.5 - 1) for s in states)


P_STRENGTH = StrengthProperties3D(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6, S23=80e6)


@check("V4", "Puck exposure 1 at Xt, Xc, Yt and S12", "definition", 1e-12, "test_puck_uniaxial_strengths")
def _():
    states = [_voigt(s1=1500e6), _voigt(s1=-1200e6), _voigt(s2=50e6), _voigt(t12=70e6)]
    return max(abs(float(puck_exposure(s, P_STRENGTH)[0]) - 1) for s in states)


@check("V4", "Puck mode B in plane stress against Puck's closed form", "closed form", 1e-6,
       "test_puck_plane_stress_mode_b_and_c")
def _():
    p = PuckParameters()
    s2, t12 = -20e6, 60e6
    ref = (np.sqrt(t12**2 + (p.p_TL_c * s2) ** 2) + p.p_TL_c * s2) / P_STRENGTH.S12
    return rel(puck_exposure(_voigt(s2=s2, t12=t12), P_STRENGTH)[0], ref)


@check("V4", "Puck mode C at σ2 = -Yc: exposure 1", "closed form", 1e-3, "test_puck_plane_stress_mode_b_and_c")
def _():
    return abs(float(puck_exposure(_voigt(s2=-200e6), P_STRENGTH)[0]) - 1)


@check("V4", "Puck mode C at σ2 = -Yc: fracture angle against arccos √(R_TT^A / Yc)", "closed form", 0.5,
       "test_puck_plane_stress_mode_b_and_c", unit="deg")
def _():
    angle = float(puck_exposure(_voigt(s2=-200e6), P_STRENGTH)[2])
    ref = np.degrees(np.arccos(np.sqrt(PuckParameters().R_TT(P_STRENGTH) / P_STRENGTH.Yc)))
    return abs(abs(angle) - ref)


@check("V4", "Kaw's [0/90/0] cooled by 75 K: Tsai–Wu first-ply failure Nx = 4.278762324 MN/m",
       "published (Kaw 2006)", 1e-9, "test_first_ply_failure_of_kaw_laminate")
def _():
    lam = Laminate.from_angles(CFRP, [0, 90, 0], 5e-3)
    fpf = first_ply_failure(lam, N=[1e6, 0.0, 0.0], state=HygrothermalState(delta_temperature=-75.0))
    zero_ply = fpf.load_factors[fpf.sample_ply_index == 0].min()
    return max(rel(fpf.load_factor, 4.278762324), rel(zero_ply, 10.99660719))


KAW_LAMINA = StrengthProperties3D(Xt=1500e6, Xc=1500e6, Yt=40e6, Yc=246e6, S12=68e6)


def _kaw_lamina_stress(sx, sy, txy):
    return stress_rotation_3d(60.0) @ _voigt(s1=sx * 1e6, s2=sy * 1e6, t12=txy * 1e6)


@check("V4", "Kaw's 60° lamina, maximum stress: S = 16.33 MPa, shear strengths 136.0 and -46.19 MPa",
       "published (Kaw 2006)", 5e-4, "test_max_stress_matches_kaw_lamina")
def _():
    cases = (((2, -3, 4), 16.33), ((0, 0, 1), 136.0), ((0, 0, -1), 46.19))
    return max(rel(MaximumStressCriterion().evaluate(_kaw_lamina_stress(*s), KAW_LAMINA).strength_ratio, ref)
               for s, ref in cases)


@check("V4", "Kaw's 60° lamina, Tsai–Hill: S = 16.06 MPa, and 10.94 MPa with Yt in place of Yc",
       "published (Kaw 2006)", 5e-4, "test_tsai_hill_matches_kaw_lamina")
def _():
    stress = _kaw_lamina_stress(2, -3, 4)
    tension_only = StrengthProperties3D(Xt=1500e6, Xc=1500e6, Yt=40e6, Yc=40e6, S12=68e6)
    return max(rel(TsaiHillCriterion().evaluate(stress, st).strength_ratio, ref)
               for st, ref in ((KAW_LAMINA, 16.06), (tension_only, 10.94)))


@check("V4", "Hashin matrix modes: exposure 1 at eight points of the published E-glass/LY556 envelope",
       "published (Dávila & Camanho 2003, Fig. 11, read from the plot)", 1.5e-2,
       "test_hashin_matrix_modes_match_nasa_envelope")
def _():
    st = StrengthProperties3D(Xt=1140e6, Xc=570e6, Yt=40e6, Yc=138e6, S12=61e6, S23=0.378 * 138e6)
    points = ((-121.28, 33.71), (-99.84, 48.49), (-79.16, 56.79), (-50.25, 62.43), (-20.06, 63.73),
              (15.82, 56.34), (26.37, 46.12), (33.67, 33.79))
    return max(abs(float(hashin_mode_exposures(_voigt(s2=s * 1e6, t12=t * 1e6), st)["MT" if s > 0 else "MC"]) - 1)
               for s, t in points)


IM7_8552 = StrengthProperties3D(Xt=2323.5e6, Xc=1200.1e6, Yt=62.3e6, Yc=199.8e6, S12=92.3e6)
PUCK_3D = (([0, 0, 30, -40, 10, 5], 0.929, -56), ([0, 4, -38, 46, -33, 20], 0.6746, 72),
           ([0, -66, -55, 70, -13, -4], 0.745, 85))


def _puck_3d(stress):
    f, _, angle = puck_exposure(1e6 * np.array(stress, float), IM7_8552, PuckParameters(0.35, 0.30, 0.30))
    return float(f), float(angle)


@check("V4", "Puck exposure of three 3D states of IM7/8552: 0.929, 0.6746, 0.745",
       "published (Wirawan et al. 2024)", 6e-4, "test_puck_matches_published_3d_states", unit="abs.")
def _():
    return max(abs(_puck_3d(s)[0] - f) for s, f, _ in PUCK_3D)


@check("V4", "Puck fracture plane of the same states: -56°, 72°, 85° from a 1° search",
       "published (Wirawan et al. 2024)", 0.6, "test_puck_matches_published_3d_states", unit="deg")
def _():
    return max(abs(_puck_3d(s)[1] - a) for s, _, a in PUCK_3D)


@check("V4", "first-ply failure with a residual stress against the Tsai–Wu quadratic root", "closed form", 1e-11,
       "test_first_ply_failure_with_bisection_matches_tsai_wu_quadratic")
def _():
    state = HygrothermalState(delta_temperature=-120.0, delta_moisture=0.004)
    N = [1e5, 2e4, -1e4]
    fpf = first_ply_failure(UNSYM, N, state=state, positions=("top",))
    F, FF = TsaiWuCriterion().coefficients(CFRP.strength)
    idx = [0, 1, 5]
    F, FF = F[idx], FF[np.ix_(idx, idx)]
    mech = ply_stress_strain(UNSYM, *solve_strains(UNSYM, N), positions=("top",)).stress_material
    fixed = ply_stress_strain(UNSYM, *solve_strains(UNSYM, state=state), positions=("top",),
                              state=state).stress_material
    roots = []
    for m, t in zip(mech, fixed):
        a, b, c = m @ FF @ m, F @ m + 2 * t @ FF @ m, F @ t + t @ FF @ t - 1.0
        roots.append((-b + np.sqrt(b * b - 4 * a * c)) / (2 * a))
    return rel(fpf.load_factors, roots)


@check("V4", "example 06: [0/45/-45/90]s first-ply Nx under maximum stress against the hand calculation",
       "closed form (invariants)", 1e-10, "examples/06_laminate_failure_envelopes")
def _():
    el, st, h = CFRP.elastic, CFRP.strength, 1e-3
    d = 1.0 - el.v12 * el.v12 * el.E2 / el.E1
    Q11, Q22, Q12, Q66 = el.E1 / d, el.E2 / d, el.v12 * el.E2 / d, el.G12
    U1 = (3 * Q11 + 3 * Q22 + 2 * Q12 + 4 * Q66) / 8
    U4 = (Q11 + Q22 + 6 * Q12 - 4 * Q66) / 8
    det = (h * U1) ** 2 - (h * U4) ** 2
    hand = st.Yt / (Q12 * (-h * U4 / det) + Q22 * (h * U1 / det))
    lam = Laminate.from_angles(CFRP, [0, 45, -45, 90, 90, -45, 45, 0], 0.125e-3)
    return rel(first_ply_failure(lam, N=[1.0, 0.0, 0.0], criterion="max_stress").load_factor, hand)


@check("V4", "[0/45/-45/90]s first-ply Nx under maximum strain against the hand calculation",
       "closed form (invariants)", 1e-10, "test_first_ply_failure_under_max_strain_matches_hand_calculation")
def _():
    el, st, h = CFRP.elastic, CFRP.strength, 1e-3
    d = 1.0 - el.v12 * el.v12 * el.E2 / el.E1
    Q11, Q22, Q12, Q66 = el.E1 / d, el.E2 / d, el.v12 * el.E2 / d, el.G12
    U1 = (3 * Q11 + 3 * Q22 + 2 * Q12 + 4 * Q66) / 8
    U4 = (Q11 + Q22 + 6 * Q12 - 4 * Q66) / 8
    det = (h * U1) ** 2 - (h * U4) ** 2
    ex, ey = h * U1 / det, -h * U4 / det
    hand = min(st.Xt / el.E1 / ex, -st.Yc / el.E2 / ey, st.Yt / el.E2 / ex, -st.Xc / el.E1 / ey,
               st.Yt / el.E2 / ((ex + ey) / 2), st.S12 / el.G12 / (ex - ey))
    lam = Laminate.from_angles(CFRP, [0, 45, -45, 90, 90, -45, 45, 0], 0.125e-3)
    return rel(first_ply_failure(lam, N=[1.0, 0.0, 0.0], criterion="max_strain").load_factor, hand)


@check("V4", "example 10: [0/45/-45/90]s first-ply Nx under a registered fibre strain limit",
       "closed form (invariants)", 1e-10, "examples/10_plug_in_your_own")
def _():
    limit, h = 3000e-6, 1e-3

    class FibreStrainLimit(FailureCriterion):
        name = "FibreStrainLimit"

        def __init__(self, elastic=None):
            self.elastic = elastic

        def for_material(self, material):
            return FibreStrainLimit(material.elastic)

        def evaluate(self, stress, strength):
            f = abs(self.elastic.compliance_matrix()[0, [0, 1, 5]] @ stress) / limit
            return FailureResult(self.name, f, 1.0 / f if f > 0 else np.inf, FailureMode.FIBER_TENSION)

    U1, _, _, U4 = stiffness_invariants(CFRP.elastic.reduced_stiffness())[:4]
    hand = limit * h * (U1**2 - U4**2) / U1
    lam = Laminate.from_angles(CFRP, [0, 45, -45, 90, 90, -45, 45, 0], 0.125e-3)
    return rel(first_ply_failure(lam, N=[1.0, 0.0, 0.0], criterion=FibreStrainLimit()).load_factor, hand)


@check("V4", "example 01: envelope radius along ±σ1, ±σ2 and τ12 equals Xt, Xc, Yt, Yc, S12 (five criteria)",
       "uniaxial strengths", 1e-9, "examples/01_failure_envelopes")
def _():
    st = CFRP.strength
    errs = []
    for c in (MaximumStressCriterion(), TsaiHillCriterion(), TsaiWuCriterion(), HashinCriterion("2d"), PuckCriterion()):
        for k, sign, ref in ((0, 1, st.Xt), (0, -1, st.Xc), (1, 1, st.Yt), (1, -1, st.Yc), (5, 1, st.S12)):
            stress = np.zeros(6)
            stress[k] = sign * 1e6
            errs.append(rel(c.evaluate(stress, st).strength_ratio * 1e6, ref))
    return max(errs)


# --- V5 Array exposures and gradients ---------------------------------------------------

STATES = np.array([
    [984122.7, 17924732.3, -8224135.7, -26717755.2, -13640123.6, -49582327.7],
    [48114882.1, 80412914.7, -14766195.6, -18614247.0, 14695261.5, 17844350.4],
    [84331399.2, -55828082.7, -877554.7, 20859095.8, -40326436.4, -22880788.1],
    [-1520978191.8, -77372264.4, -55252051.1, -7052733.9, -38023394.4, 13563217.9],
    [125400869.3, -11215856.7, -75502791.3, -16160786.9, -1455028.4, 5665449.3],
    [-1224108612.4, -28665196.6, -29355572.3, -24265117.2, 31826958.7, -40376733.8],
    [-26017364.0, 53063392.0, -17508013.0, -3351058.5, 3313924.3, 3189088.7],
    [-980044661.1, 4568413.8, 40764702.7, -46414340.3, 25781480.6, 5967701.3],
])
ONEDFEM = {
    "max_stress": [0.7083189671428571, 1.608258294, 0.5760919485714285, 1.2674818264999999,
                   0.37751395649999997, 1.0200905103333333, 1.06126784, 0.8167038842500001],
    "tsai_wu": [0.9153280677033443, 1.5684249491130366, 0.5875132875170147, 0.2947332098757811,
                0.37465730484718707, 0.7297296325710227, 0.9693637946224051, 1.7146208743601463],
    "hashin": [0.8437400671981555, 1.4396254137167972, 0.7146253524394122, 1.2674818264999999,
               0.3514436388144457, 1.0200905103333333, 0.8104980420859971, 1.1280355069889592],
    "puck": [0.9372127859787608, 1.695618003134571, 0.703819523637882, 1.2674818264999999,
             0.3463964436902748, 1.0200905103333333, 1.0655632359510905, 1.4787894340311953],
}


@check("V5", "four exposures of eight 3D states against the stored reference", "regression (1d-fem, 2026-11-05)",
       1e-12, "test_matches_onedfem_reference")
def _():
    out = ply_exposures(STATES, P_STRENGTH, tsai_wu_interaction="tsai-wu")
    return max(rel(out[k], v) for k, v in ONEDFEM.items())


@check("V5", "Tsai–Wu exposure is 1 / strength ratio of the scalar criterion, three interactions",
       "independent computation", 1e-12, "test_tsai_wu_is_the_inverse_strength_ratio")
def _():
    errs = []
    for inter in ("hoffman", "tsai-wu", 0.3):
        f = tsai_wu_exposure(STATES, P_STRENGTH, inter)
        r = [TsaiWuCriterion(inter).evaluate(s, P_STRENGTH).strength_ratio for s in STATES]
        errs.append(rel(f, 1.0 / np.array(r)))
    return max(errs)


@check("V5", "maximum stress exposure equals the scalar index", "independent computation", 1e-12,
       "test_max_stress_matches_the_criterion_index")
def _():
    f, _ = max_stress_exposure(STATES, P_STRENGTH)
    return rel(f, [MaximumStressCriterion().evaluate(s, P_STRENGTH).index for s in STATES])


@check("V5", "maximum strain exposure equals the scalar index", "independent computation", 1e-12,
       "test_max_strain_matches_the_criterion_index")
def _():
    criterion = MaximumStrainCriterion(CFRP.elastic)
    return rel(max_strain_exposure(STATES, P_STRENGTH, CFRP.elastic)[0],
               [criterion.evaluate(s, P_STRENGTH).index for s in STATES])


@check("V5", "Hashin tension modes: exposure = √(index of the 3D criterion)", "independent computation", 1e-12,
       "test_hashin_tension_modes_match_the_3d_criterion")
def _():
    f, mode = hashin_exposure(STATES, P_STRENGTH)
    names = {"FT": "fiber_tension", "MT": "matrix_tension"}
    errs = [rel(fk, np.sqrt(HashinCriterion("3d").evaluate(s, P_STRENGTH).mode_indices[names[str(m)]]))
            for s, fk, m in zip(STATES, f, mode) if str(m) in names]
    return max(errs)


@check("V5", "every exposure scales linearly with the load (×3)", "homogeneity (R9.1)", 1e-9,
       "test_exposures_scale_linearly_with_load")
def _():
    o1, o3 = ply_exposures(STATES, P_STRENGTH), ply_exposures(3.0 * STATES, P_STRENGTH)
    return max(rel(o3[k], 3.0 * o1[k]) for k in ("max_stress", "tsai_wu", "hashin", "puck"))


def _central_differences(name, s, h_rel=1e-6):
    g = np.zeros(6)
    for i in range(6):
        h = h_rel * max(abs(s[i]), np.abs(s).max())
        sp, sm = s.copy(), s.copy()
        sp[i] += h
        sm[i] -= h
        g[i] = (ply_exposure_gradients(sp, P_STRENGTH, (name,))[name]
                - ply_exposure_gradients(sm, P_STRENGTH, (name,))[name]) / (2 * h)
    return g


@check("V5", "Tsai–Wu gradient against central differences, eight states", "finite differences", 1e-6,
       "test_tsai_wu_gradient_matches_central_differences")
def _():
    return max(rel(ply_exposure_gradients(s, P_STRENGTH, ("tsai_wu",))["tsai_wu_gradient"],
                   _central_differences("tsai_wu", s)) for s in STATES)


@check("V5", "maximum strain gradient against central differences, and g·σ = f, eight states", "finite differences", 1e-6,
       "test_max_strain_gradient_matches_central_differences")
def _():
    f, g, _ = max_strain_exposure_gradient(STATES, P_STRENGTH, CFRP.elastic)
    h = 1e-6 * np.abs(STATES).max(axis=1)
    fd = np.zeros_like(g)
    for i in range(6):
        d = np.outer(h, np.eye(6)[i])
        fd[:, i] = (max_strain_exposure(STATES + d, P_STRENGTH, CFRP.elastic)[0]
                    - max_strain_exposure(STATES - d, P_STRENGTH, CFRP.elastic)[0]) / (2 * h)
    return max(max(rel(a, b) for a, b in zip(g, fd)), rel(np.einsum("ni,ni->n", g, STATES), f))


@check("V5", "Puck gradient against central differences, states away from a switch", "finite differences", 1e-5,
       "test_puck_gradient_matches_central_differences")
def _():
    errs = []
    for s in STATES:
        out = ply_exposure_gradients(s, P_STRENGTH, ("puck",))
        if out["puck_mode_gap"] > 1e-3:
            errs.append(rel(out["puck_gradient"], _central_differences("puck", s)))
    return max(errs)


@check("V5", "Euler's identity g·σ = f, four criteria, eight states", "homogeneity (R9.14)", 1e-9,
       "test_euler_identity, test_euler_identity_hashin_puck")
def _():
    out = ply_exposure_gradients(STATES, P_STRENGTH)
    return max(rel(np.einsum("ni,ni->n", out[c + "_gradient"], STATES), out[c])
               for c in ("max_stress", "tsai_wu", "hashin", "puck"))


@check("V5", "example 08: array exposures against 1 / strength_ratio of the criterion objects (4 criteria, 2000 states)",
       "independent computation", 1e-9, "examples/08_exposures_at_scale")
def _():
    st = CFRP.strength
    rng = np.random.default_rng(0)
    stress = np.zeros((2000, 6))
    stress[:, 0] = rng.uniform(-1.2, 1.2, 2000) * st.Xt
    stress[:, 1] = rng.uniform(-1.2, 1.2, 2000) * st.Yc
    stress[:, 5] = rng.uniform(-1.2, 1.2, 2000) * st.S12
    out = ply_exposures(stress, st)
    objects = {"max_stress": MaximumStressCriterion(), "tsai_wu": TsaiWuCriterion(),
               "hashin": HashinCriterion("3d"), "puck": PuckCriterion()}
    return max(rel(out[k], [1.0 / c.evaluate(s, st).strength_ratio for s in stress]) for k, c in objects.items())


# --- V6 Pagano's plate and ply recovery -------------------------------------------------

E2 = 1e9
PAGANO_CARD = MaterialCard(
    name="Pagano 1970",
    elastic=ElasticProperties3D(E1=25 * E2, E2=E2, E3=E2, v12=0.25, v23=0.25, v13=0.25, G12=0.5 * E2, G23=0.2 * E2,
                                G13=0.5 * E2),
    strength=StrengthProperties3D(1.0, 1.0, 1.0, 1.0, 1.0),
)
# [0/90/90/0], equal plies: exact values of Pagano and Hatfield (1972) as tabulated by
# Natarajan et al. (2013, Table 2) and Lohani et al. (2007, Tables 3 and 4).
PUBLISHED = {
    (10, "sigma_x"): 0.559, (10, "sigma_y"): 0.403, (10, "tau_xz"): 0.301,
    (100, "sigma_x"): 0.539, (100, "sigma_y"): 0.271, (100, "tau_xz"): 0.339, (100, "w"): 0.4347,
    (4, "tau_yz"): 0.292,
}


def pagano_four_layer(S: float) -> Dict[str, float]:
    """Normalised values of the [0/90/90/0] plate at a / h = S, as Pagano tabulates them."""
    lam = Laminate.from_angles(PAGANO_CARD, [0, 90, 90, 0], 0.25)
    plate = PaganoPlate(lam, S, S)
    nd = plate.nondimensional()
    prof = plate.profile(41)
    k = int(np.flatnonzero(np.isclose(prof.z, 0.25))[0])  # sigma_y at z = h/4, in the 90° ply
    return {"w": nd["w"], "sigma_x": nd["sigma_x_top"], "sigma_y": prof.sigma_y[k] / S**2,
            "tau_xz": nd["tau_xz_mid"], "tau_yz": nd["tau_yz_mid"]}


@check("V6", "[0/90/90/0] σx, σy, τxz, τyz and w against the published exact values (8 entries)",
       "Pagano and Hatfield (1972)", 1e-2, "test_four_layer_plate_matches_published_values")
def _():
    cache = {S: pagano_four_layer(S) for S in {S for S, _ in PUBLISHED}}
    return max(rel(cache[S][q], v) for (S, q), v in PUBLISHED.items())


# [0/90/0], equal plies, b = 3a: Loredo's (2014) exact state-space solution, as tabulated by
# Loredo and Castel (2013, arXiv:1311.1463, Table 2) to five digits.
LOREDO_W = {2: 8.1659, 4: 2.8211, 10: 0.91891, 100: 0.50766}


@check("V6", "[0/90/0], b = 3a: w at a/h = 2, 4, 10 and 100 against an independent exact solution",
       "Loredo (2014)", 1e-4, "test_rectangular_three_layer_plate_matches_independent_exact_solution")
def _():
    lam = Laminate.from_angles(PAGANO_CARD, [0, 90, 0], 1.0 / 3.0)
    return max(rel(PaganoPlate(lam, S, 3 * S).nondimensional()["w"], w) for S, w in LOREDO_W.items())


@check("V6", "example 04: [0/45/-45/90]s under Nx and Mx, ply stresses integrate to the applied N and M",
       "equilibrium", 1e-12, "examples/04_ply_stress_through_thickness")
def _():
    lam = Laminate.from_angles(CFRP, [0, 45, -45, 90, 90, -45, 45, 0], 0.125e-3)
    N, M = np.array([100e3, 0.0, 0.0]), np.array([10.0, 0.0, 0.0])
    rec = ply_stress_strain(lam, *solve_strains(lam, N, M), positions=("bottom", "top"))
    N_out, M_out = np.zeros(3), np.zeros(3)
    for k in range(lam.n_plies):
        (b, t) = np.flatnonzero(rec.ply_index == k)
        zb, zt, sb, st = rec.z[b], rec.z[t], rec.stress_global[b], rec.stress_global[t]
        N_out += 0.5 * (sb + st) * (zt - zb)
        M_out += (zt - zb) / 6.0 * (sb * (2 * zb + zt) + st * (zb + 2 * zt))
    return max(rel(N_out, N), rel(M_out, M))


@check("V6", "face tractions: σz = 0 below, q0 above; τxz = τyz = 0", "boundary conditions", 1e-9,
       "test_face_tractions", unit="abs./q0")
def _():
    lam = Laminate.from_angles(CFRP, [0, 90, 0], 1e-3 / 3)
    prof = PaganoPlate(lam, 0.01, 0.01, q0=2.0).profile(11)
    vals = [prof.sigma_z[0], prof.sigma_z[-1] - 2.0, prof.tau_xz[0], prof.tau_xz[-1], prof.tau_yz[0], prof.tau_yz[-1]]
    return float(np.abs(vals).max() / 2.0)


@check("V6", "u, v, w, σz, τxz, τyz continuous at every interface", "continuity", 1e-9, "test_interface_continuity")
def _():
    lam = Laminate.from_angles(CFRP, [0, 90, 90, 0], 0.25e-3)
    prof = PaganoPlate(lam, 0.01, 0.02).profile(5)
    errs = []
    for k in range(lam.n_plies - 1):
        top, bottom = 5 * k + 4, 5 * (k + 1)
        for f in (prof.u, prof.v, prof.w, prof.sigma_z, prof.tau_xz, prof.tau_yz):
            errs.append(abs(f[top] - f[bottom]) / np.abs(f).max())
    return float(max(errs))


@check("V6", "[0/90/0] centre deflection at a/h = 200 against Navier CLPT (R10.11)", "closed form (thin limit)",
       2e-3, "test_thin_plate_limit_approaches_clpt")
def _():
    h = 1e-3
    lam = Laminate.from_angles(CFRP, [0, 90, 0], h / 3)
    a = 200 * h
    D = integrate_abd(lam)[3:, 3:]
    p = np.pi / a
    w_clpt = 1.0 / (D[0, 0] * p**4 + 2 * (D[0, 1] + 2 * D[2, 2]) * p**4 + D[1, 1] * p**4)
    return rel(PaganoPlate(lam, a, a).centre_deflection(), w_clpt)


@check("V6", "excess over CLPT falls as 1/S²: ratio of excesses at S = 100 and 200, minus 4",
       "asymptotic order", 0.2, "test_thin_plate_limit_approaches_clpt", unit="abs.")
def _():
    h = 1e-3
    lam = Laminate.from_angles(CFRP, [0, 90, 0], h / 3)
    D = integrate_abd(lam)[3:, 3:]
    excess = []
    for S in (100.0, 200.0):
        a = S * h
        p = np.pi / a
        w_clpt = 1.0 / (D[0, 0] * p**4 + 2 * (D[0, 1] + 2 * D[2, 2]) * p**4 + D[1, 1] * p**4)
        excess.append(PaganoPlate(lam, a, a).centre_deflection() / w_clpt - 1.0)
    return abs(excess[0] / excess[1] - 4.0)


@check("V6", "ply recovery against a hand assembly of (R8.1)–(R8.3)", "independent computation", 1e-12,
       "test_ply_stress_strain_matches_hand_assembly")
def _():
    lam = Laminate.from_angles(CFRP, [0, 45, -45, 90], 0.25e-3)
    eps0, kappa = np.array([1.0e-4, -2.0e-5, 3.0e-5]), np.array([0.8, -0.2, 0.1])
    rec = ply_stress_strain(lam, eps0, kappa)
    errs = []
    row = 0
    for ply, (zb, zt) in zip(lam.plies, lam.ply_bounds()):
        for z in (zb, 0.5 * (zb + zt), zt):
            eps = eps0 + z * kappa
            sigma = ply.Q_bar @ eps
            errs += [rel(rec.stress_global[row], sigma), rel(rec.stress_material[row], ply.to_material_stress(sigma)),
                     rel(rec.strain_material[row], ply.to_material_strain(eps))]
            row += 1
    return max(errs)


@check("V6", "recovered stress integrates to the section resultants (bottom and top samples, trapezoid)",
       "independent computation (R8 Section 3.4)", 1e-12, "test_bending_resultants_rebuild_from_face_samples")
def _():
    eps0, kappa = np.array([2.0e-4, -5.0e-5, 1.0e-5]), np.array([0.5, 0.2, -0.3])
    rec = ply_stress_strain(UNSYM, eps0, kappa, positions=("bottom", "top"))
    N = np.zeros(3)
    M = np.zeros(3)
    for k, ply in enumerate(UNSYM.plies):
        sb, st = rec.stress_global[2 * k], rec.stress_global[2 * k + 1]
        zb, zt = rec.z[2 * k], rec.z[2 * k + 1]
        N += 0.5 * (sb + st) * (zt - zb)
        # sigma linear in z, so the moment integral is exact with the linear-moment rule
        M += (zt - zb) / 6.0 * (sb * (2 * zb + zt) + st * (zb + 2 * zt))
    nm = integrate_abd(UNSYM) @ np.concatenate([eps0, kappa])
    return max(rel(N, nm[:3]), rel(M, nm[3:]))


@check("V6", "RZT and layerwise: enriched stress integrates to C_ee e, offset [0/30/-60/90] (R8.5)",
       "independent computation (R8 Section 3.6)", 1e-10, "test_enriched_stress_rebuilds_the_generalised_resultants")
def _():
    lam = Laminate.from_angles(CFRP, [0, 30, -60, 90], 0.25e-3, offset=0.4e-3)
    errs = []
    for model in (RefinedZigZagModel(), LayerwiseModel()):
        section = model.generalized_section(lam)
        m = section.n_functions
        rng = np.random.default_rng(39)
        eps0, kappa, grad_a = 1e-4 * rng.normal(size=3), rng.normal(size=3), rng.normal(size=(m, 4))
        rec = ply_stress_strain(lam, eps0, kappa, section=section, grad_a=grad_a)
        res = np.zeros(6 + 4 * m)
        for i, (k, z) in enumerate(zip(rec.ply_index, rec.z)):
            E, _ = strain_operators_at(section.basis, z, "below" if rec.position[i] == "top" else "above")
            res += lam.plies[k].thickness * (4 if rec.position[i] == "mid" else 1) / 6 * E.T @ rec.stress_global[i]
        ref = section.C_ee @ np.concatenate([eps0, kappa, grad_a.ravel()])
        errs += [np.abs(res[p] - ref[p]).max() / np.abs(ref[p]).max() for p in (slice(3), slice(3, 6), slice(6, None))]
    return max(errs)


def enriched_plate_error(model, S: float) -> float:
    """Largest error of ply_stress_strain (bottom, mid, top of every ply) against Pagano's plate, both stacks.

    sigma_x and sigma_y at the plate centre and tau_xy at a corner, each relative to its
    largest value through the thickness.
    """
    worst = 0.0
    for angles in ([0, 90, 90, 0], [0, 90, 0]):
        lam = Laminate.from_angles(PAGANO_CARD, angles, 1.0 / len(angles))
        plate, exact = NavierPlate(model, lam, S, S), PaganoPlate(lam, S, S).profile(3)
        p, q = plate.p, plate.q
        U, V, _, X, Y = plate.amplitudes[:5]
        ax, ay = plate.amplitudes[5:].reshape(-1, 2).T
        o = np.zeros_like(ax)
        centre = ply_stress_strain(lam, [-p * U, -q * V, 0], [-p * X, -q * Y, 0], section=plate.section,
                                   grad_a=np.stack([-p * ax, o, o, -q * ay], axis=1)).stress_global
        corner = ply_stress_strain(lam, [0, 0, q * U + p * V], [0, 0, q * X + p * Y], section=plate.section,
                                   grad_a=np.stack([o, q * ax, p * ay, o], axis=1)).stress_global
        for got, ref in ((centre[:, 0], exact.sigma_x), (centre[:, 1], exact.sigma_y), (corner[:, 2], exact.tau_xy)):
            worst = max(worst, float(np.abs(got - ref).max() / np.abs(ref).max()))
    return worst


for _name, _model, _S, _tol in (("RZT", RefinedZigZagModel(), 4, 0.16), ("RZT", RefinedZigZagModel(), 10, 0.035),
                                ("layerwise, 4 per ply", LayerwiseModel(sublayers=4), 4, 0.04),
                                ("layerwise, 4 per ply", LayerwiseModel(sublayers=4), 10, 0.01)):
    @check("V6", f"{_name}: σx, σy, τxy in every ply at a/h = {_S}, both V7 stacks", "Pagano (exact 3D)", _tol,
           "test_enriched_ply_stress_against_pagano")
    def _(model=_model, S=_S):
        return enriched_plate_error(model, S)


@check("V6", "interlaminar stress of one ply: parabolic τxz and cubic σz", "closed form", 1e-9,
       "test_homogeneous_ply_gives_the_closed_forms")
def _():
    h, Q, q, o = 2e-3, 3.0e3, 1.0e4, np.zeros(6)
    out = interlaminar_stress_from_resultants(Laminate.from_angles(CFRP, [0], h, offset=0.7e-3), [0, 0, 0, Q, 0, 0], o,
                                              d2R_dx2=[0, 0, 0, -q, 0, 0], d2R_dxdy=o, d2R_dy2=o, points_per_ply=11)
    s = 2.0 * (out.z - 0.7e-3) / h
    return max(rel(out.shear_global[:, 1], 1.5 * Q / h * (1 - s**2)),
               rel(out.sigma_z, q * (0.5 + 0.75 * s - 0.25 * s**3)))


STRIP_ANGLES = [30, -45, 60, 0]


@check("V6", "interlaminar shear integrates to the shear forces, offset [30/-45/60/0]",
       "moment equilibrium", 1e-10, "test_shear_stress_integrates_to_the_shear_forces")
def _():
    lam = Laminate.from_angles(CFRP, STRIP_ANGLES, 0.25e-3, offset=0.4e-3)
    dRx = np.array([2e4, -1e4, 3e4, 700.0, -300.0, 150.0])
    dRy = np.array([5e4, -3e4, -2e4, 90.0, 400.0, -250.0])
    out = interlaminar_stress_from_resultants(lam, dRx, dRy)
    simpson = np.tile([1.0, 4.0, 1.0], lam.n_plies) * 0.25e-3 / 6.0
    return rel(simpson @ out.shear_global, [dRx[5] + dRy[4], dRx[3] + dRy[5]])


def interlaminar_plate_errors(model, S: float) -> tuple[float, float]:
    """Largest errors of the shear stresses and of sigma_z against Pagano's plate, both stacks.

    For a cross-ply plate the parts of the gradients that tau_yz, tau_xz and sigma_z need, each at the
    point where it peaks, do not mix, so one call recovers all three amplitudes.
    """
    shear = normal = 0.0
    for angles in ([0, 90, 90, 0], [0, 90, 0]):
        lam = Laminate.from_angles(PAGANO_CARD, angles, 1.0 / len(angles))
        plate, exact = NavierPlate(model, lam, S, S), PaganoPlate(lam, S, S).profile(11)
        p, q, e = plate.p, plate.q, plate._Be @ plate.amplitudes
        ss = np.array([1, 1, 0, 1, 1, 0] + [1, 0, 0, 1] * plate.n_functions, dtype=float)
        cc = 1.0 - ss
        out = interlaminar_stress(lam, p * (ss - cc) * e, q * (ss - cc) * e, d2e_dx2=-p * p * ss * e,
                                  d2e_dxdy=p * q * cc * e, d2e_dy2=-q * q * ss * e, section=plate.section,
                                  points_per_ply=11)
        shear = max(shear, rel(out.shear_global[:, 0], exact.tau_yz), rel(out.shear_global[:, 1], exact.tau_xz))
        normal = max(normal, rel(out.sigma_z, exact.sigma_z))
    return shear, normal


for _name, _model, _S, _shear, _normal in (
        ("FSDT", FSDTModel(), 4, 0.30, 0.05), ("FSDT", FSDTModel(), 10, 0.10, 0.01),
        ("FSDT", FSDTModel(), 100, 0.0025, 1.5e-4), ("RZT", RefinedZigZagModel(), 4, 0.06, 0.01),
        ("layerwise, 4 per ply", LayerwiseModel(sublayers=4), 4, 0.055, 0.01),
        ("layerwise, 4 per ply", LayerwiseModel(sublayers=4), 10, 0.02, 0.001)):
    @check("V6", f"{_name}: interlaminar τyz, τxz at a/h = {_S}, both V7 stacks", "Pagano (exact 3D)", _shear,
           "test_plate_recovery_against_pagano")
    def _(model=_model, S=_S):
        return interlaminar_plate_errors(model, S)[0]

    @check("V6", f"{_name}: σz at a/h = {_S}, both V7 stacks", "Pagano (exact 3D)", _normal,
           "test_plate_recovery_against_pagano")
    def _(model=_model, S=_S):
        return interlaminar_plate_errors(model, S)[1]


def exact_strip(lam: Laminate, length: float, points: int) -> np.ndarray:
    """Exact 3D [sigma_z, tau_yz, tau_xz] of an angle-ply strip under sigma_z = sin(pi x / length) on top.

    Generalised plane strain, u = U cos, v = V cos, w = W sin: the state-space method of R10 for
    X = [U, V, W, Txz, Tyz, Z] with the C16, C26, C36 and C45 terms kept.
    """
    p, systems = np.pi / length, []
    for ply in lam.plies:
        C = rotate_stiffness_3d(ply.material.elastic.stiffness_matrix(), ply.angle)
        A = np.zeros((6, 6))
        A[:2, 3:5] = np.linalg.inv(C[np.ix_([4, 3], [4, 3])])
        A[0, 2] = -p
        A[2, 0], A[2, 1], A[2, 5] = p * C[0, 2] / C[2, 2], p * C[2, 5] / C[2, 2], 1.0 / C[2, 2]
        for row, i in ((3, 0), (4, 5)):
            A[row, 0], A[row, 1] = p * p * C[i, 0], p * p * C[i, 5]
            A[row] -= p * C[i, 2] * A[2]
        A[5, 3] = p
        systems.append(A)
    P = np.eye(6)
    for A, ply in zip(systems, lam.plies):
        P = _expm(A * ply.thickness) @ P
    X, rows = np.concatenate([np.linalg.solve(P[3:, :3], [0.0, 0.0, 1.0]), np.zeros(3)]), []
    for A, ply in zip(systems, lam.plies):
        rows += [(_expm(A * t) @ X)[[5, 4, 3]] for t in np.linspace(0.0, ply.thickness, points)]
        X = _expm(A * ply.thickness) @ X
    return np.array(rows)


for _S, _tol in ((10, 0.07), (50, 0.003)):
    @check("V6", f"angle-ply strip [30/-45/60/0]: τyz, τxz and σz from CLPT gradients at a/h = {_S}",
           "exact 3D solution of the strip", _tol, "test_angle_ply_strip_against_exact_3d_solution")
    def _(S=_S):
        lam, p, free, o = Laminate.from_angles(PAGANO_CARD, STRIP_ANGLES, 0.25), np.pi / S, [0, 2, 3], np.zeros(6)
        e = np.zeros(6)
        e[free] = np.linalg.solve(integrate_abd(lam)[np.ix_(free, free)], [0.0, 0.0, 1.0 / p**2])
        out = interlaminar_stress(lam, p * e, o, d2e_dx2=-p * p * e, d2e_dxdy=o, d2e_dy2=o, points_per_ply=9)
        exact = exact_strip(lam, S, 9)
        return max(rel(out.sigma_z, exact[:, 0]), rel(out.shear_global[:, 0], exact[:, 1]),
                   rel(out.shear_global[:, 1], exact[:, 2]))


@check("V6", "shear forces only (R8.11): τyz, τxz at a/h = 100, both V7 stacks", "Pagano (exact 3D)", 0.25,
       "test_shear_forces_alone_are_an_approximation")
def _():
    worst = 0.0
    for angles in ([0, 90, 90, 0], [0, 90, 0]):
        lam = Laminate.from_angles(PAGANO_CARD, angles, 1.0 / len(angles))
        exact = PaganoPlate(lam, 100, 100).profile(11)
        w = np.tile([1, 4, 2, 4, 2, 4, 2, 4, 2, 4, 1], len(angles)) / (30.0 * len(angles))  # Simpson in each ply
        out = interlaminar_stress_from_resultants(lam, [0, 0, 0, w @ exact.tau_xz, 0, 0],
                                                  [0, 0, 0, 0, w @ exact.tau_yz, 0], points_per_ply=11)
        worst = max(worst, rel(out.shear_global[:, 0], exact.tau_yz), rel(out.shear_global[:, 1], exact.tau_xz))
    return worst


# --- V7 Plate theories against Pagano's exact solution --------------------------------

THEORIES = {
    "CLPT": CLPTModel(),
    "FSDT": FSDTModel(),
    "RZT, condensed": RefinedZigZagModel(condensed=True),
    "RZT": RefinedZigZagModel(),
    "Layerwise, 4 per ply": LayerwiseModel(sublayers=4),
}
STACKS = {"[0/90/90/0]": [0, 90, 90, 0], "[0/90/0]": [0, 90, 0]}
SPANS = (4, 10, 20, 50, 100)
QUANTITIES = ("w", "sigma_x_top", "tau_xz_mid", "tau_yz_mid")
SYMBOLS = {"w": "w̄", "sigma_x_top": "σ̄x", "tau_xz_mid": "τ̄xz", "tau_yz_mid": "τ̄yz"}
# per theory: (largest error at a/h = 4, largest at a/h >= 10), the envelopes test_navier.py asserts
ENVELOPES = {
    "CLPT": (0.80, 0.45),
    "FSDT": (0.47, 0.14),
    "RZT, condensed": (0.47, 0.14),
    "RZT": (0.16, 0.035),
    "Layerwise, 4 per ply": (0.04, 0.006),
}
_GRID: Dict = {}


def theory_grid() -> Dict:
    """Relative error of every theory against PaganoPlate: grid[stack][S][theory][quantity]."""
    if not _GRID:
        for name, angles in STACKS.items():
            lam = Laminate.from_angles(PAGANO_CARD, angles, 1.0 / len(angles))
            _GRID[name] = {}
            for S in SPANS:
                exact = PaganoPlate(lam, S, S).nondimensional()
                row = {}
                for theory, model in THEORIES.items():
                    nd = NavierPlate(model, lam, S, S).nondimensional()
                    row[theory] = {k: nd[k] / exact[k] - 1.0 for k in QUANTITIES}
                _GRID[name][S] = row
    return _GRID


def _worst(theory: str, spans) -> float:
    grid = theory_grid()
    return max(abs(grid[st][S][theory][k]) for st in STACKS for S in spans for k in QUANTITIES)


@check("V7", "example 03: exact w̄ of the [0/90/90/0] plate at a/h = 100 against the published value",
       "Pagano and Hatfield (1972)", 1e-3, "examples/03_theories_vs_pagano")
def _():
    lam = Laminate.from_angles(PAGANO_CARD, [0, 90, 90, 0], 0.25)
    return rel(PaganoPlate(lam, 100, 100).nondimensional()["w"], 0.4347)


@check("V7", "CLPT Navier solution against the closed form (R10.11), [0/90/0], a/h = 4 and 100", "closed form",
       1e-12, "test_clpt_matches_closed_form")
def _():
    lam = Laminate.from_angles(PAGANO_CARD, [0, 90, 0], 1.0 / 3)
    D = integrate_abd(lam)[3:, 3:]
    errs = []
    for S in (4.0, 100.0):
        p = np.pi / S
        w = 1.0 / (D[0, 0] * p**4 + 2 * (D[0, 1] + 2 * D[2, 2]) * p**4 + D[1, 1] * p**4)
        errs.append(rel(NavierPlate(CLPTModel(), lam, S, S).centre_deflection(), w))
    return max(errs)


@check("V7", "FSDT Navier solution against the hand-assembled 3 x 3 bending system, [0/90/0], a/h = 4 to 100",
       "independent computation", 1e-12, "test_fsdt_matches_hand_assembled_system")
def _():
    lam = Laminate.from_angles(PAGANO_CARD, [0, 90, 0], 1.0 / 3)
    D = integrate_abd(lam)[3:, 3:]
    As = FSDTModel().transverse_shear_matrix(lam)
    A44, A55 = As[0, 0], As[1, 1]
    errs = []
    for S in SPANS:
        p = q = np.pi / S
        K = np.array([
            [A55 * p * p + A44 * q * q, A55 * p, A44 * q],
            [A55 * p, D[0, 0] * p * p + D[2, 2] * q * q + A55, (D[0, 1] + D[2, 2]) * p * q],
            [A44 * q, (D[0, 1] + D[2, 2]) * p * q, D[2, 2] * p * p + D[1, 1] * q * q + A44],
        ])
        w = np.linalg.solve(K, [1.0, 0.0, 0.0])[0]
        errs.append(rel(NavierPlate(FSDTModel(), lam, S, S).centre_deflection(), w))
    return max(errs)


# [0/90/90/0], FSDT with k = 5/6: Reddy and Chao (1981), as tabulated by Natarajan et al. (2013, Table 2)
FSDT_PUBLISHED = {
    (10, "w"): 0.6628, (10, "sigma_x"): 0.4989, (10, "sigma_y"): 0.3615, (10, "tau_xz"): 0.1667,
    (100, "w"): 0.4337, (100, "sigma_x"): 0.5382, (100, "sigma_y"): 0.2705, (100, "tau_xz"): 0.1780,
}


def fsdt_four_layer(S: float) -> Dict[str, float]:
    """FSDT values of the [0/90/90/0] plate as Reddy and Chao tabulate them (τxz from the ply law)."""
    lam = Laminate.from_angles(PAGANO_CARD, [0, 90, 90, 0], 0.25)
    plate = NavierPlate(FSDTModel(), lam, S, S)
    nd = plate.nondimensional()
    return {"w": nd["w"], "sigma_x": nd["sigma_x_top"],
            "sigma_y": plate.in_plane_stress(0.25, side="below")[1] / S**2,
            "tau_xz": plate.transverse_shear_stress(0.0)[0] / S}


@check("V7", "[0/90/90/0] FSDT w, σx, σy, τxz against published values (8 entries)", "Reddy and Chao (1981)",
       1e-3, "test_fsdt_matches_published_values")
def _():
    cache = {S: fsdt_four_layer(S) for S in {S for S, _ in FSDT_PUBLISHED}}
    return max(rel(cache[S][q], v) for (S, q), v in FSDT_PUBLISHED.items())


@check("V7", "equilibrium τxz, τyz vanish on the top face, every theory, both stacks, a/h = 4",
       "boundary condition", 1e-12, "test_equilibrium_shear_vanishes_on_top_face", unit="abs./max τ")
def _():
    errs = []
    for angles in STACKS.values():
        lam = Laminate.from_angles(PAGANO_CARD, angles, 1.0 / len(angles))
        for model in THEORIES.values():
            plate = NavierPlate(model, lam, 4.0, 4.0)
            zs = np.linspace(lam.z_interfaces[0], lam.z_interfaces[-1], 41)
            scale = max(np.abs(plate.equilibrium_shear_stress(z)).max() for z in zs)
            errs.append(np.abs(plate.equilibrium_shear_stress(lam.z_interfaces[-1])).max() / scale)
    return float(max(errs))


@check("V7", "layerwise with one layer per ply against RZT, both stacks, a/h = 4 to 100", "independent computation",
       1e-9, "test_layerwise_one_layer_per_ply_equals_rzt")
def _():
    errs = []
    for angles in STACKS.values():
        lam = Laminate.from_angles(PAGANO_CARD, angles, 1.0 / len(angles))
        for S in SPANS:
            lw = NavierPlate(LayerwiseModel(), lam, S, S).nondimensional()
            rzt = NavierPlate(RefinedZigZagModel(), lam, S, S).nondimensional()
            errs.append(max(rel(lw[k], rzt[k]) for k in QUANTITIES))
    return max(errs)


def _envelope_checks():
    for theory, (thick, rest) in ENVELOPES.items():
        @check("V7", f"{theory}: largest error in w̄, σ̄x, τ̄xz, τ̄yz at a/h = 4, both stacks", "Pagano (exact 3D)",
               thick, "test_theory_error_envelopes")
        def _(theory=theory):
            return _worst(theory, (4,))

        @check("V7", f"{theory}: largest error at a/h = 10 to 100, both stacks", "Pagano (exact 3D)", rest,
               "test_theory_error_envelopes")
        def _(theory=theory):
            return _worst(theory, SPANS[1:])


_envelope_checks()


@check("V7", "every theory within 1 % of every quantity at a/h = 100, both stacks", "Pagano (thin limit)", 1e-2,
       "test_theories_converge_in_the_thin_limit")
def _():
    return max(_worst(theory, (100,)) for theory in THEORIES)


@check("V7", "example 14: foam sandwich plate, FSDT with the equilibrium factor, centre deflection at a/h = 10 to 100",
       "Pagano (exact 3D)", 1e-2, "examples/14_sandwich_shear")
def _():
    lam = _sandwich(1e-3, 20e-3)
    spans = [S * lam.thickness for S in (10, 20, 50, 100)]
    return max(rel(NavierPlate(FSDTModel("equilibrium"), lam, a, a).nondimensional()["w"],
                   PaganoPlate(lam, a, a).nondimensional()["w"]) for a in spans)


# --- V8 Layup derivatives ---------------------------------------------------------------

@check("V8", "dQ̄/dθ against the derivative of the invariant form, 7 angles", "closed form (R12.7)", 1e-6,
       "test_q_bar_derivative_matches_invariant_closed_form")
def _():
    Q = CFRP.elastic.reduced_stiffness()
    _, U2, U3, _, _ = stiffness_invariants(Q)
    errs = []
    for deg in (-75.0, -30.0, 0.0, 17.0, 45.0, 90.0, 130.0):
        t = np.radians(deg)
        s2, c2, s4, c4 = np.sin(2 * t), np.cos(2 * t), np.sin(4 * t), np.cos(4 * t)
        d16, d26 = U2 * c2 + 4 * U3 * c4, U2 * c2 - 4 * U3 * c4
        ref = np.array([[-2 * U2 * s2 - 4 * U3 * s4, 4 * U3 * s4, d16],
                        [4 * U3 * s4, 2 * U2 * s2 - 4 * U3 * s4, d26], [d16, d26, 4 * U3 * s4]])
        errs.append(rel(transform_reduced_stiffness_derivative(Q, deg), np.radians(ref)))
    return max(errs)


FIXED = {"mid-plane": 0.0, "bottom": 0.5, "top": -0.5}  # how far the offset moves per unit thickness


def _derivative_laminates() -> List[Laminate]:
    """A symmetric stack, an offset hybrid, an offset skin and a foam-core sandwich."""
    glass = create_default_library().get("E-glass/epoxy")
    hybrid = MaterialCard("glass", glass.elastic, None, HygrothermalProperties(6e-6, 30e-6, beta2=0.3))
    foam = MaterialCard("foam", FOAM.elastic, None, HygrothermalProperties(50e-6, 50e-6))
    return [Laminate.from_angles(CFRP, [0, 45, -45, 90, 90, -45, 45, 0], 0.125e-3),
            Laminate([Ply(CFRP, 0.2e-3, 30.0), Ply(hybrid, 0.35e-3, -60.0), Ply(CFRP, 0.1e-3, 10.0)], offset=0.4e-3),
            Laminate.from_angles(CFRP, [0, 90, 45], 0.25e-3, offset=0.375e-3),
            Laminate([Ply(CFRP, 1e-3, 30.0), Ply(foam, 10e-3), Ply(CFRP, 0.5e-3, -45.0), Ply(CFRP, 1e-3)])]


def _central(fun, lam: Laminate, k: int, surface: str = "") -> np.ndarray:
    """Central difference of ``fun(laminate)`` with ply k's angle, or its thickness with ``surface`` held fixed."""
    ply = lam.plies[k]
    h = 1e-4 * ply.thickness if surface else 1e-2
    out = []
    for step in (h, -h):
        new = Ply(ply.material, ply.thickness + step, ply.angle) if surface else Ply(ply.material, ply.thickness,
                                                                                      ply.angle + step)
        out.append(fun(lam.replace_ply(k, new).with_offset(lam.offset + (FIXED[surface] * step if surface else 0.0))))
    return (out[0] - out[1]) / (2 * h)


def _worst_difference(derivatives, fun, blocks, laminates, thickness: bool) -> float:
    """Largest error against central differences, each block against its largest entry over the plies."""
    errs = []
    for lam in laminates:
        for surface in (FIXED if thickness else [""]):
            d = derivatives(lam, surface or "mid-plane")[1 if thickness else 0]
            fd = np.array([_central(fun, lam, k, surface) for k in range(lam.n_plies)])
            errs += [rel(d[(...,) + b], fd[(...,) + b]) for b in blocks]
    return max(errs)


ABD_BLOCKS = [(slice(r, r + 3), slice(c, c + 3)) for r, c in ((0, 0), (0, 3), (3, 3))]
NM_BLOCKS = [(slice(0, 3),), (slice(3, 6),)]
GRADIENT_STATE = HygrothermalState(-80.0, 0.01, temperature_gradient=4e4, moisture_gradient=-12.0)


def _difference_checks():
    engine = HygrothermalEngine()
    monoclinic = MaterialCard("monoclinic", _turned_card(25.0).elastic, None,
                              HygrothermalProperties(-0.5e-6, 28e-6, beta2=0.4))
    general = Laminate([Ply(monoclinic, 0.2e-3, 10.0), Ply(CFRP, 0.15e-3, -50.0), Ply(monoclinic, 0.3e-3, 75.0)],
                       offset=0.1e-3)
    stacks = _derivative_laminates()
    profile = ThroughThicknessProfile.per_ply(
        temperature=[[-60.0, 15.0, 8.0], -40.0, [-20.0, -30.0, 0.0, 5.0]], moisture=[0.0, [0.01, 0.004, -0.002], 0.005],
        eigenstrain=[[-2e-4, -3e-4, 0, 0, 0, 1e-5], [[0.0] * 6, [-1e-4, 2e-4, 0, 0, 0, -3e-5]], [0.0] * 6])

    def free(state):
        return (lambda lam, s: free_resultant_derivatives(lam, state, s), lambda lam: engine.resultant_vector(lam, state),
                NM_BLOCKS)

    def shear(model):
        return (lambda lam, s: transverse_shear_derivatives(lam, model, s), model.transverse_shear_matrix, [()])

    abd = (abd_derivatives, integrate_abd, ABD_BLOCKS)
    rows = [
        ("ABD, three stacks", abd, stacks[:3], "test_abd_{}_derivative"),
        ("ABD, plies with a monoclinic C", abd, [general], "test_general_c_laminate_derivatives"),
        ("N^ht and M^ht, linear temperature and moisture, three stacks", free(GRADIENT_STATE), stacks[:3],
         "test_free_resultant_{}_derivative"),
        ("N^ht and M^ht, per-ply profile with an eigenstrain", free(profile), stacks[1:2],
         "test_profile_free_resultant_{}_derivative"),
        ("A_s, FSDT with k = 5/6, four stacks", shear(FSDTModel()), stacks, "test_transverse_shear_{}_derivative"),
        ("A_s, FSDT with the equilibrium factor, four stacks", shear(FSDTModel("equilibrium")), stacks,
         "test_transverse_shear_{}_derivative"),
    ]
    for text, (derivatives, fun, blocks), laminates, test in rows:
        for word, by in (("angle", "each ply angle"), ("thickness", "each ply thickness, every fixed surface")):
            @check("V8", f"{text}: with {by}", "central difference", 1e-6, test.format(word))
            def _(derivatives=derivatives, fun=fun, blocks=blocks, laminates=laminates, thickness=word == "thickness"):
                return _worst_difference(derivatives, fun, blocks, laminates, thickness)


_difference_checks()


@check("V8", "example 12: Σ t_k dκ/dt_k = -κ for the free curvature of a cooled unsymmetric laminate",
       "scaling law (exact)", 1e-10, "examples/12_layup_tolerances")
def _():
    lam = Laminate([Ply(CFRP, t, a) for t, a in ((0.10e-3, 0), (0.15e-3, 30), (0.125e-3, -60), (0.20e-3, 90))])
    state, abd = HygrothermalState(-150.0), integrate_abd(lam)
    x = np.linalg.solve(abd, HygrothermalEngine().resultant_vector(lam, state))
    dR, dABD = free_resultant_derivatives(lam, state)[1], abd_derivatives(lam)[1]
    d_kappa = np.linalg.solve(abd, (dR - dABD @ x).T).T[:, 3:]
    return rel(np.array([p.thickness for p in lam.plies]) @ d_kappa, -x[3:])


# --- V9 Stresses at a straight free edge -----------------------------------------------

EDGE_PLY = 1e-3
EDGE_CARD = MaterialCard(
    "graphite/epoxy", ElasticProperties3D(E1=137.895e9, E2=14.479e9, E3=14.479e9, v12=0.21, v13=0.21, v23=0.21,
                                          G12=5.8605e9, G13=5.8605e9, G23=5.8605e9), None,
    hygrothermal=HygrothermalProperties(0.36e-6, 28.8e-6, 28.8e-6))
# the section mesh of tests/test_free_edge.py: eps_x, kappa_x, kappa_xy, delta T, then
# distance [mm] and [sigma_z, tau_yz, tau_xz] [MPa] on the upper +-45 interface at the +y edge
SECTION_MESH = {
    "tension": ((7.81453e-4, 0.0, 0.0, 0.0),
                [(0.099079, (-0.56092, None, -7.55717)), (0.997756, (0.17059, None, -1.93603))]),
    "cooling by 100 K": ((-4.49193e-4, 0.0, 0.0, -100.0),
                         [(0.099079, (3.30336, None, 44.50550)), (0.997756, (-1.00464, None, 11.40161))]),
    "bending": ((0.0, 0.625531, -0.160931, 0.0),
                [(0.099079, (-1.47283, 0.93893, -4.54336)), (0.997756, (0.21217, 0.69535, -0.74678))]),
    "torsion": ((0.0, 0.080465, -0.378935, 0.0),
                [(0.099079, (-1.85275, 0.78183, 3.82627)), (0.997756, (0.10486, 1.07201, 2.76784))]),
}


def _register_section_mesh(name, load, rows, tolerance, test):
    @check("V9", f"[45/-45]s, {name}: σz, τyz, τxz at 0.1 and 1 ply from the edge", "two-dimensional section mesh",
           tolerance, test)
    def _():
        ex, kx, kxy, dT = load
        lam = Laminate.from_angles(EDGE_CARD, [45, -45, -45, 45], EDGE_PLY)
        field = FreeEdge(lam, 180.0, elements_per_ply=8).solve(
            [ex, 0.0, 0.0], [kx, 0.0, kxy], state=HygrothermalState(delta_temperature=dT))
        errors = []
        for d, reference in rows:
            sz, tnz, ttz = field.interface_stress(d * 1e-3).traction[2] / 1e6
            pairs = [(c, r) for c, r in zip((sz, -tnz, -ttz), reference) if r is not None]
            errors.append(rel(*zip(*pairs)))
        return max(errors)


for _name, (_load, _rows) in SECTION_MESH.items():
    _bends = _name in ("bending", "torsion")
    _register_section_mesh(
        _name, _load, _rows, 0.012 if _bends else 5e-3,
        "test_bending_and_twist_match_a_section_mesh" if _bends else "test_tension_and_cooling_match_a_section_mesh")


@check("V9", "[45/-45]s, τxz at 0.0015 to 0.01 plies from the edge against 7.95 r^-0.170 MPa",
       "Raju and Crews (1980)", 0.02, "test_matches_raju_and_crews")
def _():
    lam = Laminate.from_angles(EDGE_CARD, [45, -45, -45, 45], EDGE_PLY)
    field = FreeEdge(lam, elements_per_ply=16).solve([1e-3, 0.0, 0.0])
    r = np.geomspace(0.0015, 0.01, 6)
    shear = np.array([abs(field.interface_stress(x * EDGE_PLY).traction[0, 2]) for x in r]) / 1e6
    return float(np.abs(shear / (7.95 * r**-0.170) - 1.0).max())


def _edge_stack():
    return Laminate.from_angles(CFRP, [30, -60, 90, 0], EDGE_PLY)


@check("V9", "[30/-60/90/0], stretched, bent, twisted and cooled: interface shear integrated from the edge against the "
       "force in the plies below", "equilibrium", 1e-6, "test_traction_balances_the_plies_below")
def _():
    lam, state = _edge_stack(), HygrothermalState(delta_temperature=-80.0)
    field = FreeEdge(lam).solve([1e-3, 0.0, 0.0], [0.2, 0.0, 0.1], state=state)
    d = 40.0 * lam.thickness
    shear = field.interface_stress(d, average=True).traction[:, 1:] * d
    # the far stress is linear in z here, so the mid-ply value is the ply average
    force = [EDGE_PLY * field.stress(d, z + 0.5 * EDGE_PLY)[[1, 5]] for z in lam.z_interfaces[:-2]]
    return rel(shear, -np.cumsum(force, axis=0))


@check("V9", "[30/-60/90/0]: traction averaged over 1 ply, 4 against 8 elements per ply", "refinement", 1e-3,
       "test_averages_converge")
def _():
    a, b = (FreeEdge(_edge_stack(), elements_per_ply=m).solve([1e-3, 0.0, 0.0])
            .interface_stress(EDGE_PLY, average=True).traction for m in (4, 8))
    return rel(a, b)


@check("V9", "[30/-60/90/0] under Nx: stress far from the edge against `ply_stress_strain`", "classical theory", 1e-6,
       "test_far_from_the_edge_is_classical")
def _():
    lam = _edge_stack()
    eps0, kappa = solve_strains(lam, N=[1e5, 0.0, 0.0])
    field = FreeEdge(lam).solve(eps0, kappa)
    mid = ply_stress_strain(lam, eps0, kappa, positions=("mid",))
    return rel([field.stress(1.0, z)[[0, 1, 5]] for z in mid.z], mid.stress_global)


# --- V10 Energy release rate of an edge delamination -----------------------------------

PSI = 6894.757293168
RAJU_PLY = 0.0054 * 0.0254
RAJU_CARD = MaterialCard(
    "graphite/epoxy", ElasticProperties3D(E1=19.5e6 * PSI, E2=1.48e6 * PSI, E3=1.48e6 * PSI, v12=0.3, v13=0.3, v23=0.49,
                                          G12=0.8e6 * PSI, G13=0.8e6 * PSI, G23=0.497e6 * PSI), None,
    hygrothermal=HygrothermalProperties(-0.4e-6, 26e-6, 26e-6))
RAJU_STACK = [0, 35, -35, 90, 90, -35, 35, 0]


def _isotropic_card(E, v):
    G = 0.5 * E / (1.0 + v)
    return MaterialCard("isotropic", ElasticProperties3D(E1=E, E2=E, E3=E, v12=v, v13=v, v23=v, G12=G, G13=G, G23=G), None)


def _isotropic_pair(stiff):
    a, b = Ply(_isotropic_card(10e6 * PSI, 0.3), RAJU_PLY), Ply(_isotropic_card(stiff * PSI, 0.0), RAJU_PLY)
    return Laminate([a] * 3 + [b] * 2 + [a] * 3)


# laminate, length in plies, reference modulus [Pa], G / (eps^2 t E), then closure length in plies: shares of I, II, III [%]
RAJU_MODES = {
    "[0/35/-35/90]s, both 35/90 interfaces, 20 plies long (Table 1)": (
        lambda: Laminate.from_angles(RAJU_CARD, RAJU_STACK, RAJU_PLY), 20.0, 19.5e6 * PSI, 0.0406,
        {0.5: (21.22, 79.98, -1.20), 0.25: (22.41, 78.82, -1.23), 0.125: (23.49, 77.76, -1.25),
         0.0625: (24.65, 76.58, -1.24)}, 1.0, "test_modes_match_raju_crews_and_aminpour"),
    "two isotropic materials without oscillation (Table 2)": (
        lambda: _isotropic_pair(19.231e6), None, 10e6 * PSI, 0.0137,
        {0.25: (39.20, 60.80, 0.0), 0.125: (39.21, 60.70, 0.0), 0.0625: (39.19, 60.81, 0.0)}, 0.2,
        "test_isotropic_pair_matches_raju_crews_and_aminpour"),
    "two isotropic materials with oscillation (Table 3)": (
        lambda: _isotropic_pair(30e6), None, 10e6 * PSI, 0.0177,
        {0.25: (47.81, 52.19, 0.0), 0.125: (49.44, 50.56, 0.0), 0.0625: (51.06, 49.94, 0.0)}, 0.2,
        "test_isotropic_pair_matches_raju_crews_and_aminpour"),
}


def _register_modes(name, make, plies, modulus, total, table, points, test):
    def field():
        length = None if plies is None else plies * RAJU_PLY
        return DelaminatedEdge(make(), [2, 4], length=length, elements_per_ply=8).solve([1e-3, 0.0, 0.0])

    @check("V10", f"{name}: share of mode I, in fractions of G", "Raju, Crews and Aminpour (1987)", points / 100.0, test)
    def _():
        rates = [(field().energy_release_rate(d * RAJU_PLY), row) for d, row in table.items()]
        return max(abs(G.G_I[0] / G.total[0] - row[0] / 100.0) for G, row in rates)

    @check("V10", f"{name}: total of both interfaces", "Raju, Crews and Aminpour (1987)", 5e-3, test)
    def _():
        return rel(field().energy_release_rate(0.25 * RAJU_PLY).total.sum() / (1e-6 * 8.0 * RAJU_PLY * modulus), total)


for _name, _case in RAJU_MODES.items():
    _register_modes(_name, *_case)


# O'Brien, Raju and Garber (1985), Table 2: ply [in], onset strain, moisture [%], G and G_I [in-lb/in^2] for the strain
# alone, then with cooling by 280 F and moisture
OBRIEN_EDGE = [
    (0.0053, 0.00471, 0.0, 0.674, 0.635, 1.053, 0.815), (0.0054, 0.00465, 0.21, 0.670, 0.631, 0.962, 0.775),
    (0.0053, 0.00493, 0.32, 0.740, 0.697, 0.944, 0.804), (0.0053, 0.00521, 0.52, 0.825, 0.777, 0.937, 0.838),
    (0.0054, 0.00548, 1.55, 0.866, 0.816, 0.628, 0.621)]


def _obrien_errors(residual):
    """Largest error of the total (relative) and of the share of mode I over the five moisture contents."""
    errors = []
    for inch, strain, moisture, *values in OBRIEN_EDGE:
        E1, h = (18.1e6 if moisture > 1.0 else 18.7e6) * PSI, inch * 0.0254
        card = MaterialCard(
            "T300/5208", ElasticProperties3D(E1=E1, E2=1.23e6 * PSI, E3=1.23e6 * PSI, v12=0.292, v13=0.292, v23=0.292,
                                             G12=0.832e6 * PSI, G13=0.832e6 * PSI, G23=0.832e6 * PSI), None,
            hygrothermal=HygrothermalProperties(-0.41e-6, 26.8e-6, 26.8e-6, 0.0, 5560e-6, 5560e-6))
        lam = Laminate.from_angles(card, [35, -35, 0, 90, 90, 0, -35, 35], h)
        state = HygrothermalState(-280.0 / 1.8, moisture) if residual else HygrothermalState()
        eps0 = np.array([strain, 0.0, 0.0]) + (solve_strains(lam, state=state)[0] if residual else 0.0)
        G = DelaminatedEdge(lam, [2, 4]).solve(eps0, state=state).energy_release_rate(0.25 * h)
        total, opening = values[2:] if residual else values[:2]
        errors.append((rel(G.total.sum() / (PSI * 0.0254), total), abs(G.G_I[0] / G.total[0] - opening / total)))
    return np.max(errors, axis=0)


for _residual, _name in ((False, "measured strain alone"), (True, "with cooling by 156 K and moisture")):
    check("V10", f"[35/-35/0/90]s at five moisture contents, {_name}: total of both interfaces",
          "O'Brien, Raju and Garber (1985)", 0.04, "test_cooled_laminate_matches_obrien")(
              lambda r=_residual: _obrien_errors(r)[0])
    check("V10", f"[35/-35/0/90]s at five moisture contents, {_name}: share of mode I, in fractions of G",
          "O'Brien, Raju and Garber (1985)", 0.03, "test_cooled_laminate_matches_obrien")(
              lambda r=_residual: _obrien_errors(r)[1])


@check("V10", "[0/30/90/-45], offset, cooled with a gradient, edge at 20°: modes summed against the energy of laminate theory",
       "laminate theory", 1e-5, "test_modes_sum_to_the_energy_of_laminate_theory")
def _():
    lam = Laminate.from_angles(RAJU_CARD, [0, 30, 90, -45], RAJU_PLY, offset=0.4e-3)
    state = HygrothermalState(delta_temperature=-150.0, temperature_gradient=1e4)
    field = DelaminatedEdge(lam, 1, 20.0).solve([1e-3, 0.0, 0.0], [1.0, 0.0, 0.5], state=state)
    return max(rel(field.energy_release_rate(d * RAJU_PLY).total.sum(), field.classical_total) for d in (0.1, 1.0))


def _released(lam, k, length, strain):
    """Energy a delamination releases: half its opening against the stress it removes [J/m]."""
    field = FreeEdge(lam, elements_per_ply=8).solve(strain)
    crack = DelaminatedEdge(lam, k, length=length, elements_per_ply=8).solve(strain)
    x, w = np.polynomial.legendre.leggauss(24)
    c = 0.5 * (1.0 + x)
    n, weight = length * c**3, 1.5 * length * c**2 * w
    stress = np.array([field.interface_stress(d).traction[k][::-1] for d in n])
    corner = length * field.interface_stress(length, average=True).traction[k][::-1] - weight @ stress
    return 0.5 * (np.einsum("i,ij,ij", weight, stress, crack.opening(length - n)[0]) + corner @ crack.opening(length)[0, 0])


@check("V10", "[30/-60/90/0], delaminated over 1 ply: G against the derivative of the energy released with the length",
       "energy balance", 2e-3, "test_finite_length_is_the_derivative_of_the_energy")
def _():
    lam, strain = Laminate.from_angles(RAJU_CARD, [30, -60, 90, 0], RAJU_PLY), [3e-3, 0.0, 0.0]

    def energy(length):
        return _released(lam, 2, length, strain)

    G = DelaminatedEdge(lam, 2, length=RAJU_PLY, elements_per_ply=8).solve(strain).energy_release_rate(0.05 * RAJU_PLY)
    return rel(G.total, [(energy(1.01 * RAJU_PLY) - energy(0.99 * RAJU_PLY)) / (0.02 * RAJU_PLY)])


# --- V11 Onset of an edge delamination by strength and energy --------------------------

ONSET_CARD = MaterialCard("graphite/epoxy", EDGE_CARD.elastic,
                          StrengthProperties3D(Xt=1500e6, Xc=1500e6, Yt=40e6, Yc=246e6, S12=68e6))


def _coupled(angles, k, ply, toughness, m=4):
    lam = Laminate.from_angles(ONSET_CARD, angles, ply)
    return coupled_delamination_onset(lam, k, toughness, [1e-3, 0.0, 0.0], closure_length=0.25 * ply, elements_per_ply=m)


@check("V11", "[30/-60/90/0]: mean energy release rate over 0.1 to 10 plies against the work of the opening",
       "energy balance", 1e-2, "test_energy_condition_is_an_energy_balance")
def _():
    ply, strain = 0.125e-3, [1e-3, 0.0, 0.0]
    lam = Laminate.from_angles(ONSET_CARD, [30, -60, 90, 0], ply)
    onset = _coupled([30, -60, 90, 0], 1, ply, InterlaminarToughness(200.0, 200.0, 1.0), 8)
    errors = []
    for length, ratio in list(zip(onset.lengths, onset.energy_ratio))[::3]:
        if 0.1 * ply < length < 10.0 * ply:
            errors.append(abs(ratio**2 * _released(lam, 1, length, strain) / length / 200.0 - 1.0))
    return max(errors)


@check("V11", "[45/-45]s: load against thickness^-1/2, plies of 1 and 10 µm", "scaling law", 1e-6,
       "test_thin_plies_are_governed_by_energy")
def _():
    tough = InterlaminarToughness(150.0, 500.0, 1.5)
    a, b = (_coupled([45, -45, -45, 45], 0, h, tough).strength_ratio for h in (1e-6, 1e-5))
    return rel(a / b, np.sqrt(10.0))


@check("V11", "[45/-45]s: exponent of G against length, 0.0015 to 0.01 plies, against 1 - 2 x 0.170",
       "Raju and Crews (1980)", 0.05, "test_short_delaminations_release_energy_as_the_singularity_says")
def _():
    lam = Laminate.from_angles(ONSET_CARD, [45, -45, -45, 45], EDGE_PLY)
    length = np.geomspace(0.0015, 0.01, 4) * EDGE_PLY
    G = [DelaminatedEdge(lam, 0, length=a, elements_per_ply=16).solve([1e-3, 0.0, 0.0]).energy_release_rate(a).total[0]
         for a in length]
    return abs(np.polyfit(np.log(length), np.log(G), 1)[0] - (1.0 - 2.0 * 0.170))


# --- V12 Stresses round a circular hole ------------------------------------------------

#: Raju and Crews (1982), Figs 12 and 13, read off the plots at 0, 15, ... 90 degrees: the
#: interface of the outer and inner ply, 0.002 plies from the hole, over the gross stress
HOLE_ANGLES = range(0, 91, 15)
HOLE_STRAIGHT = {
    "[0/90]s": ([-0.02, 0.02, -0.035, -0.16, -0.22, -0.065, 0.21], [0.0, 0.24, -0.16, -0.58, -1.14, -1.82, 0.0]),
    "[90/0]s": ([-0.045, 0.005, -0.03, -0.16, -0.245, -0.14, 0.095], [0.0, -0.24, 0.16, 0.57, 1.14, 1.82, 0.0]),
}
HOLE_SOLID = {
    "[0/90]s": ([-0.02, 0.02, -0.015, -0.135, -0.19, -0.08, 0.065], [0.0, 0.25, -0.12, -0.57, -1.13, -1.62, 0.0]),
    "[90/0]s": ([-0.02, 0.0, -0.05, -0.18, -0.26, -0.12, 0.105], [0.0, -0.25, 0.12, 0.57, 1.13, 1.62, 0.0]),
}
_hole_cache = {}


def _hole(name):
    el = ElasticProperties3D(E1=138e9, E2=14.5e9, E3=14.5e9, v12=0.21, v13=0.21, v23=0.21,
                             G12=5.86e9, G13=5.86e9, G23=5.86e9)
    angles = [0, 90, 90, 0] if name == "[0/90]s" else [90, 0, 0, 90]
    return CircularHole(Laminate.from_angles(MaterialCard("graphite/epoxy", el, None), angles, 1e-3), 20e-3,
                        elements_per_ply=16)


def _hole_stress(name):
    """[sigma_z, tau_z-theta] at the upper interface over the gross stress, one column per angle."""
    if name not in _hole_cache:
        hole = _hole(name)
        s = np.array([hole.edge_field(t, [4e-3, 0.0, 0.0]).interface_stress(2e-6).traction[2] for t in HOLE_ANGLES])
        # t runs clockwise, against theta
        _hole_cache[name] = np.array([s[:, 0], -s[:, 2]])
    return _hole_cache[name]


@check("V12", "[0/90]s: stress concentration beside the hole against 4.87", "Raju and Crews (1982)", 1e-3,
       "test_published_stress_concentration")
def _():
    return rel(_hole("[0/90]s").resultants(0.0, 90.0, [1.0, 0.0, 0.0])[:1], [4.87])


@check("V12", "[0/45/-45/90]s: resultants on five radii and seven angles against an isotropic plate", "Kirsch", 1e-6,
       "test_quasi_isotropic_plate_is_kirsch")
def _():
    hole = CircularHole(Laminate.from_angles(RAJU_CARD, [0, 45, -45, 90, 90, -45, 45, 0], RAJU_PLY), 5e-3)
    errors = []
    for r in (1.0, 1.1, 1.5, 3.0, 10.0):
        for angle in HOLE_ANGLES:
            t, q = np.radians(angle), r**-2
            radial = 0.5 * (1 - q) + 0.5 * (1 - 4 * q + 3 * q * q) * np.cos(2 * t)
            hoop = 0.5 * (1 + q) - 0.5 * (1 + 3 * q * q) * np.cos(2 * t)
            shear = -0.5 * (1 + 2 * q - 3 * q * q) * np.sin(2 * t)
            c, s = np.cos(t), np.sin(t)
            turn = np.array([[c, -s], [s, c]])
            want = turn @ np.array([[radial, shear], [shear, hoop]]) @ turn.T
            got = hole.resultants((r - 1.0) * 5e-3, angle, [1.0, 0.0, 0.0])
            errors.append(np.abs(got - [want[0, 0], want[1, 1], want[0, 1]]).max())
    return max(errors)


for _name in HOLE_STRAIGHT:
    @check("V12", f"{_name}: σz at the hole at seven angles against straight-edge finite elements, over the gross stress",
           "Raju and Crews (1982)", 0.01, "test_published_straight_edge_estimates")
    def _(name=_name):
        return np.abs(_hole_stress(name)[0] - HOLE_STRAIGHT[name][0]).max()

    @check("V12", f"{_name}: τzθ, likewise", "Raju and Crews (1982)", 0.02, "test_published_straight_edge_estimates")
    def _(name=_name):
        return np.abs(_hole_stress(name)[1] - HOLE_STRAIGHT[name][1]).max()

    @check("V12", f"{_name}: τzθ at seven angles against three-dimensional finite elements, over its largest value",
           "Raju and Crews (1982)", 0.13, "test_published_three_dimensional_shear")
    def _(name=_name):
        want = np.array(HOLE_SOLID[name][1])
        return np.abs(_hole_stress(name)[1] - want).max() / np.abs(want).max()

    @check("V12", f"{_name}: σz from 0° to 75°, likewise, over the gross stress", "Raju and Crews (1982)", 0.04,
           "test_published_three_dimensional_peel")
    def _(name=_name):
        return np.abs(_hole_stress(name)[0] - HOLE_SOLID[name][0])[:-1].max()


@check("V12", "example 16: τzθ at 75° in [0/90]s against straight-edge finite elements", "Raju and Crews (1982)", 0.02,
       "examples/16_circular_hole")
def _():
    return rel(_hole_stress("[0/90]s")[1, 5:6], [HOLE_STRAIGHT["[0/90]s"][1][5]])
# --- V13 Stresses at a square ply drop -------------------------------------------------

#: tests/data/ply_drop_section_mesh.json: [45/-45/30/-60] on a two-dimensional section mesh
DROP_CASES = json.loads((ROOT / "tests" / "data" / "ply_drop_section_mesh.json").read_text())["cases"]


def _isotropic_card(E, v, alpha=0.0):
    G = E / (2.0 * (1.0 + v))
    return MaterialCard("isotropic", ElasticProperties3D(E1=E, E2=E, E3=E, v12=v, v13=v, v23=v, G12=G, G13=G, G23=G),
                        None, hygrothermal=HygrothermalProperties(alpha, alpha, alpha))


def _register_ply_drop(case):
    what = "ply 3 of 4 filled with resin" if case["filler"] else "top ply stops"

    @check("V13", f"[45/-45/30/-60], {what}, {case['name']}: σz, τyz, τxz at 0.2 and 1 ply from the drop, over the largest",
           "two-dimensional section mesh", 0.015, "test_matches_a_section_mesh")
    def _():
        ex, kx, kxy, dT = case["load"]
        lam = Laminate.from_angles(EDGE_CARD, [45, -45, 30, -60], EDGE_PLY)
        state = HygrothermalState(delta_temperature=dT)
        strain = FreeEdge(lam, elements_per_ply=2).solve([ex, 0.0, 0.0], [kx, 0.0, kxy], state=state).strain
        drop = PlyDrop(lam, case["dropped"], filler=_isotropic_card(3.5e9, 0.35, 60e-6) if case["filler"] else None,
                       elements_per_ply=8)
        field = drop.solve(strain[:3], strain[3:], state=state)
        got = [field.thick.interface_stress(1e-3 * y).traction[k] if y > 0.0
               else field.thin.interface_stress(-1e-3 * y).traction[k] * [1.0, -1.0, -1.0] for k, y, *_ in case["rows"]]
        want = np.array([row[2:] for row in case["rows"]])
        return np.abs(np.array(got) / 1e6 - want).max() / np.abs(want).max()


for _case in DROP_CASES:
    _register_ply_drop(_case)


def _cracked_layers():
    """[total, shear share] of a long delamination from a drop, and those of Hutchinson and Suo."""
    h, stiff, rows = 1e-3, 70e9 / (1.0 - 0.3**2), []
    for n in (1, 2, 4, 9):
        eta, thick = 1.0 / n, (n + 1) * h
        lam = Laminate([Ply(_isotropic_card(70e9, 0.3), n * h, 0.0), Ply(_isotropic_card(70e9, 0.3), h, 0.0)])
        drop = PlyDrop(lam, 1, elements_per_ply=12)
        for N, M in ((1e5, 0.0), (0.0, 50.0), (1e5, -30.0)):
            G = drop.solve([0.0, N / (stiff * thick), 0.0], [0.0, 12.0 * M / (stiff * thick**3), 0.0]
                           ).long_delamination().energy_release_rate(0.02 * h)
            P = -N * eta / (1.0 + eta) - 6.0 * M * eta**2 / (1.0 + eta) ** 3 / h
            Q = -M * eta**3 / (1.0 + eta) ** 3
            U, V = 1.0 / (1.0 + 4.0 * eta + 6.0 * eta**2 + 3.0 * eta**3), 1.0 / (12.0 * (1.0 + eta**3))
            omega, gamma = np.radians(52.1 - 3.0 * eta), np.arcsin(6.0 * eta**2 * (1.0 + eta) * np.sqrt(U * V))
            K1 = P * np.cos(omega) / np.sqrt(2 * U * h) + Q * np.sin(omega + gamma) / np.sqrt(2 * V * h**3)
            K2 = P * np.sin(omega) / np.sqrt(2 * U * h) - Q * np.cos(omega + gamma) / np.sqrt(2 * V * h**3)
            rows.append((G.total[0], G.mode_ratio[0], (K1**2 + K2**2) / stiff, K2**2 / (K1**2 + K2**2)))
    return np.array(rows).T


@check("V13", "One layer on 1 to 9 thicknesses of the same isotropic material, delaminated from the drop, three loads: total",
       "Hutchinson and Suo (1992)", 1e-6, "test_long_delamination_is_hutchinson_and_suo")
def _():
    G, _, want, _ = _cracked_layers()
    return np.abs(G / want - 1.0).max()


@check("V13", "The same: shear share of the energy release rate", "Hutchinson and Suo (1992)", 0.01,
       "test_long_delamination_is_hutchinson_and_suo")
def _():
    _, share, _, want = _cracked_layers()
    return np.abs(share - want).max()


@check("V13", "Isotropic, 2:1 step in tension: σz, τnz at 0.003 to 0.03 plies against a sum of r^-0.4555 and r^-0.0915",
       "Williams (1952)", 5e-3, "test_corner_has_the_singularity_of_williams")
def _():
    lam = Laminate([Ply(_isotropic_card(70e9, 0.3), 2e-3, 0.0), Ply(_isotropic_card(70e9, 0.3), 1e-3, 0.0)])
    field = PlyDrop(lam, 1, elements_per_ply=16).solve([0.0, 1e-3, 0.0]).thick
    r = np.geomspace(0.003, 0.03, 8)
    errors = []
    for s in np.array([field.interface_stress(x * 1e-3).traction[0, :2] for x in r]).T:
        terms = np.stack([r**-0.4555, r**-0.0915], axis=1) / s[:, None]
        errors.append(np.abs(terms @ np.linalg.lstsq(terms, np.ones(8), rcond=None)[0] - 1.0).max())
    return max(errors)


@check("V13", "example 17: 1 and 3 of 20 plies dropped from each face in tension, energy release rate against two plates",
       "closed form", 1e-6, "examples/17_ply_drop")
def _():
    glass = create_default_library().get("E-glass/epoxy")
    thick = Laminate.from_angles(glass, [0] * 20, 0.9e-3)
    A = integrate_abd(thick)[0, 0]
    errors = []
    for n in (1, 3):
        drop = PlyDrop(thick, [*range(n), *range(20 - n, 20)], front_angle=90.0)
        G = drop.solve([1e6 / A, 0.0, 0.0]).long_delamination().energy_release_rate(0.225e-3).total
        errors.append(rel(G, np.full(2, 1e12 * (1.0 / integrate_abd(drop.thin_laminate)[0, 0] - 1.0 / A) / 4.0)))
    return max(errors)


# --- V14 Cohesive law of a ply interface ------------------------------------------------

COHESIVE = {name: CohesiveLaw(InterlaminarToughness(*values), 45e6, 75e6, 1e14) for name, values in (
    ("harper", (212.5, 1150.0, 1.12)), ("camanho", (240.0, 740.0, 2.1)), ("below one", (200.0, 900.0, 0.8)))}


def _separation(law, ratio, length, angle=0.6):
    """Separations of the given lengths whose energy has the shear share ``ratio``."""
    shear, opening = np.sqrt(ratio / law.shear_stiffness), np.sqrt((1.0 - ratio) / law.stiffness)
    u = np.array([shear * np.cos(angle), shear * np.sin(angle), opening])
    return np.multiply.outer(length, u / np.linalg.norm(u))


def _path_work(law, path):
    """Work done along a path, with the damage handed from point to point."""
    damage, traction = 0.0, []
    for delta in path:
        response = law.evaluate(delta, damage)
        damage = response.damage
        traction.append(response.traction)
    traction = np.array(traction)
    return np.sum(0.5 * (traction[1:] + traction[:-1]) * np.diff(path, axis=0))


def _enclosed(law, ratios):
    """Energy enclosed at each mode ratio, from the corners of the bilinear curve and points between."""
    out = []
    for b in ratios:
        onset, failure = law.separations(b)
        out.append(_path_work(law, _separation(law, b, np.concatenate([[0.0], np.linspace(onset, failure, 21)]))))
    return out


@check("V14", "energy enclosed at eleven mode ratios, three sets of toughness", "Benzeggagh-Kenane (R14.10)", 1e-12,
       "test_enclosed_energy_is_the_toughness")
def _():
    ratios = np.linspace(0.0, 1.0, 11)
    return max(np.abs(np.array(_enclosed(law, ratios)) / benzeggagh_kenane(ratios, law.toughness) - 1.0).max()
               for law in COHESIVE.values())


@check("V14", "pure modes: separation at failure", "Harper and Hallett (2015), 2G/σ from Table 1", 1e-12,
       "test_pure_modes_match_harper_and_hallett")
def _():
    return rel(COHESIVE["harper"].separations([0.0, 1.0])[1], [2 * 212.5 / 45e6, 2 * 1150.0 / 75e6])


@check("V14", "pure modes: peak traction", "Harper and Hallett (2015), Table 1", 1e-12,
       "test_pure_modes_match_harper_and_hallett")
def _():
    law = COHESIVE["harper"]
    onset = law.separations([0.0, 1.0])[0]
    return rel(np.linalg.norm(law.evaluate([[0.0, 0.0, onset[0]], [onset[1], 0.0, 0.0]]).traction, axis=1), [45e6, 75e6])


@check("V14", "index of the delamination criterion at onset, eleven mode ratios, three sets of toughness",
       "quadratic criterion (R9)", 1e-9, "test_onset_is_the_quadratic_criterion")
def _():
    strengths = StrengthProperties3D(Xt=1e9, Xc=1e9, Yt=1e8, Yc=1e8, S12=1e8, Zt=45e6, S13=75e6, S23=75e6)
    errs = []
    for law in COHESIVE.values():
        for b in np.linspace(0.0, 1.0, 11):
            t = law.evaluate(_separation(law, b, float(law.separations(b)[0]) * (1.0 - 1e-12))).traction
            index = DelaminationOnsetCriterion().evaluate(np.array([0.0, 0.0, t[2], t[1], t[0], 0.0]), strengths).index
            errs.append(abs(index - 1.0))
    return max(errs)


@check("V14", "tangent at 2000 random separations, relative to the normal stiffness", "central differences", 1e-7,
       "test_tangent_matches_central_differences")
def _():
    rng, h, errs = np.random.default_rng(0), 1e-12, []
    delta = rng.uniform(-1.0, 1.0, (2000, 3)) * [12e-6, 12e-6, 8e-6]
    before = rng.uniform(0.0, 0.99, 2000) * (rng.random(2000) < 0.5)
    for law in COHESIVE.values():
        numeric = np.stack([(law.evaluate(delta + h * e, before).traction - law.evaluate(delta - h * e, before).traction)
                            / (2.0 * h) for e in np.eye(3)], axis=-1)
        errs.append(np.abs(law.evaluate(delta, before).tangent - numeric).max() / law.stiffness)
    return max(errs)


@check("V14", "opened to a damage of 0.5, 0.9 or 0.97, closed, then slid apart: work done", "weighted toughness (R18.9)",
       1e-10, "test_switching_pure_modes_costs_the_weighted_toughness")
def _():
    errs = []
    for law in COHESIVE.values():
        (open_0, slide_0), (_, slide_1) = law.separations([0.0, 1.0])
        rho = open_0 / law.separations(0.0)[1]
        for d in (0.5, 0.9, 0.97):
            grown = 1.0 / (1.0 - d * (1.0 - rho))
            path = np.vstack([_separation(law, 0.0, np.array([0.0, open_0, open_0 * grown, 0.0])),
                              _separation(law, 1.0, np.array([slide_0 * grown, slide_1]))])
            share = rho * d * grown
            errs.append(rel(_path_work(law, path), law.toughness.G_Ic * share + law.toughness.G_IIc * (1.0 - share)))
    return max(errs)


@check("V14", "example 18: energy enclosed at 21 mode ratios", "Benzeggagh-Kenane (R14.10)", 1e-10,
       "examples/18_cohesive_law")
def _():
    law, ratios = COHESIVE["harper"], np.linspace(0.0, 1.0, 21)
    return rel(_enclosed(law, ratios), benzeggagh_kenane(ratios, law.toughness))


def write_theory_grid() -> None:
    """Write docs/v/measured/V7_grid.md: every theory's signed error at every a/h."""
    grid = theory_grid()
    lines = ["<!-- Written by scripts/validation.py; do not edit by hand. -->", ""]
    for stack in STACKS:
        lines += [f"**{stack}**, signed error in % against Pagano's solution: "
                  + ", ".join(SYMBOLS[k] for k in QUANTITIES), "",
                  "| Theory | " + " | ".join(f"a/h = {S}" for S in SPANS) + " |",
                  "|---|" + "---|" * len(SPANS)]
        for theory in THEORIES:
            cells = [" / ".join(f"{100 * grid[stack][S][theory][k]:+.1f}" for k in QUANTITIES) for S in SPANS]
            lines.append(f"| {theory} | " + " | ".join(cells) + " |")
        lines.append("")
    (OUT / "V7_grid.md").write_text("\n".join(lines))


# --- output -----------------------------------------------------------------------------

HEADER = ("<!-- Written by scripts/validation.py; do not edit by hand. -->\n\n"
          "| Check | Reference | Measured error | Tolerance | Test |\n|---|---|---|---|---|\n")


def fmt(x: float) -> str:
    return "0" if x == 0 else f"{x:.1e}"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="only compare errors with tolerances")
    args = parser.parse_args()
    rows: Dict[str, List[str]] = {}
    failed = []
    for c in CHECKS:
        err = float(c.measure())
        ok = err <= c.tolerance
        if not ok:
            failed.append(f"{c.key}: {c.check}: {err:.3e} > {c.tolerance:.0e}")
        tests = ", ".join(f"`{t.strip()}`" for t in c.test.split(","))
        rows.setdefault(c.key, []).append(
            f"| {c.check} | {c.reference} | {fmt(err)} ({c.unit}) | {fmt(c.tolerance)} | {tests} |")
    if not args.check:
        OUT.mkdir(parents=True, exist_ok=True)
        for key, lines in rows.items():
            (OUT / f"{key}.md").write_text(HEADER + "\n".join(lines) + "\n")
        write_theory_grid()
    for line in failed:
        print("FAIL", line)
    print(f"{len(CHECKS) - len(failed)} of {len(CHECKS)} checks within tolerance")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
