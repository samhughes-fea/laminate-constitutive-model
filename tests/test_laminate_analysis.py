"""Laminate compliance, engineering constants, load-to-strain solve and first-ply failure."""

import numpy as np
import pytest

from laminate_constitutive_model import (
    create_criterion,
    FailureMode,
    HygrothermalEngine,
    HygrothermalState,
    Laminate,
    MaximumStrainCriterion,
    MaximumStressCriterion,
    Ply,
    TsaiWuCriterion,
    bending_constants,
    first_ply_failure,
    integrate_abd,
    laminate_compliance,
    membrane_constants,
    ply_stress_strain,
    solve_strains,
    stiffness_invariants,
)

MN = 1.0e6  # Kaw's worked example is in MPa and m, so resultants are in MN/m
MPa = 1.0e6


@pytest.fixture(scope="module")
def kaw_laminate(cfrp):
    """[0/90/0] T300/5208 with 5 mm plies: Kaw, Mechanics of Composite Materials, chapter 5."""
    return Laminate.from_angles(cfrp, [0, 90, 0], 5e-3)


KAW_COOL_DOWN = HygrothermalState(delta_temperature=-75.0)


# --------------------------------------------------------------------------- compliance
def test_compliance_is_the_inverse_of_abd(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 30, -60, 90], 0.25e-3)
    assert np.allclose(laminate_compliance(lam) @ integrate_abd(lam), np.eye(6), atol=1e-10)


# --------------------------------------------------------------------------- engineering constants
def test_single_ply_constants_are_the_ply_constants(cfrp):
    e = cfrp.elastic
    lam = Laminate.from_angles(cfrp, [0], 1e-3)
    for c in (membrane_constants(lam), bending_constants(lam)):
        assert c.Ex == pytest.approx(e.E1, rel=1e-12)
        assert c.Ey == pytest.approx(e.E2, rel=1e-12)
        assert c.Gxy == pytest.approx(e.G12, rel=1e-12)
        assert c.nu_xy == pytest.approx(e.v12, rel=1e-12)
        assert c.nu_yx == pytest.approx(e.v12 * e.E2 / e.E1, rel=1e-12)
        assert max(abs(c.eta_xy_x), abs(c.eta_xy_y), abs(c.eta_x_xy), abs(c.eta_y_xy)) < 1e-14


def test_off_axis_ply_constants_match_closed_form(cfrp):
    """Jones (1999), (2.97)-(2.98): the off-axis moduli of one ply."""
    e = cfrp.elastic
    theta = 30.0
    c, s = np.cos(np.radians(theta)), np.sin(np.radians(theta))
    inv_Ex = c**4 / e.E1 + (1 / e.G12 - 2 * e.v12 / e.E1) * s**2 * c**2 + s**4 / e.E2
    inv_Ey = s**4 / e.E1 + (1 / e.G12 - 2 * e.v12 / e.E1) * s**2 * c**2 + c**4 / e.E2
    inv_Gxy = 2 * (2 / e.E1 + 2 / e.E2 + 4 * e.v12 / e.E1 - 1 / e.G12) * s**2 * c**2 + (s**4 + c**4) / e.G12
    nu_xy = (e.v12 / e.E1 * (s**4 + c**4) - (1 / e.E1 + 1 / e.E2 - 1 / e.G12) * s**2 * c**2) / inv_Ex
    S16 = (2 / e.E1 + 2 * e.v12 / e.E1 - 1 / e.G12) * s * c**3 - (2 / e.E2 + 2 * e.v12 / e.E1 - 1 / e.G12) * s**3 * c
    got = membrane_constants(Laminate.from_angles(cfrp, [theta], 1e-3))
    assert got.Ex == pytest.approx(1 / inv_Ex, rel=1e-12)
    assert got.Ey == pytest.approx(1 / inv_Ey, rel=1e-12)
    assert got.Gxy == pytest.approx(1 / inv_Gxy, rel=1e-12)
    assert got.nu_xy == pytest.approx(nu_xy, rel=1e-12)
    assert got.eta_xy_x == pytest.approx(S16 * (1 / inv_Ex), rel=1e-12)


@pytest.mark.parametrize("angles", [[0, 90, 90, 0], [45, -45, -45, 45], [0, 60, -60, -60, 60, 0]])
def test_balanced_symmetric_constants_match_closed_form(cfrp, angles):
    """B = 0 and A16 = A26 = 0: Ex = (A11 A22 - A12^2) / (h A22) and so on."""
    lam = Laminate.from_angles(cfrp, angles, 0.25e-3)
    A, h = integrate_abd(lam)[:3, :3], lam.thickness
    det = A[0, 0] * A[1, 1] - A[0, 1] ** 2
    got = membrane_constants(lam)
    assert got.Ex == pytest.approx(det / (h * A[1, 1]), rel=1e-12)
    assert got.Ey == pytest.approx(det / (h * A[0, 0]), rel=1e-12)
    assert got.Gxy == pytest.approx(A[2, 2] / h, rel=1e-12)
    assert got.nu_xy == pytest.approx(A[0, 1] / A[1, 1], rel=1e-12)
    assert got.nu_yx == pytest.approx(A[0, 1] / A[0, 0], rel=1e-12)
    assert abs(got.eta_xy_x) < 1e-12 and abs(got.eta_xy_y) < 1e-12


def test_quasi_isotropic_constants_match_invariants(cfrp):
    """Tsai and Pagano (1968): E = (U1^2 - U4^2) / U1, nu = U4 / U1, G = U5."""
    U1, _, _, U4, U5 = stiffness_invariants(cfrp.elastic.reduced_stiffness())
    got = membrane_constants(Laminate.from_angles(cfrp, [0, 45, -45, 90, 90, -45, 45, 0], 0.125e-3))
    assert got.Ex == pytest.approx((U1**2 - U4**2) / U1, rel=1e-12)
    assert got.Ey == pytest.approx((U1**2 - U4**2) / U1, rel=1e-12)
    assert got.nu_xy == pytest.approx(U4 / U1, rel=1e-12)
    assert got.Gxy == pytest.approx(U5, rel=1e-12)


def test_bending_constants_of_symmetric_laminate_match_d(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 90, 90, 0], 0.25e-3)
    D, h = integrate_abd(lam)[3:, 3:], lam.thickness
    d = np.linalg.inv(D)
    got = bending_constants(lam)
    assert got.Ex == pytest.approx(12 / (h**3 * d[0, 0]), rel=1e-12)
    assert got.Gxy == pytest.approx(12 / (h**3 * d[2, 2]), rel=1e-12)
    assert got.nu_xy == pytest.approx(-d[0, 1] / d[0, 0], rel=1e-12)
    # the outer 0° plies make the cross-ply stiffer in x bending than in y
    assert got.Ex > membrane_constants(lam).Ex > got.Ey


def test_constants_do_not_depend_on_the_offset(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 30, -60, 90], 0.25e-3)
    moved = lam.with_offset(0.5 * lam.thickness)
    assert membrane_constants(moved) == membrane_constants(lam)
    assert bending_constants(moved) == bending_constants(lam)


# --------------------------------------------------------------------------- solve
def test_solve_strains_inverts_abd(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 30, -60, 90], 0.25e-3, offset=0.1e-3)
    N, M = np.array([1e5, -2e4, 3e3]), np.array([5.0, -2.0, 1.0])
    eps0, kappa = solve_strains(lam, N, M)
    assert np.allclose(integrate_abd(lam) @ np.concatenate([eps0, kappa]), np.concatenate([N, M]), rtol=1e-10)


def test_solve_strains_adds_hygrothermal_resultants(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 30, -60, 90], 0.25e-3)
    state = HygrothermalState(delta_temperature=-100.0, delta_moisture=0.005, temperature_gradient=2e4)
    N = np.array([1e5, 0.0, 0.0])
    eps0, kappa = solve_strains(lam, N, state=state)
    load = np.concatenate([N, np.zeros(3)]) + HygrothermalEngine().resultant_vector(lam, state)
    assert np.allclose(integrate_abd(lam) @ np.concatenate([eps0, kappa]), load, rtol=1e-10)


def test_free_thermal_strain_of_kaw_laminate(kaw_laminate):
    """Kaw: [0/90/0] cooled by 75 °C, mid-plane strains -6.97695514e-5 and -1.94969027e-4."""
    eps0, kappa = solve_strains(kaw_laminate, state=KAW_COOL_DOWN)
    assert eps0 == pytest.approx([-6.97695513817e-5, -1.94969027119e-4, 0.0], rel=1e-9, abs=1e-15)
    assert np.allclose(kappa, 0.0, atol=1e-12)
    out = ply_stress_strain(kaw_laminate, eps0, kappa, positions=("mid",), state=KAW_COOL_DOWN)
    assert out.stress_material[0, :2] / MPa == pytest.approx([-8.088415421, 15.24419063], rel=1e-9)
    assert out.stress_material[1, :2] / MPa == pytest.approx([-30.48838126, 16.17683086], rel=1e-9)


# --------------------------------------------------------------------------- first-ply failure
def test_first_ply_failure_of_kaw_laminate(kaw_laminate):
    """Kaw: Tsai-Wu first-ply failure of [0/90/0] under Nx after a 75 °C cool-down.

    The 0° plies fail at Nx = 10.99660719 MN/m and the 90° ply at 4.278762324 MN/m.
    """
    fpf = first_ply_failure(kaw_laminate, N=[1.0 * MN, 0.0, 0.0], state=KAW_COOL_DOWN)
    assert fpf.load_factor == pytest.approx(4.278762324, rel=1e-9)
    assert fpf.margin == pytest.approx(fpf.load_factor - 1.0)
    assert fpf.ply_index == 1
    assert fpf.criterion == "TsaiWu" and fpf.mode is FailureMode.INTERACTIVE
    assert fpf.result.index == pytest.approx(1.0, abs=1e-12)
    zero_ply = fpf.load_factors[fpf.sample_ply_index == 0]
    assert zero_ply == pytest.approx(10.99660719, rel=1e-9)


def test_first_ply_failure_scales_mechanical_load_only(kaw_laminate):
    one = first_ply_failure(kaw_laminate, N=[1.0 * MN, 0.0, 0.0], state=KAW_COOL_DOWN)
    two = first_ply_failure(kaw_laminate, N=[2.0 * MN, 0.0, 0.0], state=KAW_COOL_DOWN)
    assert two.load_factor == pytest.approx(0.5 * one.load_factor, rel=1e-12)
    cold = first_ply_failure(kaw_laminate, N=[1.0 * MN, 0.0, 0.0])
    assert cold.load_factor > one.load_factor  # the residual stress takes part of the matrix strength


def test_first_ply_failure_without_state_is_the_least_strength_ratio(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 45, -45, 90, 90, -45, 45, 0], 0.125e-3)
    N, M = [2e5, 1e5, 4e4], [10.0, 0.0, 2.0]
    eps0, kappa = solve_strains(lam, N, M)
    out = ply_stress_strain(lam, eps0, kappa)
    crit = TsaiWuCriterion()
    ratios = [crit.evaluate(s, cfrp.strength).strength_ratio for s in out.stress_material]
    fpf = first_ply_failure(lam, N, M, criterion=crit)
    assert fpf.load_factor == pytest.approx(min(ratios), rel=1e-12)
    assert fpf.load_factors == pytest.approx(ratios, rel=1e-12)
    assert fpf.ply_index == out.ply_index[int(np.argmin(ratios))]
    assert fpf.z == pytest.approx(out.z[int(np.argmin(ratios))])


def test_first_ply_failure_of_unidirectional_ply_is_fibre_strength(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 0], 0.5e-3)
    Nx = 1e5
    fpf = first_ply_failure(lam, N=[Nx, 0.0, 0.0], criterion="max_stress")
    assert fpf.load_factor == pytest.approx(cfrp.strength.Xt * lam.thickness / Nx, rel=1e-12)
    assert fpf.mode is FailureMode.FIBER_TENSION
    assert not fpf.fails
    assert first_ply_failure(lam, N=[fpf.load_factor * Nx, 0.0, 0.0], criterion="max_stress").fails


def test_first_ply_failure_under_bending(cfrp):
    """Unidirectional: the faces reach Xt or Xc at Mx = X h^2 / 6; a cross-ply's inner 90° ply fails first."""
    ud = Laminate.from_angles(cfrp, [0, 0, 0, 0], 0.25e-3)
    fpf = first_ply_failure(ud, M=[1.0, 0.0, 0.0], criterion=MaximumStressCriterion())
    h = ud.thickness
    assert fpf.load_factor == pytest.approx(min(cfrp.strength.Xt, cfrp.strength.Xc) * h**2 / 6.0, rel=1e-12)
    assert fpf.position in ("bottom", "top") and abs(fpf.z) == pytest.approx(0.5 * h)
    cross = Laminate.from_angles(cfrp, [0, 90, 90, 0], 0.25e-3)
    fpf = first_ply_failure(cross, M=[1.0, 0.0, 0.0], criterion="max_stress")
    assert (fpf.ply_index, fpf.position, fpf.mode) == (2, "top", FailureMode.MATRIX_TENSION)


def test_first_ply_failure_under_max_strain_matches_hand_calculation(cfrp):
    """[0/45/-45/90]s under Nx: every ply has the same strain, so the first to reach its allowable governs."""
    el, st = cfrp.elastic, cfrp.strength
    lam = Laminate.from_angles(cfrp, [0, 45, -45, 90, 90, -45, 45, 0], 0.125e-3)
    U1, _, _, U4 = stiffness_invariants(cfrp.elastic.reduced_stiffness())[:4]
    h = lam.thickness
    ex, ey = U1 / (h * (U1**2 - U4**2)), -U4 / (h * (U1**2 - U4**2))
    hand = min(st.Xt / el.E1 / ex, -st.Yc / el.E2 / ey, st.Yt / el.E2 / ex, -st.Xc / el.E1 / ey,
               st.Yt / el.E2 / ((ex + ey) / 2), st.S12 / el.G12 / (ex - ey))
    fpf = first_ply_failure(lam, N=[1.0, 0.0, 0.0], criterion="max_strain")
    assert fpf.load_factor == pytest.approx(hand, rel=1e-10)
    assert (fpf.criterion, fpf.mode) == ("MaxStrain", FailureMode.MATRIX_TENSION)
    assert lam.plies[fpf.ply_index].angle == 90


def test_max_strain_uses_each_plys_own_constants(library):
    """In a hybrid under equal strain, each ply fails at its own Yt / E2 or Xt / E1."""
    carbon, glass = library.get("T300/5208"), library.get("E-glass/epoxy")
    lam = Laminate([Ply(m, 0.25e-3, a) for m, a in ((carbon, 0), (glass, 90), (glass, 90), (carbon, 0))])
    N = [1e5, 0.0, 0.0]
    eps0, _ = solve_strains(lam, N)
    fpf = first_ply_failure(lam, N, criterion="max_strain", positions=("mid",))
    expected = []
    for ply in lam.plies:
        e1, e2 = (eps0[0], eps0[1]) if ply.angle == 0 else (eps0[1], eps0[0])
        el, st = ply.material.elastic, ply.material.strength
        expected.append(1.0 / max(e1 * el.E1 / st.Xt, -e1 * el.E1 / st.Xc, e2 * el.E2 / st.Yt, -e2 * el.E2 / st.Yc))
    assert np.allclose(fpf.load_factors, expected, rtol=1e-10)
    # a criterion built with one card's constants keeps them, in every ply
    fixed = first_ply_failure(lam, N, criterion=MaximumStrainCriterion(carbon.elastic), positions=("mid",))
    assert fixed.load_factors[1] != pytest.approx(expected[1], rel=1e-3)


def test_max_strain_ignores_the_free_thermal_strain(cfrp):
    """Heated without load, a unidirectional laminate strains but has no stress, so it does not fail."""
    ud = Laminate.from_angles(cfrp, [0, 0], 0.25e-3)
    state = HygrothermalState(delta_temperature=500.0)
    fpf = first_ply_failure(ud, N=[1e5, 0.0, 0.0], criterion="max_strain", state=state)
    assert fpf.load_factor == pytest.approx(cfrp.strength.Xt * ud.thickness / 1e5, rel=1e-8)


def test_first_ply_failure_with_bisection_matches_tsai_wu_quadratic(cfrp):
    """With a fixed stress the Tsai-Wu load factor is the positive root of a quadratic."""
    lam = Laminate.from_angles(cfrp, [0, 30, -60, 90], 0.25e-3)
    state = HygrothermalState(delta_temperature=-120.0, delta_moisture=0.004)
    N = [1e5, 2e4, -1e4]
    fpf = first_ply_failure(lam, N, state=state, positions=("top",))
    crit = TsaiWuCriterion()
    F, FF = crit.coefficients(cfrp.strength)
    idx = [0, 1, 5]
    F, FF = F[idx], FF[np.ix_(idx, idx)]
    mech = ply_stress_strain(lam, *solve_strains(lam, N), positions=("top",)).stress_material
    fixed = ply_stress_strain(lam, *solve_strains(lam, state=state), positions=("top",), state=state).stress_material
    roots = []
    for m, t in zip(mech, fixed):
        a, b, c = m @ FF @ m, F @ m + 2 * t @ FF @ m, F @ t + t @ FF @ t - 1.0
        roots.append((-b + np.sqrt(b * b - 4 * a * c)) / (2 * a))
    assert fpf.load_factors == pytest.approx(roots, rel=1e-11)


@pytest.mark.parametrize("criterion", ["hashin_2d", "hashin_3d"])
def test_first_ply_failure_stops_at_the_first_failure_of_a_non_convex_envelope(cfrp, criterion):
    """FC-003: a ply that fails before s1 falls through zero is safe again after it."""
    lam = Laminate.from_angles(cfrp, [45, 0, -45, 90], 0.25e-3)
    state, N = HygrothermalState(delta_temperature=-100.0), np.array([-1e5, -2e5, 1e5])
    fpf = first_ply_failure(lam, N, criterion=criterion, state=state)

    def index(factor):
        s = ply_stress_strain(lam, *solve_strains(lam, factor * N, state=state), state=state).stress_material
        return max(create_criterion(criterion).evaluate(x, cfrp.strength).index for x in s)

    assert index(fpf.load_factor) == pytest.approx(1.0, rel=1e-9)
    assert max(index(f) for f in np.linspace(0.0, 0.9999, 200) * fpf.load_factor) < 1.0
    assert index(0.62) > 1.0 and fpf.load_factor < 0.62 and fpf.ply_index == 0


def test_first_ply_failure_edge_cases(cfrp, kaw_laminate):
    assert first_ply_failure(kaw_laminate).load_factor == np.inf
    hot = first_ply_failure(kaw_laminate, N=[1e3, 0.0, 0.0], state=HygrothermalState(delta_temperature=-1000.0))
    assert hot.load_factor == 0.0 and hot.fails
    with pytest.raises(KeyError):
        first_ply_failure(kaw_laminate, N=[1e3, 0, 0], criterion="no_such_criterion")
    with pytest.raises(ValueError):
        first_ply_failure(kaw_laminate, N=[1e3, 0, 0], positions=("middle",))
