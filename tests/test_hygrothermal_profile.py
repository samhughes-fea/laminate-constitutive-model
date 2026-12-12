"""Per-ply polynomial profiles of temperature, moisture and eigenstrain (R7 section 3.6)."""

import numpy as np
import pytest

from laminate_constitutive_model import (
    HygrothermalEngine,
    HygrothermalState,
    Laminate,
    PlyProfile,
    RefinedZigZagModel,
    ThroughThicknessProfile,
    ThroughThicknessState,
    first_ply_failure,
    ply_stress_strain,
    solve_strains,
)
from laminate_constitutive_model.laminate_kinematics import generalized_hygrothermal

ANGLES = [0, 45, 90, -30]
T_PLY = 0.3e-3


def _close(a, b, rel=1e-12):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return np.allclose(a, b, rtol=rel, atol=rel * max(np.abs(b).max(), 1e-300))


@pytest.fixture(params=[0.0, 0.8e-3], ids=["no-offset", "offset"])
def lam(request, cfrp):
    return Laminate.from_angles(cfrp, ANGLES, T_PLY, offset=request.param)


def test_both_states_satisfy_the_protocol(lam):
    state = HygrothermalState(-100.0)
    assert isinstance(state, ThroughThicknessState)
    assert isinstance(ThroughThicknessProfile.from_state(state, lam), ThroughThicknessState)


def test_linear_profile_reproduces_the_linear_state(lam):
    state = HygrothermalState(-120.0, 0.01, temperature_gradient=2e4, moisture_gradient=-3.0)
    profile = ThroughThicknessProfile.from_state(state, lam)
    engine = HygrothermalEngine()
    for a, b in zip(engine.resultants(lam, profile), engine.resultants(lam, state)):
        assert _close(a, b)
    e_p, k_p = solve_strains(lam, N=[2e4, -1e4, 3e3], state=profile)
    e_s, k_s = solve_strains(lam, N=[2e4, -1e4, 3e3], state=state)
    assert _close(e_p, e_s) and _close(k_p, k_s)
    s_p = ply_stress_strain(lam, e_p, k_p, state=profile).stress_global
    s_s = ply_stress_strain(lam, e_s, k_s, state=state).stress_global
    assert _close(s_p, s_s, rel=1e-10)
    for z in (-0.5e-3, 0.1e-3, 0.55e-3):
        assert profile.temperature_at(z, lam) == pytest.approx(state.temperature_at(z), rel=1e-12)
        assert profile.moisture_at(z, lam) == pytest.approx(state.moisture_at(z), rel=1e-12)
    basis = RefinedZigZagModel().enrichment(lam)
    assert _close(generalized_hygrothermal(lam, basis, profile, engine), generalized_hygrothermal(lam, basis, state, engine))
    fp = first_ply_failure(lam, N=[1e5, 0.0, 0.0], state=profile)
    fs = first_ply_failure(lam, N=[1e5, 0.0, 0.0], state=state)
    assert fp.load_factor == pytest.approx(fs.load_factor, rel=1e-10)


def test_piecewise_constant_profile_is_the_sum_of_uniform_plies(lam):
    temps = [-150.0, 20.0, -60.0, 5.0]
    moist = [0.0, 0.01, 0.002, -0.004]
    engine = HygrothermalEngine()
    profile = ThroughThicknessProfile.per_ply(temperature=temps, moisture=moist)
    N, M = engine.resultants(lam, profile)
    N_sum, M_sum = np.zeros(3), np.zeros(3)
    for k, (ply, (zb, zt)) in enumerate(zip(lam.plies, lam.ply_bounds())):
        alpha, beta = engine.global_expansion_coefficients(ply)
        eps = alpha * temps[k] + beta * moist[k]
        N_sum += ply.Q_bar @ eps * (zt - zb)
        M_sum += ply.Q_bar @ eps * 0.5 * (zt**2 - zb**2)
        # and the same ply alone as a profile
        only_k = ThroughThicknessProfile.per_ply(
            temperature=[t if i == k else 0.0 for i, t in enumerate(temps)],
            moisture=[c if i == k else 0.0 for i, c in enumerate(moist)],
        )
        Nk, Mk = engine.resultants(lam, only_k)
        assert _close(Nk, ply.Q_bar @ eps * (zt - zb))
    assert _close(N, N_sum) and _close(M, M_sum)


def test_quadratic_profile_matches_the_closed_form_clpt(lam):
    # dT = a + b zeta + c zeta^2 in every ply: int dz = (t/2)(2a + 2c/3),
    # int z dz = (t/2)(z_m (2a + 2c/3) + (t/2)(2b/3))
    coeffs = [[-80.0, 10.0, 30.0], [5.0, -4.0, -12.0], [-20.0, 0.0, 50.0], [0.0, 7.0, -9.0]]
    engine = HygrothermalEngine()
    N, M = engine.resultants(lam, ThroughThicknessProfile.per_ply(temperature=coeffs))
    N_ref, M_ref = np.zeros(3), np.zeros(3)
    for (a, b, c), ply, (zb, zt) in zip(coeffs, lam.plies, lam.ply_bounds()):
        alpha, _ = engine.global_expansion_coefficients(ply)
        half, zm = 0.5 * (zt - zb), 0.5 * (zt + zb)
        i0 = half * (2 * a + 2 * c / 3)
        i1 = half * (zm * (2 * a + 2 * c / 3) + half * (2 * b / 3))
        N_ref += ply.Q_bar @ alpha * i0
        M_ref += ply.Q_bar @ alpha * i1
    assert _close(N, N_ref) and _close(M, M_ref)


def _simpson_generalized(lam, basis, profile, engine):
    """int E^T Qbar eps dz by Simpson's rule per basis interval: exact for cubics."""
    from laminate_constitutive_model.laminate_kinematics import _segments, strain_operators_at

    out = np.zeros(6 + 4 * basis.n_functions)
    for z0, z1, k in _segments(lam, basis):
        ply = lam.plies[k]
        for z, w in ((z0, 1.0), (0.5 * (z0 + z1), 4.0), (z1, 1.0)):
            side = "above" if w != 1.0 or z == z0 else "below"
            E, _ = strain_operators_at(basis, z, side)
            out += E.T @ ply.Q_bar @ engine.free_strain_in_ply(lam, k, profile, z) * (w * (z1 - z0) / 6.0)
    return out


def test_quadratic_profile_matches_the_closed_form_rzt(lam):
    coeffs = [[-80.0, 10.0, 30.0], [5.0, -4.0, -12.0], [-20.0, 0.0, 50.0], [0.0, 7.0, -9.0]]
    profile = ThroughThicknessProfile.per_ply(temperature=coeffs, moisture=[[0.0, 0.0, 0.01]] * 4)
    engine = HygrothermalEngine()
    basis = RefinedZigZagModel().enrichment(lam)
    f = generalized_hygrothermal(lam, basis, profile, engine)
    assert _close(f, _simpson_generalized(lam, basis, profile, engine), rel=1e-11)
    N, M = engine.resultants(lam, profile)
    assert _close(f[:3], N) and _close(f[3:6], M)


def test_quadrature_order_follows_the_profile_degree(cfrp):
    # degree 6 in zeta: E^T Qbar eps has degree 7 per interval, beyond three-point Gauss
    lam = Laminate.from_angles(cfrp, [0, 90, 45], T_PLY)
    coeffs = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 100.0]
    profile = ThroughThicknessProfile.per_ply(temperature=[coeffs] * 3)
    engine = HygrothermalEngine()
    basis = RefinedZigZagModel().enrichment(lam)
    f = generalized_hygrothermal(lam, basis, profile, engine)
    from laminate_constitutive_model.laminate_kinematics import _segments, strain_operators_at

    pts, wts = np.polynomial.legendre.leggauss(12)
    ref = np.zeros_like(f)
    for z0, z1, k in _segments(lam, basis):
        half, mid = 0.5 * (z1 - z0), 0.5 * (z1 + z0)
        for g, w in zip(pts, wts):
            z = mid + half * g
            E, _ = strain_operators_at(basis, z)
            ref += E.T @ lam.plies[k].Q_bar @ engine.free_strain_in_ply(lam, k, profile, z) * (w * half)
    assert _close(f, ref, rel=1e-11)
    N, M = engine.resultants(lam, profile)
    assert _close(f[:6], np.concatenate([N, M]), rel=1e-11)


def test_eigenstrain_equal_to_alpha_dT_matches_the_temperature_change(lam):
    dT = -150.0
    engine = HygrothermalEngine()
    eig = [engine.properties_of(p).alpha_vector() * dT for p in lam.plies]
    profile = ThroughThicknessProfile.per_ply(eigenstrain=eig)
    state = HygrothermalState(dT)
    for a, b in zip(engine.resultants(lam, profile), engine.resultants(lam, state)):
        assert _close(a, b, rel=1e-11)
    e_p, k_p = solve_strains(lam, state=profile)
    e_s, k_s = solve_strains(lam, state=state)
    s_p = ply_stress_strain(lam, e_p, k_p, state=profile).stress_material
    s_s = ply_stress_strain(lam, e_s, k_s, state=state).stress_material
    assert _close(s_p, s_s, rel=1e-9)
    assert profile.eigenstrain_at(0.0, lam) == pytest.approx(eig[2])


def test_first_ply_failure_holds_the_eigenstrain_unscaled(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 90, 90, 0], 0.25e-3)
    engine = HygrothermalEngine()
    cure = ThroughThicknessProfile.per_ply(eigenstrain=[[0.0, -0.002, -0.002, 0.0, 0.0, 0.0]] * 4)
    N = [80e3, 0.0, 0.0]
    fpf = first_ply_failure(lam, N=N, state=cure, criterion="max_stress")
    e_m, k_m = solve_strains(lam, N=N)
    e_f, k_f = solve_strains(lam, state=cure, engine=engine)
    s_m = ply_stress_strain(lam, e_m, k_m).stress_material
    s_f = ply_stress_strain(lam, e_f, k_f, state=cure).stress_material
    i = int(np.argmin(fpf.load_factors))
    assert np.allclose(fpf.stress_material, fpf.load_factor * s_m[i] + s_f[i])
    assert fpf.result.index == pytest.approx(1.0, rel=1e-9)


def test_profile_algebra_and_checks(cfrp):
    a = ThroughThicknessProfile.per_ply(temperature=[[1.0, 2.0], 3.0])
    b = ThroughThicknessProfile.per_ply(temperature=[0.5, [0.0, 0.0, 4.0]], eigenstrain=[np.ones(6), np.zeros(6)])
    s = a + b
    assert s.plies[0].temperature == (1.5, 2.0) and s.plies[1].temperature == (3.0, 0.0, 4.0)
    assert s.plies[0].eigenstrain == ((1.0,) * 6,)
    assert a.scaled(2.0).plies[0].temperature == (2.0, 4.0)
    assert s.degree == 2 and not s.is_null
    assert ThroughThicknessProfile.per_ply(n_plies=3).is_null
    lam3 = Laminate.from_angles(cfrp, [0, 90, 0], 1e-3)
    with pytest.raises(ValueError, match="2 plies"):
        HygrothermalEngine().resultants(lam3, a)
    with pytest.raises(ValueError, match="needs the laminate"):
        a.temperature_at(0.0)
    with pytest.raises(ValueError):
        ThroughThicknessProfile.per_ply(temperature=[1.0], moisture=[1.0, 2.0])
    with pytest.raises(ValueError):
        PlyProfile(eigenstrain=[1.0, 2.0])
    with pytest.raises(ValueError):
        PlyProfile(temperature=[np.nan])


def test_profile_does_not_depend_on_ply_thickness(cfrp):
    # the same profile on a thicker stack: zeta stretches with the ply
    profile = ThroughThicknessProfile.per_ply(temperature=[[0.0, 10.0], [5.0, 0.0, 2.0]])
    thin = Laminate.from_angles(cfrp, [0, 90], 0.2e-3)
    thick = Laminate.from_angles(cfrp, [0, 90], 0.5e-3)
    for lam in (thin, thick):
        (zb0, zt0), (zb1, zt1) = lam.ply_bounds()
        # zeta = 1/2 in ply 0 and zeta = 1 (the top face) in ply 1
        assert profile.temperature_at(0.25 * zb0 + 0.75 * zt0 - lam.offset, lam) == pytest.approx(5.0)
        assert profile.temperature_at(zt1 - lam.offset, lam) == pytest.approx(7.0)
