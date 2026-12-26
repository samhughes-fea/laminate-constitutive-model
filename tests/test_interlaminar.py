"""Interlaminar stresses from 3D equilibrium (R8 Section 3.7)."""

import numpy as np
import pytest

from laminate_constitutive_model import (
    CLPTModel,
    DelaminationOnsetCriterion,
    ElasticProperties3D,
    FSDTModel,
    Laminate,
    LayerwiseModel,
    MaterialCard,
    NavierPlate,
    PaganoPlate,
    RefinedZigZagModel,
    create_default_library,
    integrate_abd,
    interlaminar_stress,
    interlaminar_stress_from_resultants,
    ply_stress_strain,
    rotate_stiffness_3d,
)
from laminate_constitutive_model.laminate_elasticity_3d import _expm
from laminate_constitutive_model.laminate_kinematics import strain_operators_at

E2 = 1e9
PAGANO_CARD = MaterialCard(
    name="Pagano",
    elastic=ElasticProperties3D(E1=25 * E2, E2=E2, E3=E2, v12=0.25, v23=0.25, v13=0.25,
                                G12=0.5 * E2, G23=0.2 * E2, G13=0.5 * E2),
    strength=None,
)
ANGLES = [30, -45, 60, 0]
MODELS = [CLPTModel(), FSDTModel(), RefinedZigZagModel(), LayerwiseModel(), LayerwiseModel(sublayers=4)]


# --- closed forms and statics -----------------------------------------------------------


def test_homogeneous_ply_gives_the_closed_forms(cfrp):
    # a strip under sigma_z = q on top: M_x,xx = -q, and at one point M_x,x = Q
    h, Q, q = 2e-3, 3.0e3, 1.0e4
    lam = Laminate.from_angles(cfrp, [0], h, offset=0.7e-3)
    out = interlaminar_stress_from_resultants(
        lam, [0, 0, 0, Q, 0, 0], np.zeros(6), d2R_dx2=[0, 0, 0, -q, 0, 0], d2R_dxdy=np.zeros(6),
        d2R_dy2=np.zeros(6), points_per_ply=11)
    s = 2.0 * (out.z - lam.offset) / h
    assert out.shear_global[:, 1] == pytest.approx(1.5 * Q / h * (1 - s**2), abs=1e-9 * Q / h)
    assert out.shear_global[:, 0] == pytest.approx(0.0, abs=1e-9 * Q / h)
    assert out.sigma_z == pytest.approx(q * (0.5 + 0.75 * s - 0.25 * s**3), abs=1e-9 * q)


def test_shear_stress_integrates_to_the_shear_forces(cfrp):
    # moment equilibrium: Q_x = M_x,x + M_xy,y and Q_y = M_xy,x + M_y,y, for any gradients
    # with N_x,x + N_xy,y = N_xy,x + N_y,y = 0
    lam = Laminate.from_angles(cfrp, ANGLES, 0.25e-3, offset=0.4e-3)
    dRx = np.array([2e4, -1e4, 3e4, 700.0, -300.0, 150.0])
    dRy = np.array([5e4, -3e4, -2e4, 90.0, 400.0, -250.0])
    out = interlaminar_stress_from_resultants(lam, dRx, dRy)
    simpson = np.tile([1.0, 4.0, 1.0], lam.n_plies) * 0.25e-3 / 6.0  # exact: tau is quadratic in a ply
    forces = simpson @ out.shear_global
    assert forces == pytest.approx([dRx[5] + dRy[4], dRx[3] + dRy[5]], rel=1e-10)
    peak = np.abs(out.shear_global).max()
    assert out.integrated_top[1:] == pytest.approx(0.0, abs=1e-10 * peak)
    assert out.shear_global[0] == pytest.approx(0.0) and out.sigma_z is None and np.isnan(out.integrated_top[0])


def test_membrane_imbalance_and_load_appear_on_the_top_face(cfrp):
    # tau(top) = -(N_x,x + N_xy,y) and sigma_z(top) = -(M_x,xx + 2 M_xy,xy + M_y,yy) when N,.. = 0
    lam = Laminate.from_angles(cfrp, ANGLES, 0.25e-3, offset=-0.2e-3)
    out = interlaminar_stress_from_resultants(lam, [2e4, 0, 3e4, 0, 0, 0], [0, -1e4, 5e3, 0, 0, 0])
    assert out.integrated_top[1:] == pytest.approx([-(3e4 - 1e4), -(2e4 + 5e3)], rel=1e-9)
    out = interlaminar_stress_from_resultants(
        lam, np.zeros(6), np.zeros(6), d2R_dx2=[0, 0, 0, -2e3, 7, 9], d2R_dxdy=[0, 0, 0, 5, 5, 400.0],
        d2R_dy2=[0, 0, 0, 3, -5e3, 1])
    assert out.sigma_z[-1] == pytest.approx(2e3 - 800.0 + 5e3, rel=1e-9)


@pytest.mark.parametrize("model", [None, RefinedZigZagModel(), LayerwiseModel(sublayers=2)], ids=repr)
def test_recovered_field_satisfies_3d_equilibrium(cfrp, model):
    # tau,z and sigma_z,zz by central differences inside each layer, against the stress gradients
    lam = Laminate.from_angles(cfrp, ANGLES, 0.25e-3, offset=0.3e-3)
    section = None if model is None else model.generalized_section(lam)
    m = 0 if section is None else section.n_functions
    rng = np.random.default_rng(38)
    ex, ey, exx, exy, eyy = rng.normal(size=(5, 6 + 4 * m)) * np.r_[1e-3 * np.ones(3), np.ones(3), np.ones(4 * m)]
    out = interlaminar_stress(lam, ex, ey, d2e_dx2=exx, d2e_dxdy=exy, d2e_dy2=eyy, section=section, points_per_ply=9)

    basis = None if section is None else section.basis

    def stress(e, rows):
        return np.array([lam.plies[out.ply_index[i]].Q_bar @ strain_operators_at(basis, out.z[i])[0] @ e for i in rows])

    # points 1, 3, 5 and 7 of the 9 in each ply have both neighbours in their own sub-layer, where
    # tau is quadratic and sigma_z cubic: the central differences below are exact
    inner = np.array([9 * k + j for k in range(4) for j in (1, 3, 5, 7)])
    dz = 0.25e-3 / 8
    dtau = (out.shear_global[inner + 1] - out.shear_global[inner - 1]) / (2 * dz)
    sx, sy = stress(ex, inner), stress(ey, inner)
    expected = -np.stack([sx[:, 2] + sy[:, 1], sx[:, 0] + sy[:, 2]], axis=1)
    assert dtau == pytest.approx(expected, abs=1e-8 * np.abs(expected).max())
    # sigma_z,zz = sigma_x,xx + 2 tau_xy,xy + sigma_y,yy
    d2s = (out.sigma_z[inner + 1] - 2 * out.sigma_z[inner] + out.sigma_z[inner - 1]) / dz**2
    g = stress(exx, inner)[:, 0] + 2 * stress(exy, inner)[:, 2] + stress(eyy, inner)[:, 1]
    assert d2s == pytest.approx(g, abs=1e-6 * np.abs(g).max())
    # continuity at the interfaces
    top, bottom = np.arange(8, 35, 9), np.arange(9, 36, 9)
    assert out.shear_global[top] == pytest.approx(out.shear_global[bottom], rel=1e-12)
    assert out.sigma_z[top] == pytest.approx(out.sigma_z[bottom], rel=1e-12)


# --- Pagano's plate -------------------------------------------------------------------


def _plate_recovery(plate, points_per_ply=3):
    """Recovery from the plate's strain gradients: amplitudes of tau_yz, tau_xz and sigma_z.

    e has entries ~ sin sin and ~ cos cos. tau_xz ~ cos sin, tau_yz ~ sin cos and
    sigma_z ~ sin sin peak at three points; for a cross-ply laminate the parts of the
    gradients that each needs do not mix, so one call gives all three.
    """
    p, q = plate.p, plate.q
    e = plate._Be @ plate.amplitudes
    ss = np.array([1, 1, 0, 1, 1, 0] + [1, 0, 0, 1] * plate.n_functions, dtype=float)
    cc = 1.0 - ss
    return interlaminar_stress(
        plate.laminate, p * (ss - cc) * e, q * (ss - cc) * e, d2e_dx2=-p * p * ss * e, d2e_dxdy=p * q * cc * e,
        d2e_dy2=-q * q * ss * e, section=plate.section, points_per_ply=points_per_ply)


@pytest.mark.parametrize("model", MODELS, ids=repr)
def test_plate_recovery_reaches_the_load_and_matches_navier(model):
    lam = Laminate.from_angles(PAGANO_CARD, [0, 90, 0], 1.0)
    plate = NavierPlate(model, lam, 12.0, 20.0, q0=5.0)
    out = _plate_recovery(plate)
    reference = np.array([plate.equilibrium_shear_stress(z)[::-1] for z in out.z])
    assert out.shear_global == pytest.approx(reference, abs=1e-9 * np.abs(reference).max())
    assert out.integrated_top == pytest.approx([5.0, 0.0, 0.0], abs=1e-8)


def _pagano_errors(model, angles, S):
    """Largest error of tau_yz, tau_xz and sigma_z, each relative to its exact peak."""
    lam = Laminate.from_angles(PAGANO_CARD, angles, 1.0 / len(angles))
    out = _plate_recovery(NavierPlate(model, lam, S, S), 11)
    exact = PaganoPlate(lam, S, S).profile(11)
    pairs = ((out.shear_global[:, 0], exact.tau_yz), (out.shear_global[:, 1], exact.tau_xz), (out.sigma_z, exact.sigma_z))
    return [np.abs(a - b).max() / np.abs(b).max() for a, b in pairs]


@pytest.mark.parametrize(
    "model, S, shear, normal",
    [
        (FSDTModel(), 4.0, 0.30, 0.05),
        (FSDTModel(), 10.0, 0.10, 0.01),
        (FSDTModel(), 100.0, 0.0025, 0.00015),
        (RefinedZigZagModel(), 4.0, 0.06, 0.01),
        (LayerwiseModel(sublayers=4), 4.0, 0.055, 0.01),
        (LayerwiseModel(sublayers=4), 10.0, 0.02, 0.001),
    ],
    ids=repr,
)
@pytest.mark.parametrize("angles", [[0, 90, 90, 0], [0, 90, 0]], ids=str)
def test_plate_recovery_against_pagano(model, S, shear, normal, angles):
    tau_yz, tau_xz, sigma_z = _pagano_errors(model, angles, S)
    assert max(tau_yz, tau_xz) < shear and sigma_z < normal


def test_shear_forces_alone_are_an_approximation():
    # (R8.11) with the exact shear forces: the cylindrical-bending assumption leaves an error in the
    # weak direction that does not fall with a / h
    errors = []
    for S in (10.0, 100.0):
        lam = Laminate.from_angles(PAGANO_CARD, [0, 90, 0], 1.0 / 3.0)
        exact = PaganoPlate(lam, S, S).profile(11)
        weights = np.tile([1, 4, 2, 4, 2, 4, 2, 4, 2, 4, 1], 3) / 90.0  # Simpson's rule in each ply
        Qy, Qx = weights @ exact.tau_yz, weights @ exact.tau_xz
        out = interlaminar_stress_from_resultants(lam, [0, 0, 0, Qx, 0, 0], [0, 0, 0, 0, Qy, 0], points_per_ply=11)
        assert out.integrated_top[1:] == pytest.approx(0.0, abs=1e-9 * Qx)
        assert weights @ out.shear_global == pytest.approx([Qy, Qx], rel=1e-6)
        errors.append([np.abs(out.shear_global[:, 0] - exact.tau_yz).max() / np.abs(exact.tau_yz).max(),
                       np.abs(out.shear_global[:, 1] - exact.tau_xz).max() / np.abs(exact.tau_xz).max()])
    (yz_10, _), (yz_100, xz_100) = errors
    assert 0.15 < yz_10 < 0.25 and 0.15 < yz_100 < 0.25
    assert xz_100 < 0.01


# --- angle plies in cylindrical bending -------------------------------------------------


def _exact_strip(lam, length, points):
    """Exact 3D stresses [sigma_z, tau_yz, tau_xz] of a strip of angle plies under sin(p x).

    Generalised plane strain, u = U cos, v = V cos, w = W sin: the state-space method of
    R10 with the C16, C26, C36 and C45 terms kept.
    """
    p = np.pi / length
    systems = []
    for ply in lam.plies:
        C = rotate_stiffness_3d(ply.material.elastic.stiffness_matrix(), ply.angle)
        shear = np.linalg.inv(C[np.ix_([4, 3], [4, 3])])  # [xz, yz]
        A = np.zeros((6, 6))  # X = [U, V, W, Txz, Tyz, Z]
        A[0, 3:5], A[1, 3:5] = shear[0], shear[1]
        A[0, 2] = -p
        A[2, 0], A[2, 1], A[2, 5] = p * C[0, 2] / C[2, 2], p * C[2, 5] / C[2, 2], 1.0 / C[2, 2]
        for row, i in ((3, 0), (4, 5)):  # T' = -p (sigma_x or tau_xy)
            A[row, 0], A[row, 1] = p * p * C[i, 0], p * p * C[i, 5]
            A[row] -= p * C[i, 2] * A[2]
        A[5, 3] = p
        systems.append(A)
    P = np.eye(6)
    for A, ply in zip(systems, lam.plies):
        P = _expm(A * ply.thickness) @ P
    X = np.concatenate([np.linalg.solve(P[3:, :3], [0.0, 0.0, 1.0]), np.zeros(3)])
    rows = []
    for A, ply in zip(systems, lam.plies):
        rows += [(_expm(A * t) @ X)[[5, 4, 3]] for t in np.linspace(0.0, ply.thickness, points)]
        X = _expm(A * ply.thickness) @ X
    return np.array(rows)


def _strip_recovery(lam, length, points):
    """CLPT strip under the same load: N_x = N_xy = 0 and M_x = sin(p x) / p^2, eps_y = kappa_y = kappa_xy = 0."""
    p = np.pi / length
    free = [0, 2, 3]
    e = np.zeros(6)
    e[free] = np.linalg.solve(integrate_abd(lam)[np.ix_(free, free)], [0.0, 0.0, 1.0 / p**2])
    zero = np.zeros(6)
    return interlaminar_stress(lam, p * e, zero, d2e_dx2=-p * p * e, d2e_dxdy=zero, d2e_dy2=zero, points_per_ply=points)


@pytest.mark.parametrize("S, shear, normal", [(10.0, 0.07, 0.01), (50.0, 0.003, 0.0005)])
def test_angle_ply_strip_against_exact_3d_solution(S, shear, normal):
    lam = Laminate.from_angles(PAGANO_CARD, ANGLES, 0.25)
    out, exact = _strip_recovery(lam, S, 9), _exact_strip(lam, S, 9)
    assert exact[-1] == pytest.approx([1.0, 0.0, 0.0], abs=1e-6)
    error = [np.abs(a - b).max() / np.abs(exact[:, c]).max()
             for c, a, b in ((0, out.sigma_z, exact[:, 0]), (1, out.shear_global[:, 0], exact[:, 1]),
                             (2, out.shear_global[:, 1], exact[:, 2]))]
    assert error[0] < normal and max(error[1:]) < shear


# --- faces, material axes and refused input -----------------------------------------------


def test_top_face_correction_meets_both_faces(cfrp):
    lam = Laminate.from_angles(cfrp, ANGLES, 0.25e-3)
    zero = np.zeros(6)
    second = dict(d2R_dx2=[0, 0, 0, -1e4, 0, 0], d2R_dxdy=zero, d2R_dy2=zero)
    dRx = [5e3, 0, -2e3, 800.0, 0, 0]  # not in membrane equilibrium
    bottom, top = [-2e3, 100.0, 50.0], [3e3, 20.0, -40.0]
    raw = interlaminar_stress_from_resultants(lam, dRx, zero, bottom=bottom, **second)
    out = interlaminar_stress_from_resultants(lam, dRx, zero, bottom=bottom, top=top, **second)
    assert np.r_[raw.sigma_z[-1], raw.shear_global[-1]] == pytest.approx(raw.integrated_top)
    assert out.integrated_top == pytest.approx(raw.integrated_top)
    assert np.r_[out.sigma_z[0], out.shear_global[0]] == pytest.approx(bottom)
    assert np.r_[out.sigma_z[-1], out.shear_global[-1]] == pytest.approx(top, abs=1e-6)
    share = (out.z - out.z[0]) / lam.thickness
    assert out.sigma_z - raw.sigma_z == pytest.approx(share * (3e3 - raw.integrated_top[0]), abs=1e-6)


def test_rows_line_up_with_ply_stress_strain_and_feed_the_delamination_criterion():
    card = create_default_library().get("T300/5208")
    lam = Laminate.from_angles(card, [45, 0, 0, 45], 0.25e-3)
    zero = np.zeros(6)
    out = interlaminar_stress_from_resultants(
        lam, [0, 0, 0, 2e4, 0, 0], zero, d2R_dx2=[0, 0, 0, -1e6, 0, 0], d2R_dxdy=zero, d2R_dy2=zero)
    plies = ply_stress_strain(lam, np.zeros(3), [0.1, 0, 0])
    assert out.ply_index.tolist() == plies.ply_index.tolist() and out.z == pytest.approx(plies.z)
    full = out.with_in_plane(plies.stress_material)
    assert full[:, [0, 1, 5]] == pytest.approx(plies.stress_material)
    row = 5  # top of ply 1 (0 degrees), the mid-plane: t23 = tau_yz, t13 = tau_xz
    assert full[row, 2:5] == pytest.approx([out.sigma_z[row], *out.shear_global[row]])
    c = np.sqrt(0.5)  # 45 degree ply
    yz, xz = out.shear_global[1]
    assert out.shear_material[1] == pytest.approx([c * (yz - xz), c * (yz + xz)])
    st = card.strength
    expected = (full[row, 2] / st.Zt) ** 2 + (full[row, 3] / st.S23) ** 2 + (full[row, 4] / st.S13) ** 2
    assert DelaminationOnsetCriterion().evaluate(full[row], st).index == pytest.approx(expected)


def test_inconsistent_input_is_refused(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 90], 0.25e-3)
    zero = np.zeros(6)
    with pytest.raises(ValueError, match="de_dx must have shape"):
        interlaminar_stress(lam, np.zeros(3), zero)
    with pytest.raises(ValueError, match="de_dy must be finite"):
        interlaminar_stress(lam, zero, zero * np.nan)
    with pytest.raises(ValueError, match="all three second gradients: d2e_dx2"):
        interlaminar_stress(lam, zero, zero, d2e_dx2=zero)
    with pytest.raises(ValueError, match="all three second gradients: d2R_dx2"):
        interlaminar_stress_from_resultants(lam, zero, zero, d2R_dxdy=zero)
    with pytest.raises(ValueError, match="points_per_ply"):
        interlaminar_stress(lam, zero, zero, points_per_ply=1)
    with pytest.raises(ValueError, match=r"de_dx must have shape \(10,\)"):
        interlaminar_stress(lam, zero, zero, section=RefinedZigZagModel())
    other = RefinedZigZagModel().generalized_section(Laminate.from_angles(cfrp, [0, 90, 0], 0.25e-3))
    with pytest.raises(ValueError, match="other ply interfaces"):
        interlaminar_stress(lam, np.zeros(10), np.zeros(10), section=other)
    out = interlaminar_stress(lam, zero, zero)
    with pytest.raises(ValueError, match="sigma_z was not recovered"):
        out.with_in_plane(np.zeros((6, 3)))
    out = interlaminar_stress(lam, zero, zero, d2e_dx2=zero, d2e_dxdy=zero, d2e_dy2=zero)
    with pytest.raises(ValueError, match="stress_material must have shape"):
        out.with_in_plane(np.zeros((4, 3)))
