"""General 3D rotations (ply axes in any frame) and 3D constants from ply constants."""

import numpy as np
import pytest

from laminate_constitutive_model import (
    ElasticProperties3D,
    bond_matrix_3d,
    ply_axes_3d,
    rotate_stiffness_3d,
    rotate_stiffness_to_axes,
    strain_rotation_3d,
    stress_rotation_3d,
)

X, Y, Z = np.eye(3)
C = ElasticProperties3D(140e9, 10e9, 9e9, 0.3, 0.45, 0.28, 5e9, 3.5e9, 4.5e9).stiffness_matrix()


def _wall(alpha_deg):
    a = np.radians(alpha_deg)
    return np.array([0.0, np.cos(a), np.sin(a)])


@pytest.mark.parametrize("theta", [0.0, 15.0, 45.0, -60.0, 90.0, 137.0])
def test_about_the_thickness_axis_matches_rotate_stiffness_3d(theta):
    R = ply_axes_3d(theta, X, Y)
    T = bond_matrix_3d(R)
    assert np.allclose(T, np.linalg.inv(stress_rotation_3d(theta)), atol=1e-14)
    assert np.allclose(np.linalg.inv(T).T, np.linalg.inv(strain_rotation_3d(theta)), atol=1e-14)
    assert np.allclose(rotate_stiffness_to_axes(C, R), rotate_stiffness_3d(C, theta), rtol=1e-13, atol=1e-3)


@pytest.mark.parametrize("theta, alpha", [(0.0, 0.0), (30.0, 73.0), (-45.0, 200.0), (90.0, -35.0)])
def test_ply_axes_are_a_proper_rotation_in_the_given_plane(theta, alpha):
    s = _wall(alpha)
    R = ply_axes_3d(theta, X, s)
    assert np.allclose(R.T @ R, np.eye(3), atol=1e-15)
    assert np.isclose(np.linalg.det(R), 1.0)
    t = np.radians(theta)
    assert np.allclose(R[:, 0], np.cos(t) * X + np.sin(t) * s)
    assert np.allclose(R[:, 2], np.cross(X, s))


@pytest.mark.parametrize("theta, alpha", [(30.0, 73.0), (-45.0, 200.0)])
def test_rotation_composes_as_ply_angle_then_wall(theta, alpha):
    """Turning by the ply angle about the normal, then into the wall, is one rotation."""
    wall = ply_axes_3d(0.0, X, _wall(alpha))
    two_step = rotate_stiffness_to_axes(rotate_stiffness_3d(C, theta), wall)
    one_step = rotate_stiffness_to_axes(C, ply_axes_3d(theta, X, _wall(alpha)))
    assert np.allclose(one_step, two_step, rtol=1e-13, atol=1e-3)


def test_rotation_keeps_strain_energy_and_inverse_is_transpose_rotation():
    R = ply_axes_3d(35.0, X, _wall(120.0))
    T = bond_matrix_3d(R)
    assert np.allclose(np.linalg.inv(T), bond_matrix_3d(R.T), atol=1e-14)
    eps_mat = np.array([1e-3, -2e-4, 3e-4, 5e-4, -1e-4, 2e-4])
    eps_target = np.linalg.inv(T).T @ eps_mat
    Ct = rotate_stiffness_to_axes(C, R)
    assert np.isclose(eps_target @ Ct @ eps_target, eps_mat @ C @ eps_mat, rtol=1e-13)
    assert np.allclose(Ct, Ct.T)


def test_ply_axes_refuses_non_orthonormal_directions():
    with pytest.raises(ValueError):
        ply_axes_3d(0.0, X, [1.0, 1.0, 0.0])
    with pytest.raises(ValueError):
        bond_matrix_3d(np.eye(2))


def test_from_ply_constants_matches_transversely_isotropic_when_g13_is_g12():
    E1, E2, v12, G12, v23 = 181e9, 10.3e9, 0.28, 7.17e9, 0.40
    ref = ElasticProperties3D.transversely_isotropic(E1, E2, v12, G12, v23)
    got = ElasticProperties3D.from_ply_constants(E1, E2, v12, G12, G12, ref.G23)
    assert got.as_dict() == pytest.approx(ref.as_dict(), rel=1e-14)


def test_from_ply_constants_keeps_the_given_shear_moduli_and_falls_back():
    e = ElasticProperties3D.from_ply_constants(40e9, 10e9, 0.3, 4e9, 3.5e9, 3e9)
    assert (e.E3, e.v13, e.G13, e.G23) == (10e9, 0.3, 3.5e9, 3e9)
    assert e.v23 == pytest.approx(10e9 / 6e9 - 1.0)
    # G23 above E2 / 2: the transversely isotropic v23 is negative but admissible
    e = ElasticProperties3D.from_ply_constants(40e9, 10e9, 0.3, 4e9, 3.5e9, 6e9)
    assert e.v23 == pytest.approx(10e9 / 12e9 - 1.0)
    # a soft G23 gives v23 = E2 / (2 G23) - 1 = 4, not admissible: v23 = 0 instead
    e = ElasticProperties3D.from_ply_constants(40e9, 10e9, 0.3, 4e9, 3.5e9, 1e9)
    assert e.v23 == 0.0 and e.v13 == 0.3
    # a large v12 with E2 close to E1: v13 = 0 as well
    e = ElasticProperties3D.from_ply_constants(10e9, 9e9, 0.9, 2e9, 2e9, 1e9)
    assert e.v23 == 0.0 and e.v13 == 0.0
    # defaults: G13 = G23 = G12
    e = ElasticProperties3D.from_ply_constants(40e9, 10e9, 0.3, 4e9)
    assert e.G13 == e.G23 == 4e9


def test_from_ply_constants_plane_stress_q_is_that_of_the_ply_constants():
    E1, E2, v12, G12 = 40e9, 10e9, 0.3, 4e9
    for G23 in (3e9, 1e9):
        Q = ElasticProperties3D.from_ply_constants(E1, E2, v12, G12, 3.5e9, G23).reduced_stiffness()
        d = 1.0 - v12 * v12 * E2 / E1
        assert np.allclose(Q, [[E1 / d, v12 * E2 / d, 0], [v12 * E2 / d, E2 / d, 0], [0, 0, G12]])


def test_from_ply_constants_refuses_inadmissible_in_plane_constants():
    with pytest.raises(ValueError):
        ElasticProperties3D.from_ply_constants(10e9, 10e9, 1.5, 4e9)


def test_ply_constants_near_the_fallback_give_a_large_3d_stiffness():
    """C33 grows as v23 nears 1 - 2 v12^2 E2 / E1 and drops at the fallback; Q and Q_s do not move (D6 MT-006)."""
    E1, E2, v12 = 40e9, 10e9, 0.3
    limit = 1.0 - 2.0 * v12**2 * E2 / E1
    near, past = (
        ElasticProperties3D.from_ply_constants(E1, E2, v12, 4e9, 3.5e9, E2 / (2.0 * (1.0 + v23)))
        for v23 in (limit - 0.005, limit + 0.005)
    )
    assert near.v23 == pytest.approx(limit - 0.005) and past.v23 == 0.0
    assert near.stiffness_matrix()[2, 2] > 100.0 * E2 > 90.0 * past.stiffness_matrix()[2, 2]
    assert np.array_equal(near.reduced_stiffness(), past.reduced_stiffness())
