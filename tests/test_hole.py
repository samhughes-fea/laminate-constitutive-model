"""Stresses round a circular hole (R16)."""

import numpy as np
import pytest

from laminate_constitutive_model import (
    CircularHole,
    ElasticProperties3D,
    FreeEdge,
    HygrothermalProperties,
    HygrothermalState,
    Laminate,
    MaterialCard,
    StrengthProperties3D,
    integrate_abd,
    solve_strains,
)

H = 1e-3
R = 20e-3
ELASTIC = ElasticProperties3D(E1=138e9, E2=14.5e9, E3=14.5e9, v12=0.21, v13=0.21, v23=0.21,
                              G12=5.86e9, G13=5.86e9, G23=5.86e9)
CARD = MaterialCard("graphite/epoxy", ELASTIC, StrengthProperties3D(Xt=1500e6, Xc=1500e6, Yt=40e6, Yc=246e6, S12=68e6),
                    hygrothermal=HygrothermalProperties(alpha1=-0.4e-6, alpha2=26e-6))
UNBALANCED = [30, -10, 50, 50, -10, 30]
ANGLES = range(0, 91, 15)
# Raju and Crews (1982), Figs 12 and 13, 0.002 plies from the hole, over the gross stress
STRAIGHT = {
    (0, 90): ([-0.02, 0.02, -0.035, -0.16, -0.22, -0.065, 0.21], [0.0, 0.24, -0.16, -0.58, -1.14, -1.82, 0.0]),
    (90, 0): ([-0.045, 0.005, -0.03, -0.16, -0.245, -0.14, 0.095], [0.0, -0.24, 0.16, 0.57, 1.14, 1.82, 0.0]),
}
SOLID = {
    (0, 90): ([-0.02, 0.02, -0.015, -0.135, -0.19, -0.08, 0.065], [0.0, 0.25, -0.12, -0.57, -1.13, -1.62, 0.0]),
    (90, 0): ([-0.02, 0.0, -0.05, -0.18, -0.26, -0.12, 0.105], [0.0, -0.25, 0.12, 0.57, 1.13, 1.62, 0.0]),
}


def _hole(angles, m=4, radius=R):
    return CircularHole(Laminate.from_angles(CARD, angles, H), radius, elements_per_ply=m)


@pytest.fixture(scope="module")
def published():
    """[sigma_z, tau_z-theta] at the upper interface over the gross stress, by angle, for both laminates."""
    out = {}
    for a, b in STRAIGHT:
        hole = _hole([a, b, b, a], m=16)
        s = np.array([hole.edge_field(t, [4.0 * H, 0.0, 0.0]).interface_stress(0.002 * H).traction[2] for t in ANGLES])
        out[a, b] = s[:, 0], -s[:, 2]  # t runs clockwise, against theta
    return out


def test_published_stress_concentration():
    assert _hole([0, 90, 90, 0]).resultants(0.0, 90.0, [1.0, 0.0, 0.0])[0] == pytest.approx(4.87, abs=0.005)


@pytest.mark.parametrize("r", [1.0, 1.5, 4.0])
def test_quasi_isotropic_plate_is_kirsch(r):
    hole, q = _hole([0, 45, -45, 90, 90, -45, 45, 0]), r**-2
    for angle in (0.0, 35.0, 90.0, 200.0):
        t = np.radians(angle)
        c, s = np.cos(t), np.sin(t)
        turn = np.array([[c, -s], [s, c]])
        radial = 0.5 * (1 - q) + 0.5 * (1 - 4 * q + 3 * q * q) * np.cos(2 * t)
        hoop = 0.5 * (1 + q) - 0.5 * (1 + 3 * q * q) * np.cos(2 * t)
        shear = -0.5 * (1 + 2 * q - 3 * q * q) * np.sin(2 * t)
        want = turn @ np.array([[radial, shear], [shear, hoop]]) @ turn.T
        got = hole.resultants((r - 1.0) * R, angle, [1.0, 0.0, 0.0])
        np.testing.assert_allclose(got, [want[0, 0], want[1, 1], want[0, 1]], atol=1e-6)


def test_plate_solution_is_exact():
    """Free edge, far load, equilibrium and compatibility, in a laminate with every membrane coupling."""
    hole, far = _hole(UNBALANCED), np.array([1.0, -0.4, 0.7])
    a = np.linalg.inv(integrate_abd(hole.laminate)[:3, :3])
    a /= np.abs(a).max()
    np.testing.assert_allclose(hole.resultants(1e4 * R, 20.0, far), far, atol=1e-6)

    def at(x, y):
        return hole.resultants(np.hypot(x, y) - R, np.degrees(np.arctan2(y, x)), far)

    d = 1e-3 * R
    for angle in (0.0, 40.0, 100.0, 215.0, 330.0):
        c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
        Nx, Ny, Nxy = hole.resultants(0.0, angle, far)
        np.testing.assert_allclose([Nx * c + Nxy * s, Nxy * c + Ny * s], 0.0, atol=1e-12)
        x, y = 1.4 * R * c, 1.4 * R * s
        dx, dy = (at(x + d, y) - at(x - d, y)) / (2 * d), (at(x, y + d) - at(x, y - d)) / (2 * d)
        np.testing.assert_allclose([dx[0] + dy[2], dx[2] + dy[1]], 0.0, atol=1e-4 / R)
        # ex,yy + ey,xx = gxy,xy
        yy = a @ (at(x, y + d) - 2 * at(x, y) + at(x, y - d)) / d**2
        xx = a @ (at(x + d, y) - 2 * at(x, y) + at(x - d, y)) / d**2
        xy = a @ (at(x + d, y + d) - at(x + d, y - d) - at(x - d, y + d) + at(x - d, y - d)) / (4 * d * d)
        assert abs(yy[0] + xx[1] - xy[2]) < 1e-3 * max(abs(yy[0]), abs(xx[1]), abs(xy[2]))


@pytest.mark.parametrize("layup", list(STRAIGHT))
def test_published_straight_edge_estimates(published, layup):
    np.testing.assert_allclose(published[layup][0], STRAIGHT[layup][0], atol=0.01)
    np.testing.assert_allclose(published[layup][1], STRAIGHT[layup][1], atol=0.02)


@pytest.mark.parametrize("layup", list(SOLID))
def test_published_three_dimensional_shear(published, layup):
    np.testing.assert_allclose(published[layup][1], SOLID[layup][1], atol=0.13 * 1.62)


@pytest.mark.parametrize("layup", list(SOLID))
def test_published_three_dimensional_peel(published, layup):
    """At 90 degrees the straight edge fails, as R16 Section 6 says."""
    np.testing.assert_allclose(published[layup][0][:-1], SOLID[layup][0][:-1], atol=0.04)


def test_free_expansion_adds_no_load():
    hole, state = _hole(UNBALANCED), HygrothermalState(delta_temperature=-100.0)
    want = solve_strains(hole.laminate, state=state)[0]
    np.testing.assert_allclose(hole.edge_strain(35.0, [0.0, 0.0, 0.0], state=state), want, rtol=1e-9)
    field = hole.edge_field(35.0, [0.0, 0.0, 0.0], state=state)
    straight = FreeEdge(hole.laminate, hole.edge_angle(35.0)).solve(want, state=state)
    np.testing.assert_allclose(field.interface_stress(H).traction, straight.interface_stress(H).traction, rtol=1e-6, atol=1.0)


def test_edge_carries_only_hoop_load():
    field = _hole(UNBALANCED).edge_field(70.0, [1e5, 2e4, -3e4])
    np.testing.assert_allclose(field.edge_resultants, 0.0, atol=1e-6)


def test_opposite_positions_agree():
    hole, N = _hole(UNBALANCED), [1e5, 2e4, -3e4]
    for angle in (20.0, 130.0):
        a, b = (hole.edge_field(t, N).interface_stress(0.5 * H).traction for t in (angle, angle + 180.0))
        np.testing.assert_allclose(a, b, rtol=1e-6, atol=1.0)
        own = FreeEdge(hole.laminate, hole.edge_angle(angle)).solve(hole.edge_strain(angle, N))
        np.testing.assert_allclose(a, own.interface_stress(0.5 * H).traction, rtol=1e-6, atol=1.0)


def test_delamination_scans_the_hole():
    hole, N = _hole([0, 90, 90, 0]), [1e6, 0.0, 0.0]
    found = hole.delamination(N, H, angles=[0.0, 45.0, 75.0, 90.0])
    assert found.index.shape == found.strength_ratio.shape == (4, 3)
    assert found.critical == (75.0, 0)
    alone = hole.edge_field(45.0, N).delamination(H)
    np.testing.assert_array_equal(found.strength_ratio[1], alone.strength_ratio)
    np.testing.assert_allclose(hole.delamination([2e6, 0.0, 0.0], H, angles=75.0).strength_ratio[0],
                               0.5 * found.strength_ratio[2])
    assert len(_hole([0, 0], m=2).delamination(N, H).angles) == 36


def test_bad_input_is_refused():
    lam = Laminate.from_angles(CARD, [0, 90, 90, 0], H)
    with pytest.raises(TypeError, match="Laminate"):
        CircularHole([0, 90], R)
    with pytest.raises(ValueError, match="radius"):
        CircularHole(lam, 0.0)
    with pytest.raises(ValueError, match="symmetric"):
        CircularHole(Laminate.from_angles(CARD, [0, 90], H), R)
    hole = CircularHole(lam, R)
    assert hole.radius == R and hole.laminate is lam
    with pytest.raises(ValueError, match="distance"):
        hole.resultants(-1e-3, 0.0, [1.0, 0.0, 0.0])
    with pytest.raises(ValueError, match="angle"):
        hole.resultants(0.0, np.nan, [1.0, 0.0, 0.0])
    with pytest.raises(ValueError, match="N must"):
        hole.edge_strain(0.0, [1.0, 0.0])
    with pytest.raises(ValueError, match="angles"):
        hole.delamination([1.0, 0.0, 0.0], H, angles=[])
    with pytest.raises(ValueError, match="bend"):
        hole.edge_strain(0.0, [1.0, 0.0, 0.0], state=HygrothermalState(temperature_gradient=1e3))
