"""Stresses at a square ply drop (R17)."""

import json
from pathlib import Path

import numpy as np
import pytest

from laminate_constitutive_model import (
    ElasticProperties3D,
    FreeEdge,
    HygrothermalProperties,
    HygrothermalState,
    Laminate,
    MaterialCard,
    Ply,
    PlyDrop,
    StrengthProperties3D,
    ThroughThicknessProfile,
    integrate_abd,
    solve_strains,
)

PSI = 6894.757
H = 1e-3
STRENGTH = StrengthProperties3D(Xt=1500e6, Xc=1500e6, Yt=40e6, Yc=246e6, S12=68e6)
CARD = MaterialCard(
    "graphite/epoxy",
    ElasticProperties3D(E1=20e6 * PSI, E2=2.1e6 * PSI, E3=2.1e6 * PSI, v12=0.21, v13=0.21, v23=0.21,
                        G12=0.85e6 * PSI, G13=0.85e6 * PSI, G23=0.85e6 * PSI),
    STRENGTH, hygrothermal=HygrothermalProperties(0.36e-6, 28.8e-6, 28.8e-6))


def _isotropic(E, v, alpha=0.0):
    G = E / (2.0 * (1.0 + v))
    return MaterialCard("isotropic", ElasticProperties3D(E1=E, E2=E, E3=E, v12=v, v13=v, v23=v, G12=G, G13=G, G23=G),
                        STRENGTH, hygrothermal=HygrothermalProperties(alpha, alpha, alpha))


RESIN = _isotropic(3.5e9, 0.35, 60e-6)
METAL = _isotropic(70e9, 0.3)
LAYUP = [45, -45, 30, -60]
CASES = json.loads((Path(__file__).parent / "data" / "ply_drop_section_mesh.json").read_text())["cases"]


def _edge_strain(lam, ex, kx, kxy, state):
    """The strain with [ex, kx, kxy] given and N_y = N_xy = M_y = 0."""
    free = FreeEdge(lam, 0.0, elements_per_ply=2).solve([ex, 0.0, 0.0], [kx, 0.0, kxy], state=state).strain
    return free[:3], free[3:]


@pytest.mark.parametrize("case", CASES, ids=[f"{c['name']}-{'filled' if c['filler'] else 'open'}" for c in CASES])
def test_matches_a_section_mesh(case):
    ex, kx, kxy, dT = case["load"]
    lam, state = Laminate.from_angles(CARD, LAYUP, H), HygrothermalState(delta_temperature=dT)
    drop = PlyDrop(lam, case["dropped"], filler=RESIN if case["filler"] else None, elements_per_ply=8)
    field = drop.solve(*_edge_strain(lam, ex, kx, kxy, state), state=state)
    got = []
    for k, y, *_ in case["rows"]:
        if y > 0.0:
            got.append(field.thick.interface_stress(y * 1e-3).traction[k])
        else:  # the thin side's axes are turned half round
            got.append(field.thin.interface_stress(-y * 1e-3).traction[k] * [1.0, -1.0, -1.0])
    want = np.array([row[2:] for row in case["rows"]])
    np.testing.assert_allclose(np.array(got) / 1e6, want, atol=0.015 * np.abs(want).max())


def _layers(n, h=H):
    """An n h thick layer with one of thickness h on it."""
    return Laminate([Ply(METAL, n * h, 0.0), Ply(METAL, h, 0.0)])


def _plane_strain(lam, N, M):
    """[eps0, kappa] of an isotropic plate under N_y and M_y at eps_x = kappa_x = 0."""
    stiff, h = 70e9 / (1.0 - 0.3**2), lam.thickness
    return [0.0, N / (stiff * h), 0.0], [0.0, 12.0 * M / (stiff * h**3), 0.0]


@pytest.mark.parametrize("n", [1, 2, 4, 9])
@pytest.mark.parametrize("load", [(1e5, 0.0), (0.0, 50.0), (1e5, -30.0)])
def test_long_delamination_is_hutchinson_and_suo(n, load):
    """Hutchinson and Suo (1992): a crack under a layer h on a layer H, eta = h / H."""
    N, M = load
    lam, h, eta = _layers(n), H, 1.0 / n
    field = PlyDrop(lam, 1, elements_per_ply=12).solve(*_plane_strain(lam, N, M)).long_delamination()
    G = field.energy_release_rate(0.02 * h)
    P = -N * eta / (1.0 + eta) - 6.0 * M * eta**2 / (1.0 + eta) ** 3 / h
    M3 = -M * eta**3 / (1.0 + eta) ** 3
    U = 1.0 / (1.0 + 4.0 * eta + 6.0 * eta**2 + 3.0 * eta**3)
    V = 1.0 / (12.0 * (1.0 + eta**3))
    cross = 6.0 * eta**2 * (1.0 + eta)
    total = 0.5 * (1.0 - 0.3**2) / 70e9 * (P**2 / (U * h) + M3**2 / (V * h**3) + 2.0 * P * M3 * cross / h**2)
    assert field.classical_total == pytest.approx(total, rel=1e-9)
    assert G.total[0] == pytest.approx(total, rel=1e-6)
    omega, gamma = np.radians(52.1 - 3.0 * eta), np.arcsin(cross * np.sqrt(U * V))
    K1 = P * np.cos(omega) / np.sqrt(2 * U * h) + M3 * np.sin(omega + gamma) / np.sqrt(2 * V * h**3)
    K2 = P * np.sin(omega) / np.sqrt(2 * U * h) - M3 * np.cos(omega + gamma) / np.sqrt(2 * V * h**3)
    assert G.mode_ratio[0] == pytest.approx(K2**2 / (K1**2 + K2**2), abs=0.01)


def test_interface_carries_the_load_of_the_dropped_ply():
    lam = Laminate.from_angles(CARD, [*LAYUP, 90, 20], H)
    state = HygrothermalState(delta_temperature=-80.0)
    drop = PlyDrop(lam, [4, 5], front_angle=25.0)
    field = drop.solve([1e-3, 2e-3, -5e-4], [0.2, -0.3, 0.1], state=state)
    d = 200.0 * H
    passed = field.thick.interface_stress(d, average=True).traction[3] * d
    far = [field.thick._far(k, z) * w for k in (4, 5) for z, w in _points(lam, k)]
    want = np.sum(far, axis=0)
    np.testing.assert_allclose(passed, [0.0, want[1], want[2]], atol=1e-6 * np.abs(want).max())


def _points(lam, k):
    low, high = lam.z_interfaces[k:k + 2]
    x, w = np.polynomial.legendre.leggauss(3)
    return zip(0.5 * (low + high) + 0.5 * (high - low) * x, 0.5 * (high - low) * w)


def test_both_sides_balance_the_plies_below_an_interface():
    """What an interface passes on both sides is the change of the force in the plies below it."""
    lam = Laminate.from_angles(CARD, LAYUP, H)
    for drop in (PlyDrop(lam, 3), PlyDrop(lam, 1, filler=RESIN)):
        field = drop.solve([1e-3, 2e-3, -5e-4], [0.2, -0.3, 0.1])
        d = 200.0 * H
        a, b = (f.interface_stress(d, average=True).traction[1] * d for f in (field.thick, field.thin))
        below = [sum(f._far(k, z) * w for k in (0, 1) for z, w in _points(lam, k)) for f in (field.thick, field.thin)]
        change = below[1] - below[0]
        np.testing.assert_allclose(a + b * [1.0, -1.0, -1.0], [0.0, change[1], change[2]],
                                   atol=1e-6 * np.abs(below[0]).max())


def test_corner_has_the_singularity_of_williams():
    """A 270 degree corner: r^-0.4555 and r^-0.0915 together fit the interface stress next to it."""
    lam = _layers(2)
    field = PlyDrop(lam, 1, elements_per_ply=16).solve(*_plane_strain(lam, 1e5, 0.0)).thick
    r = np.geomspace(0.003, 0.03, 8)
    stress = np.array([field.interface_stress(x * H).traction[0, :2] for x in r])
    for s in stress.T:
        terms = np.stack([r**-0.4555, r**-0.0915], axis=1) / s[:, None]
        fit = np.linalg.lstsq(terms, np.ones(8), rcond=None)[0]
        assert np.abs(terms @ fit - 1.0).max() < 5e-3


def test_far_from_the_drop_each_side_is_classical():
    lam = Laminate.from_angles(CARD, LAYUP, H)
    drop = PlyDrop(lam, 3)
    N, M = np.array([2e5, 1e5, 3e4]), np.array([20.0, -10.0, 5.0])
    eps, kappa = solve_strains(lam, N, M)
    field = drop.solve(eps, kappa)
    assert drop.dropped == (3,) and drop.laminate is lam and drop.front_angle == 0.0 and field.source is drop
    np.testing.assert_allclose(field.thick.edge_resultants, [N[1], N[2], M[1]])
    np.testing.assert_allclose(field.thick.strain, [*eps, *kappa])
    np.testing.assert_allclose(field.thin.strain[[0, 3, 5]], [eps[0], kappa[0], kappa[2]])
    assert drop.thin_laminate.z_interfaces[0] == pytest.approx(lam.z_interfaces[0])
    carried = integrate_abd(drop.thin_laminate) @ field.thin.strain
    np.testing.assert_allclose(carried[[1, 2, 4]], [N[1], N[2], M[1]])


def test_filler_of_the_same_ply_changes_nothing():
    lam = Laminate.from_angles(CARD, [30, 0, -60], H)
    state = HygrothermalState(delta_temperature=-100.0, temperature_gradient=1e4)
    field = PlyDrop(lam, 1, filler=CARD).solve([1e-3, 5e-4, 2e-4], [0.1, 0.2, 0.3], state=state)
    for side in (field.thick, field.thin):
        np.testing.assert_allclose(side.interface_stress(0.3 * H).traction, 0.0, atol=1.0)


def test_mirror_image():
    up, down = Laminate.from_angles(CARD, LAYUP, H), Laminate.from_angles(CARD, LAYUP[::-1], H)
    eps, kappa = np.array([1e-3, 4e-4, 2e-4]), np.array([0.1, -0.2, 0.15])
    a = PlyDrop(up, 3).solve(eps, kappa)
    b = PlyDrop(down, 0).solve(eps, -kappa)
    for f, g in ((a.thick, b.thick), (a.thin, b.thin)):
        want = f.interface_stress(0.4 * H, average=True).traction[::-1] * [1.0, -1.0, -1.0]
        np.testing.assert_allclose(g.interface_stress(0.4 * H, average=True).traction, want, rtol=1e-6)
    x, y = (f.long_delamination() for f in (a, b))
    assert x.classical_total == pytest.approx(y.classical_total)
    G, F = x.energy_release_rate(0.25 * H), y.energy_release_rate(0.25 * H)
    np.testing.assert_allclose([G.G_I, G.G_II, G.G_III], [F.G_I, F.G_II, F.G_III], rtol=1e-6)


def test_drop_on_both_faces():
    lam = Laminate.from_angles(CARD, [0, 45, 45, 0], H)
    field = PlyDrop(lam, [0, 3], front_angle=90.0).solve(*solve_strains(lam, [2e5, 0.0, 0.0]))
    crack = field.long_delamination()
    G = crack.energy_release_rate(0.25 * H)
    assert G.interfaces == (0, 2)
    assert G.total[0] == pytest.approx(G.total[1])
    assert G.total.sum() == pytest.approx(crack.classical_total, rel=1e-3)
    check = field.thick.delamination(H)
    assert check.critical_interface == 0 and check.strength_ratio[0] == pytest.approx(check.strength_ratio[2])


@pytest.mark.parametrize("distance, tolerance", [(1.0, 0.015), (0.25, 0.04)])
def test_averages_converge(distance, tolerance):
    lam = Laminate.from_angles(CARD, LAYUP, H)
    for filler, ply in ((None, 3), (RESIN, 2)):
        a, b = (PlyDrop(lam, ply, filler=filler, elements_per_ply=m).solve([1e-3, 1e-3, 0.0]) for m in (4, 8))
        for f, g in ((a.thick, b.thick), (a.thin, b.thin)):
            want = g.interface_stress(distance * H, average=True).traction
            np.testing.assert_allclose(f.interface_stress(distance * H, average=True).traction, want,
                                       atol=tolerance * np.abs(want).max())


def test_profile_state_equals_the_linear_one():
    lam = Laminate.from_angles(CARD, LAYUP, H)
    state = HygrothermalState(delta_temperature=-50.0, temperature_gradient=5e3)
    drop = PlyDrop(lam, 2, filler=RESIN)
    a = drop.solve([1e-4, 0.0, 0.0], state=state)
    b = drop.solve([1e-4, 0.0, 0.0], state=ThroughThicknessProfile.from_state(state, lam))
    np.testing.assert_allclose(a.thin.interface_stress(H).traction, b.thin.interface_stress(H).traction, rtol=1e-8)


def test_transverse_shear_eigenstrain_matches_a_section_mesh():
    # [s_tt, s_nn, s_zz, t_nz, t_tz, t_tn] in MPa at 0.8 plies from the drop, 0.3 of a ply above the bottom of each,
    # from an independent finite-element model of the section; the thin side in its own, turned axes
    thick = [[0.7888, 0.9403, -0.0053, 0.0686, 0.0367, 0.8171], [-0.8469, -0.9072, -0.0593, 0.1768, 0.1630, 0.9411],
             [-0.2729, -0.3016, -0.0462, -0.3069, 0.8815, -0.1080], [0.5723, 1.5739, -0.0330, 0.1501, 0.4302, -1.6442]]
    thin = [[0.8462, 1.0390, -0.0082, 0.0180, 0.0147, 0.8534], [-0.9100, -0.9804, -0.0978, 0.1246, 0.1514, 0.9979],
            [-0.0920, -0.2104, -0.0525, -0.1438, 0.7073, -0.0470], [0.6277, 1.4710, -0.0107, 0.0642, 0.2525, -2.4410]]
    eigen = np.zeros((4, 6))
    eigen[2, 3:5] = 2e-3, 1e-3
    lam = Laminate.from_angles(CARD, LAYUP, H)
    field = PlyDrop(lam, 2, filler=RESIN).solve([0.0] * 3, state=ThroughThicknessProfile.per_ply(eigenstrain=list(eigen)))
    for side, want in ((field.thick, thick), (field.thin, thin)):
        got = [side.stress(0.8 * H, (k + 0.3 - 2.0) * H) / 1e6 for k in range(4)]
        np.testing.assert_allclose(got, want, atol=0.02)


def test_bad_input_is_refused():
    lam = Laminate.from_angles(CARD, LAYUP, H)
    with pytest.raises(TypeError, match="Laminate"):
        PlyDrop([0, 90], 0)
    for dropped in ([], [4], [-1], [1, 1]):
        with pytest.raises(ValueError, match="different ply numbers"):
            PlyDrop(lam, dropped)
    with pytest.raises(ValueError, match="continue"):
        PlyDrop(lam, range(4))
    with pytest.raises(ValueError, match="filler"):
        PlyDrop(lam, 1)
    with pytest.raises(ValueError, match="eps0"):
        PlyDrop(lam, 3).solve([0.0, 1.0])
    with pytest.raises(ValueError, match="without a filler"):
        PlyDrop(lam, 1, filler=RESIN).solve([1e-3, 0.0, 0.0]).long_delamination()
