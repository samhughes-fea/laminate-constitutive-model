"""Energy release rate of an edge delamination and its mixed-mode toughness (R14)."""

import numpy as np
import pytest

from laminate_constitutive_model import (
    DelaminatedEdge,
    ElasticProperties3D,
    EnergyReleaseRate,
    FreeEdge,
    HygrothermalProperties,
    HygrothermalState,
    InterlaminarToughness,
    Laminate,
    MaterialCard,
    Ply,
    benzeggagh_kenane,
    integrate_abd,
    solve_strains,
)

PSI = 6894.757293168
H = 0.0054 * 0.0254
QUASI = [0, 35, -35, 90, 90, -35, 35, 0]


def _isotropic(E, v):
    G = 0.5 * E / (1.0 + v)
    return MaterialCard("isotropic", ElasticProperties3D(E1=E, E2=E, E3=E, v12=v, v13=v, v23=v, G12=G, G13=G, G23=G), None)


@pytest.fixture(scope="module")
def raju():
    """The material of Raju, Crews and Aminpour (1987)."""
    elastic = ElasticProperties3D(E1=19.5e6 * PSI, E2=1.48e6 * PSI, E3=1.48e6 * PSI, v12=0.3, v13=0.3, v23=0.49,
                                  G12=0.8e6 * PSI, G13=0.8e6 * PSI, G23=0.497e6 * PSI)
    return MaterialCard("graphite/epoxy", elastic, None, hygrothermal=HygrothermalProperties(-0.4e-6, 26e-6, 26e-6))


def _shares(G):
    return 100.0 * np.array([G.G_I, G.G_II, G.G_III]) / G.total


# --- published values ------------------------------------------------------------------


def test_modes_match_raju_crews_and_aminpour(raju):
    # Table 1 (non-singular elements): a [0/35/-35/90]s laminate, both -35/90 interfaces, a = 20 plies
    lam = Laminate.from_angles(raju, QUASI, H)
    field = DelaminatedEdge(lam, [2, 4], length=20.0 * H, elements_per_ply=8).solve([1e-3, 0.0, 0.0])
    table = {0.5: (21.22, 79.98, -1.20), 0.25: (22.41, 78.82, -1.23), 0.125: (23.49, 77.76, -1.25),
             0.0625: (24.65, 76.58, -1.24)}
    for d, reference in table.items():
        G = field.energy_release_rate(d * H)
        for i in range(2):
            np.testing.assert_allclose(_shares(G)[:, i], reference, atol=1.0)
        # the paper counts one front per edge, so its total is that of both interfaces
        np.testing.assert_allclose(G.total.sum() / (1e-6 * 8.0 * H * 19.5e6 * PSI), 0.0406, rtol=5e-3)


@pytest.mark.parametrize("stiff, total, table", [
    # Table 2: no oscillating singularity, so the modes have a limit
    (19.231e6, 0.0137, {0.25: (39.20, 60.80), 0.125: (39.21, 60.70), 0.0625: (39.19, 60.81)}),
    # Table 3: an oscillating one, so they do not
    (30.0e6, 0.0177, {0.25: (47.81, 52.19), 0.125: (49.44, 50.56), 0.0625: (51.06, 49.94)}),
])
def test_isotropic_pair_matches_raju_crews_and_aminpour(stiff, total, table):
    a, b = _isotropic(10e6 * PSI, 0.3), _isotropic(stiff * PSI, 0.0)
    lam = Laminate([Ply(a, H, 0.0)] * 3 + [Ply(b, H, 0.0)] * 2 + [Ply(a, H, 0.0)] * 3)
    field = DelaminatedEdge(lam, [2, 4], elements_per_ply=8).solve([1e-3, 0.0, 0.0])
    for d, reference in table.items():
        G = field.energy_release_rate(d * H)
        np.testing.assert_allclose(_shares(G)[0], reference[0], atol=0.2)
        np.testing.assert_allclose(G.G_III, 0.0, atol=1e-9 * G.total[0])
        np.testing.assert_allclose(G.total.sum() / (1e-6 * 8.0 * H * 10e6 * PSI), total, rtol=5e-3)


#: O'Brien, Raju and Garber (1985), Table 2, [35/-35/0/90]s with both 0/90 interfaces: ply thickness [in], onset
#: strain, moisture [%], then G and G_I for the strain alone and with cooling and moisture [in-lb/in^2]
OBRIEN = [
    (0.0053, 0.00471, 0.0, 0.674, 0.635, 1.053, 0.815),
    (0.0054, 0.00465, 0.21, 0.670, 0.631, 0.962, 0.775),
    (0.0053, 0.00493, 0.32, 0.740, 0.697, 0.944, 0.804),
    (0.0053, 0.00521, 0.52, 0.825, 0.777, 0.937, 0.838),
    (0.0054, 0.00548, 1.55, 0.866, 0.816, 0.628, 0.621),
]


@pytest.mark.parametrize("row", OBRIEN, ids=lambda row: f"{row[2]} % moisture")
def test_cooled_laminate_matches_obrien(row):
    inch, strain, moisture, total, opening, total_residual, opening_residual = row
    E1, E2, G = 18.1e6 if moisture > 1.0 else 18.7e6, 1.23e6, 0.832e6
    elastic = ElasticProperties3D(E1=E1 * PSI, E2=E2 * PSI, E3=E2 * PSI, v12=0.292, v13=0.292, v23=0.292,
                                  G12=G * PSI, G13=G * PSI, G23=G * PSI)
    swelling = HygrothermalProperties(-0.41e-6, 26.8e-6, 26.8e-6, 0.0, 5560e-6, 5560e-6)
    h = inch * 0.0254
    lam = Laminate.from_angles(MaterialCard("T300/5208", elastic, None, hygrothermal=swelling),
                               [35, -35, 0, 90, 90, 0, -35, 35], h)
    crack = DelaminatedEdge(lam, [2, 4])
    residual = HygrothermalState(delta_temperature=-280.0 / 1.8, delta_moisture=moisture)
    for state, reference, mode_1 in ((HygrothermalState(), total, opening), (residual, total_residual, opening_residual)):
        # the gauge was read after cooling: the free strain of the laminate comes on top
        free = np.zeros(3) if state.is_null else solve_strains(lam, state=state)[0]
        G = crack.solve(free + [strain, 0.0, 0.0], state=state).energy_release_rate(0.25 * h)
        assert G.total.sum() / (PSI * 0.0254) == pytest.approx(reference, rel=0.04)
        assert G.G_I[0] / G.total[0] == pytest.approx(mode_1 / reference, abs=0.03)


# --- energy ----------------------------------------------------------------------------


@pytest.mark.parametrize("interfaces, strain, curvature, cooled", [
    ([1], [2e-3, 0.0, 0.0], [0.0, 0.0, 0.0], 0.0),
    ([0, 2], [1e-3, 5e-4, -2e-4], [2.0, 0.0, 1.0], 0.0),
    ([1], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], -150.0),
    ([0], [1e-3, 0.0, 0.0], [1.0, 0.0, 0.0], -100.0),
])
def test_modes_sum_to_the_energy_of_laminate_theory(raju, interfaces, strain, curvature, cooled):
    lam = Laminate.from_angles(raju, [0, 30, 90, -45], H, offset=0.4e-3)
    state = HygrothermalState(delta_temperature=cooled, temperature_gradient=1e4 if cooled else 0.0)
    field = DelaminatedEdge(lam, interfaces, 20.0).solve(strain, curvature, state=state)
    for d in (0.1, 1.0):
        total = field.energy_release_rate(d * H).total
        assert total.min() > 0.0
        np.testing.assert_allclose(total.sum(), field.classical_total, rtol=1e-5)


def test_classical_total_is_the_axial_stiffness_lost(raju):
    # G = eps^2 (E A before - E A after) / 2, each part free to contract and to bend across the edge
    lam = Laminate.from_angles(raju, QUASI, H)

    def stiffness(angles):
        abd, find = integrate_abd(Laminate.from_angles(raju, angles, H)), [1, 2, 4]
        return abd[0, 0] - abd[0, find] @ np.linalg.solve(abd[np.ix_(find, find)], abd[find, 0])

    lost = stiffness(QUASI) - 2.0 * stiffness(QUASI[:3]) - stiffness([90, 90])
    field = DelaminatedEdge(lam, [2, 4]).solve([1e-3, 0.0, 0.0])
    assert field.classical_total == pytest.approx(0.5e-6 * lost, rel=1e-9)


def _work_per_length(lam, k, length, strain, state):
    """Energy released by the whole delamination: half its opening against the stress it removes."""
    intact = FreeEdge(lam, elements_per_ply=8).solve(strain, state=state)
    crack = DelaminatedEdge(lam, k, length=length, elements_per_ply=8).solve(strain, state=state)
    x, w = np.polynomial.legendre.leggauss(24)
    n, weight = length * (0.5 * (1.0 + x)) ** 3, 1.5 * length * (0.5 * (1.0 + x)) ** 2 * w
    stress = np.array([intact.interface_stress(d).traction[k][::-1] for d in n])
    # what the mesh holds at the corner itself: the average over any distance less the integral over it
    corner = length * intact.interface_stress(length, average=True).traction[k][::-1] - weight @ stress
    return 0.5 * (np.einsum("i,ij,ij", weight, stress, crack.opening(length - n)[0]) + corner @ crack.opening(length)[0, 0])


@pytest.mark.parametrize("plies", [0.25, 1.0, 5.0])
@pytest.mark.parametrize("strain, cooled", [([3e-3, 0.0, 0.0], 0.0), ([0.0, 0.0, 0.0], -150.0)], ids=["tension", "cooling"])
def test_finite_length_is_the_derivative_of_the_energy(raju, plies, strain, cooled):
    lam = Laminate.from_angles(raju, [30, -60, 90, 0], H)
    state, a = HygrothermalState(delta_temperature=cooled), plies * H
    field = DelaminatedEdge(lam, 2, length=a, elements_per_ply=8).solve(strain, state=state)
    up, down = (_work_per_length(lam, 2, a * f, strain, state) for f in (1.01, 0.99))
    for closure in (0.05, 1.0):  # the total does not depend on it
        assert field.energy_release_rate(closure * a).total[0] == pytest.approx((up - down) / (0.02 * a), rel=2e-3)


def test_long_delamination_is_the_limit(raju):
    lam = Laminate.from_angles(raju, [0, 90, 90, 0], H)
    limit, near = (DelaminatedEdge(lam, 0, length=a).solve([2e-3, 0.0, 0.0]).energy_release_rate(0.25 * H)
                   for a in (None, 60.0 * H))
    np.testing.assert_allclose([near.G_I, near.G_II, near.G_III], [limit.G_I, limit.G_II, limit.G_III],
                               atol=1e-6 * limit.total[0])


# --- modes and invariance --------------------------------------------------------------


def test_mid_plane_of_a_symmetric_laminate_opens(raju):
    G = DelaminatedEdge(Laminate.from_angles(raju, QUASI, H), 3).solve([3e-3, 0.0, 0.0]).energy_release_rate(0.25 * H)
    assert G.G_I[0] > 0.0
    np.testing.assert_allclose([G.G_II, G.G_III, G.mode_ratio], 0.0, atol=1e-9 * G.G_I[0])


def test_angle_ply_tears(raju):
    G = DelaminatedEdge(Laminate.from_angles(raju, [45, -45, -45, 45], H), 0).solve([3e-3, 0.0, 0.0]).energy_release_rate(0.25 * H)
    assert G.G_III[0] > 0.9 * G.total[0]


def test_modes_scale_with_the_square_of_the_load(raju):
    edge = DelaminatedEdge(Laminate.from_angles(raju, [30, -60, 90, 0], H), 1)
    one, two = (edge.solve([f * 1e-3, 0.0, 0.0]).energy_release_rate(0.25 * H) for f in (1.0, -2.0))
    np.testing.assert_allclose([two.G_I, two.G_II, two.G_III], 4.0 * np.array([one.G_I, one.G_II, one.G_III]), rtol=1e-8)
    assert bool(one.overlap[0]) is not bool(two.overlap[0])


def test_edge_angle_and_reference_surface_do_not_matter(raju):
    angles, eps, kappa = [30, -60, 90, 0], np.array([1e-3, 0.0, 0.0]), np.array([1.0, 0.0, 0.5])
    base = DelaminatedEdge(Laminate.from_angles(raju, angles, H), 1).solve(eps, kappa).energy_release_rate(0.25 * H)
    moved = DelaminatedEdge(Laminate.from_angles(raju, angles, H, offset=1e-3), 1).solve(eps - 1e-3 * kappa, kappa)
    # a half turn of the laminate about z puts the same plies on the opposite edge
    opposite = DelaminatedEdge(Laminate.from_angles(raju, angles, H), 1, 180.0).solve(eps, kappa)
    for field in (moved, opposite):
        G = field.energy_release_rate(0.25 * H)
        np.testing.assert_allclose([G.G_I, G.G_II, G.G_III], [base.G_I, base.G_II, base.G_III], rtol=1e-6)


def test_one_material_direction_releases_nothing(raju):
    field = DelaminatedEdge(Laminate.from_angles(raju, [30, 30, 30], H), 1).solve([1e-3, 0.0, 0.0])
    energy = 0.5 * 1e-6 * 19.5e6 * PSI * 3 * H
    assert abs(field.energy_release_rate(0.25 * H).total[0]) < 1e-9 * energy
    assert abs(field.classical_total) < 1e-9 * energy


def test_modes_converge(raju):
    lam = Laminate.from_angles(raju, QUASI, H)
    coarse, fine = (DelaminatedEdge(lam, 2, elements_per_ply=m).solve([1e-3, 0.0, 0.0]).energy_release_rate(0.5 * H)
                    for m in (4, 8))
    np.testing.assert_allclose(_shares(coarse), _shares(fine), atol=1.0)


def test_opening_closes_at_the_front(raju):
    field = DelaminatedEdge(Laminate.from_angles(raju, QUASI, H), [2, 4], length=2.0 * H).solve([1e-3, 0.0, 0.0])
    u = field.opening([0.0, H, 2.0 * H])
    assert u.shape == (2, 3, 3)
    np.testing.assert_allclose(u[:, 0], 0.0, atol=1e-8 * np.abs(u).max())
    assert (np.diff(u[:, :, 2], axis=1) > 0.0).all()


# --- toughness -------------------------------------------------------------------------


def test_benzeggagh_kenane():
    tough = InterlaminarToughness(210.0, 1150.0, 1.12)
    np.testing.assert_allclose(benzeggagh_kenane([0.0, 0.3, 1.0], tough), [210.0, 210.0 + 940.0 * 0.3**1.12, 1150.0])
    assert benzeggagh_kenane(0.5, tough).shape == ()
    for bad in (-0.1, 1.1, np.nan):
        with pytest.raises(ValueError, match="mode_ratio"):
            benzeggagh_kenane(bad, tough)


@pytest.mark.parametrize("values", [(0.0, 1.0, 1.0), (1.0, -1.0, 1.0), (1.0, 1.0, np.inf)])
def test_toughness_must_be_positive(values):
    with pytest.raises(ValueError, match="finite and positive"):
        InterlaminarToughness(*values)


def test_index_uses_the_shear_of_both_modes():
    tough = InterlaminarToughness(200.0, 1000.0, 2.0)
    parts = [np.array(v) for v in ([50.0, 0.0, 0.0], [30.0, 0.0, 0.0], [20.0, 100.0, 0.0])]
    G = EnergyReleaseRate((0, 1, 2), *parts, 1e-4, np.zeros(3, bool))
    np.testing.assert_allclose(G.mode_ratio, [0.5, 1.0, 0.0])
    np.testing.assert_allclose(G.index(tough), [100.0 / 400.0, 0.1, 0.0])


def test_small_negative_modes_keep_the_ratio_in_range():
    G = EnergyReleaseRate((0, 1), np.array([-1.0, 99.0]), np.array([101.0, 0.0]), np.array([0.0, -1.0]), 1e-4, np.zeros(2, bool))
    np.testing.assert_allclose(G.mode_ratio, [1.0, 0.0])


# --- input -----------------------------------------------------------------------------


def test_bad_input_is_rejected(raju):
    lam = Laminate.from_angles(raju, [0, 90, 0], H)
    with pytest.raises(TypeError):
        DelaminatedEdge("lam", 0)
    for bad in ([], 2, -1, [0, 0]):
        with pytest.raises(ValueError, match="interfaces"):
            DelaminatedEdge(lam, bad)
    with pytest.raises(ValueError, match="length"):
        DelaminatedEdge(lam, 0, length=0.0)
    edge = DelaminatedEdge(lam, 0, length=H)
    assert (edge.laminate, edge.interfaces, edge.length) == (lam, (0,), H)
    with pytest.raises(ValueError, match="eps0"):
        edge.solve([1e-3, 0.0])
    field = edge.solve([1e-3, 0.0, 0.0])
    assert field.source is edge and field.classical_total is None
    for bad in (0.0, 1.1 * H):
        with pytest.raises(ValueError, match="closure_length"):
            field.energy_release_rate(bad)
    with pytest.raises(ValueError, match="distance"):
        field.opening(1.1 * H)


def test_no_load_releases_nothing(raju):
    G = DelaminatedEdge(Laminate.from_angles(raju, [0, 90, 0], H), 0).solve([0.0, 0.0, 0.0]).energy_release_rate(0.5 * H)
    np.testing.assert_array_equal([G.total, G.mode_ratio, G.index(InterlaminarToughness(1.0, 2.0, 1.0))], 0.0)
