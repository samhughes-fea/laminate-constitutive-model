"""Stresses next to a straight free edge (R13)."""

import numpy as np
import pytest

from laminate_constitutive_model import (
    EdgeDelamination,
    ElasticProperties3D,
    FreeEdge,
    HygrothermalProperties,
    HygrothermalState,
    Laminate,
    MaterialCard,
    MaximumStrainCriterion,
    MaximumStressCriterion,
    Ply,
    StrengthProperties3D,
    ply_stress_strain,
    solve_strains,
)

PSI = 6894.757293168
H = 1e-3
STRENGTH = StrengthProperties3D(Xt=1500e6, Xc=1500e6, Yt=40e6, Yc=246e6, S12=68e6)


def _card(E1, E2, G):
    elastic = ElasticProperties3D(E1=E1, E2=E2, E3=E2, v12=0.21, v13=0.21, v23=0.21, G12=G, G13=G, G23=G)
    return MaterialCard("graphite/epoxy", elastic, STRENGTH, hygrothermal=HygrothermalProperties(0.36e-6, 28.8e-6, 28.8e-6))


@pytest.fixture(scope="module")
def pipes():
    """The material of Pipes and Pagano, and of Raju and Crews."""
    return _card(20e6 * PSI, 2.1e6 * PSI, 0.85e6 * PSI)


STACKS = {
    "cross-ply": [0, 90, 90, 0],
    "angle-ply": [45, -45, -45, 45],
    "unsymmetric": [30, -60, 90, 0],
}


# --- reference solutions ---------------------------------------------------------------

#: Two-dimensional quadratic finite elements over the cross-section of a [45/-45]s strip, 16 plies
#: wide and 4 thick, at the +y edge: distance [mm], then the traction [sigma_z, tau_yz, tau_xz] on
#: the interface at z = +1 mm [MPa], for the section strain and curvature the same model gives.
SECTION_TENSION = (7.81453e-4, 0.0, [(0.099079, -0.56092, -7.55717), (0.997756, 0.17059, -1.93603)])
SECTION_COOLING = (-4.49193e-4, -100.0, [(0.099079, 3.30336, 44.50550), (0.997756, -1.00464, 11.40161)])
SECTION_BENDING = (0.625531, -0.160931, [(0.099079, -1.47283, 0.93893, -4.54336), (0.997756, 0.21217, 0.69535, -0.74678)])
SECTION_TORSION = (0.080465, -0.378935, [(0.099079, -1.85275, 0.78183, 3.82627), (0.997756, 0.10486, 1.07201, 2.76784)])


def _at_plus_y(field, d, k):
    """[sigma_z, tau_yz, tau_xz] at the +y edge, whose t and n axes are -x and -y."""
    sz, tnz, ttz = field.interface_stress(d).traction[k]
    return np.array([sz, -tnz, -ttz]) / 1e6


@pytest.mark.parametrize("case", [SECTION_TENSION, SECTION_COOLING], ids=["tension", "cooling"])
def test_tension_and_cooling_match_a_section_mesh(pipes, case):
    lam = Laminate.from_angles(pipes, STACKS["angle-ply"], H)
    ex, dT, rows = case
    field = FreeEdge(lam, 180.0, elements_per_ply=8).solve(
        [ex, 0.0, 0.0], state=HygrothermalState(delta_temperature=dT))
    for d, sz, txz in rows:
        got = _at_plus_y(field, d * 1e-3, 2)
        np.testing.assert_allclose(got[[0, 2]], [sz, txz], atol=5e-3 * abs(txz))


@pytest.mark.parametrize("case", [SECTION_BENDING, SECTION_TORSION], ids=["bending", "torsion"])
def test_bending_and_twist_match_a_section_mesh(pipes, case):
    lam = Laminate.from_angles(pipes, STACKS["angle-ply"], H)
    kx, kxy, rows = case
    field = FreeEdge(lam, 180.0, elements_per_ply=8).solve([0.0, 0.0, 0.0], [kx, 0.0, kxy])
    for d, *reference in rows:
        got = _at_plus_y(field, d * 1e-3, 2)
        np.testing.assert_allclose(got, reference, atol=0.012 * np.abs(reference).max())


def test_matches_raju_and_crews(pipes):
    """NASA TM-81876: tau_xz = A r^-alpha next to the edge of a [45/-45]s laminate, r in plies."""
    lam = Laminate.from_angles(_card(137.9e9, 14.48e9, 5.86e9), STACKS["angle-ply"], H)
    field = FreeEdge(lam, elements_per_ply=16).solve([1e-3, 0.0, 0.0])
    r = np.geomspace(0.0015, 0.01, 6)
    shear = np.array([abs(field.interface_stress(x * H).traction[0, 2]) for x in r]) / 1e6
    np.testing.assert_allclose(shear, 7.95 * r**-0.170, rtol=0.02)


# --- exact conditions ------------------------------------------------------------------


@pytest.mark.parametrize("stack", STACKS.values(), ids=STACKS)
def test_edge_face_carries_no_force(cfrp, stack):
    """The decaying forces cancel the classical tractions at every node of the edge face."""
    lam = Laminate.from_angles(cfrp, stack, H)
    edge = FreeEdge(lam)
    field = edge.solve([1e-3, 2e-4, -3e-4], [0.4, 0.1, -0.3], state=HygrothermalState(delta_temperature=-50.0))
    # through-thickness average of s_nn and t_tn over each ply, at the edge
    x, w = np.polynomial.legendre.leggauss(4)
    cuts = edge._nodes * lam.thickness
    total = np.zeros(2)
    for lo, hi in zip(cuts[:-1], cuts[1:]):
        for xi, wi in zip(x, w):
            total += 0.5 * (hi - lo) * wi * field.stress(0.0, 0.5 * (lo + hi) + 0.5 * (hi - lo) * xi)[[1, 5]]
    scale = np.abs(field.stress(1.0, 0.5 * H)).max() * lam.thickness
    assert np.abs(total).max() < 1e-9 * scale


@pytest.mark.parametrize("stack", STACKS.values(), ids=STACKS)
def test_traction_balances_the_plies_below(cfrp, stack):
    """Integrated from the edge, the interface shear is the in-plane force classical theory puts below it."""
    lam = Laminate.from_angles(cfrp, stack, H)
    state = HygrothermalState(delta_temperature=-80.0)
    field = FreeEdge(lam).solve([1e-3, 0.0, 0.0], [0.2, 0.0, 0.1], state=state)
    d = 40.0 * lam.thickness
    average = field.interface_stress(d, average=True).traction
    x, w = np.polynomial.legendre.leggauss(3)
    force = np.zeros(2)
    for k in range(lam.n_plies - 1):
        lo, hi = lam.z_interfaces[k:k + 2]
        far = [field.stress(d, 0.5 * (lo + hi) + 0.5 * H * xi)[[1, 5]] for xi in x]
        force += 0.5 * H * w @ np.array(far)
        scale = np.abs(far).max() * H
        # no net normal force; shear along n and t balance N_n and N_tn of the plies below
        assert average[k, 0] * d == pytest.approx(0.0, abs=1e-6 * scale)
        np.testing.assert_allclose(average[k, 1:] * d, -force, atol=1e-6 * scale)


def test_far_from_the_edge_is_classical(cfrp):
    lam = Laminate.from_angles(cfrp, STACKS["unsymmetric"], H, offset=0.7e-3)
    eps0, kappa = solve_strains(lam, N=[1e5, 0.0, 0.0])
    field = FreeEdge(lam).solve(eps0, kappa)
    # N_y, N_xy and M_y are already zero, so nothing is replaced
    assert np.abs(field.edge_resultants).max() < 1e-6 * 1e5
    np.testing.assert_allclose(field.strain, [*eps0, *kappa], rtol=1e-9, atol=1e-14)
    got = ply_stress_strain(lam, eps0, kappa)
    for k, position, z, stress in zip(got.ply_index, got.position, got.z, got.stress_global):
        far = field.stress(1.0, z, "below" if position == "top" else "above")
        np.testing.assert_allclose(far[[0, 1, 5]], stress, atol=1e-6 * np.abs(got.stress_global).max())
        np.testing.assert_allclose(far[2:5], 0.0, atol=1e-6 * np.abs(got.stress_global).max())


def test_traction_agrees_with_the_displacement_field(cfrp):
    """Away from the singular point the interface traction is the stress of the plies on both sides."""
    lam = Laminate.from_angles(cfrp, STACKS["angle-ply"], H)
    field = FreeEdge(lam, elements_per_ply=8).solve([1e-3, 0.0, 0.0])
    traction = field.interface_stress(0.5 * H).traction[0]
    for side in ("below", "above"):
        np.testing.assert_allclose(field.stress(0.5 * H, -H, side)[2:5], traction, atol=2e-3 * np.abs(traction).max())


@pytest.mark.parametrize("stack", STACKS.values(), ids=STACKS)
def test_averages_converge(cfrp, stack):
    lam = Laminate.from_angles(cfrp, stack, H)
    coarse, fine = (
        FreeEdge(lam, elements_per_ply=m).solve([1e-3, 0.0, 0.0]).interface_stress(H, average=True).traction
        for m in (4, 8)
    )
    np.testing.assert_allclose(coarse, fine, atol=1e-3 * np.abs(fine).max())


def test_average_is_the_mean_along_the_ply(cfrp):
    lam = Laminate.from_angles(cfrp, STACKS["cross-ply"], H)
    field = FreeEdge(lam).solve([1e-3, 0.0, 0.0])
    x, w = np.polynomial.legendre.leggauss(20)
    mean = 0.5 * sum(wi * field.stress(0.5 * H * (1.0 + xi), 0.3 * H) for xi, wi in zip(x, w))
    np.testing.assert_allclose(field.stress(H, 0.3 * H, average=True), mean, atol=1e-6 * np.abs(mean).max())


# --- invariance --------------------------------------------------------------------------


def test_edge_angle_is_a_rotation_of_the_laminate(cfrp):
    """An edge at 30 deg to a laminate is the 0 deg edge of the laminate turned by -30 deg."""
    turn = 30.0
    lam = Laminate.from_angles(cfrp, STACKS["unsymmetric"], H)
    turned = Laminate.from_angles(cfrp, [a - turn for a in STACKS["unsymmetric"]], H)
    c, s = np.cos(np.radians(turn)), np.sin(np.radians(turn))
    to_edge = np.array([[c * c, s * s, c * s], [s * s, c * c, -c * s], [-2 * c * s, 2 * c * s, c * c - s * s]])
    eps, kappa = np.array([1e-3, -2e-4, 4e-4]), np.array([0.1, 0.2, -0.3])
    a = FreeEdge(lam, turn).solve(eps, kappa).interface_stress(H)
    b = FreeEdge(turned).solve(to_edge @ eps, to_edge @ kappa).interface_stress(H)
    for name in ("traction", "below", "above"):
        x, y = getattr(a, name), getattr(b, name)
        np.testing.assert_allclose(x, y, atol=1e-8 * np.abs(y).max())


def test_opposite_edges_match(cfrp):
    """Turning the laminate by 180 deg about z leaves it unchanged, so both edges see one field."""
    lam = Laminate.from_angles(cfrp, STACKS["unsymmetric"], H)
    a, b = (FreeEdge(lam, angle).solve([1e-3, 0.0, 0.0], [0.2, 0.0, 0.1]).interface_stress(H).traction
            for angle in (0.0, 180.0))
    np.testing.assert_allclose(a, b, atol=1e-8 * np.abs(a).max())


def test_reference_surface_does_not_matter(cfrp):
    off = 1.3e-3
    base = Laminate.from_angles(cfrp, STACKS["unsymmetric"], H)
    moved = Laminate.from_angles(cfrp, STACKS["unsymmetric"], H, offset=off)
    shift = moved.z_interfaces[0] - base.z_interfaces[0]
    eps, kappa = np.array([1e-3, 0.0, 0.0]), np.array([0.2, 0.0, 0.1])
    a = FreeEdge(base).solve(eps, kappa).interface_stress(H, average=True)
    b = FreeEdge(moved).solve(eps - shift * kappa, kappa).interface_stress(H, average=True)
    np.testing.assert_allclose(b.traction, a.traction, atol=1e-8 * np.abs(a.traction).max())
    np.testing.assert_allclose(b.z, a.z + shift)


def test_one_material_direction_has_no_edge_field(cfrp, aluminium):
    """Without a mismatch between plies nothing is left to cancel, heated or not."""
    state = HygrothermalState(delta_temperature=-100.0)
    for lam in (Laminate.from_angles(cfrp, [25, 25, 25], H), Laminate.from_angles(aluminium, [0, 45], H)):
        field = FreeEdge(lam).solve(*solve_strains(lam, N=[1e5, 0.0, 0.0], state=state), state=state)
        largest = np.abs(field.stress(1.0, 0.1 * H)).max()
        assert np.abs(field.interface_stress(0.2 * H).traction).max() < 1e-6 * largest


def test_soft_core_sandwich(cfrp):
    """A core 10 000 times softer than the faces still separates the decaying solutions."""
    foam = MaterialCard("foam", ElasticProperties3D(
        E1=14e6, E2=14e6, E3=14e6, v12=0.3, v13=0.3, v23=0.3, G12=5.4e6, G13=5.4e6, G23=5.4e6), None)
    faces = [Ply(cfrp, H, 0.0), Ply(cfrp, H, 90.0)]
    lam = Laminate([*faces, Ply(foam, 10 * H), *reversed(faces)])
    edge = FreeEdge(lam)
    traction = edge.solve([1e-3, 0.0, 0.0]).interface_stress(H, average=True).traction
    assert np.isfinite(traction).all() and 0.0 < edge.decay_length < 10.0 * lam.thickness
    fine = FreeEdge(lam, elements_per_ply=8).solve([1e-3, 0.0, 0.0]).interface_stress(H, average=True).traction
    np.testing.assert_allclose(traction, fine, atol=5e-3 * np.abs(fine).max())


# --- delamination and inputs --------------------------------------------------------------


def test_delamination_uses_the_averaged_stress(cfrp):
    lam = Laminate.from_angles(cfrp, STACKS["cross-ply"], 0.125e-3)
    field = FreeEdge(lam).solve(*solve_strains(lam, N=[1e5, 0.0, 0.0]))
    onset = field.delamination(0.125e-3)
    average = field.interface_stress(0.125e-3, average=True)
    np.testing.assert_array_equal(onset.stress.traction, average.traction)
    peel, tnz, ttz = average.traction[1]
    s = cfrp.strength
    # at the mid-plane both plies are 90 deg plies: t23 lies in the edge normal's plane
    mid = (max(peel, 0.0) / s.Zt) ** 2 + (ttz / s.S23) ** 2 + (tnz / s.S13) ** 2
    assert onset.index[1] == pytest.approx(mid, rel=1e-9)
    assert onset.distance == 0.125e-3
    assert onset.strength_ratio[onset.critical_interface] == pytest.approx(onset.strength_ratio.min(), rel=1e-9)
    other = field.delamination(0.125e-3, MaximumStressCriterion())
    assert other.index.shape == (3,) and not np.allclose(other.index, onset.index)


def test_delamination_gives_a_criterion_each_plys_material(cfrp):
    lam = Laminate.from_angles(cfrp, STACKS["cross-ply"], 0.125e-3)
    field = FreeEdge(lam).solve([1e-3, 0.0, 0.0])
    bound = MaximumStrainCriterion(cfrp.elastic, through_thickness=True)
    np.testing.assert_allclose(field.delamination(0.125e-3, MaximumStrainCriterion(through_thickness=True)).index,
                               field.delamination(0.125e-3, bound).index)


def test_tied_interfaces_give_the_lowest(cfrp):
    """The two halves of a symmetric laminate differ by rounding only, whichever way it falls."""
    lam = Laminate.from_angles(cfrp, STACKS["angle-ply"], 0.125e-3)
    onset = FreeEdge(lam).solve([1e-3, 0.0, 0.0]).delamination(0.125e-3)
    for nudge in (-1e-14, 1e-14):
        ratio = onset.strength_ratio * np.array([1.0 + nudge, 1.0, 1.0])
        assert EdgeDelamination(onset.distance, onset.index, ratio, onset.stress).critical_interface == 0


def test_load_scales_the_strength_ratio(cfrp):
    lam = Laminate.from_angles(cfrp, STACKS["angle-ply"], 0.125e-3)
    edge = FreeEdge(lam)
    eps0, kappa = solve_strains(lam, N=[1e5, 0.0, 0.0])
    one, two = (edge.solve(f * eps0, f * kappa).delamination(0.125e-3).strength_ratio for f in (1.0, 2.0))
    np.testing.assert_allclose(one, 2.0 * two, rtol=1e-9)


def test_bad_inputs(cfrp, aluminium):
    lam = Laminate.from_angles(cfrp, [0, 90], H)
    with pytest.raises(TypeError):
        FreeEdge("laminate")
    with pytest.raises(ValueError, match="edge_angle"):
        FreeEdge(lam, np.nan)
    for m in (0, 3, 2.5):
        with pytest.raises(ValueError, match="elements_per_ply"):
            FreeEdge(lam, elements_per_ply=m)
    edge = FreeEdge(lam)
    assert edge.laminate is lam and edge.edge_angle == 0.0
    with pytest.raises(ValueError, match="eps0"):
        edge.solve([1e-3, 0.0])
    with pytest.raises(ValueError, match="kappa"):
        edge.solve([1e-3, 0.0, 0.0], [np.inf, 0.0, 0.0])
    field = edge.solve([1e-3, 0.0, 0.0])
    assert field.edge is edge
    with pytest.raises(ValueError, match="distance"):
        field.stress(-1.0, 0.0)
    with pytest.raises(ValueError, match="distance"):
        field.interface_stress(0.0, average=True)
    with pytest.raises(ValueError):
        field.stress(1.0, 10.0 * H)
    with pytest.raises(ValueError, match="one ply"):
        FreeEdge(Laminate.from_angles(cfrp, [0], H)).solve([1e-3, 0.0, 0.0]).delamination(H)
    bare = MaterialCard("no strength", cfrp.elastic, None)
    with pytest.raises(ValueError, match="strength"):
        FreeEdge(Laminate.from_angles(bare, [0, 90], H)).solve([1e-3, 0.0, 0.0]).delamination(H)
