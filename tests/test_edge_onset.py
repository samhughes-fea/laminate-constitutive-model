"""Onset of an edge delamination by strength and energy together (R15)."""

import numpy as np
import pytest

from laminate_constitutive_model import (
    DelaminatedEdge,
    ElasticProperties3D,
    FreeEdge,
    HygrothermalProperties,
    HygrothermalState,
    InterlaminarToughness,
    Laminate,
    MaterialCard,
    StrengthProperties3D,
    benzeggagh_kenane,
    coupled_delamination_onset,
)

PSI = 6894.757293168
H = 0.125e-3
STRENGTH = StrengthProperties3D(Xt=1500e6, Xc=1500e6, Yt=40e6, Yc=246e6, S12=68e6)
TOUGH = InterlaminarToughness(150.0, 500.0, 1.5)
ANGLE_PLY = [45, -45, -45, 45]
MIXED = [30, -60, 90, 0]


def _card(strength=STRENGTH):
    """The material of Raju and Crews (1980)."""
    elastic = ElasticProperties3D(E1=20e6 * PSI, E2=2.1e6 * PSI, E3=2.1e6 * PSI, v12=0.21, v13=0.21, v23=0.21,
                                  G12=0.85e6 * PSI, G13=0.85e6 * PSI, G23=0.85e6 * PSI)
    return MaterialCard("graphite/epoxy", elastic, strength, hygrothermal=HygrothermalProperties(0.36e-6, 28.8e-6, 28.8e-6))


def _onset(angles=ANGLE_PLY, interfaces=0, ply=H, strain=1e-3, tough=TOUGH, card=None, **options):
    lam = Laminate.from_angles(card or _card(), angles, ply)
    return coupled_delamination_onset(lam, interfaces, tough, [strain, 0.0, 0.0], closure_length=0.25 * ply, **options)


def _energy_released(lam, k, length, strain, m):
    """Half the opening of the whole delamination against the stress it removes."""
    intact = FreeEdge(lam, elements_per_ply=m).solve(strain)
    crack = DelaminatedEdge(lam, k, length=length, elements_per_ply=m).solve(strain)
    x, w = np.polynomial.legendre.leggauss(24)
    c = 0.5 * (1.0 + x)
    n, weight = length * c**3, 1.5 * length * c**2 * w
    stress = np.array([intact.interface_stress(d).traction[k][::-1] for d in n])
    corner = length * intact.interface_stress(length, average=True).traction[k][::-1] - weight @ stress
    return 0.5 * (np.einsum("i,ij,ij", weight, stress, crack.opening(length - n)[0]) + corner @ crack.opening(length)[0, 0])


def test_energy_condition_is_an_energy_balance():
    # with one toughness for every mode, ratio^2 x (energy released / length) is that toughness
    lam = Laminate.from_angles(_card(), MIXED, H)
    onset = _onset(MIXED, 1, tough=InterlaminarToughness(200.0, 200.0, 1.0), elements_per_ply=8)
    for i in np.flatnonzero((onset.lengths > 0.1 * H) & (onset.lengths < 10.0 * H))[::3]:
        released = _energy_released(lam, 1, onset.lengths[i], [1e-3, 0.0, 0.0], 8) / onset.lengths[i]
        assert onset.energy_ratio[i] ** 2 * released == pytest.approx(200.0, rel=0.01)


def test_onset_meets_both_conditions():
    onset = _onset(MIXED, 1)
    at = np.log(onset.length)
    for curve in (onset.stress_ratio, onset.energy_ratio):
        assert np.exp(np.interp(at, np.log(onset.lengths), np.log(curve))) == pytest.approx(onset.strength_ratio, rel=1e-9)
    assert (np.maximum(onset.stress_ratio, onset.energy_ratio) >= onset.strength_ratio * (1.0 - 1e-12)).all()


def test_thin_plies_are_governed_by_energy():
    # the length is then a multiple of the thickness, and the load goes with thickness^-1/2
    thin, thinner = _onset(ply=1e-5), _onset(ply=1e-6)
    assert thinner.strength_ratio / thin.strength_ratio == pytest.approx(np.sqrt(10.0), rel=1e-6)
    assert thinner.length / 1e-6 == pytest.approx(thin.length / 1e-5, rel=1e-6)
    assert thin.strength_ratio == pytest.approx(thin.energy_ratio.min(), rel=1e-9)
    # a long delamination releases less than the best finite one, so its load is an upper bound
    lam = Laminate.from_angles(_card(), ANGLE_PLY, 1e-5)
    long_one = DelaminatedEdge(lam, 0).solve([1e-3, 0.0, 0.0]).classical_total
    assert thin.strength_ratio < np.sqrt(benzeggagh_kenane(1.0, TOUGH) / long_one)


def test_thick_plies_approach_the_strength_of_the_singularity():
    # the load goes with thickness^-0.17 in the end (Raju and Crews, 1980), from the -0.5 of thin plies
    ply = np.array([1e-4, 1e-3, 1e-2, 3e-2])
    ratio = [_onset(ply=h, elements_per_ply=8).strength_ratio for h in ply]
    slope = np.diff(np.log(ratio)) / np.diff(np.log(ply))
    assert (np.diff(slope) > 0.0).all() and -0.5 < slope[0] and slope[-1] < -0.170


def test_short_delaminations_release_energy_as_the_singularity_says():
    # stress ~ r^-0.170 (Raju and Crews, 1980, fitted over 0.0015 to 0.01 plies) gives G ~ length^(1 - 2 x 0.170)
    edge = DelaminatedEdge(Laminate.from_angles(_card(), ANGLE_PLY, H), 0, length=H, elements_per_ply=16)
    length = np.geomspace(0.0015, 0.01, 4) * H
    G = [edge._with_length(a).solve([1e-3, 0.0, 0.0]).energy_release_rate(a).total[0] for a in length]
    assert np.polyfit(np.log(length), np.log(G), 1)[0] == pytest.approx(1.0 - 2.0 * 0.170, abs=0.05)


def test_load_scales_the_ratio():
    one, two = _onset(MIXED, 1), _onset(MIXED, 1, strain=2e-3)
    assert one.strength_ratio == pytest.approx(2.0 * two.strength_ratio, rel=1e-9)
    assert (one.length, one.mode_ratio) == pytest.approx((two.length, two.mode_ratio), rel=1e-6)


def test_mirror_images_agree():
    lower, upper = (_onset([0, 90, 90, 0], k) for k in (0, 2))
    assert lower.strength_ratio == pytest.approx(upper.strength_ratio, rel=1e-6)
    both = _onset([0, 90, 90, 0], [0, 2])
    assert both.interfaces == (0, 2) and both.strength_ratio > 0.0


def test_unlike_interfaces_pay_their_own_toughness():
    # interface 0 slides and interface 2 mostly opens: one common mode ratio would charge a third too much energy
    angles, pair, tough = [45, -45, 0, 90], (0, 2), InterlaminarToughness(150.0, 500.0, 1.5)
    onset = _onset(angles, pair, tough=tough)
    lam = Laminate.from_angles(_card(), angles, H)
    x, w = np.polynomial.legendre.leggauss(6)
    G = np.zeros((2, 3))
    for a, weight in zip(0.5 * onset.length * (1.0 + x), 0.5 * w):
        rate = DelaminatedEdge(lam, pair, length=a).solve([1e-3, 0.0, 0.0]).energy_release_rate(min(0.25 * H, a))
        G += weight * np.stack([rate.G_I, rate.G_II, rate.G_III], axis=1)
    share = G[:, 1:].sum(axis=1) / G.sum(axis=1)
    assert share[0] - share[1] > 0.3
    assert onset.strength_ratio**2 * G.sum() == pytest.approx(benzeggagh_kenane(share, tough).sum(), rel=0.02)


def test_averaged_stress_is_met_over_a_longer_length():
    point, mean = _onset(), _onset(average=True)
    assert mean.length > point.length and mean.strength_ratio < point.strength_ratio


def test_converges():
    coarse, fine = (_onset(MIXED, 1, elements_per_ply=m) for m in (4, 8))
    assert coarse.strength_ratio == pytest.approx(fine.strength_ratio, rel=5e-3)
    assert coarse.length == pytest.approx(fine.length, rel=0.02)


def test_cooling_alone_can_start_one():
    onset = _onset(strain=0.0, state=HygrothermalState(delta_temperature=-100.0))
    assert np.isfinite(onset.strength_ratio) and onset.mode_ratio > 0.99


def test_compressed_interface_is_flagged():
    # the mid-plane of this laminate is pulled apart in tension, so compression presses it together
    pulled, pressed = (_onset([35, -35, 0, 90, 90, 0, -35, 35], 3, strain=e) for e in (1e-3, -1e-3))
    assert np.isfinite(pulled.strength_ratio) and not pulled.overlap
    assert np.isinf(pressed.strength_ratio) or pressed.overlap


def test_nothing_starts_without_an_edge_field():
    for angles, strain in (([30, 30], 1e-3), (ANGLE_PLY, 0.0)):
        onset = _onset(angles, 0, strain=strain)
        assert np.isinf(onset.strength_ratio) and np.isnan(onset.length) and np.isnan(onset.mode_ratio)


def test_bad_input_is_rejected():
    with pytest.raises(ValueError, match="strength"):
        _onset(card=_card(None))
    with pytest.raises(ValueError, match="closure_length"):
        coupled_delamination_onset(Laminate.from_angles(_card(), ANGLE_PLY, H), 0, TOUGH, [1e-3, 0.0, 0.0], closure_length=0.0)
    with pytest.raises(RuntimeError, match="elements_per_ply"):
        _onset(ply=0.1)
