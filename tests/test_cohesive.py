"""Cohesive law of a ply interface (R18)."""

import numpy as np
import pytest

from laminate_constitutive_model import (
    CohesiveLaw,
    DelaminationOnsetCriterion,
    InterlaminarToughness,
    StrengthProperties3D,
    benzeggagh_kenane,
)

# G_Ic, G_IIc [J/m^2], eta: Harper and Hallett (2015), Camanho and Davila (2002), and an exponent below 1.
TOUGHNESS = {
    "harper": InterlaminarToughness(212.5, 1150.0, 1.12),
    "camanho": InterlaminarToughness(240.0, 740.0, 2.1),
    "below one": InterlaminarToughness(200.0, 900.0, 0.8),
}
ZT, S, K = 45e6, 75e6, 1e14
RATIOS = np.linspace(0.0, 1.0, 11)


@pytest.fixture(params=sorted(TOUGHNESS))
def law(request):
    return CohesiveLaw(TOUGHNESS[request.param], ZT, S, K)


def _direction(law, ratio, angle=0.6):
    """Unit separation whose energy has the given share of shear, sliding at an angle in the plane."""
    shear, opening = np.sqrt(ratio / law.shear_stiffness), np.sqrt((1.0 - ratio) / law.stiffness)
    u = np.array([shear * np.cos(angle), shear * np.sin(angle), opening])
    return u / np.linalg.norm(u)


def _work(traction, separation):
    return np.sum(0.5 * (traction[1:] + traction[:-1]) * np.diff(separation, axis=0))


def _follow(law, path):
    """Tractions and damage along a path, handing the damage on from point to point."""
    damage, tractions, history = 0.0, [], []
    for delta in path:
        r = law.evaluate(delta, damage)
        damage = r.damage
        tractions.append(r.traction)
        history.append(float(damage))
    return np.array(tractions), np.array(history)


# --- energy and shape -------------------------------------------------------------------


@pytest.mark.parametrize("ratio", RATIOS)
def test_enclosed_energy_is_the_toughness(law, ratio):
    onset, failure = law.separations(ratio)
    lengths = np.concatenate([[0.0], np.linspace(onset, failure, 2001)])
    path = lengths[:, None] * _direction(law, ratio)
    r = law.evaluate(path)
    assert _work(r.traction, path) == pytest.approx(benzeggagh_kenane(ratio, law.toughness), rel=1e-12)
    np.testing.assert_allclose(r.mode_ratio[1:], ratio, atol=1e-14)
    np.testing.assert_allclose(r.damage[[0, 1, -1]], [0.0, 0.0, 1.0], atol=1e-12)


def test_pure_modes_match_harper_and_hallett():
    """Table 1: the strengths, the toughnesses and the separations 2G/sigma they give."""
    law = CohesiveLaw(TOUGHNESS["harper"], ZT, S, K)
    onset, failure = law.separations([0.0, 1.0])
    np.testing.assert_allclose(failure, [2 * 212.5 / 45e6, 2 * 1150.0 / 75e6], rtol=1e-12)
    np.testing.assert_allclose(onset, [45e6 / K, 75e6 / law.shear_stiffness], rtol=1e-12)
    peak = law.evaluate([[0.0, 0.0, onset[0]], [onset[1], 0.0, 0.0], [0.0, onset[1], 0.0]])
    np.testing.assert_allclose(peak.traction, np.diag([1.0, 1.0, 1.0])[[2, 0, 1]] * [75e6, 75e6, 45e6], atol=1e-6)
    np.testing.assert_allclose(peak.damage, 0.0, atol=1e-12)


def test_onset_is_the_quadratic_criterion(law):
    """Damage starts where the package's own delamination criterion reaches 1."""
    strengths = StrengthProperties3D(Xt=1e9, Xc=1e9, Yt=1e8, Yc=1e8, S12=1e8, Zt=ZT, S13=S, S23=S)
    criterion = DelaminationOnsetCriterion()
    for ratio in RATIOS:
        traction = law.evaluate(law.separations(ratio)[0] * _direction(law, ratio) * (1 - 1e-12)).traction
        stress = np.array([0.0, 0.0, traction[2], traction[1], traction[0], 0.0])
        assert criterion.evaluate(stress, strengths).index == pytest.approx(1.0, rel=1e-9)


def test_softening_is_linear_and_isotropic_in_the_plane(law):
    onset, failure = law.separations(0.4)
    lengths = np.linspace(onset, failure, 9)
    size = [np.linalg.norm(law.evaluate(lengths[:, None] * _direction(law, 0.4, a)).traction, axis=1) for a in (0.0, 2.0)]
    np.testing.assert_allclose(size[0], size[0][0] * np.linspace(1.0, 0.0, 9), atol=1e-6 * ZT)
    np.testing.assert_allclose(size[1], size[0], atol=1e-6 * ZT)


# --- history ----------------------------------------------------------------------------


def test_unloading_returns_to_the_origin(law):
    direction = _direction(law, 0.3)
    onset, failure = law.separations(0.3)
    far = law.evaluate(0.5 * (onset + failure) * direction)
    back = law.evaluate(0.25 * (onset + failure) * direction, far.damage)
    np.testing.assert_allclose(back.traction, 0.5 * far.traction, rtol=1e-12)
    assert back.damage == far.damage


def test_damage_never_falls_on_a_random_path(law):
    rng = np.random.default_rng(3)
    path = np.cumsum(rng.normal(0.0, 0.7e-6, (400, 3)), axis=0)
    _, damage = _follow(law, path)
    assert np.all(np.diff(damage) >= 0.0) and 0.0 < damage[-1] <= 1.0


@pytest.mark.parametrize("reached", [0.5, 0.9, 0.97])
def test_switching_pure_modes_costs_the_weighted_toughness(law, reached):
    """Open to a damage, close, then slide to separation (R18.9)."""
    fraction = float(np.divide(*law.separations(0.0)))
    share = fraction * reached / (1.0 - reached * (1.0 - fraction))
    opened = law.separations(0.0)[0] / (1.0 - reached * (1.0 - fraction))
    resumes = law.separations(1.0)[0] / (1.0 - reached * (1.0 - fraction))
    path = np.concatenate([
        np.outer([0.0, law.separations(0.0)[0], opened, 0.0], [0.0, 0.0, 1.0]),
        np.outer([resumes, law.separations(1.0)[1]], [1.0, 0.0, 0.0]),
    ])
    traction, damage = _follow(law, path)
    assert damage[2] == pytest.approx(reached, rel=1e-12) and damage[-1] == pytest.approx(1.0)
    expected = law.toughness.G_Ic * share + law.toughness.G_IIc * (1.0 - share)
    assert _work(traction, path) == pytest.approx(expected, rel=1e-10)


def test_passing_through_a_mixed_ratio_misses_the_weighted_toughness():
    """The limit stated in R18: opened first, then at B = 0.61, 27 % more energy than the weighted mean."""
    law = CohesiveLaw(TOUGHNESS["harper"], ZT, S, K)
    first, then, reached = 0.0, 0.61, 0.9804503
    path, costs = [np.zeros(3)], []
    for ratio in (first, then):
        onset, failure = law.separations(ratio)
        fraction = onset / failure
        resumes = onset / (1.0 - reached * (1.0 - fraction))
        ends = [onset, resumes, 0.0] if ratio == first else [resumes, failure]
        path.extend(length * _direction(law, ratio) for length in ends)
        costs.append((benzeggagh_kenane(ratio, law.toughness), fraction * reached / (1.0 - reached * (1.0 - fraction))))
    traction, damage = _follow(law, np.array(path))
    assert damage[-1] == pytest.approx(1.0)
    weighted = costs[0][0] * costs[0][1] + costs[1][0] * (1.0 - costs[0][1])
    assert _work(traction, np.array(path)) / weighted == pytest.approx(1.266, abs=1e-3)


def test_changing_the_mix_never_returns_energy(law):
    """Rate of work less rate of stored energy, on paths that turn through every mode ratio."""
    ratio = np.linspace(0.0, 1.0, 3001)
    for order in (ratio, ratio[::-1]):
        onset, failure = law.separations(order)
        size = onset + np.linspace(0.0, 1.0, order.size) * (failure - onset)
        path = np.vstack([np.zeros(3), size[:, None] * np.array([_direction(law, b) for b in order])])
        traction, damage = _follow(law, path)
        stored = 0.5 * np.sum(traction * path, axis=1)
        spent = np.sum(0.5 * (traction[1:] + traction[:-1]) * np.diff(path, axis=0), axis=1) - np.diff(stored)
        assert spent.min() >= -1e-12 * law.toughness.G_Ic
        assert np.all(np.diff(damage) >= 0.0)


# --- compression ------------------------------------------------------------------------


def test_compression_is_elastic_even_when_separated(law):
    r = law.evaluate([0.0, 0.0, -5e-6], [0.0, 0.4, 1.0])
    np.testing.assert_allclose(r.traction[:, 2], -5e-6 * K)
    np.testing.assert_array_equal(r.damage, [0.0, 0.4, 1.0])
    np.testing.assert_allclose(r.tangent[:, 2, 2], K)


def test_compression_does_not_change_the_shear(law):
    slide = 0.5 * np.sum(law.separations(1.0))
    free, pressed = law.evaluate([[slide, 0.0, 0.0], [slide, 0.0, -5e-6]]).traction
    assert free[0] == pressed[0] > 0.0


# --- tangent ----------------------------------------------------------------------------


def test_tangent_matches_central_differences(law):
    rng = np.random.default_rng(0)
    delta = rng.uniform(-1.0, 1.0, (2000, 3)) * [12e-6, 12e-6, 8e-6]
    before = rng.uniform(0.0, 0.99, 2000) * (rng.random(2000) < 0.5)
    r, h = law.evaluate(delta, before), 1e-12
    numeric = np.stack([(law.evaluate(delta + h * e, before).traction - law.evaluate(delta - h * e, before).traction)
                        / (2.0 * h) for e in np.eye(3)], axis=-1)
    assert np.mean((r.damage > before) & (r.damage < 1.0)) > 0.2
    np.testing.assert_allclose(r.tangent, numeric, atol=1e-7 * K, rtol=0.0)


def test_separated_and_sound_tangents(law):
    r = law.evaluate([[0.0, 0.0, 0.0], [0.0, 0.0, 1e-3]])
    np.testing.assert_allclose(r.tangent[0], np.diag([law.shear_stiffness, law.shear_stiffness, K]))
    np.testing.assert_array_equal(r.tangent[1], 0.0)
    np.testing.assert_array_equal(r.traction, 0.0)


# --- arrays and input -------------------------------------------------------------------


def test_arrays_match_single_points(law):
    delta = np.random.default_rng(1).uniform(-8e-6, 8e-6, (2, 3, 3))
    before = np.array([0.0, 0.5, 0.95])
    r = law.evaluate(delta, before)
    assert (r.traction.shape, r.damage.shape, r.tangent.shape, r.mode_ratio.shape) == ((2, 3, 3), (2, 3), (2, 3, 3, 3), (2, 3))
    for i in np.ndindex(2, 3):
        one = law.evaluate(delta[i], before[i[1]])
        for name in ("traction", "damage", "tangent", "mode_ratio"):
            np.testing.assert_array_equal(getattr(one, name), getattr(r, name)[i])


def test_input_is_not_changed(law):
    delta, before = np.array([[1e-6, 0.0, -1e-6]]), np.array([0.2])
    copies = delta.copy(), before.copy()
    law.evaluate(delta, before).damage[...] = 0.7
    np.testing.assert_array_equal(delta, copies[0])
    np.testing.assert_array_equal(before, copies[1])


def test_bad_input_is_rejected():
    tough = TOUGHNESS["harper"]
    with pytest.raises(TypeError, match="InterlaminarToughness"):
        CohesiveLaw((212.5, 1150.0, 1.12), ZT, S, K)
    for values in ((0.0, S, K), (ZT, -1.0, K), (ZT, S, np.inf), (np.nan, S, K)):
        with pytest.raises(ValueError, match="finite and positive"):
            CohesiveLaw(tough, *values)
    law = CohesiveLaw(tough, ZT, S, K)
    for delta in (1e-6, [1e-6, 0.0], np.zeros((3, 2))):
        with pytest.raises(ValueError, match="3 components"):
            law.evaluate(delta)
    with pytest.raises(ValueError, match="finite"):
        law.evaluate([np.nan, 0.0, 0.0])
    for damage in (-0.1, 1.1, np.nan):
        with pytest.raises(ValueError, match="damage"):
            law.evaluate([0.0, 0.0, 0.0], damage)
    with pytest.raises(ValueError, match="mode_ratio"):
        law.separations(1.5)


def test_stiffness_must_leave_room_to_soften():
    tough = InterlaminarToughness(200.0, 200.0, 1.0)
    least = ZT**2 / (2.0 * 200.0)
    with pytest.raises(ValueError, match="stiffness is too low"):
        CohesiveLaw(tough, ZT, S, 0.999 * least)
    CohesiveLaw(tough, ZT, S, 1.001 * least)
