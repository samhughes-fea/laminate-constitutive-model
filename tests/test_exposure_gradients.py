"""Stress gradients of the array exposures, checked against central differences."""

import numpy as np
import pytest

from laminate_constitutive_model import (
    GRADIENT_CRITERIA,
    StrengthProperties3D,
    max_strain_exposure,
    max_strain_exposure_gradient,
    max_stress_exposure,
    max_stress_exposure_gradient,
    ply_exposure_gradients,
    tsai_wu_exposure,
    tsai_wu_exposure_gradient,
)

STRENGTH = StrengthProperties3D(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6, S23=80e6,
                                Zt=55e6, Zc=210e6, S13=75e6)
SCALE = np.array([1000e6, 60e6, 60e6, 40e6, 40e6, 50e6])


def _random_states(seed, n=200):
    rng = np.random.default_rng(seed)
    return rng.uniform(-1.0, 1.0, (n, 6)) * SCALE


def _central_difference(fun, s, rel=1e-6):
    s = np.asarray(s, dtype=float)
    g = np.zeros(s.shape)
    for i in range(6):
        h = rel * SCALE[i]
        e = np.zeros(6)
        e[i] = h
        g[..., i] = (fun(s + e) - fun(s - e)) / (2 * h)
    return g


@pytest.mark.parametrize("interaction", ["hoffman", "tsai-wu", -0.3])
def test_tsai_wu_gradient_matches_central_differences(interaction):
    states = _random_states(1)
    f, g = tsai_wu_exposure_gradient(states, STRENGTH, interaction)
    assert np.array_equal(f, tsai_wu_exposure(states, STRENGTH, interaction))
    fd = _central_difference(lambda s: tsai_wu_exposure(s, STRENGTH, interaction), states)
    scale = np.abs(g).max(axis=-1, keepdims=True)
    assert np.max(np.abs(g - fd) / scale) < 1e-7


def test_tsai_wu_gradient_covers_every_sign_case():
    # every sign pattern of the three normal stresses, each with shear
    signs = np.array(np.meshgrid([-1, 1], [-1, 1], [-1, 1])).reshape(3, -1).T
    states = np.hstack([signs * [400e6, 30e6, 30e6], np.tile([10e6, -15e6, 20e6], (8, 1))])
    f, g = tsai_wu_exposure_gradient(states, STRENGTH)
    fd = _central_difference(lambda s: tsai_wu_exposure(s, STRENGTH), states)
    assert np.max(np.abs(g - fd) / np.abs(g).max(axis=-1, keepdims=True)) < 1e-7


def test_max_stress_gradient_matches_central_differences():
    states = _random_states(2)
    f, g, mode = max_stress_exposure_gradient(states, STRENGTH)
    f_ref, mode_ref = max_stress_exposure(states, STRENGTH)
    assert np.array_equal(f, f_ref) and np.array_equal(mode, mode_ref)
    gap = ply_exposure_gradients(states, STRENGTH, ["max_stress"])["max_stress_mode_gap"]
    smooth = gap > 1e-3  # central differences straddle a switch only inside the gap
    assert smooth.sum() > 150
    fd = _central_difference(lambda s: max_stress_exposure(s, STRENGTH)[0], states[smooth])
    assert np.max(np.abs(g[smooth] - fd) / np.abs(g[smooth]).max(axis=-1, keepdims=True)) < 1e-7


@pytest.mark.parametrize("through_thickness", [False, True])
def test_max_strain_gradient_matches_central_differences(cfrp, through_thickness):
    args = (STRENGTH, cfrp.elastic, through_thickness)
    states = _random_states(5)
    f, g, mode = max_strain_exposure_gradient(states, *args)
    f_ref, mode_ref = max_strain_exposure(states, *args)
    assert np.array_equal(f, f_ref) and np.array_equal(mode, mode_ref)
    assert np.allclose(np.einsum("ni,ni->n", g, states), f, rtol=1e-12, atol=0.0)  # Euler's identity
    # leave out the states where a difference of 1e-6 of the scale changes the governing strain
    steps = 1e-6 * np.vstack([np.diag(SCALE), -np.diag(SCALE)])
    smooth = np.all([max_strain_exposure(states + d, *args)[1] == mode for d in steps], axis=0)
    assert smooth.sum() > 190
    fd = _central_difference(lambda s: max_strain_exposure(s, *args)[0], states[smooth])
    assert np.max(np.abs(g[smooth] - fd) / np.abs(g[smooth]).max(axis=-1, keepdims=True)) < 1e-7
    f0, g0, _ = max_strain_exposure_gradient(np.zeros((2, 6)), *args)
    assert not f0.any() and not g0.any()


@pytest.mark.parametrize("mode, stress, index, slope", [
    ("s11t", [900e6, 0, 0, 0, 0, 0], 0, 1 / 1500e6),
    ("s11c", [-900e6, 0, 0, 0, 0, 0], 0, -1 / 1200e6),
    ("s22t", [0, 40e6, 0, 0, 0, 0], 1, 1 / 50e6),
    ("s22c", [0, -40e6, 0, 0, 0, 0], 1, -1 / 200e6),
    ("s33t", [0, 0, 40e6, 0, 0, 0], 2, 1 / 55e6),
    ("s33c", [0, 0, -40e6, 0, 0, 0], 2, -1 / 210e6),
    ("t23", [0, 0, 0, -40e6, 0, 0], 3, -1 / 80e6),
    ("t13", [0, 0, 0, 0, 40e6, 0], 4, 1 / 75e6),
    ("t12", [0, 0, 0, 0, 0, -40e6], 5, -1 / 70e6),
])
def test_max_stress_gradient_of_each_mode(mode, stress, index, slope):
    _, g, m = max_stress_exposure_gradient(stress, STRENGTH)
    expected = np.zeros(6)
    expected[index] = slope
    assert str(m) == mode
    assert np.allclose(g, expected, rtol=1e-15, atol=0.0)


@pytest.mark.parametrize("criterion", GRADIENT_CRITERIA)
def test_euler_identity(criterion):
    # exposures are degree-one homogeneous in the stress, so g . s = f
    states = _random_states(3)
    out = ply_exposure_gradients(states, STRENGTH, [criterion])
    lhs = np.einsum("...i,...i->...", out[criterion + "_gradient"], states)
    assert np.allclose(lhs, out[criterion], rtol=1e-12, atol=0.0)


def test_zero_state_has_zero_gradient():
    out = ply_exposure_gradients(np.zeros((2, 6)), STRENGTH)
    for c in GRADIENT_CRITERIA:
        assert np.array_equal(out[c], [0.0, 0.0])
        assert np.array_equal(out[c + "_gradient"], np.zeros((2, 6)))
    assert np.all(np.isinf(out["max_stress_mode_gap"]))


def test_gradients_keep_the_array_shape():
    states = _random_states(4, 24).reshape(2, 3, 4, 6)
    out = ply_exposure_gradients(states, STRENGTH)
    for c in GRADIENT_CRITERIA:
        assert out[c].shape == (2, 3, 4)
        assert out[c + "_gradient"].shape == (2, 3, 4, 6)
    assert out["max_stress_mode"].shape == out["max_stress_mode_gap"].shape == (2, 3, 4)
    flat = ply_exposure_gradients(states.reshape(-1, 6), STRENGTH)
    assert np.array_equal(out["tsai_wu_gradient"].reshape(-1, 6), flat["tsai_wu_gradient"])


def test_mode_gap_detects_a_tie():
    # s2 / Yt = t12 / S12 = 0.5: the two ratios tie
    out = ply_exposure_gradients([[0, 25e6, 0, 0, 0, 35e6], [0, 25e6, 0, 0, 0, 7e6]], STRENGTH, ["max_stress"])
    assert out["max_stress_mode_gap"][0] == 0.0
    assert np.isclose(out["max_stress_mode_gap"][1], 0.8)


def test_unknown_criterion_is_refused():
    with pytest.raises(ValueError, match="no exposure gradient"):
        ply_exposure_gradients([0, 1e6, 0, 0, 0, 0], STRENGTH, ["nope"])


# --- Hashin and Puck ---------------------------------------------------------------------

from laminate_constitutive_model import (  # noqa: E402
    PuckParameters,
    hashin_exposure,
    hashin_exposure_gradient,
    puck_exposure,
    puck_exposure_gradient,
)


def test_hashin_gradient_matches_central_differences_within_a_mode():
    states = _random_states(5, 400)
    f, g, mode = hashin_exposure_gradient(states, STRENGTH)
    f_ref, mode_ref = hashin_exposure(states, STRENGTH)
    assert np.array_equal(f, f_ref) and np.array_equal(mode, mode_ref)
    gap = ply_exposure_gradients(states, STRENGTH, ["hashin"])["hashin_mode_gap"]
    smooth = gap > 1e-3
    assert set(mode[smooth]) == {"FT", "FC", "MT", "MC"}
    fd = _central_difference(lambda s: hashin_exposure(s, STRENGTH)[0], states[smooth])
    assert np.max(np.abs(g[smooth] - fd) / np.abs(g[smooth]).max(axis=-1, keepdims=True)) < 1e-7


@pytest.mark.parametrize("stress, mode", [
    ([900e6, 10e6, 5e6, 3e6, 20e6, 30e6], "FT"),
    ([-900e6, 10e6, 5e6, 3e6, 20e6, 30e6], "FC"),
    ([10e6, 30e6, 10e6, 15e6, 20e6, 30e6], "MT"),
    ([-10e6, -100e6, -40e6, 15e6, 20e6, 30e6], "MC"),
])
def test_hashin_gradient_of_each_mode(stress, mode):
    f, g, m = hashin_exposure_gradient(stress, STRENGTH)
    assert str(m) == mode
    fd = _central_difference(lambda s: hashin_exposure(s, STRENGTH)[0], np.array(stress))
    assert np.max(np.abs(g - fd)) / np.abs(g).max() < 1e-7


def test_hashin_gap_flags_the_fibre_sign_switch():
    # fibre tension governed by longitudinal shear, s1 just above zero: the value jumps
    # to the compression branch when s1 changes sign
    out = ply_exposure_gradients([[1e3, 0, 0, 0, 0, 65e6]], STRENGTH, ["hashin"])
    assert out["hashin_mode"][0] == "FT"
    assert out["hashin_mode_gap"][0] < 1e-5


@pytest.mark.parametrize("puck", [PuckParameters(), PuckParameters(0.35, 0.30, 0.30)])
def test_puck_gradient_matches_central_differences(puck):
    states = _random_states(6, 200)
    f, g, mode, angle = puck_exposure_gradient(states, STRENGTH, puck)
    f_grid, mode_grid, angle_grid = puck_exposure(states, STRENGTH, puck)
    # the refined angle only raises the exposure, and only slightly
    assert np.all(f >= f_grid - 1e-14) and np.max((f - f_grid) / f_grid) < 1e-6
    gap = ply_exposure_gradients(states, STRENGTH, ["puck"], puck=puck)["puck_mode_gap"]
    smooth = gap > 1e-2
    assert smooth.sum() > 100
    assert {"FFT", "FFC", "IFF-A", "IFF-C"} <= set(mode[smooth])
    fd = _central_difference(lambda s: puck_exposure_gradient(s, STRENGTH, puck)[0], states[smooth])
    err = np.abs(g[smooth] - fd) / np.abs(g[smooth]).max(axis=-1, keepdims=True)
    assert np.max(err) < 1e-6  # about 2e-4 without the Newton refinement of the angle


def test_puck_iff_gradient_at_fixed_angle_is_exact():
    # the closed-form partials at a fixed plane, against central differences
    from laminate_constitutive_model.laminate_ply_exposure import _puck_iff, _puck_iff_gradient

    states = _random_states(7, 100)
    theta = np.radians(np.random.default_rng(8).uniform(-90, 90, 100))
    puck = PuckParameters()

    def iff(s):
        return _puck_iff(*np.moveaxis(s, -1, 0)[1:], STRENGTH, puck, theta)

    _, g, _ = _puck_iff_gradient(*np.moveaxis(states, -1, 0)[1:], STRENGTH, puck, theta)
    fd = _central_difference(iff, states)
    assert np.max(np.abs(g - fd) / np.abs(g).max(axis=-1, keepdims=True)) < 1e-7


@pytest.mark.parametrize("criterion", ["hashin", "puck"])
def test_euler_identity_hashin_puck(criterion):
    states = _random_states(9)
    out = ply_exposure_gradients(states, STRENGTH, [criterion])
    lhs = np.einsum("...i,...i->...", out[criterion + "_gradient"], states)
    assert np.allclose(lhs, out[criterion], rtol=1e-9, atol=0.0)


def test_puck_uniaxial_gradients():
    _, g, _, _ = puck_exposure_gradient([0, 25e6, 0, 0, 0, 0], STRENGTH)
    assert np.allclose(g, [0, 1 / 50e6, 0, 0, 0, 0], rtol=1e-6, atol=1e-15)
    # pure in-plane shear sits on the sign switch of the action-plane normal stress:
    # the gradient is the tensile side's, and the gap says so
    out = ply_exposure_gradients([[0, 0, 0, 0, 0, 35e6]], STRENGTH, ["puck"])
    assert np.isclose(out["puck_gradient"][0, 5], 1 / 70e6, rtol=1e-6)
    assert out["puck_mode_gap"][0] == 0.0
