"""Array exposures (max stress, Tsai-Wu, Hashin, Puck) and the Puck criterion."""

import numpy as np
import pytest

from laminate_constitutive_model import (
    HashinCriterion,
    MaterialStrength,
    MaximumStrainCriterion,
    MaximumStressCriterion,
    PuckCriterion,
    PuckParameters,
    StrengthProperties3D,
    TsaiHillCriterion,
    TsaiWuCriterion,
    create_criterion,
    hashin_exposure,
    hashin_mode_exposures,
    max_strain_exposure,
    max_stress_exposure,
    max_stress_mode_exposures,
    ply_exposure_gradients,
    ply_exposures,
    puck_exposure,
    puck_exposure_gradient,
    tsai_hill_exposure,
    tsai_wu_exposure,
    tsai_wu_exposure_gradient,
)

# S23 is Puck's R_TT^A = Yc / (2 (1 + p_TT)) = 80 MPa, as 1d-fem defaults it.
STRENGTH = StrengthProperties3D(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6, S23=80e6)

# Eight stress states and the exposures 1d-fem's ply_failure module gave for them
# (onedfem.pre_processing.section_integration.ply_failure at 1d-fem main, 2026-11-05).
STATES = np.array([
    [984122.7, 17924732.3, -8224135.7, -26717755.2, -13640123.6, -49582327.7],
    [48114882.1, 80412914.7, -14766195.6, -18614247.0, 14695261.5, 17844350.4],
    [84331399.2, -55828082.7, -877554.7, 20859095.8, -40326436.4, -22880788.1],
    [-1520978191.8, -77372264.4, -55252051.1, -7052733.9, -38023394.4, 13563217.9],
    [125400869.3, -11215856.7, -75502791.3, -16160786.9, -1455028.4, 5665449.3],
    [-1224108612.4, -28665196.6, -29355572.3, -24265117.2, 31826958.7, -40376733.8],
    [-26017364.0, 53063392.0, -17508013.0, -3351058.5, 3313924.3, 3189088.7],
    [-980044661.1, 4568413.8, 40764702.7, -46414340.3, 25781480.6, 5967701.3],
])
ONEDFEM = {
    "max_stress": [0.7083189671428571, 1.608258294, 0.5760919485714285, 1.2674818264999999,
                   0.37751395649999997, 1.0200905103333333, 1.06126784, 0.8167038842500001],
    "tsai_wu": [0.9153280677033443, 1.5684249491130366, 0.5875132875170147, 0.2947332098757811,
                0.37465730484718707, 0.7297296325710227, 0.9693637946224051, 1.7146208743601463],
    "hashin": [0.8437400671981555, 1.4396254137167972, 0.7146253524394122, 1.2674818264999999,
               0.3514436388144457, 1.0200905103333333, 0.8104980420859971, 1.1280355069889592],
    "puck": [0.9372127859787608, 1.695618003134571, 0.703819523637882, 1.2674818264999999,
             0.3463964436902748, 1.0200905103333333, 1.0655632359510905, 1.4787894340311953],
    "puck_angle": [-15.0772024974511, -9.894926906512278, 50.68827730813821, -69.95237005956764,
                   -52.54763317976568, -36.677245861252175, -2.638928698263857, -56.94741397542464],
}
ONEDFEM_MODES = {
    "max_stress_mode": ["t12", "s22t", "t13", "s11c", "s33c", "s11c", "s22t", "s11c"],
    "hashin_mode": ["MT", "MT", "MC", "FC", "MC", "FC", "MT", "MT"],
    "puck_mode": ["IFF-A", "IFF-A", "IFF-C", "FFC", "IFF-C", "FFC", "IFF-A", "IFF-A"],
}


def test_matches_onedfem_reference():
    out = ply_exposures(STATES, STRENGTH, tsai_wu_interaction="tsai-wu")
    for key, expected in ONEDFEM.items():
        assert np.allclose(out[key], expected, rtol=1e-12, atol=0.0), key
    for key, expected in ONEDFEM_MODES.items():
        assert list(out[key]) == expected, key
    assert np.allclose(out["exposure"], np.max([out[k] for k in ("max_stress", "tsai_wu", "hashin", "puck")], axis=0))
    assert np.allclose(out["margin"], 1.0 / out["exposure"] - 1.0)


def test_arrays_keep_their_shape():
    grid = STATES.reshape(2, 4, 6)
    f, mode, angle = puck_exposure(grid, STRENGTH)
    assert f.shape == mode.shape == angle.shape == (2, 4)
    assert np.allclose(f.ravel(), puck_exposure(STATES, STRENGTH)[0])
    with pytest.raises(ValueError):
        puck_exposure(STATES[:, :5], STRENGTH)


@pytest.mark.parametrize("interaction", ["hoffman", "tsai-wu", 0.3])
def test_tsai_wu_is_the_inverse_strength_ratio(interaction):
    criterion = TsaiWuCriterion(interaction)
    f = tsai_wu_exposure(STATES, STRENGTH, interaction)
    for s, fk in zip(STATES, f):
        assert fk == pytest.approx(1.0 / criterion.evaluate(s, STRENGTH).strength_ratio, rel=1e-12)


@pytest.mark.parametrize("through_thickness", [False, True])
def test_max_strain_matches_the_criterion_index(cfrp, through_thickness):
    f, mode = max_strain_exposure(STATES, STRENGTH, cfrp.elastic, through_thickness)
    strain = STATES @ cfrp.elastic.compliance_matrix()
    criterion = MaximumStrainCriterion(cfrp.elastic, through_thickness)
    for s, e, fk, m in zip(STATES, strain, f, mode):
        assert fk == pytest.approx(criterion.evaluate(s, STRENGTH).index, rel=1e-12)
        k = ["11", "22", "33", "23", "13", "12"].index(m[1:3])
        assert m[0] == ("e" if k < 3 else "g")
        assert k >= 3 or m[3] == ("t" if e[k] > 0 else "c")
    assert through_thickness or not any(m.startswith("e33") for m in mode)
    assert np.array_equal(max_strain_exposure(STATES, MaterialStrength(STRENGTH), cfrp.elastic, through_thickness)[0], f)


def test_max_stress_matches_the_criterion_index():
    f, _ = max_stress_exposure(STATES, STRENGTH)
    for s, fk in zip(STATES, f):
        assert fk == pytest.approx(MaximumStressCriterion().evaluate(s, STRENGTH).index, rel=1e-12)


def test_hashin_tension_modes_match_the_3d_criterion():
    """Tension modes are homogeneous quadratics, so the exposure is the square root of the index."""
    f, mode = hashin_exposure(STATES, STRENGTH)
    names = {"FT": "fiber_tension", "MT": "matrix_tension"}
    checked = 0
    for s, fk, mk in zip(STATES, f, mode):
        if mk in names:
            index = HashinCriterion("3d").evaluate(s, STRENGTH).mode_indices[names[mk]]
            assert fk == pytest.approx(np.sqrt(index), rel=1e-12)
            checked += 1
    assert checked >= 3


def test_both_hashin_forms_divide_each_shear_stress_by_its_own_strength():
    """FC-004: the class divided t13 by S12, the array functions by S13."""
    strength = StrengthProperties3D(1500e6, 1200e6, 50e6, 200e6, 70e6, S13=90e6, S23=80e6)
    f = hashin_mode_exposures(STATES, strength)
    for i, s in enumerate(STATES):
        modes = HashinCriterion("3d").evaluate(s, strength).mode_indices
        for key, name in (("FT", "fiber_tension"), ("MT", "matrix_tension")):
            if name in modes:
                assert f[key][i] ** 2 == pytest.approx(modes[name], rel=1e-12)
    assert HashinCriterion("3d").evaluate([0, 0, 0, 0, 90e6, 0], strength).index == pytest.approx(1.0, rel=1e-12)


def test_exposures_scale_linearly_with_load():
    out1 = ply_exposures(STATES, STRENGTH)
    out3 = ply_exposures(3.0 * STATES, STRENGTH)
    for key in ("max_stress", "tsai_wu", "hashin", "puck"):
        assert np.allclose(out3[key], 3.0 * out1[key], rtol=1e-9), key


def test_tsai_hill_is_the_inverse_strength_ratio():
    criterion = TsaiHillCriterion()
    expected = [1.0 / criterion.evaluate(s, STRENGTH).strength_ratio for s in STATES]
    np.testing.assert_allclose(tsai_hill_exposure(STATES, STRENGTH), expected, rtol=1e-12)
    assert tsai_hill_exposure(np.zeros(6), STRENGTH) == 0.0


@pytest.mark.parametrize("modes, governing", [(max_stress_mode_exposures, max_stress_exposure),
                                               (hashin_mode_exposures, hashin_exposure)])
def test_modes_envelope_to_the_exposure(modes, governing):
    out = modes(STATES, STRENGTH)
    f, name = governing(STATES, STRENGTH)
    np.testing.assert_array_equal(np.max(np.stack(list(out.values())), axis=0), f)
    np.testing.assert_array_equal([out[str(m)][k] for k, m in enumerate(name)], f)
    # a mode whose stress has the other sign is inactive
    pairs = (("s11t", "s11c"), ("s22t", "s22c"), ("s33t", "s33c")) if "t12" in out else (
        ("FT", "FC"), ("MT", "MC"))
    for tension, compression in pairs:
        assert np.all(np.minimum(out[tension], out[compression]) == 0.0)


def test_puck_uniaxial_strengths():
    zero = np.zeros(6)
    for k, value, expected_mode in ((0, STRENGTH.Xt, "FFT"), (0, -STRENGTH.Xc, "FFC"), (1, STRENGTH.Yt, "IFF-A")):
        s = zero.copy()
        s[k] = value
        f, mode, _ = puck_exposure(s, STRENGTH)
        assert f == pytest.approx(1.0, rel=1e-12)
        assert mode == expected_mode
    s = zero.copy()
    s[5] = STRENGTH.S12
    assert puck_exposure(s, STRENGTH)[0] == pytest.approx(1.0, rel=1e-12)


def test_puck_plane_stress_mode_b_and_c():
    """Puck's closed forms in plane stress: mode B for small compression, mode C beyond."""
    p = PuckParameters()
    R_TT = p.R_TT(STRENGTH)
    S, Yc = STRENGTH.S12, STRENGTH.Yc
    # mode B: |s2 / t21| <= R_TT / |t21c|, f = (sqrt(t21^2 + (p- s2)^2) + p- s2) / S
    s2, t12 = -20e6, 60e6
    expected = (np.sqrt(t12**2 + (p.p_TL_c * s2) ** 2) + p.p_TL_c * s2) / S
    f, mode, angle = puck_exposure(np.array([0, s2, 0, 0, 0, t12]), STRENGTH)
    assert mode == "IFF-B" and abs(angle) < 0.5
    assert f == pytest.approx(expected, rel=1e-6)
    # mode C under pure transverse compression: f = -s2 / Yc on a plane near 50 degrees
    f, mode, angle = puck_exposure(np.array([0, -Yc, 0, 0, 0, 0]), STRENGTH)
    assert mode == "IFF-C"
    assert f == pytest.approx(1.0, rel=1e-3)
    assert abs(angle) == pytest.approx(np.degrees(np.arccos(np.sqrt(R_TT / Yc))), abs=0.5)


@pytest.mark.parametrize(
    "stress, exposure, plane",
    [([0, 0, 30, -40, 10, 5], 0.929, -56.0), ([0, 4, -38, 46, -33, 20], 0.6746, 72.0),
     ([0, -66, -55, 70, -13, -4], 0.745, 85.0)],
    ids=["one-maximum", "two-maxima", "near-90-degrees"],
)
def test_puck_matches_published_3d_states(stress, exposure, plane):
    """Wirawan et al. (2024), table 3: IM7/8552 exposures and fracture planes from a 1 degree search."""
    im7_8552 = StrengthProperties3D(Xt=2323.5e6, Xc=1200.1e6, Yt=62.3e6, Yc=199.8e6, S12=92.3e6)
    f, _, angle = puck_exposure(1e6 * np.array(stress, float), im7_8552, PuckParameters(0.35, 0.30, 0.30))
    assert f == pytest.approx(exposure, abs=6e-4)
    assert angle == pytest.approx(plane, abs=0.6)


def test_puck_criterion_is_registered():
    criterion = create_criterion("puck")
    assert isinstance(criterion, PuckCriterion)
    result = criterion.evaluate(STATES[3], STRENGTH)
    assert result.index == pytest.approx(ONEDFEM["puck"][3], rel=1e-12)
    assert result.strength_ratio == pytest.approx(1.0 / result.index)
    assert result.mode.value == "fiber_compression"
    assert result.failed
    plane = criterion.evaluate([0.0, STRENGTH.Yt * 0.5, 0.0], STRENGTH)  # plane-stress input
    assert plane.index == pytest.approx(0.5, rel=1e-12)
    assert plane.mode.value == "matrix_tension"
    assert plane.active_modes() == set()


def test_puck_parameters_are_checked():
    with pytest.raises(ValueError):
        PuckParameters(p_TT=1.0)


# --- MaterialStrength: a material's criterion settings travel with its strengths -------

_ST = StrengthProperties3D(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6, S23=60e6)
_PUCK = PuckParameters(0.35, 0.30, 0.27)
_STATES = np.array([[300e6, 10e6, 0, 0, 0, 20e6], [-200e6, -80e6, 5e6, 10e6, 3e6, 40e6],
                    [0, 25e6, -10e6, 15e6, 0, 35e6]])


@pytest.mark.parametrize("interaction", ["tsai-wu", "hoffman", -0.3])
def test_material_strength_gives_the_keyword_results(interaction):
    bundle = MaterialStrength(_ST, interaction, _PUCK)
    a = ply_exposures(_STATES, bundle)
    b = ply_exposures(_STATES, _ST, tsai_wu_interaction=interaction, puck=_PUCK)
    assert a.keys() == b.keys()
    for k in a:
        np.testing.assert_array_equal(a[k], b[k])
    ga = ply_exposure_gradients(_STATES, bundle)
    gb = ply_exposure_gradients(_STATES, _ST, tsai_wu_interaction=interaction, puck=_PUCK)
    for k in ga:
        np.testing.assert_array_equal(ga[k], gb[k])
    np.testing.assert_array_equal(tsai_wu_exposure(_STATES, bundle), tsai_wu_exposure(_STATES, _ST, interaction))
    for x, y in zip(tsai_wu_exposure_gradient(_STATES, bundle), tsai_wu_exposure_gradient(_STATES, _ST, interaction)):
        np.testing.assert_array_equal(x, y)
    for x, y in zip(puck_exposure(_STATES, bundle), puck_exposure(_STATES, _ST, _PUCK)):
        np.testing.assert_array_equal(x, y)
    for x, y in zip(puck_exposure_gradient(_STATES, bundle), puck_exposure_gradient(_STATES, _ST, _PUCK)):
        np.testing.assert_array_equal(x, y)
    for fn in (max_stress_exposure, hashin_exposure):
        for x, y in zip(fn(_STATES, bundle), fn(_STATES, _ST)):
            np.testing.assert_array_equal(x, y)


def test_material_strength_settings_change_the_result():
    """The bundle's settings are used, not the defaults."""
    plain = ply_exposures(_STATES, _ST)
    bundled = ply_exposures(_STATES, MaterialStrength(_ST, "hoffman", _PUCK))
    assert not np.allclose(plain["tsai_wu"], bundled["tsai_wu"])
    assert not np.allclose(plain["puck"], bundled["puck"])


def test_material_strength_refuses_a_conflicting_keyword():
    bundle = MaterialStrength(_ST, "hoffman", _PUCK)
    with pytest.raises(ValueError, match="conflicts"):
        ply_exposures(_STATES, bundle, tsai_wu_interaction=-0.3)
    with pytest.raises(ValueError, match="conflicts"):
        ply_exposure_gradients(_STATES, bundle, puck=PuckParameters(0.2, 0.2, 0.2))
    # the same setting given twice is fine
    ply_exposures(_STATES, bundle, tsai_wu_interaction="hoffman", puck=PuckParameters(0.35, 0.30, 0.27))


def test_material_strength_validates_its_fields():
    with pytest.raises(TypeError):
        MaterialStrength({"Xt": 1.0})
    with pytest.raises(TypeError):
        MaterialStrength(_ST, puck=(0.3, 0.25, 0.25))
    with pytest.raises(ValueError):
        MaterialStrength(_ST, tsai_wu_interaction="not-an-interaction")
    assert MaterialStrength(_ST) == MaterialStrength(_ST, "tsai-wu", PuckParameters())
