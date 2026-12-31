import numpy as np
import pytest

from laminate_constitutive_model import (
    AnisotropicProperties3D,
    DelaminationOnsetCriterion,
    ElasticProperties3D,
    FailureMode,
    HashinCriterion,
    MaximumStrainCriterion,
    MaximumStressCriterion,
    StrengthProperties3D,
    TsaiHillCriterion,
    TsaiWuCriterion,
    create_criterion,
    hashin_mode_exposures,
    stress_rotation_3d,
)

S = StrengthProperties3D(Xt=1500e6, Xc=1200e6, Yt=40e6, Yc=200e6, S12=70e6, Zt=45e6, Zc=210e6, S13=75e6, S23=50e6)
# different constants in every direction, so that a swapped modulus shows
E = ElasticProperties3D(E1=140e9, E2=10e9, E3=9e9, v12=0.3, v23=0.4, v13=0.28, G12=5e9, G23=3.4e9, G13=4.5e9)
ALL = [MaximumStressCriterion(), MaximumStrainCriterion(E), TsaiHillCriterion(), TsaiWuCriterion(), HashinCriterion("2d"), HashinCriterion("3d")]


def voigt(s1=0.0, s2=0.0, s3=0.0, t23=0.0, t13=0.0, t12=0.0):
    return np.array([s1, s2, s3, t23, t13, t12])


@pytest.mark.parametrize("criterion", ALL, ids=lambda c: c.name)
@pytest.mark.parametrize(
    "stress",
    [voigt(s1=1500e6), voigt(s1=-1200e6), voigt(s2=40e6), voigt(s2=-200e6), voigt(t12=70e6)],
    ids=["Xt", "Xc", "Yt", "Yc", "S12"],
)
def test_uniaxial_strengths_give_unit_index(criterion, stress):
    result = criterion.evaluate(stress, S)
    assert result.index == pytest.approx(1.0, rel=1e-9)
    assert result.strength_ratio == pytest.approx(1.0, rel=1e-9)
    assert result.failed


@pytest.mark.parametrize("criterion", ALL, ids=lambda c: c.name)
def test_strength_ratio_scales_to_failure_surface(criterion):
    stress = voigt(s1=300e6, s2=12e6, t12=-25e6, t13=5e6)
    result = criterion.evaluate(stress, S)
    at_failure = criterion.evaluate(result.strength_ratio * stress, S)
    assert at_failure.index == pytest.approx(1.0, rel=1e-8)
    assert not result.failed


def test_hoffman_interaction_coefficient():
    F, FF = TsaiWuCriterion("hoffman").coefficients(S)
    assert FF[0, 1] == pytest.approx(-0.5 * (1 / (S.Xt * S.Xc) + 1 / (S.Yt * S.Yc) - 1 / (S.Zt * S.Zc)))
    plane = StrengthProperties3D(1500e6, 1200e6, 40e6, 200e6, 70e6)
    _, FF_plane = TsaiWuCriterion("hoffman").coefficients(plane)
    assert FF_plane[0, 1] == pytest.approx(-1.0 / (2 * plane.Xt * plane.Xc))
    _, FF_tw = TsaiWuCriterion("tsai-wu").coefficients(plane)
    assert FF_tw[0, 1] == pytest.approx(-0.5 / np.sqrt(plane.Xt * plane.Xc * plane.Yt * plane.Yc))
    with pytest.raises(ValueError):
        TsaiWuCriterion("bogus")


def test_tsai_hill_reduces_to_plane_stress_form():
    s1, s2, t12 = 500e6, 15e6, 30e6
    expected = (s1 / S.Xt) ** 2 - s1 * s2 / S.Xt**2 + (s2 / S.Yt) ** 2 + (t12 / S.S12) ** 2
    plane = StrengthProperties3D(S.Xt, S.Xc, S.Yt, S.Yc, S.S12)
    assert TsaiHillCriterion().evaluate([s1, s2, t12], plane).index == pytest.approx(expected)


def test_hoffman_strength_ratio_is_conservative_on_an_open_surface():
    """FC-005: where the quadratic term is negative the ratio is 1 / b, below the load factor to index 1."""
    strength = StrengthProperties3D(1500e6, 1500e6, 40e6, 246e6, 68e6, Zt=48e6, Zc=295e6, S23=40e6)
    criterion = TsaiWuCriterion("hoffman")
    stress = voigt(s1=830e6, s2=110e6, t12=20e6)
    F, FF = criterion.coefficients(strength)
    a, b = stress @ FF @ stress, F @ stress
    exact = 2.0 / (b + np.sqrt(b * b + 4.0 * a))
    ratio = criterion.evaluate(stress, strength).strength_ratio
    assert a < 0.0 and criterion.evaluate(exact * stress, strength).index == pytest.approx(1.0, rel=1e-12)
    assert ratio == pytest.approx(1.0 / b, rel=1e-12) and ratio < exact


def test_hashin_mode_identification():
    h3 = HashinCriterion("3d")
    assert h3.evaluate(voigt(s1=1600e6), S).mode is FailureMode.FIBER_TENSION
    assert h3.evaluate(voigt(s1=-1300e6), S).mode is FailureMode.FIBER_COMPRESSION
    assert h3.evaluate(voigt(s2=45e6), S).mode is FailureMode.MATRIX_TENSION
    assert h3.evaluate(voigt(s2=-220e6), S).mode is FailureMode.MATRIX_COMPRESSION
    delam = h3.evaluate(voigt(t13=60e6, t23=35e6), S)
    assert delam.mode_indices["delamination"] == pytest.approx((60 / 75) ** 2 + (35 / 50) ** 2)
    assert h3.evaluate(voigt(s3=45e6), S).mode_indices["delamination"] == pytest.approx(1.0)


def test_hashin_2d_matrix_compression_formula():
    s2, t12 = -120e6, 30e6
    expected = (s2 / (2 * S.S23)) ** 2 + ((S.Yc / (2 * S.S23)) ** 2 - 1) * s2 / S.Yc + (t12 / S.S12) ** 2
    result = HashinCriterion("2d").evaluate(voigt(s2=s2, t12=t12), S)
    assert result.mode_indices["matrix_compression"] == pytest.approx(expected)
    # With s1 = 0 the fibre-tension mode (shear-driven) governs here.
    assert result.mode is FailureMode.FIBER_TENSION


def test_max_stress_reports_governing_mode():
    result = MaximumStressCriterion().evaluate(voigt(s1=100e6, s2=30e6, t12=10e6), S)
    assert result.mode is FailureMode.MATRIX_TENSION
    assert result.index == pytest.approx(0.75)


def test_plane_stress_input_and_factory():
    assert create_criterion("tsai_wu").evaluate([0.0, 0.0, 0.0], S).index == 0.0
    assert create_criterion("hashin_2d").name == "Hashin2D"
    with pytest.raises(KeyError):
        create_criterion("nope")
    with pytest.raises(ValueError):
        MaximumStressCriterion().evaluate([1.0, 2.0], S)


def test_delamination_onset_ignores_compression_by_default():
    shear = (30 / 75) ** 2 + (20 / 50) ** 2
    opening = DelaminationOnsetCriterion().evaluate(voigt(s3=22.5e6, t13=30e6, t23=20e6), S)
    assert opening.index == pytest.approx(0.25 + shear)
    closing = DelaminationOnsetCriterion().evaluate(voigt(s3=-105e6, t13=30e6, t23=20e6), S)
    assert closing.index == pytest.approx(shear)
    weighted = DelaminationOnsetCriterion(0.5).evaluate(voigt(s3=-105e6, t13=30e6, t23=20e6), S)
    assert weighted.index == pytest.approx(0.5 * 0.25 + shear)
    assert weighted.strength_ratio == pytest.approx(1 / np.sqrt(weighted.index))
    with pytest.raises(ValueError):
        DelaminationOnsetCriterion(-1.0)


def test_shear_enhancement_raises_both_shear_strengths_under_compression():
    criterion = DelaminationOnsetCriterion(shear_enhancement=0.5)
    closing = criterion.evaluate(voigt(s3=-50e6, t13=30e6, t23=20e6), S)
    assert closing.index == pytest.approx((30 / (75 + 25)) ** 2 + (20 / (50 + 25)) ** 2, rel=1e-12)
    # in tension, and with the option off, the criterion is the plain quadratic one
    for s3, eta in ((22.5e6, 0.5), (-50e6, 0.0)):
        stress = voigt(s3=s3, t13=30e6, t23=20e6)
        result = DelaminationOnsetCriterion(shear_enhancement=eta).evaluate(stress, S)
        assert result == DelaminationOnsetCriterion().evaluate(stress, S)
    for bad in (-0.1, np.inf, np.nan):
        with pytest.raises(ValueError):
            DelaminationOnsetCriterion(shear_enhancement=bad)


def test_shear_enhancement_strength_ratio():
    criterion = DelaminationOnsetCriterion(shear_enhancement=0.3)
    # one shear stress: R t = S + eta R p, so R = S / (t - eta p)
    single = criterion.evaluate(voigt(s3=-50e6, t13=60e6), S)
    assert single.strength_ratio == pytest.approx(75 / (60 - 15), rel=1e-12)
    # shear that grows no faster than the strength never fails
    assert criterion.evaluate(voigt(s3=-100e6, t13=30e6), S).strength_ratio == np.inf
    assert criterion.evaluate(voigt(s3=-100e6), S).strength_ratio == np.inf
    # both shears, with and without the compression weight: R sigma is on the surface
    for weight in (0.0, 0.5):
        both = DelaminationOnsetCriterion(weight, shear_enhancement=0.3)
        for s3 in (-1.0, -20e6, -100e6):
            stress = voigt(s3=s3, t13=60e6, t23=-35e6)
            ratio = both.evaluate(stress, S).strength_ratio
            assert both.evaluate(ratio * stress, S).index == pytest.approx(1.0, rel=1e-12)


def test_shear_enhancement_matches_measured_strengths():
    # Li, Deng, Zhao and Duan (2020), Table 4: compression and shear stress at failure [MPa]
    compression = np.array([0.8575, 5.928, 13.5426, 20.6275, 26.3866])
    shear = np.array([35.4505, 37.4642, 41.0625, 44.6023, 49.4291])
    # the coefficient and S13 from the two ends; the three states between are predicted
    eta = (shear[-1] - shear[0]) / (compression[-1] - compression[0])
    s13 = (shear[0] - eta * compression[0]) * 1e6
    strength = StrengthProperties3D(1500e6, 1200e6, 40e6, 200e6, 70e6, S13=s13, S23=s13)
    criterion = DelaminationOnsetCriterion(shear_enhancement=eta)
    for p, t in zip(compression[1:-1], shear[1:-1], strict=True):
        index = criterion.evaluate(voigt(s3=-p * 1e6, t13=t * 1e6), strength).index
        assert np.sqrt(index) == pytest.approx(1.0, abs=0.05)


@pytest.mark.parametrize("variant", ["2d", "3d"])
def test_hashin_strength_ratio_under_transverse_compression_below_yc(variant):
    # FC-001: the matrix-compression index is negative for small |s2|, but the load
    # factor to failure is finite: Yc / |s2| under pure transverse compression.
    for s2 in (-1e6, -100e6):
        result = HashinCriterion(variant).evaluate(voigt(s2=s2), S)
        assert result.strength_ratio == pytest.approx(S.Yc / abs(s2), rel=1e-9)


@pytest.mark.parametrize("component, sign, modulus, strength, mode", [
    (0, 1, "E1", "Xt", FailureMode.FIBER_TENSION),
    (0, -1, "E1", "Xc", FailureMode.FIBER_COMPRESSION),
    (1, 1, "E2", "Yt", FailureMode.MATRIX_TENSION),
    (1, -1, "E2", "Yc", FailureMode.MATRIX_COMPRESSION),
    (2, 1, "E3", "Zt", FailureMode.TRANSVERSE_NORMAL),
    (2, -1, "E3", "Zc", FailureMode.TRANSVERSE_NORMAL),
    (3, 1, "G23", "S23", FailureMode.DELAMINATION),
    (4, -1, "G13", "S13", FailureMode.DELAMINATION),
    (5, -1, "G12", "S12", FailureMode.IN_PLANE_SHEAR),
])
def test_max_strain_gives_unit_index_at_each_strain_allowable(component, sign, modulus, strength, mode):
    """The stress that causes one strain alone, at its allowable strength / modulus."""
    strain = np.zeros(6)
    strain[component] = sign * getattr(S, strength) / getattr(E, modulus)
    result = MaximumStrainCriterion(E, through_thickness=True).evaluate(E.stiffness_matrix() @ strain, S)
    assert result.index == pytest.approx(1.0, rel=1e-12)
    assert result.mode is mode
    assert result.active_modes() == {mode}
    assert result.criterion == "MaxStrain"
    if component == 2:  # e33 is not checked by default
        assert MaximumStrainCriterion(E).evaluate(E.stiffness_matrix() @ strain, S).index < 1e-9


def test_max_strain_matches_kaw_example(library):
    """Kaw, Mechanics of Composite Materials, section 2.8: 30 degree glass/epoxy lamina under
    sx = 2S, sy = -3S, txy = 4S fails at S = 21.66 MPa, in transverse compression."""
    card = library.get("E-glass/epoxy")
    stress = stress_rotation_3d(30.0) @ voigt(s1=2e6, s2=-3e6, t12=4e6)
    result = MaximumStrainCriterion(card.elastic).evaluate(stress, card.strength)
    assert result.strength_ratio == pytest.approx(21.66, abs=0.005)
    assert result.mode is FailureMode.MATRIX_COMPRESSION
    # the other two limits he prints: fibre tension at 190.6 MPa and shear at 436.2 MPa
    assert 1.0 / result.mode_indices["fiber_tension"] == pytest.approx(190.6, rel=1e-3)
    assert 1.0 / result.mode_indices["in_plane_shear"] == pytest.approx(436.2, rel=2e-3)
    # without the Poisson strain the answer would be 22.63 MPa
    assert MaximumStressCriterion().evaluate(stress, card.strength).strength_ratio == pytest.approx(22.63, abs=0.005)


def test_max_strain_leaves_out_the_poisson_strain_through_the_thickness():
    """Under s2 = -Yc / 2, e33 is a Poisson strain past Zt / E3, but the ply has not failed."""
    stress = voigt(s2=-0.5 * S.Yc)
    assert MaximumStrainCriterion(E).evaluate(stress, S).index == pytest.approx(0.5)
    checked = MaximumStrainCriterion(E, through_thickness=True).evaluate(stress, S)
    assert checked.mode is FailureMode.TRANSVERSE_NORMAL
    # e33 = -v23 s2 / E2 over Zt / E3
    assert checked.index == pytest.approx(E.v23 * 0.5 * S.Yc / E.E2 * E.E3 / S.Zt)


def test_max_strain_takes_a_general_elastic_law():
    general = AnisotropicProperties3D(E.stiffness_matrix())
    stress = voigt(300e6, 12e6, -5e6, 4e6, 5e6, -25e6)
    assert (MaximumStrainCriterion(general).evaluate(stress, S).index
            == pytest.approx(MaximumStrainCriterion(E).evaluate(stress, S).index, rel=1e-12))


def test_max_strain_needs_elastic_constants(cfrp):
    unbound = create_criterion("max_strain")
    with pytest.raises(ValueError, match="elastic constants"):
        unbound.evaluate([1e6, 0.0, 0.0], cfrp.strength)
    assert unbound.for_material(cfrp).elastic is cfrp.elastic
    own = MaximumStrainCriterion(E)
    assert own.for_material(cfrp) is own
    with pytest.raises(TypeError, match="elastic constants"):
        MaximumStrainCriterion(cfrp.strength)


# Kaw, Mechanics of Composite Materials (2006), section 2.8: a 60 degree T300/5208 lamina.
KAW = StrengthProperties3D(Xt=1500e6, Xc=1500e6, Yt=40e6, Yc=246e6, S12=68e6)


def kaw_lamina_stress(sx, sy, txy):
    """Material-axis stress of the 60 degree lamina under a global plane stress [MPa]."""
    return stress_rotation_3d(60.0) @ (1e6 * voigt(s1=sx, s2=sy, t12=txy))


@pytest.mark.parametrize(
    "applied, published",
    [((2.0, -3.0, 4.0), 16.33), ((0.0, 0.0, 1.0), 136.0), ((0.0, 0.0, -1.0), 46.19)],
    ids=["biaxial", "positive-shear", "negative-shear"],
)
def test_max_stress_matches_kaw_lamina(applied, published):
    """Kaw's largest load on the lamina, printed to four figures."""
    result = MaximumStressCriterion().evaluate(kaw_lamina_stress(*applied), KAW)
    assert result.strength_ratio == pytest.approx(published, rel=5e-4)


def test_tsai_hill_matches_kaw_lamina():
    """Kaw prints S = 16.06 MPa with the strengths chosen by stress sign, 10.94 MPa with Yt throughout."""
    stress = kaw_lamina_stress(2.0, -3.0, 4.0)
    assert TsaiHillCriterion().evaluate(stress, KAW).strength_ratio == pytest.approx(16.06, rel=5e-4)
    tension_only = StrengthProperties3D(Xt=KAW.Xt, Xc=KAW.Xt, Yt=KAW.Yt, Yc=KAW.Yt, S12=KAW.S12)
    assert TsaiHillCriterion().evaluate(stress, tension_only).strength_ratio == pytest.approx(10.94, rel=5e-4)


# Davila and Camanho, NASA/TM-2003-212663, figure 11: points (s2, t12) in MPa on the "Hashin '80"
# envelope of E-glass/LY556, read from the vector drawing against its axis ticks.
HASHIN_1980_ENVELOPE = [
    (-121.28, 33.71), (-99.84, 48.49), (-79.16, 56.79), (-50.25, 62.43), (-20.06, 63.73),
    (15.82, 56.34), (26.37, 46.12), (33.67, 33.79),
]


@pytest.mark.parametrize("s2, t12", HASHIN_1980_ENVELOPE)
def test_hashin_matrix_modes_match_nasa_envelope(s2, t12):
    """The curve uses S23 = 0.378 Yc (its equation 10) and is drawn to Yt = 40 MPa, though its table 2 says 36."""
    strength = StrengthProperties3D(Xt=1140e6, Xc=570e6, Yt=40e6, Yc=138e6, S12=61e6, S23=0.378 * 138e6)
    modes = hashin_mode_exposures(1e6 * voigt(s2=s2, t12=t12), strength)
    assert modes["MT" if s2 > 0 else "MC"] == pytest.approx(1.0, abs=0.015)
