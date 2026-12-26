"""Hygrothermal properties, expansion coefficients and resultants (the FE solves are in shell-fem)."""

from dataclasses import replace

import numpy as np
import pytest

trapezoid = getattr(np, "trapezoid", None) or np.trapz

from laminate_constitutive_model import (
    AnisotropicProperties3D,
    ElasticProperties3D,
    HygrothermalEngine,
    HygrothermalProperties,
    HygrothermalState,
    Laminate,
    MaterialCard,
    Ply,
    TemperatureDependentMaterial,
    rotate_stiffness_3d,
    solve_strains,
    strain_rotation_3d,
)


def test_global_expansion_coefficients(cfrp):
    engine = HygrothermalEngine()
    theta = 30.0
    c, s = np.cos(np.radians(theta)), np.sin(np.radians(theta))
    alpha, beta = engine.global_expansion_coefficients(Ply(cfrp, 1e-3, theta))
    a1, a2 = cfrp.hygrothermal.alpha1, cfrp.hygrothermal.alpha2
    assert np.allclose(alpha, [a1 * c * c + a2 * s * s, a1 * s * s + a2 * c * c, 2 * (a1 - a2) * c * s])
    b2 = cfrp.hygrothermal.beta2
    assert np.allclose(beta, [b2 * s * s, b2 * c * c, -2 * b2 * c * s])


def test_properties_defaults():
    p = HygrothermalProperties(1e-6, 2e-5, beta2=0.3)
    assert p.alpha3 == 2e-5 and p.beta3 == 0.3
    assert np.allclose(p.alpha_vector(), [1e-6, 2e-5, 2e-5, 0, 0, 0])


def test_resultants_match_numerical_integration(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 45, 90, -30], 0.3e-3)
    state = HygrothermalState(-120.0, 0.01, temperature_gradient=2e4, moisture_gradient=-3.0)
    engine = HygrothermalEngine()
    N, M = engine.resultants(lam, state)
    N_num, M_num = np.zeros(3), np.zeros(3)
    for ply, (zb, zt) in zip(lam.plies, lam.ply_bounds()):
        z = np.linspace(zb, zt, 401)
        s = np.array([ply.Q_bar @ engine.global_free_strain(ply, state, zi) for zi in z])
        N_num += trapezoid(s, z, axis=0)
        M_num += trapezoid(s * z[:, None], z, axis=0)
    assert np.allclose(N, N_num, rtol=1e-6)
    assert np.allclose(M, M_num, rtol=1e-5)


def test_symmetric_laminate_uniform_state_has_no_thermal_moment(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 90, 90, 0], 0.25e-3)
    _, M = HygrothermalEngine().resultants(lam, HygrothermalState(-100.0))
    assert np.allclose(M, 0.0, atol=1e-9)


def test_offset_laminate_gradients_act_about_the_mid_plane(cfrp):
    # R7: with an offset e the fields are dT(z - e), so the resultants about the
    # reference surface match a numerical integral of Qbar eps_ht(z) z
    e = 0.8e-3
    lam = Laminate.from_angles(cfrp, [0, 45, 90, -30], 0.3e-3, offset=e)
    state = HygrothermalState(-80.0, 0.005, temperature_gradient=1.5e4, moisture_gradient=2.0)
    engine = HygrothermalEngine()
    N, M = engine.resultants(lam, state)
    N_num, M_num = np.zeros(3), np.zeros(3)
    for ply, (zb, zt) in zip(lam.plies, lam.ply_bounds()):
        z = np.linspace(zb, zt, 401)
        s = np.array([ply.Q_bar @ engine.global_free_strain(ply, state, zi, lam.offset) for zi in z])
        N_num += trapezoid(s, z, axis=0)
        M_num += trapezoid(s * z[:, None], z, axis=0)
    assert np.allclose(N, N_num, rtol=1e-6)
    assert np.allclose(M, M_num, rtol=1e-5)


def test_free_single_ply_expands_without_curvature(cfrp):
    # R7: a free homogeneous ply under a uniform change strains by alpha dT and does not bend
    from laminate_constitutive_model import integrate_abd

    ply_angle = 30.0
    lam = Laminate.from_angles(cfrp, [ply_angle], 1e-3)
    engine = HygrothermalEngine()
    N, M = engine.resultants(lam, HygrothermalState(-100.0))
    response = np.linalg.solve(integrate_abd(lam), np.concatenate([N, M]))
    alpha, _ = engine.global_expansion_coefficients(lam.plies[0])
    assert np.allclose(response[:3], -100.0 * alpha, rtol=1e-10)
    assert np.allclose(response[3:], 0.0, atol=1e-12)


# --------------------------------------------------- full expansion tensor (#114)


@pytest.mark.parametrize("plies_per_angle, published", [(2, 6.05), (4, 3.05)])
def test_cured_curvature_matches_hyer(cfrp, plies_per_angle, published):
    """Hyer (1981): classical-theory curvature of [0n/90n] T300/5208 cooled from 177 to 21 degC.

    Read from point A of his figures 2 and 3, to about 0.03 1/m. He does not print the ply
    thickness; 0.125 mm is the one that reproduces his critical side lengths of 35 and 71 mm.
    """
    card = replace(cfrp, hygrothermal=HygrothermalProperties(alpha1=-0.106e-6, alpha2=25.6e-6))
    lam = Laminate.from_angles(card, [0] * plies_per_angle + [90] * plies_per_angle, 0.125e-3)
    _, kappa = solve_strains(lam, state=HygrothermalState(delta_temperature=21.0 - 177.0))
    # a saddle; the 90 degree plies on top contract more along x, so kappa_x is negative
    assert np.allclose(kappa, [-published, published, 0.0], atol=0.02 * published)


def test_from_vectors_round_trip():
    a = [1e-6, 2e-5, 3e-5, 4e-6, -5e-6, 6e-6]
    b = [0.0, 0.3, 0.4, 0.01, 0.02, -0.03]
    p = HygrothermalProperties.from_vectors(a, b, reference_temperature=20.0)
    assert np.array_equal(p.alpha_vector(), a) and np.array_equal(p.beta_vector(), b)
    assert p.reference_temperature == 20.0 and not p.is_monoclinic_about_z
    assert np.array_equal(HygrothermalProperties.from_vectors(a).beta_vector(), np.zeros(6))
    with pytest.raises(ValueError, match="six components"):
        HygrothermalProperties.from_vectors([1e-6, 2e-5, 3e-5])
    with pytest.raises(ValueError, match="alpha12"):
        HygrothermalProperties(1e-6, 2e-5, alpha12=np.inf)


def test_three_coefficient_form_unchanged(cfrp):
    """Zero shear terms: the vectors are the old ones, bit for bit."""
    p = cfrp.hygrothermal
    assert p.is_monoclinic_about_z
    assert np.array_equal(p.alpha_vector(), np.array([p.alpha1, p.alpha2, p.alpha3, 0.0, 0.0, 0.0]))
    assert np.array_equal(p.beta_vector(), np.array([p.beta1, p.beta2, p.beta3, 0.0, 0.0, 0.0]))


def test_rotated_expansion_tensor_gives_rotated_free_strain(cfrp):
    """A full 6-vector rotates as a strain: T_eps^-1 alpha, for any ply angle."""
    a = np.array([1e-6, 2e-5, 3e-5, 4e-6, -5e-6, 6e-6])
    b = np.array([0.0, 0.3, 0.4, 0.01, 0.02, -0.03])
    p = HygrothermalProperties.from_vectors(a, b)
    eps = HygrothermalEngine.material_free_strain(p, -80.0, 0.01)
    assert np.allclose(eps, -80.0 * a + 0.01 * b, rtol=0, atol=1e-18)
    # an orthotropic ply at theta + psi is the same as the tensor rotated by theta, laid at psi
    theta, psi = 35.0, -20.0
    rotated = HygrothermalProperties.from_vectors(
        np.linalg.solve(strain_rotation_3d(theta), cfrp.hygrothermal.alpha_vector()),
        np.linalg.solve(strain_rotation_3d(theta), cfrp.hygrothermal.beta_vector()),
    )
    assert rotated.is_monoclinic_about_z and rotated.alpha12 != 0.0
    card = replace(cfrp, hygrothermal=rotated)
    state = HygrothermalState(-120.0, 0.01, temperature_gradient=2e4)
    engine = HygrothermalEngine()
    ref = engine.global_free_strain_3d(Ply(cfrp, 1e-3, theta + psi), state, 2e-4)
    got = engine.global_free_strain_3d(Ply(card, 1e-3, psi), state, 2e-4)
    assert np.allclose(got, ref, rtol=1e-12, atol=1e-18)
    assert got[3] == 0.0 and got[4] == 0.0  # no free transverse shear strain


def test_alpha12_matches_rotated_orthotropic_ply():
    """With an isotropic stiffness, an alpha12 term at 0 deg gives the resultants of the rotated ply."""
    elastic = ElasticProperties3D.isotropic(70e9, 0.3)
    ortho = HygrothermalProperties(2e-6, 3e-5, beta1=0.0, beta2=0.25)
    theta = 30.0
    T_inv = np.linalg.inv(strain_rotation_3d(theta))
    sheared = HygrothermalProperties.from_vectors(T_inv @ ortho.alpha_vector(), T_inv @ ortho.beta_vector())
    c, s = np.cos(np.radians(theta)), np.sin(np.radians(theta))
    assert np.isclose(sheared.alpha12, 2 * (ortho.alpha1 - ortho.alpha2) * c * s, rtol=1e-12)
    card_o = MaterialCard("ortho", elastic, None, ortho)
    card_s = MaterialCard("sheared", elastic, None, sheared)
    state = HygrothermalState(-150.0, 0.012, temperature_gradient=3e4, moisture_gradient=-2.0)
    engine = HygrothermalEngine()
    for angles in ([0.0], [0.0, 45.0, -60.0, 90.0]):
        lam_o = Laminate.from_angles(card_o, [a + theta for a in angles], 0.4e-3)
        lam_s = Laminate.from_angles(card_s, angles, 0.4e-3)
        N_o, M_o = engine.resultants(lam_o, state)
        N_s, M_s = engine.resultants(lam_s, state)
        assert np.allclose(N_s, N_o, rtol=1e-12, atol=1e-9 * np.abs(N_o).max())
        assert np.allclose(M_s, M_o, rtol=1e-12, atol=1e-9 * np.abs(M_o).max() + 1e-12)
        assert abs(N_s[2]) > 1.0  # the shear term carries a real in-plane shear resultant


def test_alpha12_with_rotated_stiffness_matches_rotated_ply(cfrp):
    """A rotated orthotropic C and its rotated expansion, given as a material at 0 deg, is the ply at theta."""
    theta = 30.0
    T_inv = np.linalg.inv(strain_rotation_3d(theta))
    hp = cfrp.hygrothermal
    card = MaterialCard(
        "rotated",
        AnisotropicProperties3D(rotate_stiffness_3d(cfrp.elastic.stiffness_matrix(), theta)),
        None,
        HygrothermalProperties.from_vectors(T_inv @ hp.alpha_vector(), T_inv @ hp.beta_vector()),
    )
    state = HygrothermalState(-150.0, 0.012, temperature_gradient=3e4, moisture_gradient=-2.0)
    engine = HygrothermalEngine()
    for angles in ([0.0], [0.0, 45.0, -60.0, 90.0]):
        ref = engine.resultant_vector(Laminate.from_angles(cfrp, [a + theta for a in angles], 0.4e-3), state)
        got = engine.resultant_vector(Laminate.from_angles(card, angles, 0.4e-3), state)
        assert np.allclose(got, ref, rtol=1e-10, atol=1e-10 * np.abs(ref).max())


@pytest.mark.parametrize("name", ["alpha23", "alpha13", "beta23", "beta13"])
def test_ply_refuses_transverse_shear_expansion(cfrp, name):
    card = replace(cfrp, hygrothermal=replace(cfrp.hygrothermal, **{name: 1e-6}))
    with pytest.raises(ValueError, match="monoclinic about z"):
        Ply(card, 1e-3, 0.0)
    Ply(replace(cfrp, hygrothermal=replace(cfrp.hygrothermal, alpha12=1e-6, beta12=1e-3)), 1e-3, 0.0)


def test_temperature_table_interpolates_shear_terms(cfrp):
    cold = replace(cfrp, hygrothermal=replace(cfrp.hygrothermal, alpha12=1e-6))
    hot = replace(cfrp, hygrothermal=replace(cfrp.hygrothermal, alpha12=3e-6))
    card = TemperatureDependentMaterial({20.0: cold, 120.0: hot}).at_temperature(70.0)
    assert np.isclose(card.hygrothermal.alpha12, 2e-6, rtol=1e-12)
