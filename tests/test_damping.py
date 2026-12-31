"""Ply loss factors and the loss stiffness (R1 Section 3.10)."""

import numpy as np
import pytest

from laminate_constitutive_model import (
    AnisotropicProperties3D,
    DampingProperties,
    ElasticProperties3D,
    MaterialCard,
    TemperatureDependentMaterial,
    rotate_stiffness_3d,
)

CARBON = ElasticProperties3D.transversely_isotropic(181e9, 10.3e9, 0.28, 7.17e9, 0.40)
UD = DampingProperties.transversely_isotropic(0.002, 0.010, 0.015)


def test_uniform_loss_factor_gives_eta_times_c():
    for elastic in (CARBON, ElasticProperties3D.isotropic(70e9, 0.33)):
        d = DampingProperties.uniform(0.02)
        C = elastic.stiffness_matrix()
        np.testing.assert_allclose(d.loss_stiffness(elastic), 0.02 * C, rtol=1e-13, atol=1e-13 * np.max(C))
        np.testing.assert_allclose(d.complex_stiffness(elastic).real, C, rtol=1e-13)
        np.testing.assert_allclose(d.loss_reduced_stiffness(elastic), 0.02 * elastic.reduced_stiffness(), rtol=1e-12)
        np.testing.assert_allclose(d.loss_transverse_shear_stiffness(elastic),
                                   0.02 * elastic.transverse_shear_stiffness(), rtol=1e-12)


def test_each_modulus_carries_its_own_loss_factor():
    """The inverse of the complex compliance's diagonal is E_i (1 + i eta_i)."""
    S = UD.complex_compliance(CARBON)
    moduli = np.array([CARBON.E1, CARBON.E2, CARBON.E3, CARBON.G23, CARBON.G13, CARBON.G12])
    np.testing.assert_allclose(1.0 / np.diag(S), moduli * (1.0 + 1j * UD.loss_vector()), rtol=1e-13)
    np.testing.assert_allclose(S, S.T, rtol=0, atol=1e-14 * np.max(np.abs(S)))


def test_shear_loss_is_exact_for_an_uncoupled_term():
    """For an orthotropic law the shear terms are uncoupled: C''_44 = eta23 G23 exactly."""
    L = UD.loss_stiffness(CARBON)
    np.testing.assert_allclose(np.diag(L)[3:], [UD.eta23 * CARBON.G23, UD.eta13 * CARBON.G13, UD.eta12 * CARBON.G12],
                               rtol=1e-12)


def test_loss_stiffness_is_symmetric_positive_semidefinite_and_first_order_in_eta():
    L = UD.loss_stiffness(CARBON)
    assert np.max(np.abs(L - L.T)) == 0.0
    assert np.min(np.linalg.eigvalsh(L)) > 0.0
    halved = DampingProperties.from_vector(0.5 * UD.loss_vector()).loss_stiffness(CARBON)
    np.testing.assert_allclose(halved, 0.5 * L, rtol=2e-4, atol=1e-6 * np.max(L))


def test_loss_stiffness_rotates_like_the_stiffness():
    """A general law given as a turned C, with uniform loss, gives the turned loss stiffness."""
    d = DampingProperties.uniform(0.01)
    turned = AnisotropicProperties3D(rotate_stiffness_3d(CARBON.stiffness_matrix(), 30.0))
    np.testing.assert_allclose(d.loss_stiffness(turned), rotate_stiffness_3d(d.loss_stiffness(CARBON), 30.0),
                               rtol=1e-12, atol=1e-12 * CARBON.E1)


def test_default_loss_factors_are_isotropic_in_the_transverse_plane():
    """C''_44 = (C''_22 - C''_23) / 2 with the default G23 loss factor, and not with another one (D6 MT-004)."""
    L = UD.loss_stiffness(CARBON)
    assert L[3, 3] == pytest.approx(0.5 * (L[1, 1] - L[1, 2]), rel=1e-12)
    L = DampingProperties.transversely_isotropic(0.002, 0.010, 0.015, 0.020).loss_stiffness(CARBON)
    assert L[3, 3] == pytest.approx(L[1, 1] - L[1, 2], rel=1e-3)


def test_indefinite_plane_stress_loss_is_refused():
    """The plane-stress loss stiffnesses refuse what the 3D one refuses (D6 MT-003)."""
    with pytest.raises(ValueError, match="indefinite"):
        DampingProperties.transversely_isotropic(0.0, 0.010, 0.015).loss_reduced_stiffness(CARBON)
    turned = AnisotropicProperties3D(rotate_stiffness_3d(CARBON.stiffness_matrix(), 45.0))
    with pytest.raises(ValueError, match="indefinite"):
        DampingProperties(eta23=0.02).loss_transverse_shear_stiffness(turned)


def test_zero_loss_is_undamped():
    np.testing.assert_array_equal(DampingProperties().loss_stiffness(CARBON), np.zeros((6, 6)))


@pytest.mark.parametrize("bad", [-0.01, float("nan"), float("inf")])
def test_invalid_loss_factors_are_refused(bad):
    with pytest.raises(ValueError):
        DampingProperties(eta22=bad)


def test_from_vector_needs_six():
    with pytest.raises(ValueError):
        DampingProperties.from_vector([0.01] * 5)


def test_card_carries_damping_and_keeps_it_on_copy():
    card = MaterialCard("carbon", CARBON, None, damping=UD)
    np.testing.assert_array_equal(card.loss_stiffness(), UD.loss_stiffness(CARBON))
    assert card.with_elastic(CARBON, suffix="-copy").damping == UD
    assert np.all(MaterialCard("bare", CARBON, None).loss_stiffness() == 0.0)
    with pytest.raises(TypeError):
        MaterialCard("bad", CARBON, None, damping=0.01)


def test_temperature_table_interpolates_loss_factors():
    cold = MaterialCard("c", CARBON, None, damping=DampingProperties.uniform(0.01))
    hot = MaterialCard("c", CARBON, None, damping=DampingProperties.uniform(0.03))
    table = TemperatureDependentMaterial({20.0: cold, 80.0: hot})
    assert table.at_temperature(50.0).damping == DampingProperties.uniform(0.02)
    with pytest.raises(ValueError):
        TemperatureDependentMaterial({20.0: cold, 80.0: MaterialCard("c", CARBON, None)})
