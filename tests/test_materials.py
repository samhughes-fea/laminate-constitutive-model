import numpy as np
import pytest

from laminate_constitutive_model import (
    DuplicateMaterialError,
    ElasticProperties3D,
    MaterialCard,
    MaterialLibrary,
    MaterialNotFoundError,
    StrengthProperties3D,
    rotate_stiffness_3d,
    strain_rotation_3d,
    stress_rotation_3d,
)


def test_compliance_is_symmetric_and_inverse_of_stiffness(cfrp):
    S = cfrp.elastic.compliance_matrix()
    assert np.allclose(S, S.T)
    assert np.allclose(cfrp.elastic.stiffness_matrix() @ S, np.eye(6), atol=1e-10)


def test_reduced_stiffness_matches_closed_form(cfrp):
    e = cfrp.elastic
    Q = e.reduced_stiffness()
    d = 1 - e.v12 * e.v21
    assert Q[0, 0] == pytest.approx(e.E1 / d)
    assert Q[1, 1] == pytest.approx(e.E2 / d)
    assert Q[0, 1] == pytest.approx(e.v12 * e.E2 / d)
    assert Q[2, 2] == pytest.approx(e.G12)


def test_reduced_stiffness_equals_condensed_3d_compliance(cfrp):
    S = cfrp.elastic.compliance_matrix()
    idx = [0, 1, 5]
    assert np.allclose(np.linalg.inv(S[np.ix_(idx, idx)]), cfrp.elastic.reduced_stiffness())


def test_isotropic_stiffness_matches_lame_constants():
    E, nu = 70e9, 0.3
    C = ElasticProperties3D.isotropic(E, nu).stiffness_matrix()
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    assert C[0, 0] == pytest.approx(lam + 2 * mu)
    assert C[0, 1] == pytest.approx(lam)
    assert C[3, 3] == pytest.approx(mu)


def test_transversely_isotropic_shear_modulus():
    e = ElasticProperties3D.transversely_isotropic(150e9, 10e9, 0.3, 5e9, 0.45)
    assert e.G23 == pytest.approx(10e9 / 2.9)
    assert e.E3 == e.E2 and e.G13 == e.G12


@pytest.mark.parametrize("bad", [dict(E1=-1.0), dict(G12=0.0), dict(v12=5.0)])
def test_invalid_elastic_constants_are_rejected(cfrp, bad):
    with pytest.raises(ValueError):
        cfrp.elastic.with_updates(**bad)


@pytest.mark.parametrize("rounding", [-1e-15, 0.0, 1e-15])
def test_rounding_does_not_decide_a_poisson_ratio_of_one_half(monkeypatch, rounding):
    """D6 MT-001: the smallest eigenvalue is exactly 0 at 0.5; rounding gave it either sign."""
    exact = np.linalg.eigvalsh

    def rounded(a):
        w = exact(a)
        w[np.abs(w) < 1e-14 * np.max(np.abs(w))] = 0.0
        return w + rounding * np.max(np.abs(w))

    monkeypatch.setattr(np.linalg, "eigvalsh", rounded)
    for E in (1.0, 2.0e6, 3.0e9, 2.0e11):
        with pytest.raises(ValueError, match="not thermodynamically admissible"):
            ElasticProperties3D.isotropic(E, 0.5)
        nearly = ElasticProperties3D.isotropic(E, 0.5 - 1e-9)
        assert np.all(np.isfinite(nearly.stiffness_matrix()))


def test_widely_different_moduli_stay_admissible():
    e = ElasticProperties3D(1e12, 1.0, 1.0, 0.3, 0.4, 0.3, 1.0, 1.0, 1.0)
    assert e.reduced_stiffness()[0, 0] == pytest.approx(1e12)


def test_elastic_properties_are_frozen(cfrp):
    with pytest.raises(Exception):
        cfrp.elastic.E1 = 1.0


def test_strength_defaults_follow_transverse_isotropy():
    s = StrengthProperties3D(1500e6, 1200e6, 50e6, 200e6, 70e6)
    assert (s.Zt, s.Zc, s.S13, s.S23) == (50e6, 200e6, 70e6, 70e6)
    with pytest.raises(ValueError):
        StrengthProperties3D(1500e6, -1.0, 50e6, 200e6, 70e6)


def test_library_repository_behaviour(cfrp):
    lib = MaterialLibrary()
    lib.register(cfrp)
    assert "T300/5208" in lib and len(lib) == 1
    assert lib.get("T300/5208") is cfrp
    with pytest.raises(DuplicateMaterialError):
        lib.register(cfrp)
    lib.register(cfrp, overwrite=True)
    lib.remove("T300/5208")
    with pytest.raises(MaterialNotFoundError):
        lib.get("T300/5208")
    with pytest.raises(TypeError):
        lib.register("not a card")


def test_default_library_contents(library):
    assert {"T300/5208", "AS4/3501-6", "IM7/8552", "E-glass/epoxy", "Al-6061-T6"} <= set(library.names())
    for card in library:
        assert isinstance(card, MaterialCard)
        assert card.hygrothermal is not None


@pytest.mark.parametrize(
    "name, moduli, strengths, alpha",
    [
        # Tsai and Hahn (1980), as reprinted by Kaw (2006), Table 2.1.
        ("T300/5208", (181.0, 10.3, 0.28, 7.17), (1500.0, 1500.0, 40.0, 246.0, 68.0), (0.02, 22.5)),
        ("E-glass/epoxy", (38.6, 8.27, 0.26, 4.14), (1062.0, 610.0, 31.0, 118.0, 72.0), (8.6, 22.1)),
        # Balashov, Burduk and Husar (2023), Table 2; no public source was found for the thermal expansion.
        ("AS4/3501-6", (147.0, 10.3, 0.27, 7.0), (2280.0, 1725.0, 57.0, 228.0, 76.0), (-0.9, 27.0)),
        # Camanho, Maimi and Davila (2007), Tables 1 and 2, rounded; expansion from Stacey et al. (2019), Table 1.
        ("IM7/8552", (171.42, 9.08, 0.32, 5.29), (2326.2, 1200.1, 62.3, 199.8, 92.3), (-0.1, 31.0)),
        # Aluminum Association typical values; the shear strength is the yield stress over sqrt(3).
        ("Al-6061-T6", (68.9, 68.9, 0.33, 26.0), (276.0, 276.0, 276.0, 276.0, 276.0 / 3**0.5), (23.6, 23.6)),
    ],
)
def test_library_cards_hold_their_published_values(library, name, moduli, strengths, alpha):
    card = library.get(name)
    e, s, h = card.elastic, card.strength, card.hygrothermal
    assert (e.E1 / 1e9, e.E2 / 1e9, e.v12, e.G12 / 1e9) == pytest.approx(moduli, rel=5e-3)
    assert [v / 1e6 for v in (s.Xt, s.Xc, s.Yt, s.Yc, s.S12)] == pytest.approx(strengths, rel=5e-3)
    assert (h.alpha1 * 1e6, h.alpha2 * 1e6) == pytest.approx(alpha, rel=5e-3)


def test_as4_card_expands_along_the_fibre_with_moisture(library):
    # Daniel and Ishai (1994), as quoted by Halawa and Al-Huniti (2019), Table 3.
    card = library.get("AS4/3501-6")
    assert (card.hygrothermal.beta1, card.hygrothermal.beta2) == (0.01, 0.2)
    assert card.density == 1580.0


@pytest.mark.parametrize("theta", [0.0, 25.0, 45.0, 90.0, -60.0])
def test_3d_rotations_are_consistent(cfrp, theta):
    T_s, T_e = stress_rotation_3d(theta), strain_rotation_3d(theta)
    # Energy invariance: sigma . eps is frame independent  <=>  T_s^T T_e^-T ... equivalently T_e^-1 = T_s^T
    assert np.allclose(np.linalg.inv(T_e), T_s.T)
    C = cfrp.elastic.stiffness_matrix()
    assert np.allclose(rotate_stiffness_3d(rotate_stiffness_3d(C, theta), -theta), C, rtol=1e-10, atol=1e-9 * C.max())


def test_a_card_without_published_strengths_keeps_stiffness_and_refuses_failure(cfrp):
    from dataclasses import replace

    from laminate_constitutive_model import Laminate, Ply, first_ply_failure, integrate_abd

    bare = replace(cfrp, name="no strengths", strength=None)
    assert not bare.has_strength and cfrp.has_strength
    assert cfrp.require_strength() is cfrp.strength
    with pytest.raises(ValueError, match="no strengths"):
        bare.require_strength()
    lam = Laminate([Ply(bare, 1e-3, 0.0), Ply(bare, 1e-3, 90.0)])
    assert np.allclose(integrate_abd(lam), integrate_abd(Laminate([Ply(cfrp, 1e-3, 0.0), Ply(cfrp, 1e-3, 90.0)])))
    with pytest.raises(ValueError, match="no strengths"):
        first_ply_failure(lam, N=[1e5, 0.0, 0.0])
