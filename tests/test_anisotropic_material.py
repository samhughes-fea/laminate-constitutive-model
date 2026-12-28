"""General anisotropic 3D stiffness (R1 Section 3.9): AnisotropicProperties3D and the ElasticMaterial3D protocol."""

import numpy as np
import pytest

from laminate_constitutive_model import (
    AnisotropicProperties3D,
    ElasticMaterial3D,
    ElasticProperties3D,
    FSDTModel,
    Laminate,
    MaterialCard,
    NavierPlate,
    PaganoPlate,
    Ply,
    TemperatureDependentMaterial,
    first_ply_failure,
    integrate_abd,
    is_monoclinic_z,
    is_orthotropic,
    ply_axes_3d,
    rotate_stiffness_3d,
    rotate_stiffness_to_axes,
)

ROUND_OFF = 1e-12


def _general(card, C=None, suffix=" (C)"):
    C = card.elastic.stiffness_matrix() if C is None else C
    return card.with_elastic(AnisotropicProperties3D(C), suffix=suffix)


def _close(a, b, rtol=ROUND_OFF):
    a, b = np.asarray(a), np.asarray(b)
    return np.allclose(a, b, rtol=0.0, atol=rtol * np.max(np.abs(b)))


# ----------------------------------------------------------------- the protocol
def test_both_types_satisfy_the_protocol(cfrp):
    assert isinstance(cfrp.elastic, ElasticMaterial3D)
    assert isinstance(AnisotropicProperties3D(cfrp.elastic.stiffness_matrix()), ElasticMaterial3D)


def test_material_card_refuses_an_elastic_law_without_the_protocol(cfrp):
    with pytest.raises(TypeError, match="stiffness_matrix"):
        MaterialCard("bad", elastic={"E1": 1.0}, strength=None)  # type: ignore[arg-type]


# ------------------------------------------------- orthotropic C given as general
def test_orthotropic_c_gives_the_same_matrices(cfrp):
    e = cfrp.elastic
    a = AnisotropicProperties3D(e.stiffness_matrix())
    assert _close(a.stiffness_matrix(), e.stiffness_matrix())
    assert _close(a.compliance_matrix(), e.compliance_matrix())
    assert _close(a.reduced_stiffness(), e.reduced_stiffness())
    assert _close(a.transverse_shear_stiffness(), e.transverse_shear_stiffness())


@pytest.mark.parametrize("angles", [[0, 90, 0], [0, 45, -45, 90], [30, -60, 15]])
def test_orthotropic_c_gives_the_same_laminate(cfrp, angles):
    general = _general(cfrp)
    lam = Laminate.from_angles(cfrp, angles, 0.2e-3)
    lam_c = Laminate.from_angles(general, angles, 0.2e-3)
    assert _close(integrate_abd(lam_c), integrate_abd(lam))
    for p, pc in zip(lam.plies, lam_c.plies):
        assert _close(pc.Q_bar, p.Q_bar) and _close(pc.Q_bar_s, p.Q_bar_s)
    fsdt, fsdt_c = FSDTModel().section_stiffness(lam), FSDTModel().section_stiffness(lam_c)
    assert _close(fsdt_c.abd, fsdt.abd) and _close(fsdt_c.shear, fsdt.shear)


def test_orthotropic_c_gives_the_same_failure_load(cfrp):
    angles = [0, 45, -45, 90, 90, -45, 45, 0]
    lam = Laminate.from_angles(cfrp, angles, 0.125e-3)
    lam_c = Laminate.from_angles(_general(cfrp), angles, 0.125e-3)
    for criterion in ("tsai_wu", "max_stress", "hashin_3d", "puck"):
        fpf = first_ply_failure(lam, [2e5, 1e5, 4e4], [10.0, 0.0, 2.0], criterion=criterion)
        fpf_c = first_ply_failure(lam_c, [2e5, 1e5, 4e4], [10.0, 0.0, 2.0], criterion=criterion)
        assert fpf_c.load_factor == pytest.approx(fpf.load_factor, rel=1e-10)
        assert fpf_c.ply_index == fpf.ply_index


def test_orthotropic_c_gives_the_same_pagano_and_navier_results(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 90, 0], 1e-3)
    lam_c = Laminate.from_angles(_general(cfrp), [0, 90, 0], 1e-3)
    ref, got = PaganoPlate(lam, 0.03, 0.03).nondimensional(), PaganoPlate(lam_c, 0.03, 0.03).nondimensional()
    for key in ref:
        assert got[key] == pytest.approx(ref[key], rel=1e-9)
    ref = NavierPlate(FSDTModel(), lam, 0.03, 0.03).nondimensional()
    got = NavierPlate(FSDTModel(), lam_c, 0.03, 0.03).nondimensional()
    for key in ref:
        assert got[key] == pytest.approx(ref[key], rel=1e-9)


# ---------------------------------------------------- rotated C given as material
@pytest.mark.parametrize("theta", [30.0, -45.0, 72.5])
def test_rotated_c_as_material_gives_the_rotated_ply_stiffness(cfrp, theta):
    C_rot = rotate_stiffness_3d(cfrp.elastic.stiffness_matrix(), theta)
    as_material = Laminate([Ply(_general(cfrp, C_rot), 0.5e-3, 0.0)])
    as_ply = Laminate([Ply(cfrp, 0.5e-3, theta)])
    assert _close(integrate_abd(as_material), integrate_abd(as_ply), rtol=1e-11)
    assert _close(as_material.plies[0].Q_bar_s, as_ply.plies[0].Q_bar_s, rtol=1e-11)
    # the general type turns the same way as the free function
    a = AnisotropicProperties3D(cfrp.elastic.stiffness_matrix())
    R = ply_axes_3d(theta, [1, 0, 0], [0, 1, 0])
    assert _close(a.rotated_to_axes(R).C, C_rot, rtol=1e-11)


def test_rotated_c_with_a_rotated_ply_adds_the_angles(cfrp):
    C_30 = rotate_stiffness_3d(cfrp.elastic.stiffness_matrix(), 30.0)
    lam = Laminate([Ply(_general(cfrp, C_30), 0.5e-3, 15.0)])
    ref = Laminate([Ply(cfrp, 0.5e-3, 45.0)])
    assert _close(integrate_abd(lam), integrate_abd(ref), rtol=1e-11)


# --------------------------------------------------------------- admissibility
@pytest.mark.parametrize(
    "C, match",
    [
        (np.eye(5), "6 x 6"),
        (np.diag([1.0, 1.0, 1.0, 1.0, 1.0, np.nan]), "non-finite"),
        (np.eye(6) + np.triu(np.full((6, 6), 0.1), 1), "symmetric"),
        (np.diag([1.0, 1.0, 1.0, 1.0, 1.0, -1.0]), "positive definite"),
        (np.ones((6, 6)), "positive definite"),
        (np.zeros((6, 6)), "symmetric"),
    ],
)
def test_inadmissible_stiffness_is_refused(C, match):
    with pytest.raises(ValueError, match=match):
        AnisotropicProperties3D(C)


@pytest.mark.parametrize("rounding", [-1e-15, 0.0, 1e-15])
def test_from_compliance_refuses_a_singular_compliance_whatever_the_rounding(monkeypatch, rounding):
    """D6 MT-002: at a Poisson's ratio of 0.5 an eigenvalue is exactly 0; rounding gives it either sign."""
    exact = np.linalg.eigvalsh

    def rounded(a):
        w = exact(a)
        w[np.abs(w) < 1e-14 * np.max(np.abs(w))] = 0.0
        return w + rounding * np.max(np.abs(w))

    def isotropic(E, nu):
        S = np.diag([1.0, 1.0, 1.0, *3 * [2.0 * (1.0 + nu)]])
        S[:3, :3] -= nu * (np.ones((3, 3)) - np.eye(3))
        return S / E

    monkeypatch.setattr(np.linalg, "eigvalsh", rounded)
    for E in (1.0, 2.0e6, 3.0e9, 2.0e11):
        with pytest.raises(ValueError, match="not thermodynamically admissible"):
            AnisotropicProperties3D.from_compliance(isotropic(E, 0.5))
        assert np.all(np.isfinite(AnisotropicProperties3D.from_compliance(isotropic(E, 0.5 - 1e-9)).C))


@pytest.mark.parametrize(
    "S, match",
    [
        (np.eye(5), "6 x 6"),
        (np.diag([1.0, 1.0, 1.0, 1.0, 1.0, np.inf]), "non-finite"),
        (np.diag([1.0, 1.0, 1.0, 1.0, 1.0, 0.0]), "positive definite"),
    ],
)
def test_inadmissible_compliance_is_refused(S, match):
    with pytest.raises(ValueError, match=match):
        AnisotropicProperties3D.from_compliance(S)


def test_stiffness_is_stored_read_only_and_compared_by_value(cfrp):
    C = cfrp.elastic.stiffness_matrix()
    a = AnisotropicProperties3D(C)
    C[0, 0] = 0.0
    assert a.C[0, 0] > 0.0
    with pytest.raises(ValueError):
        a.C[0, 0] = 1.0
    b = AnisotropicProperties3D(cfrp.elastic.stiffness_matrix())
    assert a == b and hash(a) == hash(b)
    assert _close(AnisotropicProperties3D.from_compliance(cfrp.elastic.compliance_matrix()).C, a.C)


# ------------------------------------------------------- monoclinic condensation
def _monoclinic(cfrp, theta=25.0):
    return rotate_stiffness_3d(cfrp.elastic.stiffness_matrix(), theta)


def test_reduced_stiffness_of_monoclinic_c_matches_closed_form(cfrp):
    C = _monoclinic(cfrp)
    a = AnisotropicProperties3D(C)
    ip = [0, 1, 5]
    # sigma_33 = 0 eliminates eps_33; the transverse shear block decouples
    Q = C[np.ix_(ip, ip)] - np.outer(C[ip, 2], C[2, ip]) / C[2, 2]
    assert _close(a.reduced_stiffness(), Q)
    assert _close(a.transverse_shear_stiffness(), C[np.ix_([3, 4], [3, 4])])
    assert abs(a.reduced_stiffness()[0, 2]) > 1e-3 * a.reduced_stiffness()[0, 0]  # Q16 kept
    assert abs(a.transverse_shear_stiffness()[0, 1]) > 0.0  # Q_s off-diagonal kept


# ----------------------------------------------------------- what refuses what
def test_symmetry_checks(cfrp):
    C = cfrp.elastic.stiffness_matrix()
    assert is_orthotropic(C) and is_monoclinic_z(C)
    Cz = rotate_stiffness_3d(C, 30.0)
    assert is_monoclinic_z(Cz) and not is_orthotropic(Cz)
    Cx = rotate_stiffness_to_axes(C, ply_axes_3d(0.0, [0, 1, 0], [0, 0, 1]))  # 1 axis onto y: still orthotropic
    assert is_orthotropic(Cx)
    tilted = rotate_stiffness_to_axes(C, ply_axes_3d(30.0, [1, 0, 0], [0, np.cos(0.4), np.sin(0.4)]))
    assert not is_monoclinic_z(tilted)


def test_ply_refuses_a_stiffness_not_monoclinic_about_z(cfrp):
    tilted = rotate_stiffness_to_axes(
        cfrp.elastic.stiffness_matrix(), ply_axes_3d(30.0, [1, 0, 0], [0, np.cos(0.4), np.sin(0.4)])
    )
    card = _general(cfrp, tilted)
    with pytest.raises(ValueError, match="monoclinic about z"):
        Ply(card, 1e-3)
    Ply(_general(cfrp, _monoclinic(cfrp)), 1e-3)  # monoclinic is accepted


def test_pagano_and_navier_refuse_a_stiffness_that_is_not_orthotropic(cfrp):
    card = _general(cfrp, _monoclinic(cfrp))
    lam = Laminate.from_angles(card, [0, 90, 0], 1e-3)  # plies at 0 and 90 degrees pass the angle check
    with pytest.raises(ValueError, match="orthotropic"):
        PaganoPlate(lam, 0.03, 0.03)
    with pytest.raises(ValueError, match="orthotropic"):
        NavierPlate(FSDTModel(), lam, 0.03, 0.03)


# ----------------------------------------------------------------- temperature
def test_temperature_table_interpolates_a_general_stiffness(cfrp):
    cold = _general(cfrp, suffix="")
    hot_el = cfrp.elastic.with_updates(E2=0.6 * cfrp.elastic.E2, G12=0.5 * cfrp.elastic.G12)
    hot = cfrp.with_elastic(hot_el)
    table = TemperatureDependentMaterial({20.0: cold, 120.0: hot})
    card = table.at_temperature(45.0)
    assert isinstance(card.elastic, AnisotropicProperties3D)
    expected = 0.75 * cfrp.elastic.stiffness_matrix() + 0.25 * hot_el.stiffness_matrix()
    assert _close(card.elastic.C, expected)
    assert _close(table.at_temperature(120.0).elastic.stiffness_matrix(), hot_el.stiffness_matrix())
    # every card orthotropic: the constants are interpolated, as before
    assert isinstance(TemperatureDependentMaterial({20.0: cfrp, 120.0: hot}).at_temperature(45.0).elastic,
                      ElasticProperties3D)


def test_strengths_are_read_in_the_axes_of_c(cfrp):
    """A C turned by 90 degrees as a material: the fibre lies along y, but a uniaxial
    Nx is checked against Xt, not Yt, because strengths are read in the axes of C.
    The class docstring says so; give the material in fibre axes and turn the ply."""
    strength = cfrp.strength
    rotated = Laminate([Ply(_general(cfrp, _monoclinic(cfrp, 90.0)), 1e-3, 0.0)])
    turned_ply = Laminate([Ply(cfrp, 1e-3, 90.0)])
    assert _close(integrate_abd(rotated), integrate_abd(turned_ply), rtol=1e-11)
    h, Nx = 1e-3, 1e5
    wrong = first_ply_failure(rotated, N=[Nx, 0.0, 0.0], criterion="max_stress")
    right = first_ply_failure(turned_ply, N=[Nx, 0.0, 0.0], criterion="max_stress")
    assert wrong.load_factor == pytest.approx(strength.Xt * h / Nx, rel=1e-10)
    assert right.load_factor == pytest.approx(strength.Yt * h / Nx, rel=1e-10)
