"""One call recovers ply stress and strain from mid-plane strain and curvature."""

import numpy as np
import pytest

from laminate_constitutive_model import (
    ElasticProperties3D,
    FSDTModel,
    HygrothermalEngine,
    HygrothermalState,
    Laminate,
    LayerwiseModel,
    MaterialCard,
    NavierPlate,
    PaganoPlate,
    RefinedZigZagModel,
    integrate_abd,
    ply_stress_strain,
)
from laminate_constitutive_model.laminate_kinematics import strain_operators_at

E2 = 1e9
PAGANO_CARD = MaterialCard(
    name="Pagano",
    elastic=ElasticProperties3D(E1=25 * E2, E2=E2, E3=E2, v12=0.25, v23=0.25, v13=0.25,
                                G12=0.5 * E2, G23=0.2 * E2, G13=0.5 * E2),
    strength=None,
)


def test_ply_stress_strain_matches_hand_assembly(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 45, -45, 90], 0.25e-3)
    eps0 = np.array([1.0e-4, -2.0e-5, 3.0e-5])
    kappa = np.array([0.8, -0.2, 0.1])
    recovered = ply_stress_strain(lam, eps0, kappa)
    assert recovered.ply_index.tolist() == [0, 0, 0, 1, 1, 1, 2, 2, 2, 3, 3, 3]
    assert recovered.position.tolist() == ["bottom", "mid", "top"] * 4
    row = 0
    for i, (ply, (zb, zt)) in enumerate(zip(lam.plies, lam.ply_bounds())):
        for pos, z in (("bottom", zb), ("mid", 0.5 * (zb + zt)), ("top", zt)):
            eps = eps0 + z * kappa
            sigma = ply.Q_bar @ eps
            assert recovered.ply_index[row] == i
            assert recovered.position[row] == pos
            assert recovered.z[row] == pytest.approx(z)
            assert recovered.strain_global[row] == pytest.approx(eps)
            assert recovered.strain_mechanical[row] == pytest.approx(eps)
            assert recovered.stress_global[row] == pytest.approx(sigma)
            assert recovered.strain_material[row] == pytest.approx(ply.to_material_strain(eps))
            assert recovered.stress_material[row] == pytest.approx(ply.to_material_stress(sigma))
            row += 1


def test_membrane_resultants_rebuild_from_recovered_stress(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 90, 90, 0], 0.25e-3)
    abd = integrate_abd(lam)
    eps0 = np.array([2.0e-4, 0.0, 0.0])
    kappa = np.zeros(3)
    nm = abd @ np.concatenate([eps0, kappa])
    recovered = ply_stress_strain(lam, eps0, kappa, positions=("mid",))
    n_from_plies = sum(sigma * ply.thickness for ply, sigma in zip(lam.plies, recovered.stress_global))
    assert n_from_plies == pytest.approx(nm[:3], rel=1e-12)


def test_hygrothermal_state_is_taken_off_the_mechanical_strain(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 90], 0.5e-3)
    state = HygrothermalState(delta_temperature=40.0)
    recovered = ply_stress_strain(lam, np.zeros(3), np.zeros(3), positions=("mid",), state=state)
    engine = HygrothermalEngine()
    for row, ply in enumerate(lam.plies):
        z = recovered.z[row]
        eps_ht = engine.global_free_strain(ply, state, z, lam.offset)
        assert recovered.strain_global[row] == pytest.approx(0.0)
        assert recovered.strain_mechanical[row] == pytest.approx(-eps_ht)
        assert recovered.stress_global[row] == pytest.approx(ply.Q_bar @ (-eps_ht))


def test_unknown_position_is_refused(cfrp):
    lam = Laminate.from_angles(cfrp, [0], 1e-3)
    with pytest.raises(ValueError, match="positions"):
        ply_stress_strain(lam, np.zeros(3), np.zeros(3), positions=("centre",))


def test_bending_resultants_rebuild_from_face_samples(cfrp):
    # R8 Section 3.4: the stress is linear in each ply, so its bottom and top samples
    # integrate exactly to N and M
    lam = Laminate.from_angles(cfrp, [0, 30, -60, 90], 0.25e-3)
    eps0, kappa = np.array([2.0e-4, -5.0e-5, 1.0e-5]), np.array([0.5, 0.2, -0.3])
    rec = ply_stress_strain(lam, eps0, kappa, positions=("bottom", "top"))
    N, M = np.zeros(3), np.zeros(3)
    for k in range(lam.n_plies):
        sb, st = rec.stress_global[2 * k], rec.stress_global[2 * k + 1]
        zb, zt = rec.z[2 * k], rec.z[2 * k + 1]
        N += 0.5 * (sb + st) * (zt - zb)
        M += (zt - zb) / 6.0 * (sb * (2 * zb + zt) + st * (zb + 2 * zt))
    nm = integrate_abd(lam) @ np.concatenate([eps0, kappa])
    assert N == pytest.approx(nm[:3], rel=1e-12, abs=1e-12 * np.abs(nm[:3]).max())
    assert M == pytest.approx(nm[3:], rel=1e-12, abs=1e-12 * np.abs(nm[3:]).max())


# --- enrichment strains of the full zig-zag and layerwise theories (R8.4) ---------------

ENRICHED = [RefinedZigZagModel(), LayerwiseModel(), LayerwiseModel(sublayers=3)]


@pytest.mark.parametrize("model", ENRICHED, ids=repr)
@pytest.mark.parametrize("offset", [0.0, 0.4e-3])
def test_enriched_stress_rebuilds_the_generalised_resultants(cfrp, model, offset):
    # R8 Section 3.6: with each ply split at the basis nodes the stress is linear in each
    # part, so Simpson's rule on bottom, mid and top integrates E^T sigma (quadratic) exactly
    lam = Laminate.from_angles(cfrp, [0, 30, -60, 90], 0.25e-3, offset=offset)
    section = model.generalized_section(lam)
    basis, m = section.basis, section.n_functions
    rng = np.random.default_rng(39)
    eps0, kappa, grad_a = 1e-4 * rng.normal(size=3), rng.normal(size=3), rng.normal(size=(m, 4))
    n_sub = getattr(model, "sublayers", 1)
    fine = Laminate.from_angles(cfrp, np.repeat([0, 30, -60, 90], n_sub), 0.25e-3 / n_sub, offset=offset)
    rec = ply_stress_strain(fine, eps0, kappa, section=section, grad_a=grad_a)
    resultants = np.zeros(6 + 4 * m)
    for i, (k, z) in enumerate(zip(rec.ply_index, rec.z)):
        side = "below" if rec.position[i] == "top" else "above"
        E, _ = strain_operators_at(basis, z, side)
        weight = fine.plies[k].thickness * (4.0 if rec.position[i] == "mid" else 1.0) / 6.0
        resultants += weight * E.T @ rec.stress_global[i]
    expected = section.C_ee @ np.concatenate([eps0, kappa, grad_a.ravel()])
    for part in (slice(0, 3), slice(3, 6), slice(6, None)):
        assert resultants[part] == pytest.approx(expected[part], rel=1e-10, abs=1e-10 * np.abs(expected[part]).max())


def _plate_point(plate, corner):
    """Generalised strains at the plate centre (sin sin = 1) or a corner (cos cos = 1)."""
    p, q = plate.p, plate.q
    U, V, _, X, Y = plate.amplitudes[:5]
    ax, ay = plate.amplitudes[5:].reshape(-1, 2).T
    zero = np.zeros_like(ax)
    if corner:
        return np.array([0, 0, q * U + p * V]), np.array([0, 0, q * X + p * Y]), np.stack([zero, q * ax, p * ay, zero], 1)
    return np.array([-p * U, -q * V, 0]), np.array([-p * X, -q * Y, 0]), np.stack([-p * ax, zero, zero, -q * ay], 1)


def _worst_plate_error(angles, span, model, enriched=True):
    """Largest ply stress error against Pagano's plate, relative to each component's largest value."""
    lam = Laminate.from_angles(PAGANO_CARD, angles, 1.0 / len(angles))
    plate, exact = NavierPlate(model, lam, span, span), PaganoPlate(lam, span, span).profile(3)
    kw = {"section": plate.section} if enriched else {}
    out = []
    for corner, columns in ((False, (0, 1)), (True, (2,))):
        eps0, kappa, grad_a = _plate_point(plate, corner)
        rec = ply_stress_strain(lam, eps0, kappa, **kw, **({"grad_a": grad_a} if enriched else {}))
        assert rec.z == pytest.approx(exact.z)
        for c in columns:
            ref = (exact.sigma_x, exact.sigma_y, exact.tau_xy)[c]
            out.append(np.abs(rec.stress_global[:, c] - ref).max() / np.abs(ref).max())
    return max(out)


@pytest.mark.parametrize("angles", [[0, 90, 90, 0], [0, 90, 0]], ids=str)
@pytest.mark.parametrize(
    "model, at_4, at_10", [(RefinedZigZagModel(), 0.16, 0.035), (LayerwiseModel(sublayers=4), 0.04, 0.01)], ids=repr
)
def test_enriched_ply_stress_against_pagano(angles, model, at_4, at_10):
    assert _worst_plate_error(angles, 4.0, model) < at_4
    assert _worst_plate_error(angles, 10.0, model) < at_10
    # eps0 + z kappa of the same solution, without the enrichment strains, is far off
    assert _worst_plate_error(angles, 4.0, model, enriched=False) > 0.5
    assert _worst_plate_error(angles, 10.0, model, enriched=False) > 0.15


def test_model_and_its_section_give_the_same_stress(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 45, 90], 0.25e-3)
    model, grad_a = LayerwiseModel(), np.arange(8.0).reshape(2, 4)
    args = (lam, [1e-4, 0.0, 0.0], [0.5, 0.0, 0.1])
    by_model = ply_stress_strain(*args, section=model, grad_a=grad_a)
    by_section = ply_stress_strain(*args, section=model.generalized_section(lam), grad_a=grad_a.ravel())
    assert np.array_equal(by_model.stress_material, by_section.stress_material)


def test_free_strain_is_taken_off_the_enriched_strain(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 90], 0.5e-3)
    state, zero = HygrothermalState(delta_temperature=40.0), np.zeros(3)
    kw = {"section": RefinedZigZagModel(), "grad_a": [[1.0, 2.0, 3.0, 4.0]]}
    both = ply_stress_strain(lam, zero, zero, state=state, **kw).stress_global
    parts = ply_stress_strain(lam, zero, zero, **kw).stress_global + ply_stress_strain(lam, zero, zero, state=state).stress_global
    assert both == pytest.approx(parts, rel=1e-12, abs=1e-12 * np.abs(parts).max())


@pytest.mark.parametrize("model", [FSDTModel(), RefinedZigZagModel(condensed=True), LayerwiseModel(condensed=True)], ids=repr)
def test_a_section_without_enrichment_needs_no_gradients(cfrp, model):
    lam = Laminate.from_angles(cfrp, [0, 90], 0.5e-3)
    args = (lam, [1e-4, 0.0, 0.0], [0.5, 0.0, 0.1])
    plain = ply_stress_strain(*args).stress_global
    assert np.array_equal(ply_stress_strain(*args, section=model).stress_global, plain)
    assert np.array_equal(ply_stress_strain(*args, section=model, grad_a=np.zeros((0, 4))).stress_global, plain)


def test_inconsistent_enrichment_input_is_refused(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 90], 0.5e-3)
    zero, one = np.zeros(3), np.ones((1, 4))
    with pytest.raises(ValueError, match="is required"):
        ply_stress_strain(lam, zero, zero, section=RefinedZigZagModel())
    with pytest.raises(ValueError, match="needs the section"):
        ply_stress_strain(lam, zero, zero, grad_a=one)
    with pytest.raises(ValueError, match="must have shape"):
        ply_stress_strain(lam, zero, zero, section=RefinedZigZagModel(), grad_a=np.ones((2, 4)))
    with pytest.raises(ValueError, match="must have shape"):
        ply_stress_strain(lam, zero, zero, section=FSDTModel(), grad_a=one)
    other = RefinedZigZagModel().generalized_section(lam.with_offset(1e-3))
    with pytest.raises(ValueError, match="other ply interfaces"):
        ply_stress_strain(lam, zero, zero, section=other, grad_a=one)
