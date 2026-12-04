"""Navier solution of the plate theories against Pagano's exact solution (R10 Section 3.6, V7)."""

import numpy as np
import pytest

from laminate_constitutive_model import (
    CLPTModel,
    ElasticProperties3D,
    FSDTModel,
    Laminate,
    LayerwiseModel,
    MaterialCard,
    NavierPlate,
    PaganoPlate,
    RefinedZigZagModel,
    StrengthProperties3D,
    integrate_abd,
)

E2 = 1e9
CARD = MaterialCard(
    name="Pagano",
    elastic=ElasticProperties3D(E1=25 * E2, E2=E2, E3=E2, v12=0.25, v23=0.25, v13=0.25,
                                G12=0.5 * E2, G23=0.2 * E2, G13=0.5 * E2),
    strength=StrengthProperties3D(1.0, 1.0, 1.0, 1.0, 1.0),
)
STACKS = ([0, 90, 90, 0], [0, 90, 0])
SPANS = (4, 10, 20, 50, 100)
QUANTITIES = ("w", "sigma_x_top", "tau_xz_mid", "tau_yz_mid")
THEORIES = {
    "CLPT": CLPTModel(),
    "FSDT": FSDTModel(),
    "RZT, condensed": RefinedZigZagModel(condensed=True),
    "RZT": RefinedZigZagModel(),
    "Layerwise, 4 per ply": LayerwiseModel(sublayers=4),
}
# largest relative error at a/h = 4 and at a/h = 10 to 100 (the V7 envelopes)
ENVELOPES = {
    "CLPT": (0.80, 0.45),
    "FSDT": (0.47, 0.14),
    "RZT, condensed": (0.47, 0.14),
    "RZT": (0.16, 0.035),
    "Layerwise, 4 per ply": (0.04, 0.006),
}


def _stack(angles):
    return Laminate.from_angles(CARD, angles, 1.0 / len(angles))


@pytest.fixture(scope="module")
def errors():
    out = {}
    for angles in STACKS:
        lam = _stack(angles)
        for S in SPANS:
            exact = PaganoPlate(lam, S, S).nondimensional()
            for name, model in THEORIES.items():
                nd = NavierPlate(model, lam, S, S).nondimensional()
                out[tuple(angles), S, name] = {k: nd[k] / exact[k] - 1.0 for k in QUANTITIES}
    return out


def test_clpt_matches_closed_form():
    lam = _stack([0, 90, 0])
    D = integrate_abd(lam)[3:, 3:]
    for S in (4.0, 100.0):
        p = np.pi / S
        w = 1.0 / (D[0, 0] * p**4 + 2 * (D[0, 1] + 2 * D[2, 2]) * p**4 + D[1, 1] * p**4)
        assert NavierPlate(CLPTModel(), lam, S, S).centre_deflection() == pytest.approx(w, rel=1e-12)


def test_fsdt_matches_hand_assembled_system():
    lam = _stack([0, 90, 0])
    D = integrate_abd(lam)[3:, 3:]
    As = FSDTModel().transverse_shear_matrix(lam)
    A44, A55 = As[0, 0], As[1, 1]
    for S in SPANS:
        p = q = np.pi / S
        K = np.array([
            [A55 * p * p + A44 * q * q, A55 * p, A44 * q],
            [A55 * p, D[0, 0] * p * p + D[2, 2] * q * q + A55, (D[0, 1] + D[2, 2]) * p * q],
            [A44 * q, (D[0, 1] + D[2, 2]) * p * q, D[2, 2] * p * p + D[1, 1] * q * q + A44],
        ])
        w = np.linalg.solve(K, [1.0, 0.0, 0.0])[0]
        assert NavierPlate(FSDTModel(), lam, S, S).centre_deflection() == pytest.approx(w, rel=1e-12)


def test_fsdt_matches_published_values():
    # [0/90/90/0], k = 5/6: Reddy and Chao (1981), as tabulated by Natarajan et al. (2013, Table 2)
    published = {
        10: {"w": 0.6628, "sigma_x": 0.4989, "sigma_y": 0.3615, "tau_xz": 0.1667},
        100: {"w": 0.4337, "sigma_x": 0.5382, "sigma_y": 0.2705, "tau_xz": 0.1780},
    }
    lam = _stack([0, 90, 90, 0])
    for S, values in published.items():
        plate = NavierPlate(FSDTModel(), lam, S, S)
        nd = plate.nondimensional()
        computed = {"w": nd["w"], "sigma_x": nd["sigma_x_top"],
                    "sigma_y": plate.in_plane_stress(0.25, side="below")[1] / S**2,
                    "tau_xz": plate.transverse_shear_stress(0.0)[0] / S}
        for name, value in values.items():
            assert computed[name] == pytest.approx(value, rel=1e-3), (S, name)


@pytest.mark.parametrize("angles", STACKS)
@pytest.mark.parametrize("name", list(THEORIES))
def test_equilibrium_shear_vanishes_on_top_face(angles, name):
    lam = _stack(angles)
    plate = NavierPlate(THEORIES[name], lam, 4.0, 4.0)
    zs = np.linspace(lam.z_interfaces[0], lam.z_interfaces[-1], 41)
    scale = max(np.abs(plate.equilibrium_shear_stress(z)).max() for z in zs)
    assert np.abs(plate.equilibrium_shear_stress(lam.z_interfaces[-1])).max() < 1e-12 * scale


@pytest.mark.parametrize("angles", STACKS)
def test_layerwise_one_layer_per_ply_equals_rzt(angles):
    lam = _stack(angles)
    for S in SPANS:
        lw = NavierPlate(LayerwiseModel(), lam, S, S).nondimensional()
        rzt = NavierPlate(RefinedZigZagModel(), lam, S, S).nondimensional()
        for k in QUANTITIES:
            assert lw[k] == pytest.approx(rzt[k], rel=1e-9), (S, k)


@pytest.mark.parametrize("name", list(THEORIES))
def test_theory_error_envelopes(errors, name):
    thick, rest = ENVELOPES[name]
    for angles in STACKS:
        for S in SPANS:
            worst = max(abs(e) for e in errors[tuple(angles), S, name].values())
            assert worst <= (thick if S == 4 else rest), (angles, S)


def test_theories_converge_in_the_thin_limit(errors):
    for (angles, S, name), errs in errors.items():
        if S == 100:
            assert max(abs(e) for e in errs.values()) < 1e-2, (angles, name)


def test_enriched_theories_rank_by_deflection_error(errors):
    # at a/h = 4 each richer theory predicts the deflection better
    for angles in STACKS:
        w = [abs(errors[tuple(angles), 4, name]["w"]) for name in ("CLPT", "FSDT", "RZT", "Layerwise, 4 per ply")]
        assert w == sorted(w, reverse=True)


def test_angle_ply_is_refused():
    with pytest.raises(ValueError):
        NavierPlate(FSDTModel(), Laminate.from_angles(CARD, [45, -45], 0.5), 10.0, 10.0)
