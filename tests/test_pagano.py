"""Pagano's exact 3D solution for a simply supported cross-ply plate (R10)."""

import numpy as np
import pytest

from laminate_constitutive_model import (
    ElasticProperties3D,
    Laminate,
    MaterialCard,
    PaganoPlate,
    Ply,
    StrengthProperties3D,
    integrate_abd,
)


def _navier_clpt_deflection(laminate, a, b, q0=1.0):
    # Thin-plate (CLPT) Navier solution for a specially orthotropic plate, m = n = 1
    D = integrate_abd(laminate)[3:, 3:]
    p, q = np.pi / a, np.pi / b
    return q0 / (D[0, 0] * p**4 + 2 * (D[0, 1] + 2 * D[2, 2]) * p**2 * q**2 + D[1, 1] * q**4)


def test_face_tractions(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 90, 0], 1e-3 / 3)
    prof = PaganoPlate(lam, 0.01, 0.01, q0=2.0).profile(11)
    assert prof.sigma_z[0] == pytest.approx(0.0, abs=1e-12)
    assert prof.sigma_z[-1] == pytest.approx(2.0, rel=1e-10)
    for tau in (prof.tau_xz, prof.tau_yz):
        assert abs(tau[0]) < 1e-9 and abs(tau[-1]) < 1e-9


def test_interface_continuity(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 90, 90, 0], 0.25e-3)
    prof = PaganoPlate(lam, 0.01, 0.02).profile(5)
    # each interface appears twice, as the top of one ply and the bottom of the next
    for k in range(lam.n_plies - 1):
        top, bottom = 5 * k + 4, 5 * (k + 1)
        assert prof.z[top] == pytest.approx(prof.z[bottom])
        for field in (prof.u, prof.v, prof.w, prof.sigma_z, prof.tau_xz, prof.tau_yz):
            assert field[top] == pytest.approx(field[bottom], rel=1e-9, abs=1e-12 * np.abs(field).max())


def test_thin_plate_limit_approaches_clpt(cfrp):
    h = 1e-3
    lam = Laminate.from_angles(cfrp, [0, 90, 0], h / 3)
    excess = []
    for S in (100.0, 200.0):
        a = S * h
        ratio = PaganoPlate(lam, a, a).centre_deflection() / _navier_clpt_deflection(lam, a, a)
        excess.append(ratio - 1.0)
    assert 0.0 < excess[1] < 2e-3
    # the shear-deformation excess falls as 1 / S^2
    assert excess[0] / excess[1] == pytest.approx(4.0, rel=0.05)


def test_angle_ply_is_refused(cfrp):
    with pytest.raises(ValueError):
        PaganoPlate(Laminate.from_angles(cfrp, [45, -45], 0.5e-3), 0.01, 0.01)


def test_four_layer_plate_matches_published_values():
    # [0/90/90/0] square plate, E1/E2 = 25, G12 = G13 = 0.5 E2, G23 = 0.2 E2, nu = 0.25:
    # exact values of Pagano and Hatfield (1972), as tabulated by Natarajan et al. (2013,
    # Table 2) and Lohani et al. (2007, Table 4), to the three or four digits printed
    E2 = 1e9
    card = MaterialCard(
        name="Pagano",
        elastic=ElasticProperties3D(E1=25 * E2, E2=E2, E3=E2, v12=0.25, v23=0.25, v13=0.25,
                                    G12=0.5 * E2, G23=0.2 * E2, G13=0.5 * E2),
        strength=StrengthProperties3D(1.0, 1.0, 1.0, 1.0, 1.0),
    )
    lam = Laminate.from_angles(card, [0, 90, 90, 0], 0.25)
    published = {
        10: {"sigma_x": 0.559, "sigma_y": 0.403, "tau_xz": 0.301},
        100: {"sigma_x": 0.539, "sigma_y": 0.271, "tau_xz": 0.339, "w": 0.4347},
        4: {"tau_yz": 0.292},
    }
    for S, values in published.items():
        plate = PaganoPlate(lam, S, S)
        nd = plate.nondimensional()
        prof = plate.profile(41)
        k = int(np.flatnonzero(np.isclose(prof.z, 0.25))[0])  # sigma_y at z = h/4
        computed = {"w": nd["w"], "sigma_x": nd["sigma_x_top"], "sigma_y": prof.sigma_y[k] / S**2,
                    "tau_xz": nd["tau_xz_mid"], "tau_yz": nd["tau_yz_mid"]}
        for name, value in values.items():
            assert computed[name] == pytest.approx(value, rel=1e-2), (S, name)


def test_rectangular_three_layer_plate_matches_independent_exact_solution():
    # [0/90/0], equal plies, b = 3a, the Pagano material: centre deflection of the exact
    # state-space solution of Loredo (2014), as tabulated by Loredo and Castel (2013,
    # arXiv:1311.1463, Table 2) to five digits. An independent exact computation, so it
    # checks the transfer-matrix solution itself, thick plates included (LM-001).
    E2 = 1e9
    card = MaterialCard(
        name="Pagano",
        elastic=ElasticProperties3D(E1=25 * E2, E2=E2, E3=E2, v12=0.25, v23=0.25, v13=0.25,
                                    G12=0.5 * E2, G23=0.2 * E2, G13=0.5 * E2),
        strength=StrengthProperties3D(1.0, 1.0, 1.0, 1.0, 1.0),
    )
    lam = Laminate.from_angles(card, [0, 90, 0], 1.0 / 3.0)
    exact = {2: 8.1659, 4: 2.8211, 10: 0.91891, 100: 0.50766}
    for S, w in exact.items():
        assert PaganoPlate(lam, S, 3 * S).nondimensional()["w"] == pytest.approx(w, rel=1e-4), S


@pytest.mark.parametrize("angles", [[0], [0, 90, 90, 0]])
@pytest.mark.parametrize("wavelength", [0.5, 0.3, 0.1])
def test_short_load_wavelength_meets_the_face_tractions(cfrp, angles, wavelength):
    """The solution holds when the load's half-wave is short against the thickness (D6 LM-010)."""
    lam = Laminate.from_angles(cfrp, angles, 1e-3 / len(angles))
    prof = PaganoPlate(lam, 1e-3 * wavelength, 1e-3 * wavelength).profile(3)
    assert prof.sigma_z[0] == pytest.approx(0.0, abs=1e-12)
    assert prof.sigma_z[-1] == pytest.approx(1.0, rel=1e-10)
    assert max(abs(prof.tau_xz[-1]), abs(prof.tau_yz[-1])) < 1e-10
    # a high half-wave number on a larger plate is the same problem
    harmonic = PaganoPlate(lam, 7e-3 * wavelength, 7e-3 * wavelength, m=7, n=7).profile(3)
    np.testing.assert_allclose(harmonic.w, prof.w, rtol=1e-9, atol=1e-12 * np.abs(prof.w).max())


def test_short_load_wavelength_approaches_the_half_space():
    """Isotropic plate, sinusoidal load of wavenumber k: w = 2 (1 - nu^2) q0 / (E k) on a half-space (D6 LM-010)."""
    E, nu = 70e9, 0.3
    card = MaterialCard("iso", ElasticProperties3D.isotropic(E, nu), None)
    a = 0.05
    plate = PaganoPlate(Laminate.from_angles(card, [0], 1.0), a, a)
    top = plate.state_at(0.5)[0]
    assert top[2] == pytest.approx(2.0 * (1.0 - nu**2) / (E * np.sqrt(2.0) * np.pi / a), rel=1e-10)


def test_nondimensional_shear_is_taken_on_the_mid_plane(cfrp):
    """Unequal plies whose mid-plane is not a sample point of the profile (D6 LM-011)."""
    lam = Laminate([Ply(cfrp, 0.3e-3, 0.0), Ply(cfrp, 0.7e-3, 90.0)])
    plate = PaganoPlate(lam, 10e-3, 10e-3)
    state, _ = plate.state_at(lam.mid_plane)
    nd = plate.nondimensional()
    assert nd["tau_xz_mid"] == pytest.approx(state[3] / 10.0, rel=1e-8)
    assert nd["tau_yz_mid"] == pytest.approx(state[4] / 10.0, rel=1e-8)
