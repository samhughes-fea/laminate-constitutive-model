"""Pagano's exact 3D solution for a simply supported cross-ply plate (R10)."""

import numpy as np
import pytest

from laminate_constitutive_model import Laminate, PaganoPlate, integrate_abd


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
