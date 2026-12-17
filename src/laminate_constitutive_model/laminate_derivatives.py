"""Derivatives of the ply and laminate law with respect to ply angle and ply thickness.

These are the layup sensitivities a design or section solver needs alongside the
stress gradients of the exposures (``*_exposure_gradient``): the rotated ply
stiffness, the rotated free strain, the ABD matrix, the free (hygrothermal)
resultants and the transverse shear stiffness, each differentiated with respect to the angle and the thickness of
every ply [R12].

Conventions
-----------
- **Angles are in degrees, and so are the derivatives:** every angle derivative is
  per degree, ``d/d theta_deg = (pi / 180) d/d theta_rad``. Multiply by
  ``180 / pi`` for a derivative per radian.
- **Thickness derivatives hold a surface fixed.** A change of ply k's thickness
  moves every interface above it. ``fixed_surface="mid-plane"`` (the default) keeps
  ``Laminate.offset``, so the reference surface (z = 0) and the mid-plane
  (z = offset) both stay where they are and the two faces move apart by half the
  change each. ``"bottom"`` and ``"top"`` keep that face fixed instead, and the
  offset moves with the mid-plane (a skin laid up on a tool).
- **Free strain fields.** A :class:`HygrothermalState` is defined in laminate
  coordinates, about the mid-plane, so under a thickness change the plies move
  through a field that stays in place. A :class:`ThroughThicknessProfile` is
  written in each ply's own coordinate zeta in [-1, 1], so it stretches with its
  ply. Both are the derivatives of :meth:`HygrothermalEngine.resultants` as it is
  defined for that state.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Optional, Tuple

import numpy as np

from .laminate_hygrothermal import HygrothermalEngine, HygrothermalState, ThroughThicknessState
from .laminate_materials_3d import reuter_matrix_3d, strain_rotation_3d, stress_rotation_3d
from .laminate_mechanics import reuter_matrix, shear_transformation, stress_transformation

if TYPE_CHECKING:  # pragma: no cover - typing only
    from .laminate_mechanics import Laminate

__all__ = [
    "FIXED_SURFACES",
    "abd_derivatives",
    "free_resultant_derivatives",
    "interface_derivatives",
    "rotate_stiffness_3d_derivative",
    "rotate_strain_3d_derivative",
    "strain_rotation_3d_derivative",
    "stress_rotation_3d_derivative",
    "transform_reduced_stiffness_derivative",
    "transform_shear_stiffness_derivative",
    "transverse_shear_derivatives",
]

_PER_DEGREE = np.pi / 180.0

#: Surfaces a thickness derivative can hold fixed, with the rate at which the bottom
#: face moves per unit change of any ply's thickness.
FIXED_SURFACES = {"mid-plane": -0.5, "bottom": 0.0, "top": -1.0}

_PLANE = [0, 1, 5]


# ---------------------------------------------------------------------------
# Rotation matrices
# ---------------------------------------------------------------------------
def _stress_rotation_rate(theta_deg: float) -> np.ndarray:
    """d T_sigma / d theta per radian, 6 x 6."""
    t = np.radians(theta_deg)
    c, s = np.cos(t), np.sin(t)
    c2, s2 = np.cos(2.0 * t), np.sin(2.0 * t)
    return np.array(
        [
            [-s2, s2, 0.0, 0.0, 0.0, 2.0 * c2],
            [s2, -s2, 0.0, 0.0, 0.0, -2.0 * c2],
            [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, -s, -c, 0.0],
            [0.0, 0.0, 0.0, c, -s, 0.0],
            [-c2, c2, 0.0, 0.0, 0.0, -2.0 * s2],
        ]
    )


def stress_rotation_3d_derivative(theta_deg: float) -> np.ndarray:
    """Angle derivative of the stress Bond matrix, per degree.

    d T_sigma / d theta of :func:`stress_rotation_3d` (R12.2).

    Parameters
    ----------
    theta_deg : float
        Ply angle [deg].

    Returns
    -------
    numpy.ndarray
        6 x 6 matrix in Voigt order [11, 22, 33, 23, 13, 12] [1/deg].
    """
    return _PER_DEGREE * _stress_rotation_rate(theta_deg)


def strain_rotation_3d_derivative(theta_deg: float) -> np.ndarray:
    """Angle derivative of the engineering-strain Bond matrix, per degree.

    d T_eps / d theta = R (d T_sigma / d theta) R^-1 (R12.3).

    Parameters
    ----------
    theta_deg : float
        Ply angle [deg].

    Returns
    -------
    numpy.ndarray
        6 x 6 matrix in Voigt order [11, 22, 33, 23, 13, 12] [1/deg].
    """
    R = reuter_matrix_3d()
    return R @ stress_rotation_3d_derivative(theta_deg) @ np.linalg.inv(R)


def rotate_stiffness_3d_derivative(C: np.ndarray, theta_deg: float) -> np.ndarray:
    """Angle derivative of the rotated 3D stiffness, per degree.

    With C_bar = T_sigma(theta)^-1 C T_eps(theta) (:func:`rotate_stiffness_3d`) and
    T(theta)^-1 = T(-theta),

        d C_bar / d theta = -T_sigma'(-theta) C T_eps(theta) + T_sigma(-theta) C T_eps'(theta)

    (R12.4). ``C`` may be any 6 x 6 stiffness in material axes; nothing assumes it is
    orthotropic.

    Parameters
    ----------
    C : array_like
        6 x 6 stiffness in material axes [Pa].
    theta_deg : float
        Ply angle [deg].

    Returns
    -------
    numpy.ndarray
        6 x 6 derivative in global axes [Pa/deg].

    Examples
    --------
    >>> import numpy as np
    >>> from laminate_constitutive_model import ElasticProperties3D, rotate_stiffness_3d_derivative
    >>> C = ElasticProperties3D.isotropic(70e9, 0.3).stiffness_matrix()
    >>> bool(np.abs(rotate_stiffness_3d_derivative(C, 30.0)).max() < 1e-3)
    True
    """
    C = np.asarray(C, dtype=float)
    return -stress_rotation_3d_derivative(-theta_deg) @ C @ strain_rotation_3d(theta_deg) + stress_rotation_3d(
        -theta_deg
    ) @ C @ strain_rotation_3d_derivative(theta_deg)


def rotate_strain_3d_derivative(strain_material: np.ndarray, theta_deg: float) -> np.ndarray:
    """Angle derivative of a material-axes strain rotated to global axes, per degree.

    eps_global = T_eps(theta)^-1 eps_material = T_eps(-theta) eps_material, so
    d eps_global / d theta = -T_eps'(-theta) eps_material (R12.5). Applied to an
    expansion vector it gives the derivative of the rotated expansion coefficients;
    applied to a free strain, the derivative of the rotated free strain. Every one of
    the six components may be non-zero.

    Parameters
    ----------
    strain_material : array_like
        Strain in material axes, Voigt order [11, 22, 33, 23, 13, 12], engineering
        shear, shape (6,) or (..., 6).
    theta_deg : float
        Ply angle [deg].

    Returns
    -------
    numpy.ndarray
        Derivative in global axes [xx, yy, zz, yz, xz, xy], same shape [1/deg].
    """
    eps = np.asarray(strain_material, dtype=float)
    return -eps @ strain_rotation_3d_derivative(-theta_deg).T


def transform_reduced_stiffness_derivative(Q: np.ndarray, theta_deg: float) -> np.ndarray:
    """Angle derivative of the plane-stress stiffness Q_bar, per degree.

    Q_bar = T(-theta) Q R T(theta) R^-1 (:func:`transform_reduced_stiffness`), so

        d Q_bar / d theta = -T'(-theta) Q R T(theta) R^-1 + T(-theta) Q R T'(theta) R^-1

    (R12.6). ``Q`` may be any 3 x 3 stiffness, including one with Q16 and Q26 in
    material axes. For an orthotropic ``Q`` it equals the derivative of the
    invariant form (R12.7).

    Parameters
    ----------
    Q : array_like
        3 x 3 reduced stiffness in material axes [Pa].
    theta_deg : float
        Ply angle [deg].

    Returns
    -------
    numpy.ndarray
        3 x 3 derivative in global axes [Pa/deg].
    """
    Q = np.asarray(Q, dtype=float)
    R = reuter_matrix()
    R_inv = np.linalg.inv(R)
    dT_minus = _PER_DEGREE * _stress_rotation_rate(-theta_deg)[np.ix_(_PLANE, _PLANE)]
    dT_plus = _PER_DEGREE * _stress_rotation_rate(theta_deg)[np.ix_(_PLANE, _PLANE)]
    return -dT_minus @ Q @ R @ stress_transformation(theta_deg) @ R_inv + stress_transformation(
        -theta_deg
    ) @ Q @ R @ dT_plus @ R_inv


def transform_shear_stiffness_derivative(Q_s: np.ndarray, theta_deg: float) -> np.ndarray:
    """Angle derivative of the transverse shear stiffness Q_bar_s, per degree.

    Q_bar_s = T_s^T Q_s T_s, so d Q_bar_s / d theta = T_s'^T Q_s T_s + T_s^T Q_s T_s'
    (R12.8).

    Parameters
    ----------
    Q_s : array_like
        2 x 2 transverse shear stiffness in material axes, order [23, 13] [Pa].
    theta_deg : float
        Ply angle [deg].

    Returns
    -------
    numpy.ndarray
        2 x 2 derivative in global axes, order [yz, xz] [Pa/deg].
    """
    Q_s = np.asarray(Q_s, dtype=float)
    T_s = shear_transformation(theta_deg)
    dT_s = _PER_DEGREE * _stress_rotation_rate(theta_deg)[3:5, 3:5]
    return dT_s.T @ Q_s @ T_s + T_s.T @ Q_s @ dT_s


# ---------------------------------------------------------------------------
# Laminate geometry
# ---------------------------------------------------------------------------
def _bottom_rate(fixed_surface: str) -> float:
    try:
        return FIXED_SURFACES[fixed_surface]
    except KeyError:
        raise ValueError(f"fixed_surface must be one of {sorted(FIXED_SURFACES)}, not {fixed_surface!r}") from None


def interface_derivatives(laminate: "Laminate", fixed_surface: str = "mid-plane") -> np.ndarray:
    """How every interface height moves with every ply thickness.

    d z_i / d t_k = [i > k] + s, with s = -1/2, 0 or -1 when the mid-plane, the
    bottom face or the top face is held fixed (R12.9).

    Parameters
    ----------
    laminate : Laminate
        The laminate.
    fixed_surface : {"mid-plane", "bottom", "top"}, optional
        The surface that stays in place. ``"mid-plane"`` keeps ``Laminate.offset``.
        Default ``"mid-plane"``.

    Returns
    -------
    numpy.ndarray
        Shape (n_plies, n_plies + 1): row k is d z_i / d t_k for the n_plies + 1
        interfaces, bottom to top [-].

    Raises
    ------
    ValueError
        If ``fixed_surface`` is not one of :data:`FIXED_SURFACES`.
    """
    s = _bottom_rate(fixed_surface)
    n = laminate.n_plies
    i = np.arange(n + 1)
    k = np.arange(n)[:, None]
    return (i[None, :] > k).astype(float) + s


# ---------------------------------------------------------------------------
# ABD
# ---------------------------------------------------------------------------
def abd_derivatives(laminate: "Laminate", fixed_surface: str = "mid-plane") -> Tuple[np.ndarray, np.ndarray]:
    """Derivatives of the ABD matrix with respect to every ply angle and thickness.

    d ABD / d theta_k puts d Q_bar_k / d theta in place of Q_bar_k in
    :func:`integrate_abd` (R12.10). d ABD / d t_k sums every ply's Q_bar times the
    rate of change of its face integrals, h1 = z_t - z_b, h2 = (z_t^2 - z_b^2) / 2
    and h3 = (z_t^3 - z_b^3) / 3, under :func:`interface_derivatives` (R12.11).

    Parameters
    ----------
    laminate : Laminate
        The laminate.
    fixed_surface : {"mid-plane", "bottom", "top"}, optional
        The surface held fixed under a thickness change. Default ``"mid-plane"``
        (``Laminate.offset`` kept).

    Returns
    -------
    d_angle : numpy.ndarray
        Shape (n_plies, 6, 6): d ABD / d theta_k, per degree (A in N/m/deg, B in
        N/deg, D in N m/deg).
    d_thickness : numpy.ndarray
        Shape (n_plies, 6, 6): d ABD / d t_k (A in N/m^2, B in N/m, D in N).

    Examples
    --------
    >>> from laminate_constitutive_model import Laminate, abd_derivatives, create_default_library
    >>> card = create_default_library().get("T300/5208")
    >>> lam = Laminate.from_angles(card, [0, 45, -45, 90], ply_thickness=0.125e-3)
    >>> d_angle, d_thickness = abd_derivatives(lam)
    >>> d_angle.shape, d_thickness.shape
    ((4, 6, 6), (4, 6, 6))
    """
    n = laminate.n_plies
    z = laminate.z_interfaces
    v = interface_derivatives(laminate, fixed_surface)
    d_angle = np.zeros((n, 6, 6))
    d_thickness = np.zeros((n, 6, 6))
    for j, ply in enumerate(laminate.plies):
        z_b, z_t = z[j], z[j + 1]
        dQ = transform_reduced_stiffness_derivative(ply.Q, ply.angle)
        h1, h2, h3 = z_t - z_b, 0.5 * (z_t**2 - z_b**2), (z_t**3 - z_b**3) / 3.0
        d_angle[j] = np.block([[dQ * h1, dQ * h2], [dQ * h2, dQ * h3]])
        vb, vt = v[:, j], v[:, j + 1]
        dh1 = vt - vb
        dh2 = z_t * vt - z_b * vb
        dh3 = z_t**2 * vt - z_b**2 * vb
        Qb = ply.Q_bar
        d_thickness[:, :3, :3] += dh1[:, None, None] * Qb
        d_thickness[:, :3, 3:] += dh2[:, None, None] * Qb
        d_thickness[:, 3:, :3] += dh2[:, None, None] * Qb
        d_thickness[:, 3:, 3:] += dh3[:, None, None] * Qb
    return d_angle, d_thickness


# ---------------------------------------------------------------------------
# Free resultants
# ---------------------------------------------------------------------------
def _zeta_moments(degree: int) -> np.ndarray:
    """m_i = integral of zeta^i over [-1, 1], i = 0..degree."""
    i = np.arange(degree + 1)
    return np.where(i % 2 == 0, 2.0 / (i + 1.0), 0.0)


def _state_polynomial(engine: HygrothermalEngine, laminate: "Laminate", j: int, state: ThroughThicknessState):
    """Material-axes free strain of ply j as a polynomial in zeta, and its rate with t_k.

    Returns e (p+1, 6) with e[i] the coefficient of zeta^i (expansion plus
    eigenstrain), and a function of the mid-height, offset and half-thickness rates
    that gives d e / d t_k for every k, shape (n, p+1, 6). A
    :class:`HygrothermalState` is fixed in laminate coordinates,
    dT(z) = dT0 + g (z - c), so its coefficients move with the ply; any other state
    is written in zeta and stretches with its ply, so its rate is zero.
    """
    props = engine.properties_of(laminate.plies[j])
    alpha, beta = props.alpha_vector(), props.beta_vector()
    T, C, E = state.ply_polynomials(laminate, j)
    T, C, E = np.atleast_1d(T), np.atleast_1d(C), np.atleast_2d(E)
    e = np.zeros((max(len(T), len(C), len(E)), 6))
    e[: len(T)] += np.outer(T, alpha)
    e[: len(C)] += np.outer(C, beta)
    e[: len(E)] += E
    p1 = e.shape[0]

    if isinstance(state, HygrothermalState):
        grad = alpha * state.temperature_gradient + beta * state.moisture_gradient

        def rate(v_mid: np.ndarray, v_c: np.ndarray, v_half: np.ndarray) -> np.ndarray:
            out = np.zeros((len(v_mid), p1, 6))
            out[:, 0] = np.outer(v_mid - v_c, grad)
            out[:, 1] = np.outer(v_half, grad)
            return out

    else:

        def rate(v_mid: np.ndarray, v_c: np.ndarray, v_half: np.ndarray) -> np.ndarray:
            return np.zeros((len(v_mid), p1, 6))

    return e, rate


def free_resultant_derivatives(
    laminate: "Laminate",
    state: ThroughThicknessState,
    fixed_surface: str = "mid-plane",
    engine: Optional[HygrothermalEngine] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """Derivatives of the free resultants [N_T; M_T] with respect to every ply angle and thickness.

    Ply j's free strain is written as a polynomial in its own coordinate
    zeta in [-1, 1], z = z_mid_j + zeta t_j / 2, so that

        N_j = Q_bar_j (t_j/2) sum_i e_i m_i,
        M_j = Q_bar_j (t_j/2) sum_i e_i (z_mid_j m_i + (t_j/2) m_(i+1)),

    with e_i the in-plane global coefficients and m_i the integral of zeta^i over
    [-1, 1] (R12.12). The angle derivative differentiates Q_bar_j and the rotation of
    e_i (R12.13); the thickness derivative differentiates t_j, z_mid_j and, because
    a :class:`HygrothermalState` stays fixed in laminate coordinates, its e_i
    (R12.14). A :class:`ThroughThicknessProfile` is written in zeta, so it stretches
    with its ply and its e_i do not change with any thickness. Eigenstrains enter
    like any other free strain.

    Parameters
    ----------
    laminate : Laminate
        The laminate.
    state : HygrothermalState or ThroughThicknessProfile
        The non-mechanical state, as for :meth:`HygrothermalEngine.resultants`.
    fixed_surface : {"mid-plane", "bottom", "top"}, optional
        The surface held fixed under a thickness change. Default ``"mid-plane"``.
    engine : HygrothermalEngine, optional
        The engine that supplies each ply's expansion; default a new one.

    Returns
    -------
    d_angle : numpy.ndarray
        Shape (n_plies, 6): d [N_T; M_T] / d theta_k, per degree (N/m/deg and N/deg).
    d_thickness : numpy.ndarray
        Shape (n_plies, 6): d [N_T; M_T] / d t_k (N/m^2 and N/m).

    Examples
    --------
    >>> from laminate_constitutive_model import (
    ...     HygrothermalState, Laminate, create_default_library, free_resultant_derivatives)
    >>> card = create_default_library().get("T300/5208")
    >>> lam = Laminate.from_angles(card, [0, 90, 90, 0], ply_thickness=0.25e-3)
    >>> d_angle, d_thickness = free_resultant_derivatives(lam, HygrothermalState(delta_temperature=-150.0))
    >>> d_angle.shape, d_thickness.shape
    ((4, 6), (4, 6))
    """
    engine = engine or HygrothermalEngine()
    n = laminate.n_plies
    d_angle = np.zeros((n, 6))
    d_thickness = np.zeros((n, 6))
    if state.is_null:
        return d_angle, d_thickness
    z = laminate.z_interfaces
    v = interface_derivatives(laminate, fixed_surface)
    v_c = 0.5 * (v[:, 0] + v[:, -1])
    for j, ply in enumerate(laminate.plies):
        e_mat, e_rate = _state_polynomial(engine, laminate, j, state)
        p = e_mat.shape[0] - 1
        m = _zeta_moments(p + 1)
        half = 0.5 * ply.thickness
        z_m = 0.5 * (z[j] + z[j + 1])
        T_inv = strain_rotation_3d(-ply.angle)
        e = (e_mat @ T_inv.T)[:, _PLANE]
        de_angle = rotate_strain_3d_derivative(e_mat, ply.angle)[:, _PLANE]
        w_N = half * m[: p + 1]
        w_M = half * (z_m * m[: p + 1] + half * m[1 : p + 2])
        Qb = ply.Q_bar
        dQ = transform_reduced_stiffness_derivative(ply.Q, ply.angle)
        I_N, I_M = w_N @ e, w_M @ e
        d_angle[j, :3] = dQ @ I_N + Qb @ (w_N @ de_angle)
        d_angle[j, 3:] = dQ @ I_M + Qb @ (w_M @ de_angle)
        # thickness: rates of the ply's mid-height and half-thickness under every t_k
        v_mid = 0.5 * (v[:, j] + v[:, j + 1])
        v_half = 0.5 * (v[:, j + 1] - v[:, j])
        dw_N = np.outer(v_half, m[: p + 1])
        dw_M = np.outer(v_half, z_m * m[: p + 1] + 2.0 * half * m[1 : p + 2]) + half * np.outer(v_mid, m[: p + 1])
        de_t = e_rate(v_mid, v_c, v_half) @ T_inv.T
        de_t = de_t[:, :, _PLANE]
        dI_N = dw_N @ e + np.einsum("i,kij->kj", w_N, de_t)
        dI_M = dw_M @ e + np.einsum("i,kij->kj", w_M, de_t)
        d_thickness[:, :3] += dI_N @ Qb.T
        d_thickness[:, 3:] += dI_M @ Qb.T
    return d_angle, d_thickness


# ---------------------------------------------------------------------------
# Transverse shear stiffness
# ---------------------------------------------------------------------------
def _equilibrium_rate(E, G, zb, zt, dE, dG, dzb, dzt):
    """``equilibrium_shear_correction``'s factor of one direction and its rate (R12.15).

    The same arithmetic as the factor, with every quantity carried with its rate
    (forward mode): the neutral axis, the bending stiffness, the shear stress at the
    Gauss points and the stored flexibility. Exact to round-off.
    """
    xg, wg = np.polynomial.legendre.leggauss(3)
    h, dh = zt - zb, dzt - dzb
    EA, dEA = float(np.sum(E * h)), float(np.sum(dE * h + E * dh))
    S1 = float(np.sum(E * (zt**2 - zb**2) / 2.0))
    dS1 = float(np.sum(dE * (zt**2 - zb**2) / 2.0 + E * (zt * dzt - zb * dzb)))
    zn = S1 / EA
    dzn = dS1 / EA - zn * dEA / EA
    D = float(np.sum(E * ((zt - zn) ** 3 - (zb - zn) ** 3) / 3.0))
    dD = float(np.sum(dE * ((zt - zn) ** 3 - (zb - zn) ** 3) / 3.0
                      + E * ((zt - zn) ** 2 * (dzt - dzn) - (zb - zn) ** 2 * (dzb - dzn))))
    tau0 = dtau0 = flex = dflex = 0.0
    for k in range(len(E)):
        z = 0.5 * (zb[k] + zt[k]) + 0.5 * h[k] * xg
        dz = 0.5 * (dzb[k] + dzt[k]) + 0.5 * dh[k] * xg
        q = (z - zn) ** 2 - (zb[k] - zn) ** 2
        dq = 2.0 * ((z - zn) * (dz - dzn) - (zb[k] - zn) * (dzb[k] - dzn))
        tau = tau0 + E[k] * q / (2.0 * D)
        dtau = dtau0 + (dE[k] * q + E[k] * dq) / (2.0 * D) - E[k] * q * dD / (2.0 * D * D)
        flex += 0.5 * h[k] * float(np.sum(wg * tau**2)) / G[k]
        dflex += (0.5 * dh[k] * float(np.sum(wg * tau**2)) / G[k]
                  + 0.5 * h[k] * float(np.sum(wg * (2.0 * tau * dtau / G[k] - tau**2 * dG[k] / G[k] ** 2))))
        qt = (zt[k] - zn) ** 2 - (zb[k] - zn) ** 2
        dqt = 2.0 * ((zt[k] - zn) * (dzt[k] - dzn) - (zb[k] - zn) * (dzb[k] - dzn))
        tau0 += E[k] * qt / (2.0 * D)
        dtau0 += (dE[k] * qt + E[k] * dqt) / (2.0 * D) - E[k] * qt * dD / (2.0 * D * D)
    Gs, dGs = float(np.sum(G * h)), float(np.sum(dG * h + G * dh))
    kf = (1.0 / flex) / Gs
    return kf, -kf * (dflex / flex + dGs / Gs)


def transverse_shear_derivatives(
    laminate: "Laminate", model=None, fixed_surface: str = "mid-plane"
) -> Tuple[np.ndarray, np.ndarray]:
    """Derivatives of a model's transverse shear matrix with respect to every ply angle and thickness.

    ``A_s = sum Qbar_s,k h_k`` (``integrate_shear``) has ``d A_s / d theta_k = d Qbar_s,k /
    d theta h_k`` and ``d A_s / d t_k = Qbar_s,k`` (R12.15). A shear correction ``k`` scales
    it; ``FSDTModel("equilibrium")`` takes each direction's energy-consistent factor
    (``equilibrium_shear_correction``), ``A_s,ij = sqrt(k_i k_j) sum Qbar_s,ij h``, and its
    derivative carries the factors' rates, which follow the neutral axis, the bending
    stiffness and the equilibrium shear stress through the plies (``_equilibrium_rate``).

    Parameters
    ----------
    laminate : Laminate
        The laminate.
    model : FSDTModel or CLPTModel, optional
        The section model whose ``transverse_shear_matrix`` is differentiated. Default
        ``FSDTModel()`` (``k = 5/6``).
    fixed_surface : {"mid-plane", "bottom", "top"}, optional
        The surface held fixed under a thickness change. The shear stiffness does not
        depend on where the laminate sits, so all three give the same result. Default
        ``"mid-plane"``.

    Returns
    -------
    d_angle : numpy.ndarray
        Shape (n_plies, 2, 2): d A_s / d theta_k, per degree (N/m/deg).
    d_thickness : numpy.ndarray
        Shape (n_plies, 2, 2): d A_s / d t_k (N/m^2).

    Raises
    ------
    NotImplementedError
        For a model other than ``FSDTModel`` and ``CLPTModel`` (the zig-zag and layerwise
        theories carry their shear in extra fields).

    Examples
    --------
    >>> from laminate_constitutive_model import (
    ...     FSDTModel, Laminate, create_default_library, transverse_shear_derivatives)
    >>> card = create_default_library().get("T300/5208")
    >>> lam = Laminate.from_angles(card, [0, 45, -45, 90], ply_thickness=0.125e-3)
    >>> d_angle, d_thickness = transverse_shear_derivatives(lam, FSDTModel("equilibrium"))
    >>> d_angle.shape, d_thickness.shape
    ((4, 2, 2), (4, 2, 2))
    """
    from .laminate_kinematics import CLPTModel, FSDTModel, integrate_shear

    if model is None:
        model = FSDTModel()
    if not isinstance(model, (FSDTModel, CLPTModel)):
        raise NotImplementedError(
            f"transverse_shear_derivatives covers FSDTModel and CLPTModel, not {type(model).__name__}"
        )
    n = laminate.n_plies
    v = interface_derivatives(laminate, fixed_surface)
    dI_angle = np.zeros((n, 2, 2))
    dI_thick = np.zeros((n, 2, 2))
    for j, ply in enumerate(laminate.plies):
        dI_angle[j] = transform_shear_stiffness_derivative(ply.Q_s, ply.angle) * ply.thickness
        dI_thick[j] = ply.Q_bar_s
    if isinstance(model, CLPTModel):
        return model.penalty * dI_angle, model.penalty * dI_thick
    if not isinstance(model.shear_correction, str):
        return model.shear_correction * dI_angle, model.shear_correction * dI_thick
    I = integrate_shear(laminate)
    z = laminate.z_interfaces
    zb, zt = np.asarray(z[:-1], float), np.asarray(z[1:], float)
    zero = np.zeros(n)
    out = []
    for derivs in ("angle", "thickness"):
        dA = np.zeros((n, 2, 2))
        for k in range(n):
            kf, dk = np.zeros(2), np.zeros(2)
            for r, (i_bend, i_shear) in enumerate(((1, 0), (0, 1))):
                E = np.array([float(p.Q_bar[i_bend, i_bend]) for p in laminate.plies])
                G = np.array([float(p.Q_bar_s[i_shear, i_shear]) for p in laminate.plies])
                dE, dG = zero.copy(), zero.copy()
                dzb, dzt = zero.copy(), zero.copy()
                if derivs == "angle":
                    p = laminate.plies[k]
                    dE[k] = transform_reduced_stiffness_derivative(p.Q, p.angle)[i_bend, i_bend]
                    dG[k] = transform_shear_stiffness_derivative(p.Q_s, p.angle)[i_shear, i_shear]
                else:
                    dzb, dzt = v[k, :-1], v[k, 1:]
                kf[r], dk[r] = _equilibrium_rate(E, G, zb, zt, dE, dG, dzb, dzt)
            sq = np.sqrt(np.outer(kf, kf))
            dsq = 0.5 * sq * (np.add.outer(dk / kf, dk / kf))
            dI = dI_angle[k] if derivs == "angle" else dI_thick[k]
            dA[k] = dsq * I + sq * dI
        out.append(dA)
    return out[0], out[1]
