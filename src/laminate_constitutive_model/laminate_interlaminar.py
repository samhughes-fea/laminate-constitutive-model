"""Interlaminar stresses of a laminate from 3D equilibrium.

A plate theory gives good in-plane ply stresses and poor transverse ones: its
transverse shear jumps at interfaces (FSDT) or is constant through the stack, and it
has no through-thickness normal stress. Both follow instead from the equilibrium
equations of 3D elasticity, integrated up from the bottom face [R8, Section 3.7]:

    tau_xz,z = -(sigma_x,x + tau_xy,y),   tau_yz,z = -(tau_xy,x + sigma_y,y),
    sigma_z,z = -(tau_xz,x + tau_yz,y).

The in-plane stress gradients come from the in-plane gradients of the section's
generalised strains, or of its force and moment resultants. The shear stresses need
first gradients and sigma_z needs second ones.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import List, Optional, Tuple

import numpy as np

from .laminate_analysis import laminate_compliance
from .laminate_kinematics import (
    GeneralizedSection,
    SectionModel,
    ThroughThicknessBasis,
    _enrichment_gradients,
    _segments,
    strain_operators_at,
)
from .laminate_mechanics import Laminate


@dataclass(frozen=True)
class InterlaminarStress:
    """Transverse shear and through-thickness normal stress, one row per sample.

    Built by :func:`interlaminar_stress`. With the default three points per ply the
    rows are those of :func:`ply_stress_strain`: bottom, middle and top of each ply,
    bottom ply first [R8].

    Parameters
    ----------
    ply_index : numpy.ndarray
        Shape (n,): index of the ply of each sample, 0 at the bottom.
    z : numpy.ndarray
        Shape (n,): height of each sample above the reference surface [m].
    shear_global : numpy.ndarray
        Shape (n, 2): [tau_yz, tau_xz] in laminate axes [Pa].
    shear_material : numpy.ndarray
        Shape (n, 2): [tau_23, tau_13] in the axes of the sample's ply [Pa].
    sigma_z : numpy.ndarray or None
        Shape (n,): through-thickness normal stress, sigma_33 in every ply's axes
        [Pa]. ``None`` when the second gradients were not given.
    integrated_top : numpy.ndarray
        Shape (3,): [sigma_z, tau_yz, tau_xz] that the integration reaches on the top
        face [Pa], before any correction. Its difference from the applied values
        measures how far the gradients are from plate equilibrium. The first entry
        is ``nan`` when ``sigma_z`` is ``None``.
    """

    ply_index: np.ndarray
    z: np.ndarray
    shear_global: np.ndarray
    shear_material: np.ndarray
    sigma_z: Optional[np.ndarray]
    integrated_top: np.ndarray

    def with_in_plane(self, stress_material) -> np.ndarray:
        """The full stress vectors that the 3D failure criteria and exposures take.

        Parameters
        ----------
        stress_material : array_like
            Shape (n, 3): in-plane stress [s1, s2, t12] at the same samples, for
            example ``ply_stress_strain(...).stress_material`` [Pa].

        Returns
        -------
        numpy.ndarray
            Shape (n, 6): [s1, s2, s3, t23, t13, t12] in material axes [Pa].

        Raises
        ------
        ValueError
            If ``stress_material`` has another shape, or if ``sigma_z`` was not
            recovered: leaving it out would hide the stress that opens an interface.
        """
        if self.sigma_z is None:
            raise ValueError("sigma_z was not recovered; give interlaminar_stress the second gradients")
        s = np.asarray(stress_material, dtype=float)
        if s.shape != (len(self.z), 3):
            raise ValueError(f"stress_material must have shape ({len(self.z)}, 3); got {s.shape}")
        return np.column_stack([s[:, 0], s[:, 1], self.sigma_z, self.shear_material, s[:, 2]])


def _vector(value, n: int, name: str) -> np.ndarray:
    v = np.asarray(value, dtype=float)
    if v.shape != (n,):
        raise ValueError(f"{name} must have shape ({n},); got {v.shape}")
    if not np.isfinite(v).all():
        raise ValueError(f"{name} must be finite")
    return v


def _second_gradients(d2_dx2, d2_dxdy, d2_dy2, n: int, names: Tuple[str, str, str]) -> Optional[List[np.ndarray]]:
    """The three second gradients checked, or None when none is given."""
    given = [g is not None for g in (d2_dx2, d2_dxdy, d2_dy2)]
    if not any(given):
        return None
    if not all(given):
        raise ValueError(f"sigma_z needs all three second gradients: {', '.join(names)}")
    return [_vector(g, n, name) for g, name in zip((d2_dx2, d2_dxdy, d2_dy2), names)]


def interlaminar_stress(
    laminate: Laminate,
    de_dx,
    de_dy,
    *,
    d2e_dx2=None,
    d2e_dxdy=None,
    d2e_dy2=None,
    section: Optional[SectionModel | GeneralizedSection] = None,
    bottom=(0.0, 0.0, 0.0),
    top=None,
    points_per_ply: int = 3,
) -> InterlaminarStress:
    """Interlaminar shear and normal stress from the gradients of the generalised strains.

    Integrates the 3D equilibrium equations up from the bottom face (R8.7), exactly:
    the shear stress is quadratic and sigma_z cubic between tabulation heights. Both
    are continuous at every interface. For gradients in plate equilibrium the shear
    stress returns to the applied value on the top face and sigma_z reaches the
    applied load, without either being given.

    Parameters
    ----------
    laminate : Laminate
        The laminate; any ply angles, symmetric or not.
    de_dx, de_dy : array_like
        Shape (6 + 4 m,): x and y gradients of the generalised strain
        e = [eps0, kappa, grad a_1, ..., grad a_m], in the order of ``C_ee``; without a
        ``section`` m is 0 and e = [eps0, kappa], about the reference surface
        [1/m, 1/m^2].
    d2e_dx2, d2e_dxdy, d2e_dy2 : array_like, optional
        Same shape: second gradients of e. Give all three to recover ``sigma_z``.
    section : SectionModel or GeneralizedSection, optional
        The theory, or the section it gave for this laminate, that e comes from.
        Needed for the full zig-zag and layerwise theories. Default ``None``: no
        enrichment.
    bottom : array_like, optional
        [sigma_z, tau_yz, tau_xz] on the bottom face, uniform in x and y [Pa].
        Default zero.
    top : array_like, optional
        [sigma_z, tau_yz, tau_xz] applied on the top face [Pa]: a pressure p is
        sigma_z = -p. When given, the difference from ``integrated_top`` is taken off
        linearly through the thickness, so that both faces are satisfied by gradients
        that are not quite in equilibrium. Default ``None``: no correction.
        The first entry is not used when ``sigma_z`` is not recovered.
    points_per_ply : int, optional
        Evenly spaced samples in each ply, faces included. Default 3.

    Returns
    -------
    InterlaminarStress

    Raises
    ------
    ValueError
        If a gradient has the wrong shape or is not finite; if some but not all
        second gradients are given; if ``points_per_ply`` is below 2; or if a
        ``GeneralizedSection`` was built for other ply interfaces.

    Notes
    -----
    The in-plane state of temperature and moisture must be uniform: its free strain
    then has no gradient and drops out.

    Examples
    --------
    One ply under a shear force of 1 kN/m has the parabolic peak 3 Q / (2 h):

    >>> import numpy as np
    >>> from laminate_constitutive_model import (
    ...     Laminate, create_default_library, interlaminar_stress, solve_strains)
    >>> card = create_default_library().get("T300/5208")
    >>> lam = Laminate.from_angles(card, [0], ply_thickness=1e-3)
    >>> de_dx = np.concatenate(solve_strains(lam, M=[1e3, 0.0, 0.0]))  # M_x,x = Q_x
    >>> out = interlaminar_stress(lam, de_dx, np.zeros(6))
    >>> (out.shear_global[:, 1] / 1e6).round(6).tolist()
    [0.0, 1.5, 0.0]
    """
    if int(points_per_ply) != points_per_ply or points_per_ply < 2:
        raise ValueError("points_per_ply must be an integer of at least 2")
    basis: Optional[ThroughThicknessBasis] = None
    if section is not None:
        found = section.basis if isinstance(section, GeneralizedSection) else section.enrichment(laminate)
        if found is not None:
            # the check that the section belongs to this laminate
            basis, _ = _enrichment_gradients(laminate, section, np.zeros((found.n_functions, 4)))
    n = 6 + (0 if basis is None else 4 * basis.n_functions)
    ex, ey = _vector(de_dx, n, "de_dx"), _vector(de_dy, n, "de_dy")
    second = _second_gradients(d2e_dx2, d2e_dxdy, d2e_dy2, n, ("d2e_dx2", "d2e_dxdy", "d2e_dy2"))
    face_b = _vector(bottom, 3, "bottom")
    face_t = None if top is None else _vector(top, 3, "top")

    def sources(z: float, side: str, Q: np.ndarray) -> Tuple[np.ndarray, float]:
        """The in-plane stress divergence [yz, xz] and its own divergence at one height."""
        QE = Q @ strain_operators_at(basis, z, side)[0]
        sx, sy = QE @ ex, QE @ ey
        div = np.array([sx[2] + sy[1], sx[0] + sy[2]])
        if second is None:
            return div, 0.0
        sxx, sxy, syy = (QE @ g for g in second)
        return div, float(sxx[0] + 2.0 * sxy[2] + syy[1])

    # f (shear source) and g (normal source) are linear on each segment. With t = z - z0:
    # tau = tau_0 - f0 t - f' t^2 / 2 ; sigma_z = s_0 + d_0 t + g0 t^2 / 2 + g' t^3 / 6
    segments = _segments(laminate, basis)
    tau, sz, dsz = face_b[1:].copy(), float(face_b[0]), 0.0
    pieces = []
    for z0, z1, k in segments:
        Q, L = laminate.plies[k].Q_bar, z1 - z0
        (f0, g0), (f1, g1) = sources(z0, "above", Q), sources(z1, "below", Q)
        df, dg = (f1 - f0) / L, (g1 - g0) / L
        pieces.append((tau, f0, df, sz, dsz, g0, dg))
        tau = tau - f0 * L - df * L**2 / 2.0
        sz = sz + dsz * L + g0 * L**2 / 2.0 + dg * L**3 / 6.0
        dsz = dsz + g0 * L + dg * L**2 / 2.0
    reached = np.array([sz if second is not None else np.nan, *tau])

    starts = np.array([s[0] for s in segments])
    z_bot, h = segments[0][0], laminate.thickness
    rows_k, rows_z, shear, normal, material = [], [], [], [], []
    for k, (zb, zt) in enumerate(laminate.ply_bounds()):
        own = [i for i, s in enumerate(segments) if s[2] == k]
        for z in np.linspace(zb, zt, int(points_per_ply)):
            i = own[max(int(np.searchsorted(starts[own], z, side="right")) - 1, 0)]
            t = z - starts[i]
            tau0, f0, df, s0, d0, g0, dg = pieces[i]
            tau_z = tau0 - f0 * t - df * t**2 / 2.0
            sigma = s0 + d0 * t + g0 * t**2 / 2.0 + dg * t**3 / 6.0
            if face_t is not None:
                share = (z - z_bot) / h
                tau_z = tau_z + share * (face_t[1:] - reached[1:])
                sigma = sigma + share * (face_t[0] - reached[0])
            rows_k.append(k)
            rows_z.append(z)
            shear.append(tau_z)
            normal.append(sigma)
            material.append(laminate.plies[k].to_material_shear(tau_z))
    return InterlaminarStress(
        np.asarray(rows_k, dtype=int),
        np.asarray(rows_z, dtype=float),
        np.asarray(shear, dtype=float),
        np.asarray(material, dtype=float),
        None if second is None else np.asarray(normal, dtype=float),
        reached,
    )


def interlaminar_stress_from_resultants(
    laminate: Laminate,
    dR_dx,
    dR_dy,
    *,
    d2R_dx2=None,
    d2R_dxdy=None,
    d2R_dy2=None,
    bottom=(0.0, 0.0, 0.0),
    top=None,
    points_per_ply: int = 3,
) -> InterlaminarStress:
    """Interlaminar shear and normal stress from the gradients of the resultants.

    Each gradient of R = [N; M] becomes a strain gradient through ABD^-1, and
    :func:`interlaminar_stress` does the rest [R8]. For CLPT, FSDT and the condensed
    theories, whose in-plane section is ABD.

    When a shell model gives only its shear forces, assume cylindrical bending about
    each axis (M_x,x = Q_x, M_y,y = Q_y, every other gradient zero), which is
    ``dR_dx = [0, 0, 0, Qx, 0, 0]`` and ``dR_dy = [0, 0, 0, 0, Qy, 0]`` [R8].

    Parameters
    ----------
    laminate : Laminate
        The laminate.
    dR_dx, dR_dy : array_like
        Shape (6,): gradients of [Nx, Ny, Nxy, Mx, My, Mxy], moments about the
        reference surface [N/m^2, N/m].
    d2R_dx2, d2R_dxdy, d2R_dy2 : array_like, optional
        Shape (6,): second gradients. Give all three to recover ``sigma_z``.
    bottom, top : array_like, optional
        Face stresses, as in :func:`interlaminar_stress`.
    points_per_ply : int, optional
        Samples in each ply, faces included. Default 3.

    Returns
    -------
    InterlaminarStress

    Raises
    ------
    ValueError
        As :func:`interlaminar_stress`.

    Examples
    --------
    >>> from laminate_constitutive_model import (
    ...     Laminate, create_default_library, interlaminar_stress_from_resultants)
    >>> card = create_default_library().get("T300/5208")
    >>> lam = Laminate.from_angles(card, [0, 90, 90, 0], ply_thickness=0.25e-3)
    >>> out = interlaminar_stress_from_resultants(lam, [0, 0, 0, 1e3, 0, 0], [0] * 6)
    >>> bool(abs(out.integrated_top[2]) < 1e-3), float((out.shear_global[5, 1] / 1e6).round(3))
    (True, 1.299)
    """
    compliance = laminate_compliance(laminate)
    names = ("d2R_dx2", "d2R_dxdy", "d2R_dy2")
    second = _second_gradients(d2R_dx2, d2R_dxdy, d2R_dy2, 6, names)
    exx, exy, eyy = (None, None, None) if second is None else (compliance @ g for g in second)
    return interlaminar_stress(
        laminate,
        compliance @ _vector(dR_dx, 6, "dR_dx"),
        compliance @ _vector(dR_dy, 6, "dR_dy"),
        d2e_dx2=exx,
        d2e_dxdy=exy,
        d2e_dy2=eyy,
        bottom=bottom,
        top=top,
        points_per_ply=points_per_ply,
    )
