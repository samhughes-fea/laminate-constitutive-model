"""Navier solution of a simply supported cross-ply plate under any kinematic theory.

The plate of Pagano's problem (R10): a x b, simply supported with diaphragms on all
four edges, carrying q(x, y) = q0 sin(p x) sin(q y), p = m pi / a and q = n pi / b.
The fields of a theory's generalised section (R4) are taken as

    u0, beta_x, a_jx ~ cos(p x) sin(q y),   v0, beta_y, a_jy ~ sin(p x) cos(q y),
    w0 ~ sin(p x) sin(q y),

which meet the edge conditions. Every generalised strain is then an amplitude times
one of four products of sines and cosines, and the products of different kinds
integrate to zero over the plate. Minimising the total potential energy gives a
small linear system for the amplitudes. For cross-ply laminates, whose section
matrices have no 16 or 26 terms, this is the exact solution of the theory's plate
equations [R10, Section 3.6].

``PaganoPlate`` solves the same plate in 3D elasticity, so comparing the two
measures the error of a theory.
"""

from __future__ import annotations

from typing import Dict, Tuple

import numpy as np

from .laminate_kinematics import CLPTModel, SectionModel, strain_operators_at
from .laminate_materials_3d import _transverse_modulus, is_orthotropic
from .laminate_mechanics import Laminate

# kinds of in-plane dependence: ss = sin px sin qy, cc = cos px cos qy,
# cs = cos px sin qy, sc = sin px cos qy
_E_KINDS = ("ss", "ss", "cc")  # eps_x, eps_y, gamma_xy (and kappa likewise)
_GRAD_A_KINDS = ("ss", "cc", "cc", "ss")  # a_x,x  a_x,y  a_y,x  a_y,y
_S_KINDS = ("sc", "cs")  # gamma_yz, gamma_xz (and a_x ~ cs, a_y ~ sc after reorder below)


class NavierPlate:
    """Navier solution of a simply supported cross-ply plate under one kinematic theory.

    The plate is solved when it is constructed; the methods then evaluate it. The
    load, edges and normalisation are those of :class:`PaganoPlate`, so the two can
    be compared point by point.

    Parameters
    ----------
    model : SectionModel
        The theory, e.g. ``FSDTModel()`` or ``LayerwiseModel()``. ``CLPTModel`` is
        solved with the Kirchhoff constraint beta = -grad w imposed exactly, not with
        its penalty shear stiffness.
    laminate : Laminate
        The stack; every ply must be at 0 or 90 degrees.
    a, b : float
        Plate lengths along x and y in m.
    q0 : float, default 1.0
        Amplitude of the transverse load in Pa.
    m, n : int, default 1
        Half-wave numbers of the load along x and y.

    Raises
    ------
    ValueError
        If a ply is not at 0 or 90 degrees, or a ply's stiffness is not orthotropic in
        its material axes (:func:`~laminate_constitutive_model.is_orthotropic`): the
        single-mode solution needs Q16, Q26 and the Q_s coupling to vanish.

    Examples
    --------
    >>> from laminate_constitutive_model import FSDTModel, Laminate, NavierPlate, create_default_library
    >>> card = create_default_library().get("T300/5208")
    >>> lam = Laminate.from_angles(card, [0, 90, 0], ply_thickness=1e-3)
    >>> plate = NavierPlate(FSDTModel(), lam, a=0.03, b=0.03)  # a / h = 10
    >>> round(plate.nondimensional()["w"], 4)
    0.7138
    """

    def __init__(
        self,
        model: SectionModel,
        laminate: Laminate,
        a: float,
        b: float,
        q0: float = 1.0,
        m: int = 1,
        n: int = 1,
    ):
        for ply in laminate.plies:
            if min(abs(ply.angle % 90.0), abs(90.0 - ply.angle % 90.0)) > 1e-9:
                raise ValueError("the Navier solution needs cross-ply laminates (plies at 0 or 90 degrees)")
            if not is_orthotropic(ply.material.elastic.stiffness_matrix()):
                raise ValueError(
                    f"the Navier solution needs orthotropic plies; material {ply.material.name!r} "
                    "has a stiffness with off-orthotropic terms (C16, C26, C36, C45 or a shear coupling)"
                )
        self.model = model
        self.laminate = laminate
        self.a, self.b, self.q0 = float(a), float(b), float(q0)
        self.p, self.q = m * np.pi / a, n * np.pi / b
        self.section = model.generalized_section(laminate)
        self.basis = self.section.basis
        self.n_functions = self.section.n_functions
        self._Be, self._Bs = self._strain_maps()
        self.amplitudes = self._solve()

    # dof order: [U, V, W, X, Y, A_1x, A_1y, ..., A_mx, A_my]
    def _strain_maps(self) -> Tuple[np.ndarray, np.ndarray]:
        """Generalised strain amplitudes e = Be d and s = Bs d, signs of each mode shape included."""
        p, q, mfun = self.p, self.q, self.n_functions
        nd = 5 + 2 * mfun
        Be = np.zeros((6 + 4 * mfun, nd))
        Bs = np.zeros((2 + 2 * mfun, nd))
        U, V, W, X, Y = range(5)
        Be[0, U], Be[1, V], Be[2, U], Be[2, V] = -p, -q, q, p
        Be[3, X], Be[4, Y], Be[5, X], Be[5, Y] = -p, -q, q, p
        Bs[0, W], Bs[0, Y] = q, 1.0  # gamma_yz = w,y + beta_y
        Bs[1, W], Bs[1, X] = p, 1.0  # gamma_xz = w,x + beta_x
        for j in range(mfun):
            ax, ay = 5 + 2 * j, 6 + 2 * j
            r = 6 + 4 * j
            Be[r, ax], Be[r + 1, ax], Be[r + 2, ay], Be[r + 3, ay] = -p, q, p, -q
            Bs[2 + 2 * j, ax], Bs[3 + 2 * j, ay] = 1.0, 1.0
        return Be, Bs

    def _kinds(self) -> Tuple[np.ndarray, np.ndarray]:
        e_kinds = list(_E_KINDS) * 2 + list(_GRAD_A_KINDS) * self.n_functions
        s_kinds = list(_S_KINDS) + ["cs", "sc"] * self.n_functions
        Me = np.array([[ki == kj for kj in e_kinds] for ki in e_kinds], dtype=float)
        Ms = np.array([[ki == kj for kj in s_kinds] for ki in s_kinds], dtype=float)
        return Me, Ms

    def _solve(self) -> np.ndarray:
        Me, Ms = self._kinds()
        K = self._Be.T @ (self.section.C_ee * Me) @ self._Be
        f = np.zeros(K.shape[0])
        f[2] = self.q0
        T = np.eye(K.shape[0])
        if isinstance(self.model, CLPTModel):
            # Kirchhoff: beta_x = -w,x and beta_y = -w,y, so X = -p W and Y = -q W; the
            # shear strain is then zero and the penalty shear energy is left out
            T = np.delete(T, [3, 4], axis=1)
            T[3, 2], T[4, 2] = -self.p, -self.q
        else:
            K = K + self._Bs.T @ (self.section.C_ss * Ms) @ self._Bs
        d = T @ np.linalg.solve(T.T @ K @ T, T.T @ f)
        return d

    # ----------------------------------------------------------------- fields
    def centre_deflection(self) -> float:
        """Deflection ``w`` at the plate centre ``(a/2, b/2)`` in m (constant through the thickness).

        Returns
        -------
        float
            The amplitude ``W`` (exact at the centre when ``m`` and ``n`` are 1).
        """
        return float(self.amplitudes[2])

    def in_plane_stress(self, z: float, side: str = "above") -> np.ndarray:
        """In-plane stress amplitudes at height ``z``, enrichment strains included.

        Parameters
        ----------
        z : float
            Height in the laminate's z, in m.
        side : {"above", "below"}, optional
            At an interface, use the ply above or below. Default ``"above"``.

        Returns
        -------
        numpy.ndarray
            ``[sigma_x, sigma_y, tau_xy]`` in Pa, plate axes: ``sigma_x`` and ``sigma_y``
            go with ``sin(p x) sin(q y)``, ``tau_xy`` with ``cos(p x) cos(q y)``.
        """
        E, _ = strain_operators_at(self.basis, z, side)
        ply = self.laminate.plies[self.laminate.ply_index_at(z, side)]
        return ply.Q_bar @ (E @ (self._Be @ self.amplitudes))

    def transverse_shear_stress(self, z: float, side: str = "above") -> np.ndarray:
        """Transverse shear stress amplitudes at height ``z`` from the ply law, Qbar_s gamma(z).

        Parameters
        ----------
        z : float
            Height in the laminate's z, in m.
        side : {"above", "below"}, optional
            At an interface, use the ply above or below. Default ``"above"``.

        Returns
        -------
        numpy.ndarray
            ``[tau_xz, tau_yz]`` in Pa: ``tau_xz`` goes with ``cos(p x) sin(q y)``,
            ``tau_yz`` with ``sin(p x) cos(q y)``.
        """
        _, G = strain_operators_at(self.basis, z, side)
        ply = self.laminate.plies[self.laminate.ply_index_at(z, side)]
        tau_yz, tau_xz = ply.Q_bar_s @ (G @ (self._Bs @ self.amplitudes))
        return np.array([tau_xz, tau_yz])

    def equilibrium_shear_stress(self, z: float) -> np.ndarray:
        """Transverse shear stress amplitudes at ``z`` from 3D equilibrium.

        Integrates tau_xz,z = -(sigma_x,x + tau_xy,y) and tau_yz,z = -(tau_xy,x +
        sigma_y,y) up from the stress-free bottom face. The in-plane stress is linear in
        z between tabulation heights, so the integral is exact.

        Parameters
        ----------
        z : float
            Height in the laminate's z, in m.

        Returns
        -------
        numpy.ndarray
            ``[tau_xz, tau_yz]`` in Pa, with the mode shapes of
            :meth:`transverse_shear_stress`.
        """
        nodes = self.laminate.z_interfaces if self.basis is None else self.basis.z_nodes
        nodes = np.union1d(nodes, self.laminate.z_interfaces)
        tau = np.zeros(2)
        for z0, z1 in zip(nodes[:-1], nodes[1:]):
            top = min(float(z1), z)
            if top <= z0:
                break
            mid = 0.5 * (z0 + top)
            sx, sy, txy = self.in_plane_stress(mid)
            tau -= (top - z0) * np.array([self.p * sx - self.q * txy, self.q * sy - self.p * txy])
        return tau

    def nondimensional(self) -> Dict[str, float]:
        """Pagano's normalised values (R10.10) for ``m = n = 1``, with ``S = a / h``.

        The keys and positions are those of :meth:`PaganoPlate.nondimensional`; the
        transverse shear stresses are recovered from equilibrium.

        Returns
        -------
        dict of str to float
            ``"w"``, ``"sigma_x_top"``, ``"sigma_x_bottom"``, ``"sigma_y_top"``,
            ``"tau_xz_mid"`` and ``"tau_yz_mid"``. Dimensionless.
        """
        lam = self.laminate
        h = lam.thickness
        S = self.a / h
        E2 = _transverse_modulus(lam.plies[0].material.elastic)
        z_bot, z_top = float(lam.z_interfaces[0]), float(lam.z_interfaces[-1])
        top = self.in_plane_stress(z_top, side="below")
        bottom = self.in_plane_stress(z_bot)
        tau = self.equilibrium_shear_stress(lam.mid_plane)
        return {
            "w": 100.0 * E2 * h**3 * self.centre_deflection() / (self.q0 * self.a**4),
            "sigma_x_top": top[0] / (self.q0 * S * S),
            "sigma_x_bottom": bottom[0] / (self.q0 * S * S),
            "sigma_y_top": top[1] / (self.q0 * S * S),
            "tau_xz_mid": tau[0] / (self.q0 * S),
            "tau_yz_mid": tau[1] / (self.q0 * S),
        }
