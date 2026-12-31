"""Exact 3D elasticity solution for simply supported cross-ply plates (Pagano 1970).

A rectangular plate a x b, simply supported on all four edges (diaphragm supports),
carries a doubly sinusoidal transverse load q(x, y) = q0 sin(p x) sin(q y) on its top
face, with p = m pi / a and q = n pi / b. For orthotropic plies at 0 or 90 degrees
the displacement field

    u = U(z) cos(p x) sin(q y),  v = V(z) sin(p x) cos(q y),  w = W(z) sin(p x) sin(q y)

satisfies the edge conditions exactly, and the 3D equilibrium equations reduce to a
first-order system X' = A_k X for X = [U, V, W, Tx, Ty, Z] where Tx, Ty and Z are the
amplitudes of tau_xz, tau_yz and sigma_z. The transfer matrix exp(A_k t) carries the
state across each sub-layer of thickness t. The matrix R that gives the tractions
[Tx, Ty, Z] from the displacements [U, V, W] is zero on the free bottom face and is
carried up with the transfer matrices; on the top face tau_xz = tau_yz = 0 and
sigma_z = q0 give the displacements, which are then carried back down.

This is the reference solution used to rank the plate theories: no kinematic
assumption is made through the thickness, so sigma_z, interlaminar shear and the
transverse normal strain are all exact.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Tuple

import numpy as np

from .laminate_materials_3d import _transverse_modulus, is_orthotropic, rotate_stiffness_3d
from .laminate_mechanics import Laminate


def _expm(M: np.ndarray) -> np.ndarray:
    """Matrix exponential: SciPy's when available, else a Taylor series with scaling and squaring."""
    try:
        from scipy.linalg import expm

        return expm(M)
    except ImportError:  # pragma: no cover - SciPy is an optional dependency
        norm = np.linalg.norm(M, 1)
        s = max(0, int(np.ceil(np.log2(norm))) + 1) if norm > 0.5 else 0
        A = M / 2.0**s
        result, term = np.eye(len(M)), np.eye(len(M))
        for k in range(1, 30):
            term = term @ A / k
            result = result + term
        for _ in range(s):
            result = result @ result
        return result


@dataclass(frozen=True)
class PaganoProfile:
    """Stress and displacement amplitudes through the thickness, from bottom to top.

    Multiply by the in-plane mode shapes to get field values: ``sigma_x``, ``sigma_y``,
    ``sigma_z`` and ``w`` go with ``sin(p x) sin(q y)``; ``tau_xz`` and ``u`` with
    ``cos(p x) sin(q y)``; ``tau_yz`` and ``v`` with ``sin(p x) cos(q y)``; ``tau_xy`` with
    ``cos(p x) cos(q y)``. ``PaganoPlate.profile`` builds it. Every field is a 1D array
    with one entry per sample point.

    Attributes
    ----------
    z : numpy.ndarray
        Through-thickness coordinate of each point in m, in the laminate's z (ply
        interfaces appear twice, once for each ply).
    u, v, w : numpy.ndarray
        Displacement amplitudes in m.
    sigma_x, sigma_y, sigma_z : numpy.ndarray
        Normal stress amplitudes in Pa, in plate axes.
    tau_xz, tau_yz, tau_xy : numpy.ndarray
        Shear stress amplitudes in Pa, in plate axes.
    ply_index : numpy.ndarray of int
        The ply each point lies in, 0 at the bottom.
    """

    z: np.ndarray
    u: np.ndarray
    v: np.ndarray
    w: np.ndarray
    sigma_x: np.ndarray
    sigma_y: np.ndarray
    sigma_z: np.ndarray
    tau_xz: np.ndarray
    tau_yz: np.ndarray
    tau_xy: np.ndarray
    ply_index: np.ndarray


class PaganoPlate:
    """Exact 3D solution of a simply supported cross-ply laminate under sinusoidal load.

    The plate is solved when it is constructed; the methods then evaluate the solution.

    Parameters
    ----------
    laminate : Laminate
        The stack; every ply must be at 0 or 90 degrees.
    a, b : float
        Plate lengths along x and y in m.
    q0 : float, default 1.0
        Amplitude of the transverse load on the top face in Pa.
    m, n : int, default 1
        Half-wave numbers of the load along x and y.
    sublayers : int, default 8
        Least number of sub-layers per ply for the transfer matrices. A ply that is thick
        against the wavelength of the load gets more, so that the solution stays exact
        to round-off.

    Raises
    ------
    ValueError
        If a ply is not at 0 or 90 degrees, or a ply's stiffness is not orthotropic in
        its material axes (:func:`~laminate_constitutive_model.is_orthotropic`): the
        solution keeps only the orthotropic terms of C.

    Examples
    --------
    >>> from laminate_constitutive_model import Laminate, PaganoPlate, create_default_library
    >>> card = create_default_library().get("T300/5208")
    >>> lam = Laminate.from_angles(card, [0, 90, 0], ply_thickness=1e-3)
    >>> plate = PaganoPlate(lam, a=0.03, b=0.03)  # a / h = 10
    >>> round(plate.nondimensional()["w"], 4)
    0.7443
    """

    def __init__(
        self,
        laminate: Laminate,
        a: float,
        b: float,
        q0: float = 1.0,
        m: int = 1,
        n: int = 1,
        sublayers: int = 8,
    ):
        for ply in laminate.plies:
            if min(abs(ply.angle % 90.0), abs(90.0 - ply.angle % 90.0)) > 1e-9:
                raise ValueError("Pagano's solution needs cross-ply laminates (plies at 0 or 90 degrees)")
            if not is_orthotropic(ply.material.elastic.stiffness_matrix()):
                raise ValueError(
                    f"Pagano's solution needs orthotropic plies; material {ply.material.name!r} "
                    "has a stiffness with off-orthotropic terms (C16, C26, C36, C45 or a shear coupling)"
                )
        self.laminate = laminate
        self.a, self.b, self.q0 = float(a), float(b), float(q0)
        self.p, self.q = m * np.pi / a, n * np.pi / b
        self.sublayers = int(sublayers)
        self._C = [rotate_stiffness_3d(ply.material.elastic.stiffness_matrix(), ply.angle) for ply in laminate.plies]
        self._layers = self._segments()
        self._states = self._solve_states()

    # Voigt order of the stiffness: [11, 22, 33, 23, 13, 12]
    def _system(self, k: int) -> np.ndarray:
        C = self._C[k]
        p, q = self.p, self.q
        C11, C12, C13, C22, C23, C33 = C[0, 0], C[0, 1], C[0, 2], C[1, 1], C[1, 2], C[2, 2]
        C44, C55, C66 = C[3, 3], C[4, 4], C[5, 5]
        A = np.zeros((6, 6))
        # U' = Tx / C55 - p W ;  V' = Ty / C44 - q W
        A[0, 3], A[0, 2] = 1.0 / C55, -p
        A[1, 4], A[1, 2] = 1.0 / C44, -q
        # W' = (Z + p C13 U + q C23 V) / C33
        A[2, 5], A[2, 0], A[2, 1] = 1.0 / C33, p * C13 / C33, q * C23 / C33
        # Tx' = (p^2 C11 + q^2 C66) U + pq (C12 + C66) V - p C13 W'
        A[3, 0] = p * p * C11 + q * q * C66
        A[3, 1] = p * q * (C12 + C66)
        A[3] -= p * C13 * A[2]
        # Ty' = pq (C12 + C66) U + (p^2 C66 + q^2 C22) V - q C23 W'
        A[4, 0] = p * q * (C12 + C66)
        A[4, 1] = p * p * C66 + q * q * C22
        A[4] -= q * C23 * A[2]
        # Z' = p Tx + q Ty
        A[5, 3], A[5, 4] = p, q
        return A

    def _segments(self) -> List[Tuple[float, float, int]]:
        out = []
        for k, (z_b, z_t) in enumerate(self.laminate.ply_bounds()):
            # growth of the state across the ply, exp(rate t): at most e^2 in one sub-layer
            rate = float(np.max(np.abs(np.linalg.eigvals(self._scaled_system(k)).real)))
            count = max(self.sublayers, int(np.ceil(rate * (z_t - z_b) / 2.0)))
            edges = np.linspace(z_b, z_t, count + 1)
            out += [(float(z0), float(z1), k) for z0, z1 in zip(edges[:-1], edges[1:])]
        return out

    @property
    def _traction_scale(self) -> float:
        """Stress per unit displacement that brings the two halves of the state to one size [Pa/m]."""
        return max(float(np.abs(C).max()) for C in self._C) * float(np.hypot(self.p, self.q))

    def _scaled_system(self, k: int) -> np.ndarray:
        """The system matrix for the state with its tractions divided by ``_traction_scale``."""
        d = np.repeat([1.0, self._traction_scale], 3)
        return self._system(k) * d[None, :] / d[:, None]

    def _solve_states(self) -> List[np.ndarray]:
        """The scaled state at the bottom of each sub-layer (R10.9).

        Chaining the transfer matrices instead loses the solution once the state grows by
        more than about 1e8 through the thickness.
        """
        R = np.zeros((3, 3))  # tractions = R displacements; zero on the free bottom face
        up = []
        for z0, z1, k in self._layers:
            P = _expm(self._scaled_system(k) * (z1 - z0))
            F = P[:3, :3] + P[:3, 3:] @ R
            up.append((F, R))
            R = np.linalg.solve(F.T, (P[3:, :3] + P[3:, 3:] @ R).T).T
            R = 0.5 * (R + R.T)
        u = np.linalg.solve(R, np.array([0.0, 0.0, self.q0 / self._traction_scale]))
        states = []
        for F, R in reversed(up):
            u = np.linalg.solve(F, u)
            states.append(np.concatenate([u, R @ u]))
        return states[::-1]

    def state_at(self, z: float) -> Tuple[np.ndarray, int]:
        """State vector at a height in the laminate.

        Parameters
        ----------
        z : float
            Through-thickness coordinate in m, in the laminate's z.

        Returns
        -------
        state : numpy.ndarray, shape (6,)
            ``[U, V, W, Tx, Ty, Z]``: the amplitudes of ``u``, ``v`` and ``w`` in m and of
            ``tau_xz``, ``tau_yz`` and ``sigma_z`` in Pa.
        ply : int
            Index of the ply containing ``z``; a height on an interface belongs to the
            lower ply.
        """
        i = next((i for i, (_, z1, _) in enumerate(self._layers) if z <= z1 + 1e-15), len(self._layers) - 1)
        z0, z1, k = self._layers[i]
        X = _expm(self._scaled_system(k) * (min(z, z1 + 1e-15) - z0)) @ self._states[i]
        X[3:] *= self._traction_scale
        return X, k

    def profile(self, points_per_ply: int = 21) -> PaganoProfile:
        """Stresses and displacements sampled through the thickness.

        Parameters
        ----------
        points_per_ply : int, default 21
            Evenly spaced points in each ply, faces included.

        Returns
        -------
        PaganoProfile
            Amplitudes at ``n_plies * points_per_ply`` points, from bottom to top.
        """
        rows, plies, zs = [], [], []
        p, q = self.p, self.q
        for k, (z_b, z_t) in enumerate(self.laminate.ply_bounds()):
            for z in np.linspace(z_b, z_t, points_per_ply):
                X, _ = self.state_at(float(z))
                U, V, W, Tx, Ty, Z = X
                C = self._C[k]
                Wp = (Z + p * C[0, 2] * U + q * C[1, 2] * V) / C[2, 2]
                sx = -p * C[0, 0] * U - q * C[0, 1] * V + C[0, 2] * Wp
                sy = -p * C[0, 1] * U - q * C[1, 1] * V + C[1, 2] * Wp
                txy = C[5, 5] * (q * U + p * V)
                rows.append((U, V, W, sx, sy, Z, Tx, Ty, txy))
                plies.append(k)
                zs.append(z)
        a = np.array(rows)
        u, v, w, sx, sy, sz, txz, tyz, txy = (a[:, i] for i in range(9))
        return PaganoProfile(np.array(zs), u, v, w, sx, sy, sz, txz, tyz, txy, np.array(plies))

    # ----------------------------------------------------------------- fields
    def centre_deflection(self) -> float:
        """Deflection ``w`` at the plate centre ``(a/2, b/2)`` on the mid-plane, in m.

        Returns
        -------
        float
            The amplitude ``W`` at the mid-plane (exact at the centre when ``m`` and ``n``
            are 1).
        """
        return float(self.state_at(self.laminate.mid_plane)[0][2])

    def nondimensional(self) -> Dict[str, float]:
        """Pagano's normalised values for ``m = n = 1``, with ``S = a / h``.

        ``w = 100 E2 h^3 w(a/2, b/2, 0) / (q0 a^4)`` uses ``E2`` of the first ply. The stresses
        are divided by ``q0 S^2`` (normal) or ``q0 S`` (shear): ``sigma_x`` and ``sigma_y`` at
        ``(a/2, b/2)`` on the top and bottom faces, ``tau_xz`` at ``(0, b/2, 0)`` and ``tau_yz``
        at ``(a/2, 0, 0)``.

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
        prof = self.profile(2)
        top = -1
        mid, _ = self.state_at(lam.mid_plane)
        return {
            "w": 100.0 * E2 * h**3 * self.centre_deflection() / (self.q0 * self.a**4),
            "sigma_x_top": prof.sigma_x[top] / (self.q0 * S * S),
            "sigma_x_bottom": prof.sigma_x[0] / (self.q0 * S * S),
            "sigma_y_top": prof.sigma_y[top] / (self.q0 * S * S),
            "tau_xz_mid": float(mid[3]) / (self.q0 * S),
            "tau_yz_mid": float(mid[4]) / (self.q0 * S),
        }
