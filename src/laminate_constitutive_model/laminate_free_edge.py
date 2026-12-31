"""Stresses next to a straight free edge of a laminate.

Classical laminate theory leaves in-plane tractions on the end face of each ply that only
their sum over the thickness makes zero. Next to the edge an interlaminar field cancels
them and dies out within about one laminate thickness. Here the thickness is
discretised into finite elements and the direction away from the edge is solved exactly
[R13]: the displacement next to the edge is

    u(n, z) = sum_j a_j U_j(z) exp(lambda_j n),   Re lambda_j < 0,

with n the distance from the edge, the pairs (lambda_j, U_j) from one eigenproblem of the
laminate, and the amplitudes a_j from the zero traction on the edge face. The elastic
stress is singular where an interface meets the edge, so a strength check uses the stress
averaged over a distance from the edge.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, List, Optional, Tuple

import numpy as np
from numpy.typing import ArrayLike

from .laminate_failure_criteria import DelaminationOnsetCriterion, FailureCriterion
from .laminate_hygrothermal import HygrothermalEngine, ThroughThicknessState
from .laminate_kinematics import integrate_abd
from .laminate_materials_3d import rotate_stiffness_3d, strain_rotation_3d, stress_rotation_3d
from .laminate_mechanics import Laminate

# Edge axes (t, n, z): along the edge, into the laminate, up. Voigt order [tt, nn, zz, nz, tz, tn].
_PLANE = (0, 1, 5)
#: Rows of the strain operator of u = (u_t, u_n, u_z): eps = _DN u,n + _DZ u,z
_DN = np.zeros((6, 3))
_DN[1, 1] = _DN[3, 2] = _DN[5, 0] = 1.0
_DZ = np.zeros((6, 3))
_DZ[2, 2] = _DZ[3, 1] = _DZ[4, 0] = 1.0
_GAUSS = np.polynomial.legendre.leggauss(4)
#: Each element is this fraction of its neighbour away from the ply face
_GRADING = 0.35
#: Rigid motions and uniform resultants: the eigenvalues that are zero in exact arithmetic
_N_ZERO = 8
#: The zero eigenvalues must be this much smaller than the slowest decaying one
_ZERO_GAP = 0.1
#: Strength ratios this close, relatively, are equal but for rounding
_TIE = 1e-9


def _shape(t: float) -> Tuple[np.ndarray, np.ndarray]:
    """Quadratic shape functions on [-1, 1] and their derivatives; nodes at -1, 0, 1."""
    return np.array([t * (t - 1.0) / 2.0, 1.0 - t * t, t * (t + 1.0) / 2.0]), np.array([t - 0.5, -2.0 * t, t + 0.5])


def _operators(t: float, h: float) -> Tuple[np.ndarray, np.ndarray]:
    """Strain of the nine element displacements: eps = Bn u,n + Bz u."""
    N, dN = _shape(t)
    return np.kron(N, _DN), np.kron(dN * 2.0 / h, _DZ)


def _ply_fractions(n: int) -> np.ndarray:
    """Element boundaries across a ply, 0 to 1, refined geometrically towards both faces."""
    half = np.array([0.0, *(0.5 * _GRADING**k for k in range(n // 2 - 1, -1, -1))])
    return np.concatenate([half, 1.0 - half[-2::-1]])


def _distance(value: float, name: str, positive: bool) -> float:
    d = float(value)
    if not np.isfinite(d) or d < 0.0 or (positive and d == 0.0):
        raise ValueError(f"{name} must be finite and {'positive' if positive else 'not negative'}; got {value}")
    return d


def _three(value: ArrayLike, name: str) -> np.ndarray:
    v = np.asarray(value, dtype=float)
    if v.shape != (3,) or not np.isfinite(v).all():
        raise ValueError(f"{name} must be three finite numbers")
    return v


def _free_edge_strain(abd: np.ndarray, strain: np.ndarray, free_load: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """The strain in edge axes with [eps_t, kappa_t, kappa_tn] kept and N_n = N_tn = M_n = 0 (R13.1), and the
    [N_n, N_tn, M_n] of the strain that was given."""
    keep, find = [0, 3, 5], [1, 2, 4]
    e = strain.copy()
    e[find] = np.linalg.solve(abd[np.ix_(find, find)], free_load[find] - abd[np.ix_(find, keep)] @ e[keep])
    return e, (abd @ strain - free_load)[find]


def _classical_stress(lam: Laminate, angle: float, e: np.ndarray, state: Optional[ThroughThicknessState],
                      engine: HygrothermalEngine) -> Callable[[int, float], np.ndarray]:
    """Classical stress [tt, nn, tn] in ply k at height z, for the strain ``e`` in edge axes [Pa] (R13.2)."""
    plane = np.ix_(_PLANE, _PLANE)
    to_stress, to_strain = stress_rotation_3d(angle)[plane], strain_rotation_3d(angle)[plane]
    reduced = [to_stress @ p.Q_bar @ np.linalg.inv(to_strain) for p in lam.plies]

    def far(k: int, z: float) -> np.ndarray:
        strain = e[:3] + z * e[3:]
        if state is not None:
            strain = strain - to_strain @ engine.free_strain_in_ply(lam, k, state, z)
        return reduced[k] @ strain

    return far


@dataclass(frozen=True)
class InterfaceStress:
    """The stress at every ply interface, at or averaged over a distance from the edge.

    Row k is the interface between ply k (below) and ply k + 1 (above) [R13].

    Parameters
    ----------
    z : numpy.ndarray
        Shape (m,): height of each interface above the reference surface [m].
    traction : numpy.ndarray
        Shape (m, 3): [sigma_z, tau_nz, tau_tz] in edge axes: t along the edge, n into
        the laminate [Pa]. The two plies share it.
    below, above : numpy.ndarray
        Shape (m, 6): stress in the ply below and above the interface, in that ply's
        material axes, [s1, s2, s3, t23, t13, t12] [Pa].
    """

    z: np.ndarray
    traction: np.ndarray
    below: np.ndarray
    above: np.ndarray


@dataclass(frozen=True)
class EdgeDelamination:
    """Delamination onset at every ply interface next to a free edge.

    Parameters
    ----------
    distance : float
        The averaging distance [m].
    index : numpy.ndarray
        Shape (m,): criterion index of each interface, the larger of the two plies'; onset at 1.
    strength_ratio : numpy.ndarray
        Shape (m,): factor on the whole stress state, thermal part included, that
        reaches onset; ``inf`` when none does.
    stress : InterfaceStress
        The averaged stresses that were checked.
    """

    distance: float
    index: np.ndarray
    strength_ratio: np.ndarray
    stress: InterfaceStress

    @property
    def critical_interface(self) -> int:
        """The interface with the smallest strength ratio; k is between plies k and k + 1.

        The lowest one where several tie, as the two halves of a symmetric laminate do.
        """
        ratio = self.strength_ratio
        return int(np.flatnonzero(ratio <= ratio.min() * (1.0 + _TIE))[0])


class FreeEdge:
    """A straight free edge of a laminate, solved once for any number of load cases.

    The edge runs along t, at ``edge_angle`` to the laminate's x axis, with the laminate on
    its left (n = z x t points into the material): 0 for the edge y = 0 of a laminate that
    fills y > 0, 180 for the opposite edge. The laminate is taken to continue for more
    than its boundary layer, :attr:`decay_length`, in from the edge, with strains that
    change little over that distance [R13].

    Parameters
    ----------
    laminate : Laminate
        The laminate; any ply angles, symmetric or not.
    edge_angle : float, optional
        Direction of the edge from the laminate x axis [deg]. Default 0.
    elements_per_ply : int, optional
        Elements through each ply, refined towards its faces; an even number. Default 4.
        The cost grows as the cube of the total.

    Raises
    ------
    TypeError
        If ``laminate`` is not a :class:`Laminate`.
    ValueError
        If ``edge_angle`` is not finite or ``elements_per_ply`` is not even and positive.
    RuntimeError
        If the decaying solutions cannot be told from the uniform ones, which takes
        plies whose stiffnesses differ by many orders of magnitude.

    Examples
    --------
    >>> from laminate_constitutive_model import FreeEdge, Laminate, create_default_library, solve_strains
    >>> card = create_default_library().get("T300/5208")
    >>> lam = Laminate.from_angles(card, [45, -45, -45, 45], ply_thickness=0.125e-3)
    >>> field = FreeEdge(lam).solve(*solve_strains(lam, N=[50e3, 0.0, 0.0]))
    >>> onset = field.delamination(averaging_distance=0.125e-3)
    >>> onset.critical_interface, bool(onset.index[0] > onset.index[1])
    (0, True)
    """

    def __init__(self, laminate: Laminate, edge_angle: float = 0.0, *, elements_per_ply: int = 4):
        if not isinstance(laminate, Laminate):
            raise TypeError("FreeEdge needs a Laminate")
        if not np.isfinite(edge_angle):
            raise ValueError("edge_angle must be finite")
        if int(elements_per_ply) != elements_per_ply or elements_per_ply < 2 or elements_per_ply % 2:
            raise ValueError("elements_per_ply must be an even number of at least 2")
        self._laminate = laminate
        self._angle = float(edge_angle)
        m = int(elements_per_ply)
        self._per_ply = m
        # Lengths are in laminate thicknesses and stiffnesses in the largest entry, for conditioning
        self._h = laminate.thickness
        stiffness = [rotate_stiffness_3d(p.material.elastic.stiffness_matrix(), p.angle - self._angle)
                     for p in laminate.plies]
        self._scale = max(float(np.abs(C).max()) for C in stiffness)
        self._C = [C / self._scale for C in stiffness]
        z = laminate.z_interfaces / self._h
        cuts = _ply_fractions(m)
        self._nodes = np.concatenate([a + (b - a) * cuts[:-1] for a, b in zip(z[:-1], z[1:])] + [z[-1:]])
        self._solve_modes()

    @property
    def laminate(self) -> Laminate:
        """The laminate."""
        return self._laminate

    @property
    def edge_angle(self) -> float:
        """Direction of the edge from the laminate x axis [deg]."""
        return self._angle

    @property
    def decay_length(self) -> float:
        """Distance over which the slowest part of the edge field falls by a factor e [m]."""
        return float(self._h / np.abs(self._lam.real).min())

    def _element(self, e: int) -> Tuple[np.ndarray, float, np.ndarray]:
        """Stiffness, height and degrees of freedom of element ``e``."""
        return self._C[e // self._per_ply], self._nodes[e + 1] - self._nodes[e], np.arange(6 * e, 6 * e + 9)

    def _solve_modes(self) -> None:
        """The decaying solutions u = U exp(lambda n) and their edge forces F (R13.5)."""
        ne = len(self._nodes) - 1
        size = 3 * (2 * ne + 1)
        K0, K1, K2 = (np.zeros((size, size)) for _ in range(3))
        # of the plies below an interface, only the element under it loads the interface's node
        self._top_rows: List[Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = []
        for e in range(ne):
            C, h, ix = self._element(e)
            k0, k1, k2 = (np.zeros((9, 9)) for _ in range(3))
            for t, w in zip(*_GAUSS):
                Bn, Bz = _operators(t, h)
                k0 += 0.5 * h * w * Bn.T @ C @ Bn
                k1 += 0.5 * h * w * Bn.T @ C @ Bz
                k2 += 0.5 * h * w * Bz.T @ C @ Bz
            at = np.ix_(ix, ix)
            K0[at] += k0
            K1[at] += k1
            K2[at] += k2
            if (e + 1) % self._per_ply == 0 and e + 1 < ne:
                self._top_rows.append((ix, k0[6:], k1[6:], k1.T[6:], k2[6:]))
        # force F = K0 u' + K1 u, equilibrium F' = K1^T u' + K2 u
        inv = np.linalg.inv(K0)
        H = np.block([[-inv @ K1, inv], [K2 - K1.T @ inv @ K1, K1.T @ inv]])
        lam, V = np.linalg.eig(H)
        order = np.argsort(np.abs(lam))
        zero, rest = order[:_N_ZERO], order[_N_ZERO:]
        decaying = rest[lam[rest].real < 0.0]
        if len(decaying) != size - _N_ZERO // 2 or np.abs(lam[zero]).max() > _ZERO_GAP * np.abs(lam[rest]).min():
            raise RuntimeError("the free-edge eigenproblem is too ill-conditioned for this laminate")
        self._lam, self._U, self._F = lam[decaying], V[:size, decaying], V[size:, decaying]

    def _edge_abd(self, laminate: Laminate, strain: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """The ABD matrix of ``laminate`` and a strain [eps0, kappa], turned into edge axes."""
        plane = np.ix_(_PLANE, _PLANE)
        Ts = np.kron(np.eye(2), stress_rotation_3d(self._angle)[plane])
        Te = np.kron(np.eye(2), strain_rotation_3d(self._angle)[plane])
        return Ts @ integrate_abd(laminate) @ np.linalg.inv(Te), Te @ strain

    def _classical(self, e: np.ndarray, state: Optional[ThroughThicknessState], engine: HygrothermalEngine
                   ) -> Callable[[int, float], np.ndarray]:
        """:func:`_classical_stress` of this laminate, in edge axes."""
        return _classical_stress(self._laminate, self._angle, e, state, engine)

    def _face_load(self, far: Callable[[int, float], np.ndarray]) -> Tuple[np.ndarray, np.ndarray]:
        """Nodal forces of a classical stress on a face n = constant, and the part of the element under
        each interface at the interface's node (R13.7)."""
        ne = len(self._nodes) - 1
        load, corner = np.zeros(3 * (2 * ne + 1)), np.zeros((self._laminate.n_plies - 1, 3))
        for i in range(ne):
            _, h, ix = self._element(i)
            own = np.zeros(9)
            for t, w in zip(*_GAUSS):
                s = far(i // self._per_ply, (self._nodes[i] + 0.5 * h * (1.0 + t)) * self._h) / self._scale
                own += 0.5 * h * w * np.kron(_shape(t)[0], [s[2], s[1], 0.0])
            load[ix] += own
            if (i + 1) % self._per_ply == 0 and i + 1 < ne:
                corner[i // self._per_ply] = own[6:]
        return load, corner

    def solve(
        self,
        eps0: ArrayLike,
        kappa: ArrayLike = (0.0, 0.0, 0.0),
        *,
        state: Optional[ThroughThicknessState] = None,
        engine: Optional[HygrothermalEngine] = None,
    ) -> "FreeEdgeField":
        """The stress field for one strain state of the laminate near the edge.

        Only the strain and curvature along the edge and the twist are used. The other
        three components follow from the resultants that vanish on a free edge, N_n, N_tn
        and M_n (R13.2), so a shell model's strain need not satisfy them exactly;
        :attr:`FreeEdgeField.edge_resultants` tells how far it was from doing so.

        Parameters
        ----------
        eps0 : array_like
            Shape (3,): total reference-surface strain [ex, ey, gxy] in laminate axes [-].
        kappa : array_like, optional
            Shape (3,): curvature [kx, ky, kxy] in laminate axes [1/m]. Default zero.
        state : ThroughThicknessState, optional
            A temperature, moisture or eigenstrain state, uniform in the plane. Default none.
        engine : HygrothermalEngine, optional
            Computes the free strains; a new one by default.

        Returns
        -------
        FreeEdgeField

        Raises
        ------
        ValueError
            If ``eps0`` or ``kappa`` is not three finite numbers.
        """
        given = np.concatenate([_three(eps0, "eps0"), _three(kappa, "kappa")])
        engine = engine or HygrothermalEngine()
        active = state if state is not None and not state.is_null else None
        abd, strain = self._edge_abd(self._laminate, given)
        to_stress = stress_rotation_3d(self._angle)[np.ix_(_PLANE, _PLANE)]
        free_load = np.zeros(6)
        if active is not None:
            free_load = np.kron(np.eye(2), to_stress) @ engine.resultant_vector(self._laminate, active)
        e, resultants = _free_edge_strain(abd, strain, free_load)
        far = self._classical(e, active, engine)
        # the edge face is free: the decaying forces cancel the classical tractions
        load, corner = self._face_load(far)
        # four force resultants of every solution vanish, so the system is consistent but not square
        a = np.linalg.lstsq(self._F, -load.astype(complex), rcond=1e-13)[0]
        for k, (ix, k0, k1, _, _) in enumerate(self._top_rows):
            corner[k] += (k0 @ (self._U[ix] @ (a * self._lam)) + k1 @ (self._U[ix] @ a)).real
        return FreeEdgeField(self, a, e, resultants, far, corner)


class FreeEdgeField:
    """The stresses next to a free edge under one load case; built by :meth:`FreeEdge.solve`.

    Distances are measured from the edge into the laminate. The stress at the edge itself
    is singular at the ply interfaces: values there depend on ``elements_per_ply``, and
    averages over a distance do not [R13].
    """

    def __init__(self, edge: FreeEdge, amplitudes: np.ndarray, strain: np.ndarray, resultants: np.ndarray,
                 far: Callable[[int, float], np.ndarray], corner: np.ndarray):
        self._edge = edge
        self._a = amplitudes
        self._strain = strain
        self._resultants = resultants
        self._far = far
        self._corner = corner

    @property
    def edge(self) -> FreeEdge:
        """The :class:`FreeEdge` that was solved."""
        return self._edge

    @property
    def strain(self) -> np.ndarray:
        """[eps_t, eps_n, gamma_tn, kappa_t, kappa_n, kappa_tn] away from the edge, in edge axes [-, 1/m]."""
        return self._strain.copy()

    @property
    def edge_resultants(self) -> np.ndarray:
        """[N_n, N_tn, M_n] of the strain that was given, zero on an exact free edge [N/m, N/m, N]."""
        return self._resultants.copy()

    def _weights(self, distance: float, average: bool) -> np.ndarray:
        """Amplitude of each decaying solution at, or averaged from the edge to, a distance."""
        x = self._edge._lam * distance / self._edge._h
        return self._a * (np.expm1(x) / x if average else np.exp(x))

    def _ply_stress(self, k: int, z: float, element: int, weights: np.ndarray) -> np.ndarray:
        """Stress in ply k at height z, edge axes [Pa]."""
        g = self._edge
        C, h, ix = g._element(element)
        Bn, Bz = _operators(2.0 * (z / g._h - g._nodes[element]) / h - 1.0, h)
        strain = Bn @ (g._U[ix] @ (weights * g._lam)) + Bz @ (g._U[ix] @ weights)
        stress = (C @ strain).real * g._scale
        stress[list(_PLANE)] += self._far(k, z)
        return stress

    def _material(self, k: int, stress: np.ndarray) -> np.ndarray:
        return stress_rotation_3d(self._edge._laminate.plies[k].angle - self._edge._angle) @ stress

    def stress(self, distance: float, z: float, side: str = "above", *, average: bool = False) -> np.ndarray:
        """The full stress at a point, or averaged from the edge to it, in edge axes.

        Between ply interfaces this is the stress of the displacement field. At an
        interface :meth:`interface_stress` gives a better interlaminar stress. Near mid-ply the
        interlaminar components are 2 to 4 % off whatever ``elements_per_ply``; split the
        ply into two of the same angle for better ones [R13].

        Parameters
        ----------
        distance : float
            Distance from the edge [m].
        z : float
            Height above the reference surface [m].
        side : {"above", "below"}, optional
            The ply taken when z is on an interface. Default ``"above"``.
        average : bool, optional
            Average from the edge to ``distance`` at this height. Default ``False``.

        Returns
        -------
        numpy.ndarray
            Shape (6,): [s_tt, s_nn, s_zz, t_nz, t_tz, t_tn] [Pa].

        Raises
        ------
        ValueError
            If ``distance`` is negative (or zero, for an average) or ``z`` is outside the laminate.
        """
        g = self._edge
        d = _distance(distance, "distance", average)
        k = g._laminate.ply_index_at(z, side)
        first = k * g._per_ply
        own = g._nodes[first:first + g._per_ply + 1]
        inside = int(np.searchsorted(own, z / g._h, side="right")) - 1
        element = first + min(max(inside, 0), g._per_ply - 1)
        return self._ply_stress(k, z, element, self._weights(d, average))

    def interface_stress(self, distance: float, *, average: bool = False) -> InterfaceStress:
        """The stress on every ply interface at a distance, or averaged from the edge to it.

        The interlaminar stress is the traction that balances the plies below the
        interface (R13.8), one value for both plies. Its average includes the part that the
        discrete field concentrates at the edge itself (R13.9), so it converges quickly.

        Parameters
        ----------
        distance : float
            Distance from the edge [m].
        average : bool, optional
            Average from the edge to ``distance``, exactly. Default ``False``.

        Returns
        -------
        InterfaceStress

        Raises
        ------
        ValueError
            If ``distance`` is negative (or zero, for an average).
        """
        g = self._edge
        d = _distance(distance, "distance", average)
        w = self._weights(d, average)
        z = np.array(g._laminate.z_interfaces[1:-1])
        traction, below, above = np.zeros((len(z), 3)), np.zeros((len(z), 6)), np.zeros((len(z), 6))
        for k, (ix, k0, k1, k1t, k2) in enumerate(g._top_rows):
            U = g._U[ix]
            force = (k2 @ (U @ w) + (k1t - k1) @ (U @ (w * g._lam)) - k0 @ (U @ (w * g._lam**2))).real
            if average:
                force -= self._corner[k] * g._h / d
            traction[k] = force[::-1] * g._scale
            top = (k + 1) * g._per_ply
            for out, ply, element in ((below, k, top - 1), (above, k + 1, top)):
                s = self._ply_stress(ply, z[k], element, w)
                s[2:5] = traction[k]
                out[k] = self._material(ply, s)
        return InterfaceStress(z, traction, below, above)

    def delamination(self, averaging_distance: float, criterion: Optional[FailureCriterion] = None
                     ) -> EdgeDelamination:
        """Check every ply interface for delamination onset with the averaged stress.

        The averaging distance is a property of the material system, found by fitting the
        criterion to measured onset loads; there is no default [R13].

        Parameters
        ----------
        averaging_distance : float
            Distance from the edge over which the stress is averaged [m].
        criterion : FailureCriterion, optional
            A criterion that takes the six stress components. Default
            :class:`DelaminationOnsetCriterion`.

        Returns
        -------
        EdgeDelamination

        Raises
        ------
        ValueError
            If the distance is not positive, the laminate has one ply, or a ply has no strength.
        """
        stress = self.interface_stress(averaging_distance, average=True)
        index, ratio = self._check(stress, criterion)
        return EdgeDelamination(float(averaging_distance), index, ratio, stress)

    def _check(self, stress: InterfaceStress, criterion: Optional[FailureCriterion]) -> Tuple[np.ndarray, np.ndarray]:
        """Index and strength ratio of every interface under ``stress``, the worse of its two plies."""
        plies = self._edge._laminate.plies
        if len(plies) < 2:
            raise ValueError("a laminate of one ply has no interface to delaminate")
        strengths = [p.material.strength for p in plies if p.material.strength is not None]
        if len(strengths) < len(plies):
            raise ValueError("every ply needs a strength to check delamination")
        check = criterion or DelaminationOnsetCriterion()
        index, ratio = np.zeros(len(plies) - 1), np.zeros(len(plies) - 1)
        for k in range(len(plies) - 1):
            both = [check.for_material(p.material).evaluate(s[k], strength)
                    for p, strength, s in ((plies[k], strengths[k], stress.below),
                                           (plies[k + 1], strengths[k + 1], stress.above))]
            index[k] = max(r.index for r in both)
            ratio[k] = min(r.strength_ratio for r in both)
        return index, ratio
