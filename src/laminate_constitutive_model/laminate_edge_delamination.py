"""Energy release rate of a delamination that runs in from a straight free edge.

Ahead of the crack front the laminate is whole; behind it the plies are split into
sublaminates that touch nothing. Both are solved as in :mod:`laminate_free_edge`: finite
elements through the thickness, exact exponentials in the direction n away from the edge.
The two solutions are joined at the front, and the energy release rate is the work that
closes the crack again over a short length, split into opening (I), shear across the front
(II) and tearing along it (III) [R14].
"""

from __future__ import annotations

from copy import copy
from dataclasses import dataclass
from typing import Callable, List, NamedTuple, Optional, Sequence, Tuple, Union

import numpy as np
from numpy.typing import ArrayLike

from .laminate_fracture import InterlaminarToughness, benzeggagh_kenane
from .laminate_free_edge import _PLANE, FreeEdge, _distance, _free_edge_strain, _three
from .laminate_hygrothermal import HygrothermalEngine, ThroughThicknessState
from .laminate_mechanics import Laminate

#: Half a turn about z maps a laminate on itself and a decaying solution on a growing one (R14.3)
_TURN_U = np.array([-1.0, -1.0, 1.0])
_TURN_F = np.array([1.0, 1.0, -1.0])
#: The total of a short delamination is the limit of the closure integral, taken at this part of the closure length (R14.8)
_LIMIT = 1e-4
#: The joined solution must meet its conditions to this, relative to its size
_RESIDUAL = 1e-6
_CLOSURE_GAUSS = np.polynomial.legendre.leggauss(32)


@dataclass(frozen=True)
class EnergyReleaseRate:
    """Energy release rate at the front of each delamination, split into modes [R14].

    Between unlike plies the split depends on the closure length and has no limit as
    that goes to zero; the total does not depend on it. Quote the length with the split.

    Parameters
    ----------
    interfaces : tuple of int
        The delaminated interfaces; k is between plies k and k + 1.
    G_I, G_II, G_III : numpy.ndarray
        Shape (m,): opening, shear across the front and tearing along it, one value per
        delaminated interface [J/m^2].
    closure_length : float
        The length over which the crack was closed [m].
    overlap : numpy.ndarray
        Shape (m,), bool: the faces would pass through each other at the closure length.
        Contact is not modelled, so G_I of such an interface is not an opening.
    """

    interfaces: Tuple[int, ...]
    G_I: np.ndarray
    G_II: np.ndarray
    G_III: np.ndarray
    closure_length: float
    overlap: np.ndarray

    @property
    def total(self) -> np.ndarray:
        """G_I + G_II + G_III, shape (m,) [J/m^2]."""
        return np.asarray(self.G_I + self.G_II + self.G_III)

    @property
    def mode_ratio(self) -> np.ndarray:
        """(G_II + G_III) / total, shape (m,), kept between 0 and 1; zero where the total is [-]."""
        total = self.total
        shear = self.G_II + self.G_III
        return np.clip(np.divide(shear, total, out=np.zeros_like(total), where=total > 0.0), 0.0, 1.0)

    def index(self, toughness: InterlaminarToughness) -> np.ndarray:
        """Total over the Benzeggagh-Kenane toughness at this mode ratio; growth at 1 (R14.10).

        The energy goes with the square of the load: growth starts when the whole state,
        thermal part included, is multiplied by ``index**-0.5``.

        Parameters
        ----------
        toughness : InterlaminarToughness
            Toughness of the interface.

        Returns
        -------
        numpy.ndarray
            Shape (m,) [-].
        """
        return np.asarray(self.total / benzeggagh_kenane(self.mode_ratio, toughness))


class _Part(NamedTuple):
    """One sublaminate behind the front, and where its unknowns and nodes sit in the joined system."""

    edge: FreeEdge
    dofs: slice
    growing: slice
    rigid: slice
    decaying: slice


def _heights(g: FreeEdge) -> np.ndarray:
    """Height of every node, mid-side ones included [m]."""
    z = np.empty(2 * len(g._nodes) - 1)
    z[::2] = g._nodes
    z[1::2] = 0.5 * (g._nodes[1:] + g._nodes[:-1])
    return z * g._h


def _growing(g: FreeEdge, scale: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, int]:
    """Solutions of a laminate that grow with n, their forces in units of ``scale`` and rates [1/m], its
    rigid motions and node count (R14.3)."""
    nodes = len(g._U) // 3
    U = g._U * np.tile(_TURN_U, nodes)[:, None]
    F = g._F * np.tile(_TURN_F, nodes)[:, None] * (g._scale / scale)
    rigid = np.zeros((3 * nodes, 4))
    for i in range(3):
        rigid[i::3, i] = 1.0
    rigid[1::3, 3] = _heights(g)
    return U, F, -g._lam / g._h, rigid, nodes


def _free_resultants(lam: Laminate, locked: Callable[[int, float], np.ndarray], k: int) -> np.ndarray:
    """[N, M] that ply k needs to suppress its free strain, in edge axes; the opposite of its stress then."""
    low, high = lam.z_interfaces[k:k + 2]
    out = np.zeros(6)
    for t, w in zip(*_CLOSURE_GAUSS):
        z = 0.5 * (low + high) + 0.5 * (high - low) * t
        out -= 0.5 * (high - low) * w * np.kron([1.0, z], locked(k, z))
    return out


class DelaminatedEdge:
    """A free edge of a laminate with one or more delaminations of equal length.

    The edge is that of :class:`FreeEdge`. Several interfaces may be delaminated at once,
    as the two mirror-image ones of a symmetric edge-delamination specimen are.

    Parameters
    ----------
    laminate : Laminate
        The laminate; any ply angles, symmetric or not.
    interfaces : int or sequence of int
        The delaminated interfaces; k is between plies k and k + 1.
    edge_angle : float, optional
        Direction of the edge from the laminate x axis [deg]. Default 0.
    length : float, optional
        Length of the delamination, from the edge to its front [m]. Default ``None``: long
        against the thickness, when the energy release rate no longer depends on it.
    elements_per_ply : int, optional
        Elements through each ply, an even number. Default 4.

    Raises
    ------
    TypeError
        If ``laminate`` is not a :class:`Laminate`.
    ValueError
        If an interface does not exist or is repeated, or ``length`` is not positive.

    Examples
    --------
    >>> from laminate_constitutive_model import DelaminatedEdge, Laminate, create_default_library
    >>> card = create_default_library().get("T300/5208")
    >>> lam = Laminate.from_angles(card, [0, 90, 90, 0], ply_thickness=0.125e-3)
    >>> crack = DelaminatedEdge(lam, [0, 2]).solve([5e-3, 0.0, 0.0])
    >>> G = crack.energy_release_rate(closure_length=0.125e-3 / 4)
    >>> bool(abs(G.total.sum() / crack.classical_total - 1.0) < 1e-3)
    True
    """

    def __init__(self, laminate: Laminate, interfaces: Union[int, Sequence[int]], edge_angle: float = 0.0, *,
                 length: Optional[float] = None, elements_per_ply: int = 4):
        self._whole = FreeEdge(laminate, edge_angle, elements_per_ply=elements_per_ply)
        cracks = sorted(int(k) for k in np.atleast_1d(np.asarray(interfaces)))
        n = laminate.n_plies
        if not cracks or len(set(cracks)) != len(cracks) or cracks[0] < 0 or cracks[-1] > n - 2:
            raise ValueError(f"interfaces must be different numbers from 0 to {n - 2}")
        self._cracks = tuple(cracks)
        self._length = None if length is None else _distance(length, "length", True)
        cuts = [0, *(k + 1 for k in cracks), n]
        z = laminate.z_interfaces
        self._edges = [
            FreeEdge(Laminate(list(laminate.plies[a:b]), offset=0.5 * (z[a] + z[b])), self._whole.edge_angle,
                     elements_per_ply=self._whole._per_ply)
            for a, b in zip(cuts[:-1], cuts[1:])]
        self._assemble()

    @property
    def laminate(self) -> Laminate:
        """The laminate."""
        return self._whole.laminate

    @property
    def interfaces(self) -> Tuple[int, ...]:
        """The delaminated interfaces, from the bottom."""
        return self._cracks

    @property
    def length(self) -> Optional[float]:
        """Length of the delamination [m]; ``None`` when long."""
        return self._length

    def _with_length(self, length: float) -> "DelaminatedEdge":
        """The same edge and interfaces with another length; the eigenproblems are not solved again."""
        other = copy(self)
        other._length = length
        other._assemble()
        return other

    def _assemble(self) -> None:
        """The sublaminates and the joined system of R14.4 to R14.6, factorised.

        Unknowns: amplitudes of the decaying solutions ahead, then for each part its growing
        solutions, four rigid motions and, at a finite length, its decaying ones from the edge.
        Displacements are in metres and forces per unit length in units of the whole laminate's stiffness.
        """
        whole, m = self._whole, self._whole._per_ply
        self._parts: List[_Part] = []
        col = ahead = whole._U.shape[1]
        first = 0
        for edge in self._edges:
            last = first + edge.laminate.n_plies
            c = edge._U.shape[1]
            back = 0 if self._length is None else c
            self._parts.append(_Part(edge, slice(6 * m * first, 6 * m * last + 3), slice(col, col + c),
                                     slice(col + c, col + c + 4), slice(col + c + 4, col + c + 4 + back)))
            col += c + 4 + back
            first = last
        size = whole._U.shape[0]
        joint, forces, face = [], np.zeros((size, col), complex), []
        forces[:, :ahead] = whole._F
        for p in self._parts:
            U, F, rate, rigid, nodes = _growing(p.edge, whole._scale)
            rows = np.zeros((len(U), col), complex)
            rows[:, :ahead], rows[:, p.growing], rows[:, p.rigid] = whole._U[p.dofs], -U, -rigid
            forces[p.dofs, p.growing] -= F
            if self._length is not None:
                g = p.edge
                fade = np.exp(-rate * self._length)
                own = F * np.tile(_TURN_F, nodes)[:, None]
                rows[:, p.decaying] = -g._U * fade
                forces[p.dofs, p.decaying] -= own * fade
                free = np.zeros((len(U), col), complex)
                free[:, p.growing], free[:, p.decaying] = F * fade, own
                face.append(free)
            joint.append(rows)
        self._system = np.vstack([*joint, forces, *face])
        self._q, self._r = np.linalg.qr(self._system)

    def _thickening(self, p: _Part, change: np.ndarray) -> np.ndarray:
        """u_z at the nodes of a part from the classical strain ``change``, zero at its bottom (R14.2)."""
        g, z = p.edge, _heights(p.edge)
        u = np.zeros(len(z))
        for e in range(len(g._nodes) - 1):
            C = g._C[e // g._per_ply]
            low, mid = (-C[2, _PLANE] @ (change[:3] + z[2 * e + i] * change[3:]) / C[2, 2] for i in (0, 1))
            half = z[2 * e + 1] - z[2 * e]
            u[2 * e + 1] = u[2 * e] + 0.5 * half * (low + mid)
            u[2 * e + 2] = u[2 * e] + 2.0 * half * mid
        return u

    def solve(
        self,
        eps0: ArrayLike,
        kappa: ArrayLike = (0.0, 0.0, 0.0),
        *,
        state: Optional[ThroughThicknessState] = None,
        engine: Optional[HygrothermalEngine] = None,
    ) -> "DelaminatedEdgeField":
        """The crack-front field for one strain state of the laminate near the edge.

        As in :meth:`FreeEdge.solve`, the strain and curvature along the edge and the twist are
        kept and the rest follows from the free edge, here for each sublaminate by itself.

        Parameters
        ----------
        eps0 : array_like
            Shape (3,): total reference-surface strain [ex, ey, gxy] in laminate axes [-].
        kappa : array_like, optional
            Shape (3,): curvature [kx, ky, kxy] in laminate axes [1/m]. Default zero.
        state : ThroughThicknessState, optional
            A temperature or moisture state, uniform in the plane. Default none.
        engine : HygrothermalEngine, optional
            Computes the free strains; a new one by default.

        Returns
        -------
        DelaminatedEdgeField

        Raises
        ------
        ValueError
            If ``eps0`` or ``kappa`` is not three finite numbers.
        RuntimeError
            If the two sides of the crack front cannot be joined accurately.
        """
        given = np.concatenate([_three(eps0, "eps0"), _three(kappa, "kappa")])
        return self._solve(given, state, engine or HygrothermalEngine())

    def _solve(self, given: np.ndarray, state: Optional[ThroughThicknessState], engine: HygrothermalEngine,
               carrier: Optional[int] = None) -> "DelaminatedEdgeField":
        """As :meth:`solve`. With ``carrier`` the resultants of ``given`` go on through that part (R17.5)."""
        active = state if state is not None and not state.is_null else None
        whole, lam = self._whole, self._whole.laminate
        # free strains belong to heights in the whole laminate, so they are integrated there
        locked = whole._classical(np.zeros(6), active, engine)
        free = [np.zeros(6) if active is None else _free_resultants(lam, locked, k) for k in range(lam.n_plies)]
        abd, strain = whole._edge_abd(lam, given)
        load, passed = np.sum(free, axis=0), np.zeros(6)
        if carrier is not None:
            passed[[1, 2, 4]] = _free_edge_strain(abd, strain, load)[1]
        e, _ = _free_edge_strain(abd, strain, load + passed)
        released = self._potential(abd, e, load + passed)
        changes, tops, joint, face = [], [], [], []
        forces = np.zeros(len(whole._U))
        first = 0
        for i, p in enumerate(self._parts):
            g = p.edge
            n = g.laminate.n_plies
            load = np.sum(free[first:first + n], axis=0) + (passed if i == carrier else 0.0)
            abd = whole._edge_abd(g.laminate, given)[0]
            own, _ = _free_edge_strain(abd, strain, load)
            released -= self._potential(abd, own, load)
            unit = g._scale * g._h / whole._scale
            shift = first
            change = own - e
            # the state cancels between the two sides of the front: only the change of strain acts there
            moved = unit * g._face_load(g._classical(change, None, engine))[0]
            forces[p.dofs] += moved
            tops.append(moved[-3:])
            joint.append(np.kron(self._thickening(p, change), [0.0, 0.0, 1.0]))
            if self._length is not None:
                far = whole._classical(own, active, engine)
                face.append(-unit * g._face_load(lambda k, z: far(k + shift, z))[0])
            changes.append(change)
            first += n
        rhs = np.concatenate([*joint, forces, *face])
        x = np.linalg.solve(self._r, self._q.conj().T @ rhs)
        # without a mismatch the right side is rounding, so the strain of the laminate sets the scale too
        size = max(np.abs(rhs).max(), whole._h * np.abs(e[:3]).max())
        if np.abs(self._system @ x - rhs).max() > _RESIDUAL * size:
            raise RuntimeError("the crack-front field is too ill-conditioned for this laminate")
        return DelaminatedEdgeField(self, x, changes, tops, released if self._length is None else None)

    @staticmethod
    def _potential(abd: np.ndarray, e: np.ndarray, free: np.ndarray) -> float:
        """Elastic energy per area less the part that depends on the state alone [J/m^2] (R14.7)."""
        return float(0.5 * e @ abd @ e - e @ free)


class DelaminatedEdgeField:
    """The solution around the crack fronts for one load case; built by :meth:`DelaminatedEdge.solve`."""

    def __init__(self, source: DelaminatedEdge, x: np.ndarray, changes: List[np.ndarray],
                 tops: List[np.ndarray], classical_total: Optional[float]):
        self._source = source
        self._x = x
        self._changes = changes
        self._classical_total = classical_total
        whole = source._whole
        ahead = x[:whole._U.shape[1]]
        lam = whole._lam
        traction, tip = [], []
        for i, k in enumerate(source.interfaces):
            ix, k0, k1, k1t, k2 = whole._top_rows[k]
            U = whole._U[ix]
            traction.append((k2 @ U + (k1t - k1) @ (U * lam) - k0 @ (U * lam**2)) * ahead)
            tip.append((k0 @ (U @ (lam * ahead)) + k1 @ (U @ ahead)).real - self._behind_force(i) - tops[i])
        self._traction, self._tip = traction, tip

    @property
    def source(self) -> DelaminatedEdge:
        """The :class:`DelaminatedEdge` that was solved."""
        return self._source

    @property
    def classical_total(self) -> Optional[float]:
        """Energy release rate of all the delaminations together by laminate theory, exact for a long one
        [J/m^2]; ``None`` at a finite length (R14.7)."""
        return self._classical_total

    def _behind_force(self, i: int) -> np.ndarray:
        """Force on the top node of part i at the front, the classical stresses left out."""
        s = self._source
        p = s._parts[i]
        g = p.edge
        F = _growing(g, s._whole._scale)[1][-3:]
        force = (F @ self._x[p.growing]).real
        if s._length is not None:
            force += (F * _TURN_F[:, None] @ (np.exp(g._lam * s._length / g._h) * self._x[p.decaying])).real
        return np.asarray(force)

    def _face(self, i: int, top: bool, r: np.ndarray) -> np.ndarray:
        """Displacement of the top or bottom face of part i at distances r behind the front, less the
        intact classical field: shape (r, 3) [m]."""
        s = self._source
        p = s._parts[i]
        g, at = p.edge, slice(-3, None) if top else slice(0, 3)
        U = g._U[at]
        rate = -g._lam / g._h
        grow, rigid = self._x[p.growing], self._x[p.rigid].real
        u = (np.exp(-np.outer(r, rate)) @ ((U * _TURN_U[:, None]) * grow).T).real
        if s._length is not None:
            u += (np.exp(-np.outer(s._length - r, rate)) @ (U * self._x[p.decaying]).T).real
        z = g.laminate.z_interfaces[-1 if top else 0]
        d = self._changes[i]
        u += rigid[:3]
        u[:, 0] -= r * d[2]
        u[:, 1] += rigid[3] * z - r * (d[1] + z * d[4])
        u[:, 2] += rigid[3] * r - 0.5 * r**2 * d[4]
        u[:, 2] += s._thickening(p, d)[-1 if top else 0]
        return np.asarray(u)

    def opening(self, distance: ArrayLike) -> np.ndarray:
        """Displacement of the upper face of each delamination relative to the lower one.

        Parameters
        ----------
        distance : array_like
            Distances behind the crack front, towards the edge [m]. Shape (p,) or a number.

        Returns
        -------
        numpy.ndarray
            Shape (m, p, 3): [u_t, u_n, u_z] per delaminated interface and distance [m]. A negative u_z
            is an overlap: contact is not modelled.

        Raises
        ------
        ValueError
            If a distance is negative or beyond the edge.
        """
        r = np.atleast_1d(np.asarray(distance, dtype=float))
        end = self._source._length
        if r.ndim != 1 or not np.isfinite(r).all() or r.min() < 0.0 or (end is not None and r.max() > end):
            raise ValueError("distance must be between the crack front and the edge")
        return np.array([self._face(i + 1, False, r) - self._face(i, True, r)
                         for i in range(len(self._source.interfaces))])

    def energy_release_rate(self, closure_length: float) -> EnergyReleaseRate:
        """Energy release rate of each delamination and its modes, by the crack-closure integral (R14.8).

        The work that the stress ahead of the front does in closing the crack over
        ``closure_length``, divided by that length. Between unlike plies the modes depend on
        it, so there is no default; a quarter to a half of a ply agrees with a model of
        the resin layer between the plies [R14]. Take it no smaller than the elements at the interface.

        Parameters
        ----------
        closure_length : float
            Length over which the crack is closed [m].

        Returns
        -------
        EnergyReleaseRate

        Raises
        ------
        ValueError
            If the length is not positive or is more than the delamination's.
        """
        s = self._source
        D = _distance(closure_length, "closure_length", True)
        if s._length is not None and D > s._length:
            raise ValueError("closure_length must not be more than the length of the delamination")
        G = self._closure_work(D)
        if s._length is not None:
            # closing a short crack also shortens it, which changes the total; the split keeps its closure length
            total, found = self._closure_work(_LIMIT * D).sum(axis=1), G.sum(axis=1)
            G *= np.divide(total, found, out=np.ones_like(found), where=found > 0.0)[:, None]
        return EnergyReleaseRate(s.interfaces, G[:, 2], G[:, 1], G[:, 0], D, self.opening(D)[:, 0, 2] < 0.0)

    def _closure_work(self, D: float) -> np.ndarray:
        """Work per length that closes each crack over D, by component [t, n, z]: shape (m, 3) [J/m^2]."""
        whole = self._source._whole
        # r = D c^3 gathers the points at the front, where the stress is singular
        c = 0.5 * (1.0 + _CLOSURE_GAUSS[0])
        r, weight = D * c**3, 1.5 * D * c**2 * _CLOSURE_GAUSS[1]
        jump, end = self.opening(D - r), self.opening(D)[:, 0]
        fade = np.exp(np.outer(whole._lam / whole._h, r))
        G = np.zeros((len(jump), 3))
        for i, q in enumerate(self._traction):
            work = np.einsum("ij,ji,j->i", (q @ fade).real / whole._h, jump[i], weight) - self._tip[i] * end[i]
            G[i] = work * whole._scale / (2.0 * D)
        return G
