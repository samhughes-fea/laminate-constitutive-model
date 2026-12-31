"""Stresses on both sides of a square ply drop.

Two laminates meet along a straight front: the thick one, and the thin one that is left
when some plies stop square. Each side is solved as in :mod:`laminate_free_edge`, finite
elements through the thickness and exact exponentials away from the front, and the two are
joined along the plies that continue. The end faces of the plies that stop are free, or are
bonded to a filler such as a resin pocket [R17].
"""

from __future__ import annotations

from typing import Callable, List, Optional, Sequence, Tuple, Union

import numpy as np
from numpy.typing import ArrayLike

from .laminate_edge_delamination import (
    _RESIDUAL,
    _TURN_F,
    DelaminatedEdge,
    DelaminatedEdgeField,
    _free_resultants,
    _growing,
)
from .laminate_free_edge import _PLANE, FreeEdge, FreeEdgeField, _classical_stress, _free_edge_strain, _three
from .laminate_hygrothermal import HygrothermalEngine, ThroughThicknessState
from .laminate_materials import MaterialCard
from .laminate_materials_3d import strain_rotation_3d
from .laminate_mechanics import Laminate, Ply

#: [N_n, N_tn, M_n] among the resultants [N, M] in front axes
_ACROSS = [1, 2, 4]

_FarStress = Callable[[int, float], np.ndarray]


def _top_forces(g: FreeEdge, amplitudes: np.ndarray, far: _FarStress) -> np.ndarray:
    """Force on the top node of every ply at the front, from the element under it, in the axes of ``g`` [N/m]."""
    load, corner = g._face_load(far)
    out = np.zeros((len(corner) + 1, 3))
    for k, (ix, k0, k1, _, _) in enumerate(g._top_rows):
        U = g._U[ix]
        out[k] = corner[k] + (k0 @ (U @ (amplitudes * g._lam)) + k1 @ (U @ amplitudes)).real
    out[-1] = load[-3:] + (g._F[-3:] @ amplitudes).real
    return out * g._scale * g._h


def _interface_stiffness(g: FreeEdge) -> np.ndarray:
    """Stiffness of the softer ply at each interface to tractions [tz, nz, zz], shape (m, 3) [Pa]."""
    ply = np.array([[C[4, 4], C[3, 3], C[2, 2]] for C in g._C]) * g._scale
    return np.asarray(np.minimum(ply[:-1], ply[1:]))


def _rise(g: FreeEdge, stack: Laminate, first: int, far: _FarStress, state: Optional[ThroughThicknessState],
          engine: HygrothermalEngine, angle: float) -> np.ndarray:
    """[u_t, u_n, u_z] at the nodes of ``g`` from the through-thickness strains of its classical state, zero
    at its bottom, in front axes at ``angle``: shape (nodes, 3) [m] (R17.2).

    Ply k of ``g`` is ply ``first + k`` of ``stack``, where the state is defined.
    """
    u, z = np.zeros((2 * len(g._nodes) - 1, 3)), g._nodes * g._h
    plane = list(_PLANE)
    for i in range(len(g._nodes) - 1):
        k, half = i // g._per_ply, 0.5 * (z[i + 1] - z[i])
        C, ply = g._C[k], stack.plies[first + k]
        # eps_z = -C_3p eps_p / C_33 where sigma_z is zero, with eps_p from the classical stress
        reduced = C[np.ix_(plane, plane)] - np.outer(C[plane, 2], C[2, plane]) / C[2, 2]
        row = -np.linalg.solve(reduced, C[2, plane]) / (C[2, 2] * g._scale)
        expansion = np.zeros((1, 3))
        if state is not None:
            T, M, E = (np.atleast_1d(v) for v in state.ply_polynomials(stack, first + k))
            props = engine.properties_of(ply)
            E = np.atleast_2d(E)
            expansion = np.zeros((max(len(T), len(M), len(E)), 3))
            expansion[:len(T), 2] += T * props.alpha_vector()[2]
            expansion[:len(M), 2] += M * props.beta_vector()[2]
            # free gamma_tz, gamma_nz and eps_z; a ply's expansion has no transverse shear, an eigenstrain may
            expansion[:len(E)] += np.linalg.solve(strain_rotation_3d(ply.angle - angle), E.T)[[4, 3, 2]].T
        bottom, top = stack.z_interfaces[first + k:first + k + 2]
        low, mid, high = (
            np.array([0.0, 0.0, float(row @ far(k, y))])
            + np.polynomial.polynomial.polyval((2.0 * y - bottom - top) / (top - bottom), expansion)
            for y in (z[i], z[i] + half, z[i + 1]))
        u[2 * i + 1] = u[2 * i] + half * (5.0 * low + 8.0 * mid - high) / 12.0
        u[2 * i + 2] = u[2 * i] + half * (low + 4.0 * mid + high) / 3.0
    return u


class PlyDrop:
    """A straight front at which some plies of a laminate stop square.

    The front runs along t, at ``front_angle`` to the laminate's x axis, with the thick
    laminate on its left. Both laminates continue for more than their boundary layers.

    Parameters
    ----------
    laminate : Laminate
        The thick laminate; any ply angles, symmetric or not.
    dropped : int or sequence of int
        The plies that stop. Without a ``filler`` they are outer plies, at the bottom, the
        top or both, so that the others stay one laminate.
    front_angle : float, optional
        Direction of the front from the laminate x axis [deg]. Default 0.
    filler : MaterialCard, optional
        What takes the place of the plies that stop, at their thickness and at 0 degrees,
        such as the resin of a long pocket. Any plies may then be dropped. Default none.
    elements_per_ply : int, optional
        Elements through each ply, an even number. Default 4.

    Raises
    ------
    TypeError
        If ``laminate`` is not a :class:`Laminate`.
    ValueError
        If no ply or every ply is dropped, a ply does not exist or is repeated, or the plies
        that continue do not touch and there is no filler.

    Examples
    --------
    >>> from laminate_constitutive_model import Laminate, PlyDrop, create_default_library, solve_strains
    >>> card = create_default_library().get("E-glass/epoxy")
    >>> lam = Laminate.from_angles(card, [0, 0, 0, 0, 0], ply_thickness=1e-3)
    >>> drop = PlyDrop(lam, dropped=4, front_angle=90.0)
    >>> field = drop.solve(*solve_strains(lam, N=[500e3, 0.0, 0.0]))
    >>> field.thick.delamination(averaging_distance=1e-3).critical_interface
    3
    """

    def __init__(self, laminate: Laminate, dropped: Union[int, Sequence[int]], front_angle: float = 0.0, *,
                 filler: Optional[MaterialCard] = None, elements_per_ply: int = 4):
        self._thick = FreeEdge(laminate, front_angle, elements_per_ply=elements_per_ply)
        n = laminate.n_plies
        gone = sorted(int(k) for k in np.atleast_1d(np.asarray(dropped)))
        if not gone or len(set(gone)) != len(gone) or gone[0] < 0 or gone[-1] >= n:
            raise ValueError(f"dropped must be different ply numbers from 0 to {n - 1}")
        stay = [k for k in range(n) if k not in gone]
        if not stay:
            raise ValueError("at least one ply must continue")
        self._dropped = tuple(gone)
        self._filled = filler is not None
        plies = list(laminate.plies)
        if filler is not None:
            for k in gone:
                plies[k] = Ply(filler, plies[k].thickness, 0.0)
            stay = list(range(n))
        elif stay[-1] - stay[0] + 1 != len(stay):
            raise ValueError("plies dropped from the inside of a laminate need a filler")
        self._first = stay[0]
        #: The far side at the heights of the thick laminate, where the states are defined
        self._stack = Laminate(plies, offset=laminate.offset)
        z = laminate.z_interfaces
        thin = Laminate(plies[stay[0]:stay[-1] + 1], offset=0.5 * (z[stay[0]] + z[stay[-1] + 1]))
        # turned half round, the thin laminate is on the left of its front too
        self._thin = FreeEdge(thin, front_angle + 180.0, elements_per_ply=elements_per_ply)
        self._assemble()

    @property
    def laminate(self) -> Laminate:
        """The thick laminate."""
        return self._thick.laminate

    @property
    def thin_laminate(self) -> Laminate:
        """The laminate past the drop, at its own height."""
        return self._thin.laminate

    @property
    def dropped(self) -> Tuple[int, ...]:
        """The plies that stop, from the bottom."""
        return self._dropped

    @property
    def front_angle(self) -> float:
        """Direction of the front from the x axis [deg]."""
        return self._thick.edge_angle

    def _assemble(self) -> None:
        """The joined system (R17.3): equal displacements on the continuing plies, equal forces on every node."""
        A, B = self._thick, self._thin
        first = 6 * A._per_ply * self._first
        self._dofs = slice(first, first + len(B._U))
        U, F, _, rigid, _ = _growing(B, A._scale)
        a, b = A._U.shape[1], U.shape[1]
        self._cols = slice(0, a), slice(a, a + b)
        joint = np.hstack([A._U[self._dofs], -U, -rigid])
        forces = np.zeros((len(A._U), a + b + 4), complex)
        forces[:, :a] = A._F
        forces[self._dofs, a:a + b] = -F
        self._system = np.vstack([joint, forces])
        self._q, self._r = np.linalg.qr(self._system)

    def solve(
        self,
        eps0: ArrayLike,
        kappa: ArrayLike = (0.0, 0.0, 0.0),
        *,
        state: Optional[ThroughThicknessState] = None,
        engine: Optional[HygrothermalEngine] = None,
    ) -> "PlyDropField":
        """The stress field for one strain state of the thick laminate at the drop.

        The strain and curvature along the front and the twist are the same on both sides,
        and so are the resultants across it, N_n, N_tn and M_n. They set the strain of the thin
        laminate (R17.1).

        Parameters
        ----------
        eps0 : array_like
            Shape (3,): total reference-surface strain [ex, ey, gxy] of the thick laminate, in
            laminate axes [-].
        kappa : array_like, optional
            Shape (3,): its curvature [kx, ky, kxy] [1/m]. Default zero.
        state : ThroughThicknessState, optional
            A temperature, moisture or eigenstrain state, uniform in the plane. Default none.
        engine : HygrothermalEngine, optional
            Computes the free strains; a new one by default.

        Returns
        -------
        PlyDropField

        Raises
        ------
        ValueError
            If ``eps0`` or ``kappa`` is not three finite numbers.
        RuntimeError
            If the two sides cannot be joined accurately.
        """
        given = np.concatenate([_three(eps0, "eps0"), _three(kappa, "kappa")])
        engine = engine or HygrothermalEngine()
        active = state if state is not None and not state.is_null else None
        A, B, first = self._thick, self._thin, self._first
        abd, e = A._edge_abd(A._laminate, given)
        far = A._classical(e, active, engine)
        resultants = _free_edge_strain(abd, e, self._free(A._laminate, range(A._laminate.n_plies), active, engine))[1]
        # the strains along the front carry over; the resultants across it set the rest
        load = self._free(self._stack, range(first, first + B._laminate.n_plies), active, engine)
        load[_ACROSS] += resultants
        own = _free_edge_strain(A._edge_abd(B._laminate, given)[0], e, load)[0]
        stack = _classical_stress(self._stack, A._angle, own, active, engine)

        def past(k: int, z: float) -> np.ndarray:
            return stack(first + k, z)

        unit = B._scale * B._h / A._scale
        forces = -A._h * A._face_load(far)[0]
        forces[self._dofs] += unit * B._face_load(past)[0]
        rise = _rise(B, self._stack, first, past, active, engine, A._angle)
        nodes = slice(self._dofs.start // 3, self._dofs.stop // 3)
        rise -= _rise(A, A._laminate, 0, far, active, engine, A._angle)[nodes]
        rhs = np.concatenate([rise.ravel(), forces])
        x = np.linalg.solve(self._r, self._q.conj().T @ rhs)
        size = max(np.abs(rhs).max(), A._h * np.abs(e[:3]).max())
        if np.abs(self._system @ x - rhs).max() > _RESIDUAL * size:
            raise RuntimeError("the field at the ply drop is too ill-conditioned for this laminate")
        a, b = x[self._cols[0]] / A._h, x[self._cols[1]] / B._h
        near, over = self._corners(_top_forces(A, a, far), _top_forces(B, b, past))
        return PlyDropField(self, FreeEdgeField(A, a, e, resultants, far, near),
                            FreeEdgeField(B, b, own, resultants, past, over), given, active, engine)

    def _free(self, stack: Laminate, plies: Sequence[int], state: Optional[ThroughThicknessState],
              engine: HygrothermalEngine) -> np.ndarray:
        """[N, M] that suppress the free strain of ``plies`` of ``stack``, in front axes."""
        if state is None:
            return np.zeros(6)
        locked = _classical_stress(stack, self._thick._angle, np.zeros(6), state, engine)
        return np.asarray(np.sum([_free_resultants(stack, locked, k) for k in plies], axis=0))

    def _corners(self, near: np.ndarray, over: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """The force each interface passes at the front itself, for the averages of either side (R17.4).

        ``near`` and ``over`` are the forces on the top node of each ply from the thick and the thin side, each
        in its own axes. An interface on both sides divides its force by the stiffness of its softer ply.
        """
        A, B, first = self._thick, self._thin, self._first
        m = len(over)
        passed = near.copy()
        passed[first:first + m] -= over * _TURN_F
        both = slice(first, first + m - 1)
        stiff, soft = _interface_stiffness(A)[both], _interface_stiffness(B)
        share = stiff / (stiff + soft)
        beyond = -(1.0 - share) * passed[both] * _TURN_F
        passed[both] *= share
        return passed[:-1] / (A._scale * A._h), beyond / (B._scale * B._h)


class PlyDropField:
    """The stresses at a ply drop under one load case; built by :meth:`PlyDrop.solve`.

    The stress is singular where an end face meets the plies that continue: use averages over
    a distance, as at a free edge [R17].
    """

    def __init__(self, source: PlyDrop, thick: FreeEdgeField, thin: FreeEdgeField, given: np.ndarray,
                 state: Optional[ThroughThicknessState], engine: HygrothermalEngine):
        self._source = source
        self._thick = thick
        self._thin = thin
        self._given = given
        self._state = state
        self._engine = engine

    @property
    def source(self) -> PlyDrop:
        """The :class:`PlyDrop` that was solved."""
        return self._source

    @property
    def thick(self) -> FreeEdgeField:
        """The thick side as a :class:`FreeEdgeField`. Distances run from the drop into it, and its
        ``edge_resultants`` are those that cross the drop."""
        return self._thick

    @property
    def thin(self) -> FreeEdgeField:
        """The thin side likewise, with distances the other way. Its axes t and n are turned half round, and
        its plies are numbered in ``source.thin_laminate``."""
        return self._thin

    def long_delamination(self) -> DelaminatedEdgeField:
        """The front of a long delamination that has run from the drop into the thick laminate.

        It separates the plies that stop from those that continue; where plies stop on both faces, both
        have come off. The plies that continue then carry all the resultants (R17.5).

        Returns
        -------
        DelaminatedEdgeField
            Its ``classical_total`` and ``energy_release_rate`` are the energy release rate and its modes.

        Raises
        ------
        ValueError
            If the drop has a filler, which would hold the end of the plies.
        """
        s = self._source
        if s._filled:
            raise ValueError("the energy release rate is only available for a drop without a filler")
        first, last = s._first, s._first + s.thin_laminate.n_plies
        cracks: List[int] = ([first - 1] if first else []) + ([last - 1] if last < s.laminate.n_plies else [])
        crack = DelaminatedEdge(s.laminate, cracks, s.front_angle, elements_per_ply=s._thick._per_ply)
        return crack._solve(self._given, self._state, self._engine, carrier=1 if first else 0)
