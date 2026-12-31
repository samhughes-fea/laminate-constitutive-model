"""Stresses at the edge of a circular hole in a laminate under in-plane load.

The laminate is taken as a thin anisotropic plate, for which the resultants round a hole
have an exact solution in complex potentials [R16]. They give the strain along the hole
edge at every angle. Next to the edge, at a hole much larger than the laminate is thick,
the curvature of the edge matters little, and each angle is a straight free edge
(:class:`FreeEdge`) under that strain.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Optional, Tuple

import numpy as np
from numpy.typing import ArrayLike

from .laminate_failure_criteria import FailureCriterion
from .laminate_free_edge import _TIE, FreeEdge, FreeEdgeField, _distance, _three
from .laminate_hygrothermal import HygrothermalEngine, ThroughThicknessState
from .laminate_kinematics import integrate_abd
from .laminate_mechanics import Laminate

#: Two characteristic roots closer than this are moved this far apart
_ROOT_GAP = 1e-4
#: Coupling below this fraction of its natural size is rounding
_ZERO = 1e-9


def _roots(a: np.ndarray) -> np.ndarray:
    """The two characteristic roots with positive imaginary part, for the compliance ``a`` (R16.2)."""
    mu = np.roots([a[0, 0], -2.0 * a[0, 2], 2.0 * a[0, 1] + a[2, 2], -2.0 * a[1, 2], a[1, 1]])
    mu = mu[np.argsort(mu.imag)][2:]
    if abs(mu[1] - mu[0]) < _ROOT_GAP:
        # one double root, as in a quasi-isotropic laminate: the potentials need two
        mu = mu.mean() + 0.5 * _ROOT_GAP * np.array([-1.0, 1.0])
    return mu


@dataclass(frozen=True)
class HoleDelamination:
    """Delamination onset at every ply interface round a hole.

    Parameters
    ----------
    angles : numpy.ndarray
        Shape (a,): positions round the hole, from the laminate x axis [deg].
    distance : float
        The averaging distance [m].
    index : numpy.ndarray
        Shape (a, m): criterion index at each angle and interface; onset at 1.
    strength_ratio : numpy.ndarray
        Shape (a, m): factor on the whole load, thermal part included, that reaches onset;
        ``inf`` when none does.
    """

    angles: np.ndarray
    distance: float
    index: np.ndarray
    strength_ratio: np.ndarray

    @property
    def critical(self) -> Tuple[float, int]:
        """The angle [deg] and interface with the smallest strength ratio, the first where several tie."""
        ratio = self.strength_ratio
        i, k = np.argwhere(ratio <= ratio.min() * (1.0 + _TIE))[0]
        return float(self.angles[i]), int(k)


class CircularHole:
    """A circular hole in a large symmetric laminate under in-plane load.

    Positions round the hole are given by the angle from the laminate x axis to the
    radius. The laminate is taken as infinite: for a plate of finite width, scale the load
    to give the same stress concentration. The interlaminar field is that of a straight
    edge, which needs a radius of several laminate thicknesses [R16].

    Parameters
    ----------
    laminate : Laminate
        The laminate; symmetric about its reference surface, any ply angles.
    radius : float
        Radius of the hole [m].
    elements_per_ply : int, optional
        Elements through each ply for the interlaminar field; an even number. Default 4.

    Raises
    ------
    TypeError
        If ``laminate`` is not a :class:`Laminate`.
    ValueError
        If ``radius`` is not finite and positive, or stretching and bending are coupled.

    Examples
    --------
    The stress concentration at the side of a hole in a cross-ply laminate:

    >>> from laminate_constitutive_model import CircularHole, Laminate, create_default_library
    >>> card = create_default_library().get("T300/5208")
    >>> hole = CircularHole(Laminate.from_angles(card, [0, 90, 90, 0], 0.125e-3), radius=5e-3)
    >>> round(float(hole.resultants(0.0, 90.0, [1.0, 0.0, 0.0])[0]), 2)
    4.92
    """

    def __init__(self, laminate: Laminate, radius: float, *, elements_per_ply: int = 4):
        if not isinstance(laminate, Laminate):
            raise TypeError("CircularHole needs a Laminate")
        self._radius = _distance(radius, "radius", True)
        abd = integrate_abd(laminate)
        if np.abs(abd[:3, 3:]).max() > _ZERO * laminate.thickness * np.abs(abd[:3, :3]).max():
            raise ValueError("CircularHole needs a laminate that is symmetric about its reference surface (B = 0)")
        self._laminate = laminate
        self._per_ply = elements_per_ply
        self._a = np.linalg.inv(abd[:3, :3])
        self._mu = _roots(self._a / np.abs(self._a).max())
        self._edges: Dict[float, FreeEdge] = {}

    @property
    def laminate(self) -> Laminate:
        """The laminate."""
        return self._laminate

    @property
    def radius(self) -> float:
        """Radius of the hole [m]."""
        return self._radius

    @staticmethod
    def edge_angle(angle: float) -> float:
        """Direction of the hole edge at ``angle``, as :class:`FreeEdge` and :class:`DelaminatedEdge` take it [deg]."""
        return float(angle) - 90.0

    def resultants(self, distance: float, angle: float, N: ArrayLike) -> np.ndarray:
        """The in-plane resultants of the thin plate at a point (R16.5).

        Parameters
        ----------
        distance : float
            Distance from the hole edge along the radius [m].
        angle : float
            Position round the hole [deg].
        N : array_like
            Shape (3,): [Nx, Ny, Nxy] far from the hole, in laminate axes [N/m].

        Returns
        -------
        numpy.ndarray
            Shape (3,): [Nx, Ny, Nxy] at the point, in laminate axes [N/m].

        Raises
        ------
        ValueError
            If ``distance`` is negative, or ``angle`` or ``N`` is not finite.
        """
        far = _three(N, "N")
        r = 1.0 + _distance(distance, "distance", False) / self._radius
        if not np.isfinite(angle):
            raise ValueError("angle must be finite")
        mu, turn = self._mu, np.radians(angle)
        z = r * (np.cos(turn) + mu * np.sin(turn))
        root = np.sqrt(z**2 - 1.0 - mu**2)
        # of the two branches, the one that maps the plate outside the hole to |zeta| >= 1
        zeta = (z + root) / (1.0 - 1j * mu)
        other = (z - root) / (1.0 - 1j * mu)
        root = np.where(np.abs(zeta) >= np.abs(other), root, -root)
        zeta = (z + root) / (1.0 - 1j * mu)
        C = np.linalg.solve(np.array([[1.0, 1.0], mu]),
                            -0.5 * np.array([far[1] - 1j * far[2], 1j * far[0] - far[2]]))
        slope = -C / (zeta * root)
        return far + 2.0 * np.array([(mu**2 * slope).sum(), slope.sum(), -(mu * slope).sum()]).real

    def edge_strain(self, angle: float, N: ArrayLike, *, state: Optional[ThroughThicknessState] = None,
                    engine: Optional[HygrothermalEngine] = None) -> np.ndarray:
        """The laminate strain at the hole edge, free expansion included (R16.6).

        Together with :meth:`edge_angle` it is the input of :class:`FreeEdge`,
        :class:`DelaminatedEdge` and :func:`coupled_delamination_onset` at this position.

        Parameters
        ----------
        angle : float
            Position round the hole [deg].
        N : array_like
            Shape (3,): [Nx, Ny, Nxy] far from the hole, in laminate axes [N/m].
        state : ThroughThicknessState, optional
            A temperature, moisture or eigenstrain state, uniform in the plane, that does not
            bend the laminate. Default none.
        engine : HygrothermalEngine, optional
            Computes the free strains; a new one by default.

        Returns
        -------
        numpy.ndarray
            Shape (3,): total strain [ex, ey, gxy] in laminate axes [-].

        Raises
        ------
        ValueError
            If an input is not finite, or ``state`` bends the laminate.
        """
        load = self.resultants(0.0, angle, N)
        if state is not None and not state.is_null:
            free = (engine or HygrothermalEngine()).resultant_vector(self._laminate, state)
            if np.abs(free[3:]).max() > _ZERO * self._laminate.thickness * np.abs(free[:3]).max():
                raise ValueError("CircularHole needs a state that does not bend the laminate")
            load = load + free[:3]
        return self._a @ load

    def edge_field(self, angle: float, N: ArrayLike, *, state: Optional[ThroughThicknessState] = None,
                   engine: Optional[HygrothermalEngine] = None) -> FreeEdgeField:
        """The interlaminar field at one position round the hole.

        In the field's axes t runs along the hole edge, clockwise seen from +z, and n is the
        outward radius. The solution for each angle is kept for later load cases; opposite
        positions share one, so ``field.edge.edge_angle`` is between 0 and 180. For ``angle``
        from -90 up to 90 that is the edge direction opposite, and t23 and t13 in ply axes
        have the sign they have there; no onset check depends on it.

        Parameters
        ----------
        angle, N, state, engine
            As in :meth:`edge_strain`.

        Returns
        -------
        FreeEdgeField

        Raises
        ------
        ValueError
            If an input is not finite, or ``state`` bends the laminate.
        """
        strain = self.edge_strain(angle, N, state=state, engine=engine)
        # half a turn about z leaves a laminate as it was, so opposite positions share a solution
        key = self.edge_angle(angle) % 180.0
        if key not in self._edges:
            self._edges[key] = FreeEdge(self._laminate, key, elements_per_ply=self._per_ply)
        return self._edges[key].solve(strain, state=state, engine=engine)

    def delamination(
        self,
        N: ArrayLike,
        averaging_distance: float,
        *,
        angles: Optional[ArrayLike] = None,
        criterion: Optional[FailureCriterion] = None,
        state: Optional[ThroughThicknessState] = None,
        engine: Optional[HygrothermalEngine] = None,
    ) -> HoleDelamination:
        """Check every ply interface round the hole with the averaged stress.

        Parameters
        ----------
        N : array_like
            Shape (3,): [Nx, Ny, Nxy] far from the hole, in laminate axes [N/m].
        averaging_distance : float
            Distance from the edge over which the stress is averaged [m]; see
            :meth:`FreeEdgeField.delamination`.
        angles : array_like, optional
            Positions to check [deg]. Default every 5 degrees from 0 to 175; the other half
            of the hole is the same.
        criterion, state, engine
            As in :meth:`FreeEdgeField.delamination` and :meth:`edge_strain`.

        Returns
        -------
        HoleDelamination

        Raises
        ------
        ValueError
            If ``angles`` is empty, or for the reasons given in those two methods.
        """
        where = np.arange(0.0, 180.0, 5.0) if angles is None else np.atleast_1d(np.asarray(angles, dtype=float))
        if where.ndim != 1 or not len(where):
            raise ValueError("angles must be a list of at least one angle")
        found = [self.edge_field(t, N, state=state, engine=engine).delamination(averaging_distance, criterion)
                 for t in where]
        return HoleDelamination(where, float(averaging_distance), np.array([d.index for d in found]),
                                np.array([d.strength_ratio for d in found]))
