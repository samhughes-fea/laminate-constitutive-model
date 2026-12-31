"""Onset of an edge delamination by strength and energy together.

The stress at a free edge is singular, so a strength alone is always exceeded there, and a
delamination of no length releases no energy, so a toughness alone is never reached.
Leguillon's coupled criterion asks for both over one length: a delamination of finite
length appears at the lowest load at which the stress exceeds the strength all along it
and the energy it releases pays for its faces [R15]. The length is a result, not an input.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Sequence, Tuple, Union

import numpy as np
from numpy.typing import ArrayLike

from .laminate_edge_delamination import DelaminatedEdge
from .laminate_failure_criteria import FailureCriterion
from .laminate_fracture import InterlaminarToughness, benzeggagh_kenane
from .laminate_free_edge import FreeEdge, _distance
from .laminate_hygrothermal import HygrothermalEngine, ThroughThicknessState
from .laminate_mechanics import Laminate

#: Trial lengths: the shortest, in smallest elements, the longest, in boundary-layer lengths, and the largest step
_SHORTEST, _LONGEST, _STEP = 0.25, 6.0, 1.35
#: A factor on the load beyond this comes from rounding in a stress or an energy that is zero
_NEVER = 1e9


@dataclass(frozen=True)
class CoupledOnset:
    """Onset of an edge delamination by the coupled criterion [R15].

    Parameters
    ----------
    interfaces : tuple of int
        The interfaces that delaminate together; k is between plies k and k + 1.
    strength_ratio : float
        Factor on the whole load, thermal part included, that starts the delamination;
        ``inf`` when no load in this direction does.
    length : float
        Length of the delamination that appears [m]; ``nan`` when none does.
    mode_ratio : float
        Shear share of the energy it releases, all interfaces together, from 0 (opening) to 1 (shear) [-].
    overlap : bool
        The faces would pass through each other at that length. Contact is not modelled, so
        the energy and the mode ratio are not to be trusted then.
    lengths : numpy.ndarray
        Shape (p,): the trial lengths [m].
    stress_ratio, energy_ratio : numpy.ndarray
        Shape (p,): the factor at which each condition alone is met over each trial length.
        The onset is the lowest point of the larger of the two.
    """

    interfaces: Tuple[int, ...]
    strength_ratio: float
    length: float
    mode_ratio: float
    overlap: bool
    lengths: np.ndarray
    stress_ratio: np.ndarray
    energy_ratio: np.ndarray


def _lowest(x: np.ndarray, a: np.ndarray, b: np.ndarray) -> Tuple[float, float]:
    """Where max(a, b) is lowest, and its value; both linear between the points."""
    top = np.maximum(a, b)
    i = int(np.argmin(top))
    best = (float(x[i]), float(top[i]))
    for j in map(int, np.flatnonzero((a[:-1] - b[:-1]) * (a[1:] - b[1:]) < 0.0)):
        t = (b[j] - a[j]) / ((b[j] - a[j]) + (a[j + 1] - b[j + 1]))
        value = float(a[j] + t * (a[j + 1] - a[j]))
        if value < best[1]:
            best = (float(x[j] + t * (x[j + 1] - x[j])), value)
    return best


def coupled_delamination_onset(
    laminate: Laminate,
    interfaces: Union[int, Sequence[int]],
    toughness: InterlaminarToughness,
    eps0: ArrayLike,
    kappa: ArrayLike = (0.0, 0.0, 0.0),
    *,
    closure_length: float,
    state: Optional[ThroughThicknessState] = None,
    engine: Optional[HygrothermalEngine] = None,
    criterion: Optional[FailureCriterion] = None,
    edge_angle: float = 0.0,
    average: bool = False,
    elements_per_ply: int = 4,
) -> CoupledOnset:
    """The load at which a delamination starts at a sound free edge, and its first length (R15.5).

    Parameters
    ----------
    laminate : Laminate
        The laminate; its plies need interlaminar strengths.
    interfaces : int or sequence of int
        The interfaces that delaminate, together when there are several: the mirror-image
        pair of a symmetric laminate, for instance.
    toughness : InterlaminarToughness
        Toughness of the interfaces.
    eps0, kappa : array_like
        Shape (3,): strain [-] and curvature [1/m] near the edge, as for :meth:`FreeEdge.solve`.
    closure_length : float
        Length over which the energy is split into modes [m]; see
        :meth:`DelaminatedEdgeField.energy_release_rate`. It affects only the toughness.
    state : ThroughThicknessState, optional
        A temperature or moisture state, uniform in the plane. Default none.
    engine : HygrothermalEngine, optional
        Computes the free strains; a new one by default.
    criterion : FailureCriterion, optional
        The strength condition. Default :class:`DelaminationOnsetCriterion`.
    edge_angle : float, optional
        Direction of the edge from the laminate x axis [deg]. Default 0.
    average : bool, optional
        Compare the strength with the stress averaged over the length instead of the stress
        at every point of it. Default ``False``, Leguillon's form.
    elements_per_ply : int, optional
        Elements through each ply, an even number. Default 4; more for thick
        plies, whose first delamination is a small part of a ply.

    Returns
    -------
    CoupledOnset

    Raises
    ------
    ValueError
        If an input is out of range or a ply has no strength.
    RuntimeError
        If the delamination would be shorter than the smallest element: raise ``elements_per_ply``.

    Examples
    --------
    >>> from laminate_constitutive_model import (
    ...     InterlaminarToughness, Laminate, coupled_delamination_onset, create_default_library)
    >>> card = create_default_library().get("T300/5208")
    >>> toughness = InterlaminarToughness(G_Ic=150.0, G_IIc=500.0, eta=1.5)
    >>> def onset(ply):
    ...     lam = Laminate.from_angles(card, [45, -45, -45, 45], ply)
    ...     return coupled_delamination_onset(lam, 0, toughness, [1e-3, 0.0, 0.0], closure_length=ply / 4)
    >>> bool(onset(0.5e-3).strength_ratio < onset(0.125e-3).strength_ratio)  # thicker plies delaminate earlier
    True
    """
    closure = _distance(closure_length, "closure_length", True)
    intact = FreeEdge(laminate, edge_angle, elements_per_ply=elements_per_ply)
    smallest = float(np.diff(intact._nodes).min() * laminate.thickness)
    span = _LONGEST * intact.decay_length / (_SHORTEST * smallest)
    trials = int(np.ceil(np.log(span) / np.log(_STEP))) + 1
    lengths = np.geomspace(_SHORTEST * smallest, _LONGEST * intact.decay_length, trials)
    first = DelaminatedEdge(laminate, interfaces, edge_angle, length=float(lengths[0]), elements_per_ply=elements_per_ply)
    at = list(first.interfaces)
    field = intact.solve(eps0, kappa, state=state, engine=engine)
    stress = np.array([field._check(field.interface_stress(d, average=average), criterion)[1][at].max() for d in lengths])
    if not average:
        # the strength must be exceeded everywhere on the way to the end of the length
        stress = np.maximum.accumulate(stress)

    modes, overlap = np.zeros((trials, len(at), 3)), np.zeros(trials, dtype=bool)
    for i, a in enumerate(lengths):
        source = first if i == 0 else first._with_length(float(a))
        G = source.solve(eps0, kappa, state=state, engine=engine).energy_release_rate(min(closure, float(a)))
        overlap[i] = G.overlap.any()
        modes[i] = np.stack([G.G_I, G.G_II, G.G_III], axis=1)
    released = _mean_from_zero(lengths, modes.reshape(trials, -1)).reshape(modes.shape)
    # every interface pays the toughness of its own mode ratio
    needed = benzeggagh_kenane(_shear_share(released), toughness).sum(axis=1)
    total, share = released.sum(axis=(1, 2)), _shear_share(released.sum(axis=1))
    energy = np.sqrt(np.divide(needed, total, out=np.full(trials, np.inf), where=total > 0.0))

    stress, energy = (np.where(r < _NEVER, r, np.inf) for r in (stress, energy))
    ok = np.isfinite(stress) & np.isfinite(energy)
    if not ok.any():
        return CoupledOnset(first.interfaces, np.inf, np.nan, np.nan, False, lengths, stress, energy)
    x = np.log(lengths[ok])
    where, value = _lowest(x, np.log(stress[ok]), np.log(energy[ok]))
    if where < np.log(smallest):
        raise RuntimeError("the delamination would be shorter than the smallest element; raise elements_per_ply")
    nearest = int(np.argmin(np.abs(np.log(lengths) - where)))
    return CoupledOnset(first.interfaces, float(np.exp(value)), float(np.exp(where)),
                        float(np.interp(where, np.log(lengths), share)), bool(overlap[nearest]), lengths, stress, energy)


def _shear_share(G: np.ndarray) -> np.ndarray:
    """Shear share of the energies [I, II, III] on the last axis, from 0 to 1; zero where none is released (R15.3)."""
    total = G.sum(axis=-1)
    return np.clip(np.divide(G[..., 1:].sum(axis=-1), total, out=np.zeros_like(total), where=total > 0.0), 0.0, 1.0)


def _mean_from_zero(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Mean of the columns of ``y`` from 0 to each x: a common power law up to the first point, then linear pieces."""
    size = y[:2].sum(axis=1)
    power = np.log(size[1] / size[0]) / np.log(x[1] / x[0]) if (size > 0.0).all() else 0.0
    pieces = 0.5 * (y[1:] + y[:-1]) * np.diff(x)[:, None]
    start = y[:1] * x[0] / (1.0 + max(power, 0.0))
    return np.asarray(np.cumsum(np.concatenate([start, pieces]), axis=0) / x[:, None])
