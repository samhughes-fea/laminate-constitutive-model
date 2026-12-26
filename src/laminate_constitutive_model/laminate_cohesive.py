"""Cohesive law of a ply interface: traction against opening and sliding, with softening.

The interface is elastic until its strength is reached, then softens linearly and
separates once it has taken an energy equal to its mixed-mode toughness [R18]. The law
holds at a point. Damage is passed in and returned, so whoever follows the loading, a
finite-element code for example, keeps the history.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Tuple

import numpy as np
from numpy.typing import ArrayLike

from .laminate_fracture import InterlaminarToughness, benzeggagh_kenane


@dataclass(frozen=True)
class CohesiveResponse:
    """What a :class:`CohesiveLaw` gives at an array of points, of any leading shape.

    Parameters
    ----------
    traction : numpy.ndarray
        Tractions [shear, shear, normal], in the order of the separation [Pa].
    damage : numpy.ndarray
        Stiffness lost, from 0 (intact) to 1 (separated); store it and pass it to the
        next call [-].
    tangent : numpy.ndarray
        Derivative of the traction with the separation, (..., 3, 3) [N/m^3]. It is not
        symmetric while the damage grows under mixed modes.
    mode_ratio : numpy.ndarray
        Shear share of the energy, from 0 (opening) to 1 (sliding); 0 where nothing
        opens or slides [-].
    """

    traction: np.ndarray
    damage: np.ndarray
    tangent: np.ndarray
    mode_ratio: np.ndarray


@dataclass(frozen=True)
class CohesiveLaw:
    """Bilinear cohesive law of the interface between two plies (R18).

    The strengths meet in the quadratic criterion and the pure-mode toughnesses in the
    Benzeggagh-Kenane law. All values are measured or chosen by the caller, so none has a
    default. The shear stiffness follows from the others, see :attr:`shear_stiffness`.

    Parameters
    ----------
    toughness : InterlaminarToughness
        Critical energy release rates and the mixed-mode exponent.
    Zt : float
        Strength of the interface in opening [Pa].
    S : float
        Strength in sliding, the same in every direction of the interface [Pa].
    stiffness : float
        Normal stiffness before damage [N/m^3]. It stands for a layer of no thickness, so
        it is a numerical choice: high enough not to soften the laminate.

    Raises
    ------
    TypeError
        If ``toughness`` is not an :class:`InterlaminarToughness`.
    ValueError
        If a value is not finite and positive, or the stiffness is so low that the elastic
        energy at the strength reaches the toughness at some mode ratio.

    Examples
    --------
    >>> from laminate_constitutive_model import CohesiveLaw, InterlaminarToughness
    >>> law = CohesiveLaw(InterlaminarToughness(200.0, 800.0, 2.0), Zt=40e6, S=80e6, stiffness=1e14)
    >>> peak = law.evaluate([0.0, 0.0, 0.4e-6])
    >>> float(round(peak.traction[2] / 1e6, 6)), float(round(peak.damage, 6))
    (40.0, 0.0)
    >>> opened = law.evaluate([0.0, 0.0, 5.2e-6])
    >>> float(round(opened.traction[2] / 1e6, 6)), float(round(opened.damage, 6))
    (20.0, 0.961538)
    """

    toughness: InterlaminarToughness
    Zt: float
    S: float
    stiffness: float

    def __post_init__(self) -> None:
        if not isinstance(self.toughness, InterlaminarToughness):
            raise TypeError("toughness must be an InterlaminarToughness")
        for name in ("Zt", "S", "stiffness"):
            value = getattr(self, name)
            if not np.isfinite(value) or value <= 0.0:
                raise ValueError(f"{name} must be finite and positive; got {value}")
        fraction = float(np.max(self._onset_fraction(np.linspace(0.0, 1.0, 1001))))
        if fraction >= 1.0:
            raise ValueError("stiffness is too low: the elastic energy at the strength reaches the toughness, so the "
                             f"interface could not soften; it must be above {fraction * self.stiffness:.4g} N/m^3")

    @property
    def shear_stiffness(self) -> float:
        """Stiffness in sliding before damage (R18.4) [N/m^3].

        The value that makes the elastic energy at the strength the same fraction of the
        toughness in opening and in sliding.
        """
        return self.stiffness * self.toughness.G_Ic / self.toughness.G_IIc * (self.S / self.Zt) ** 2

    def separations(self, mode_ratio: ArrayLike) -> Tuple[np.ndarray, np.ndarray]:
        """Total separation at which damage starts and at which it is complete (R18.8).

        Parameters
        ----------
        mode_ratio : array_like
            Shear share of the energy, from 0 to 1 [-].

        Returns
        -------
        onset, failure : numpy.ndarray
            Length of the separation vector, in the shape of ``mode_ratio`` [m].

        Raises
        ------
        ValueError
            If a mode ratio is outside 0 to 1.
        """
        ratio = np.asarray(mode_ratio, dtype=float)
        fraction = self._onset_fraction(ratio)
        energy = fraction * benzeggagh_kenane(ratio, self.toughness)
        onset = np.sqrt(2.0 * energy * ((1.0 - ratio) / self.stiffness + ratio / self.shear_stiffness))
        return onset, onset / fraction

    def evaluate(self, separation: ArrayLike, damage: ArrayLike = 0.0) -> CohesiveResponse:
        """Tractions, damage and tangent at given separations.

        Parameters
        ----------
        separation : array_like
            Relative displacement of the upper face from the lower one, (..., 3): two
            sliding components, then the opening, positive apart [m].
        damage : array_like, optional
            Damage reached before, broadcast against the points; 0 for a sound interface [-].

        Returns
        -------
        CohesiveResponse
            The response, with the damage to store.

        Raises
        ------
        ValueError
            If the last axis of ``separation`` is not 3 long, a value is not finite, or a
            damage is outside 0 to 1.
        """
        delta = np.asarray(separation, dtype=float)
        if delta.ndim == 0 or delta.shape[-1] != 3:
            raise ValueError("separation needs 3 components on its last axis: shear, shear, opening")
        before = np.asarray(damage, dtype=float)
        if not np.all((before >= 0.0) & (before <= 1.0)):
            raise ValueError("damage must be between 0 and 1")
        if not np.all(np.isfinite(delta)):
            raise ValueError("separation must be finite")
        shape = np.broadcast_shapes(delta.shape[:-1], before.shape)
        delta = np.broadcast_to(delta, shape + (3,))
        before = np.broadcast_to(before, shape)

        K = np.array([self.shear_stiffness, self.shear_stiffness, self.stiffness])
        strength = np.array([self.S, self.S, self.Zt])
        pulled = delta.copy()
        pulled[..., 2] = np.maximum(delta[..., 2], 0.0)

        # Scaled by the onset separations, so that nothing underflows near zero.
        scaled = K / strength * pulled
        index = np.sqrt(np.sum(scaled**2, axis=-1))                     # (R18.5)
        moving = index > 0.0
        unit = scaled / np.where(moving, index, 1.0)[..., None]
        energy = strength**2 / (2.0 * K) * unit**2                      # at onset, by component
        onset = np.sum(energy, axis=-1)
        ratio = np.where(moving, np.minimum(np.sum(energy[..., :2], axis=-1) / np.where(moving, onset, 1.0), 1.0), 0.0)
        fraction = self._onset_fraction(ratio)

        trial = np.where(index > 1.0, (1.0 - 1.0 / np.maximum(index, 1.0)) / (1.0 - fraction), 0.0)   # (R18.7)
        after = np.maximum(before, np.minimum(trial, 1.0))
        kept = np.broadcast_to((1.0 - after)[..., None], delta.shape).copy()
        kept[..., 2] = np.where(delta[..., 2] < 0.0, 1.0, kept[..., 2])  # faces in contact
        traction = kept * K * delta

        tangent = (kept * K)[..., None] * np.eye(3)
        growing = (trial > before) & (trial < 1.0)
        if np.any(growing):
            gradient = self._damage_gradient(index, unit, energy, onset, ratio, fraction, K / strength)
            tangent = tangent - np.where(growing[..., None, None],
                                         (K * pulled)[..., :, None] * gradient[..., None, :], 0.0)
        return CohesiveResponse(traction, after, tangent, ratio)

    def _onset_fraction(self, ratio: np.ndarray) -> np.ndarray:
        """Elastic energy at the strength as a fraction of the toughness (R18.6)."""
        G = self.toughness
        opening = self.Zt**2 / (2.0 * self.stiffness * G.G_Ic)
        return opening / (((1.0 - ratio) / G.G_Ic + ratio / G.G_IIc) * benzeggagh_kenane(ratio, G))

    def _damage_gradient(self, index: np.ndarray, unit: np.ndarray, energy: np.ndarray, onset: np.ndarray,
                         ratio: np.ndarray, fraction: np.ndarray, scale: np.ndarray) -> np.ndarray:
        """Derivative of the growing damage with the separation (R18.10)."""
        G = self.toughness
        safe, total = np.where(index > 0.0, index, 1.0), np.where(onset > 0.0, onset, 1.0)
        d_index = scale * unit
        slope = np.where(ratio > 0.0, np.where(ratio > 0.0, ratio, 1.0) ** (G.eta - 1.0), 0.0)
        d_toughness = (G.G_IIc - G.G_Ic) * G.eta * slope / benzeggagh_kenane(ratio, G)
        mix = (1.0 - ratio) / G.G_Ic + ratio / G.G_IIc
        d_log_fraction = -(1.0 / G.G_IIc - 1.0 / G.G_Ic) / mix - d_toughness
        # energy_i / unit_i = strength_i^2 / (2 K_i) unit_i, and unit_i / delta_i = scale_i / index
        half = np.divide(energy, unit, out=np.zeros_like(energy), where=unit != 0.0)
        share = np.stack([1.0 - ratio, 1.0 - ratio, -ratio], axis=-1)
        d_ratio = 2.0 * share * half * scale / (total * safe)[..., None]
        rest = 1.0 - fraction
        return (d_index / (safe**2 * rest)[..., None]
                + ((1.0 - 1.0 / safe) / rest**2 * fraction * d_log_fraction)[..., None] * d_ratio)
