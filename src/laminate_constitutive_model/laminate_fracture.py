"""Interlaminar toughness under mixed-mode loading.

A delamination grows when its energy release rate reaches the toughness of the interface.
The toughness is higher in shear than in opening; Benzeggagh and Kenane's law gives it for
any mixture from the two pure-mode values and one fitted exponent [R14].
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike


@dataclass(frozen=True)
class InterlaminarToughness:
    """The toughness of a ply interface; measured values, so none has a default.

    Parameters
    ----------
    G_Ic : float
        Critical energy release rate in opening [J/m^2]. The value at onset, before
        fibres bridge the crack, is the safe one for an edge delamination [R14].
    G_IIc : float
        Critical energy release rate in shear [J/m^2]; also used for tearing (mode III).
    eta : float
        Exponent of the Benzeggagh-Kenane law [-], fitted to mixed-mode tests.

    Raises
    ------
    ValueError
        If a value is not finite and positive.
    """

    G_Ic: float
    G_IIc: float
    eta: float

    def __post_init__(self) -> None:
        for name in ("G_Ic", "G_IIc", "eta"):
            value = getattr(self, name)
            if not np.isfinite(value) or value <= 0.0:
                raise ValueError(f"{name} must be finite and positive; got {value}")


def benzeggagh_kenane(mode_ratio: ArrayLike, toughness: InterlaminarToughness) -> np.ndarray:
    """Critical energy release rate of a mixed-mode delamination (R14.9).

    ``G_c = G_Ic + (G_IIc - G_Ic) * mode_ratio**eta``.

    Parameters
    ----------
    mode_ratio : array_like
        Shear share of the energy release rate, (G_II + G_III) / (G_I + G_II + G_III),
        from 0 (opening) to 1 (shear) [-].
    toughness : InterlaminarToughness
        The pure-mode values and the exponent.

    Returns
    -------
    numpy.ndarray
        G_c, in the shape of ``mode_ratio`` [J/m^2].

    Raises
    ------
    ValueError
        If a mode ratio is outside 0 to 1.

    Examples
    --------
    >>> from laminate_constitutive_model import InterlaminarToughness, benzeggagh_kenane
    >>> tough = InterlaminarToughness(G_Ic=200.0, G_IIc=1000.0, eta=2.0)
    >>> benzeggagh_kenane([0.0, 0.5, 1.0], tough).tolist()
    [200.0, 400.0, 1000.0]
    """
    ratio = np.asarray(mode_ratio, dtype=float)
    if not np.all((ratio >= 0.0) & (ratio <= 1.0)):
        raise ValueError("mode_ratio must be between 0 and 1")
    return np.asarray(toughness.G_Ic + (toughness.G_IIc - toughness.G_Ic) * ratio**toughness.eta)
