"""Through-thickness profiles of temperature, moisture and eigenstrain, ply by ply.

A :class:`ThroughThicknessProfile` gives, in each ply, the temperature change, the
moisture change and an eigenstrain as polynomials in the ply-local coordinate
zeta in [-1, 1] (z = z_mid + zeta t / 2). The eigenstrain is any free 6-vector
strain in material axes (cure shrinkage, a residual strain) and adds to the
hygrothermal free strain::

    eps_free(zeta) = alpha dT(zeta) + beta dC(zeta) + eps*(zeta)

Polynomials integrate exactly, so the laminate resultants and the generalised
sections stay exact. A general function of z does not: fit a polynomial per ply.
Because zeta runs across each ply, a profile is unchanged when a ply thickness
changes [R7].
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Any, Optional, Sequence, Tuple, Union

import numpy as np

from .laminate_hygrothermal import HygrothermalState

if TYPE_CHECKING:  # pragma: no cover - typing only
    from .laminate_mechanics import Laminate

Coefficients = Union[float, Sequence[float]]


def _coefficients(value: Any, name: str) -> Tuple[float, ...]:
    arr = np.atleast_1d(np.asarray(value, dtype=float))
    if arr.ndim != 1:
        raise ValueError(f"{name} must be a number or a 1D sequence of coefficients")
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"{name} must be finite")
    return tuple(float(x) for x in arr)


def _eigen_coefficients(value: Any) -> Tuple[Tuple[float, ...], ...]:
    arr = np.asarray(value, dtype=float)
    if arr.size == 0:
        return ()
    arr = np.atleast_2d(arr)
    if arr.ndim != 2 or arr.shape[1] != 6:
        raise ValueError("eigenstrain must be a 6-vector or an array of shape (p + 1, 6)")
    if not np.all(np.isfinite(arr)):
        raise ValueError("eigenstrain must be finite")
    return tuple(tuple(float(x) for x in row) for row in arr)


def _pad_add(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    n = max(len(a), len(b))
    out = np.zeros((n,) + a.shape[1:])
    out[: len(a)] += a
    out[: len(b)] += b
    return out


@dataclass(frozen=True)
class PlyProfile:
    """Temperature, moisture and eigenstrain in one ply, as polynomials in zeta.

    zeta runs from -1 at the bottom of the ply to +1 at its top. Coefficient i
    multiplies zeta**i [R7].

    Parameters
    ----------
    temperature : float or sequence of float, optional
        Coefficients of dT(zeta) [K]. A number is a uniform change. Default none.
    moisture : float or sequence of float, optional
        Coefficients of dC(zeta) (mass fraction) [-]. Default none.
    eigenstrain : array_like, optional
        A 6-vector (uniform) or shape (p + 1, 6): coefficients of the eigenstrain
        in material axes, Voigt order [11, 22, 33, 23, 13, 12], engineering shear
        [-]. Default none.

    Raises
    ------
    ValueError
        If a coefficient is not finite or the eigenstrain has the wrong shape.

    Examples
    --------
    >>> p = PlyProfile(temperature=[-100.0, 0.0, 20.0])   # -100 + 20 zeta^2
    >>> p.degree, p.temperature_at(1.0)
    (2, -80.0)
    """

    temperature: Tuple[float, ...] = ()
    moisture: Tuple[float, ...] = ()
    eigenstrain: Tuple[Tuple[float, ...], ...] = ()

    def __post_init__(self) -> None:
        object.__setattr__(self, "temperature", _coefficients(self.temperature, "temperature"))
        object.__setattr__(self, "moisture", _coefficients(self.moisture, "moisture"))
        object.__setattr__(self, "eigenstrain", _eigen_coefficients(self.eigenstrain))

    @property
    def degree(self) -> int:
        """Highest power of zeta among the three fields (0 for a null profile)."""
        return max(len(self.temperature), len(self.moisture), len(self.eigenstrain), 1) - 1

    @property
    def is_null(self) -> bool:
        """True when every coefficient is zero."""
        return not (any(self.temperature) or any(self.moisture) or any(any(r) for r in self.eigenstrain))

    def polynomials(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """The coefficients as arrays.

        Returns
        -------
        temperature : numpy.ndarray
            Shape (p_T + 1,) [K]; at least one entry.
        moisture : numpy.ndarray
            Shape (p_C + 1,) [-]; at least one entry.
        eigenstrain : numpy.ndarray
            Shape (p_E + 1, 6) [-]; at least one row.
        """
        T = np.array(self.temperature or (0.0,))
        C = np.array(self.moisture or (0.0,))
        E = np.array(self.eigenstrain) if self.eigenstrain else np.zeros((1, 6))
        return T, C, E

    def temperature_at(self, zeta: float) -> float:
        """dT at the ply-local coordinate ``zeta`` [K].

        Parameters
        ----------
        zeta : float
            Position across the ply, -1 at the bottom and +1 at the top.

        Returns
        -------
        float
        """
        return float(np.polynomial.polynomial.polyval(zeta, self.polynomials()[0]))

    def moisture_at(self, zeta: float) -> float:
        """dC at the ply-local coordinate ``zeta`` [-].

        Parameters
        ----------
        zeta : float
            Position across the ply, -1 at the bottom and +1 at the top.

        Returns
        -------
        float
        """
        return float(np.polynomial.polynomial.polyval(zeta, self.polynomials()[1]))

    def eigenstrain_at(self, zeta: float) -> np.ndarray:
        """The eigenstrain at ``zeta``, material axes [-].

        Parameters
        ----------
        zeta : float
            Position across the ply, -1 at the bottom and +1 at the top.

        Returns
        -------
        numpy.ndarray
            Shape (6,), Voigt order [11, 22, 33, 23, 13, 12].
        """
        E = self.polynomials()[2]
        return np.asarray(zeta ** np.arange(len(E)) @ E, dtype=float)

    def __add__(self, other: "PlyProfile") -> "PlyProfile":
        (T1, C1, E1), (T2, C2, E2) = self.polynomials(), other.polynomials()
        return _ply(_pad_add(T1, T2), _pad_add(C1, C2), _pad_add(E1, E2))

    def scaled(self, factor: float) -> "PlyProfile":
        """Every coefficient multiplied by ``factor``.

        Parameters
        ----------
        factor : float
            Scale factor.

        Returns
        -------
        PlyProfile
        """
        T, C, E = self.polynomials()
        return _ply(T * factor, C * factor, E * factor)


def _ply(temperature: Any, moisture: Any, eigenstrain: Any) -> PlyProfile:
    """A PlyProfile from numbers, sequences or arrays."""
    return PlyProfile(
        _coefficients(temperature, "temperature"),
        _coefficients(moisture, "moisture"),
        _eigen_coefficients(eigenstrain),
    )


def _per_ply(value: Any, n: Optional[int], name: str) -> list:
    if value is None:
        return [None] * (n or 0)
    items = list(value)
    if n is not None and len(items) != n:
        raise ValueError(f"{name} has {len(items)} entries for {n} plies")
    return items


@dataclass(frozen=True)
class ThroughThicknessProfile:
    """A non-mechanical state given ply by ply as polynomials in zeta.

    Ply k carries a :class:`PlyProfile`; the free strain there is
    alpha dT(zeta) + beta dC(zeta) + eps*(zeta), with zeta in [-1, 1] across the
    ply. It satisfies :class:`~.laminate_hygrothermal.ThroughThicknessState`, so it
    goes wherever a :class:`HygrothermalState` goes, and its resultants are exact
    [R7]. A profile is used with a laminate of the same number of plies.

    Parameters
    ----------
    plies : sequence of PlyProfile
        One per ply, bottom to top.

    Raises
    ------
    ValueError
        If there are no plies.
    TypeError
        If an entry is not a :class:`PlyProfile`.

    Examples
    --------
    >>> from laminate_constitutive_model import (
    ...     HygrothermalEngine, Laminate, ThroughThicknessProfile, create_default_library)
    >>> card = create_default_library().get("T300/5208")
    >>> lam = Laminate.from_angles(card, [0, 90, 90, 0], ply_thickness=0.25e-3)
    >>> hot_top = ThroughThicknessProfile.per_ply(temperature=[0.0, 0.0, 0.0, 50.0])
    >>> N, M = HygrothermalEngine().resultants(lam, hot_top)
    >>> bool(M[0] != 0.0)
    True
    """

    plies: Tuple[PlyProfile, ...]

    def __post_init__(self) -> None:
        plies = tuple(self.plies)
        if not plies:
            raise ValueError("a profile needs at least one ply")
        if not all(isinstance(p, PlyProfile) for p in plies):
            raise TypeError("ThroughThicknessProfile plies must be PlyProfile instances")
        object.__setattr__(self, "plies", plies)

    # ---------------------------------------------------------------- builders
    @classmethod
    def per_ply(
        cls,
        temperature: Optional[Sequence[Coefficients]] = None,
        moisture: Optional[Sequence[Coefficients]] = None,
        eigenstrain: Optional[Sequence] = None,
        n_plies: Optional[int] = None,
    ) -> "ThroughThicknessProfile":
        """A profile from per-ply lists.

        Each list has one entry per ply, bottom to top: a number (uniform in the
        ply) or a coefficient sequence in powers of zeta; for the eigenstrain, a
        6-vector or an array of shape (p + 1, 6).

        Parameters
        ----------
        temperature : sequence, optional
            dT per ply [K].
        moisture : sequence, optional
            dC per ply [-].
        eigenstrain : sequence, optional
            Eigenstrain per ply, material axes [-].
        n_plies : int, optional
            Number of plies; needed only when every list is omitted.

        Returns
        -------
        ThroughThicknessProfile

        Raises
        ------
        ValueError
            If the lists have different lengths, or no length is known.
        """
        lengths = {len(list(x)) for x in (temperature, moisture, eigenstrain) if x is not None}
        if n_plies is not None:
            lengths.add(int(n_plies))
        if len(lengths) != 1:
            raise ValueError("give per-ply lists of one length, or n_plies")
        n = lengths.pop()
        T = _per_ply(temperature, n, "temperature")
        C = _per_ply(moisture, n, "moisture")
        E = _per_ply(eigenstrain, n, "eigenstrain")
        return cls(
            tuple(
                _ply(
                    () if t is None else t,
                    () if c is None else c,
                    () if e is None else e,
                )
                for t, c, e in zip(T, C, E)
            )
        )

    @classmethod
    def from_state(cls, state: HygrothermalState, laminate: "Laminate") -> "ThroughThicknessProfile":
        """The linear :class:`HygrothermalState` written ply by ply for ``laminate``.

        Parameters
        ----------
        state : HygrothermalState
            The linear state.
        laminate : Laminate
            The laminate that fixes the ply positions.

        Returns
        -------
        ThroughThicknessProfile
            Linear in each ply; same free strain as ``state`` on ``laminate``.
        """
        plies = []
        for k in range(laminate.n_plies):
            T, C, _ = state.ply_polynomials(laminate, k)
            plies.append(_ply(T, C, ()))
        return cls(tuple(plies))

    # ---------------------------------------------------------- the protocol
    @property
    def n_plies(self) -> int:
        """Number of plies."""
        return len(self.plies)

    @property
    def degree(self) -> int:
        """Highest power of zeta in any ply."""
        return max(p.degree for p in self.plies)

    @property
    def is_null(self) -> bool:
        """True when every ply's profile is zero."""
        return all(p.is_null for p in self.plies)

    def _check(self, laminate: "Laminate") -> None:
        if laminate.n_plies != self.n_plies:
            raise ValueError(f"profile has {self.n_plies} plies; laminate has {laminate.n_plies}")

    def ply_polynomials(self, laminate: "Laminate", k: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Coefficients of dT, dC and the eigenstrain in ply ``k``.

        Parameters
        ----------
        laminate : Laminate
            The laminate; it must have as many plies as the profile.
        k : int
            Ply index, 0 at the bottom.

        Returns
        -------
        tuple of numpy.ndarray
            See :meth:`PlyProfile.polynomials`.

        Raises
        ------
        ValueError
            If the ply counts differ.
        """
        self._check(laminate)
        return self.plies[k].polynomials()

    def _locate(self, z: float, laminate: Optional["Laminate"]) -> Tuple[int, float]:
        if laminate is None:
            raise ValueError("a per-ply profile needs the laminate to place z")
        self._check(laminate)
        z_ref = z + getattr(laminate, "offset", 0.0)
        k = laminate.ply_index_at(z_ref)
        z_b, z_t = laminate.ply_bounds()[k]
        return k, (2.0 * z_ref - z_b - z_t) / (z_t - z_b)

    def temperature_at(self, z: float, laminate: Optional["Laminate"] = None) -> float:
        """Temperature change at height ``z`` above the laminate mid-plane.

        Parameters
        ----------
        z : float
            Height above the mid-plane [m]; at an interface, the ply above.
        laminate : Laminate
            Places ``z`` in a ply. Required.

        Returns
        -------
        float
            dT [K].
        """
        k, zeta = self._locate(z, laminate)
        return self.plies[k].temperature_at(zeta)

    def moisture_at(self, z: float, laminate: Optional["Laminate"] = None) -> float:
        """Moisture change at height ``z`` above the laminate mid-plane.

        Parameters
        ----------
        z : float
            Height above the mid-plane [m].
        laminate : Laminate
            Places ``z`` in a ply. Required.

        Returns
        -------
        float
            dC [-].
        """
        k, zeta = self._locate(z, laminate)
        return self.plies[k].moisture_at(zeta)

    def eigenstrain_at(self, z: float, laminate: Optional["Laminate"] = None) -> np.ndarray:
        """Eigenstrain in material axes at height ``z`` above the mid-plane.

        Parameters
        ----------
        z : float
            Height above the mid-plane [m].
        laminate : Laminate
            Places ``z`` in a ply. Required.

        Returns
        -------
        numpy.ndarray
            Shape (6,) [-].
        """
        k, zeta = self._locate(z, laminate)
        return self.plies[k].eigenstrain_at(zeta)

    def __add__(self, other: "ThroughThicknessProfile") -> "ThroughThicknessProfile":
        if not isinstance(other, ThroughThicknessProfile):
            return NotImplemented
        if other.n_plies != self.n_plies:
            raise ValueError("profiles with different ply counts cannot be added")
        return ThroughThicknessProfile(tuple(a + b for a, b in zip(self.plies, other.plies)))

    def scaled(self, factor: float) -> "ThroughThicknessProfile":
        """Every coefficient multiplied by ``factor``.

        Parameters
        ----------
        factor : float
            Scale factor.

        Returns
        -------
        ThroughThicknessProfile
        """
        return ThroughThicknessProfile(tuple(p.scaled(factor) for p in self.plies))
