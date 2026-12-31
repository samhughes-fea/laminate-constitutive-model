"""Material damping of a ply: loss factors and the loss stiffness they give (R1 Section 3.10).

A ply under steady harmonic strain has the complex stiffness ``C* = C' + i C''`` (the
correspondence principle of linear viscoelasticity). ``C''``, the *loss stiffness*, sets
the energy dissipated per cycle, ``pi eps^T C'' eps`` for a strain amplitude ``eps``. A
loss factor ``eta`` is the ratio of that energy to ``2 pi`` times the peak stored energy;
for one loss factor on every modulus, ``C* = (1 + i eta) C`` exactly.

:class:`DampingProperties` holds one loss factor per Voigt component in the material axes
and builds ``C*`` from any elastic law by scaling its compliance symmetrically (R1.26),
so the moduli on the diagonal of the compliance take their own loss factor and the
coupling terms the geometric mean of theirs. Downstream codes take ``C''``, rotate it
like ``C`` and weight their strain energy with it (a section or element damping matrix).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
from numpy.typing import ArrayLike

from .laminate_materials_3d import ElasticMaterial3D

__all__ = ["DampingProperties"]

_NAMES = ("eta11", "eta22", "eta33", "eta23", "eta13", "eta12")
_IN_PLANE = [0, 1, 5]
_TRANSVERSE_SHEAR = [3, 4]


def _dissipative(stiffness: np.ndarray) -> np.ndarray:
    """The symmetric imaginary part of a complex stiffness, refused when it is indefinite."""
    loss = 0.5 * (stiffness.imag + stiffness.imag.T)
    if np.min(np.linalg.eigvalsh(loss)) < -1e-12 * float(np.max(np.abs(stiffness))):
        raise ValueError("DampingProperties: the loss stiffness is indefinite for this elastic law "
                         "(the loss factors are not dissipative together)")
    return loss


@dataclass(frozen=True)
class DampingProperties:
    """Loss factors of a ply in its material axes, one per Voigt component.

    ``eta11``, ``eta22`` and ``eta33`` are the loss factors of the Young's moduli ``E1``,
    ``E2`` and ``E3``, and ``eta23``, ``eta13`` and ``eta12`` those of the shear moduli,
    in the Voigt order [11, 22, 33, 23, 13, 12] of the elastic law [R1]. A loss factor is
    the energy dissipated per cycle over ``2 pi`` times the peak stored energy, for a
    stress in that component alone (hysteretic, frequency-independent damping). A
    stiffness-proportional viscous coefficient ``beta`` [s] at circular frequency
    ``omega`` is ``eta / omega``.

    Parameters
    ----------
    eta11, eta22, eta33, eta23, eta13, eta12 : float, optional
        Loss factors [-], non-negative and finite. Default 0.

    Raises
    ------
    ValueError
        If a loss factor is negative or not finite.

    Examples
    --------
    >>> import numpy as np
    >>> from laminate_constitutive_model import DampingProperties, ElasticProperties3D
    >>> e = ElasticProperties3D.isotropic(70e9, 0.3)
    >>> d = DampingProperties.uniform(0.01)
    >>> bool(np.allclose(d.loss_stiffness(e), 0.01 * e.stiffness_matrix(), rtol=1e-12))
    True
    """

    eta11: float = 0.0
    eta22: float = 0.0
    eta33: float = 0.0
    eta23: float = 0.0
    eta13: float = 0.0
    eta12: float = 0.0

    def __post_init__(self) -> None:
        for name in _NAMES:
            value = float(getattr(self, name))
            if not np.isfinite(value) or value < 0.0:
                raise ValueError(f"DampingProperties.{name} must be finite and non-negative, got {value!r}")
            object.__setattr__(self, name, value)

    # ------------------------------------------------------------------ factories
    @classmethod
    def uniform(cls, eta: float) -> "DampingProperties":
        """The same loss factor on every modulus, so that ``C'' = eta C`` exactly.

        Parameters
        ----------
        eta : float
            Loss factor [-].

        Returns
        -------
        DampingProperties
        """
        return cls(*(float(eta),) * 6)

    @classmethod
    def transversely_isotropic(cls, eta_fibre: float, eta_transverse: float, eta_shear: float,
                               eta_transverse_shear: Optional[float] = None) -> "DampingProperties":
        """Loss factors of a unidirectional ply, with the same values in the 2 and 3 directions.

        For an elastic law that is isotropic in the 2-3 plane, the loss stiffness is
        isotropic there too only with the default ``eta_transverse_shear``: (R1.26) gives
        the 2-3 Poisson term the loss factor of ``E2``, so ``G23`` must have it as well.

        Parameters
        ----------
        eta_fibre : float
            Loss factor of ``E1`` [-].
        eta_transverse : float
            Loss factor of ``E2 = E3`` [-].
        eta_shear : float
            Loss factor of ``G12 = G13`` [-].
        eta_transverse_shear : float, optional
            Loss factor of ``G23`` [-]. Default ``eta_transverse``.

        Returns
        -------
        DampingProperties
        """
        eta23 = eta_transverse if eta_transverse_shear is None else eta_transverse_shear
        return cls(eta_fibre, eta_transverse, eta_transverse, eta23, eta_shear, eta_shear)

    @classmethod
    def from_vector(cls, eta: ArrayLike) -> "DampingProperties":
        """Loss factors from a 6-vector in the Voigt order [11, 22, 33, 23, 13, 12].

        Parameters
        ----------
        eta : array_like, shape (6,)
            Loss factors [-].

        Returns
        -------
        DampingProperties

        Raises
        ------
        ValueError
            If ``eta`` does not have six components.
        """
        v = np.asarray(eta, dtype=np.float64).ravel()
        if v.size != 6:
            raise ValueError(f"DampingProperties.from_vector needs six loss factors, got {v.size}")
        return cls(*(float(x) for x in v))

    # ------------------------------------------------------------------ results
    def loss_vector(self) -> np.ndarray:
        """The loss factors as a 6-vector, Voigt order [11, 22, 33, 23, 13, 12] [-]."""
        return np.array([getattr(self, name) for name in _NAMES])

    @property
    def is_uniform(self) -> bool:
        """True when every loss factor is the same, so ``C'' = eta C``."""
        v = self.loss_vector()
        return bool(np.all(v == v[0]))

    def _scale(self) -> np.ndarray:
        return 1.0 / np.sqrt(1.0 + 1j * self.loss_vector())

    def complex_compliance(self, elastic: ElasticMaterial3D) -> np.ndarray:
        """Complex compliance ``S*`` (6, 6) in material axes (R1.26) [1/Pa].

        ``S*_ij = S_ij / sqrt((1 + i eta_i)(1 + i eta_j))``, so a diagonal term, the inverse of
        a modulus, carries that modulus' loss factor, and ``S*`` stays symmetric.

        Parameters
        ----------
        elastic : ElasticMaterial3D
            The ply's elastic law, giving the storage compliance ``S``.

        Returns
        -------
        numpy.ndarray
            Complex, symmetric, shape (6, 6).
        """
        s = self._scale()
        S = np.asarray(elastic.compliance_matrix(), dtype=np.float64)
        return s[:, None] * S * s[None, :]

    def complex_stiffness(self, elastic: ElasticMaterial3D) -> np.ndarray:
        """Complex stiffness ``C* = (S*)^-1`` (6, 6) in material axes (R1.27) [Pa].

        ``Re C*`` is the storage stiffness: it equals ``C`` for a uniform loss factor and
        differs from it at second order in the loss factors otherwise.

        Parameters
        ----------
        elastic : ElasticMaterial3D
            The ply's elastic law.

        Returns
        -------
        numpy.ndarray
            Complex, symmetric, shape (6, 6).
        """
        if self.is_uniform:
            return (1.0 + 1j * self.eta11) * np.asarray(elastic.stiffness_matrix(), dtype=np.float64)
        C = np.linalg.inv(self.complex_compliance(elastic))
        return 0.5 * (C + C.T)

    def loss_stiffness(self, elastic: ElasticMaterial3D) -> np.ndarray:
        """Loss stiffness ``C'' = Im C*`` (6, 6) in material axes (R1.27) [Pa].

        Symmetric and positive semi-definite. It rotates exactly as ``C`` does
        (``rotate_stiffness_3d``, ``rotate_stiffness_to_axes``).

        Parameters
        ----------
        elastic : ElasticMaterial3D
            The ply's elastic law.

        Returns
        -------
        numpy.ndarray
            Real, shape (6, 6).

        Raises
        ------
        ValueError
            If the loss factors make ``C''`` indefinite (a material that would release
            energy in some strain state; possible only for widely different loss factors
            on strongly coupled terms).
        """
        L = np.ascontiguousarray(self.complex_stiffness(elastic).imag)
        L = 0.5 * (L + L.T)
        scale = float(np.max(np.abs(np.asarray(elastic.stiffness_matrix()))))
        if np.min(np.linalg.eigvalsh(L)) < -1e-12 * scale:
            raise ValueError("DampingProperties: the loss stiffness is indefinite for this elastic law "
                             "(the loss factors are not dissipative together)")
        return L

    def loss_reduced_stiffness(self, elastic: ElasticMaterial3D) -> np.ndarray:
        """Plane-stress loss stiffness ``Q'' = Im Q*`` (3, 3), order [11, 22, 12] (R1.28) [Pa].

        ``Q*`` is the inverse of the [11, 22, 12] block of ``S*``, as (R1.23) is for ``Q``.

        Parameters
        ----------
        elastic : ElasticMaterial3D
            The ply's elastic law.

        Returns
        -------
        numpy.ndarray
            Real, shape (3, 3).

        Raises
        ------
        ValueError
            If the loss factors make ``Q''`` indefinite, as for :meth:`loss_stiffness`.
        """
        S = self.complex_compliance(elastic)
        return _dissipative(np.linalg.inv(S[np.ix_(_IN_PLANE, _IN_PLANE)]))

    def loss_transverse_shear_stiffness(self, elastic: ElasticMaterial3D) -> np.ndarray:
        """Transverse shear loss stiffness ``Q_s'' = Im Q_s*`` (2, 2), order [23, 13] (R1.28) [Pa].

        Parameters
        ----------
        elastic : ElasticMaterial3D
            The ply's elastic law.

        Returns
        -------
        numpy.ndarray
            Real, shape (2, 2).

        Raises
        ------
        ValueError
            If the loss factors make ``Q_s''`` indefinite, as for :meth:`loss_stiffness`.
        """
        S = self.complex_compliance(elastic)
        return _dissipative(np.linalg.inv(S[np.ix_(_TRANSVERSE_SHEAR, _TRANSVERSE_SHEAR)]))
