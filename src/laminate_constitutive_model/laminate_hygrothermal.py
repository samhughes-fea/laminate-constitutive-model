"""Hygrothermal (thermal + moisture) expansion properties and load resultants.

The free expansion strain of a ply in material axes is

    eps_ht = alpha * dT(z) + beta * dC(z)

where alpha / beta are the coefficients of thermal / moisture expansion and dT(z),
dC(z) are the temperature and moisture changes. :class:`HygrothermalState` lets them
vary linearly through the laminate thickness;
:class:`~.laminate_hygrothermal_profile.ThroughThicknessProfile` takes a polynomial in
each ply and an eigenstrain as well. Either satisfies :class:`ThroughThicknessState`.
The engine rotates these strains into global axes and integrates the laminate
force / moment resultants {N_ht}, {M_ht} exactly.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Any, Optional, Protocol, Tuple, runtime_checkable

import numpy as np
from numpy.typing import ArrayLike

from .laminate_materials_3d import strain_rotation_3d

if TYPE_CHECKING:  # pragma: no cover - typing only
    from .laminate_mechanics import Laminate, Ply


@dataclass(frozen=True)
class HygrothermalProperties:
    """Coefficients of thermal and moisture expansion of a ply in material axes.

    The free expansion strain in material axes is
    eps_ht = alpha dT + beta dC, with dT the temperature change and dC the change
    in moisture content [R7]. Each of alpha and beta is a full 6-component vector
    in Voigt order [11, 22, 33, 23, 13, 12] with engineering shear terms, so a
    monoclinic or general material can be described. The shear terms default to
    zero, the orthotropic case; :meth:`from_vectors` builds the properties from
    two 6-vectors.

    Parameters
    ----------
    alpha1, alpha2 : float
        Thermal expansion along the fibre and in-plane transverse [1/K].
    alpha3 : float, optional
        Through-thickness thermal expansion [1/K]. Default ``alpha2``.
    beta1, beta2 : float, optional
        Moisture expansion along the fibre and in-plane transverse, per unit
        moisture content (mass fraction) [-]. Default 0.
    beta3 : float, optional
        Through-thickness moisture expansion [-]. Default ``beta2``.
    reference_temperature : float, optional
        Stress-free temperature [K or degC], recorded for input decks written to
        other solvers. The analyses here work with temperature changes only.
        Default 0.
    alpha23, alpha13, alpha12 : float, optional
        Thermal expansion shear terms, engineering shear strain per kelvin
        [1/K]. Default 0. A :class:`Ply` takes ``alpha12`` but refuses non-zero
        ``alpha23`` or ``alpha13`` (see :attr:`is_monoclinic_about_z`).
    beta23, beta13, beta12 : float, optional
        Moisture expansion shear terms, engineering shear strain per unit
        moisture content [-]. Default 0; the same restriction applies.

    Raises
    ------
    ValueError
        If a coefficient is not finite.

    Examples
    --------
    >>> from laminate_constitutive_model import HygrothermalProperties
    >>> p = HygrothermalProperties.from_vectors([1e-6, 3e-5, 3e-5, 0, 0, 4e-6])
    >>> p.alpha12, p.is_monoclinic_about_z
    (4e-06, True)
    """

    alpha1: float
    alpha2: float
    alpha3: Optional[float] = None
    beta1: float = 0.0
    beta2: float = 0.0
    beta3: Optional[float] = None
    reference_temperature: float = 0.0
    alpha23: float = 0.0
    alpha13: float = 0.0
    alpha12: float = 0.0
    beta23: float = 0.0
    beta13: float = 0.0
    beta12: float = 0.0

    def __post_init__(self) -> None:
        if self.alpha3 is None:
            object.__setattr__(self, "alpha3", float(self.alpha2))
        if self.beta3 is None:
            object.__setattr__(self, "beta3", float(self.beta2))
        for name in _ALPHA_NAMES + _BETA_NAMES:
            if not np.isfinite(getattr(self, name)):
                raise ValueError(f"{name} must be finite")

    @classmethod
    def from_vectors(
        cls, alpha: ArrayLike, beta: Optional[ArrayLike] = None, reference_temperature: float = 0.0
    ) -> "HygrothermalProperties":
        """Expansion properties from full 6-component vectors in material axes.

        Parameters
        ----------
        alpha : array_like
            Thermal expansion [a11, a22, a33, a23, a13, a12], engineering shear
            [1/K].
        beta : array_like, optional
            Moisture expansion, same order [-]. Default zero.
        reference_temperature : float, optional
            Stress-free temperature. Default 0.

        Returns
        -------
        HygrothermalProperties

        Raises
        ------
        ValueError
            If a vector does not have six components, or a component is not finite.
        """
        a = _six_vector("alpha", alpha)
        b = np.zeros(6) if beta is None else _six_vector("beta", beta)
        data = {name: float(v) for name, v in zip(_ALPHA_NAMES, a)}
        data.update({name: float(v) for name, v in zip(_BETA_NAMES, b)})
        return cls(reference_temperature=reference_temperature, **data)

    @property
    def is_monoclinic_about_z(self) -> bool:
        """True when the transverse shear terms (23 and 13) of alpha and beta are zero.

        A material symmetric about its 1-2 plane has these terms zero, and a
        rotation about the ply normal keeps them zero, so the free transverse
        shear strain of a :class:`Ply` is zero [R7].
        """
        return self.alpha23 == 0.0 and self.alpha13 == 0.0 and self.beta23 == 0.0 and self.beta13 == 0.0

    def alpha_vector(self) -> np.ndarray:
        """Thermal expansion as a 3D strain vector.

        Returns
        -------
        numpy.ndarray
            [alpha1, alpha2, alpha3, alpha23, alpha13, alpha12] in Voigt order
            [11, 22, 33, 23, 13, 12], engineering shear [1/K].
        """
        return np.array([self.alpha1, self.alpha2, self.alpha3, self.alpha23, self.alpha13, self.alpha12])

    def beta_vector(self) -> np.ndarray:
        """Moisture expansion as a 3D strain vector.

        Returns
        -------
        numpy.ndarray
            [beta1, beta2, beta3, beta23, beta13, beta12] in Voigt order
            [11, 22, 33, 23, 13, 12], engineering shear [-].
        """
        return np.array([self.beta1, self.beta2, self.beta3, self.beta23, self.beta13, self.beta12])


_ALPHA_NAMES = ("alpha1", "alpha2", "alpha3", "alpha23", "alpha13", "alpha12")
_BETA_NAMES = ("beta1", "beta2", "beta3", "beta23", "beta13", "beta12")


def _six_vector(name: str, value: ArrayLike) -> np.ndarray:
    v = np.asarray(value, dtype=float)
    if v.shape != (6,):
        raise ValueError(f"{name} must have six components [11, 22, 33, 23, 13, 12], got shape {v.shape}")
    return v


ZERO_EXPANSION = HygrothermalProperties(alpha1=0.0, alpha2=0.0, alpha3=0.0)


@runtime_checkable
class ThroughThicknessState(Protocol):
    """What the analyses need of a non-mechanical state through the thickness.

    :class:`HygrothermalState` (linear through the laminate) and
    :class:`~.laminate_hygrothermal_profile.ThroughThicknessProfile` (a polynomial in
    each ply, with an eigenstrain) both satisfy it, so either goes wherever a state
    goes: :func:`solve_strains`, :func:`ply_stress_strain`, :func:`first_ply_failure`
    and the generalised sections [R7].

    Within ply k the state is described by polynomials in the ply-local coordinate
    zeta in [-1, 1], z = z_mid,k + zeta t_k / 2 (:meth:`ply_polynomials`).
    """

    @property
    def is_null(self) -> bool:
        """True when the state causes no free strain anywhere."""

    def __add__(self, other: Any) -> Any:
        """The sum of two states of the same kind."""

    def scaled(self, factor: float) -> Any:
        """The state multiplied by ``factor``."""

    def temperature_at(self, z: float, laminate: Optional["Laminate"] = None) -> float:
        """Temperature change at height ``z`` above the laminate mid-plane [K]."""

    def ply_polynomials(self, laminate: "Laminate", k: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Coefficients of dT, dC and the eigenstrain in powers of zeta in ply ``k``.

        Returns arrays of shape (p+1,), (p+1,) and (p+1, 6): entry i multiplies
        zeta**i. The eigenstrain is in material axes, Voigt order
        [11, 22, 33, 23, 13, 12], engineering shear.
        """


@dataclass(frozen=True)
class HygrothermalState:
    """A change of temperature and moisture from the stress-free state.

    At height z above the laminate mid-plane the changes are
    dT(z) = delta_temperature + temperature_gradient z and
    dC(z) = delta_moisture + moisture_gradient z [R7]. States add (``a + b``) and
    scale (:meth:`scaled`).

    Parameters
    ----------
    delta_temperature : float, optional
        Temperature change at the mid-plane [K]. Default 0.
    delta_moisture : float, optional
        Moisture content change at the mid-plane (mass fraction) [-]. Default 0.
    temperature_gradient : float, optional
        Through-thickness temperature gradient [K/m]. Default 0.
    moisture_gradient : float, optional
        Through-thickness moisture gradient [1/m]. Default 0.
    """

    delta_temperature: float = 0.0
    delta_moisture: float = 0.0
    temperature_gradient: float = 0.0
    moisture_gradient: float = 0.0

    @property
    def is_null(self) -> bool:
        """True when every field is zero."""
        return (
            self.delta_temperature == 0.0
            and self.delta_moisture == 0.0
            and self.temperature_gradient == 0.0
            and self.moisture_gradient == 0.0
        )

    @property
    def is_uniform(self) -> bool:
        """True when both gradients are zero."""
        return self.temperature_gradient == 0.0 and self.moisture_gradient == 0.0

    def temperature_at(self, z: float, laminate: Optional["Laminate"] = None) -> float:
        """Temperature change at height ``z`` above the mid-plane.

        Parameters
        ----------
        z : float
            Height above the laminate mid-plane [m].
        laminate : Laminate, optional
            Not needed: the field is the same for every laminate. Accepted so that
            the call matches :class:`ThroughThicknessState`.

        Returns
        -------
        float
            dT(z) [K].
        """
        return self.delta_temperature + self.temperature_gradient * z

    def moisture_at(self, z: float, laminate: Optional["Laminate"] = None) -> float:
        """Moisture content change at height ``z`` above the mid-plane.

        Parameters
        ----------
        z : float
            Height above the laminate mid-plane [m].
        laminate : Laminate, optional
            Not needed; accepted to match :meth:`temperature_at`.

        Returns
        -------
        float
            dC(z) [-].
        """
        return self.delta_moisture + self.moisture_gradient * z

    def ply_polynomials(self, laminate: "Laminate", k: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """The state in ply ``k`` as polynomials in the ply-local zeta in [-1, 1].

        With z_m and t the mid-height and thickness of the ply and e the laminate
        offset, dT = (dT_0 + T' (z_m - e)) + T' (t / 2) zeta, and the same for dC.
        The state has no eigenstrain [R7].

        Parameters
        ----------
        laminate : Laminate
            The laminate.
        k : int
            Ply index, 0 at the bottom.

        Returns
        -------
        temperature : numpy.ndarray
            Shape (2,): coefficients of 1 and zeta [K].
        moisture : numpy.ndarray
            Shape (2,) [-].
        eigenstrain : numpy.ndarray
            Shape (1, 6), zero.
        """
        z_b, z_t = laminate.ply_bounds()[k]
        zm = 0.5 * (z_b + z_t) - getattr(laminate, "offset", 0.0)
        half = 0.5 * (z_t - z_b)
        T = np.array([self.temperature_at(zm), self.temperature_gradient * half])
        C = np.array([self.moisture_at(zm), self.moisture_gradient * half])
        return T, C, np.zeros((1, 6))

    def __add__(self, other: "HygrothermalState") -> "HygrothermalState":
        return HygrothermalState(
            self.delta_temperature + other.delta_temperature,
            self.delta_moisture + other.delta_moisture,
            self.temperature_gradient + other.temperature_gradient,
            self.moisture_gradient + other.moisture_gradient,
        )

    def scaled(self, factor: float) -> "HygrothermalState":
        """Every field multiplied by ``factor``.

        Parameters
        ----------
        factor : float
            Scale factor.

        Returns
        -------
        HygrothermalState
        """
        return HygrothermalState(
            self.delta_temperature * factor,
            self.delta_moisture * factor,
            self.temperature_gradient * factor,
            self.moisture_gradient * factor,
        )


NULL_STATE = HygrothermalState()
"""The state with no temperature change and no moisture: no free strain."""

# Index map from 3D Voigt [11,22,33,23,13,12] to plane [11,22,12].
_PLANE_INDICES = (0, 1, 5)


def _zeta_moments(n: int) -> np.ndarray:
    """int_{-1}^{1} zeta^i dzeta for i = 0 .. n-1."""
    i = np.arange(n)
    return np.where(i % 2 == 0, 2.0 / (i + 1.0), 0.0)


class HygrothermalEngine:
    """Free expansion strains of plies and the equivalent laminate resultants.

    The engine is stateless; one instance serves any number of laminates [R7].

    Examples
    --------
    >>> from laminate_constitutive_model import (
    ...     HygrothermalEngine, HygrothermalState, Laminate, create_default_library)
    >>> card = create_default_library().get("T300/5208")
    >>> lam = Laminate.from_angles(card, [0, 90, 90, 0], ply_thickness=0.25e-3)
    >>> N, M = HygrothermalEngine().resultants(lam, HygrothermalState(delta_temperature=-150.0))
    >>> bool(N[0] < 0 and abs(M).max() < 1e-9)
    True
    """

    @staticmethod
    def properties_of(ply: "Ply") -> HygrothermalProperties:
        """The ply's expansion coefficients, or zero expansion when its material has none.

        Parameters
        ----------
        ply : Ply
            The ply.

        Returns
        -------
        HygrothermalProperties
        """
        props = ply.material.hygrothermal
        return props if props is not None else ZERO_EXPANSION

    # ---------------------------------------------------------- free strains
    @staticmethod
    def material_free_strain(
        props: HygrothermalProperties, delta_temperature: float, delta_moisture: float
    ) -> np.ndarray:
        """3D free expansion strain in material axes.

        Parameters
        ----------
        props : HygrothermalProperties
            Expansion coefficients.
        delta_temperature : float
            Temperature change [K].
        delta_moisture : float
            Moisture content change [-].

        Returns
        -------
        numpy.ndarray
            Strain in Voigt order [11, 22, 33, 23, 13, 12], engineering shear [-].
        """
        return props.alpha_vector() * delta_temperature + props.beta_vector() * delta_moisture

    def global_free_strain_3d(
        self, ply: "Ply", state: HygrothermalState, z: float, mid_plane: float = 0.0
    ) -> np.ndarray:
        """3D free expansion strain of a ply at height ``z``, in global axes.

        eps_global = T_eps^-1 eps_material [R7].

        Parameters
        ----------
        ply : Ply
            The ply that contains ``z``.
        state : HygrothermalState
            The environmental change.
        z : float
            Height above the reference surface [m].
        mid_plane : float, optional
            Height of the laminate mid-plane on the same axis (``Laminate.offset``);
            the state's gradients act about it. Default 0.

        Returns
        -------
        numpy.ndarray
            Strain in Voigt order [xx, yy, zz, yz, xz, xy] [-].
        """
        props = self.properties_of(ply)
        zeta = z - mid_plane
        eps_material = self.material_free_strain(props, state.temperature_at(zeta), state.moisture_at(zeta))
        return np.linalg.solve(strain_rotation_3d(ply.angle), eps_material)

    def global_free_strain(self, ply: "Ply", state: HygrothermalState, z: float, mid_plane: float = 0.0) -> np.ndarray:
        """In-plane free expansion strain of a ply at height ``z``, in global axes.

        Parameters
        ----------
        ply : Ply
            The ply that contains ``z``.
        state : HygrothermalState
            The environmental change.
        z : float
            Height above the reference surface [m].
        mid_plane : float, optional
            Height of the laminate mid-plane (``Laminate.offset``). Default 0.

        Returns
        -------
        numpy.ndarray
            [eps_x, eps_y, gamma_xy] [-].
        """
        return self.global_free_strain_3d(ply, state, z, mid_plane)[list(_PLANE_INDICES)]

    def global_expansion_coefficients(self, ply: "Ply") -> Tuple[np.ndarray, np.ndarray]:
        """In-plane expansion coefficients of a ply in global axes.

        Parameters
        ----------
        ply : Ply
            The ply.

        Returns
        -------
        alpha : numpy.ndarray
            [alpha_x, alpha_y, alpha_xy] [1/K].
        beta : numpy.ndarray
            [beta_x, beta_y, beta_xy] [-].
        """
        props = self.properties_of(ply)
        T_inv = np.linalg.inv(strain_rotation_3d(ply.angle))
        alpha = (T_inv @ props.alpha_vector())[list(_PLANE_INDICES)]
        beta = (T_inv @ props.beta_vector())[list(_PLANE_INDICES)]
        return alpha, beta

    # ------------------------------------------------------------ resultants
    def free_strain_polynomial(self, laminate: "Laminate", k: int, state: ThroughThicknessState) -> np.ndarray:
        """In-plane free strain of ply ``k`` in global axes, as a polynomial in zeta.

        eps_free(zeta) = sum_i c_i zeta^i with zeta in [-1, 1] across the ply and
        c_i = [T_eps^-1 (alpha dT_i + beta dC_i + eps*_i)] rows 1, 2, 6, where dT_i,
        dC_i and eps*_i are the state's coefficients (:meth:`ply_polynomials
        <ThroughThicknessState.ply_polynomials>`) [R7].

        Parameters
        ----------
        laminate : Laminate
            The laminate.
        k : int
            Ply index, 0 at the bottom.
        state : ThroughThicknessState
            The non-mechanical state.

        Returns
        -------
        numpy.ndarray
            Shape (p + 1, 3): row i multiplies zeta**i; [eps_x, eps_y, gamma_xy] [-].
        """
        ply = laminate.plies[k]
        T, C, E = state.ply_polynomials(laminate, k)
        T, C, E = np.atleast_1d(T), np.atleast_1d(C), np.atleast_2d(E)
        n = max(len(T), len(C), len(E))
        props = self.properties_of(ply)
        a, b = props.alpha_vector(), props.beta_vector()
        eps = np.zeros((n, 6))
        eps[: len(T)] += np.outer(T, a)
        eps[: len(C)] += np.outer(C, b)
        eps[: len(E)] += E
        return np.linalg.solve(strain_rotation_3d(ply.angle), eps.T).T[:, list(_PLANE_INDICES)]

    def free_strain_in_ply(self, laminate: "Laminate", k: int, state: ThroughThicknessState, z: float) -> np.ndarray:
        """In-plane free strain at height ``z`` in ply ``k``, in global axes.

        For a :class:`HygrothermalState` this is :meth:`global_free_strain` with the
        laminate offset; for any other state, :meth:`free_strain_polynomial`
        evaluated at the ply-local zeta of ``z``.

        Parameters
        ----------
        laminate : Laminate
            The laminate.
        k : int
            Ply index, 0 at the bottom.
        state : ThroughThicknessState
            The non-mechanical state.
        z : float
            Height above the reference surface, inside ply ``k`` [m].

        Returns
        -------
        numpy.ndarray
            [eps_x, eps_y, gamma_xy] [-].
        """
        if isinstance(state, HygrothermalState):
            return self.global_free_strain(laminate.plies[k], state, z, getattr(laminate, "offset", 0.0))
        z_b, z_t = laminate.ply_bounds()[k]
        zeta = (2.0 * z - z_b - z_t) / (z_t - z_b)
        coeffs = self.free_strain_polynomial(laminate, k, state)
        return zeta ** np.arange(len(coeffs)) @ coeffs

    def resultants(
        self, laminate: "Laminate", state: ThroughThicknessState
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Force and moment resultants equivalent to the free expansion.

        For a :class:`HygrothermalState` the free strain is linear in z inside each
        ply, eps_ht(z) = e0 + e1 z, so the integrals are exact::

            N = sum_k Qbar_k (e0 h1 + e1 h2),  M = sum_k Qbar_k (e0 h2 + e1 h3)

        with h1 = z_t - z_b, h2 = (z_t^2 - z_b^2) / 2 and h3 = (z_t^3 - z_b^3) / 3.
        For any other state, with the polynomial c_i of
        :meth:`free_strain_polynomial`, z = z_m + (t/2) zeta and
        I_i = int_{-1}^{1} zeta^i dzeta (2 / (i + 1) for even i, else 0)::

            N = sum_k Qbar_k (t/2) sum_i c_i I_i,
            M = sum_k Qbar_k (t/2) sum_i c_i (z_m I_i + (t/2) I_{i+1}),

        also exact [R7].

        Parameters
        ----------
        laminate : Laminate
            The laminate.
        state : ThroughThicknessState
            The non-mechanical state: a :class:`HygrothermalState` or a
            :class:`~.laminate_hygrothermal_profile.ThroughThicknessProfile`.

        Returns
        -------
        N_ht : numpy.ndarray
            [Nx, Ny, Nxy] [N/m].
        M_ht : numpy.ndarray
            [Mx, My, Mxy] [N m/m].
        """
        N = np.zeros(3)
        M = np.zeros(3)
        if state.is_null:
            return N, M
        if not isinstance(state, HygrothermalState):
            return self._polynomial_resultants(laminate, state)
        c = getattr(laminate, "offset", 0.0)
        for ply, (z_b, z_t) in zip(laminate.plies, laminate.ply_bounds()):
            alpha, beta = self.global_expansion_coefficients(ply)
            e1 = alpha * state.temperature_gradient + beta * state.moisture_gradient
            # fields act about the mid-plane: eps(z) = e0_mid + e1 (z - c) = (e0_mid - e1 c) + e1 z
            e0 = alpha * state.delta_temperature + beta * state.delta_moisture - e1 * c
            h1 = z_t - z_b
            h2 = 0.5 * (z_t**2 - z_b**2)
            h3 = (z_t**3 - z_b**3) / 3.0
            N += ply.Q_bar @ (e0 * h1 + e1 * h2)
            M += ply.Q_bar @ (e0 * h2 + e1 * h3)
        return N, M

    def _polynomial_resultants(self, laminate: "Laminate", state: ThroughThicknessState) -> Tuple[np.ndarray, np.ndarray]:
        N = np.zeros(3)
        M = np.zeros(3)
        for k, (ply, (z_b, z_t)) in enumerate(zip(laminate.plies, laminate.ply_bounds())):
            c = self.free_strain_polynomial(laminate, k, state)
            half, zm = 0.5 * (z_t - z_b), 0.5 * (z_t + z_b)
            moments = _zeta_moments(len(c) + 1)
            n_int = half * (moments[: len(c)] @ c)
            m_int = half * ((zm * moments[: len(c)] + half * moments[1:]) @ c)
            N += ply.Q_bar @ n_int
            M += ply.Q_bar @ m_int
        return N, M

    def resultant_vector(self, laminate: "Laminate", state: ThroughThicknessState) -> np.ndarray:
        """The resultants stacked as one vector.

        Parameters
        ----------
        laminate : Laminate
            The laminate.
        state : ThroughThicknessState
            The non-mechanical state.

        Returns
        -------
        numpy.ndarray
            [N_ht; M_ht], shape (6,).
        """
        N, M = self.resultants(laminate, state)
        return np.concatenate([N, M])
