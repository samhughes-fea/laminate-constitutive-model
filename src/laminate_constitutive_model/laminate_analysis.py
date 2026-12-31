"""Laminate-level analysis: compliance, engineering constants, load-to-strain solve and first-ply failure.

These functions take a whole :class:`~.laminate_mechanics.Laminate` under applied
resultants, where the rest of the package works on one ply or one section matrix.
They use the classical (CLPT) ABD matrix of :func:`~.laminate_kinematics.integrate_abd`
and the in-plane ply stresses of :func:`~.laminate_kinematics.ply_stress_strain`
[R3, R8, R9].
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Sequence, Tuple, Union

import numpy as np

from .laminate_failure_criteria import FailureCriterion, FailureMode, FailureResult, create_criterion
from .laminate_hygrothermal import NULL_STATE, HygrothermalEngine, ThroughThicknessState
from .laminate_kinematics import integrate_abd, ply_stress_strain
from .laminate_mechanics import Laminate

_MAX_LOAD_FACTOR = 1.0e15
_BISECTION_RTOL = 1.0e-13
_SIGN_CHANGE_RTOL = 1.0e-12


# ---------------------------------------------------------------------------
# Compliance and engineering constants
# ---------------------------------------------------------------------------
def laminate_compliance(laminate: Laminate) -> np.ndarray:
    """The laminate compliance abd = ABD^-1 about the reference surface.

    [eps0; kappa] = abd [N; M] [R3].

    Parameters
    ----------
    laminate : Laminate
        The laminate.

    Returns
    -------
    numpy.ndarray
        6 x 6 matrix [[a, b], [b^T, d]]: a [m/N], b [1/N], d [1/(N m)].

    Examples
    --------
    >>> import numpy as np
    >>> from laminate_constitutive_model import (
    ...     Laminate, create_default_library, integrate_abd, laminate_compliance)
    >>> card = create_default_library().get("T300/5208")
    >>> lam = Laminate.from_angles(card, [0, 45, -45, 90], ply_thickness=0.25e-3)
    >>> bool(np.allclose(laminate_compliance(lam) @ integrate_abd(lam), np.eye(6)))
    True
    """
    return np.linalg.inv(integrate_abd(laminate))


@dataclass(frozen=True)
class EngineeringConstants:
    """Effective in-plane or flexural engineering constants of a laminate.

    The coupling coefficients follow Lekhnitskii's notation: ``eta_xy_x`` is the
    shear strain per unit normal strain under a uniaxial x load, and ``eta_x_xy``
    the normal x strain per unit shear strain under pure shear [R3].

    Parameters
    ----------
    Ex, Ey : float
        Young's moduli in x and y [Pa].
    Gxy : float
        In-plane shear modulus [Pa].
    nu_xy, nu_yx : float
        Poisson's ratios; ``nu_xy`` is -ey/ex under a load in x [-].
    eta_xy_x, eta_xy_y : float
        Shear-extension coupling under a load in x and in y [-].
    eta_x_xy, eta_y_xy : float
        Extension-shear coupling under a shear load [-].
    """

    Ex: float
    Ey: float
    Gxy: float
    nu_xy: float
    nu_yx: float
    eta_xy_x: float
    eta_xy_y: float
    eta_x_xy: float
    eta_y_xy: float

    @classmethod
    def from_compliance(cls, a: np.ndarray, scale: float) -> "EngineeringConstants":
        """Constants from a 3 x 3 compliance block and a thickness factor.

        Ex = 1 / (scale a11), Gxy = 1 / (scale a66), nu_xy = -a12 / a11,
        eta_xy_x = a16 / a11 and so on.

        Parameters
        ----------
        a : numpy.ndarray
            3 x 3 compliance in order [x, y, xy].
        scale : float
            h for the membrane block, h^3 / 12 for the bending block.

        Returns
        -------
        EngineeringConstants
        """
        a = np.asarray(a, dtype=float)
        return cls(
            Ex=float(1.0 / (scale * a[0, 0])),
            Ey=float(1.0 / (scale * a[1, 1])),
            Gxy=float(1.0 / (scale * a[2, 2])),
            nu_xy=float(-a[0, 1] / a[0, 0]),
            nu_yx=float(-a[0, 1] / a[1, 1]),
            eta_xy_x=float(a[0, 2] / a[0, 0]),
            eta_xy_y=float(a[1, 2] / a[1, 1]),
            eta_x_xy=float(a[0, 2] / a[2, 2]),
            eta_y_xy=float(a[1, 2] / a[2, 2]),
        )


def _mid_plane_compliance(laminate: Laminate) -> np.ndarray:
    return laminate_compliance(laminate.with_offset(0.0)) if laminate.offset else laminate_compliance(laminate)


def membrane_constants(laminate: Laminate) -> EngineeringConstants:
    """Effective in-plane engineering constants, from the membrane compliance.

    Ex = 1 / (h a11), Ey = 1 / (h a22), Gxy = 1 / (h a66), nu_xy = -a12 / a11,
    with a the membrane block of the compliance about the laminate mid-plane, so
    the constants do not depend on the offset. When B != 0 about the mid-plane the
    laminate is taken as free to bend: a comes from the full 6 x 6 inverse, not
    from A^-1 [R3].

    Parameters
    ----------
    laminate : Laminate
        The laminate.

    Returns
    -------
    EngineeringConstants

    Examples
    --------
    >>> from laminate_constitutive_model import Laminate, create_default_library, membrane_constants
    >>> card = create_default_library().get("T300/5208")
    >>> one = Laminate.from_angles(card, [0], ply_thickness=1e-3)
    >>> round(membrane_constants(one).Ex / 1e9, 6), round(membrane_constants(one).nu_xy, 6)
    (181.0, 0.28)
    """
    return EngineeringConstants.from_compliance(_mid_plane_compliance(laminate)[:3, :3], laminate.thickness)


def bending_constants(laminate: Laminate) -> EngineeringConstants:
    """Effective flexural engineering constants, from the bending compliance.

    Ex_f = 12 / (h^3 d11), Ey_f = 12 / (h^3 d22), Gxy_f = 12 / (h^3 d66),
    nu_xy_f = -d12 / d11, with d the bending block of the compliance about the
    laminate mid-plane (free to stretch when B != 0) [R3].

    Parameters
    ----------
    laminate : Laminate
        The laminate.

    Returns
    -------
    EngineeringConstants
        The flexural constants, in the same fields as :func:`membrane_constants`.
    """
    h = laminate.thickness
    return EngineeringConstants.from_compliance(_mid_plane_compliance(laminate)[3:, 3:], h**3 / 12.0)


# ---------------------------------------------------------------------------
# Load-to-strain solve
# ---------------------------------------------------------------------------
def _resultants(N, M) -> np.ndarray:
    n = np.zeros(3) if N is None else np.asarray(N, dtype=float).reshape(3)
    m = np.zeros(3) if M is None else np.asarray(M, dtype=float).reshape(3)
    return np.concatenate([n, m])


def solve_strains(
    laminate: Laminate,
    N=None,
    M=None,
    *,
    state: Optional[ThroughThicknessState] = None,
    engine: Optional[HygrothermalEngine] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """Reference-surface strain and curvature from applied resultants.

    [eps0; kappa] = ABD^-1 ([N; M] + [N_ht; M_ht]), where N_ht and M_ht are the
    hygrothermal resultants of ``state`` (R7), so the strains are total strains
    that :func:`ply_stress_strain` takes with the same ``state`` [R3].

    Parameters
    ----------
    laminate : Laminate
        The laminate.
    N : array_like, optional
        Applied force resultants [Nx, Ny, Nxy] [N/m]. Default zero.
    M : array_like, optional
        Applied moment resultants [Mx, My, Mxy] about the reference surface
        [N m/m]. Default zero.
    state : ThroughThicknessState, optional
        A non-mechanical state: a :class:`HygrothermalState` or a
        :class:`ThroughThicknessProfile` (with any eigenstrain). Default none.
    engine : HygrothermalEngine, optional
        Computes the hygrothermal resultants; a new one by default.

    Returns
    -------
    eps0 : numpy.ndarray
        Reference-surface strain [ex, ey, gxy] [-].
    kappa : numpy.ndarray
        Curvature [kx, ky, kxy] [1/m].

    Examples
    --------
    >>> from laminate_constitutive_model import Laminate, create_default_library, solve_strains
    >>> card = create_default_library().get("T300/5208")
    >>> lam = Laminate.from_angles(card, [0], ply_thickness=1e-3)
    >>> eps0, kappa = solve_strains(lam, N=[181e3, 0.0, 0.0])
    >>> round(float(eps0[0]), 12)
    0.001
    """
    load = _resultants(N, M)
    if state is not None and not state.is_null:
        load = load + (engine or HygrothermalEngine()).resultant_vector(laminate, state)
    x = np.linalg.solve(integrate_abd(laminate), load)
    return x[:3], x[3:]


# ---------------------------------------------------------------------------
# First-ply failure
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class FirstPlyFailure:
    """The first-ply failure of a laminate under scaled resultants.

    The ply fails first at load factor ``load_factor``: the mechanical resultants
    times ``load_factor``, with the hygrothermal state unscaled, bring the
    criterion to 1 there [R9].

    Parameters
    ----------
    load_factor : float
        The first-ply failure load factor; ``inf`` when no ply fails, 0 when the
        hygrothermal state alone fails a ply.
    margin : float
        Margin of safety, ``load_factor - 1``.
    ply_index : int
        The critical ply, 0 at the bottom.
    position : str
        Where in that ply: ``"bottom"``, ``"mid"`` or ``"top"``.
    z : float
        Height of the critical point above the reference surface [m].
    criterion : str
        Name of the criterion.
    mode : FailureMode
        Mode the criterion reports at the failure load.
    result : FailureResult
        The criterion at the critical point at the failure load (the state at
        load factor 1 when no ply fails).
    stress_material : numpy.ndarray
        [s1, s2, t12] at the critical point at the failure load [Pa].
    load_factors : numpy.ndarray
        Shape (n,): the load factor of every sample.
    sample_ply_index : numpy.ndarray
        Shape (n,): ply of every sample.
    sample_position : numpy.ndarray
        Shape (n,): position of every sample.
    """

    load_factor: float
    margin: float
    ply_index: int
    position: str
    z: float
    criterion: str
    mode: FailureMode
    result: FailureResult
    stress_material: np.ndarray
    load_factors: np.ndarray
    sample_ply_index: np.ndarray
    sample_position: np.ndarray

    @property
    def fails(self) -> bool:
        """True when the laminate fails at or below the applied load (load factor <= 1)."""
        return self.load_factor <= 1.0


def _reached(criterion: FailureCriterion, stress: np.ndarray, strength) -> bool:
    return criterion.evaluate(stress, strength).index >= 1.0


def _load_factor(criterion: FailureCriterion, strength, s_mech: np.ndarray, s_fixed: np.ndarray) -> float:
    """Smallest lambda >= 0 at which the criterion reaches 1 under lambda s_mech + s_fixed."""
    if not np.any(s_fixed):
        return float(criterion.evaluate(s_mech, strength).strength_ratio)
    if criterion.evaluate(s_fixed, strength).failed:
        return 0.0
    if not np.any(s_mech):
        return float("inf")
    end = _last_crossing(criterion, strength, s_mech, s_fixed)
    # A criterion may change form where a stress component changes sign (Hashin's fibre
    # mode has shear for s1 >= 0 only), so a ply can fail there and be safe again further
    # on. Between two sign changes the safe states are one interval: test both ends of each.
    crossings = np.unique([-f / m for f, m in zip(s_fixed, s_mech) if m != 0.0 and 0.0 < -f / m < end])
    lo = 0.0
    for crossing in crossings:
        for lam in (crossing * (1.0 - _SIGN_CHANGE_RTOL), crossing * (1.0 + _SIGN_CHANGE_RTOL)):
            if lam < end and _reached(criterion, lam * s_mech + s_fixed, strength):
                return _bisect(criterion, strength, s_mech, s_fixed, lo, lam)
            lo = lam
    return end


def _last_crossing(criterion: FailureCriterion, strength, s_mech: np.ndarray, s_fixed: np.ndarray) -> float:
    """A lambda at which the criterion reaches 1, found by doubling and bisection; the only one if the safe set is convex."""
    hi = criterion.evaluate(s_mech, strength).strength_ratio
    hi = 1.0 if not np.isfinite(hi) or hi <= 0.0 else float(hi)
    lo = 0.0
    while not _reached(criterion, hi * s_mech + s_fixed, strength):
        lo, hi = hi, 2.0 * hi
        if hi > _MAX_LOAD_FACTOR:
            return float("inf")
    return _bisect(criterion, strength, s_mech, s_fixed, lo, hi)


def _bisect(criterion: FailureCriterion, strength, s_mech: np.ndarray, s_fixed: np.ndarray, lo: float, hi: float) -> float:
    """The lambda between a safe ``lo`` and a failed ``hi`` at which the criterion reaches 1."""
    while hi - lo > _BISECTION_RTOL * hi:
        mid = 0.5 * (lo + hi)
        if _reached(criterion, mid * s_mech + s_fixed, strength):
            hi = mid
        else:
            lo = mid
    return hi


def first_ply_failure(
    laminate: Laminate,
    N=None,
    M=None,
    *,
    criterion: Union[str, FailureCriterion] = "tsai_wu",
    state: Optional[ThroughThicknessState] = None,
    engine: Optional[HygrothermalEngine] = None,
    positions: Sequence[str] = ("bottom", "mid", "top"),
) -> FirstPlyFailure:
    """First-ply failure load factor of a laminate, with the critical ply and its margin.

    The ply stresses are linear in the resultants, sigma(lambda) = lambda
    sigma_mech + sigma_ht, where sigma_mech is the stress under the applied N and
    M alone and sigma_ht the stress the non-mechanical ``state`` (hygrothermal
    plus any eigenstrain) leaves in the unloaded laminate. The mechanical part is
    scaled and the non-mechanical part is not. At every ply and position the function finds the smallest lambda at
    which the criterion reaches 1, and the smallest over the laminate is the
    first-ply failure load factor [R9].

    Without a hygrothermal state lambda is the criterion's strength ratio. With
    one it is found by bisection to a relative 1e-13. This assumes that the safe
    stresses form a convex set as long as no stress component changes sign, as they do
    for every built-in criterion with a closed surface.

    Parameters
    ----------
    laminate : Laminate
        The laminate.
    N : array_like, optional
        Applied force resultants [Nx, Ny, Nxy] [N/m]. Default zero.
    M : array_like, optional
        Applied moment resultants [Mx, My, Mxy] [N m/m]. Default zero.
    criterion : str or FailureCriterion, optional
        A name in the criteria registry (:func:`available_criteria`) or a
        criterion instance. Default ``"tsai_wu"``, the textbook F12* = -1/2. Each
        ply uses ``criterion.for_material(ply.material)``.
    state : ThroughThicknessState, optional
        A non-mechanical state (hygrothermal and any eigenstrain), held fixed
        while the loads are scaled.
    engine : HygrothermalEngine, optional
        Computes the hygrothermal resultants and free strains; a new one by default.
    positions : sequence of str, optional
        Where each ply is checked: any of ``"bottom"``, ``"mid"`` and ``"top"``.
        Default all three.

    Returns
    -------
    FirstPlyFailure

    Raises
    ------
    KeyError
        If ``criterion`` is a name that is not registered.
    ValueError
        If a position is not bottom, mid or top.

    Examples
    --------
    >>> from laminate_constitutive_model import Laminate, create_default_library, first_ply_failure
    >>> card = create_default_library().get("T300/5208")
    >>> lam = Laminate.from_angles(card, [0, 90, 90, 0], ply_thickness=0.25e-3)
    >>> fpf = first_ply_failure(lam, N=[100e3, 0.0, 0.0], criterion="max_stress")
    >>> fpf.ply_index in (1, 2), fpf.mode.value
    (True, 'matrix_tension')
    """
    crit = create_criterion(criterion) if isinstance(criterion, str) else criterion
    if not isinstance(crit, FailureCriterion):
        raise TypeError("criterion must be a registered name or a FailureCriterion")
    if state is None:
        state = NULL_STATE
    ht = engine or HygrothermalEngine()
    eps0, kappa = solve_strains(laminate, N, M)
    mech = ply_stress_strain(laminate, eps0, kappa, positions=positions)
    if state.is_null:
        fixed_stress = np.zeros_like(mech.stress_material)
    else:
        e_ht, k_ht = solve_strains(laminate, state=state, engine=ht)
        fixed_stress = ply_stress_strain(laminate, e_ht, k_ht, positions=positions, state=state, engine=ht).stress_material

    ply_crit = [crit.for_material(ply.material) for ply in laminate.plies]
    factors = np.array(
        [
            _load_factor(ply_crit[k], laminate.plies[k].material.require_strength(), s_m, s_f)
            for k, s_m, s_f in zip(mech.ply_index, mech.stress_material, fixed_stress)
        ]
    )
    i = int(np.argmin(factors))
    lam = float(factors[i])
    scale = lam if np.isfinite(lam) else 1.0
    stress = scale * mech.stress_material[i] + fixed_stress[i]
    k = int(mech.ply_index[i])
    result = ply_crit[k].evaluate(stress, laminate.plies[k].material.require_strength())
    return FirstPlyFailure(
        load_factor=lam,
        margin=lam - 1.0,
        ply_index=k,
        position=str(mech.position[i]),
        z=float(mech.z[i]),
        criterion=result.criterion,
        mode=result.mode,
        result=result,
        stress_material=stress,
        load_factors=factors,
        sample_ply_index=mech.ply_index,
        sample_position=mech.position,
    )
