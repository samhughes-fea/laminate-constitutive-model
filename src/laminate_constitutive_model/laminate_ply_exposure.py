"""Ply failure exposures for many stress states at once, including Puck's criterion.

The criteria in ``laminate_failure_criteria`` take one stress state and return a
``FailureResult``. This module evaluates whole arrays of states, as a beam or shell
stress recovery produces them, and returns **exposures**.

An exposure ``f`` is the factor by which a stress state is past (``f > 1``) or short of
(``f < 1``) the failure surface along a proportional load path, so ``f = 1 /
strength_ratio`` and it scales linearly with the load. The reserve factor is ``1 / f``
and the margin of safety ``1 / f - 1``.

Stresses are in material axes, Voigt order ``[s1, s2, s3, t23, t13, t12]``, shape
``(..., 6)``. Strengths come from ``StrengthProperties3D``; ``S13`` is used for ``t13``
and ``S23`` for ``t23``.

- **Maximum stress:** each stress against its strength.
- **Tsai-Wu:** the 3D tensor polynomial with the same interaction options as
  ``TsaiWuCriterion`` (``"tsai-wu"``, the default, ``"hoffman"`` or a number).
- **Hashin (1980, 3D):** fibre and matrix tension and compression. Unlike
  ``HashinCriterion("3d")`` it has no separate delamination mode.
- **Puck** (Puck and Schuermann 2002; VDI 2014): fibre failure ``s1 / X``, and
  inter-fibre failure on the most stressed action plane, found by a search over the
  plane angle. In plane stress it reduces to Puck's modes A, B and C.

The ``*_exposure_gradient`` functions and ``ply_exposure_gradients`` also return the
gradient ``d f / d stress`` (``GRADIENT_CRITERIA``), the ply-level half of a design
sensitivity ``d f / d p = (d f / d stress) . (d stress / d p)``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Tuple, Union

import numpy as np

from .laminate_materials_3d import StrengthProperties3D

__all__ = [
    "EXPOSURE_CRITERIA",
    "GRADIENT_CRITERIA",
    "PuckParameters",
    "hashin_exposure",
    "max_stress_exposure",
    "max_stress_exposure_gradient",
    "ply_exposure_gradients",
    "ply_exposures",
    "puck_exposure",
    "tsai_wu_exposure",
    "tsai_wu_exposure_gradient",
]

#: criteria returned by ``ply_exposures``, in output order
EXPOSURE_CRITERIA = ("max_stress", "tsai_wu", "hashin", "puck")


@dataclass(frozen=True)
class PuckParameters:
    """Puck's inclination parameters ``p_perp_par^+``, ``p_perp_par^-`` and ``p_perp_perp``.

    The defaults (0.30, 0.25, 0.25) are glass-epoxy values; carbon-epoxy is about 0.35,
    0.30 and 0.25-0.30.

    Parameters
    ----------
    p_TL_t : float, default 0.30
        Inclination ``p_perp_par^+`` of the fracture envelope for a tensile normal stress
        on the action plane. Dimensionless.
    p_TL_c : float, default 0.25
        Inclination ``p_perp_par^-`` for a compressive normal stress. Dimensionless.
    p_TT : float, default 0.25
        Inclination ``p_perp_perp`` against transverse shear. Dimensionless.

    Raises
    ------
    ValueError
        If a parameter lies outside [0, 1).
    """

    p_TL_t: float = 0.30
    p_TL_c: float = 0.25
    p_TT: float = 0.25

    def __post_init__(self) -> None:
        for name in ("p_TL_t", "p_TL_c", "p_TT"):
            value = getattr(self, name)
            if not 0.0 <= value < 1.0:
                raise ValueError(f"PuckParameters.{name} must lie in [0, 1), got {value}")

    def R_TT(self, strength: StrengthProperties3D) -> float:
        """Fracture resistance of the action plane against transverse shear.

        ``R_TT = Yc / (2 (1 + p_TT))``.

        Parameters
        ----------
        strength : StrengthProperties3D
            Ply strengths in Pa; only ``Yc`` is used.

        Returns
        -------
        float
            The resistance in Pa.

        Examples
        --------
        >>> from laminate_constitutive_model import PuckParameters, StrengthProperties3D
        >>> s = StrengthProperties3D(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6)
        >>> PuckParameters().R_TT(s)
        80000000.0
        """
        return strength.Yc / (2.0 * (1.0 + self.p_TT))


def _stress(stress) -> np.ndarray:
    s = np.asarray(stress, dtype=np.float64)
    if s.shape[-1] != 6:
        raise ValueError(f"ply stresses must have 6 components (..., 6), got shape {s.shape}")
    return s


def _quadratic_exposure(a, b) -> np.ndarray:
    """``f = 1 / R`` with ``a R^2 + b R = 1`` and ``a >= 0``; ``f = 0`` for a zero state."""
    a = np.maximum(np.asarray(a, dtype=np.float64), 0.0)
    b = np.asarray(b, dtype=np.float64)
    return 0.5 * (b + np.sqrt(b * b + 4.0 * a))


def max_stress_exposure(stress, strength: StrengthProperties3D) -> Tuple[np.ndarray, np.ndarray]:
    """Maximum-stress exposure and the governing component.

    Each stress is divided by its strength (tensile or compressive by sign, shear by
    magnitude) and the largest ratio is the exposure.

    Parameters
    ----------
    stress : array_like, shape (..., 6)
        Stresses in material axes, Voigt order ``[s1, s2, s3, t23, t13, t12]``, in Pa.
    strength : StrengthProperties3D
        Ply strengths in Pa.

    Returns
    -------
    exposure : numpy.ndarray, shape (...)
        ``1 / strength_ratio``; 1 is on the failure surface. Dimensionless.
    mode : numpy.ndarray of str, shape (...)
        The governing component, such as ``"s11t"``, ``"s22c"`` or ``"t12"``.

    Raises
    ------
    ValueError
        If the last axis of ``stress`` does not have 6 components.

    Examples
    --------
    >>> from laminate_constitutive_model import StrengthProperties3D, max_stress_exposure
    >>> s = StrengthProperties3D(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6)
    >>> max_stress_exposure([[0, 25e6, 0, 0, 0, 0], [750e6, 0, 0, 0, 0, 35e6]], s)
    (array([0.5, 0.5]), array(['s22t', 's11t'], dtype='<U4'))
    """
    s = _stress(stress)
    terms = _max_stress_terms(s, strength)
    k = np.argmax(terms, axis=0)
    names = np.array([["s11t", "s11c"], ["s22t", "s22c"], ["s33t", "s33c"], ["t23", "t23"], ["t13", "t13"],
                      ["t12", "t12"]])
    component = np.take_along_axis(np.moveaxis(s, -1, 0), k[None], 0)[0]
    mode = names[k, (component < 0).astype(int)]
    return np.take_along_axis(terms, k[None], 0)[0], mode


def tsai_wu_exposure(stress, strength: StrengthProperties3D,
                     interaction: Union[str, float] = "tsai-wu") -> np.ndarray:
    """Tsai-Wu exposure, with the interaction terms of ``TsaiWuCriterion(interaction)``.

    The 3D tensor polynomial ``F_i s_i + F_ij s_i s_j = 1`` is solved for the strength
    ratio along the proportional load path.

    Parameters
    ----------
    stress : array_like, shape (..., 6)
        Stresses in material axes, Voigt order ``[s1, s2, s3, t23, t13, t12]``, in Pa.
    strength : StrengthProperties3D
        Ply strengths in Pa.
    interaction : str or float, default "tsai-wu"
        The normal-stress interaction terms: ``"hoffman"``, ``"tsai-wu"`` or a number,
        as in ``TsaiWuCriterion``.

    Returns
    -------
    numpy.ndarray, shape (...)
        The exposure ``1 / strength_ratio``; 0 for a zero stress state. Dimensionless.

    Raises
    ------
    ValueError
        If the last axis of ``stress`` does not have 6 components.
    """
    from .laminate_failure_criteria import TsaiWuCriterion

    s = _stress(stress)
    F, FF = TsaiWuCriterion(interaction).coefficients(strength)
    a = np.einsum("...i,ij,...j->...", s, FF, s)
    b = s @ F
    return _quadratic_exposure(a, b)


def hashin_exposure(stress, strength: StrengthProperties3D) -> Tuple[np.ndarray, np.ndarray]:
    """Hashin (1980, 3D) exposure and failure mode.

    Parameters
    ----------
    stress : array_like, shape (..., 6)
        Stresses in material axes, Voigt order ``[s1, s2, s3, t23, t13, t12]``, in Pa.
    strength : StrengthProperties3D
        Ply strengths in Pa.

    Returns
    -------
    exposure : numpy.ndarray, shape (...)
        The largest mode exposure. Dimensionless.
    mode : numpy.ndarray of str, shape (...)
        ``"FT"`` (fibre tension), ``"FC"`` (fibre compression), ``"MT"`` (matrix tension)
        or ``"MC"`` (matrix compression).

    Raises
    ------
    ValueError
        If the last axis of ``stress`` does not have 6 components.

    Examples
    --------
    >>> from laminate_constitutive_model import StrengthProperties3D, hashin_exposure
    >>> s = StrengthProperties3D(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6)
    >>> f, mode = hashin_exposure([0, 25e6, 0, 0, 0, 0], s)
    >>> float(f), str(mode)
    (0.5, 'MT')
    """
    s = _stress(stress)
    s1, s2, s3, t23, t13, t12 = np.moveaxis(s, -1, 0)
    st = strength
    long_shear = (t12 / st.S12) ** 2 + (t13 / st.S13) ** 2
    fibre = np.where(s1 >= 0, np.sqrt((s1 / st.Xt) ** 2 + long_shear), -s1 / st.Xc)
    sn = s2 + s3
    trans_shear = (t23**2 - s2 * s3) / st.S23**2
    tension = np.sqrt(np.maximum((sn / st.Yt) ** 2 + trans_shear + long_shear, 0.0))
    a_c = (sn / (2 * st.S23)) ** 2 + trans_shear + long_shear
    b_c = ((st.Yc / (2 * st.S23)) ** 2 - 1.0) * sn / st.Yc
    compression = _quadratic_exposure(a_c, b_c)
    matrix = np.where(sn >= 0, tension, compression)
    f = np.maximum(fibre, matrix)
    mode = np.where(fibre >= matrix, np.where(s1 >= 0, "FT", "FC"), np.where(sn >= 0, "MT", "MC"))
    return f, mode


_THETA = np.radians(np.arange(-90.0, 90.0, 1.0))


def _puck_iff(s2, s3, t23, t13, t12, strength, puck: PuckParameters, theta) -> np.ndarray:
    """Puck's inter-fibre exposure on the action plane at ``theta`` (broadcast)."""
    c, sn_ = np.cos(theta), np.sin(theta)
    sig_n = s2 * c * c + s3 * sn_ * sn_ + 2 * t23 * sn_ * c
    tau_nt = (s3 - s2) * sn_ * c + t23 * (c * c - sn_ * sn_)
    tau_n1 = t13 * sn_ + t12 * c
    RTp, RTT, RTL = strength.Yt, puck.R_TT(strength), strength.S12
    shear2 = tau_nt**2 + tau_n1**2
    with np.errstate(invalid="ignore", divide="ignore"):
        cos2 = np.where(shear2 > 0, tau_nt**2 / shear2, 0.0)
    sin2 = np.where(shear2 > 0, 1.0 - cos2, 1.0)
    pt = puck.p_TT / RTT * cos2 + puck.p_TL_t / RTL * sin2  # p_perp_psi^+ / R_perp_psi^A
    pc = puck.p_TT / RTT * cos2 + puck.p_TL_c / RTL * sin2  # p_perp_psi^- / R_perp_psi^A
    tension = np.sqrt(((1 / RTp - pt) * sig_n) ** 2 + (tau_nt / RTT) ** 2 + (tau_n1 / RTL) ** 2) + pt * sig_n
    compression = np.sqrt((tau_nt / RTT) ** 2 + (tau_n1 / RTL) ** 2 + (pc * sig_n) ** 2) + pc * sig_n
    return np.where(sig_n >= 0, tension, compression)


def puck_exposure(stress, strength: StrengthProperties3D,
                  puck: PuckParameters = PuckParameters()) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Puck exposure, failure mode and fracture-plane angle.

    The action plane is searched in 1-degree steps over [-90, 90) and refined by a
    parabola through the best step and its neighbours. Modes A, B and C are named as in
    plane stress: A for a tensile normal stress on the fracture plane, B for a compressive
    one on the plane at 0 degrees, C on an inclined plane. Puck uses ``Yt``, ``Yc`` and
    ``S12`` as its action-plane resistances; ``S13`` and ``S23`` are not used.

    Parameters
    ----------
    stress : array_like, shape (..., 6)
        Stresses in material axes, Voigt order ``[s1, s2, s3, t23, t13, t12]``, in Pa.
    strength : StrengthProperties3D
        Ply strengths in Pa.
    puck : PuckParameters, optional
        The inclination parameters; glass-epoxy defaults.

    Returns
    -------
    exposure : numpy.ndarray, shape (...)
        The larger of the fibre and inter-fibre exposures. Dimensionless.
    mode : numpy.ndarray of str, shape (...)
        ``"FFT"``, ``"FFC"``, ``"IFF-A"``, ``"IFF-B"`` or ``"IFF-C"``.
    angle : numpy.ndarray, shape (...)
        The fracture-plane angle in degrees.

    Raises
    ------
    ValueError
        If the last axis of ``stress`` does not have 6 components.

    Examples
    --------
    >>> from laminate_constitutive_model import StrengthProperties3D, puck_exposure
    >>> s = StrengthProperties3D(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6)
    >>> f, mode, angle = puck_exposure([0, 25e6, 0, 0, 0, 0], s)
    >>> float(f), str(mode), float(angle)
    (0.5, 'IFF-A', 0.0)
    """
    s = _stress(stress)
    s1, s2, s3, t23, t13, t12 = (x[..., None] for x in np.moveaxis(s, -1, 0))
    th = _THETA
    f_all = _puck_iff(s2, s3, t23, t13, t12, strength, puck, th)
    k = np.argmax(f_all, axis=-1)
    n = th.size
    km, kp = (k - 1) % n, (k + 1) % n
    f0 = np.take_along_axis(f_all, k[..., None], -1)[..., 0]
    fm = np.take_along_axis(f_all, km[..., None], -1)[..., 0]
    fp = np.take_along_axis(f_all, kp[..., None], -1)[..., 0]
    den = fm - 2 * f0 + fp
    with np.errstate(invalid="ignore", divide="ignore"):
        d = np.where(den < 0, 0.5 * (fm - fp) / den, 0.0)
    d = np.clip(d, -0.5, 0.5)
    th_fp = th[k] + d * (th[1] - th[0])
    s2, s3, t23, t13, t12, s1 = (x[..., 0] for x in (s2, s3, t23, t13, t12, s1))
    iff = np.maximum(_puck_iff(s2, s3, t23, t13, t12, strength, puck, th_fp), f0)
    ff = np.where(s1 >= 0, s1 / strength.Xt, -s1 / strength.Xc)
    c, sn_ = np.cos(th_fp), np.sin(th_fp)
    sig_n = s2 * c * c + s3 * sn_ * sn_ + 2 * t23 * sn_ * c
    iff_mode = np.where(sig_n >= 0, "IFF-A", np.where(np.abs(np.degrees(th_fp)) < 0.5, "IFF-B", "IFF-C"))
    mode = np.where(ff >= iff, np.where(s1 >= 0, "FFT", "FFC"), iff_mode)
    return np.maximum(ff, iff), mode, np.degrees(th_fp)


def ply_exposures(stress, strength: StrengthProperties3D, tsai_wu_interaction: Union[str, float] = "tsai-wu",
                  puck: PuckParameters = PuckParameters()) -> Dict[str, np.ndarray]:
    """Every criterion's exposure and mode for an array of stress states.

    Parameters
    ----------
    stress : array_like, shape (..., 6)
        Stresses in material axes, Voigt order ``[s1, s2, s3, t23, t13, t12]``, in Pa.
    strength : StrengthProperties3D
        Ply strengths in Pa.
    tsai_wu_interaction : str or float, default "tsai-wu"
        Passed to ``tsai_wu_exposure``.
    puck : PuckParameters, optional
        Passed to ``puck_exposure``.

    Returns
    -------
    dict of str to numpy.ndarray
        ``"max_stress"``, ``"max_stress_mode"``, ``"tsai_wu"``, ``"hashin"``,
        ``"hashin_mode"``, ``"puck"``, ``"puck_mode"`` and ``"puck_angle"`` from the four
        criteria; ``"exposure"``, the largest of the four (``EXPOSURE_CRITERIA``); and
        ``"margin"``, the margin of safety ``1 / exposure - 1`` (infinite for a zero state).
        Each array has the shape ``stress.shape[:-1]``.

    Raises
    ------
    ValueError
        If the last axis of ``stress`` does not have 6 components.

    Examples
    --------
    >>> from laminate_constitutive_model import StrengthProperties3D, ply_exposures
    >>> s = StrengthProperties3D(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6)
    >>> out = ply_exposures([[0, 25e6, 0, 0, 0, 0]], s)
    >>> out["exposure"], out["margin"]
    (array([0.5]), array([1.]))
    """
    out: Dict[str, np.ndarray] = {}
    out["max_stress"], out["max_stress_mode"] = max_stress_exposure(stress, strength)
    out["tsai_wu"] = tsai_wu_exposure(stress, strength, tsai_wu_interaction)
    out["hashin"], out["hashin_mode"] = hashin_exposure(stress, strength)
    out["puck"], out["puck_mode"], out["puck_angle"] = puck_exposure(stress, strength, puck)
    f = np.max(np.stack([out[c] for c in EXPOSURE_CRITERIA]), axis=0)
    out["exposure"] = f
    with np.errstate(divide="ignore"):
        out["margin"] = np.where(f > 0, 1.0 / np.where(f > 0, f, 1.0) - 1.0, np.inf)
    return out


# --- Gradients ---------------------------------------------------------------------------
#
# Each exposure f(s) is positively homogeneous of degree one in the stress, so its
# gradient g = df/ds satisfies Euler's identity g . s = f wherever f is smooth. A chain
# rule caller (a section or shell sensitivity) forms df/dp = g . ds/dp. The gradient is
# exact away from the switches of the max functions (governing component, failure mode,
# sign of a stress); at a zero stress state it is returned as zero.

#: criteria with a stress gradient, in ``ply_exposure_gradients`` output order
GRADIENT_CRITERIA = ("max_stress", "tsai_wu")

_STRENGTH_ATTRS = (("Xt", "Xc"), ("Yt", "Yc"), ("Zt", "Zc"), ("S23", "S23"), ("S13", "S13"), ("S12", "S12"))


def _quadratic_exposure_gradient(f, b, a_grad, b_grad) -> np.ndarray:
    """Gradient of ``f = 1 / R`` with ``a R^2 + b R = 1``, i.e. ``f^2 - b f - a = 0``.

    Implicit differentiation gives ``(2 f - b) df = f db + da``; ``2 f - b`` is
    ``sqrt(b^2 + 4 a)``, positive for any non-zero state. Rows with ``2 f - b = 0``
    (a zero state) get a zero gradient.
    """
    den = 2.0 * f - b
    safe = np.where(den > 0, den, 1.0)
    g = (f[..., None] * b_grad + a_grad) / safe[..., None]
    return np.where((den > 0)[..., None], g, 0.0)


def max_stress_exposure_gradient(stress, strength: StrengthProperties3D
                                 ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Maximum-stress exposure, its gradient with respect to the stress, and the mode.

    The exposure is the governing ratio, so its gradient is that ratio's: ``1 / Xt``
    (or ``-1 / Xc``, ``1 / Yt`` and so on by sign) in the governing component and zero
    elsewhere. The gradient jumps where the governing component or its sign changes;
    ``ply_exposure_gradients`` reports how close a state is to such a switch
    (``"max_stress_mode_gap"``).

    Parameters
    ----------
    stress : array_like, shape (..., 6)
        Stresses in material axes, Voigt order ``[s1, s2, s3, t23, t13, t12]``, in Pa.
    strength : StrengthProperties3D
        Ply strengths in Pa.

    Returns
    -------
    exposure : numpy.ndarray, shape (...)
        As ``max_stress_exposure``. Dimensionless.
    gradient : numpy.ndarray, shape (..., 6)
        ``d exposure / d stress`` in 1/Pa, in the same Voigt order; zero for a zero
        stress state.
    mode : numpy.ndarray of str, shape (...)
        The governing component, as ``max_stress_exposure``.

    Raises
    ------
    ValueError
        If the last axis of ``stress`` does not have 6 components.

    Examples
    --------
    >>> from laminate_constitutive_model import StrengthProperties3D, max_stress_exposure_gradient
    >>> s = StrengthProperties3D(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6)
    >>> f, g, mode = max_stress_exposure_gradient([0, -100e6, 0, 0, 0, 0], s)
    >>> float(f), g * 1e9, str(mode)
    (0.5, array([ 0., -5.,  0.,  0.,  0.,  0.]), 's22c')
    """
    s = _stress(stress)
    f, mode = max_stress_exposure(s, strength)
    terms = _max_stress_terms(s, strength)
    k = np.argmax(terms, axis=0)
    component = np.take_along_axis(s, k[..., None], -1)[..., 0]
    tension = np.array([getattr(strength, t) for t, _ in _STRENGTH_ATTRS])
    compression = np.array([getattr(strength, c) for _, c in _STRENGTH_ATTRS])
    shear = np.arange(6) >= 3
    slope = np.where(component >= 0, 1.0 / tension[k], -1.0 / compression[k])
    slope = np.where(shear[k], np.sign(component) / tension[k], slope)
    g = np.zeros(s.shape)
    np.put_along_axis(g, k[..., None], np.where(f > 0, slope, 0.0)[..., None], -1)
    return f, g, mode


def _max_stress_terms(s: np.ndarray, st: StrengthProperties3D) -> np.ndarray:
    """The six maximum-stress ratios, stacked on axis 0."""
    s1, s2, s3, t23, t13, t12 = np.moveaxis(s, -1, 0)
    return np.stack([
        np.where(s1 >= 0, s1 / st.Xt, -s1 / st.Xc),
        np.where(s2 >= 0, s2 / st.Yt, -s2 / st.Yc),
        np.where(s3 >= 0, s3 / st.Zt, -s3 / st.Zc),
        np.abs(t23) / st.S23,
        np.abs(t13) / st.S13,
        np.abs(t12) / st.S12,
    ])


def tsai_wu_exposure_gradient(stress, strength: StrengthProperties3D,
                              interaction: Union[str, float] = "tsai-wu") -> Tuple[np.ndarray, np.ndarray]:
    """Tsai-Wu exposure and its gradient with respect to the stress.

    With ``a = s . FF s`` and ``b = F . s``, the exposure solves ``f^2 - b f - a = 0``.
    Implicit differentiation gives, in closed form,

    ``df/ds = (f F + 2 FF s) / (2 f - b)``,

    where ``2 f - b = sqrt(b^2 + 4 a) > 0`` for a non-zero state. The criterion is
    smooth, so the gradient is exact everywhere except at the zero state.

    Parameters
    ----------
    stress : array_like, shape (..., 6)
        Stresses in material axes, Voigt order ``[s1, s2, s3, t23, t13, t12]``, in Pa.
    strength : StrengthProperties3D
        Ply strengths in Pa.
    interaction : str or float, default "tsai-wu"
        As in ``tsai_wu_exposure``.

    Returns
    -------
    exposure : numpy.ndarray, shape (...)
        As ``tsai_wu_exposure``. Dimensionless.
    gradient : numpy.ndarray, shape (..., 6)
        ``d exposure / d stress`` in 1/Pa; zero for a zero stress state.

    Raises
    ------
    ValueError
        If the last axis of ``stress`` does not have 6 components.

    Examples
    --------
    >>> import numpy as np
    >>> from laminate_constitutive_model import StrengthProperties3D, tsai_wu_exposure_gradient
    >>> s = StrengthProperties3D(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6)
    >>> stress = np.array([300e6, 10e6, 0, 0, 0, 20e6])
    >>> f, g = tsai_wu_exposure_gradient(stress, s)
    >>> bool(np.isclose(g @ stress, f))  # Euler's identity: f is degree-one homogeneous
    True
    """
    from .laminate_failure_criteria import TsaiWuCriterion

    s = _stress(stress)
    F, FF = TsaiWuCriterion(interaction).coefficients(strength)
    a_raw = np.einsum("...i,ij,...j->...", s, FF, s)
    b = s @ F
    f = _quadratic_exposure(a_raw, b)
    a_grad = np.where((a_raw > 0)[..., None], s @ (FF + FF.T), 0.0)
    b_grad = np.broadcast_to(F, s.shape)
    return f, _quadratic_exposure_gradient(f, b, a_grad, b_grad)


def _mode_gap(terms: np.ndarray) -> np.ndarray:
    """Relative gap between the largest and second-largest of ``terms`` (axis 0)."""
    if terms.shape[0] < 2:
        return np.full(terms.shape[1:], np.inf)
    top2 = -np.partition(-terms, 1, axis=0)[:2]
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(top2[0] > 0, (top2[0] - top2[1]) / np.where(top2[0] > 0, top2[0], 1.0), np.inf)


def ply_exposure_gradients(stress, strength: StrengthProperties3D, criteria=GRADIENT_CRITERIA,
                           tsai_wu_interaction: Union[str, float] = "tsai-wu") -> Dict[str, np.ndarray]:
    """Exposures and their stress gradients for an array of stress states.

    The gradient ``d f / d stress`` is the ply-level half of a design sensitivity: a
    section or shell model supplies ``d stress / d p`` and forms
    ``d f / d p = gradient . d stress / d p``. Like the exposures, the gradients are
    vectorised over any leading shape.

    Parameters
    ----------
    stress : array_like, shape (..., 6)
        Stresses in material axes, Voigt order ``[s1, s2, s3, t23, t13, t12]``, in Pa.
    strength : StrengthProperties3D
        Ply strengths in Pa.
    criteria : sequence of str, default ``GRADIENT_CRITERIA``
        Which criteria to evaluate, from ``GRADIENT_CRITERIA``.
    tsai_wu_interaction : str or float, default "tsai-wu"
        Passed to ``tsai_wu_exposure_gradient``.

    Returns
    -------
    dict of str to numpy.ndarray
        For each criterion ``c``: ``c`` (the exposure, shape ``(...)``) and
        ``c + "_gradient"`` (shape ``(..., 6)``, 1/Pa). For ``"max_stress"`` also
        ``"max_stress_mode"`` and ``"max_stress_mode_gap"``: the relative gap
        ``(f - f_2) / f`` to the runner-up component ratio ``f_2``, so a small gap warns
        that the governing component, and with it the gradient, is about to switch
        (infinite for a zero state).

    Raises
    ------
    ValueError
        If the last axis of ``stress`` does not have 6 components, or a criterion is
        not in ``GRADIENT_CRITERIA``.

    Examples
    --------
    >>> from laminate_constitutive_model import StrengthProperties3D, ply_exposure_gradients
    >>> s = StrengthProperties3D(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6)
    >>> out = ply_exposure_gradients([[0, 25e6, 0, 0, 0, 35e6]], s)
    >>> out["max_stress"], out["max_stress_gradient"] * 1e9, out["max_stress_mode_gap"]
    (array([0.5]), array([[ 0., 20.,  0.,  0.,  0.,  0.]]), array([0.]))
    """
    unknown = [c for c in criteria if c not in GRADIENT_CRITERIA]
    if unknown:
        raise ValueError(f"no exposure gradient for {unknown}; available: {list(GRADIENT_CRITERIA)}")
    s = _stress(stress)
    out: Dict[str, np.ndarray] = {}
    if "max_stress" in criteria:
        out["max_stress"], out["max_stress_gradient"], out["max_stress_mode"] = max_stress_exposure_gradient(
            s, strength)
        out["max_stress_mode_gap"] = _mode_gap(_max_stress_terms(s, strength))
    if "tsai_wu" in criteria:
        out["tsai_wu"], out["tsai_wu_gradient"] = tsai_wu_exposure_gradient(s, strength, tsai_wu_interaction)
    return out
