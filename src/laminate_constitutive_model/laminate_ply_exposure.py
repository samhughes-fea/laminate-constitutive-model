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
- **Maximum strain:** each strain ``S s`` against strength / modulus. It needs the ply's
  elastic constants as well as its strengths, so it is not in ``ply_exposures``.
- **Tsai-Hill:** the square root of ``TsaiHillCriterion``'s index (not in ``ply_exposures``).
- **Tsai-Wu:** the 3D tensor polynomial with the same interaction options as
  ``TsaiWuCriterion`` (``"tsai-wu"``, the default, ``"hoffman"`` or a number).
- **Hashin (1980, 3D):** fibre and matrix tension and compression. Unlike
  ``HashinCriterion("3d")`` it has no separate delamination mode.
- **Puck** (Puck and Schuermann 2002; VDI 2014): fibre failure ``s1 / X``, and
  inter-fibre failure on the most stressed action plane, found by a search over the
  plane angle. In plane stress it reduces to Puck's modes A, B and C.

A material's criterion settings, its Tsai-Wu interaction and Puck parameters, travel
with its strengths in ``MaterialStrength``; every function here takes one in place of
a ``StrengthProperties3D``.

``max_stress_mode_exposures`` and ``hashin_mode_exposures`` keep the modes apart, for a
caller that reports fibre and matrix failure separately.

The ``*_exposure_gradient`` functions and ``ply_exposure_gradients`` also return the
gradient ``d f / d stress`` (``GRADIENT_CRITERIA``), the ply-level half of a design
sensitivity ``d f / d p = (d f / d stress) . (d stress / d p)``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Tuple, Union

import numpy as np

from ._max_strain import equivalent_stress_matrix
from ._tsai_wu import tsai_wu_coefficients
from .laminate_materials_3d import ElasticMaterial3D, StrengthProperties3D

__all__ = [
    "EXPOSURE_CRITERIA",
    "GRADIENT_CRITERIA",
    "MaterialStrength",
    "PuckParameters",
    "hashin_exposure",
    "hashin_mode_exposures",
    "hashin_exposure_gradient",
    "max_strain_exposure",
    "max_strain_exposure_gradient",
    "max_stress_exposure",
    "max_stress_mode_exposures",
    "max_stress_exposure_gradient",
    "ply_exposure_gradients",
    "ply_exposures",
    "puck_exposure",
    "puck_exposure_gradient",
    "tsai_hill_exposure",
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


_DEFAULT_INTERACTION = "tsai-wu"
_DEFAULT_PUCK = PuckParameters()


@dataclass(frozen=True)
class MaterialStrength:
    """A material's strengths with its own failure-criterion settings.

    The Tsai-Wu interaction and Puck's inclination parameters are properties of a
    material, like its strengths, so they travel together. Every exposure function in
    this module takes a ``MaterialStrength`` wherever it takes a
    ``StrengthProperties3D`` and then uses the bundle's settings.

    Parameters
    ----------
    strength : StrengthProperties3D or MaterialStrength
        Ply strengths in Pa; a ``MaterialStrength`` also brings its criterion settings.
    tsai_wu_interaction : str or float, default "tsai-wu"
        The normal-stress interaction of the Tsai-Wu polynomial: ``"tsai-wu"``,
        ``"hoffman"`` or a number, as in ``TsaiWuCriterion``.
    puck : PuckParameters, optional
        Puck's inclination parameters; default the glass-epoxy values.

    Raises
    ------
    TypeError
        If ``strength`` is not a ``StrengthProperties3D`` or ``puck`` not a
        ``PuckParameters``.
    ValueError
        If ``tsai_wu_interaction`` is not a valid interaction.

    Examples
    --------
    >>> from laminate_constitutive_model import (MaterialStrength, PuckParameters,
    ...     StrengthProperties3D, ply_exposures)
    >>> s = StrengthProperties3D(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6)
    >>> m = MaterialStrength(s, tsai_wu_interaction=-0.5, puck=PuckParameters(0.35, 0.30, 0.25))
    >>> float(ply_exposures([0, 25e6, 0, 0, 0, 0], m)["puck"])
    0.5
    """

    strength: StrengthProperties3D
    tsai_wu_interaction: Union[str, float] = _DEFAULT_INTERACTION
    puck: PuckParameters = _DEFAULT_PUCK

    def __post_init__(self) -> None:
        if not isinstance(self.strength, StrengthProperties3D):
            raise TypeError(f"MaterialStrength.strength must be a StrengthProperties3D, got "
                            f"{type(self.strength).__name__}")
        if not isinstance(self.puck, PuckParameters):
            raise TypeError(f"MaterialStrength.puck must be a PuckParameters, got {type(self.puck).__name__}")
        tsai_wu_coefficients(self.strength, self.tsai_wu_interaction)  # validates the interaction


def _same(a, b) -> bool:
    return type(a) is type(b) and a == b


def _resolve(strength, interaction=_DEFAULT_INTERACTION, puck=_DEFAULT_PUCK):
    """``(strength, interaction, puck)`` from a ``MaterialStrength`` or plain strengths.

    With a bundle, its settings are used; a keyword the caller set away from its
    default must agree with the bundle.
    """
    if not isinstance(strength, MaterialStrength):
        return strength, interaction, puck
    if not _same(interaction, _DEFAULT_INTERACTION) and not _same(interaction, strength.tsai_wu_interaction):
        raise ValueError(f"tsai_wu_interaction={interaction!r} conflicts with the MaterialStrength's "
                         f"{strength.tsai_wu_interaction!r}; set it in one place")
    if puck != _DEFAULT_PUCK and puck != strength.puck:
        raise ValueError(f"puck={puck!r} conflicts with the MaterialStrength's {strength.puck!r}; "
                         "set it in one place")
    return strength.strength, strength.tsai_wu_interaction, strength.puck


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
    strength : StrengthProperties3D or MaterialStrength
        Ply strengths in Pa; a ``MaterialStrength`` also brings its criterion settings.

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
    strength, _, _ = _resolve(strength)
    s = _stress(stress)
    terms = _max_stress_terms(s, strength)
    k = np.argmax(terms, axis=0)
    names = np.array([["s11t", "s11c"], ["s22t", "s22c"], ["s33t", "s33c"], ["t23", "t23"], ["t13", "t13"],
                      ["t12", "t12"]])
    component = np.take_along_axis(np.moveaxis(s, -1, 0), k[None], 0)[0]
    mode = names[k, (component < 0).astype(int)]
    return np.take_along_axis(terms, k[None], 0)[0], mode


def max_stress_mode_exposures(stress, strength: StrengthProperties3D) -> Dict[str, np.ndarray]:
    """Maximum-stress exposure of every component, each strength on its own.

    Parameters
    ----------
    stress : array_like, shape (..., 6)
        Stresses in material axes, Voigt order ``[s1, s2, s3, t23, t13, t12]``, in Pa.
    strength : StrengthProperties3D or MaterialStrength
        Ply strengths in Pa.

    Returns
    -------
    dict of str to numpy.ndarray, shape (...)
        ``"s11t"``, ``"s11c"``, ``"s22t"``, ``"s22c"``, ``"s33t"``, ``"s33c"``, ``"t23"``,
        ``"t13"`` and ``"t12"``, the modes ``max_stress_exposure`` names. A tensile mode is
        0 under compression and the reverse; the largest is ``max_stress_exposure``.

    Raises
    ------
    ValueError
        If the last axis of ``stress`` does not have 6 components.

    Examples
    --------
    >>> from laminate_constitutive_model import StrengthProperties3D, max_stress_mode_exposures
    >>> s = StrengthProperties3D(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6)
    >>> f = max_stress_mode_exposures([750e6, -50e6, 0, 0, 0, 0], s)
    >>> float(f["s11t"]), float(f["s11c"]), float(f["s22c"])
    (0.5, 0.0, 0.25)
    """
    strength, _, _ = _resolve(strength)
    s = _stress(stress)
    terms = _max_stress_terms(s, strength)
    out: Dict[str, np.ndarray] = {}
    for k, axis in enumerate(("s11", "s22", "s33")):
        out[f"{axis}t"] = np.where(s[..., k] >= 0, terms[k], 0.0)
        out[f"{axis}c"] = np.where(s[..., k] < 0, terms[k], 0.0)
    out.update(zip(("t23", "t13", "t12"), terms[3:]))
    return out


def max_strain_exposure(stress, strength: StrengthProperties3D, elastic: ElasticMaterial3D,
                        through_thickness: bool = False) -> Tuple[np.ndarray, np.ndarray]:
    """Maximum-strain exposure and the governing strain component.

    Each strain of ``e = S s`` is divided by its allowable, strength / modulus, and the
    largest ratio is the exposure, as in ``MaximumStrainCriterion``.

    Parameters
    ----------
    stress : array_like, shape (..., 6)
        Stresses in material axes, Voigt order ``[s1, s2, s3, t23, t13, t12]``, in Pa.
    strength : StrengthProperties3D or MaterialStrength
        Ply strengths in Pa.
    elastic : ElasticMaterial3D
        The ply's elastic law, such as ``MaterialCard.elastic``.
    through_thickness : bool, optional
        Also check e33. Default False: only the in-plane and shear strains are checked, and
        s33 counts only through the Poisson strains it causes.

    Returns
    -------
    exposure : numpy.ndarray, shape (...)
        ``1 / strength_ratio``; 1 is on the failure surface. Dimensionless.
    mode : numpy.ndarray of str, shape (...)
        The governing component, such as ``"e11t"``, ``"e22c"`` or ``"g12"``.

    Raises
    ------
    ValueError
        If the last axis of ``stress`` does not have 6 components.
    TypeError
        If ``elastic`` has no compliance matrix.

    Examples
    --------
    >>> from laminate_constitutive_model import create_default_library, max_strain_exposure
    >>> card = create_default_library().get("T300/5208")
    >>> f, mode = max_strain_exposure([0, 20e6, 0, 0, 0, 0], card.strength, card.elastic)
    >>> float(f), str(mode)
    (0.5, 'e22t')
    """
    M = equivalent_stress_matrix(elastic, through_thickness)
    f, mode = max_stress_exposure(_stress(stress) @ M.T, strength)
    return f, _strain_mode(mode)


def _strain_mode(mode: np.ndarray) -> np.ndarray:
    """Maximum-stress mode names as strain ones: ``"s11t"`` to ``"e11t"``, ``"t12"`` to ``"g12"``."""
    names = np.array(["e11t", "e11c", "e22t", "e22c", "e33t", "e33c", "g23", "g13", "g12"])
    stress_names = np.array(["s11t", "s11c", "s22t", "s22c", "s33t", "s33c", "t23", "t13", "t12"])
    return names[np.argmax(np.asarray(mode)[..., None] == stress_names, axis=-1)]


def tsai_hill_exposure(stress, strength: StrengthProperties3D) -> np.ndarray:
    """Tsai-Hill exposure, the square root of ``TsaiHillCriterion``'s index.

    Parameters
    ----------
    stress : array_like, shape (..., 6)
        Stresses in material axes, Voigt order ``[s1, s2, s3, t23, t13, t12]``, in Pa.
    strength : StrengthProperties3D or MaterialStrength
        Ply strengths in Pa.

    Returns
    -------
    numpy.ndarray, shape (...)
        The exposure ``1 / strength_ratio``; 0 for a zero stress state. Dimensionless.

    Raises
    ------
    ValueError
        If the last axis of ``stress`` does not have 6 components.

    Examples
    --------
    >>> from laminate_constitutive_model import StrengthProperties3D, tsai_hill_exposure
    >>> s = StrengthProperties3D(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6)
    >>> tsai_hill_exposure([[0, 25e6, 0, 0, 0, 0], [0, -50e6, 0, 0, 0, 0]], s)
    array([0.5 , 0.25])
    """
    st, _, _ = _resolve(strength)
    s1, s2, s3, t23, t13, t12 = np.moveaxis(_stress(stress), -1, 0)
    X = np.where(s1 >= 0, st.Xt, st.Xc)
    Y = np.where(s2 + s3 >= 0, st.Yt, st.Yc)
    index = ((s1**2 - s1 * s2 - s1 * s3) / X**2 + (s2**2 + s3**2) / Y**2
             - (2.0 / Y**2 - 1.0 / X**2) * s2 * s3
             + (t23 / st.S23) ** 2 + (t13 / st.S13) ** 2 + (t12 / st.S12) ** 2)
    return np.sqrt(np.maximum(index, 0.0))


def tsai_wu_exposure(stress, strength: StrengthProperties3D,
                     interaction: Union[str, float] = "tsai-wu") -> np.ndarray:
    """Tsai-Wu exposure, with the interaction terms of ``TsaiWuCriterion(interaction)``.

    The 3D tensor polynomial ``F_i s_i + F_ij s_i s_j = 1`` is solved for the strength
    ratio along the proportional load path.

    Parameters
    ----------
    stress : array_like, shape (..., 6)
        Stresses in material axes, Voigt order ``[s1, s2, s3, t23, t13, t12]``, in Pa.
    strength : StrengthProperties3D or MaterialStrength
        Ply strengths in Pa; a ``MaterialStrength`` also brings its criterion settings.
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
    strength, interaction, _ = _resolve(strength, interaction)
    s = _stress(stress)
    F, FF = tsai_wu_coefficients(strength, interaction)
    a = np.einsum("...i,ij,...j->...", s, FF, s)
    b = s @ F
    return _quadratic_exposure(a, b)


def hashin_exposure(stress, strength: StrengthProperties3D) -> Tuple[np.ndarray, np.ndarray]:
    """Hashin (1980, 3D) exposure and failure mode.

    Parameters
    ----------
    stress : array_like, shape (..., 6)
        Stresses in material axes, Voigt order ``[s1, s2, s3, t23, t13, t12]``, in Pa.
    strength : StrengthProperties3D or MaterialStrength
        Ply strengths in Pa; a ``MaterialStrength`` also brings its criterion settings.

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
    modes = hashin_mode_exposures(stress, strength)
    fibre = np.maximum(modes["FT"], modes["FC"])
    matrix = np.maximum(modes["MT"], modes["MC"])
    s = _stress(stress)
    f = np.maximum(fibre, matrix)
    mode = np.where(fibre >= matrix, np.where(s[..., 0] >= 0, "FT", "FC"),
                    np.where(s[..., 1] + s[..., 2] >= 0, "MT", "MC"))
    return f, mode


def hashin_mode_exposures(stress, strength: StrengthProperties3D) -> Dict[str, np.ndarray]:
    """Hashin (1980, 3D) exposure of each failure mode.

    Parameters
    ----------
    stress : array_like, shape (..., 6)
        Stresses in material axes, Voigt order ``[s1, s2, s3, t23, t13, t12]``, in Pa.
    strength : StrengthProperties3D or MaterialStrength
        Ply strengths in Pa.

    Returns
    -------
    dict of str to numpy.ndarray, shape (...)
        ``"FT"``, ``"FC"``, ``"MT"`` and ``"MC"``, the modes ``hashin_exposure`` names. A
        mode is 0 where the sign of its stress makes it inactive (``s1`` for the fibre
        modes, ``s2 + s3`` for the matrix modes); the largest is ``hashin_exposure``.

    Raises
    ------
    ValueError
        If the last axis of ``stress`` does not have 6 components.

    Examples
    --------
    >>> from laminate_constitutive_model import StrengthProperties3D, hashin_mode_exposures
    >>> s = StrengthProperties3D(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6)
    >>> {k: float(v) for k, v in hashin_mode_exposures([-300e6, 25e6, 0, 0, 0, 0], s).items()}
    {'FT': 0.0, 'FC': 0.25, 'MT': 0.5, 'MC': 0.0}
    """
    st, _, _ = _resolve(strength)
    s1, s2, s3, t23, t13, t12 = np.moveaxis(_stress(stress), -1, 0)
    long_shear = (t12 / st.S12) ** 2 + (t13 / st.S13) ** 2
    sn = s2 + s3
    trans_shear = (t23**2 - s2 * s3) / st.S23**2
    tension = np.sqrt(np.maximum((sn / st.Yt) ** 2 + trans_shear + long_shear, 0.0))
    a_c = (sn / (2 * st.S23)) ** 2 + trans_shear + long_shear
    b_c = ((st.Yc / (2 * st.S23)) ** 2 - 1.0) * sn / st.Yc
    return {
        "FT": np.where(s1 >= 0, np.sqrt((s1 / st.Xt) ** 2 + long_shear), 0.0),
        "FC": np.where(s1 < 0, -s1 / st.Xc, 0.0),
        "MT": np.where(sn >= 0, tension, 0.0),
        "MC": np.where(sn < 0, _quadratic_exposure(a_c, b_c), 0.0),
    }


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
    strength : StrengthProperties3D or MaterialStrength
        Ply strengths in Pa; a ``MaterialStrength`` also brings its criterion settings.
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
    strength, _, puck = _resolve(strength, puck=puck)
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
    strength : StrengthProperties3D or MaterialStrength
        Ply strengths in Pa; a ``MaterialStrength`` also brings its criterion settings.
    tsai_wu_interaction : str or float, default "tsai-wu"
        Passed to ``tsai_wu_exposure``; with a ``MaterialStrength`` the bundle's
        own setting is used, and a different value here raises ``ValueError``.
    puck : PuckParameters, optional
        Passed to ``puck_exposure``; with a ``MaterialStrength`` the bundle's
        own setting is used, and a different value here raises ``ValueError``.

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
        If the last axis of ``stress`` does not have 6 components, or a keyword
        conflicts with a ``MaterialStrength``'s own setting.

    Examples
    --------
    >>> from laminate_constitutive_model import StrengthProperties3D, ply_exposures
    >>> s = StrengthProperties3D(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6)
    >>> out = ply_exposures([[0, 25e6, 0, 0, 0, 0]], s)
    >>> out["exposure"], out["margin"]
    (array([0.5]), array([1.]))
    """
    strength, tsai_wu_interaction, puck = _resolve(strength, tsai_wu_interaction, puck)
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
GRADIENT_CRITERIA = ("max_stress", "tsai_wu", "hashin", "puck")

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
    strength : StrengthProperties3D or MaterialStrength
        Ply strengths in Pa; a ``MaterialStrength`` also brings its criterion settings.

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
    strength, _, _ = _resolve(strength)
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


def max_strain_exposure_gradient(stress, strength: StrengthProperties3D, elastic: ElasticMaterial3D,
                                 through_thickness: bool = False) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Maximum-strain exposure, its gradient with respect to the stress, and the mode.

    The gradient is that of the governing strain ratio: its row of the compliance over
    the allowable strain. Through the Poisson terms it has more than one non-zero
    component. It jumps where the governing strain or its sign changes.

    Parameters
    ----------
    stress : array_like, shape (..., 6)
        Stresses in material axes, Voigt order ``[s1, s2, s3, t23, t13, t12]``, in Pa.
    strength : StrengthProperties3D or MaterialStrength
        Ply strengths in Pa.
    elastic : ElasticMaterial3D
        The ply's elastic law, such as ``MaterialCard.elastic``.
    through_thickness : bool, optional
        As in ``max_strain_exposure``. Default False.

    Returns
    -------
    exposure : numpy.ndarray, shape (...)
        As ``max_strain_exposure``. Dimensionless.
    gradient : numpy.ndarray, shape (..., 6)
        ``d exposure / d stress`` in 1/Pa; zero for a zero stress state.
    mode : numpy.ndarray of str, shape (...)
        As ``max_strain_exposure``.

    Raises
    ------
    ValueError
        If the last axis of ``stress`` does not have 6 components.
    TypeError
        If ``elastic`` has no compliance matrix.

    Examples
    --------
    >>> from laminate_constitutive_model import create_default_library, max_strain_exposure_gradient
    >>> card = create_default_library().get("T300/5208")
    >>> f, g, mode = max_strain_exposure_gradient([0, 0, 0, 0, 0, -34e6], card.strength, card.elastic)
    >>> float(f), float(g[5] * 68e6), str(mode)
    (0.5, -1.0, 'g12')
    """
    M = equivalent_stress_matrix(elastic, through_thickness)
    f, g, mode = max_stress_exposure_gradient(_stress(stress) @ M.T, strength)
    return f, g @ M, _strain_mode(mode)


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
    strength : StrengthProperties3D or MaterialStrength
        Ply strengths in Pa; a ``MaterialStrength`` also brings its criterion settings.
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
    strength, interaction, _ = _resolve(strength, interaction)
    s = _stress(stress)
    F, FF = tsai_wu_coefficients(strength, interaction)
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
                           tsai_wu_interaction: Union[str, float] = "tsai-wu",
                           puck: PuckParameters = PuckParameters()) -> Dict[str, np.ndarray]:
    """Exposures and their stress gradients for an array of stress states.

    The gradient ``d f / d stress`` is the ply-level half of a design sensitivity: a
    section or shell model supplies ``d stress / d p`` and forms
    ``d f / d p = gradient . d stress / d p``. Like the exposures, the gradients are
    vectorised over any leading shape.

    Parameters
    ----------
    stress : array_like, shape (..., 6)
        Stresses in material axes, Voigt order ``[s1, s2, s3, t23, t13, t12]``, in Pa.
    strength : StrengthProperties3D or MaterialStrength
        Ply strengths in Pa; a ``MaterialStrength`` also brings its criterion settings.
    criteria : sequence of str, default ``GRADIENT_CRITERIA``
        Which criteria to evaluate, from ``GRADIENT_CRITERIA``.
    tsai_wu_interaction : str or float, default "tsai-wu"
        Passed to ``tsai_wu_exposure_gradient``; with a ``MaterialStrength`` the bundle's
        own setting is used, and a different value here raises ``ValueError``.
    puck : PuckParameters, optional
        Passed to ``puck_exposure_gradient``; with a ``MaterialStrength`` the bundle's
        own setting is used, and a different value here raises ``ValueError``.

    Returns
    -------
    dict of str to numpy.ndarray
        For each criterion ``c``: ``c`` (the exposure, shape ``(...)``) and
        ``c + "_gradient"`` (shape ``(..., 6)``, 1/Pa). For ``"max_stress"``,
        ``"hashin"`` and ``"puck"`` also ``c + "_mode"`` and ``c + "_mode_gap"``, the
        relative distance, in exposure, to the nearest switch of the governing
        component, mode, stress sign or (Puck) fracture plane: 0 at a switch, where
        the gradient jumps, and infinite for a zero state. For max stress it is
        ``(f - f_2) / f`` with ``f_2`` the runner-up component ratio. For ``"puck"``
        also ``"puck_angle"``, the refined fracture-plane angle in degrees.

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
    strength, tsai_wu_interaction, puck = _resolve(strength, tsai_wu_interaction, puck)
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
    if "hashin" in criteria:
        f, g, mode, gap = _hashin_gradient(s, strength)
        out["hashin"], out["hashin_gradient"], out["hashin_mode"], out["hashin_mode_gap"] = f, g, mode, gap
    if "puck" in criteria:
        f, g, mode, angle, gap = _puck_gradient(s, strength, puck)
        out["puck"], out["puck_gradient"], out["puck_mode"], out["puck_angle"] = f, g, mode, angle
        out["puck_mode_gap"] = gap
    return out


def _relative(x, f) -> np.ndarray:
    """``x / f`` where ``f > 0``, else infinite."""
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(f > 0, np.abs(x) / np.where(f > 0, f, 1.0), np.inf)


def _hashin_gradient(s: np.ndarray, st: StrengthProperties3D):
    """Hashin exposure, gradient, mode and mode gap (see ``hashin_exposure_gradient``)."""
    f, mode = hashin_exposure(s, st)
    s1, s2, s3, t23, t13, t12 = np.moveaxis(s, -1, 0)
    zero = np.zeros_like(s1)
    # d(long_shear): long_shear = (t12/S12)^2 + (t13/S13)^2
    d_long = np.stack([zero, zero, zero, zero, 2 * t13 / st.S13**2, 2 * t12 / st.S12**2], -1)
    # fibre tension sqrt((s1/Xt)^2 + long_shear); fibre compression -s1/Xc
    long_shear = (t12 / st.S12) ** 2 + (t13 / st.S13) ** 2
    ft = np.sqrt((s1 / st.Xt) ** 2 + long_shear)
    d_ft_sq = d_long + np.stack([2 * s1 / st.Xt**2, zero, zero, zero, zero, zero], -1)
    g_ft = np.where((ft > 0)[..., None], d_ft_sq / (2 * np.where(ft > 0, ft, 1.0))[..., None], 0.0)
    g_fc = np.zeros(s.shape)
    g_fc[..., 0] = -1.0 / st.Xc
    fibre = np.where(s1 >= 0, ft, -s1 / st.Xc)
    g_fibre = np.where((s1 >= 0)[..., None], g_ft, g_fc)
    # matrix: sn = s2 + s3, trans_shear = (t23^2 - s2 s3) / S23^2
    sn = s2 + s3
    d_trans = np.stack([zero, -s3 / st.S23**2, -s2 / st.S23**2, 2 * t23 / st.S23**2, zero, zero], -1)
    d_sn = np.zeros(s.shape)
    d_sn[..., 1:3] = 1.0
    q = (sn / st.Yt) ** 2 + (t23**2 - s2 * s3) / st.S23**2 + long_shear
    mt = np.sqrt(np.maximum(q, 0.0))
    d_q = (2 * sn / st.Yt**2)[..., None] * d_sn + d_trans + d_long
    g_mt = np.where((mt > 0)[..., None], d_q / (2 * np.where(mt > 0, mt, 1.0))[..., None], 0.0)
    a_c = (sn / (2 * st.S23)) ** 2 + (t23**2 - s2 * s3) / st.S23**2 + long_shear
    c_b = ((st.Yc / (2 * st.S23)) ** 2 - 1.0) / st.Yc
    b_c = c_b * sn
    mc = _quadratic_exposure(a_c, b_c)
    d_a = (sn / (2 * st.S23**2))[..., None] * d_sn + d_trans + d_long
    d_a = np.where((a_c > 0)[..., None], d_a, 0.0)
    g_mc = _quadratic_exposure_gradient(mc, b_c, d_a, c_b * d_sn)
    matrix = np.where(sn >= 0, mt, mc)
    g_matrix = np.where((sn >= 0)[..., None], g_mt, g_mc)
    fibre_governs = fibre >= matrix
    g = np.where(fibre_governs[..., None], g_fibre, g_matrix)
    # switches: fibre <-> matrix, the sign of s1 (the fibre value jumps there) and the
    # sign of sn (the matrix gradient kinks there)
    gap = np.minimum(_relative(fibre - matrix, f),
                     np.where(fibre_governs, _relative(s1 / np.where(s1 >= 0, st.Xt, st.Xc), f),
                              _relative(sn / np.where(sn >= 0, st.Yt, st.Yc), f)))
    return f, g, mode, gap


def hashin_exposure_gradient(stress, strength: StrengthProperties3D
                             ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Hashin (1980, 3D) exposure, its gradient with respect to the stress, and the mode.

    The gradient is that of the governing mode, each in closed form: the fibre and
    matrix tension modes are square roots of quadratics, and matrix compression is
    differentiated implicitly like Tsai-Wu. It is exact within a mode; it jumps where
    the governing mode changes, where ``s1`` changes sign (the fibre exposure itself
    jumps there when the longitudinal shear is non-zero) and where ``s2 + s3`` changes
    sign. ``ply_exposure_gradients`` reports the distance to these switches
    (``"hashin_mode_gap"``).

    Parameters
    ----------
    stress : array_like, shape (..., 6)
        Stresses in material axes, Voigt order ``[s1, s2, s3, t23, t13, t12]``, in Pa.
    strength : StrengthProperties3D or MaterialStrength
        Ply strengths in Pa; a ``MaterialStrength`` also brings its criterion settings.

    Returns
    -------
    exposure : numpy.ndarray, shape (...)
        As ``hashin_exposure``. Dimensionless.
    gradient : numpy.ndarray, shape (..., 6)
        ``d exposure / d stress`` in 1/Pa; zero for a zero stress state.
    mode : numpy.ndarray of str, shape (...)
        As ``hashin_exposure``.

    Raises
    ------
    ValueError
        If the last axis of ``stress`` does not have 6 components.

    Examples
    --------
    >>> from laminate_constitutive_model import StrengthProperties3D, hashin_exposure_gradient
    >>> s = StrengthProperties3D(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6)
    >>> f, g, mode = hashin_exposure_gradient([-600e6, 0, 0, 0, 0, 0], s)
    >>> float(f), float(g[0] * 1.2e9), str(mode)
    (0.5, -1.0, 'FC')
    """
    strength, _, _ = _resolve(strength)
    f, g, mode, _ = _hashin_gradient(_stress(stress), strength)
    return f, g, mode


def _puck_iff_gradient(s2, s3, t23, t13, t12, strength, puck: PuckParameters, theta):
    """Puck's inter-fibre exposure at a fixed plane ``theta`` and its stress gradient."""
    c, sn_ = np.cos(theta), np.sin(theta)
    sig_n = s2 * c * c + s3 * sn_ * sn_ + 2 * t23 * sn_ * c
    tau_nt = (s3 - s2) * sn_ * c + t23 * (c * c - sn_ * sn_)
    tau_n1 = t13 * sn_ + t12 * c
    z = np.zeros_like(c)
    d_sig = np.stack([z, c * c, sn_ * sn_, 2 * sn_ * c, z, z], -1)
    d_nt = np.stack([z, -sn_ * c, sn_ * c, c * c - sn_ * sn_, z, z], -1)
    d_n1 = np.stack([z, z, z, z, sn_, c], -1)
    RTp, RTT, RTL = strength.Yt, puck.R_TT(strength), strength.S12
    A, B = tau_nt**2, tau_n1**2
    shear2 = A + B
    pos = shear2 > 0
    safe2 = np.where(pos, shear2, 1.0)
    cos2 = np.where(pos, A / safe2, 0.0)
    sin2 = np.where(pos, B / safe2, 1.0)
    # d cos2 / d tau_nt and d tau_n1; sin2 = 1 - cos2
    dc_nt = np.where(pos, 2 * tau_nt * B / safe2**2, 0.0)
    dc_n1 = np.where(pos, -2 * tau_n1 * A / safe2**2, 0.0)
    tension = sig_n >= 0
    alpha = puck.p_TT / RTT
    beta = np.where(tension, puck.p_TL_t, puck.p_TL_c) / RTL
    p = alpha * cos2 + beta * sin2
    dp_nt, dp_n1 = (alpha - beta) * dc_nt, (alpha - beta) * dc_n1
    k = np.where(tension, 1.0 / RTp - p, p)  # coefficient of sig_n under the root
    W = np.sqrt((k * sig_n) ** 2 + (tau_nt / RTT) ** 2 + (tau_n1 / RTL) ** 2)
    f = W + p * sig_n
    safeW = np.where(W > 0, W, 1.0)
    df_dsig = k * k * sig_n / safeW + p
    dk_dp = np.where(tension, -1.0, 1.0)
    df_dp = k * dk_dp * sig_n**2 / safeW + sig_n
    df_dnt = tau_nt / (RTT**2 * safeW) + df_dp * dp_nt
    df_dn1 = tau_n1 / (RTL**2 * safeW) + df_dp * dp_n1
    g = df_dsig[..., None] * d_sig + df_dnt[..., None] * d_nt + df_dn1[..., None] * d_n1
    return f, np.where((W > 0)[..., None], g, 0.0), sig_n


def _puck_refine(s2, s3, t23, t13, t12, strength, puck, theta, iterations=4, h=1e-4):
    """Newton steps on ``d f_IFF / d theta = 0`` from the grid-and-parabola angle."""
    for _ in range(iterations):
        f0 = _puck_iff(s2, s3, t23, t13, t12, strength, puck, theta)
        fp = _puck_iff(s2, s3, t23, t13, t12, strength, puck, theta + h)
        fm = _puck_iff(s2, s3, t23, t13, t12, strength, puck, theta - h)
        d1, d2 = (fp - fm) / (2 * h), (fp - 2 * f0 + fm) / h**2
        with np.errstate(invalid="ignore", divide="ignore"):
            step = np.where(d2 < 0, -d1 / d2, 0.0)
        step = np.clip(step, -np.radians(1.0), np.radians(1.0))
        new = theta + step
        better = _puck_iff(s2, s3, t23, t13, t12, strength, puck, new) >= f0
        theta = np.where(better, new, theta)
    return theta


def _puck_gradient(s: np.ndarray, strength: StrengthProperties3D, puck: PuckParameters):
    """Puck exposure, gradient, mode, angle and mode gap (see ``puck_exposure_gradient``)."""
    _, _, angle0 = puck_exposure(s, strength, puck)
    s1, s2, s3, t23, t13, t12 = np.moveaxis(s, -1, 0)
    theta = _puck_refine(s2, s3, t23, t13, t12, strength, puck, np.radians(angle0))
    iff, g_iff, sig_n = _puck_iff_gradient(s2, s3, t23, t13, t12, strength, puck, theta)
    ff = np.where(s1 >= 0, s1 / strength.Xt, -s1 / strength.Xc)
    g_ff = np.zeros(s.shape)
    g_ff[..., 0] = np.where(s1 >= 0, 1.0 / strength.Xt, -1.0 / strength.Xc)
    f = np.maximum(ff, iff)
    ff_governs = ff >= iff
    g = np.where(ff_governs[..., None], np.where((f > 0)[..., None], g_ff, 0.0), g_iff)
    iff_mode = np.where(sig_n >= 0, "IFF-A", np.where(np.abs(np.degrees(theta)) < 0.5, "IFF-B", "IFF-C"))
    mode = np.where(ff_governs, np.where(s1 >= 0, "FFT", "FFC"), iff_mode)
    # switches: FF <-> IFF, the sign of the action-plane normal stress, and a second
    # action plane overtaking the first (the two best local maxima of the grid search)
    f_all = _puck_iff(s2[..., None], s3[..., None], t23[..., None], t13[..., None], t12[..., None],
                      strength, puck, _THETA)
    peak = (f_all >= np.roll(f_all, 1, -1)) & (f_all >= np.roll(f_all, -1, -1))
    peaks = np.sort(np.where(peak, f_all, -np.inf), axis=-1)
    second = np.where(np.isfinite(peaks[..., -2]), peaks[..., -2], -np.inf)
    plane_gap = np.where(np.isfinite(second), _relative(iff - second, f), np.inf)
    R = np.where(sig_n >= 0, strength.Yt, strength.Yc)
    iff_gap = np.minimum(_relative(sig_n / R, f), plane_gap)
    gap = np.minimum(_relative(ff - iff, f), np.where(ff_governs, np.inf, iff_gap))
    return f, g, mode, np.degrees(theta), gap


def puck_exposure_gradient(stress, strength: StrengthProperties3D, puck: PuckParameters = PuckParameters()
                           ) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Puck exposure, its gradient with respect to the stress, the mode and the angle.

    The inter-fibre exposure is a maximum over the action-plane angle, so by the
    envelope theorem its gradient is the partial derivative at the fracture angle
    ``theta*`` with the angle held fixed, taken here in closed form. Because that
    gradient is only as good as ``theta*``, the angle of ``puck_exposure`` (a 1-degree
    search and a parabola) is first refined by Newton steps on
    ``d f / d theta = 0``. The exposure returned is evaluated at the refined angle, so
    it can exceed ``puck_exposure``'s by a small amount (below 1e-6 relative in the
    tests). Without the refinement the gradient would be off by about 2e-4 relative;
    with it, it matches central differences to about 1e-8.

    The gradient jumps where fibre and inter-fibre failure swap, where the normal
    stress on the fracture plane changes sign, and where another action plane takes
    over; ``ply_exposure_gradients`` reports the distance to these
    (``"puck_mode_gap"``).

    Parameters
    ----------
    stress : array_like, shape (..., 6)
        Stresses in material axes, Voigt order ``[s1, s2, s3, t23, t13, t12]``, in Pa.
    strength : StrengthProperties3D or MaterialStrength
        Ply strengths in Pa; a ``MaterialStrength`` also brings its criterion settings.
    puck : PuckParameters, optional
        The inclination parameters; glass-epoxy defaults.

    Returns
    -------
    exposure : numpy.ndarray, shape (...)
        The larger of the fibre and inter-fibre exposures. Dimensionless.
    gradient : numpy.ndarray, shape (..., 6)
        ``d exposure / d stress`` in 1/Pa; zero for a zero stress state.
    mode : numpy.ndarray of str, shape (...)
        As ``puck_exposure``.
    angle : numpy.ndarray, shape (...)
        The refined fracture-plane angle in degrees.

    Raises
    ------
    ValueError
        If the last axis of ``stress`` does not have 6 components.

    Examples
    --------
    >>> from laminate_constitutive_model import StrengthProperties3D, puck_exposure_gradient
    >>> s = StrengthProperties3D(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6)
    >>> f, g, mode, angle = puck_exposure_gradient([0, 25e6, 0, 0, 0, 0], s)
    >>> float(f), g * 1e9, str(mode), float(angle)
    (0.5, array([ 0., 20.,  0.,  0.,  0.,  0.]), 'IFF-A', 0.0)
    """
    strength, _, puck = _resolve(strength, puck=puck)
    f, g, mode, angle, _ = _puck_gradient(_stress(stress), strength, puck)
    return f, g, mode, angle
