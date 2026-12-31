"""Ply failure criteria.

Every criterion takes a stress in material axes, plane [s1, s2, t12] or 3D
Voigt [s1, s2, s3, t23, t13, t12], and a :class:`StrengthProperties3D`, and
returns a :class:`FailureResult`. An index of 1 or more means failure;
``strength_ratio`` is the factor by which the stress can grow, in proportion,
before failure [R9].
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass, field, replace
from enum import Enum
from typing import Callable, Dict, Optional, Union

import numpy as np

from ._max_strain import equivalent_stress_matrix
from ._tsai_wu import check_interaction, tsai_wu_coefficients
from .laminate_materials import MaterialCard
from .laminate_materials_3d import ElasticMaterial3D, StrengthProperties3D


class FailureMode(Enum):
    """The failure mechanism a criterion reports as governing."""
    NONE = "none"
    FIBER_TENSION = "fiber_tension"
    FIBER_COMPRESSION = "fiber_compression"
    MATRIX_TENSION = "matrix_tension"
    MATRIX_COMPRESSION = "matrix_compression"
    IN_PLANE_SHEAR = "in_plane_shear"
    TRANSVERSE_NORMAL = "transverse_normal"
    DELAMINATION = "delamination"
    INTERACTIVE = "interactive"


FAILURE_TOLERANCE = 1e-9  # indices within round-off of 1 count as failure


@dataclass(frozen=True)
class FailureResult:
    """The outcome of a failure criterion at one stress state.

    Parameters
    ----------
    criterion : str
        Name of the criterion.
    index : float
        Failure index; 1 or more means failure. For the quadratic criteria it is
        quadratic in the load; for Puck's it is the exposure, linear in the load.
    strength_ratio : float
        Factor by which the stress can be scaled before the index reaches 1;
        ``inf`` when it never does.
    mode : FailureMode
        The governing mode.
    mode_indices : dict of str to float, optional
        Index of each mode or contribution, by name.
    """
    criterion: str
    index: float
    strength_ratio: float
    mode: FailureMode
    mode_indices: Dict[str, float] = field(default_factory=dict)

    @property
    def failed(self) -> bool:
        """True when the index is within ``FAILURE_TOLERANCE`` (1e-9) of 1 or above."""
        return self.index >= 1.0 - FAILURE_TOLERANCE

    def active_modes(self) -> set:
        """Every mode whose own index has reached 1.

        Returns
        -------
        set of FailureMode
        """
        return {FailureMode(name) for name, value in self.mode_indices.items() if value >= 1.0 - FAILURE_TOLERANCE}


def _as_stress(stress) -> np.ndarray:
    s = np.asarray(stress, dtype=float).ravel()
    if s.size == 3:  # plane stress [s1, s2, t12]
        s = np.array([s[0], s[1], 0.0, 0.0, 0.0, s[2]])
    if s.size != 6:
        raise ValueError("stress must have 3 (plane) or 6 (Voigt 3D) components")
    return s


def _quadratic_ratio(index: float) -> float:
    return float("inf") if index <= 0.0 else float(1.0 / np.sqrt(index))


def _mode_from_matrix_sign(s2: float) -> FailureMode:
    return FailureMode.MATRIX_TENSION if s2 >= 0.0 else FailureMode.MATRIX_COMPRESSION


class FailureCriterion(ABC):
    """Interface of a ply failure criterion.

    Subclass it, set ``name`` and implement :meth:`evaluate`; register the class
    with :func:`register_criterion` to create it by name.
    """
    name: str = "criterion"

    @abstractmethod
    def evaluate(self, stress, strength: StrengthProperties3D) -> FailureResult:
        """Evaluate the criterion at one stress state.

        Parameters
        ----------
        stress : array_like
            Stress in material axes: plane [s1, s2, t12] or 3D Voigt
            [s1, s2, s3, t23, t13, t12] [Pa].
        strength : StrengthProperties3D
            Ply strengths.

        Returns
        -------
        FailureResult

        Raises
        ------
        ValueError
            If ``stress`` has other than 3 or 6 components.
        """

    def for_material(self, material: MaterialCard) -> FailureCriterion:
        """The criterion to use for a ply of this material.

        :func:`first_ply_failure` calls it for every ply. The base class returns the
        criterion itself; override it when the criterion needs more of the ply than its
        strengths, as :class:`MaximumStrainCriterion` needs the elastic constants.

        Parameters
        ----------
        material : MaterialCard
            The ply's material.

        Returns
        -------
        FailureCriterion
        """
        return self

    def __repr__(self) -> str:
        return f"{type(self).__name__}()"


class MaximumStressCriterion(FailureCriterion):
    """Maximum stress criterion, non-interactive, in all six components.

    The index is the largest of ``s1 / Xt``, ``-s1 / Xc``, ``s2 / Yt``, ``-s2 / Yc``,
    ``s3 / Zt`` or ``-s3 / Zc``, ``|t12| / S12`` and ``max(|t13| / S13, |t23| / S23)``;
    it is linear in the load [R9].
    """

    name = "MaxStress"

    def evaluate(self, stress, strength):
        """Evaluate the criterion at one stress state.

        Parameters
        ----------
        stress : array_like
            Stress in material axes: plane [s1, s2, t12] or 3D Voigt
            [s1, s2, s3, t23, t13, t12] [Pa].
        strength : StrengthProperties3D
            Ply strengths.

        Returns
        -------
        FailureResult

        Raises
        ------
        ValueError
            If ``stress`` has other than 3 or 6 components.
        """
        s1, s2, s3, t23, t13, t12 = _as_stress(stress)
        ratios = {
            FailureMode.FIBER_TENSION.value: max(s1, 0.0) / strength.Xt,
            FailureMode.FIBER_COMPRESSION.value: max(-s1, 0.0) / strength.Xc,
            FailureMode.MATRIX_TENSION.value: max(s2, 0.0) / strength.Yt,
            FailureMode.MATRIX_COMPRESSION.value: max(-s2, 0.0) / strength.Yc,
            FailureMode.TRANSVERSE_NORMAL.value: max(s3 / strength.Zt, -s3 / strength.Zc, 0.0),
            FailureMode.IN_PLANE_SHEAR.value: abs(t12) / strength.S12,
            FailureMode.DELAMINATION.value: max(abs(t13) / strength.S13, abs(t23) / strength.S23),
        }
        mode_name = max(ratios, key=lambda k: ratios[k])
        index = ratios[mode_name]
        mode = FailureMode(mode_name) if index > 0.0 else FailureMode.NONE
        ratio = float("inf") if index == 0.0 else 1.0 / index
        return FailureResult(self.name, float(index), ratio, mode, ratios)


class MaximumStrainCriterion(FailureCriterion):
    """Maximum strain criterion, non-interactive: each strain against its allowable.

    The strains are those the stress causes, ``e = S s`` with ``S`` the ply's
    compliance, so a free thermal or moisture strain does not count. The allowables
    are strength / modulus, ``Xt / E1``, ``Yc / E2``, ``S12 / G12`` and so on, which
    takes the ply as linear elastic to failure. For measured allowables, pass strengths
    of modulus times allowable. The index is linear in the load [R9].

    Parameters
    ----------
    elastic : ElasticMaterial3D, optional
        The ply's elastic law, such as ``MaterialCard.elastic``. Without it the
        criterion takes the constants of each ply in :func:`first_ply_failure`, and
        :meth:`evaluate` needs :meth:`for_material` first.
    through_thickness : bool, optional
        Also check e33 against ``Zt / E3`` and ``Zc / E3``. Default False, the usual
        in-plane criterion: in plane stress e33 is a Poisson strain, and checking it
        would fail a ply in transverse compression well below ``Yc``. Set it when
        s33 matters: by default s33 counts only through the Poisson strains it causes.

    Raises
    ------
    TypeError
        If ``elastic`` has no compliance matrix.

    Examples
    --------
    >>> from laminate_constitutive_model import MaximumStrainCriterion, create_default_library
    >>> card = create_default_library().get("T300/5208")
    >>> criterion = MaximumStrainCriterion(card.elastic)
    >>> criterion.evaluate([0.0, 20e6, 0.0], card.strength).index
    0.5
    """

    name = "MaxStrain"

    def __init__(self, elastic: Optional[ElasticMaterial3D] = None, through_thickness: bool = False):
        self.elastic = elastic
        self.through_thickness = bool(through_thickness)
        self._matrix = None if elastic is None else equivalent_stress_matrix(elastic, self.through_thickness)

    def for_material(self, material: MaterialCard) -> FailureCriterion:
        """This criterion with the material's elastic constants, unless it already has its own.

        Parameters
        ----------
        material : MaterialCard
            The ply's material.

        Returns
        -------
        FailureCriterion
        """
        if self.elastic is not None:
            return self
        return MaximumStrainCriterion(material.elastic, self.through_thickness)

    def evaluate(self, stress, strength):
        """Evaluate the criterion at one stress state.

        Parameters
        ----------
        stress : array_like
            Stress in material axes: plane [s1, s2, t12] or 3D Voigt
            [s1, s2, s3, t23, t13, t12] [Pa].
        strength : StrengthProperties3D
            Ply strengths; each allowable strain is the strength over the modulus.

        Returns
        -------
        FailureResult

        Raises
        ------
        ValueError
            If ``stress`` has other than 3 or 6 components, or the criterion has no
            elastic constants.
        """
        s = _as_stress(stress)
        if self._matrix is None:
            raise ValueError("MaximumStrainCriterion needs the ply's elastic constants: build it with "
                             "MaximumStrainCriterion(card.elastic) or call for_material(card)")
        return replace(MaximumStressCriterion().evaluate(self._matrix @ s, strength), criterion=self.name)

    def __repr__(self) -> str:
        return f"MaximumStrainCriterion({self.elastic!r}, through_thickness={self.through_thickness})"


class TsaiHillCriterion(FailureCriterion):
    """Tsai-Hill criterion: Hill's orthotropic quadratic form with sign-dependent strengths.

    The normal-stress coefficients assume transverse isotropy (through-thickness
    strength equal to the governing transverse strength Y), which keeps the failure
    surface closed for any strengths::

        index = (s1^2 - s1 s2 - s1 s3) / X^2 + (s2^2 + s3^2) / Y^2
                - (2 / Y^2 - 1 / X^2) s2 s3
                + (t23 / S23)^2 + (t13 / S13)^2 + (t12 / S12)^2

    with X = Xt or Xc by the sign of s1 and Y = Yt or Yc by the sign of s2 + s3. In
    plane stress this is (s1 / X)^2 - s1 s2 / X^2 + (s2 / Y)^2 + (t12 / S12)^2 [R9].
    """

    name = "TsaiHill"

    def evaluate(self, stress, strength):
        """Evaluate the criterion at one stress state.

        Parameters
        ----------
        stress : array_like
            Stress in material axes: plane [s1, s2, t12] or 3D Voigt
            [s1, s2, s3, t23, t13, t12] [Pa].
        strength : StrengthProperties3D
            Ply strengths.

        Returns
        -------
        FailureResult

        Raises
        ------
        ValueError
            If ``stress`` has other than 3 or 6 components.
        """
        s1, s2, s3, t23, t13, t12 = _as_stress(stress)
        X = strength.Xt if s1 >= 0.0 else strength.Xc
        Y = strength.Yt if s2 + s3 >= 0.0 else strength.Yc
        H = G = 0.5 / X**2
        F = 1.0 / Y**2 - 0.5 / X**2
        index = (
            F * (s2 - s3) ** 2
            + G * (s3 - s1) ** 2
            + H * (s1 - s2) ** 2
            + (t23 / strength.S23) ** 2
            + (t13 / strength.S13) ** 2
            + (t12 / strength.S12) ** 2
        )
        contributions = {
            "fiber": (s1 / X) ** 2,
            "matrix": (s2 / Y) ** 2,
            "shear": (t12 / strength.S12) ** 2,
            "interlaminar": (t13 / strength.S13) ** 2 + (t23 / strength.S23) ** 2,
        }
        mode = FailureMode.INTERACTIVE if index > 0.0 else FailureMode.NONE
        return FailureResult(self.name, float(index), _quadratic_ratio(index), mode, contributions)


class TsaiWuCriterion(FailureCriterion):
    """Tsai-Wu tensor polynomial criterion, F_i s_i + F_ij s_i s_j = 1.

    The linear and diagonal terms follow from the uniaxial strengths; the normal
    interaction terms F12, F13 and F23 are set by ``interaction`` [R9]:

    * ``"tsai-wu"`` (default): F_ij = -1/2 sqrt(F_ii F_jj), the textbook form
      (F12* = -1/2), for every pair of normal stresses.
    * ``"hoffman"``: F12 = -1 / (2 Xt Xc) in plane stress; in 3D the Hoffman
      values F12 = -C3, F13 = -C2, F23 = -C1, from C2 + C3 = 1 / (Xt Xc),
      C1 + C3 = 1 / (Yt Yc) and C1 + C2 = 1 / (Zt Zc).
    * a number f*: F_ij = f* sqrt(F_ii F_jj) for every pair.

    ``"hoffman"`` with Zt, Zc unlike Yt, Yc, or f* < -1/2 in 3D, can give an open failure
    surface. Where the quadratic term is then negative it is taken as zero in
    ``strength_ratio``, which is conservative [R9, Section 6].

    Parameters
    ----------
    interaction : {"tsai-wu", "hoffman"} or float, optional
        The interaction terms. A number must lie in (-1, 1). Default
        ``"tsai-wu"``.

    Raises
    ------
    ValueError
        If ``interaction`` is another string, or a number outside (-1, 1).
    """

    name = "TsaiWu"

    def __init__(self, interaction: Union[str, float] = "tsai-wu"):
        check_interaction(interaction)
        self.interaction = interaction

    def coefficients(self, strength: StrengthProperties3D):
        """The linear and quadratic strength tensors.

        Parameters
        ----------
        strength : StrengthProperties3D
            Ply strengths.

        Returns
        -------
        F : numpy.ndarray
            Shape (6,), linear coefficients [1/Pa].
        FF : numpy.ndarray
            Shape (6, 6), quadratic coefficients [1/Pa^2].
        """
        return tsai_wu_coefficients(strength, self.interaction)

    def evaluate(self, stress, strength):
        """Evaluate the criterion at one stress state.

        Parameters
        ----------
        stress : array_like
            Stress in material axes: plane [s1, s2, t12] or 3D Voigt
            [s1, s2, s3, t23, t13, t12] [Pa].
        strength : StrengthProperties3D
            Ply strengths.

        Returns
        -------
        FailureResult

        Raises
        ------
        ValueError
            If ``stress`` has other than 3 or 6 components.
        """
        s = _as_stress(stress)
        F, FF = self.coefficients(strength)
        a = float(s @ FF @ s)
        b = float(F @ s)
        index = a + b
        if a > 0.0:
            ratio = (-b + np.sqrt(b * b + 4.0 * a)) / (2.0 * a)
        elif b > 0.0:
            ratio = 1.0 / b
        else:
            ratio = float("inf")
        contributions = {
            "fiber": F[0] * s[0] + FF[0, 0] * s[0] ** 2,
            "matrix": F[1] * s[1] + FF[1, 1] * s[1] ** 2,
            "shear": FF[5, 5] * s[5] ** 2,
            "interlaminar": FF[3, 3] * s[3] ** 2 + FF[4, 4] * s[4] ** 2,
        }
        mode = FailureMode.INTERACTIVE if index > 0.0 else FailureMode.NONE
        return FailureResult(self.name, float(index), float(ratio), mode, contributions)


class HashinCriterion(FailureCriterion):
    """Hashin's (1980) criterion, with separate fibre and matrix modes.

    ``variant="2d"`` uses the plane-stress fibre and matrix, tension and
    compression modes. ``variant="3d"`` uses the full 3D fibre and matrix modes and
    adds a quadratic interlaminar mode (s3 / Z)^2 + (t13 / S13)^2 + (t23 / S23)^2.
    Mode indices are quadratic; ``strength_ratio`` is the proportional-loading
    reserve of the governing mode [R9].

    Parameters
    ----------
    variant : {"3d", "2d"}, optional
        Default ``"3d"``.

    Raises
    ------
    ValueError
        If ``variant`` is neither.
    """

    def __init__(self, variant: str = "3d"):
        if variant not in ("2d", "3d"):
            raise ValueError("variant must be '2d' or '3d'")
        self.variant = variant
        self.name = f"Hashin{variant.upper()}"

    def _modes_2d(self, s, st) -> Dict[str, float]:
        s1, s2, _, _, _, t12 = s
        modes = {}
        if s1 >= 0.0:
            modes[FailureMode.FIBER_TENSION.value] = (s1 / st.Xt) ** 2 + (t12 / st.S12) ** 2
        else:
            modes[FailureMode.FIBER_COMPRESSION.value] = (s1 / st.Xc) ** 2
        if s2 >= 0.0:
            modes[FailureMode.MATRIX_TENSION.value] = (s2 / st.Yt) ** 2 + (t12 / st.S12) ** 2
        else:
            modes[FailureMode.MATRIX_COMPRESSION.value] = (
                (s2 / (2.0 * st.S23)) ** 2
                + ((st.Yc / (2.0 * st.S23)) ** 2 - 1.0) * s2 / st.Yc
                + (t12 / st.S12) ** 2
            )
        return modes

    def _modes_3d(self, s, st) -> Dict[str, float]:
        s1, s2, s3, t23, t13, t12 = s
        modes = {}
        long_shear = (t12 / st.S12) ** 2 + (t13 / st.S13) ** 2
        if s1 >= 0.0:
            modes[FailureMode.FIBER_TENSION.value] = (s1 / st.Xt) ** 2 + long_shear
        else:
            modes[FailureMode.FIBER_COMPRESSION.value] = (s1 / st.Xc) ** 2
        s23 = s2 + s3
        trans_shear = (t23**2 - s2 * s3) / st.S23**2
        if s23 >= 0.0:
            modes[FailureMode.MATRIX_TENSION.value] = (s23 / st.Yt) ** 2 + trans_shear + long_shear
        else:
            modes[FailureMode.MATRIX_COMPRESSION.value] = (
                ((st.Yc / (2.0 * st.S23)) ** 2 - 1.0) * s23 / st.Yc
                + s23**2 / (4.0 * st.S23**2)
                + trans_shear
                + long_shear
            )
        Z = st.Zt if s3 >= 0.0 else st.Zc
        modes[FailureMode.DELAMINATION.value] = (s3 / Z) ** 2 + (t13 / st.S13) ** 2 + (t23 / st.S23) ** 2
        return modes

    def evaluate(self, stress, strength):
        """Evaluate the criterion at one stress state.

        Parameters
        ----------
        stress : array_like
            Stress in material axes: plane [s1, s2, t12] or 3D Voigt
            [s1, s2, s3, t23, t13, t12] [Pa].
        strength : StrengthProperties3D
            Ply strengths.

        Returns
        -------
        FailureResult

        Raises
        ------
        ValueError
            If ``stress`` has other than 3 or 6 components.
        """
        s = _as_stress(stress)
        modes = self._modes_2d(s, strength) if self.variant == "2d" else self._modes_3d(s, strength)
        mode_name = max(modes, key=lambda k: modes[k])
        index = float(modes[mode_name])
        mode = FailureMode(mode_name) if index > 0.0 else FailureMode.NONE
        # Solved even when no index is positive: the matrix-compression index has a
        # negative linear term, so it is below zero under light transverse
        # compression although the load factor to failure is finite (FC-001).
        ratio = self._strength_ratio(s, strength, mode_name)
        return FailureResult(self.name, index, ratio, mode, {k: float(v) for k, v in modes.items()})

    def _strength_ratio(self, s, strength, mode_name) -> float:
        """Smallest load factor at which any mode reaches 1, solving each mode's quadratic."""
        best = float("inf")
        evaluator = self._modes_2d if self.variant == "2d" else self._modes_3d
        m1 = evaluator(s, strength)
        m2 = evaluator(2.0 * s, strength)
        for name in m1:
            if name not in m2:
                continue
            # index(lambda) = a lambda^2 + b lambda, fitted exactly from lambda = 1 and 2.
            a = 0.5 * (m2[name] - 2.0 * m1[name])
            b = m1[name] - a
            if abs(a) < 1e-300:
                lam = 1.0 / b if b > 0.0 else float("inf")
            else:
                disc = b * b + 4.0 * a
                if disc < 0.0:
                    continue
                roots = [(-b + np.sqrt(disc)) / (2 * a), (-b - np.sqrt(disc)) / (2 * a)]
                positive = [r for r in roots if r > 0.0]
                lam = min(positive) if positive else float("inf")
            best = min(best, lam)
        return float(best)


class DelaminationOnsetCriterion(FailureCriterion):
    """Quadratic interlaminar stress criterion for delamination onset (Brewer and Lagace).

    ::

        index = (<s3>_+ / Zt)^2 + (t13 / S13)^2 + (t23 / S23)^2

    Only tensile through-thickness stress opens an interface; by default
    compression is ignored. With ``compression_factor`` > 0, compression adds
    ``compression_factor * (s3 / Zc)^2``. The through-thickness stresses should
    come from equilibrium (``interlaminar_stress``): the constitutive shell stresses have
    no s3 and, under FSDT, a poor interlaminar shear [R9].

    With ``shear_enhancement`` > 0, compression also raises both shear strengths,
    as friction would: S13 and S23 become ``S + shear_enhancement * <-s3>_+``. The
    index is then no longer quadratic in the load, and ``strength_ratio`` scales
    the compression together with the shear. Where the compression is a fixed
    clamping stress, read ``index`` instead: the shear alone can grow by
    ``1 / sqrt(index)`` when ``compression_factor`` is 0.

    Parameters
    ----------
    compression_factor : float, optional
        Weight of through-thickness compression. Default 0.
    shear_enhancement : float, optional
        Rise in interlaminar shear strength per unit of through-thickness
        compression, measured for the material. Default 0, which is conservative.
        The rise has no upper limit, so use it only within the range of compression
        that was tested.

    Raises
    ------
    ValueError
        If ``compression_factor`` is negative, or ``shear_enhancement`` is negative
        or not finite.

    Examples
    --------
    A shear stress at the strength, with and without 50 MPa of compression:

    >>> from laminate_constitutive_model import DelaminationOnsetCriterion, StrengthProperties3D
    >>> strength = StrengthProperties3D(2000e6, 1500e6, 60e6, 200e6, 90e6)
    >>> stress = [0.0, 0.0, -50e6, 0.0, 90e6, 0.0]
    >>> DelaminationOnsetCriterion().evaluate(stress, strength).index
    1.0
    >>> round(DelaminationOnsetCriterion(shear_enhancement=0.3).evaluate(stress, strength).index, 3)
    0.735
    """

    name = "delamination"

    def __init__(self, compression_factor: float = 0.0, shear_enhancement: float = 0.0):
        if compression_factor < 0.0:
            raise ValueError("compression_factor must be >= 0")
        if not 0.0 <= shear_enhancement < float("inf"):
            raise ValueError("shear_enhancement must be finite and >= 0")
        self.compression_factor = float(compression_factor)
        self.shear_enhancement = float(shear_enhancement)

    def _terms(self, s, st) -> Dict[str, float]:
        s3, t23, t13 = s[2], s[3], s[4]
        if s3 >= 0.0:
            normal = (s3 / st.Zt) ** 2
        else:
            normal = self.compression_factor * (s3 / st.Zc) ** 2
        rise = self.shear_enhancement * max(-s3, 0.0)
        shear = (t13 / (st.S13 + rise)) ** 2 + (t23 / (st.S23 + rise)) ** 2
        return {"normal": float(normal), "shear": float(shear)}

    def _strength_ratio(self, s, st, index: float) -> float:
        """Smallest load factor at which the index reaches 1."""
        rise = self.shear_enhancement * max(-s[2], 0.0)
        if rise == 0.0:
            # homogeneous quadratic: f(lambda s) = lambda^2 f(s)
            return _quadratic_ratio(index)
        # With the exposure x = 1 / lambda the condition is
        # g(x) = sum (t / (x S + rise))^2 + (normal / x)^2 = 1.
        # g is convex and falls with x, so Newton steps from the left of the root
        # rise to it without overshoot.
        shear = np.abs([s[4], s[3]])
        strength = np.array([st.S13, st.S23])
        normal = np.sqrt(self.compression_factor) * -s[2] / st.Zc
        if normal == 0.0 and np.sum((shear / rise) ** 2) <= 1.0:
            return float("inf")  # the strength grows at least as fast as the shear
        x = max(0.0, normal, *((shear - rise) / strength))
        for _ in range(100):
            resisting = x * strength + rise
            g = np.sum((shear / resisting) ** 2)
            slope = -2.0 * np.sum(shear**2 * strength / resisting**3)
            if normal > 0.0:
                g += (normal / x) ** 2
                slope -= 2.0 * normal**2 / x**3
            step = (1.0 - g) / slope
            x += step
            if step <= 1e-15 * x:
                break
        return float(1.0 / x)

    def evaluate(self, stress, strength):
        """Evaluate the criterion at one stress state.

        Parameters
        ----------
        stress : array_like
            Stress in material axes: plane [s1, s2, t12] or 3D Voigt
            [s1, s2, s3, t23, t13, t12] [Pa].
        strength : StrengthProperties3D
            Ply strengths.

        Returns
        -------
        FailureResult

        Raises
        ------
        ValueError
            If ``stress`` has other than 3 or 6 components.
        """
        s = _as_stress(stress)
        index = sum(self._terms(s, strength).values())
        mode = FailureMode.DELAMINATION if index > 0.0 else FailureMode.NONE
        return FailureResult(self.name, float(index), self._strength_ratio(s, strength, index), mode,
                             {FailureMode.DELAMINATION.value: float(index)})

    def __repr__(self) -> str:
        return (f"DelaminationOnsetCriterion(compression_factor={self.compression_factor}, "
                f"shear_enhancement={self.shear_enhancement})")


class PuckCriterion(FailureCriterion):
    """Puck's criterion (Puck and Schuermann 2002; VDI 2014).

    Fibre failure is s1 / Xt or -s1 / Xc. Inter-fibre failure is evaluated on the
    most stressed action plane parallel to the fibres, found by a search over the
    plane angle, with the inclination parameters of :class:`PuckParameters`. The
    index is the exposure, linear in the load, so strength_ratio = 1 / index;
    :func:`puck_exposure` also gives the fracture-plane angle [R9].

    Parameters
    ----------
    parameters : PuckParameters, optional
        Inclination parameters; the defaults of :class:`PuckParameters` when
        omitted.
    """

    name = "Puck"

    def __init__(self, parameters=None):
        from .laminate_ply_exposure import PuckParameters

        self.parameters = parameters if parameters is not None else PuckParameters()

    def evaluate(self, stress, strength):
        """Evaluate the criterion at one stress state.

        Parameters
        ----------
        stress : array_like
            Stress in material axes: plane [s1, s2, t12] or 3D Voigt
            [s1, s2, s3, t23, t13, t12] [Pa].
        strength : StrengthProperties3D
            Ply strengths.

        Returns
        -------
        FailureResult

        Raises
        ------
        ValueError
            If ``stress`` has other than 3 or 6 components.
        """
        from .laminate_ply_exposure import puck_exposure

        s = _as_stress(stress)
        f, mode, _ = (np.asarray(x).item() for x in puck_exposure(s, strength, self.parameters))
        fibre = s[0] / strength.Xt if s[0] >= 0.0 else -s[0] / strength.Xc
        modes = {
            "FFT": FailureMode.FIBER_TENSION,
            "FFC": FailureMode.FIBER_COMPRESSION,
            "IFF-A": FailureMode.MATRIX_TENSION,
            "IFF-B": FailureMode.MATRIX_COMPRESSION,
            "IFF-C": FailureMode.MATRIX_COMPRESSION,
        }
        governing = modes[mode] if f > 0.0 else FailureMode.NONE
        fibre_mode = FailureMode.FIBER_TENSION if s[0] >= 0.0 else FailureMode.FIBER_COMPRESSION
        indices = {fibre_mode.value: float(fibre)}
        if governing not in (FailureMode.NONE, fibre_mode):
            indices[governing.value] = float(f)
        ratio = float("inf") if f <= 0.0 else 1.0 / f
        return FailureResult(self.name, float(f), ratio, governing, indices)

    def __repr__(self) -> str:
        return f"PuckCriterion({self.parameters!r})"


CriterionFactory = Callable[[], FailureCriterion]

CRITERIA: Dict[str, CriterionFactory] = {
    "max_stress": MaximumStressCriterion,
    "max_strain": MaximumStrainCriterion,
    "tsai_hill": TsaiHillCriterion,
    "tsai_wu": TsaiWuCriterion,
    "hashin_2d": lambda: HashinCriterion("2d"),
    "hashin_3d": lambda: HashinCriterion("3d"),
    "delamination": DelaminationOnsetCriterion,
    "puck": PuckCriterion,
}


def register_criterion(name: str, factory: CriterionFactory, overwrite: bool = False) -> None:
    """Make a criterion available to :func:`create_criterion` by name.

    Parameters
    ----------
    name : str
        The name.
    factory : callable
        Any zero-argument callable that returns a :class:`FailureCriterion`,
        usually the class itself.
    overwrite : bool, optional
        Replace an existing entry. Default False.

    Raises
    ------
    TypeError
        If ``factory`` is not callable.
    KeyError
        If the name is taken and ``overwrite`` is False.
    """
    if not callable(factory):
        raise TypeError("factory must be callable")
    if name in CRITERIA and not overwrite:
        raise KeyError(f"A criterion named '{name}' is already registered; pass overwrite=True to replace it")
    CRITERIA[name] = factory


def available_criteria() -> list:
    """The registered criterion names, sorted.

    Returns
    -------
    list of str
    """
    return sorted(CRITERIA)


def create_criterion(name: str) -> FailureCriterion:
    """A new criterion from its registered name.

    The built-in names are ``"max_stress"``, ``"max_strain"``, ``"tsai_hill"``,
    ``"tsai_wu"``, ``"hashin_2d"``, ``"hashin_3d"``, ``"delamination"`` and ``"puck"``.
    ``"max_strain"`` also needs the ply's elastic constants, which
    :func:`first_ply_failure` gives it; elsewhere call its
    :meth:`~FailureCriterion.for_material` first.

    Parameters
    ----------
    name : str
        The registered name.

    Returns
    -------
    FailureCriterion

    Raises
    ------
    KeyError
        If no criterion has this name; the message lists the names that do.
    TypeError
        If the registered factory does not return a :class:`FailureCriterion`.

    Examples
    --------
    >>> from laminate_constitutive_model import create_criterion, create_default_library
    >>> strength = create_default_library().get("T300/5208").strength
    >>> create_criterion("max_stress").evaluate([750e6, 0.0, 0.0], strength).index
    0.5
    """
    try:
        factory = CRITERIA[name]
    except KeyError as exc:
        raise KeyError(f"Unknown failure criterion '{name}'. Options: {', '.join(CRITERIA)}") from exc
    criterion = factory()
    if not isinstance(criterion, FailureCriterion):
        raise TypeError(f"Factory for '{name}' returned {type(criterion).__name__}, not a FailureCriterion")
    return criterion
