"""Three-dimensional ply material property containers and tensor rotations.

``ElasticProperties3D`` holds the nine orthotropic constants; ``AnisotropicProperties3D``
holds any symmetric positive-definite 6 x 6 stiffness. Both satisfy the
:class:`ElasticMaterial3D` protocol, which is what material cards, plies and laminates
read.

Conventions used throughout the package
---------------------------------------
* Material axes: 1 = fibre direction, 2 = in-plane transverse, 3 = through-thickness.
* Voigt ordering of 3D stress / engineering-strain vectors: [11, 22, 33, 23, 13, 12].
* Rotations are about the 3 (= global z) axis by the ply angle theta (degrees),
  measured counter-clockwise from the global x axis to the fibre direction.
  ``ply_axes_3d``, ``bond_matrix_3d`` and ``rotate_stiffness_to_axes`` turn a ply into
  any other axes, such as those of a beam section.
* All quantities are unit-agnostic; the default material library uses SI (Pa, m, K).
"""

from __future__ import annotations

from dataclasses import dataclass, field, fields, replace
from typing import Protocol, runtime_checkable

import numpy as np
from numpy.typing import ArrayLike

VOIGT_LABELS_3D = ("11", "22", "33", "23", "13", "12")

# Smallest admissible eigenvalue of the normalised compliance (R1.4). An isotropic
# material has 1 - 2 nu, so rounding (about 1e-15) cannot decide nu = 0.5.
_ADMISSIBILITY_TOLERANCE = 1e-12


def _require_positive(name: str, value: float) -> None:
    if not np.isfinite(value) or value <= 0.0:
        raise ValueError(f"{name} must be a positive finite number, got {value!r}")


@dataclass(frozen=True)
class ElasticProperties3D:
    """Orthotropic elastic constants of a ply in its principal material axes.

    The nine constants define the 6 x 6 compliance in Voigt order
    [11, 22, 33, 23, 13, 12] with engineering shear strains [R1]. ``v12``, ``v13``
    and ``v23`` are the major Poisson ratios: the contraction in the second
    direction under stress in the first. The minor ratios follow from reciprocity,
    ``v_ji = v_ij E_j / E_i`` (see :attr:`v21`, :attr:`v31`, :attr:`v32`).

    Parameters
    ----------
    E1, E2, E3 : float
        Young's moduli along the fibre, in-plane transverse and through-thickness
        axes [Pa].
    v12, v23, v13 : float
        Major Poisson ratios [-].
    G12, G23, G13 : float
        Shear moduli in the 1-2, 2-3 and 1-3 planes [Pa].

    Raises
    ------
    ValueError
        If a modulus is not positive and finite, a Poisson ratio is not finite, or
        the compliance matrix is not positive definite, or is singular to rounding, as
        for an isotropic material with a Poisson ratio of 0.5 (the constants are not
        thermodynamically admissible).

    Examples
    --------
    >>> from laminate_constitutive_model import ElasticProperties3D
    >>> e = ElasticProperties3D.transversely_isotropic(181e9, 10.3e9, 0.28, 7.17e9, 0.40)
    >>> round(e.G23 / 1e9, 3)
    3.679
    """

    E1: float
    E2: float
    E3: float
    v12: float
    v23: float
    v13: float
    G12: float
    G23: float
    G13: float

    def __post_init__(self) -> None:
        for name in ("E1", "E2", "E3", "G12", "G23", "G13"):
            _require_positive(name, getattr(self, name))
        for name in ("v12", "v23", "v13"):
            value = getattr(self, name)
            if not np.isfinite(value):
                raise ValueError(f"{name} must be finite, got {value!r}")
        # The normal block of S scaled to a unit diagonal, so that the tolerance does not
        # depend on how far apart the moduli are; the shear terms are positive already.
        n12 = -self.v12 * np.sqrt(self.E2 / self.E1)
        n13 = -self.v13 * np.sqrt(self.E3 / self.E1)
        n23 = -self.v23 * np.sqrt(self.E3 / self.E2)
        eigenvalues = np.linalg.eigvalsh([[1.0, n12, n13], [n12, 1.0, n23], [n13, n23, 1.0]])
        if np.min(eigenvalues) <= _ADMISSIBILITY_TOLERANCE:
            raise ValueError(
                "Elastic constants are not thermodynamically admissible: the 3D "
                "compliance matrix is not positive definite."
            )

    # ------------------------------------------------------------------ factories
    @classmethod
    def isotropic(cls, E: float, nu: float) -> "ElasticProperties3D":
        """Isotropic material from Young's modulus and Poisson's ratio.

        Parameters
        ----------
        E : float
            Young's modulus [Pa].
        nu : float
            Poisson's ratio [-].

        Returns
        -------
        ElasticProperties3D
            Constants with E1 = E2 = E3 = E, all Poisson ratios ``nu`` and every shear
            modulus G = E / (2 (1 + nu)).
        """
        G = E / (2.0 * (1.0 + nu))
        return cls(E, E, E, nu, nu, nu, G, G, G)

    @classmethod
    def transversely_isotropic(
        cls, E1: float, E2: float, v12: float, G12: float, v23: float
    ) -> "ElasticProperties3D":
        """Transversely isotropic material, isotropic in the 2-3 plane.

        Parameters
        ----------
        E1 : float
            Fibre-direction modulus [Pa].
        E2 : float
            Transverse modulus, also used for E3 [Pa].
        v12 : float
            In-plane major Poisson ratio, also used for v13 [-].
        G12 : float
            In-plane shear modulus, also used for G13 [Pa].
        v23 : float
            Transverse Poisson ratio [-].

        Returns
        -------
        ElasticProperties3D
            Constants with E3 = E2, v13 = v12, G13 = G12 and
            G23 = E2 / (2 (1 + v23)).
        """
        G23 = E2 / (2.0 * (1.0 + v23))
        return cls(E1, E2, E2, v12, v23, v12, G12, G23, G12)

    @classmethod
    def from_ply_constants(
        cls, E1: float, E2: float, v12: float, G12: float,
        G13: float | None = None, G23: float | None = None,
    ) -> "ElasticProperties3D":
        """3D constants of a ply known by its in-plane and transverse shear constants.

        A wall laminate (CLT plus first-order transverse shear) uses ``E1``, ``E2``,
        ``v12``, ``G12``, ``G13`` and ``G23`` only. The out-of-plane constants it does not
        use are those of a transversely isotropic ply, ``E3 = E2``, ``v13 = v12`` and
        ``v23 = E2 / (2 G23) - 1``. Where these are not admissible (``v23`` at or above
        ``1 - 2 v12^2 E2 / E1``, which is a ``G23`` just above ``E2 / 4`` or lower)
        ``v23 = 0`` is used instead, and then ``v13 = 0`` as well. Unlike
        :meth:`transversely_isotropic`, ``G13`` may differ from ``G12``.

        Just before that limit the 3D stiffness is very large in the 2-3 plane: for
        ``E2 / G23 = 3.9`` ``C33`` can be 100 times ``E2`` (R1 Section 3.8). ``Q`` and the
        transverse shear stiffness are not affected. For an analysis with the full 6 x 6,
        give a measured ``v23`` to :class:`ElasticProperties3D` itself.

        Parameters
        ----------
        E1, E2 : float
            Fibre-direction and in-plane transverse moduli [Pa]; ``E3 = E2``.
        v12 : float
            In-plane major Poisson ratio [-].
        G12 : float
            In-plane shear modulus [Pa].
        G13, G23 : float, optional
            Transverse shear moduli [Pa]. Default ``G12``.

        Returns
        -------
        ElasticProperties3D
            The constants; the plane-stress ``Q`` and the transverse shear stiffness are
            those of the given ply constants whatever fallback was taken.

        Raises
        ------
        ValueError
            If no fallback gives admissible constants (the in-plane constants
            themselves are not admissible).

        Examples
        --------
        >>> from laminate_constitutive_model import ElasticProperties3D
        >>> e = ElasticProperties3D.from_ply_constants(40e9, 10e9, 0.3, 4e9, 3.5e9, 3e9)
        >>> round(e.v23, 4), e.E3 == e.E2, e.G13
        (0.6667, True, 3500000000.0)
        """
        G13 = G12 if G13 is None else G13
        G23 = G12 if G23 is None else G23
        _require_positive("G23", G23)
        for v13, v23 in ((v12, E2 / (2.0 * G23) - 1.0), (v12, 0.0), (0.0, 0.0)):
            try:
                return cls(E1, E2, E2, v12, v23, v13, G12, G23, G13)
            except ValueError:
                continue
        raise ValueError(
            f"ply constants E1={E1}, E2={E2}, v12={v12}, G12={G12} are not admissible"
        )

    # ----------------------------------------------------------- derived values
    @property
    def v21(self) -> float:
        """Minor Poisson ratio v21 = v12 E2 / E1 [-]."""
        return self.v12 * self.E2 / self.E1

    @property
    def v31(self) -> float:
        """Minor Poisson ratio v31 = v13 E3 / E1 [-]."""
        return self.v13 * self.E3 / self.E1

    @property
    def v32(self) -> float:
        """Minor Poisson ratio v32 = v23 E3 / E2 [-]."""
        return self.v23 * self.E3 / self.E2

    def compliance_matrix(self) -> np.ndarray:
        """3D compliance matrix S, such that strain = S @ stress.

        Returns
        -------
        numpy.ndarray
            6 x 6 symmetric matrix in Voigt order [11, 22, 33, 23, 13, 12] with
            engineering shear strains [1/Pa].
        """
        S = np.zeros((6, 6))
        S[0, 0] = 1.0 / self.E1
        S[1, 1] = 1.0 / self.E2
        S[2, 2] = 1.0 / self.E3
        S[0, 1] = S[1, 0] = -self.v12 / self.E1
        S[0, 2] = S[2, 0] = -self.v13 / self.E1
        S[1, 2] = S[2, 1] = -self.v23 / self.E2
        S[3, 3] = 1.0 / self.G23
        S[4, 4] = 1.0 / self.G13
        S[5, 5] = 1.0 / self.G12
        return S

    def stiffness_matrix(self) -> np.ndarray:
        """3D stiffness matrix C, such that stress = C @ strain.

        Returns
        -------
        numpy.ndarray
            6 x 6 matrix, the inverse of :meth:`compliance_matrix` [Pa].
        """
        return np.linalg.inv(self.compliance_matrix())

    def reduced_stiffness(self) -> np.ndarray:
        """Plane-stress reduced stiffness Q of the ply in material axes.

        Returns
        -------
        numpy.ndarray
            3 x 3 matrix in order [11, 22, 12] [Pa], with
            Q11 = E1 / (1 - v12 v21), Q22 = E2 / (1 - v12 v21),
            Q12 = v12 E2 / (1 - v12 v21) and Q66 = G12 [R2].
        """
        denominator = 1.0 - self.v12 * self.v21
        Q11 = self.E1 / denominator
        Q22 = self.E2 / denominator
        Q12 = self.v12 * self.E2 / denominator
        return np.array(
            [[Q11, Q12, 0.0], [Q12, Q22, 0.0], [0.0, 0.0, self.G12]], dtype=float
        )

    def transverse_shear_stiffness(self) -> np.ndarray:
        """Transverse shear stiffness Q_s of the ply in material axes.

        Returns
        -------
        numpy.ndarray
            2 x 2 matrix diag(G23, G13), in order [23, 13] [Pa].
        """
        return np.array([[self.G23, 0.0], [0.0, self.G13]], dtype=float)

    def with_updates(self, **changes: float) -> "ElasticProperties3D":
        """Copy with some constants replaced.

        Parameters
        ----------
        **changes : float
            New values by field name, for example ``E2=8e9``.

        Returns
        -------
        ElasticProperties3D
            A new, validated instance.
        """
        return replace(self, **changes)

    def as_dict(self) -> dict:
        """The nine constants as a dictionary.

        Returns
        -------
        dict
            Field name to value.
        """
        return {f.name: getattr(self, f.name) for f in fields(self)}


@runtime_checkable
class ElasticMaterial3D(Protocol):
    """What a ply's elastic law provides: the protocol of ``MaterialCard.elastic``.

    :class:`ElasticProperties3D` (orthotropic, nine constants) and
    :class:`AnisotropicProperties3D` (any symmetric positive-definite 6 x 6 stiffness)
    satisfy it, and so does any class with these four methods. Every matrix is in the
    material axes, Voigt order [11, 22, 33, 23, 13, 12], engineering shear strains
    [R1].

    Examples
    --------
    >>> from laminate_constitutive_model import (AnisotropicProperties3D, ElasticMaterial3D,
    ...     ElasticProperties3D)
    >>> e = ElasticProperties3D.isotropic(70e9, 0.3)
    >>> isinstance(e, ElasticMaterial3D), isinstance(AnisotropicProperties3D(e.stiffness_matrix()), ElasticMaterial3D)
    (True, True)
    """

    def stiffness_matrix(self) -> np.ndarray:
        """3D stiffness C, 6 x 6 [Pa]."""
        ...

    def compliance_matrix(self) -> np.ndarray:
        """3D compliance S = C^-1, 6 x 6 [1/Pa]."""
        ...

    def reduced_stiffness(self) -> np.ndarray:
        """Plane-stress reduced stiffness Q, 3 x 3, order [11, 22, 12] [Pa]."""
        ...

    def transverse_shear_stiffness(self) -> np.ndarray:
        """Transverse shear stiffness Q_s, 2 x 2, order [23, 13] [Pa]."""
        ...


# Voigt indices: the in-plane set [11, 22, 12], the transverse shear set [23, 13], and
# the entries that vanish for a material monoclinic about the 3 axis (z -> -z symmetry)
# and, in addition, for an orthotropic one in its own axes.
_IN_PLANE = [0, 1, 5]
_TRANSVERSE_SHEAR = [3, 4]
_MONOCLINIC_Z_ZEROS = ((0, 3), (0, 4), (1, 3), (1, 4), (2, 3), (2, 4), (5, 3), (5, 4))
_ORTHOTROPIC_ZEROS = _MONOCLINIC_Z_ZEROS + ((0, 5), (1, 5), (2, 5), (3, 4))


def _small_couplings(C: np.ndarray, pairs: tuple, rtol: float) -> list:
    d = np.sqrt(np.abs(np.diag(C)))
    return [(i, j) for i, j in pairs if abs(C[i, j]) > rtol * d[i] * d[j]]


def is_monoclinic_z(C: ArrayLike, rtol: float = 1e-10) -> bool:
    """Whether a 3D stiffness is monoclinic about the 3 axis (z -> -z symmetric).

    True when C14, C15, C24, C25, C34, C35, C64 and C65 (Voigt order [11, 22, 33, 23,
    13, 12], 1-based) vanish, so the in-plane and normal stresses do not couple to the
    transverse shear strains. A ply needs this for its split into ``Q`` and ``Q_s``
    [R1.25]. An orthotropic C turned about z by any angle is monoclinic about z.

    Parameters
    ----------
    C : array_like, shape (6, 6)
        Stiffness [Pa].
    rtol : float, optional
        An entry counts as zero when ``|C_ij| <= rtol sqrt(C_ii C_jj)``. Default 1e-10.

    Returns
    -------
    bool

    Examples
    --------
    >>> from laminate_constitutive_model import ElasticProperties3D, is_monoclinic_z, rotate_stiffness_3d
    >>> C = ElasticProperties3D.transversely_isotropic(140e9, 10e9, 0.3, 5e9, 0.4).stiffness_matrix()
    >>> is_monoclinic_z(rotate_stiffness_3d(C, 30.0))
    True
    """
    return not _small_couplings(np.asarray(C, dtype=np.float64), _MONOCLINIC_Z_ZEROS, rtol)


def is_orthotropic(C: ArrayLike, rtol: float = 1e-10) -> bool:
    """Whether a 3D stiffness is orthotropic in the axes it is given in.

    True when C is monoclinic about z (:func:`is_monoclinic_z`) and C16, C26, C36 and
    C45 vanish too, so its planes of symmetry are normal to the axes [R1, A2].

    Parameters
    ----------
    C : array_like, shape (6, 6)
        Stiffness [Pa].
    rtol : float, optional
        An entry counts as zero when ``|C_ij| <= rtol sqrt(C_ii C_jj)``. Default 1e-10.

    Returns
    -------
    bool

    Examples
    --------
    >>> from laminate_constitutive_model import ElasticProperties3D, is_orthotropic, rotate_stiffness_3d
    >>> C = ElasticProperties3D.transversely_isotropic(140e9, 10e9, 0.3, 5e9, 0.4).stiffness_matrix()
    >>> is_orthotropic(C), is_orthotropic(rotate_stiffness_3d(C, 30.0))
    (True, False)
    """
    return not _small_couplings(np.asarray(C, dtype=np.float64), _ORTHOTROPIC_ZEROS, rtol)


@dataclass(frozen=True, eq=False)
class AnisotropicProperties3D:
    """General anisotropic elastic law of a ply: any symmetric positive-definite 6 x 6 C.

    ``C`` is in the ply's material axes, Voigt order [11, 22, 33, 23, 13, 12], with
    engineering shear strains, as :meth:`ElasticProperties3D.stiffness_matrix` gives
    it. The plane-stress condensations are taken from the compliance S = C^-1 [R1.23]:
    ``Q`` is the inverse of the [11, 22, 12] block of S and ``Q_s`` the inverse of its
    [23, 13] block. For an orthotropic C both equal those of
    :class:`ElasticProperties3D`.

    A :class:`~laminate_constitutive_model.Ply` needs C monoclinic about z
    (:func:`is_monoclinic_z`); the full 6 x 6 can be used directly for any C.

    Strengths are read in the axes of this C. An orthotropic C that has been rotated
    and given as a material in its own right has the right stiffness, but a failure
    criterion then compares stresses in the rotated axes with the strengths of the
    fibre axes, which is wrong. Give the material in its fibre axes and rotate the ply
    instead.

    Parameters
    ----------
    C : array_like, shape (6, 6)
        Stiffness in material axes [Pa]. It is symmetrised and stored read-only.

    Raises
    ------
    ValueError
        If C is not 6 x 6, has a non-finite entry, is not symmetric (to a relative
        1e-10 of its largest entry) or is not positive definite.

    Examples
    --------
    >>> import numpy as np
    >>> from laminate_constitutive_model import AnisotropicProperties3D, ElasticProperties3D
    >>> e = ElasticProperties3D.transversely_isotropic(181e9, 10.3e9, 0.28, 7.17e9, 0.40)
    >>> a = AnisotropicProperties3D(e.stiffness_matrix())
    >>> bool(np.allclose(a.reduced_stiffness(), e.reduced_stiffness(), rtol=1e-12))
    True
    """

    C: np.ndarray = field()

    def __post_init__(self) -> None:
        C = np.array(self.C, dtype=np.float64)
        if C.shape != (6, 6):
            raise ValueError(f"AnisotropicProperties3D needs a 6 x 6 stiffness, got shape {C.shape}")
        if not np.all(np.isfinite(C)):
            raise ValueError("AnisotropicProperties3D: the stiffness has a non-finite entry")
        scale = float(np.max(np.abs(C)))
        if scale == 0.0 or np.max(np.abs(C - C.T)) > 1e-10 * scale:
            raise ValueError("AnisotropicProperties3D: the stiffness is not symmetric")
        C = 0.5 * (C + C.T)
        if np.min(np.linalg.eigvalsh(C)) <= 0.0:
            raise ValueError(
                "AnisotropicProperties3D: the stiffness is not positive definite "
                "(not thermodynamically admissible)"
            )
        C.setflags(write=False)
        object.__setattr__(self, "C", C)

    @classmethod
    def from_compliance(cls, S: ArrayLike) -> "AnisotropicProperties3D":
        """The law with compliance ``S``.

        Parameters
        ----------
        S : array_like, shape (6, 6)
            Symmetric positive-definite compliance in material axes [1/Pa].

        Returns
        -------
        AnisotropicProperties3D

        Raises
        ------
        ValueError
            If S is not 6 x 6, has a non-finite entry, or is not positive definite. A
            singular S, as for an isotropic material with a Poisson ratio of 0.5, is
            refused too (R1.4).
        """
        S = np.asarray(S, dtype=np.float64)
        if S.shape != (6, 6):
            raise ValueError(f"from_compliance needs a 6 x 6 compliance, got shape {S.shape}")
        if not np.all(np.isfinite(S)):
            raise ValueError("from_compliance: the compliance has a non-finite entry")
        S = 0.5 * (S + S.T)
        diagonal = np.diag(S)
        admissible = bool(np.all(diagonal > 0.0))
        if admissible:
            # Scaled to a unit diagonal, as in ElasticProperties3D.
            scale = 1.0 / np.sqrt(diagonal)
            eigenvalues = np.linalg.eigvalsh(scale[:, None] * S * scale)
            admissible = bool(np.min(eigenvalues) > _ADMISSIBILITY_TOLERANCE)
        if not admissible:
            raise ValueError(
                "from_compliance: the compliance is not positive definite "
                "(not thermodynamically admissible)"
            )
        return cls(np.linalg.inv(S))

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, AnisotropicProperties3D):
            return NotImplemented
        return bool(np.array_equal(self.C, other.C))

    def __hash__(self) -> int:
        return hash(self.C.tobytes())

    def __repr__(self) -> str:
        return f"AnisotropicProperties3D(C=diag {np.array2string(np.diag(self.C), precision=4)})"

    def stiffness_matrix(self) -> np.ndarray:
        """3D stiffness matrix C, such that stress = C @ strain.

        Returns
        -------
        numpy.ndarray
            6 x 6 symmetric matrix, a writable copy [Pa].
        """
        return np.array(self.C)

    def compliance_matrix(self) -> np.ndarray:
        """3D compliance matrix S = C^-1, such that strain = S @ stress.

        Returns
        -------
        numpy.ndarray
            6 x 6 symmetric matrix [1/Pa].
        """
        S = np.linalg.inv(self.C)
        return 0.5 * (S + S.T)

    def reduced_stiffness(self) -> np.ndarray:
        """Plane-stress reduced stiffness Q in material axes (R1.23).

        The inverse of the [11, 22, 12] block of S: the in-plane law with
        sigma_33 = sigma_23 = sigma_13 = 0. For a C that is not monoclinic about z
        the transverse shear strains this leaves free are not those of ``Q_s``.

        Returns
        -------
        numpy.ndarray
            3 x 3 symmetric matrix in order [11, 22, 12] [Pa].
        """
        S = self.compliance_matrix()
        Q = np.linalg.inv(S[np.ix_(_IN_PLANE, _IN_PLANE)])
        return 0.5 * (Q + Q.T)

    def transverse_shear_stiffness(self) -> np.ndarray:
        """Transverse shear stiffness Q_s in material axes (R1.24).

        The inverse of the [23, 13] block of S. For a C monoclinic about z it is the
        [23, 13] block of C itself.

        Returns
        -------
        numpy.ndarray
            2 x 2 symmetric matrix in order [23, 13] [Pa].
        """
        S = self.compliance_matrix()
        Q_s = np.linalg.inv(S[np.ix_(_TRANSVERSE_SHEAR, _TRANSVERSE_SHEAR)])
        return 0.5 * (Q_s + Q_s.T)

    def rotated_to_axes(self, R: ArrayLike) -> "AnisotropicProperties3D":
        """The same law with its stiffness turned into the axes of the rotation ``R``.

        See :func:`rotate_stiffness_to_axes`. The strengths of a card do not turn
        with it (see the class notes).

        Parameters
        ----------
        R : array_like, shape (3, 3)
            Rotation, columns the material axes in the target axes.

        Returns
        -------
        AnisotropicProperties3D
        """
        return AnisotropicProperties3D(rotate_stiffness_to_axes(self.C, R))


def _transverse_modulus(elastic: ElasticMaterial3D) -> float:
    """The modulus along material axis 2, ``1 / S22``; ``E2`` for orthotropic constants.

    Normalised plate results (Pagano, Navier) divide by it.

    Parameters
    ----------
    elastic : ElasticMaterial3D
        Any elastic law.

    Returns
    -------
    float
        [Pa].
    """
    if isinstance(elastic, ElasticProperties3D):
        return float(elastic.E2)
    return float(1.0 / elastic.compliance_matrix()[1, 1])



@dataclass(frozen=True)
class StrengthProperties3D:
    """Ply strengths in principal material axes, all as positive magnitudes.

    Parameters
    ----------
    Xt, Xc : float
        Fibre-direction tensile and compressive strengths [Pa].
    Yt, Yc : float
        In-plane transverse tensile and compressive strengths [Pa].
    S12 : float
        In-plane shear strength [Pa].
    Zt, Zc : float, optional
        Through-thickness tensile and compressive strengths [Pa]. Default ``Yt``
        and ``Yc`` (transverse isotropy).
    S13, S23 : float, optional
        Transverse (interlaminar) shear strengths [Pa]. Default ``S12``.

    Raises
    ------
    ValueError
        If a strength is not positive and finite.
    """

    Xt: float
    Xc: float
    Yt: float
    Yc: float
    S12: float
    Zt: float = None  # type: ignore[assignment]  # None is replaced in __post_init__
    Zc: float = None  # type: ignore[assignment]  # None is replaced in __post_init__
    S13: float = None  # type: ignore[assignment]  # None is replaced in __post_init__
    S23: float = None  # type: ignore[assignment]  # None is replaced in __post_init__

    def __post_init__(self) -> None:
        defaults = {"Zt": self.Yt, "Zc": self.Yc, "S13": self.S12, "S23": self.S12}
        for name, default in defaults.items():
            if getattr(self, name) is None:
                object.__setattr__(self, name, float(default))
        for f in fields(self):
            _require_positive(f.name, getattr(self, f.name))
            object.__setattr__(self, f.name, float(getattr(self, f.name)))

    def as_dict(self) -> dict:
        """The nine strengths as a dictionary.

        Returns
        -------
        dict
            Field name to value.
        """
        return {f.name: getattr(self, f.name) for f in fields(self)}


# ---------------------------------------------------------------------------
# 3D rotations about the thickness axis (Bond matrices)
# ---------------------------------------------------------------------------
def reuter_matrix_3d() -> np.ndarray:
    """Reuter matrix that converts tensor shear strains to engineering shear strains.

    Returns
    -------
    numpy.ndarray
        diag(1, 1, 1, 2, 2, 2), in Voigt order [11, 22, 33, 23, 13, 12].
    """
    return np.diag([1.0, 1.0, 1.0, 2.0, 2.0, 2.0])


def stress_rotation_3d(theta_deg: float) -> np.ndarray:
    """Bond matrix that rotates stresses from global to material axes.

    The rotation is about the 3 (thickness) axis by the ply angle, so that
    sigma_material = T_sigma @ sigma_global [R1].

    Parameters
    ----------
    theta_deg : float
        Ply angle, counter-clockwise from the global x axis to the fibre [deg].

    Returns
    -------
    numpy.ndarray
        6 x 6 matrix in Voigt order [11, 22, 33, 23, 13, 12].
    """
    t = np.radians(theta_deg)
    c, s = np.cos(t), np.sin(t)
    return np.array(
        [
            [c * c, s * s, 0.0, 0.0, 0.0, 2.0 * c * s],
            [s * s, c * c, 0.0, 0.0, 0.0, -2.0 * c * s],
            [0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, c, -s, 0.0],
            [0.0, 0.0, 0.0, s, c, 0.0],
            [-c * s, c * s, 0.0, 0.0, 0.0, c * c - s * s],
        ]
    )


def strain_rotation_3d(theta_deg: float) -> np.ndarray:
    """Bond matrix that rotates engineering strains from global to material axes.

    T_eps = R T_sigma R^-1, with R the Reuter matrix, so that
    eps_material = T_eps @ eps_global [R1].

    Parameters
    ----------
    theta_deg : float
        Ply angle [deg].

    Returns
    -------
    numpy.ndarray
        6 x 6 matrix in Voigt order [11, 22, 33, 23, 13, 12].
    """
    R = reuter_matrix_3d()
    return R @ stress_rotation_3d(theta_deg) @ np.linalg.inv(R)


def rotate_stiffness_3d(C: np.ndarray, theta_deg: float) -> np.ndarray:
    """Rotate a 3D stiffness from material to global axes.

    C_bar = T_sigma^-1 C T_eps [R1].

    Parameters
    ----------
    C : numpy.ndarray
        6 x 6 stiffness in material axes [Pa].
    theta_deg : float
        Ply angle [deg].

    Returns
    -------
    numpy.ndarray
        6 x 6 stiffness in global axes [Pa].
    """
    return np.linalg.inv(stress_rotation_3d(theta_deg)) @ C @ strain_rotation_3d(theta_deg)


# ---------------------------------------------------------------------------
# General 3D rotations (ply axes in any frame, e.g. a beam section)
# ---------------------------------------------------------------------------
_VOIGT_PAIRS = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))


def ply_axes_3d(theta_deg: float, direction_1: ArrayLike, direction_2: ArrayLike) -> np.ndarray:
    """Material axes of a ply at angle ``theta`` in the plane of two directions.

    The ply lies in the plane spanned by the unit vectors ``d1`` (the 0-degree
    direction) and ``d2`` (the 90-degree direction); its normal is ``d1 x d2``. With
    ``d1 = x`` and ``d2 = y`` this is the rotation of :func:`rotate_stiffness_3d`.

    Parameters
    ----------
    theta_deg : float
        Ply angle from ``d1`` toward ``d2`` [deg].
    direction_1, direction_2 : array_like, shape (3,)
        Orthonormal in-plane directions, in the target axes. Their product may
        differ from zero by 1e-12. A length may differ from 1 by 5e-6 and is not corrected,
        which changes a stiffness turned with the result by up to 4e-5 of its value.

    Returns
    -------
    numpy.ndarray, shape (3, 3)
        Columns ``e1, e2, e3`` (fibre, in-plane transverse, normal) in the target axes,
        a proper rotation.

    Raises
    ------
    ValueError
        If the directions are not orthonormal.

    Examples
    --------
    >>> import numpy as np
    >>> from laminate_constitutive_model import ply_axes_3d
    >>> np.round(ply_axes_3d(90.0, [1, 0, 0], [0, 1, 0]), 12) + 0.0
    array([[ 0., -1.,  0.],
           [ 1.,  0.,  0.],
           [ 0.,  0.,  1.]])
    """
    d1 = np.asarray(direction_1, dtype=np.float64)
    d2 = np.asarray(direction_2, dtype=np.float64)
    if d1.shape != (3,) or d2.shape != (3,):
        raise ValueError("ply_axes_3d needs two 3-vectors")
    gram = np.array([[d1 @ d1, d1 @ d2], [d2 @ d1, d2 @ d2]])
    if not np.allclose(gram, np.eye(2), atol=1e-12):
        raise ValueError("ply_axes_3d needs two orthonormal directions")
    t = np.radians(theta_deg)
    c, s = np.cos(t), np.sin(t)
    e1 = c * d1 + s * d2
    e2 = -s * d1 + c * d2
    return np.column_stack([e1, e2, np.cross(d1, d2)])


def bond_matrix_3d(R: ArrayLike) -> np.ndarray:
    """Bond matrix for a general rotation: ``sigma_target = T sigma_material``.

    ``R`` holds the material axes as columns in the target axes (as
    :func:`ply_axes_3d` returns them). Engineering strains transform with ``T^-T``, so
    ``C_target = T C T^T``; ``T^-1`` is the Bond matrix of ``R^T``. Voigt order
    [11, 22, 33, 23, 13, 12] in both frames [R1].

    Parameters
    ----------
    R : array_like, shape (3, 3)
        Rotation, columns the material axes in the target axes.

    Returns
    -------
    numpy.ndarray, shape (6, 6)
        The stress transformation.

    Examples
    --------
    >>> import numpy as np
    >>> from laminate_constitutive_model import bond_matrix_3d, ply_axes_3d, stress_rotation_3d
    >>> T = bond_matrix_3d(ply_axes_3d(30.0, [1, 0, 0], [0, 1, 0]))
    >>> bool(np.allclose(T, np.linalg.inv(stress_rotation_3d(30.0))))
    True
    """
    R = np.asarray(R, dtype=np.float64)
    if R.shape != (3, 3):
        raise ValueError(f"bond_matrix_3d needs a 3 x 3 rotation, got shape {R.shape}")
    T = np.zeros((6, 6))
    for I, (i, j) in enumerate(_VOIGT_PAIRS):
        for J, (k, m) in enumerate(_VOIGT_PAIRS):
            if k == m:
                T[I, J] = R[i, k] * R[j, m]
            else:
                T[I, J] = R[i, k] * R[j, m] + R[i, m] * R[j, k]
    return T


def rotate_stiffness_to_axes(C: np.ndarray, R: ArrayLike) -> np.ndarray:
    """A 3D stiffness in material axes, turned into the axes of the rotation ``R``.

    ``C_target = T C T^T`` with ``T = bond_matrix_3d(R)``, symmetrised against
    round-off. With ``R = ply_axes_3d(theta, x, y)`` it equals
    :func:`rotate_stiffness_3d`.

    Parameters
    ----------
    C : numpy.ndarray, shape (6, 6)
        Stiffness in material axes [Pa].
    R : array_like, shape (3, 3)
        Rotation, columns the material axes in the target axes.

    Returns
    -------
    numpy.ndarray, shape (6, 6)
        Stiffness in the target axes [Pa].

    Examples
    --------
    >>> import numpy as np
    >>> from laminate_constitutive_model import (ElasticProperties3D, ply_axes_3d,
    ...     rotate_stiffness_3d, rotate_stiffness_to_axes)
    >>> C = ElasticProperties3D.transversely_isotropic(140e9, 10e9, 0.3, 5e9, 0.4).stiffness_matrix()
    >>> Cx = rotate_stiffness_to_axes(C, ply_axes_3d(45.0, [1, 0, 0], [0, 1, 0]))
    >>> bool(np.allclose(Cx, rotate_stiffness_3d(C, 45.0)))
    True
    """
    T = bond_matrix_3d(R)
    out = T @ np.asarray(C, dtype=np.float64) @ T.T
    return 0.5 * (out + out.T)
