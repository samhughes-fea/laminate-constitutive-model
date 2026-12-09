"""Three-dimensional orthotropic material property containers and tensor rotations.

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

from dataclasses import dataclass, fields, replace

import numpy as np
from numpy.typing import ArrayLike

VOIGT_LABELS_3D = ("11", "22", "33", "23", "13", "12")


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
        the compliance matrix is not positive definite (the constants are not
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
        eigenvalues = np.linalg.eigvalsh(self.compliance_matrix())
        if np.min(eigenvalues) <= 0.0:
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
        ``v23 = E2 / (2 G23) - 1``. Where these are not admissible (a ``G23`` well below
        ``E2 / 4`` gives ``v23`` near or above 1) ``v23 = 0`` is used instead, and then
        ``v13 = 0`` as well. Unlike
        :meth:`transversely_isotropic`, ``G13`` may differ from ``G12``.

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
        Orthonormal in-plane directions, in the target axes.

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
