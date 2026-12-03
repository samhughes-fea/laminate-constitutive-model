"""Three-dimensional orthotropic material property containers and tensor rotations.

Conventions used throughout the package
---------------------------------------
* Material axes: 1 = fibre direction, 2 = in-plane transverse, 3 = through-thickness.
* Voigt ordering of 3D stress / engineering-strain vectors: [11, 22, 33, 23, 13, 12].
* Rotations are about the 3 (= global z) axis by the ply angle theta (degrees),
  measured counter-clockwise from the global x axis to the fibre direction.
* All quantities are unit-agnostic; the default material library uses SI (Pa, m, K).
"""

from __future__ import annotations

from dataclasses import dataclass, fields, replace

import numpy as np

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
