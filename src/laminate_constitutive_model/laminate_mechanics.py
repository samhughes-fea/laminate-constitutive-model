"""Plies and laminates, with the plane-stress transformations between global and material axes.

In-plane vectors are in the order [x, y, xy] with engineering shear strain;
transverse shear vectors are [yz, xz] in global axes and [23, 13] in material
axes, so that the transverse shear stiffness is Q_s = diag(G23, G13). The
laminate z axis is measured from the reference surface, which is the mid-plane
unless the laminate has an offset; plies are listed bottom to top [R2, R3].
"""

from __future__ import annotations

from typing import Iterable, List, Optional, Sequence, Tuple

import numpy as np

from .laminate_materials import MaterialCard
from .laminate_materials_3d import ElasticProperties3D, is_monoclinic_z


# ---------------------------------------------------------------------------
# Transformation matrices
# ---------------------------------------------------------------------------
def reuter_matrix() -> np.ndarray:
    """Reuter matrix R = diag(1, 1, 2), so that engineering strain = R @ tensor strain.

    Returns
    -------
    numpy.ndarray
        3 x 3 matrix in order [x, y, xy].
    """
    return np.diag([1.0, 1.0, 2.0])


def stress_transformation(theta_deg: float) -> np.ndarray:
    """In-plane stress rotation T from global to material axes.

    {s1, s2, t12} = T {sx, sy, txy} [R2].

    Parameters
    ----------
    theta_deg : float
        Ply angle, counter-clockwise from the global x axis to the fibre [deg].

    Returns
    -------
    numpy.ndarray
        3 x 3 matrix.
    """
    t = np.radians(theta_deg)
    c, s = np.cos(t), np.sin(t)
    return np.array(
        [
            [c * c, s * s, 2.0 * c * s],
            [s * s, c * c, -2.0 * c * s],
            [-c * s, c * s, c * c - s * s],
        ]
    )


def strain_transformation(theta_deg: float) -> np.ndarray:
    """In-plane engineering-strain rotation T_eps = R T R^-1 from global to material axes.

    {e1, e2, g12} = T_eps {ex, ey, gxy} [R2].

    Parameters
    ----------
    theta_deg : float
        Ply angle [deg].

    Returns
    -------
    numpy.ndarray
        3 x 3 matrix.
    """
    R = reuter_matrix()
    return R @ stress_transformation(theta_deg) @ np.linalg.inv(R)


def shear_transformation(theta_deg: float) -> np.ndarray:
    """Transverse shear rotation T_s from global to material axes.

    {g23, g13} = T_s {g_yz, g_xz}; the same matrix rotates the transverse shear
    stresses.

    Parameters
    ----------
    theta_deg : float
        Ply angle [deg].

    Returns
    -------
    numpy.ndarray
        2 x 2 orthogonal matrix.
    """
    t = np.radians(theta_deg)
    c, s = np.cos(t), np.sin(t)
    return np.array([[c, -s], [s, c]])


def transform_reduced_stiffness(Q: np.ndarray, theta_deg: float) -> np.ndarray:
    """Rotate the plane-stress stiffness from material to global axes.

    Q_bar = T^-1 Q R T R^-1 [R2].

    Parameters
    ----------
    Q : numpy.ndarray
        3 x 3 reduced stiffness in material axes [Pa].
    theta_deg : float
        Ply angle [deg].

    Returns
    -------
    numpy.ndarray
        3 x 3 stiffness Q_bar in global axes [Pa].
    """
    T = stress_transformation(theta_deg)
    R = reuter_matrix()
    return np.linalg.inv(T) @ Q @ R @ T @ np.linalg.inv(R)


def transform_shear_stiffness(Q_s: np.ndarray, theta_deg: float) -> np.ndarray:
    """Rotate the transverse shear stiffness from material to global axes.

    Q_bar_s = T_s^T Q_s T_s, since T_s is orthogonal.

    Parameters
    ----------
    Q_s : numpy.ndarray
        2 x 2 transverse shear stiffness in material axes [Pa].
    theta_deg : float
        Ply angle [deg].

    Returns
    -------
    numpy.ndarray
        2 x 2 stiffness in global axes [Pa].
    """
    T_s = shear_transformation(theta_deg)
    return T_s.T @ Q_s @ T_s


def stiffness_invariants(Q: np.ndarray) -> Tuple[float, float, float, float, float]:
    """Tsai-Pagano invariants of a plane-stress orthotropic stiffness.

    Parameters
    ----------
    Q : numpy.ndarray
        3 x 3 reduced stiffness in material axes [Pa].

    Returns
    -------
    tuple of float
        U1, U2, U3, U4, U5 [Pa]; they do not change with the ply angle [R2].
    """
    Q11, Q22, Q12, Q66 = Q[0, 0], Q[1, 1], Q[0, 1], Q[2, 2]
    U1 = (3.0 * Q11 + 3.0 * Q22 + 2.0 * Q12 + 4.0 * Q66) / 8.0
    U2 = (Q11 - Q22) / 2.0
    U3 = (Q11 + Q22 - 2.0 * Q12 - 4.0 * Q66) / 8.0
    U4 = (Q11 + Q22 + 6.0 * Q12 - 4.0 * Q66) / 8.0
    U5 = (Q11 + Q22 - 2.0 * Q12 + 4.0 * Q66) / 8.0
    return U1, U2, U3, U4, U5


def q_bar_from_invariants(Q: np.ndarray, theta_deg: float) -> np.ndarray:
    """Q_bar assembled from the invariants and multiple angles.

    Equal to :func:`transform_reduced_stiffness` to round-off; the tests use it as
    an independent check [V1].

    Parameters
    ----------
    Q : numpy.ndarray
        3 x 3 reduced stiffness in material axes [Pa].
    theta_deg : float
        Ply angle [deg].

    Returns
    -------
    numpy.ndarray
        3 x 3 stiffness in global axes [Pa].
    """
    U1, U2, U3, U4, U5 = stiffness_invariants(Q)
    t = np.radians(theta_deg)
    c2, s2, c4, s4 = np.cos(2 * t), np.sin(2 * t), np.cos(4 * t), np.sin(4 * t)
    Qb11 = U1 + U2 * c2 + U3 * c4
    Qb22 = U1 - U2 * c2 + U3 * c4
    Qb12 = U4 - U3 * c4
    Qb66 = U5 - U3 * c4
    Qb16 = 0.5 * U2 * s2 + U3 * s4
    Qb26 = 0.5 * U2 * s2 - U3 * s4
    return np.array([[Qb11, Qb12, Qb16], [Qb12, Qb22, Qb26], [Qb16, Qb26, Qb66]])


# ---------------------------------------------------------------------------
# Ply
# ---------------------------------------------------------------------------
class Ply:
    """A single ply: material, thickness and angle, with its stiffness matrices.

    The stiffness and rotation matrices are computed once, when the ply is made,
    and are read-only.

    Parameters
    ----------
    material : MaterialCard
        The ply material.
    thickness : float
        Ply thickness [m].
    angle : float, optional
        Ply angle, counter-clockwise from the global x axis to the fibre [deg].
        Default 0.
    name : str, optional
        Label; default ``"<material>@<angle>"``.

    Raises
    ------
    TypeError
        If ``material`` is not a :class:`MaterialCard`.
    ValueError
        If the thickness is not positive and finite, or the material's stiffness is
        not monoclinic about z (:func:`~laminate_constitutive_model.is_monoclinic_z`):
        the split into ``Q`` and ``Q_s``, which every through-thickness theory uses,
        holds only when in-plane and transverse shear do not couple [R1.25]. For the
        same reason, the material's expansion may have no transverse shear term
        (alpha23, alpha13, beta23 or beta13) [R7].
    """

    __slots__ = ("_material", "_thickness", "_angle", "_name", "_Q", "_Q_s", "_Q_bar", "_Q_bar_s", "_T", "_T_s")

    def __init__(self, material: MaterialCard, thickness: float, angle: float = 0.0, name: Optional[str] = None):
        if not isinstance(material, MaterialCard):
            raise TypeError("Ply.material must be a MaterialCard")
        if not isinstance(material.elastic, ElasticProperties3D) and not is_monoclinic_z(
            material.elastic.stiffness_matrix()
        ):
            raise ValueError(
                f"material {material.name!r}: a Ply needs a stiffness monoclinic about z "
                "(C14, C15, C24, C25, C34, C35, C46, C56 zero) so that in-plane and transverse "
                "shear decouple; use the full 6 x 6 directly for any other C"
            )
        if not np.isfinite(thickness) or thickness <= 0.0:
            raise ValueError("Ply thickness must be positive")
        hygrothermal = material.hygrothermal
        if hygrothermal is not None and not hygrothermal.is_monoclinic_about_z:
            raise ValueError(
                f"{material.name}: a Ply needs expansion monoclinic about z; "
                "alpha23, alpha13, beta23 and beta13 must be zero"
            )
        self._material = material
        self._thickness = float(thickness)
        self._angle = float(angle)
        self._name = name or f"{material.name}@{angle:g}"
        self._Q = material.elastic.reduced_stiffness()
        self._Q_s = material.elastic.transverse_shear_stiffness()
        self._T = stress_transformation(self._angle)
        self._T_s = shear_transformation(self._angle)
        self._Q_bar = transform_reduced_stiffness(self._Q, self._angle)
        self._Q_bar_s = transform_shear_stiffness(self._Q_s, self._angle)
        for array in (self._Q, self._Q_s, self._T, self._T_s, self._Q_bar, self._Q_bar_s):
            array.setflags(write=False)

    # -------------------------------------------------------------- properties

    @property
    def material(self) -> MaterialCard:
        """The ply material (:class:`MaterialCard`)."""
        return self._material

    @property
    def thickness(self) -> float:
        """Ply thickness [m]."""
        return self._thickness

    @property
    def angle(self) -> float:
        """Ply angle [deg]."""
        return self._angle

    @property
    def name(self) -> str:
        """Ply label."""
        return self._name

    @property
    def Q(self) -> np.ndarray:
        """Reduced stiffness in material axes, 3 x 3, order [11, 22, 12] [Pa]."""
        return self._Q

    @property
    def Q_s(self) -> np.ndarray:
        """Transverse shear stiffness in material axes, 2 x 2, order [23, 13]; diag(G23, G13) if orthotropic [Pa]."""
        return self._Q_s

    @property
    def Q_bar(self) -> np.ndarray:
        """Reduced stiffness in global axes, 3 x 3, order [x, y, xy] [Pa]."""
        return self._Q_bar

    @property
    def Q_bar_s(self) -> np.ndarray:
        """Transverse shear stiffness in global axes, 2 x 2, order [yz, xz] [Pa]."""
        return self._Q_bar_s

    @property
    def T(self) -> np.ndarray:
        """In-plane stress rotation from global to material axes (3 x 3)."""
        return self._T

    @property
    def T_s(self) -> np.ndarray:
        """Transverse shear rotation from global to material axes (2 x 2)."""
        return self._T_s

    @property
    def T_strain(self) -> np.ndarray:
        """In-plane engineering-strain rotation from global to material axes (3 x 3)."""
        return strain_transformation(self._angle)

    def with_material(self, material: MaterialCard) -> "Ply":
        """Copy with a different material and the same thickness, angle and name.

        Parameters
        ----------
        material : MaterialCard
            The new material.

        Returns
        -------
        Ply
        """
        return Ply(material, self._thickness, self._angle, self._name)

    def to_material_stress(self, sigma_global: np.ndarray) -> np.ndarray:
        """Rotate an in-plane stress from global to material axes.

        Parameters
        ----------
        sigma_global : array_like
            [sx, sy, txy] [Pa].

        Returns
        -------
        numpy.ndarray
            [s1, s2, t12] [Pa].
        """
        return self._T @ np.asarray(sigma_global, dtype=float)

    def to_material_strain(self, eps_global: np.ndarray) -> np.ndarray:
        """Rotate an in-plane engineering strain from global to material axes.

        Parameters
        ----------
        eps_global : array_like
            [ex, ey, gxy] [-].

        Returns
        -------
        numpy.ndarray
            [e1, e2, g12] [-].
        """
        return self.T_strain @ np.asarray(eps_global, dtype=float)

    def to_material_shear(self, tau_global: np.ndarray) -> np.ndarray:
        """Rotate a transverse shear stress or strain from global to material axes.

        Parameters
        ----------
        tau_global : array_like
            [yz, xz] components.

        Returns
        -------
        numpy.ndarray
            [23, 13] components.
        """
        return self._T_s @ np.asarray(tau_global, dtype=float)

    def __repr__(self) -> str:
        return f"Ply({self._material.name!r}, t={self._thickness:g}, angle={self._angle:g})"


# ---------------------------------------------------------------------------
# Laminate
# ---------------------------------------------------------------------------
class Laminate:
    """An immutable stack of plies, listed bottom to top.

    ``offset`` is the height of the laminate mid-plane above the reference surface
    (as Nastran's ZOFFS). The default 0 puts the reference surface on the
    mid-plane; ``offset = h/2`` puts it on the bottom face (a skin laid up on a
    tool) and ``offset = -h/2`` on the top face. Every z in the package is measured
    from the reference surface, so :attr:`z_interfaces` runs from
    ``offset - h/2`` to ``offset + h/2`` [R3].

    Parameters
    ----------
    plies : sequence of Ply
        The plies, bottom to top.
    name : str, optional
        Label; default the stacking sequence, for example ``"[0/90/90/0]"``.
    offset : float, optional
        Mid-plane height above the reference surface [m]. Default 0.

    Raises
    ------
    ValueError
        If there are no plies or the offset is not finite.
    TypeError
        If a ply is not a :class:`Ply`.

    Examples
    --------
    >>> from laminate_constitutive_model import Laminate, create_default_library
    >>> card = create_default_library().get("T300/5208")
    >>> lam = Laminate.from_angles(card, [0, 90, 90, 0], ply_thickness=0.25e-3)
    >>> lam.name, lam.thickness, lam.is_symmetric()
    ('[0/90/90/0]', 0.001, True)
    """

    __slots__ = ("_plies", "_name", "_z", "_offset")

    def __init__(self, plies: Sequence[Ply], name: str = "", offset: float = 0.0):
        plies = tuple(plies)
        if not plies:
            raise ValueError("A laminate needs at least one ply")
        if not all(isinstance(p, Ply) for p in plies):
            raise TypeError("Laminate plies must be Ply instances")
        self._plies = plies
        self._name = name
        thicknesses = np.array([p.thickness for p in plies])
        if not np.isfinite(offset):
            raise ValueError("offset must be finite")
        self._offset = float(offset)
        z = np.concatenate([[0.0], np.cumsum(thicknesses)]) - 0.5 * thicknesses.sum() + self._offset
        z.setflags(write=False)
        self._z = z

    @classmethod
    def from_angles(
        cls, material: MaterialCard, angles: Iterable[float], ply_thickness: float, name: str = "", offset: float = 0.0
    ) -> "Laminate":
        """A laminate of one material and one ply thickness from a list of angles.

        Parameters
        ----------
        material : MaterialCard
            Material of every ply.
        angles : iterable of float
            Ply angles, bottom to top [deg].
        ply_thickness : float
            Thickness of every ply [m].
        name : str, optional
            Label; default the stacking sequence.
        offset : float, optional
            Mid-plane height above the reference surface [m]. Default 0.

        Returns
        -------
        Laminate
        """
        angles = list(angles)
        return cls([Ply(material, ply_thickness, a) for a in angles], name, offset)

    @staticmethod
    def _sequence(angles: Sequence[float]) -> str:
        return "[" + "/".join(f"{a:g}" for a in angles) + "]"

    @property
    def plies(self) -> Tuple[Ply, ...]:
        """The plies, bottom to top (tuple of :class:`Ply`)."""
        return self._plies

    @property
    def name(self) -> str:
        """Label; the stacking sequence when none was given."""
        return self._name or self.stacking_sequence

    @property
    def offset(self) -> float:
        """Mid-plane height above the reference surface [m]."""
        return self._offset

    @property
    def mid_plane(self) -> float:
        """z of the laminate mid-plane, equal to ``offset`` [m]."""
        return self._offset

    def with_offset(self, offset: float) -> "Laminate":
        """Copy with a different offset.

        Parameters
        ----------
        offset : float
            Mid-plane height above the reference surface [m].

        Returns
        -------
        Laminate
        """
        return Laminate(self._plies, self._name, offset)

    def with_plies(self, plies: Sequence[Ply]) -> "Laminate":
        """Copy with new plies and the same offset, and the same name if one was given.

        Parameters
        ----------
        plies : sequence of Ply
            The new plies, bottom to top.

        Returns
        -------
        Laminate
        """
        return Laminate(plies, self._name, self._offset)

    @property
    def stacking_sequence(self) -> str:
        """The ply angles as a string, for example ``"[0/45/-45/90]"``."""
        return self._sequence([p.angle for p in self._plies])

    @property
    def n_plies(self) -> int:
        """Number of plies."""
        return len(self._plies)

    @property
    def thickness(self) -> float:
        """Total thickness h [m]."""
        return float(self._z[-1] - self._z[0])

    @property
    def z_interfaces(self) -> np.ndarray:
        """The n_plies + 1 interface heights, bottom to top, measured from the reference surface [m]."""
        return self._z

    def ply_bounds(self) -> List[Tuple[float, float]]:
        """Bottom and top height of each ply.

        Returns
        -------
        list of tuple of float
            (z_bottom, z_top) per ply, bottom to top [m].
        """
        return [(float(self._z[k]), float(self._z[k + 1])) for k in range(self.n_plies)]

    def ply_midplanes(self) -> np.ndarray:
        """Mid-plane height of each ply.

        Returns
        -------
        numpy.ndarray
            Shape (n_plies,) [m].
        """
        return 0.5 * (self._z[:-1] + self._z[1:])

    def ply_index_at(self, z: float, side: str = "above") -> int:
        """Index of the ply that contains height ``z``.

        Parameters
        ----------
        z : float
            Height above the reference surface [m].
        side : {"above", "below"}, optional
            At an interface, take the ply above or below it. Default ``"above"``.

        Returns
        -------
        int
            Ply index, 0 at the bottom.

        Raises
        ------
        ValueError
            If ``z`` is outside the laminate or ``side`` is not ``"above"`` or
            ``"below"``.
        """
        tol = 1e-12 * max(self.thickness, 1.0)
        if z < self._z[0] - tol or z > self._z[-1] + tol:
            raise ValueError(f"z={z} lies outside the laminate [{self._z[0]}, {self._z[-1]}]")
        if side not in ("above", "below"):
            raise ValueError("side must be 'above' or 'below'")
        if side == "above":
            index = int(np.searchsorted(self._z, z + tol, side="right")) - 1
        else:
            index = int(np.searchsorted(self._z, z - tol, side="left")) - 1
        return int(np.clip(index, 0, self.n_plies - 1))

    def is_symmetric(self, tol: float = 1e-9) -> bool:
        """Whether the stack is symmetric about its mid-plane.

        Plies k and n - 1 - k must have the same angle, thickness and material.

        Parameters
        ----------
        tol : float, optional
            Tolerance on angles [deg] and, relative, on thicknesses. Default 1e-9.

        Returns
        -------
        bool
        """
        n = self.n_plies
        for k in range(n // 2):
            a, b = self._plies[k], self._plies[n - 1 - k]
            if (
                abs(a.angle - b.angle) > tol
                or abs(a.thickness - b.thickness) > tol * max(a.thickness, b.thickness)
                or a.material != b.material
            ):
                return False
        return True

    def is_balanced(self, tol: float = 1e-6) -> bool:
        """Whether the extensional shear couplings vanish.

        Parameters
        ----------
        tol : float, optional
            Tolerance on A16 and A26 relative to A11. Default 1e-6.

        Returns
        -------
        bool
        """
        A = sum((p.Q_bar * p.thickness for p in self._plies), np.zeros((3, 3)))
        scale = abs(A[0, 0])
        return abs(A[0, 2]) <= tol * scale and abs(A[1, 2]) <= tol * scale

    def replace_ply(self, index: int, ply: Ply) -> "Laminate":
        """Copy with one ply replaced.

        Parameters
        ----------
        index : int
            Index of the ply to replace, 0 at the bottom.
        ply : Ply
            The new ply.

        Returns
        -------
        Laminate
        """
        plies = list(self._plies)
        plies[index] = ply
        return Laminate(plies, self._name, self._offset)

    def areal_density(self) -> float:
        """Mass per unit area, the sum of density times thickness over the plies.

        Returns
        -------
        float
            [kg/m^2].
        """
        return float(sum(p.material.density * p.thickness for p in self._plies))

    def __len__(self) -> int:
        return self.n_plies

    def __iter__(self):
        return iter(self._plies)

    def __repr__(self) -> str:
        extra = f", offset={self._offset:g}" if self._offset else ""
        return f"Laminate({self.stacking_sequence}, h={self.thickness:g}{extra})"
