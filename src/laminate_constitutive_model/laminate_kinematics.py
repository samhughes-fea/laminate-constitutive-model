"""Kinematic laminate theories (Strategy Pattern).

A kinematic theory plays two roles, kept as separate interfaces so that callers
depend only on what they use (interface segregation):

``SectionModel``
    Turns a ``Laminate`` into shell section stiffness. Every theory provides the
    condensed equivalent-single-layer (ESL) section - the 6x6 ABD matrix and the
    2x2 transverse shear matrix A_s - which any 6-DOF shell (including the CalculiX
    and Nastran decks) can use. Theories with extra through-thickness freedom also
    provide a ``ThroughThicknessBasis``: in-plane displacement functions H_j(z) whose
    amplitudes a_j(x, y) become extra nodal DOFs of the shell element.

``ThroughThicknessRecovery``
    Describes how transverse shear is distributed through the thickness when stresses
    are recovered from the ESL strains.

Theories
--------
The theories form one hierarchy, ordered by how much through-thickness freedom
the in-plane displacement has; each class states its place in ``kinematics`` (a
``TheoryKinematics``), and ``laminate_theories`` creates them by name [R11].

* ``CLPTModel``          Kirchhoff-Love, shear-rigid (penalty).
* ``FSDTModel``          Mindlin-Reissner with shear correction k = 5/6.
* ``RefinedZigZagModel`` Refined zig-zag theory. By default a full RZT element: the two
                         zig-zag amplitudes are independent nodal DOFs (8 DOF per node).
                         ``condensed=True`` slaves them to the mean shear strain instead,
                         which keeps 6 DOF per node and changes only A_s.
* ``LayerwiseModel``     Linear layerwise theory. By default a full layerwise element: the
                         in-plane displacement of every internal interface is an independent
                         field (6 + 2 (n_layers - 1) DOF per node). ``sublayers`` splits each
                         ply into numerical layers for thick plies. ``condensed=True`` gives
                         the 6-DOF section from static condensation.

Generalised section
-------------------
With enrichment amplitudes a_j = [a_jx, a_jy] the displacement field is

    u(z) = u0 + z beta + sum_j H_j(z) a_j,      w(z) = w0,

so the in-plane strain is eps(z) = E(z) e with e = [eps0, kappa, grad a_1, ...] and the
transverse shear strain is gamma(z) = G(z) s with s = [gamma0, a_1, ...]. The element
integrates C_ee = int E^T Qbar E dz and C_ss = int G^T Qbar_s G dz (no shear correction:
the enrichment carries the warping that the correction factor otherwise approximates).
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass
from typing import List, Optional, Sequence, Tuple

import numpy as np

from .laminate_hygrothermal import NULL_STATE, HygrothermalEngine, HygrothermalState, ThroughThicknessState
from .laminate_mechanics import Laminate
from .stage_log import stage

# [u_x, u_y] <-> shear order [gamma_yz, gamma_xz]
SWAP = np.array([[0.0, 1.0], [1.0, 0.0]])
_GAUSS3 = (np.array([-np.sqrt(0.6), 0.0, np.sqrt(0.6)]), np.array([5.0, 8.0, 5.0]) / 9.0)
# Polynomial degree of the strain operator E(z) on one basis interval: the
# enrichment functions are piecewise linear (ThroughThicknessBasis).
_BASIS_DEGREE = 1


def _gauss_rule(degree: int) -> Tuple[np.ndarray, np.ndarray]:
    """Gauss-Legendre points and weights on [-1, 1] exact for polynomials of ``degree``; at least three points."""
    n = max(3, (degree + 2) // 2)
    if n == 3:
        return _GAUSS3
    pts, wts = np.polynomial.legendre.leggauss(n)
    return pts, wts


# ---------------------------------------------------------------------------
# Place of a theory in the hierarchy
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class TheoryKinematics:
    """Where a through-thickness theory sits in the hierarchy, and what it assumes.

    Every theory of the package writes the displacement as (R4.1),
    u(z) = u0 + z beta + sum_j H_j(z) a_j with w(z) = w0, and differs only in the
    rotations and the enrichment functions H_j; this record states which [R11].

    Parameters
    ----------
    rank : int
        Sort key of the hierarchy: a theory with a larger rank has at least the
        kinematic freedom of every theory below it. The built-in ranks are spaced
        by 10 so that a theory can be placed between two others.
    family : str
        ``"equivalent single layer"``, ``"zig-zag"`` or ``"layerwise"``.
    inplane : str
        The in-plane displacement through the thickness.
    transverse : str
        The transverse displacement through the thickness.
    shear_strain : str
        The transverse shear strain through the thickness.
    extra_fields : str
        Fields per node beyond the 6 of a shell (u0, v0, w0, beta_x, beta_y and the
        drilling rotation), as a formula in the number of layers N.
    adds : str
        What the theory adds to the one below it in the hierarchy.
    """

    rank: int
    family: str
    inplane: str
    transverse: str
    shear_strain: str
    extra_fields: str
    adds: str


# ---------------------------------------------------------------------------
# Section containers
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class SectionStiffness:
    """The 6-DOF shell section of a laminate under one kinematic theory.

    Parameters
    ----------
    abd : numpy.ndarray
        6 x 6 matrix relating [N; M] to [eps0; kappa].
    shear : numpy.ndarray
        2 x 2 matrix A_s relating the shear forces [Q_yz, Q_xz] [N/m] to the mean
        shear strains [gamma_yz, gamma_xz] [-].
    model_name : str
        Name of the theory that produced it.
    """

    abd: np.ndarray
    shear: np.ndarray
    model_name: str

    @property
    def A(self) -> np.ndarray:
        """Extensional stiffness A, the upper-left 3 x 3 block of ABD [N/m]."""
        return self.abd[:3, :3]

    @property
    def B(self) -> np.ndarray:
        """Coupling stiffness B, the off-diagonal 3 x 3 block of ABD [N]."""
        return self.abd[:3, 3:]

    @property
    def D(self) -> np.ndarray:
        """Bending stiffness D, the lower-right 3 x 3 block of ABD [N m]."""
        return self.abd[3:, 3:]


@dataclass(frozen=True)
class ThroughThicknessBasis:
    """Continuous, piecewise-linear in-plane enrichment functions H_j(z).

    The displacement through the thickness is u(z) = u0 + z beta + sum_j H_j(z) a_j,
    where the amplitudes a_j = [a_jx, a_jy] are extra fields of the shell [R4].

    Parameters
    ----------
    z_nodes : numpy.ndarray
        Shape (n,): heights where the functions are tabulated, including every
        ply interface [m].
    values : numpy.ndarray
        Shape (m, n, 2, 2): H_j at those heights, mapping the amplitude
        [a_x, a_y] to the displacement [u_x, u_y] [-].
    signature : tuple
        Identifies the meaning of the amplitudes; two sections may share enriched
        degrees of freedom only when their signatures are equal.
    labels : tuple of str, optional
        A name per function.
    """

    z_nodes: np.ndarray
    values: np.ndarray
    signature: Tuple
    labels: Tuple[str, ...] = ()

    @property
    def n_functions(self) -> int:
        """Number of enrichment functions m."""
        return int(self.values.shape[0])

    def segment(self, z: float, side: str = "above") -> int:
        """Index of the tabulation interval that contains ``z``.

        Parameters
        ----------
        z : float
            Height [m].
        side : {"above", "below"}, optional
            At a node, take the interval above or below it. Default ``"above"``.

        Returns
        -------
        int
        """
        tol = 1e-12 * max(abs(self.z_nodes[-1] - self.z_nodes[0]), 1.0)
        if side == "above":
            i = int(np.searchsorted(self.z_nodes, z + tol, side="right")) - 1
        else:
            i = int(np.searchsorted(self.z_nodes, z - tol, side="left")) - 1
        return int(np.clip(i, 0, len(self.z_nodes) - 2))

    def evaluate(self, z: float, side: str = "above") -> Tuple[np.ndarray, np.ndarray]:
        """The functions and their z-derivatives at height ``z``.

        Parameters
        ----------
        z : float
            Height [m].
        side : {"above", "below"}, optional
            At a node, use the interval above or below it. Default ``"above"``.

        Returns
        -------
        H : numpy.ndarray
            Shape (m, 2, 2) [-].
        dH : numpy.ndarray
            Shape (m, 2, 2), dH/dz [1/m].
        """
        i = self.segment(z, side)
        z0, z1 = self.z_nodes[i], self.z_nodes[i + 1]
        slope = (self.values[:, i + 1] - self.values[:, i]) / (z1 - z0)
        return self.values[:, i] + slope * (z - z0), slope


def membrane_operator(H: np.ndarray) -> np.ndarray:
    """In-plane strain operator of one enrichment function.

    For u = H a, the in-plane strain is Phi @ [a_x,x, a_x,y, a_y,x, a_y,y].

    Parameters
    ----------
    H : numpy.ndarray
        2 x 2 value of the function at one height.

    Returns
    -------
    numpy.ndarray
        3 x 4 matrix Phi.
    """
    return np.array(
        [
            [H[0, 0], 0.0, H[0, 1], 0.0],
            [0.0, H[1, 0], 0.0, H[1, 1]],
            [H[1, 0], H[0, 0], H[1, 1], H[0, 1]],
        ]
    )


def strain_operators_at(basis: Optional[ThroughThicknessBasis], z: float, side: str = "above") -> Tuple[np.ndarray, np.ndarray]:
    """Strain operators E(z) and G(z) of the generalised section at height ``z``.

    eps(z) = E(z) e with e = [eps0, kappa, grad a_1, ...] and
    gamma(z) = G(z) s with s = [gamma0, a_1, ...] [R4].

    Parameters
    ----------
    basis : ThroughThicknessBasis or None
        The enrichment; ``None`` for the 6-DOF theories.
    z : float
        Height [m].
    side : {"above", "below"}, optional
        At a node of the basis, use the interval above or below. Default
        ``"above"``.

    Returns
    -------
    E : numpy.ndarray
        Shape (3, 6 + 4 m).
    G : numpy.ndarray
        Shape (2, 2 + 2 m).
    """
    m = 0 if basis is None else basis.n_functions
    E = np.zeros((3, 6 + 4 * m))
    E[:, :3] = np.eye(3)
    E[:, 3:6] = z * np.eye(3)
    G = np.zeros((2, 2 + 2 * m))
    G[:, :2] = np.eye(2)
    if basis is not None and m:
        H, dH = basis.evaluate(z, side)
        for j in range(m):
            E[:, 6 + 4 * j : 10 + 4 * j] = membrane_operator(H[j])
            G[:, 2 + 2 * j : 4 + 2 * j] = SWAP @ dH[j]
    return E, G


def _segments(laminate: Laminate, basis: Optional[ThroughThicknessBasis]) -> List[Tuple[float, float, int]]:
    """(z_bottom, z_top, ply index) intervals on which every operator is linear in z."""
    z = laminate.z_interfaces if basis is None else basis.z_nodes
    out = []
    for z0, z1 in zip(z[:-1], z[1:]):
        out.append((float(z0), float(z1), laminate.ply_index_at(0.5 * (z0 + z1))))
    return out


@dataclass(frozen=True)
class GeneralizedSection:
    """Section matrices of a shell with optional through-thickness enrichment.

    ``C_ee`` relates the in-plane resultants to e = [eps0, kappa, grad a_1, ...]
    and ``C_ss`` the shear resultants to s = [gamma0, a_1, ...]. Without
    enrichment C_ee is ABD and C_ss is A_s, so the classical theories are the
    case m = 0 [R4].

    Parameters
    ----------
    C_ee : numpy.ndarray
        Shape (6 + 4 m, 6 + 4 m).
    C_ss : numpy.ndarray
        Shape (2 + 2 m, 2 + 2 m).
    basis : ThroughThicknessBasis or None
        The enrichment.
    condensed : SectionStiffness
        The 6-DOF section of the same theory.
    """

    C_ee: np.ndarray
    C_ss: np.ndarray
    basis: Optional[ThroughThicknessBasis]
    condensed: SectionStiffness

    @property
    def n_functions(self) -> int:
        """Number of enrichment functions m (0 without enrichment)."""
        return 0 if self.basis is None else self.basis.n_functions

    @property
    def n_extra_dofs(self) -> int:
        """Extra degrees of freedom per node, 2 m."""
        return 2 * self.n_functions

    # condensed views kept for callers that only need ABD / A_s

    @property
    def abd(self) -> np.ndarray:
        """ABD of the 6-DOF section (6 x 6)."""
        return self.condensed.abd

    @property
    def shear(self) -> np.ndarray:
        """A_s of the 6-DOF section (2 x 2) [N/m]."""
        return self.condensed.shear

    @property
    def A(self) -> np.ndarray:
        """Extensional stiffness A [N/m]."""
        return self.condensed.A

    @property
    def B(self) -> np.ndarray:
        """Coupling stiffness B [N]."""
        return self.condensed.B

    @property
    def D(self) -> np.ndarray:
        """Bending stiffness D [N m]."""
        return self.condensed.D

    @property
    def model_name(self) -> str:
        """Name of the theory."""
        return self.condensed.model_name


def generalized_section(model: "SectionModel", laminate: Laminate) -> GeneralizedSection:
    """Generalised section matrices of one laminate under one theory.

    C_ee = int E^T Qbar E dz and C_ss = int G^T Qbar_s G dz, integrated exactly with
    three Gauss points per interval [R4]. A stage report named
    ``laminate_mechanics`` is logged when it returns.

    Parameters
    ----------
    model : SectionModel
        The kinematic theory.
    laminate : Laminate
        The laminate.

    Returns
    -------
    GeneralizedSection
    """
    with stage("laminate_constitutive_model", "laminate_mechanics") as rec:
        rec.set("stations", 1)
        condensed = model.section_stiffness(laminate)
        basis = model.enrichment(laminate)
        if basis is None:
            return GeneralizedSection(condensed.abd, condensed.shear, None, condensed)
        m = basis.n_functions
        C_ee = np.zeros((6 + 4 * m, 6 + 4 * m))
        C_ss = np.zeros((2 + 2 * m, 2 + 2 * m))
        pts, wts = _GAUSS3
        for z0, z1, k in _segments(laminate, basis):
            ply = laminate.plies[k]
            half, mid = 0.5 * (z1 - z0), 0.5 * (z1 + z0)
            for g, w in zip(pts, wts):
                E, G = strain_operators_at(basis, mid + half * g)
                C_ee += E.T @ ply.Q_bar @ E * (w * half)
                C_ss += G.T @ ply.Q_bar_s @ G * (w * half)
        return GeneralizedSection(0.5 * (C_ee + C_ee.T), 0.5 * (C_ss + C_ss.T), basis, condensed)


def generalized_hygrothermal(
    laminate: Laminate, basis: Optional[ThroughThicknessBasis], state: ThroughThicknessState, engine: HygrothermalEngine
) -> np.ndarray:
    """Hygrothermal resultants of the generalised section.

    int E(z)^T Qbar eps_ht(z) dz; without enrichment, [N_ht; M_ht] [R7].

    E(z) is linear on each basis interval (degree ``_BASIS_DEGREE``), so for a
    free strain of degree p the integrand has degree 1 + p. Gauss-Legendre with
    n = max(3, ceil((p + 2) / 2)) points per interval is exact for it; a
    :class:`HygrothermalState` (p = 1) keeps the three-point rule.

    Parameters
    ----------
    laminate : Laminate
        The laminate.
    basis : ThroughThicknessBasis or None
        The enrichment.
    state : ThroughThicknessState
        The non-mechanical state.
    engine : HygrothermalEngine
        Computes the free strains.

    Returns
    -------
    numpy.ndarray
        Shape (6 + 4 m,).
    """
    m = 0 if basis is None else basis.n_functions
    out = np.zeros(6 + 4 * m)
    if state.is_null:
        return out
    if basis is None:
        N, M = engine.resultants(laminate, state)
        out[:3], out[3:6] = N, M
        return out
    pts, wts = _GAUSS3
    if not isinstance(state, HygrothermalState):
        degree = max(len(engine.free_strain_polynomial(laminate, k, state)) for k in range(laminate.n_plies)) - 1
        pts, wts = _gauss_rule(_BASIS_DEGREE + degree)
    for z0, z1, k in _segments(laminate, basis):
        ply = laminate.plies[k]
        half, mid = 0.5 * (z1 - z0), 0.5 * (z1 + z0)
        for g, w in zip(pts, wts):
            z = mid + half * g
            E, _ = strain_operators_at(basis, z)
            out += E.T @ ply.Q_bar @ engine.free_strain_in_ply(laminate, k, state, z) * (w * half)
    return out


def integrate_abd(laminate: Laminate) -> np.ndarray:
    """The classical laminate ABD matrix.

    A = sum Qbar h, B = sum Qbar (z_t^2 - z_b^2) / 2 and
    D = sum Qbar (z_t^3 - z_b^3) / 3, with z measured from the reference surface,
    so an offset laminate has B != 0 [R3].

    Parameters
    ----------
    laminate : Laminate
        The laminate.

    Returns
    -------
    numpy.ndarray
        6 x 6 matrix [[A, B], [B, D]] relating [N; M] to [eps0; kappa]:
        A [N/m], B [N], D [N m].

    Examples
    --------
    >>> from laminate_constitutive_model import Laminate, create_default_library, integrate_abd
    >>> card = create_default_library().get("T300/5208")
    >>> lam = Laminate.from_angles(card, [0, 90, 90, 0], ply_thickness=0.25e-3)
    >>> ABD = integrate_abd(lam)
    >>> ABD.shape, bool(abs(ABD[:3, 3:]).max() < 1e-6)
    ((6, 6), True)
    """
    A = np.zeros((3, 3))
    B = np.zeros((3, 3))
    D = np.zeros((3, 3))
    for ply, (z_b, z_t) in zip(laminate.plies, laminate.ply_bounds()):
        A += ply.Q_bar * (z_t - z_b)
        B += ply.Q_bar * (z_t**2 - z_b**2) / 2.0
        D += ply.Q_bar * (z_t**3 - z_b**3) / 3.0
    return np.block([[A, B], [B, D]])


_PLY_FACE = {
    "bottom": lambda zb, zt: zb,
    "mid": lambda zb, zt: 0.5 * (zb + zt),
    "top": lambda zb, zt: zt,
}


@dataclass(frozen=True)
class PlyStressStrain:
    """Ply stress and strain sampled through a laminate, one row per sample.

    eps(z) = eps0 + z kappa, plus the enrichment strains sum_j M(H_j(z)) grad a_j when
    the section carries them, with z measured from the reference surface (the pair
    :func:`integrate_abd` uses). ``strain_mechanical`` is the total strain less the
    free hygrothermal expansion, and stress_global = Qbar @ strain_mechanical [R8].

    Parameters
    ----------
    ply_index : numpy.ndarray
        Shape (n,): index of the ply of each sample, 0 at the bottom.
    position : numpy.ndarray
        Shape (n,): ``"bottom"``, ``"mid"`` or ``"top"``.
    z : numpy.ndarray
        Shape (n,): height of each sample [m].
    strain_global : numpy.ndarray
        Shape (n, 3): total strain [ex, ey, gxy] [-].
    strain_mechanical : numpy.ndarray
        Shape (n, 3): mechanical strain in global axes [-].
    strain_material : numpy.ndarray
        Shape (n, 3): mechanical strain [e1, e2, g12] in ply axes [-].
    stress_global : numpy.ndarray
        Shape (n, 3): stress [sx, sy, txy] [Pa].
    stress_material : numpy.ndarray
        Shape (n, 3): stress [s1, s2, t12] in ply axes [Pa].
    """

    ply_index: np.ndarray
    position: np.ndarray
    z: np.ndarray
    strain_global: np.ndarray
    strain_mechanical: np.ndarray
    strain_material: np.ndarray
    stress_global: np.ndarray
    stress_material: np.ndarray


def _enrichment_gradients(
    laminate: Laminate, section: Optional[SectionModel | GeneralizedSection], grad_a
) -> Tuple[Optional[ThroughThicknessBasis], np.ndarray]:
    """The basis of ``section`` and its amplitude gradients, shape (m, 4), checked against each other."""
    if section is None:
        if grad_a is not None:
            raise ValueError("grad_a needs the section whose enrichment functions it multiplies")
        return None, np.zeros((0, 4))
    basis = section.basis if isinstance(section, GeneralizedSection) else section.enrichment(laminate)
    m = 0 if basis is None else basis.n_functions
    if grad_a is None:
        if m:
            raise ValueError(f"the section has {m} enrichment function(s): grad_a, shape ({m}, 4), is required")
        return None, np.zeros((0, 4))
    gradients = np.asarray(grad_a, dtype=float)
    if gradients.size != 4 * m or gradients.shape not in ((m, 4), (4 * m,)):
        raise ValueError(f"grad_a must have shape ({m}, 4) for this section; got {gradients.shape}")
    if basis is not None:
        z, tol = laminate.z_interfaces, 1e-9 * laminate.thickness
        nearest = np.abs(np.subtract.outer(z, basis.z_nodes)).min(axis=1)
        ends = np.abs(basis.z_nodes[[0, -1]] - z[[0, -1]])
        if max(nearest.max(), ends.max()) > tol:
            raise ValueError("the section was built for a laminate with other ply interfaces")
    return basis, gradients.reshape(m, 4)


def ply_stress_strain(
    laminate: Laminate,
    eps0,
    kappa,
    *,
    positions: Sequence[str] = ("bottom", "mid", "top"),
    state: Optional[ThroughThicknessState] = None,
    engine: Optional[HygrothermalEngine] = None,
    section: Optional[SectionModel | GeneralizedSection] = None,
    grad_a=None,
) -> PlyStressStrain:
    """In-plane ply stress and strain from the generalised strains of a section.

    Without ``section`` the strain is eps0 + z kappa, which is complete for the 6-DOF
    theories (CLPT, FSDT and the condensed ones). The full zig-zag and layerwise
    theories add sum_j M(H_j(z)) grad a_j (R4.3); pass their ``section`` and
    ``grad_a`` to include it [R8].

    Parameters
    ----------
    laminate : Laminate
        The laminate.
    eps0 : array_like
        Mid-plane strain [ex, ey, gxy] about the reference surface [-].
    kappa : array_like
        Curvature [kx, ky, kxy] [1/m].
    positions : sequence of str, optional
        Where in each ply: any of ``"bottom"``, ``"mid"``, ``"top"``. Default all
        three.
    state : ThroughThicknessState, optional
        A non-mechanical state (:class:`HygrothermalState` or
        :class:`ThroughThicknessProfile`); its free strain is taken off the
        strain before the stress is computed.
    engine : HygrothermalEngine, optional
        Computes the free expansion; a new one by default.
    section : SectionModel or GeneralizedSection, optional
        The theory, or the section it gave for this laminate, that ``eps0``,
        ``kappa`` and ``grad_a`` come from. Default ``None``: no enrichment.
    grad_a : array_like, optional
        Shape (m, 4), or the same values flat: gradients [a_x,x, a_x,y, a_y,x, a_y,y]
        of the m enrichment amplitudes, the entries of e after ``eps0`` and
        ``kappa`` [-]. Required when ``section`` has enrichment functions.

    Returns
    -------
    PlyStressStrain
        One row per ply and position, bottom ply first.

    Raises
    ------
    ValueError
        If a position is not bottom, mid or top; if ``section`` has enrichment
        functions and ``grad_a`` is missing or of another shape; if ``grad_a`` is
        given without a ``section``; or if a ``GeneralizedSection`` was built for
        other ply interfaces.

    Examples
    --------
    >>> import numpy as np
    >>> from laminate_constitutive_model import (
    ...     Laminate, create_default_library, integrate_abd, ply_stress_strain)
    >>> card = create_default_library().get("T300/5208")
    >>> lam = Laminate.from_angles(card, [0, 90, 90, 0], ply_thickness=0.25e-3)
    >>> eps0 = np.linalg.solve(integrate_abd(lam)[:3, :3], [100e3, 0.0, 0.0])
    >>> out = ply_stress_strain(lam, eps0, np.zeros(3), positions=("mid",))
    >>> out.stress_material.shape
    (4, 3)
    """
    e0 = np.asarray(eps0, dtype=float).reshape(3)
    k = np.asarray(kappa, dtype=float).reshape(3)
    if state is None:
        state = NULL_STATE
    ht = engine or HygrothermalEngine()
    basis, gradients = _enrichment_gradients(laminate, section, grad_a)
    unknown = [p for p in positions if p not in _PLY_FACE]
    if unknown:
        raise ValueError(f"positions must be bottom, mid or top; got {unknown}")
    rows: dict[str, list] = {key: [] for key in ("ply", "pos", "z", "eg", "em", "emat", "sg", "sm")}
    for i, (ply, (zb, zt)) in enumerate(zip(laminate.plies, laminate.ply_bounds())):
        for pos in positions:
            z = float(_PLY_FACE[pos](zb, zt))
            eps = e0 + z * k
            if basis is not None:
                H, _ = basis.evaluate(z, "below" if pos == "top" else "above")
                eps = eps + sum(membrane_operator(Hj) @ g for Hj, g in zip(H, gradients))
            eps_ht = np.zeros(3) if state.is_null else ht.free_strain_in_ply(laminate, i, state, z)
            eps_m = eps - eps_ht
            sigma = ply.Q_bar @ eps_m
            rows["ply"].append(i)
            rows["pos"].append(pos)
            rows["z"].append(z)
            rows["eg"].append(eps)
            rows["em"].append(eps_m)
            rows["emat"].append(ply.to_material_strain(eps_m))
            rows["sg"].append(sigma)
            rows["sm"].append(ply.to_material_stress(sigma))
    return PlyStressStrain(
        np.asarray(rows["ply"], dtype=int),
        np.asarray(rows["pos"]),
        np.asarray(rows["z"], dtype=float),
        np.asarray(rows["eg"], dtype=float),
        np.asarray(rows["em"], dtype=float),
        np.asarray(rows["emat"], dtype=float),
        np.asarray(rows["sg"], dtype=float),
        np.asarray(rows["sm"], dtype=float),
    )


def integrate_shear(laminate: Laminate) -> np.ndarray:
    """Transverse shear stiffness sum Qbar_s h, without a correction factor.

    Parameters
    ----------
    laminate : Laminate
        The laminate.

    Returns
    -------
    numpy.ndarray
        2 x 2 matrix [N/m].
    """
    return sum((p.Q_bar_s * p.thickness for p in laminate.plies), np.zeros((2, 2)))


def harmonic_shear_stiffness(laminate: Laminate) -> np.ndarray:
    """Effective transverse shear modulus of plies in series (uniform shear stress).

    G = (sum S_k h_k / h)^-1 with S_k = (Qbar_s^k)^-1 [R5].

    Parameters
    ----------
    laminate : Laminate
        The laminate.

    Returns
    -------
    numpy.ndarray
        2 x 2 matrix [Pa].
    """
    h = laminate.thickness
    S_mean = sum(np.linalg.inv(p.Q_bar_s) * p.thickness for p in laminate.plies) / h
    return np.linalg.inv(S_mean)


def equilibrium_shear_correction(laminate: Laminate) -> np.ndarray:
    """Energy-consistent shear correction factors from cylindrical bending [R4].

    For each direction the shear stress that equilibrates a linearly varying bending
    stress, ``tau(z) = Q / D int_{z_b}^{z} E (zeta - z_n) dzeta`` with ``E`` the ply's
    ``Qbar_11`` (or ``Qbar_22``), ``z_n`` the neutral axis and ``D = int E (z - z_n)^2``,
    stores ``Q^2 / 2 int tau^2 / G dz``. Matching ``Q^2 / (2 A)`` gives the section's
    shear stiffness ``A = (int tau^2 / G dz)^-1`` and ``k = A / int G dz`` (R4.13). A
    homogeneous section gives ``k = 5/6``; a sandwich gives ``A`` close to ``G_c d^2 / t_c``.

    Parameters
    ----------
    laminate : Laminate
        The laminate.

    Returns
    -------
    numpy.ndarray
        ``(k_yz, k_xz)``, the order of the rows of ``transverse_shear_matrix``.
    """
    bounds = laminate.ply_bounds()
    xg, wg = np.polynomial.legendre.leggauss(3)
    out = np.zeros(2)
    for r, (i_bend, i_shear) in enumerate(((1, 0), (0, 1))):  # yz: bending in y; xz: bending in x
        E = np.array([float(p.Q_bar[i_bend, i_bend]) for p in laminate.plies])
        G = np.array([float(p.Q_bar_s[i_shear, i_shear]) for p in laminate.plies])
        zb = np.array([b[0] for b in bounds])
        zt = np.array([b[1] for b in bounds])
        h = zt - zb
        zn = float(np.sum(E * (zt**2 - zb**2) / 2.0) / np.sum(E * h))
        D = float(np.sum(E * ((zt - zn) ** 3 - (zb - zn) ** 3) / 3.0))
        tau0, flex = 0.0, 0.0
        for k in range(laminate.n_plies):
            z = 0.5 * (zb[k] + zt[k]) + 0.5 * h[k] * xg
            tau = tau0 + E[k] * ((z - zn) ** 2 - (zb[k] - zn) ** 2) / (2.0 * D)
            flex += 0.5 * h[k] * float(np.sum(wg * tau**2)) / G[k]
            tau0 += E[k] * ((zt[k] - zn) ** 2 - (zb[k] - zn) ** 2) / (2.0 * D)
        out[r] = (1.0 / flex) / float(np.sum(G * h))
    return out


# ---------------------------------------------------------------------------
# Interfaces
# ---------------------------------------------------------------------------
class SectionModel(ABC):
    """Interface of a theory that turns a laminate into shell section stiffness.

    This is the contract a shell element builds on [R11]. An element that keeps
    6 degrees of freedom per node uses :meth:`section_stiffness` (ABD and A_s). An
    element that carries a theory's through-thickness fields uses
    :meth:`generalized_section`, whose ``C_ee`` and ``C_ss`` act on the strain
    measures of (R4.1) and whose ``basis`` gives the functions H_j(z); it adds
    :meth:`dofs_per_node` - 6 fields per node, and two elements may share the extra
    ones only when their ``basis.signature`` values are equal. Neither call depends
    on which theory is behind it, so an element needs no theory-specific code.

    A subclass implements :meth:`abd_matrix` and :meth:`transverse_shear_matrix`,
    and :meth:`enrichment` if it has extra fields, and sets ``name`` and
    ``kinematics``.
    """

    name: str = "section-model"
    kinematics: Optional[TheoryKinematics] = None

    @abstractmethod
    def abd_matrix(self, laminate: Laminate) -> np.ndarray:
        """Membrane-bending stiffness of the section.

        Parameters
        ----------
        laminate : Laminate
            The laminate.

        Returns
        -------
        numpy.ndarray
            6 x 6 matrix relating [N; M] to [eps0; kappa]: N [N/m], M [N m/m].
        """

    @abstractmethod
    def transverse_shear_matrix(self, laminate: Laminate) -> np.ndarray:
        """Transverse shear stiffness A_s, relating [Q_yz, Q_xz] to the mean shear strains.

        Parameters
        ----------
        laminate : Laminate
            The laminate.

        Returns
        -------
        numpy.ndarray
            2 x 2 matrix [N/m].
        """

    def section_stiffness(self, laminate: Laminate) -> SectionStiffness:
        """The 6-DOF section: ABD and A_s together.

        Parameters
        ----------
        laminate : Laminate
            The laminate.

        Returns
        -------
        SectionStiffness
        """
        return SectionStiffness(self.abd_matrix(laminate), self.transverse_shear_matrix(laminate), self.name)

    def enrichment(self, laminate: Laminate) -> Optional[ThroughThicknessBasis]:
        """Through-thickness enrichment carried as extra fields of the shell.

        Parameters
        ----------
        laminate : Laminate
            The laminate.

        Returns
        -------
        ThroughThicknessBasis or None
            ``None`` for theories with 6 degrees of freedom per node.
        """
        return None

    def generalized_section(self, laminate: Laminate) -> GeneralizedSection:
        """Generalised section matrices; see :func:`generalized_section`.

        Parameters
        ----------
        laminate : Laminate
            The laminate.

        Returns
        -------
        GeneralizedSection
        """
        return generalized_section(self, laminate)

    def dofs_per_node(self, laminate: Laminate) -> int:
        """Degrees of freedom per node of a shell element that uses this theory.

        6 for a theory without enrichment, 6 + 2 m with m enrichment functions.

        Parameters
        ----------
        laminate : Laminate
            The laminate; the count of a layerwise theory depends on its layers.

        Returns
        -------
        int
        """
        basis = self.enrichment(laminate)
        return 6 if basis is None else 6 + 2 * basis.n_functions


class ThroughThicknessRecovery(ABC):
    """Interface of a theory's distribution of transverse shear through the thickness, used for stress recovery."""

    def shear_strain_operator(self, laminate: Laminate, z: float, side: str = "above") -> np.ndarray:
        """Matrix M(z) such that the local shear strain is gamma(z) = M(z) gamma0.

        The default is the identity: uniform shear strain.

        Parameters
        ----------
        laminate : Laminate
            The laminate.
        z : float
            Height [m].
        side : {"above", "below"}, optional
            At an interface, use the ply above or below. Default ``"above"``.

        Returns
        -------
        numpy.ndarray
            2 x 2 matrix.
        """
        return np.eye(2)

    def transverse_shear_stress(
        self, laminate: Laminate, z: float, gamma0: np.ndarray, side: str = "above"
    ) -> np.ndarray:
        """Transverse shear stress at height ``z`` from the mean shear strain.

        Parameters
        ----------
        laminate : Laminate
            The laminate.
        z : float
            Height [m].
        gamma0 : array_like
            Mean shear strain [gamma_yz, gamma_xz] [-].
        side : {"above", "below"}, optional
            At an interface, use the ply above or below. Default ``"above"``.

        Returns
        -------
        numpy.ndarray
            [tau_yz, tau_xz] in global axes [Pa].
        """
        ply = laminate.plies[laminate.ply_index_at(z, side)]
        return ply.Q_bar_s @ (self.shear_strain_operator(laminate, z, side) @ np.asarray(gamma0, float))


class KinematicModel(SectionModel, ThroughThicknessRecovery):
    """A complete kinematic theory: section stiffness and shear recovery."""

    name: str = "kinematic-model"

    def __repr__(self) -> str:
        return f"{type(self).__name__}()"


# ---------------------------------------------------------------------------
# Theories
# ---------------------------------------------------------------------------
class CLPTModel(KinematicModel):
    """Classical laminated plate theory (Kirchhoff), shear-rigid.

    A C0 shell element imposes the Kirchhoff constraint gamma = 0 with a penalty
    shear stiffness A_s = penalty * sum Qbar_s h. Transverse shear stress is
    recovered from the shear resultant with the parabolic equilibrium profile
    tau(z) = 3 / (2 h) (1 - 4 zeta^2 / h^2) Q, zeta measured from the mid-plane,
    rather than from Qbar_s gamma(z) as in the other theories [R3].

    Parameters
    ----------
    penalty : float, optional
        Penalty factor on sum Qbar_s h. Default 1000.

    Raises
    ------
    ValueError
        If ``penalty`` is not positive.
    """

    name = "CLPT"
    kinematics = TheoryKinematics(
        rank=10,
        family="equivalent single layer",
        inplane="u0 + z beta, linear in z, with beta = -grad w0 (Kirchhoff-Love)",
        transverse="w0, constant",
        shear_strain="zero (imposed by a penalty)",
        extra_fields="0",
        adds="the base of the hierarchy: membrane and bending only",
    )

    def __init__(self, penalty: float = 1.0e3):
        if penalty <= 0.0:
            raise ValueError("penalty must be positive")
        self.penalty = float(penalty)

    def abd_matrix(self, laminate: Laminate) -> np.ndarray:
        """ABD from :func:`integrate_abd`.

        Parameters
        ----------
        laminate : Laminate
            The laminate.

        Returns
        -------
        numpy.ndarray
            6 x 6 matrix relating [N; M] to [eps0; kappa]: N [N/m], M [N m/m].
        """
        return integrate_abd(laminate)

    def transverse_shear_matrix(self, laminate: Laminate) -> np.ndarray:
        """Penalty shear stiffness, penalty * sum Qbar_s h.

        Parameters
        ----------
        laminate : Laminate
            The laminate.

        Returns
        -------
        numpy.ndarray
            2 x 2 matrix [N/m].
        """
        return self.penalty * integrate_shear(laminate)

    def transverse_shear_stress(self, laminate, z, gamma0, side="above"):
        """Transverse shear stress from the parabolic profile of the shear resultant.

        Parameters
        ----------
        laminate : Laminate
            The laminate.
        z : float
            Height [m].
        gamma0 : array_like
            Mean shear strain [gamma_yz, gamma_xz] [-].
        side : {"above", "below"}, optional
            Not used: the profile is continuous.

        Returns
        -------
        numpy.ndarray
            [tau_yz, tau_xz] [Pa].
        """
        h = laminate.thickness
        zeta = z - laminate.offset
        resultant = self.transverse_shear_matrix(laminate) @ np.asarray(gamma0, float)
        return 1.5 / h * (1.0 - 4.0 * zeta * zeta / (h * h)) * resultant


class FSDTModel(KinematicModel):
    """First-order shear deformation theory (Mindlin-Reissner).

    A_s = k sum Qbar_s h, with shear correction factor k [R4].

    Parameters
    ----------
    shear_correction : float or "equilibrium", optional
        k, in (0, 1]. Default 5/6. ``"equilibrium"`` takes each direction's energy-consistent
        factor from ``equilibrium_shear_correction`` (R4.13), with
        ``A_s,ij = sqrt(k_i k_j) sum Qbar_s,ij h``; use it for sandwich and strongly graded
        stacks, where 5/6 lets the stiff faces hide a soft core.

    Raises
    ------
    ValueError
        If ``shear_correction`` is outside (0, 1] and not ``"equilibrium"``.
    """

    name = "FSDT"
    kinematics = TheoryKinematics(
        rank=20,
        family="equivalent single layer",
        inplane="u0 + z beta, linear in z, beta independent (Mindlin-Reissner)",
        transverse="w0, constant",
        shear_strain="constant through the thickness, scaled by k",
        extra_fields="0",
        adds="transverse shear deformation, with a shear correction factor k",
    )

    def __init__(self, shear_correction: float | str = 5.0 / 6.0):
        self.shear_correction: float | str
        if isinstance(shear_correction, str):
            if shear_correction != "equilibrium":
                raise ValueError("shear_correction must lie in (0, 1] or be 'equilibrium'")
            self.shear_correction = shear_correction
            return
        if not 0.0 < shear_correction <= 1.0:
            raise ValueError("shear_correction must lie in (0, 1]")
        self.shear_correction = float(shear_correction)

    def abd_matrix(self, laminate: Laminate) -> np.ndarray:
        """ABD from :func:`integrate_abd`.

        Parameters
        ----------
        laminate : Laminate
            The laminate.

        Returns
        -------
        numpy.ndarray
            6 x 6 matrix relating [N; M] to [eps0; kappa]: N [N/m], M [N m/m].
        """
        return integrate_abd(laminate)

    def transverse_shear_matrix(self, laminate: Laminate) -> np.ndarray:
        """Corrected shear stiffness, k sum Qbar_s h.

        Parameters
        ----------
        laminate : Laminate
            The laminate.

        Returns
        -------
        numpy.ndarray
            2 x 2 matrix [N/m].
        """
        if isinstance(self.shear_correction, str):
            k = np.sqrt(equilibrium_shear_correction(laminate))
            return np.outer(k, k) * integrate_shear(laminate)
        return self.shear_correction * integrate_shear(laminate)


class RefinedZigZagModel(KinematicModel):
    """Refined zig-zag theory (Tessler, Di Sciuva and Gherlone).

    The in-plane displacement is u(z) = u0 + z theta + phi(z) psi with phi
    piecewise linear. Continuity of transverse shear stress across every interface
    gives the ply shear strains gamma_k = S_k G gamma0, with S_k = (Qbar_s^k)^-1
    and G the series shear modulus (``harmonic_shear_stiffness``). The zig-zag
    slope of ply k is beta_k = S_k G - I, and phi vanishes on both faces [R5].

    By default the zig-zag amplitudes are independent fields of the shell (8
    degrees of freedom per node), with gamma(z) = gamma0 + beta_k psi. With
    ``condensed=True`` they are tied to the mean shear, psi = gamma0, which keeps 6
    per node with A_s = h G. A laminate whose plies all have the same shear
    stiffness has no zig-zag and has 6 per node either way.

    Parameters
    ----------
    condensed : bool, optional
        Tie the amplitudes to the mean shear. Default False.
    """

    name = "RZT"
    kinematics = TheoryKinematics(
        rank=40,
        family="zig-zag",
        inplane="u0 + z beta + phi(z) psi, phi piecewise linear and zero on both faces",
        transverse="w0, constant",
        shear_strain="piecewise constant, one value per ply",
        extra_fields="2 (0 if condensed or the plies share one shear stiffness)",
        adds="a ply-wise zig-zag in u that makes the shear stress continuous, with no k",
    )

    def __init__(self, condensed: bool = False):
        self.condensed = bool(condensed)

    def __repr__(self) -> str:
        return f"RefinedZigZagModel(condensed={self.condensed})"

    def abd_matrix(self, laminate: Laminate) -> np.ndarray:
        """ABD from :func:`integrate_abd`.

        Parameters
        ----------
        laminate : Laminate
            The laminate.

        Returns
        -------
        numpy.ndarray
            6 x 6 matrix relating [N; M] to [eps0; kappa]: N [N/m], M [N m/m].
        """
        return integrate_abd(laminate)

    def effective_shear_modulus(self, laminate: Laminate) -> np.ndarray:
        """Series shear modulus G, see ``harmonic_shear_stiffness``.

        Parameters
        ----------
        laminate : Laminate
            The laminate.

        Returns
        -------
        numpy.ndarray
            2 x 2 matrix [Pa].
        """
        return harmonic_shear_stiffness(laminate)

    def transverse_shear_matrix(self, laminate: Laminate) -> np.ndarray:
        """Shear stiffness A_s = h G.

        Parameters
        ----------
        laminate : Laminate
            The laminate.

        Returns
        -------
        numpy.ndarray
            2 x 2 matrix [N/m].
        """
        return laminate.thickness * self.effective_shear_modulus(laminate)

    def compliance_jumps(self, laminate: Laminate) -> np.ndarray:
        """Jump of the shear compliance, Delta S = S_k - S_{k-1}, at each internal interface.

        Parameters
        ----------
        laminate : Laminate
            The laminate.

        Returns
        -------
        numpy.ndarray
            Shape (n_plies - 1, 2, 2) [1/Pa].
        """
        S = [np.linalg.inv(p.Q_bar_s) for p in laminate.plies]
        return np.array([S[k] - S[k - 1] for k in range(1, len(S))]).reshape(-1, 2, 2)

    def zigzag_slopes(self, laminate: Laminate) -> np.ndarray:
        """Zig-zag slope of each ply, beta_k = S_k G - I.

        Parameters
        ----------
        laminate : Laminate
            The laminate.

        Returns
        -------
        numpy.ndarray
            Shape (n_plies, 2, 2) [-].
        """
        G = self.effective_shear_modulus(laminate)
        return np.array([np.linalg.inv(p.Q_bar_s) @ G - np.eye(2) for p in laminate.plies])

    def slope_discontinuities(self, laminate: Laminate) -> np.ndarray:
        """Jump of the zig-zag slope at each internal interface, Delta S G.

        Parameters
        ----------
        laminate : Laminate
            The laminate.

        Returns
        -------
        numpy.ndarray
            Shape (n_plies - 1, 2, 2) [-].
        """
        G = self.effective_shear_modulus(laminate)
        return np.array([dS @ G for dS in self.compliance_jumps(laminate)]).reshape(-1, 2, 2)

    def zigzag_interface_values(self, laminate: Laminate) -> np.ndarray:
        """Value of the zig-zag function phi at each interface; zero at both faces.

        Parameters
        ----------
        laminate : Laminate
            The laminate.

        Returns
        -------
        numpy.ndarray
            Shape (n_plies + 1, 2, 2) [m].
        """
        betas = self.zigzag_slopes(laminate)
        values = [np.zeros((2, 2))]
        for beta, ply in zip(betas, laminate.plies):
            values.append(values[-1] + beta * ply.thickness)
        return np.array(values)

    def zigzag_function(self, laminate: Laminate, z: float, side: str = "above") -> np.ndarray:
        """The zig-zag function phi at height ``z``.

        Parameters
        ----------
        laminate : Laminate
            The laminate.
        z : float
            Height [m].
        side : {"above", "below"}, optional
            At an interface, use the ply above or below. Default ``"above"``.

        Returns
        -------
        numpy.ndarray
            2 x 2 matrix [m].
        """
        k = laminate.ply_index_at(z, side)
        phi_bottom = self.zigzag_interface_values(laminate)[k]
        return phi_bottom + self.zigzag_slopes(laminate)[k] * (z - laminate.z_interfaces[k])

    def shear_strain_operator(self, laminate, z, side="above"):
        """Shear strain operator I + beta_k of the ply at ``z``.

        Parameters
        ----------
        laminate : Laminate
            The laminate.
        z : float
            Height [m].
        side : {"above", "below"}, optional
            At an interface, use the ply above or below. Default ``"above"``.

        Returns
        -------
        numpy.ndarray
            2 x 2 matrix.
        """
        k = laminate.ply_index_at(z, side)
        return np.eye(2) + self.zigzag_slopes(laminate)[k]

    def enrichment(self, laminate: Laminate) -> Optional[ThroughThicknessBasis]:
        """The zig-zag function as a one-function enrichment.

        Parameters
        ----------
        laminate : Laminate
            The laminate.

        Returns
        -------
        ThroughThicknessBasis or None
            ``None`` when ``condensed`` is True or the laminate has no zig-zag.
        """
        if self.condensed:
            return None
        betas = self.zigzag_slopes(laminate)
        if np.max(np.abs(betas)) < 1e-10:
            return None  # homogeneous shear stiffness: no zig-zag
        # amplitude a = SWAP psi drives [u_x, u_y]; H = SWAP phi SWAP so that SWAP H' = beta SWAP
        phi = self.zigzag_interface_values(laminate)
        values = np.array([[SWAP @ p @ SWAP for p in phi]])
        return ThroughThicknessBasis(laminate.z_interfaces.copy(), values, ("RZT",), ("zigzag",))

    def zigzag_stiffness(self, laminate: Laminate) -> dict:
        """Generalised section stiffnesses of the zig-zag field.

        The zig-zag displacement is [u_x, u_y] = H(z) psi with psi = [psi_yz, psi_xz]
        and H = P phi(z), P swapping the [yz, xz] rows into [x, y]. With the amplitude
        gradient g = [psi_yz,x, psi_yz,y, psi_xz,x, psi_xz,y] the extra in-plane strain
        is Phi(z) g.

        Parameters
        ----------
        laminate : Laminate
            The laminate.

        Returns
        -------
        dict
            ``"B_phi"`` = int Qbar Phi dz (3 x 4), ``"D_phi"`` = int z Qbar Phi dz
            (3 x 4), ``"D_phiphi"`` = int Phi^T Qbar Phi dz (4 x 4) and the series
            shear modulus ``"G"`` (2 x 2).
        """
        G = self.effective_shear_modulus(laminate)
        betas = self.zigzag_slopes(laminate)
        phis = self.zigzag_interface_values(laminate)
        B_phi = np.zeros((3, 4))
        D_phi = np.zeros((3, 4))
        D_pp = np.zeros((4, 4))
        gauss, weights = _GAUSS3
        for k, (ply, (z_b, z_t)) in enumerate(zip(laminate.plies, laminate.ply_bounds())):
            half = 0.5 * (z_t - z_b)
            for g, w in zip(gauss, weights):
                z = 0.5 * (z_t + z_b) + half * g
                Phi = membrane_operator(SWAP @ (phis[k] + betas[k] * (z - z_b)))
                B_phi += ply.Q_bar @ Phi * w * half
                D_phi += ply.Q_bar @ Phi * z * w * half
                D_pp += Phi.T @ ply.Q_bar @ Phi * w * half
        return {"B_phi": B_phi, "D_phi": D_phi, "D_phiphi": D_pp, "G": G}


@dataclass(frozen=True)
class LayerwiseThicknessMatrices:
    """Thickness matrices of the linear layerwise theory.

    Parameters
    ----------
    membrane : numpy.ndarray
        Shape (3 (N + 1), 3 (N + 1)): blocks A^{IJ} = sum_k int Qbar_k Phi_I Phi_J dz
        over the N + 1 interfaces.
    shear : numpy.ndarray
        Shape (2 (N + 2), 2 (N + 2)): shear energy matrix for the unknowns
        [U_0, ..., U_N, grad w], two components each.
    projection : numpy.ndarray
        Shape (3 (N + 1), 6): map from [eps0; kappa] to the interface strains.
    z_interfaces : numpy.ndarray
        Interface heights [m].
    """

    membrane: np.ndarray
    shear: np.ndarray
    projection: np.ndarray
    z_interfaces: np.ndarray


class LayerwiseModel(KinematicModel):
    """Linear (Reddy-type) layerwise theory with independent interface planes.

    Each interface I carries its own in-plane displacement U_I(x, y); inside a
    layer the displacement is linear between the interfaces, and w is constant
    through the thickness. As an enrichment this is the field u0 + z beta plus hat
    functions at the internal interfaces: 6 standard and 2 (n_layers - 1) extra
    degrees of freedom per node [R6].

    With ``condensed=True`` the theory is reduced to a 6-DOF section: ABD =
    P^T A_LW P, where P imposes the planar interface field eps_I = eps0 + z_I kappa,
    and A_s by static condensation of the interface sliding modes for a given mean
    shear strain.

    Parameters
    ----------
    condensed : bool, optional
        Reduce to the 6-DOF section. Default False.
    sublayers : int, optional
        Numerical layers per ply, for thick plies. Default 1.

    Raises
    ------
    ValueError
        If ``sublayers`` is less than 1.
    """

    name = "Layerwise"
    kinematics = TheoryKinematics(
        rank=50,
        family="layerwise",
        inplane="piecewise linear: an independent in-plane displacement on every interface",
        transverse="w0, constant",
        shear_strain="piecewise constant, one independent value per layer",
        extra_fields="2 (N - 1) for N layers (0 if condensed)",
        adds="independent interface displacements: any piecewise-linear u",
    )

    def __init__(self, condensed: bool = False, sublayers: int = 1):
        if int(sublayers) < 1:
            raise ValueError("sublayers must be >= 1")
        self.condensed = bool(condensed)
        self.sublayers = int(sublayers)

    def __repr__(self) -> str:
        return f"LayerwiseModel(condensed={self.condensed}, sublayers={self.sublayers})"

    def layer_heights(self, laminate: Laminate) -> np.ndarray:
        """Interfaces of the numerical layers, every ply split into ``sublayers`` layers.

        Parameters
        ----------
        laminate : Laminate
            The laminate.

        Returns
        -------
        numpy.ndarray
            Heights, bottom to top [m].
        """
        z = [laminate.z_interfaces[0]]
        for z_b, z_t in laminate.ply_bounds():
            z.extend(np.linspace(z_b, z_t, self.sublayers + 1)[1:])
        return np.array(z, dtype=float)

    def enrichment(self, laminate: Laminate) -> Optional[ThroughThicknessBasis]:
        """Hat functions at the internal layer interfaces.

        Parameters
        ----------
        laminate : Laminate
            The laminate.

        Returns
        -------
        ThroughThicknessBasis or None
            ``None`` when ``condensed`` is True or there is a single layer.
        """
        if self.condensed:
            return None
        z = self.layer_heights(laminate)
        n_internal = len(z) - 2
        if n_internal < 1:
            return None  # a single layer is already spanned by u0 + z beta
        values = np.zeros((n_internal, len(z), 2, 2))
        for j in range(n_internal):
            values[j, j + 1] = np.eye(2)
        labels = tuple(f"interface_{j + 1}" for j in range(n_internal))
        return ThroughThicknessBasis(z, values, ("Layerwise", len(z)), labels)

    def thickness_matrices(self, laminate: Laminate) -> LayerwiseThicknessMatrices:
        """Thickness matrices of the theory, one layer per ply.

        Parameters
        ----------
        laminate : Laminate
            The laminate.

        Returns
        -------
        LayerwiseThicknessMatrices
        """
        n_if = laminate.n_plies + 1
        membrane = np.zeros((3 * n_if, 3 * n_if))
        shear = np.zeros((2 * (n_if + 1), 2 * (n_if + 1)))
        g = slice(2 * n_if, 2 * n_if + 2)  # grad w block
        for k, ply in enumerate(laminate.plies):
            h = ply.thickness
            i, j = k, k + 1
            mi, mj = slice(3 * i, 3 * i + 3), slice(3 * j, 3 * j + 3)
            membrane[mi, mi] += ply.Q_bar * h / 3.0
            membrane[mj, mj] += ply.Q_bar * h / 3.0
            membrane[mi, mj] += ply.Q_bar * h / 6.0
            membrane[mj, mi] += ply.Q_bar * h / 6.0
            # gamma_k = (U_j - U_i)/h + grad w; energy density integrated over the ply.
            si, sj = slice(2 * i, 2 * i + 2), slice(2 * j, 2 * j + 2)
            Qs = ply.Q_bar_s
            shear[si, si] += Qs / h
            shear[sj, sj] += Qs / h
            shear[si, sj] -= Qs / h
            shear[sj, si] -= Qs / h
            shear[sj, g] += Qs
            shear[g, sj] += Qs
            shear[si, g] -= Qs
            shear[g, si] -= Qs
            shear[g, g] += Qs * h
        projection = np.zeros((3 * n_if, 6))
        for I, z in enumerate(laminate.z_interfaces):
            projection[3 * I : 3 * I + 3, :3] = np.eye(3)
            projection[3 * I : 3 * I + 3, 3:] = z * np.eye(3)
        return LayerwiseThicknessMatrices(membrane, shear, projection, laminate.z_interfaces.copy())

    def abd_matrix(self, laminate: Laminate) -> np.ndarray:
        """ABD as the projection of the layerwise membrane matrix onto planar fields.

        Parameters
        ----------
        laminate : Laminate
            The laminate.

        Returns
        -------
        numpy.ndarray
            6 x 6 matrix relating [N; M] to [eps0; kappa]: N [N/m], M [N m/m].
        """
        tm = self.thickness_matrices(laminate)
        return tm.projection.T @ tm.membrane @ tm.projection

    def _condensation(self, laminate: Laminate) -> Tuple[np.ndarray, np.ndarray]:
        """Return (A_s, slope operators) from condensing the layerwise shear field.

        Rigid in-plane translation of all interfaces and the (grad w, rotation) gauge
        carry no shear energy; both are removed by fixing U_0 = 0 and grad w = 0, which
        leaves the interface displacements U_1..U_N with the constraint U_N / h = gamma0.
        """
        tm = self.thickness_matrices(laminate)
        n_if = laminate.n_plies + 1
        keep = np.arange(2, 2 * n_if)  # U_1..U_N
        K = tm.shear[np.ix_(keep, keep)]
        C = np.zeros((2, keep.size))
        C[:, -2:] = np.eye(2) / laminate.thickness
        K_inv_Ct = np.linalg.solve(K, C.T)
        A_s = np.linalg.inv(C @ K_inv_Ct)
        # Optimal interface displacements per unit mean shear: q = K^-1 C^T A_s gamma0.
        q_per_gamma = K_inv_Ct @ A_s  # (2N, 2)
        U = np.vstack([np.zeros((2, 2)), q_per_gamma]).reshape(n_if, 2, 2)
        slopes = np.array(
            [(U[k + 1] - U[k]) / ply.thickness for k, ply in enumerate(laminate.plies)]
        )
        return A_s, slopes

    def transverse_shear_matrix(self, laminate: Laminate) -> np.ndarray:
        """Shear stiffness A_s by static condensation of the interface sliding modes.

        Parameters
        ----------
        laminate : Laminate
            The laminate.

        Returns
        -------
        numpy.ndarray
            2 x 2 matrix [N/m].
        """
        A_s, _ = self._condensation(laminate)
        return 0.5 * (A_s + A_s.T)

    def shear_strain_operator(self, laminate, z, side="above"):
        """Shear strain operator of the condensed field in the ply at ``z``.

        Parameters
        ----------
        laminate : Laminate
            The laminate.
        z : float
            Height [m].
        side : {"above", "below"}, optional
            At an interface, use the ply above or below. Default ``"above"``.

        Returns
        -------
        numpy.ndarray
            2 x 2 matrix.
        """
        _, slopes = self._condensation(laminate)
        return slopes[laminate.ply_index_at(z, side)]
