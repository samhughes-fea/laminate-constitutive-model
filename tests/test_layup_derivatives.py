"""Layup derivatives (angle and thickness), checked against central differences [R12].

Every check uses the mixed tolerance |d - d_fd| <= 1e-6 (|d_fd| + scale), with scale
the largest entry of the block, so entries that are exactly zero (B of a symmetric
stack) are judged against the block rather than against themselves.
"""

import numpy as np
import pytest

from laminate_constitutive_model import (
    FIXED_SURFACES,
    ElasticProperties3D,
    HygrothermalEngine,
    HygrothermalProperties,
    HygrothermalState,
    Laminate,
    MaterialCard,
    Ply,
    abd_derivatives,
    free_resultant_derivatives,
    integrate_abd,
    interface_derivatives,
    q_bar_from_invariants,
    rotate_stiffness_3d,
    rotate_stiffness_3d_derivative,
    rotate_strain_3d_derivative,
    shear_transformation,
    strain_rotation_3d,
    strain_rotation_3d_derivative,
    stress_rotation_3d,
    stress_rotation_3d_derivative,
    stiffness_invariants,
    transform_reduced_stiffness,
    transform_reduced_stiffness_derivative,
    transform_shear_stiffness_derivative,
    transverse_shear_derivatives,
)
from laminate_constitutive_model.laminate_mechanics import transform_shear_stiffness

RTOL = 1e-6
H_DEG = 1e-2
ANGLES = [-75.0, -30.0, 0.0, 17.0, 45.0, 90.0, 130.0]


def _assert_close(d, fd, scale=None):
    d, fd = np.asarray(d), np.asarray(fd)
    scale = np.abs(fd).max() if scale is None else scale
    assert scale > 0.0
    err = np.abs(d - fd)
    bound = RTOL * (np.abs(fd) + scale)
    assert np.all(err <= bound), f"worst {np.max(err / bound):.3g} of the tolerance"


def _assert_blocks_close(d, fd, blocks):
    """Mixed tolerance per block, since A, B and D differ in units; scale is the block's
    largest entry over every ply's derivative."""
    for rows, cols in blocks:
        fd_b = fd[..., rows, cols]
        _assert_close(d[..., rows, cols], fd_b, np.abs(fd_b).max() or np.abs(fd).max())


ABD_BLOCKS = [(slice(r, r + 3), slice(c, c + 3)) for r in (0, 3) for c in (0, 3)]


def _fd(fun, x, h):
    return (fun(x + h) - fun(x - h)) / (2.0 * h)


def _random_spd(seed, n=6, scale=1e10):
    rng = np.random.default_rng(seed)
    a = rng.standard_normal((n, n))
    return scale * (a @ a.T + n * np.eye(n))


# ---------------------------------------------------------------------------
# Ply level
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("theta", ANGLES)
def test_bond_matrix_derivatives_match_central_differences(theta):
    _assert_close(stress_rotation_3d_derivative(theta), _fd(stress_rotation_3d, theta, H_DEG))
    _assert_close(strain_rotation_3d_derivative(theta), _fd(strain_rotation_3d, theta, H_DEG))


def test_angle_derivatives_are_per_degree():
    """A derivative per radian is 180/pi times the one returned."""
    h = 1e-6
    per_rad = (stress_rotation_3d(np.degrees(0.3 + h)) - stress_rotation_3d(np.degrees(0.3 - h))) / (2 * h)
    _assert_close(stress_rotation_3d_derivative(np.degrees(0.3)) * 180.0 / np.pi, per_rad)


@pytest.mark.parametrize("theta", ANGLES)
def test_rotated_6x6_stiffness_derivative_orthotropic(cfrp, theta):
    C = cfrp.elastic.stiffness_matrix()
    _assert_close(rotate_stiffness_3d_derivative(C, theta), _fd(lambda t: rotate_stiffness_3d(C, t), theta, H_DEG))


@pytest.mark.parametrize("seed", [0, 1, 2])
@pytest.mark.parametrize("theta", [-40.0, 25.0, 110.0])
def test_rotated_6x6_stiffness_derivative_general_c(seed, theta):
    """No orthotropic assumption: a full SPD 6 x 6 C."""
    C = _random_spd(seed)
    _assert_close(rotate_stiffness_3d_derivative(C, theta), _fd(lambda t: rotate_stiffness_3d(C, t), theta, H_DEG))


@pytest.mark.parametrize("theta", ANGLES)
def test_q_bar_derivative_matches_central_differences(cfrp, theta):
    Q = cfrp.elastic.reduced_stiffness()
    fd = _fd(lambda t: transform_reduced_stiffness(Q, t), theta, H_DEG)
    _assert_close(transform_reduced_stiffness_derivative(Q, theta), fd)


def _q_bar_invariant_derivative(Q, theta_deg):
    """d Q_bar / d theta per degree, from the derivative of the invariant form (R2, R12.7)."""
    U1, U2, U3, U4, U5 = stiffness_invariants(Q)
    t = np.radians(theta_deg)
    s2, c2, s4, c4 = np.sin(2 * t), np.cos(2 * t), np.sin(4 * t), np.cos(4 * t)
    d11 = -2 * U2 * s2 - 4 * U3 * s4
    d22 = 2 * U2 * s2 - 4 * U3 * s4
    d12 = 4 * U3 * s4
    d66 = 4 * U3 * s4
    d16 = U2 * c2 + 4 * U3 * c4
    d26 = U2 * c2 - 4 * U3 * c4
    return np.pi / 180.0 * np.array([[d11, d12, d16], [d12, d22, d26], [d16, d26, d66]])


@pytest.mark.parametrize("theta", ANGLES)
def test_q_bar_derivative_matches_invariant_closed_form(cfrp, theta):
    Q = cfrp.elastic.reduced_stiffness()
    closed = _q_bar_invariant_derivative(Q, theta)
    _assert_close(transform_reduced_stiffness_derivative(Q, theta), closed)
    # and the closed form is itself the derivative of q_bar_from_invariants
    _assert_close(closed, _fd(lambda t: q_bar_from_invariants(Q, t), theta, H_DEG))


@pytest.mark.parametrize("theta", [-40.0, 25.0, 110.0])
def test_q_bar_derivative_with_coupling_terms(theta):
    """A Q with Q16 and Q26 in material axes (a monoclinic ply) is differentiated too."""
    Q = _random_spd(3, n=3)
    fd = _fd(lambda t: transform_reduced_stiffness(Q, t), theta, H_DEG)
    _assert_close(transform_reduced_stiffness_derivative(Q, theta), fd)


@pytest.mark.parametrize("theta", ANGLES)
def test_shear_stiffness_derivative(cfrp, theta):
    for Q_s in (cfrp.elastic.transverse_shear_stiffness(), np.array([[3e9, 0.4e9], [0.4e9, 5e9]])):
        fd = _fd(lambda t: transform_shear_stiffness(Q_s, t), theta, H_DEG)
        _assert_close(transform_shear_stiffness_derivative(Q_s, theta), fd)
    assert np.allclose(shear_transformation(theta).T, np.linalg.inv(shear_transformation(theta)))


@pytest.mark.parametrize("theta", ANGLES)
def test_rotated_free_strain_derivative(theta):
    """All six components, shear terms included, and a batch of strains at once."""
    eps = np.array([[2e-5, 3e-5, 3e-5, 0.0, 0.0, 0.0], [1e-5, -2e-5, 4e-5, 3e-6, -5e-6, 7e-6]])
    fd = _fd(lambda t: eps @ np.linalg.inv(strain_rotation_3d(t)).T, theta, H_DEG)
    _assert_close(rotate_strain_3d_derivative(eps, theta), fd)
    _assert_close(rotate_strain_3d_derivative(eps[1], theta), fd[1])


# ---------------------------------------------------------------------------
# Laminate level
# ---------------------------------------------------------------------------
def _hybrid_card(library):
    """A second ply material with its own expansion, so plies differ in more than angle."""
    glass = library.get("E-glass/epoxy")
    hyg = HygrothermalProperties(alpha1=6e-6, alpha2=30e-6, alpha3=32e-6, beta1=0.0, beta2=0.3, beta3=0.32)
    return MaterialCard(glass.name + " (hyg)", glass.elastic, glass.strength, hygrothermal=hyg, density=glass.density)


def _laminates(library, cfrp):
    glass = _hybrid_card(library)
    sym = Laminate.from_angles(cfrp, [0, 45, -45, 90, 90, -45, 45, 0], ply_thickness=0.125e-3)
    unsym = Laminate([Ply(cfrp, 0.2e-3, 30.0), Ply(glass, 0.35e-3, -60.0), Ply(cfrp, 0.1e-3, 10.0)], offset=0.4e-3)
    skin = Laminate.from_angles(cfrp, [0, 90, 45], ply_thickness=0.25e-3).with_offset(0.375e-3)
    return {"symmetric": sym, "hybrid-offset": unsym, "skin": skin}


def _with_ply(lam, k, *, angle=None, thickness=None, fixed_surface="mid-plane"):
    ply = lam.plies[k]
    new = Ply(ply.material, ply.thickness if thickness is None else thickness, ply.angle if angle is None else angle)
    out = lam.replace_ply(k, new)
    if thickness is not None:
        dt = thickness - ply.thickness
        shift = {"mid-plane": 0.0, "bottom": 0.5 * dt, "top": -0.5 * dt}[fixed_surface]
        out = out.with_offset(lam.offset + shift)
    return out


def _fd_angle(fun, lam, k):
    a = lam.plies[k].angle
    return (fun(_with_ply(lam, k, angle=a + H_DEG)) - fun(_with_ply(lam, k, angle=a - H_DEG))) / (2 * H_DEG)


def _fd_thickness(fun, lam, k, fixed_surface):
    t = lam.plies[k].thickness
    h = 1e-4 * t
    up = _with_ply(lam, k, thickness=t + h, fixed_surface=fixed_surface)
    down = _with_ply(lam, k, thickness=t - h, fixed_surface=fixed_surface)
    return (fun(up) - fun(down)) / (2 * h)


@pytest.mark.parametrize("fixed_surface", sorted(FIXED_SURFACES))
def test_interface_derivatives(library, cfrp, fixed_surface):
    for lam in _laminates(library, cfrp).values():
        v = interface_derivatives(lam, fixed_surface)
        for k in range(lam.n_plies):
            _assert_close(v[k], _fd_thickness(lambda L: L.z_interfaces, lam, k, fixed_surface))


def test_fixed_surface_meaning(library, cfrp):
    lam = _laminates(library, cfrp)["hybrid-offset"]
    assert np.all(interface_derivatives(lam, "bottom")[:, 0] == 0.0)
    assert np.all(interface_derivatives(lam, "top")[:, -1] == 0.0)
    v = interface_derivatives(lam, "mid-plane")
    assert np.all(v[:, 0] + v[:, -1] == 0.0)  # mid-plane (and offset) unchanged
    with pytest.raises(ValueError, match="fixed_surface"):
        interface_derivatives(lam, "reference")


@pytest.mark.parametrize("name", ["symmetric", "hybrid-offset", "skin"])
def test_abd_angle_derivative(library, cfrp, name):
    lam = _laminates(library, cfrp)[name]
    d_angle, _ = abd_derivatives(lam)
    fd = np.array([_fd_angle(integrate_abd, lam, k) for k in range(lam.n_plies)])
    _assert_blocks_close(d_angle, fd, ABD_BLOCKS)


@pytest.mark.parametrize("fixed_surface", sorted(FIXED_SURFACES))
@pytest.mark.parametrize("name", ["symmetric", "hybrid-offset", "skin"])
def test_abd_thickness_derivative(library, cfrp, name, fixed_surface):
    lam = _laminates(library, cfrp)[name]
    _, d_thickness = abd_derivatives(lam, fixed_surface)
    fd = np.array([_fd_thickness(integrate_abd, lam, k, fixed_surface) for k in range(lam.n_plies)])
    _assert_blocks_close(d_thickness, fd, ABD_BLOCKS)


def test_symmetric_b_derivative_is_zero_for_a_symmetric_change(cfrp):
    """Thickening both outer plies of a symmetric stack together keeps B = 0."""
    lam = Laminate.from_angles(cfrp, [0, 45, 45, 0], ply_thickness=0.125e-3)
    _, d_t = abd_derivatives(lam)
    assert np.abs(d_t[0, :3, 3:] + d_t[3, :3, 3:]).max() < 1e-9 * np.abs(d_t[0, :3, :3]).max()


STATES = {
    "uniform": HygrothermalState(delta_temperature=-120.0),
    "gradient": HygrothermalState(delta_temperature=-80.0, temperature_gradient=4e4),
    "moist": HygrothermalState(delta_temperature=30.0, delta_moisture=0.01, moisture_gradient=-12.0),
}
NM_BLOCKS = [(slice(0, 3),), (slice(3, 6),)]


def _assert_nm_close(d, fd):
    for (rows,) in NM_BLOCKS:
        _assert_close(d[..., rows], fd[..., rows], np.abs(fd[..., rows]).max() or np.abs(fd).max())


@pytest.mark.parametrize("state", sorted(STATES))
@pytest.mark.parametrize("name", ["symmetric", "hybrid-offset", "skin"])
def test_free_resultant_angle_derivative(library, cfrp, name, state):
    lam = _laminates(library, cfrp)[name]
    engine = HygrothermalEngine()
    d_angle, _ = free_resultant_derivatives(lam, STATES[state])
    fd = np.array([_fd_angle(lambda L: engine.resultant_vector(L, STATES[state]), lam, k) for k in range(lam.n_plies)])
    _assert_nm_close(d_angle, fd)


@pytest.mark.parametrize("fixed_surface", sorted(FIXED_SURFACES))
@pytest.mark.parametrize("state", sorted(STATES))
@pytest.mark.parametrize("name", ["symmetric", "hybrid-offset", "skin"])
def test_free_resultant_thickness_derivative(library, cfrp, name, state, fixed_surface):
    lam = _laminates(library, cfrp)[name]
    engine = HygrothermalEngine()
    _, d_thickness = free_resultant_derivatives(lam, STATES[state], fixed_surface)
    fd = np.array([_fd_thickness(lambda L: engine.resultant_vector(L, STATES[state]), lam, k, fixed_surface)
                   for k in range(lam.n_plies)])
    _assert_nm_close(d_thickness, fd)


def test_null_state_gives_zero(library, cfrp):
    lam = _laminates(library, cfrp)["symmetric"]
    d_angle, d_thickness = free_resultant_derivatives(lam, HygrothermalState())
    assert not d_angle.any() and not d_thickness.any()


def test_isotropic_ply_has_no_angle_derivative():
    iso = MaterialCard("iso", ElasticProperties3D.isotropic(70e9, 0.33), None,
                       hygrothermal=HygrothermalProperties(alpha1=23e-6, alpha2=23e-6))
    lam = Laminate.from_angles(iso, [0, 30, 60], ply_thickness=1e-3)
    d_abd, _ = abd_derivatives(lam)
    d_nm, _ = free_resultant_derivatives(lam, HygrothermalState(delta_temperature=50.0, temperature_gradient=1e3))
    assert np.abs(d_abd).max() < 1e-12 * np.abs(integrate_abd(lam)).max()
    assert np.abs(d_nm).max() < 1e-6


# ---------------------------------------------------------------------------
# A general (monoclinic) C from AnisotropicProperties3D
# ---------------------------------------------------------------------------
def _monoclinic_laminate(cfrp):
    """Plies of a C that is monoclinic about z (an orthotropic C turned by 25 degrees and
    given as a material), so Q has Q16, Q26 and Q_s an off-diagonal in material axes."""
    from laminate_constitutive_model import AnisotropicProperties3D, is_monoclinic_z, is_orthotropic

    C = rotate_stiffness_3d(cfrp.elastic.stiffness_matrix(), 25.0)
    assert is_monoclinic_z(C) and not is_orthotropic(C)
    card = MaterialCard("monoclinic", AnisotropicProperties3D(C), None,
                        hygrothermal=HygrothermalProperties(alpha1=-0.5e-6, alpha2=28e-6, beta2=0.4))
    return Laminate([Ply(card, 0.2e-3, 10.0), Ply(cfrp, 0.15e-3, -50.0), Ply(card, 0.3e-3, 75.0)], offset=0.1e-3)


@pytest.mark.parametrize("theta", [-40.0, 25.0, 110.0])
def test_general_c_ply_level_derivatives(cfrp, theta):
    lam = _monoclinic_laminate(cfrp)
    ply = lam.plies[0]
    C = ply.material.elastic.stiffness_matrix()
    assert abs(ply.Q[0, 2]) > 0.0 and abs(ply.Q_s[0, 1]) > 0.0
    _assert_close(rotate_stiffness_3d_derivative(C, theta), _fd(lambda t: rotate_stiffness_3d(C, t), theta, H_DEG))
    _assert_close(transform_reduced_stiffness_derivative(ply.Q, theta),
                  _fd(lambda t: transform_reduced_stiffness(ply.Q, t), theta, H_DEG))
    _assert_close(transform_shear_stiffness_derivative(ply.Q_s, theta),
                  _fd(lambda t: transform_shear_stiffness(ply.Q_s, t), theta, H_DEG))


@pytest.mark.parametrize("fixed_surface", sorted(FIXED_SURFACES))
def test_general_c_laminate_derivatives(cfrp, fixed_surface):
    lam = _monoclinic_laminate(cfrp)
    n = lam.n_plies
    d_angle, d_thickness = abd_derivatives(lam, fixed_surface)
    _assert_blocks_close(d_angle, np.array([_fd_angle(integrate_abd, lam, k) for k in range(n)]), ABD_BLOCKS)
    fd = np.array([_fd_thickness(integrate_abd, lam, k, fixed_surface) for k in range(n)])
    _assert_blocks_close(d_thickness, fd, ABD_BLOCKS)
    engine = HygrothermalEngine()
    state = STATES["gradient"]
    nm_angle, nm_thickness = free_resultant_derivatives(lam, state, fixed_surface)
    _assert_nm_close(nm_angle, np.array([_fd_angle(lambda L: engine.resultant_vector(L, state), lam, k)
                                         for k in range(n)]))
    _assert_nm_close(nm_thickness, np.array([_fd_thickness(lambda L: engine.resultant_vector(L, state), lam, k,
                                                           fixed_surface) for k in range(n)]))


# ---------------------------------------------------------------------------
# The full expansion tensor (shear terms alpha12, beta12)
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("fixed_surface", sorted(FIXED_SURFACES))
def test_full_expansion_tensor_free_resultant_derivatives(cfrp, fixed_surface):
    """alpha12 and beta12 in material axes, as a monoclinic material has them."""
    from laminate_constitutive_model import AnisotropicProperties3D

    C = rotate_stiffness_3d(cfrp.elastic.stiffness_matrix(), 25.0)
    hyg = HygrothermalProperties.from_vectors([1e-6, 25e-6, 27e-6, 0.0, 0.0, -9e-6],
                                              [0.0, 0.3, 0.32, 0.0, 0.0, 0.07])
    card = MaterialCard("monoclinic-hyg", AnisotropicProperties3D(C), None, hygrothermal=hyg)
    lam = Laminate([Ply(card, 0.2e-3, 10.0), Ply(cfrp, 0.15e-3, -50.0), Ply(card, 0.3e-3, 75.0)], offset=-0.2e-3)
    engine = HygrothermalEngine()
    state = STATES["moist"]
    n = lam.n_plies
    nm_angle, nm_thickness = free_resultant_derivatives(lam, state, fixed_surface)
    _assert_nm_close(nm_angle, np.array([_fd_angle(lambda L: engine.resultant_vector(L, state), lam, k)
                                         for k in range(n)]))
    _assert_nm_close(nm_thickness, np.array([_fd_thickness(lambda L: engine.resultant_vector(L, state), lam, k,
                                                           fixed_surface) for k in range(n)]))
    # the rotated expansion vector, shear term included
    _assert_close(rotate_strain_3d_derivative(hyg.alpha_vector(), 10.0),
                  _fd(lambda t: np.linalg.solve(strain_rotation_3d(t), hyg.alpha_vector()), 10.0, H_DEG))


# ---------------------------------------------------------------------------
# Per-ply profiles in the ply-local coordinate zeta
# ---------------------------------------------------------------------------
def _profile_case(library, cfrp):
    from laminate_constitutive_model import ThroughThicknessProfile

    lam = _laminates(library, cfrp)["hybrid-offset"]
    profile = ThroughThicknessProfile.per_ply(
        temperature=[[-60.0, 15.0, 8.0], -40.0, [-20.0, -30.0, 0.0, 5.0]],
        moisture=[0.0, [0.01, 0.004, -0.002], 0.005],
        eigenstrain=[[-2e-4, -3e-4, 0.0, 0.0, 0.0, 1e-5], [[0.0] * 6, [-1e-4, 2e-4, 0.0, 0.0, 0.0, -3e-5]], [0.0] * 6],
    )
    return lam, profile


def test_profile_free_resultant_angle_derivative(library, cfrp):
    lam, profile = _profile_case(library, cfrp)
    engine = HygrothermalEngine()
    d_angle, _ = free_resultant_derivatives(lam, profile)
    fd = np.array([_fd_angle(lambda L: engine.resultant_vector(L, profile), lam, k) for k in range(lam.n_plies)])
    _assert_nm_close(d_angle, fd)


@pytest.mark.parametrize("fixed_surface", sorted(FIXED_SURFACES))
def test_profile_free_resultant_thickness_derivative(library, cfrp, fixed_surface):
    """A profile in zeta stretches with its ply: the same profile on the changed stack."""
    lam, profile = _profile_case(library, cfrp)
    engine = HygrothermalEngine()
    _, d_thickness = free_resultant_derivatives(lam, profile, fixed_surface)
    fd = np.array([_fd_thickness(lambda L: engine.resultant_vector(L, profile), lam, k, fixed_surface)
                   for k in range(lam.n_plies)])
    _assert_nm_close(d_thickness, fd)


def test_linear_profile_differs_from_state_only_in_the_thickness_derivative(library, cfrp):
    """from_state gives the same field, so the same angle derivative; under a thickness
    change the state stays in place and the profile stretches, so those differ."""
    from laminate_constitutive_model import ThroughThicknessProfile

    lam = _laminates(library, cfrp)["hybrid-offset"]
    state = STATES["gradient"]
    profile = ThroughThicknessProfile.from_state(state, lam)
    a_state, t_state = free_resultant_derivatives(lam, state)
    a_prof, t_prof = free_resultant_derivatives(lam, profile)
    _assert_nm_close(a_prof, a_state)
    assert np.abs(t_prof - t_state).max() > 1e-3 * np.abs(t_state).max()


def _shear_models():
    from laminate_constitutive_model import CLPTModel, FSDTModel

    return {"fsdt-5/6": FSDTModel(), "fsdt-equilibrium": FSDTModel("equilibrium"), "clpt-penalty": CLPTModel()}


def _sandwich(cfrp, tc=10e-3, tf=1e-3):
    foam = MaterialCard("foam", ElasticProperties3D.isotropic(105e6, 0.31), None)
    return Laminate([Ply(cfrp, tf, 30.0), Ply(foam, tc), Ply(cfrp, 0.5 * tf, -45.0), Ply(cfrp, tf, 0.0)])


@pytest.mark.parametrize("model", sorted(_shear_models()))
def test_transverse_shear_angle_derivative(library, cfrp, model):
    m = _shear_models()[model]
    for lam in list(_laminates(library, cfrp).values()) + [_sandwich(cfrp)]:
        d_angle, _ = transverse_shear_derivatives(lam, m)
        fd = np.array([_fd_angle(m.transverse_shear_matrix, lam, k) for k in range(lam.n_plies)])
        _assert_close(d_angle, fd)


@pytest.mark.parametrize("fixed_surface", sorted(FIXED_SURFACES))
@pytest.mark.parametrize("model", sorted(_shear_models()))
def test_transverse_shear_thickness_derivative(library, cfrp, model, fixed_surface):
    """The shear stiffness does not depend on where the stack sits: every fixed surface agrees."""
    m = _shear_models()[model]
    for lam in list(_laminates(library, cfrp).values()) + [_sandwich(cfrp)]:
        _, d_thickness = transverse_shear_derivatives(lam, m, fixed_surface)
        fd = np.array([_fd_thickness(m.transverse_shear_matrix, lam, k, fixed_surface) for k in range(lam.n_plies)])
        _assert_close(d_thickness, fd)


def test_transverse_shear_derivatives_refuse_field_theories(cfrp):
    from laminate_constitutive_model import RefinedZigZagModel

    lam = Laminate.from_angles(cfrp, [0, 90], ply_thickness=0.25e-3)
    with pytest.raises(NotImplementedError, match="FSDTModel and CLPTModel"):
        transverse_shear_derivatives(lam, RefinedZigZagModel())
