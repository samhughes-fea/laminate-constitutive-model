"""The theory hierarchy and the section interface that shell elements use [R11]."""

import numpy as np
import pytest

from laminate_constitutive_model import (
    CLPTModel,
    FSDTModel,
    Laminate,
    LayerwiseModel,
    RefinedZigZagModel,
    SectionModel,
    TheoryKinematics,
    available_section_models,
    create_section_model,
    register_section_model,
)
from laminate_constitutive_model import laminate_theories


@pytest.fixture
def unsymmetric(cfrp):
    return Laminate.from_angles(cfrp, [0, 30, -60, 90], 0.25e-3)


@pytest.fixture
def scratch_registry():
    saved = dict(laminate_theories.SECTION_MODELS)
    yield
    laminate_theories.SECTION_MODELS.clear()
    laminate_theories.SECTION_MODELS.update(saved)


def test_built_in_theories_are_listed_in_hierarchy_order():
    assert available_section_models() == ["clpt", "fsdt", "rzt", "layerwise"]
    ranks = [create_section_model(n).kinematics.rank for n in available_section_models()]
    assert ranks == sorted(ranks) and len(set(ranks)) == len(ranks)


@pytest.mark.parametrize("cls", [CLPTModel, FSDTModel, RefinedZigZagModel, LayerwiseModel])
def test_every_built_in_theory_states_its_kinematics(cls):
    k = cls.kinematics
    assert isinstance(k, TheoryKinematics)
    assert k.family in {"equivalent single layer", "zig-zag", "layerwise"}
    assert k.transverse.startswith("w0")  # assumption A1 of R4 holds for all of them


def test_create_passes_options_and_ignores_case():
    model = create_section_model("RZT", condensed=True)
    assert isinstance(model, RefinedZigZagModel) and model.condensed
    assert create_section_model("fsdt", shear_correction=0.8).shear_correction == 0.8
    assert create_section_model("layerwise", sublayers=3).sublayers == 3


def test_unknown_name_lists_the_available_ones():
    with pytest.raises(KeyError, match="clpt, fsdt, rzt, layerwise"):
        create_section_model("tsdt")


def test_register_rejects_duplicates_and_non_callables(scratch_registry):
    with pytest.raises(KeyError):
        register_section_model("fsdt", FSDTModel)
    with pytest.raises(TypeError):
        register_section_model("bad", 42)


def test_factory_must_return_a_section_model(scratch_registry):
    register_section_model("bad", lambda: object())
    with pytest.raises(TypeError, match="not a SectionModel"):
        create_section_model("bad")


def test_registered_theory_takes_its_place_by_rank(scratch_registry):
    class Between(FSDTModel):
        name = "between"
        kinematics = TheoryKinematics(30, "equivalent single layer", "", "w0, constant", "", "0", "")

    class Unranked(FSDTModel):
        kinematics = None

    register_section_model("between", Between)
    register_section_model("unranked", Unranked)
    assert available_section_models() == ["clpt", "fsdt", "between", "rzt", "layerwise", "unranked"]


@pytest.mark.parametrize(
    "name, options, expected",
    [
        ("clpt", {}, 6),
        ("fsdt", {}, 6),
        ("rzt", {}, 8),
        ("rzt", {"condensed": True}, 6),
        ("layerwise", {}, 6 + 2 * 3),
        ("layerwise", {"sublayers": 2}, 6 + 2 * 7),
        ("layerwise", {"condensed": True}, 6),
    ],
)
def test_dofs_per_node(unsymmetric, name, options, expected):
    assert create_section_model(name, **options).dofs_per_node(unsymmetric) == expected


def test_rzt_of_a_homogeneous_laminate_has_six_dofs(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 0, 0], 0.25e-3)
    assert RefinedZigZagModel().dofs_per_node(lam) == 6


@pytest.mark.parametrize("name", ["clpt", "fsdt", "rzt", "layerwise"])
def test_section_interface_is_the_same_for_every_theory(unsymmetric, name):
    """An element needs only these calls, whatever the theory."""
    model = create_section_model(name)
    assert isinstance(model, SectionModel)
    section = model.section_stiffness(unsymmetric)
    general = model.generalized_section(unsymmetric)
    m = general.n_functions
    assert section.abd.shape == (6, 6) and section.shear.shape == (2, 2)
    assert general.C_ee.shape == (6 + 4 * m, 6 + 4 * m)
    assert general.C_ss.shape == (2 + 2 * m, 2 + 2 * m)
    assert model.dofs_per_node(unsymmetric) == 6 + general.n_extra_dofs
    assert np.allclose(general.C_ee[:6, :6], section.abd)


def test_layerwise_spans_the_zigzag_field(unsymmetric):
    """RZT's in-plane field is one member of the layerwise field: the hierarchy nests."""
    rzt = RefinedZigZagModel().enrichment(unsymmetric)
    lw = LayerwiseModel().enrichment(unsymmetric)
    assert np.allclose(rzt.z_nodes, lw.z_nodes)
    assert np.allclose(rzt.values[0, 0], 0.0) and np.allclose(rzt.values[0, -1], 0.0)
    # piecewise linear on the same nodes and zero on the faces: a sum of hats
    rebuilt = sum(lw.values[j] @ rzt.values[0, j + 1] for j in range(lw.n_functions))
    assert np.allclose(rebuilt, rzt.values[0])


def test_rzt_and_fsdt_agree_when_there_is_no_zigzag(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 0, 0], 0.25e-3)
    rzt = create_section_model("rzt").section_stiffness(lam)
    fsdt = create_section_model("fsdt", shear_correction=1.0).section_stiffness(lam)
    assert np.allclose(rzt.abd, fsdt.abd)
    assert np.allclose(rzt.shear, fsdt.shear)
