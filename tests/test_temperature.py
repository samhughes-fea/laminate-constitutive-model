"""Temperature-dependent materials: linear interpolation between tabulated cards (R7)."""

import pytest

from laminate_constitutive_model import (
    Laminate,
    HygrothermalState,
    TemperatureDependentMaterial,
    apply_operating_temperature,
    laminate_at_temperature,
)


@pytest.fixture
def table(cfrp):
    hot = cfrp.with_elastic(cfrp.elastic.with_updates(E2=0.6 * cfrp.elastic.E2, G12=0.5 * cfrp.elastic.G12))
    return TemperatureDependentMaterial({20.0: cfrp, 120.0: hot}, name=cfrp.name)


def test_interpolation_is_linear_between_cards(cfrp, table):
    card = table.at_temperature(70.0)
    assert card.elastic.E2 == pytest.approx(0.8 * cfrp.elastic.E2, rel=1e-12)
    assert card.elastic.G12 == pytest.approx(0.75 * cfrp.elastic.G12, rel=1e-12)
    assert card.elastic.E1 == pytest.approx(cfrp.elastic.E1, rel=1e-12)
    assert table.at_temperature(20.0).elastic == cfrp.elastic


def test_outside_the_table(cfrp, table):
    with pytest.raises(ValueError):
        table.at_temperature(150.0)
    held = TemperatureDependentMaterial(dict(zip((20.0, 120.0), table.cards)), extrapolate=True)
    assert held.at_temperature(150.0).elastic.E2 == pytest.approx(0.6 * cfrp.elastic.E2, rel=1e-12)


def test_laminate_at_temperature_replaces_matching_plies(cfrp, aluminium, table):
    lam = Laminate.from_angles(cfrp, [0, 90], 0.25e-3)
    hot = laminate_at_temperature(lam, {cfrp.name: table}, 120.0)
    assert all(p.material.elastic.E2 == pytest.approx(0.6 * cfrp.elastic.E2) for p in hot.plies)
    assert [p.angle for p in hot.plies] == [0.0, 90.0]
    other = Laminate.from_angles(aluminium, [0], 1e-3)
    assert laminate_at_temperature(other, {cfrp.name: table}, 120.0).plies[0].material is aluminium


def test_cards_without_strengths_interpolate_without_them(cfrp):
    from dataclasses import replace

    bare = replace(cfrp, strength=None)
    hot = bare.with_elastic(bare.elastic.with_updates(E2=0.6 * bare.elastic.E2))
    assert TemperatureDependentMaterial({20.0: bare, 120.0: hot}).at_temperature(70.0).strength is None
    with pytest.raises(ValueError, match="strengths"):
        TemperatureDependentMaterial({20.0: cfrp, 120.0: hot})


def test_apply_operating_temperature_is_deprecated_and_still_works(cfrp, table):
    """Deprecated for shell-fem's own copy (#45); it warns and keeps working until removed."""

    class Element:
        def __init__(self, element_id, laminate):
            self.element_id, self.laminate = element_id, laminate

        def with_laminate(self, laminate):
            return Element(self.element_id, laminate)

    class Mesh:
        def __init__(self, elements):
            self.elements = list(elements)

        def replace_element(self, element):
            self.elements[element.element_id] = element

    class LoadCase:
        def state_for(self, element_id):
            return HygrothermalState(delta_temperature=100.0)

    mesh = Mesh([Element(0, Laminate.from_angles(cfrp, [0, 90], 0.25e-3))])
    with pytest.warns(DeprecationWarning, match="shell_fem.apply_operating_temperature"):
        apply_operating_temperature(mesh, LoadCase(), {cfrp.name: table}, reference_temperature=20.0)
    assert mesh.elements[0].laminate.plies[0].material.elastic.E2 == pytest.approx(0.6 * cfrp.elastic.E2)


@pytest.mark.parametrize("named_by", ["table", "coldest card"])
def test_laminate_is_evaluated_again_when_the_table_has_another_name(cfrp, table, named_by):
    """The second temperature replaces the first, whatever the table is called (D6 MT-005)."""
    from dataclasses import replace

    cards = dict(zip((20.0, 120.0), table.cards))
    if named_by == "table":
        other = TemperatureDependentMaterial(cards, name="table A")
    else:
        other = TemperatureDependentMaterial({**cards, 20.0: replace(cfrp, name="RT card")})
    tables = {cfrp.name: other}
    cold = laminate_at_temperature(Laminate.from_angles(cfrp, [0, 90], 0.25e-3), tables, 20.0)
    hot = laminate_at_temperature(cold, tables, 120.0)
    assert all(p.material.elastic.E2 == pytest.approx(0.6 * cfrp.elastic.E2) for p in hot.plies)
    assert {p.material.name for p in hot.plies} == {f"{cfrp.name} [T=120]"}
