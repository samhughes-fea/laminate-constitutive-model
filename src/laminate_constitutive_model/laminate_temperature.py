"""Temperature-dependent lamina properties.

Composite properties fall with temperature, the matrix-dominated ones (E2, G12,
Yc, S12) fastest. A ``TemperatureDependentMaterial`` holds material cards measured
at several temperatures and interpolates every elastic, strength and expansion
constant linearly between them. The analysis stays linear: properties are taken at
the operating temperature of each element and held fixed for the solve.

    table = TemperatureDependentMaterial({20.0: rt_card, 120.0: hot_card})
    card = table.at_temperature(80.0)   # MaterialCard named 'IM7 [T=80]'
    hot_laminate = laminate_at_temperature(lam, {"IM7": table}, 80.0)

Setting each element of a shell model to its operating temperature is shell-fem's
job (``shell_fem.apply_operating_temperature``), built on ``laminate_at_temperature``.

Temperatures are absolute operating temperatures in whatever unit the table uses;
the hygrothermal load still works with changes from the stress-free state.
"""

from __future__ import annotations

import warnings
from dataclasses import fields, replace
from typing import Mapping, Optional, Tuple

import numpy as np

from .laminate_damping import DampingProperties
from .laminate_hygrothermal import HygrothermalProperties
from .laminate_materials import MaterialCard
from .laminate_materials_3d import AnisotropicProperties3D, ElasticProperties3D, StrengthProperties3D
from .laminate_mechanics import Laminate


def _interpolate(cls, values, weights):
    data = {}
    for f in fields(cls):
        column = [getattr(v, f.name) for v in values]
        if f.name == "reference_temperature":
            data[f.name] = column[0]
        else:
            data[f.name] = float(np.dot(weights, column))
    return cls(**data)


def _interpolate_elastic(values, weights):
    if all(isinstance(v, ElasticProperties3D) for v in values):
        return _interpolate(ElasticProperties3D, values, weights)
    # Any other elastic law: interpolate the stiffness. A convex combination of
    # positive-definite matrices is positive definite.
    C = sum(w * v.stiffness_matrix() for w, v in zip(weights, values))
    return AnisotropicProperties3D(C)


class TemperatureDependentMaterial:
    """Material cards at several temperatures, interpolated linearly between them.

    Every elastic constant, strength, expansion coefficient, loss factor and the
    density are interpolated. When every card's elastic law is :class:`ElasticProperties3D` the
    nine constants are interpolated; otherwise (any card with a general law, such
    as :class:`AnisotropicProperties3D`) the 6 x 6 stiffness is, and the card at a
    temperature carries an :class:`AnisotropicProperties3D`. The reference temperature of the expansion coefficients is taken
    from the first card [R7]. The analysis stays linear: a laminate takes its
    properties at one operating temperature.

    Parameters
    ----------
    cards : mapping of float to MaterialCard
        The card at each tabulated temperature, in the table's unit.
    name : str, optional
        Table name; default the name of the coldest card.
    extrapolate : bool, optional
        Outside the tabulated range, hold the end cards (True) or raise (False).
        Default False.

    Raises
    ------
    ValueError
        If ``cards`` is empty, or some cards have expansion coefficients (or
        strengths) and others do not.

    Examples
    --------
    >>> from laminate_constitutive_model import TemperatureDependentMaterial, create_default_library
    >>> cold = create_default_library().get("T300/5208")
    >>> hot = cold.with_elastic(cold.elastic.with_updates(E2=8.0e9))
    >>> table = TemperatureDependentMaterial({20.0: cold, 80.0: hot})
    >>> table.at_temperature(50.0).elastic.E2
    9150000000.0
    """

    def __init__(self, cards: Mapping[float, MaterialCard], name: Optional[str] = None, extrapolate: bool = False):
        if len(cards) < 1:
            raise ValueError("Give at least one temperature and card")
        self.temperatures = np.array(sorted(float(t) for t in cards))
        self.cards = [cards[t] for t in sorted(cards)]
        self.name = name or self.cards[0].name
        self.extrapolate = bool(extrapolate)
        hyg = [c.hygrothermal is None for c in self.cards]
        if any(hyg) and not all(hyg):
            raise ValueError("Either every card or no card must have hygrothermal properties")
        damping = [c.damping is None for c in self.cards]
        if any(damping) and not all(damping):
            raise ValueError("Either every card or no card must have loss factors")
        strengths = [c.strength is None for c in self.cards]
        if any(strengths) and not all(strengths):
            raise ValueError("Either every card or no card must have strengths")

    @property
    def temperature_range(self) -> Tuple[float, float]:
        """Lowest and highest tabulated temperatures, as a tuple."""
        return float(self.temperatures[0]), float(self.temperatures[-1])

    def _weights(self, temperature: float) -> np.ndarray:
        T = float(temperature)
        lo, hi = self.temperature_range
        if not lo - 1e-12 <= T <= hi + 1e-12:
            if not self.extrapolate:
                raise ValueError(f"{self.name}: temperature {T:g} is outside the tabulated range [{lo:g}, {hi:g}]")
            T = min(max(T, lo), hi)
        w = np.zeros(len(self.temperatures))
        if len(w) == 1:
            w[0] = 1.0
            return w
        i = int(np.clip(np.searchsorted(self.temperatures, T) - 1, 0, len(w) - 2))
        t0, t1 = self.temperatures[i], self.temperatures[i + 1]
        s = (T - t0) / (t1 - t0)
        w[i], w[i + 1] = 1.0 - s, s
        return w

    def at_temperature(self, temperature: float) -> MaterialCard:
        """The material card at one temperature.

        Parameters
        ----------
        temperature : float
            Operating temperature, in the table's unit.

        Returns
        -------
        MaterialCard
            Interpolated card named ``"<name> [T=<temperature>]"``.

        Raises
        ------
        ValueError
            If the temperature is outside the table and ``extrapolate`` is False.
        """
        w = self._weights(temperature)
        elastic = _interpolate_elastic([c.elastic for c in self.cards], w)
        strength = None
        if self.cards[0].strength is not None:
            strength = _interpolate(StrengthProperties3D, [c.strength for c in self.cards], w)
        hyg = None
        if self.cards[0].hygrothermal is not None:
            hyg = _interpolate(HygrothermalProperties, [c.hygrothermal for c in self.cards], w)
        damping = None
        if self.cards[0].damping is not None:
            damping = _interpolate(DampingProperties, [c.damping for c in self.cards], w)
        density = float(np.dot(w, [c.density for c in self.cards]))
        return replace(
            self.cards[0],
            name=f"{self.name} [T={float(temperature):g}]",
            elastic=elastic,
            strength=strength,
            hygrothermal=hyg,
            density=density,
            damping=damping,
        )

    def __repr__(self) -> str:
        lo, hi = self.temperature_range
        return f"TemperatureDependentMaterial({self.name!r}, {len(self.cards)} cards, {lo:g}..{hi:g})"


def _base_name(card: MaterialCard) -> str:
    return card.name.split(" [T=", 1)[0]


def laminate_at_temperature(
    laminate: Laminate, tables: Mapping[str, TemperatureDependentMaterial], temperature: float
) -> Laminate:
    """The laminate with each tabulated material taken at one temperature.

    A ply whose material name, without any ``" [T=...]"`` suffix, is a key of
    ``tables`` gets the card at ``temperature``; other plies are kept. A laminate
    already evaluated at one temperature can therefore be re-evaluated at another.
    The new card is named ``"<key> [T=<temperature>]"``, whatever the table's own name.

    Parameters
    ----------
    laminate : Laminate
        The laminate.
    tables : mapping of str to TemperatureDependentMaterial
        Tables by material name.
    temperature : float
        Operating temperature, in the tables' unit.

    Returns
    -------
    Laminate
        Same name and offset, new plies.

    Raises
    ------
    ValueError
        If the temperature is outside a table that does not extrapolate.
    """
    plies = []
    for ply in laminate.plies:
        key = _base_name(ply.material)
        table = tables.get(key)
        if table is None:
            plies.append(ply)
        else:
            # named by its key, not by the table, so that the next evaluation finds the table again
            card = table.at_temperature(temperature)
            plies.append(ply.with_material(replace(card, name=f"{key} [T={float(temperature):g}]")))
    return laminate.with_plies(plies)


def apply_operating_temperature(
    mesh, load_case, tables: Mapping[str, TemperatureDependentMaterial], reference_temperature: float
) -> None:
    """Set each element's laminate at its mid-plane operating temperature (deprecated).

    .. deprecated:: 0.9.0
        Use ``shell_fem.apply_operating_temperature``, which shell-fem owns because
        it works on shell-fem's mesh and load case, or call
        :func:`laminate_at_temperature` per element. This copy will be removed in a
        later minor release.

    ``mesh`` and ``load_case`` must have shell-fem's interface
    (``mesh.elements``, ``mesh.replace_element``, ``element.with_laminate``,
    ``load_case.state_for``). The operating temperature of an element is
    ``reference_temperature`` plus the mean temperature change of its
    hygrothermal state; gradients use the mean value.

    Parameters
    ----------
    mesh : object
        A shell-fem mesh; changed in place.
    load_case : object
        A shell-fem load case.
    tables : mapping of str to TemperatureDependentMaterial
        Tables by material name.
    reference_temperature : float
        Stress-free temperature, in the tables' unit.

    Warns
    -----
    DeprecationWarning
        Always: the function moves to shell-fem.
    """
    warnings.warn(
        "laminate_constitutive_model.apply_operating_temperature is deprecated and will be removed in a later "
        "minor release; use shell_fem.apply_operating_temperature, or laminate_at_temperature per element",
        DeprecationWarning,
        stacklevel=2,
    )
    for element in mesh.elements:
        T = reference_temperature + load_case.state_for(element.element_id).delta_temperature
        mesh.replace_element(element.with_laminate(laminate_at_temperature(element.laminate, tables, T)))
