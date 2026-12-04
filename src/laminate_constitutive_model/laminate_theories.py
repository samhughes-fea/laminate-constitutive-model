"""The through-thickness theories as one hierarchy, created by name.

A shell element should choose a theory without knowing its class. This module keeps
a registry of :class:`~laminate_constitutive_model.SectionModel` factories by name,
lists them in hierarchy order (by ``kinematics.rank``), and creates one from its name
and options [R11]:

>>> from laminate_constitutive_model import available_section_models, create_section_model
>>> available_section_models()
['clpt', 'fsdt', 'rzt', 'layerwise']
>>> create_section_model("rzt", condensed=True)
RefinedZigZagModel(condensed=True)
"""

from __future__ import annotations

from typing import Callable, Dict, List

from .laminate_kinematics import (
    CLPTModel,
    FSDTModel,
    LayerwiseModel,
    RefinedZigZagModel,
    SectionModel,
)

SectionModelFactory = Callable[..., SectionModel]

SECTION_MODELS: Dict[str, SectionModelFactory] = {
    "clpt": CLPTModel,
    "fsdt": FSDTModel,
    "rzt": RefinedZigZagModel,
    "layerwise": LayerwiseModel,
}


def _rank(factory: SectionModelFactory) -> float:
    kinematics = getattr(factory, "kinematics", None)
    return float("inf") if kinematics is None else float(kinematics.rank)


def register_section_model(name: str, factory: SectionModelFactory, overwrite: bool = False) -> None:
    """Make a theory available to :func:`create_section_model` by name.

    Parameters
    ----------
    name : str
        The name, lower case by convention.
    factory : callable
        A callable that takes the theory's options as keyword arguments and
        returns a :class:`SectionModel`, usually the class itself. Give the class
        a ``kinematics`` record so that it takes its place in the hierarchy;
        without one it is listed last.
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
    if name in SECTION_MODELS and not overwrite:
        raise KeyError(f"A section model named '{name}' is already registered; pass overwrite=True to replace it")
    SECTION_MODELS[name] = factory


def available_section_models() -> List[str]:
    """The registered theory names in hierarchy order, lowest rank first.

    Returns
    -------
    list of str
        The built-in names are ``"clpt"``, ``"fsdt"``, ``"rzt"`` and
        ``"layerwise"``, in that order.
    """
    return sorted(SECTION_MODELS, key=lambda name: (_rank(SECTION_MODELS[name]), name))


def create_section_model(name: str, **options) -> SectionModel:
    """A new theory from its registered name.

    Parameters
    ----------
    name : str
        The registered name; case is ignored for the built-in names.
    **options
        Passed to the theory's constructor, for example ``condensed=True`` or
        ``shear_correction=0.8``.

    Returns
    -------
    SectionModel

    Raises
    ------
    KeyError
        If no theory has this name; the message lists the names that do.
    TypeError
        If the registered factory does not return a :class:`SectionModel`.

    Examples
    --------
    >>> from laminate_constitutive_model import Laminate, create_default_library, create_section_model
    >>> card = create_default_library().get("T300/5208")
    >>> laminate = Laminate.from_angles(card, [0, 90, 90, 0], ply_thickness=0.25e-3)
    >>> model = create_section_model("layerwise")
    >>> model.kinematics.family, model.dofs_per_node(laminate)
    ('layerwise', 12)
    """
    key = name if name in SECTION_MODELS else name.lower()
    if key not in SECTION_MODELS:
        raise KeyError(f"No section model named '{name}'; available: {', '.join(available_section_models())}")
    model = SECTION_MODELS[key](**options)
    if not isinstance(model, SectionModel):
        raise TypeError(f"The factory registered as '{key}' returned {type(model).__name__}, not a SectionModel")
    return model
