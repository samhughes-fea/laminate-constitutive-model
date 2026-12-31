"""Material cards and a repository-pattern material library."""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass, replace
from typing import Dict, Iterator, List, Optional

import numpy as np

from .laminate_damping import DampingProperties
from .laminate_hygrothermal import HygrothermalProperties
from .laminate_materials_3d import ElasticMaterial3D, ElasticProperties3D, StrengthProperties3D


@dataclass(frozen=True)
class MaterialCard:
    """A complete ply material: elastic constants, strengths, expansion coefficients and damping.

    Parameters
    ----------
    name : str
        Unique, non-empty name, the key in a :class:`MaterialLibrary`.
    elastic : ElasticMaterial3D
        Elastic law in material axes: :class:`ElasticProperties3D` (orthotropic
        constants), :class:`AnisotropicProperties3D` (any 6 x 6 stiffness) or any
        other class with the :class:`ElasticMaterial3D` methods.
    strength : StrengthProperties3D or None
        Strengths in the axes of ``elastic`` (for an anisotropic C, the axes C is
        given in, which should be the fibre axes), or ``None`` when the source publishes none
        (many blade definitions give stiffness and density only). Stiffness,
        mass and stress analysis work without them; a failure analysis raises
        (:meth:`require_strength`). No strength is ever filled in.
    hygrothermal : HygrothermalProperties, optional
        Thermal and moisture expansion coefficients. ``None`` means no expansion.
    density : float, optional
        Mass density [kg/m^3]. Default 0.
    description : str, optional
        Free text, for example the data source.
    damping : DampingProperties, optional
        Loss factors in the axes of ``elastic`` (R1 Section 3.10), from which a
        downstream code builds element or section damping matrices. ``None`` means
        undamped; no loss factor is ever filled in.

    Raises
    ------
    TypeError
        If ``elastic`` does not provide the :class:`ElasticMaterial3D` methods.
    ValueError
        If the name is empty or the density is negative.
    """

    name: str
    elastic: ElasticMaterial3D
    strength: Optional[StrengthProperties3D]
    hygrothermal: Optional[HygrothermalProperties] = None
    density: float = 0.0
    description: str = ""
    damping: Optional[DampingProperties] = None

    def __post_init__(self) -> None:
        if not self.name or not self.name.strip():
            raise ValueError("MaterialCard.name must be a non-empty string")
        if not isinstance(self.elastic, ElasticMaterial3D):
            raise TypeError(
                "MaterialCard.elastic must provide stiffness_matrix, compliance_matrix, "
                f"reduced_stiffness and transverse_shear_stiffness; got {type(self.elastic).__name__}"
            )
        if self.density < 0.0:
            raise ValueError("density must be non-negative")
        if self.damping is not None and not isinstance(self.damping, DampingProperties):
            raise TypeError(f"MaterialCard.damping must be DampingProperties or None, got {type(self.damping).__name__}")

    def loss_stiffness(self) -> np.ndarray:
        """The loss stiffness ``C''`` (6, 6) in the axes of ``elastic`` [Pa] (R1.27).

        Returns
        -------
        numpy.ndarray
            ``damping.loss_stiffness(elastic)``, or zeros when the card has no damping.
        """
        if self.damping is None:
            return np.zeros((6, 6))
        return self.damping.loss_stiffness(self.elastic)

    @property
    def has_strength(self) -> bool:
        """True when the card carries strengths."""
        return self.strength is not None

    def require_strength(self) -> StrengthProperties3D:
        """The card's strengths, for a failure analysis.

        Raises
        ------
        ValueError
            If the card has none (its source publishes no strengths).
        """
        if self.strength is None:
            raise ValueError(f"material {self.name!r} has no strengths: its source publishes none, "
                             "so no failure criterion can be evaluated for it")
        return self.strength

    def with_elastic(self, elastic: ElasticMaterial3D, suffix: str = "") -> "MaterialCard":
        """Copy with a different elastic law.

        Parameters
        ----------
        elastic : ElasticMaterial3D
            The new elastic law.
        suffix : str, optional
            Appended to the name of the copy; by default the name is kept.

        Returns
        -------
        MaterialCard
            The copy; strengths, expansion coefficients and loss factors are unchanged.
        """
        name = f"{self.name}{suffix}" if suffix else self.name
        return replace(self, name=name, elastic=elastic)


class MaterialNotFoundError(KeyError):
    """Raised when no card in a repository has the requested name (a ``KeyError``)."""


class DuplicateMaterialError(ValueError):
    """Raised when a name is registered twice without ``overwrite=True`` (a ``ValueError``)."""


class MaterialRepository(ABC):
    """Interface of a store of material cards keyed by name; :class:`MaterialLibrary` is the in-memory one."""

    @abstractmethod
    def register(self, card: MaterialCard, overwrite: bool = False) -> None:
        """Store a card under ``card.name``.

        Parameters
        ----------
        card : MaterialCard
            The card to store.
        overwrite : bool, optional
            Replace a card of the same name. Default False.

        Raises
        ------
        DuplicateMaterialError
            If the name is taken and ``overwrite`` is False.
        """

    @abstractmethod
    def get(self, name: str) -> MaterialCard:
        """The card with this name.

        Parameters
        ----------
        name : str
            Card name.

        Returns
        -------
        MaterialCard

        Raises
        ------
        MaterialNotFoundError
            If no card has this name.
        """

    @abstractmethod
    def remove(self, name: str) -> None:
        """Delete the card with this name.

        Parameters
        ----------
        name : str
            Card name.

        Raises
        ------
        MaterialNotFoundError
            If no card has this name.
        """

    @abstractmethod
    def names(self) -> List[str]:
        """Every registered name, in registration order.

        Returns
        -------
        list of str
        """

    def contains(self, name: str) -> bool:
        """Whether a card with this name is registered; ``name in repository`` does the same.

        Parameters
        ----------
        name : str
            Card name.

        Returns
        -------
        bool
        """
        return name in self.names()

    def __contains__(self, name: object) -> bool:
        return isinstance(name, str) and self.contains(name)


class MaterialLibrary(MaterialRepository):
    """An in-memory material repository.

    Parameters
    ----------
    cards : list of MaterialCard, optional
        Cards to register at once, in order.

    Raises
    ------
    DuplicateMaterialError
        If two of ``cards`` share a name.

    Examples
    --------
    >>> from laminate_constitutive_model import MaterialLibrary, create_default_library
    >>> library = MaterialLibrary(list(create_default_library())[:2])
    >>> library.names()
    ['T300/5208', 'AS4/3501-6']
    """

    def __init__(self, cards: Optional[List[MaterialCard]] = None) -> None:
        self._cards: Dict[str, MaterialCard] = {}
        for card in cards or []:
            self.register(card)

    def register(self, card: MaterialCard, overwrite: bool = False) -> None:
        """Store a card under ``card.name``.

        Parameters
        ----------
        card : MaterialCard
            The card to store.
        overwrite : bool, optional
            Replace a card of the same name. Default False.

        Raises
        ------
        TypeError
            If ``card`` is not a :class:`MaterialCard`.
        DuplicateMaterialError
            If the name is taken and ``overwrite`` is False.
        """
        if not isinstance(card, MaterialCard):
            raise TypeError("MaterialLibrary only stores MaterialCard instances")
        if card.name in self._cards and not overwrite:
            raise DuplicateMaterialError(f"Material '{card.name}' is already registered")
        self._cards[card.name] = card

    def get(self, name: str) -> MaterialCard:
        """The card with this name.

        Parameters
        ----------
        name : str
            Card name.

        Returns
        -------
        MaterialCard

        Raises
        ------
        MaterialNotFoundError
            If no card has this name; the message lists the names that exist.
        """
        try:
            return self._cards[name]
        except KeyError as exc:
            raise MaterialNotFoundError(
                f"Material '{name}' not found. Available: {', '.join(self._cards) or 'none'}"
            ) from exc

    def remove(self, name: str) -> None:
        """Delete the card with this name.

        Parameters
        ----------
        name : str
            Card name.

        Raises
        ------
        MaterialNotFoundError
            If no card has this name.
        """
        if name not in self._cards:
            raise MaterialNotFoundError(f"Material '{name}' not found")
        del self._cards[name]

    def names(self) -> List[str]:
        """Every registered name, in registration order.

        Returns
        -------
        list of str
        """
        return list(self._cards)

    def contains(self, name: str) -> bool:
        """Whether a card with this name is registered.

        Parameters
        ----------
        name : str
            Card name.

        Returns
        -------
        bool
        """
        return name in self._cards

    def __len__(self) -> int:
        return len(self._cards)

    def __iter__(self) -> Iterator[MaterialCard]:
        return iter(list(self._cards.values()))


def _transversely_isotropic_card(
    name: str,
    E1: float,
    E2: float,
    v12: float,
    G12: float,
    v23: float,
    strengths: StrengthProperties3D,
    alpha: tuple,
    beta: tuple,
    density: float,
    description: str,
) -> MaterialCard:
    return MaterialCard(
        name=name,
        elastic=ElasticProperties3D.transversely_isotropic(E1, E2, v12, G12, v23),
        strength=strengths,
        hygrothermal=HygrothermalProperties(alpha1=alpha[0], alpha2=alpha[1], beta1=beta[0], beta2=beta[1]),
        density=density,
        description=description,
    )


def create_default_library() -> MaterialLibrary:
    """A library of five representative ply materials in SI units.

    T300/5208, AS4/3501-6 and IM7/8552 carbon/epoxy, E-glass/epoxy and the
    isotropic aluminium alloy Al-6061-T6 (yield used as strength), with typical
    published values. They are for examples and verification; use certified
    allowables for design. U4 lists the values, their sources and the constants
    without a known source, which include ``v23`` (so ``G23``) and ``S23`` of most
    composite cards.

    Returns
    -------
    MaterialLibrary
        A new library; changing it does not affect later calls.

    Examples
    --------
    >>> from laminate_constitutive_model import create_default_library
    >>> card = create_default_library().get("T300/5208")
    >>> card.elastic.E1
    181000000000.0
    """
    MPa, GPa = 1.0e6, 1.0e9
    library = MaterialLibrary()
    library.register(
        _transversely_isotropic_card(
            "T300/5208",
            181 * GPa, 10.3 * GPa, 0.28, 7.17 * GPa, 0.40,
            StrengthProperties3D(1500 * MPa, 1500 * MPa, 40 * MPa, 246 * MPa, 68 * MPa, S23=40 * MPa),
            alpha=(0.02e-6, 22.5e-6), beta=(0.0, 0.6),
            density=1600.0,
            description="Carbon/epoxy (Tsai & Hahn)",
        )
    )
    library.register(
        _transversely_isotropic_card(
            "AS4/3501-6",
            147 * GPa, 10.3 * GPa, 0.27, 7.0 * GPa, 0.54,
            StrengthProperties3D(2280 * MPa, 1725 * MPa, 57 * MPa, 228 * MPa, 76 * MPa, S23=50 * MPa),
            alpha=(-0.9e-6, 27.0e-6), beta=(0.01, 0.2),
            density=1580.0,
            description="Carbon/epoxy (Balashov et al. 2023; moisture expansion: Daniel & Ishai 1994)",
        )
    )
    library.register(
        _transversely_isotropic_card(
            "IM7/8552",
            171.4 * GPa, 9.08 * GPa, 0.32, 5.29 * GPa, 0.50,
            StrengthProperties3D(2326 * MPa, 1200 * MPa, 62.3 * MPa, 199.8 * MPa, 92.3 * MPa, S23=60 * MPa),
            alpha=(-0.1e-6, 31.0e-6), beta=(0.0, 0.3),
            density=1570.0,
            description="Intermediate-modulus carbon/epoxy",
        )
    )
    library.register(
        _transversely_isotropic_card(
            "E-glass/epoxy",
            38.6 * GPa, 8.27 * GPa, 0.26, 4.14 * GPa, 0.35,
            StrengthProperties3D(1062 * MPa, 610 * MPa, 31 * MPa, 118 * MPa, 72 * MPa, S23=40 * MPa),
            alpha=(8.6e-6, 22.1e-6), beta=(0.0, 0.6),
            density=1800.0,
            description="Glass/epoxy (Tsai & Hahn)",
        )
    )
    library.register(
        MaterialCard(
            name="Al-6061-T6",
            elastic=ElasticProperties3D.isotropic(68.9 * GPa, 0.33),
            strength=StrengthProperties3D(276 * MPa, 276 * MPa, 276 * MPa, 276 * MPa, 159 * MPa),
            hygrothermal=HygrothermalProperties(alpha1=23.6e-6, alpha2=23.6e-6),
            density=2700.0,
            description="Isotropic aluminium alloy (yield used as strength)",
        )
    )
    return library
