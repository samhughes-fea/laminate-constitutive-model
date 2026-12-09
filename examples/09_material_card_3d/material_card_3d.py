"""Build a material card from ply constants and turn its 3D stiffness into any axes.

The handbook cards of ``create_default_library()`` cover the other examples. A real
analysis brings its own material, usually known by its ply constants (E1, E2, v12,
G12 and the transverse shear moduli) and strengths. This example builds such a
card, registers it in a library, and then rotates its full 3D stiffness:

* Left, about the ply normal: the 6 x 6 stiffness of the ply in laminate axes
  against ply angle. The in-plane terms swing as Q-bar does; the transverse
  shear terms C44 and C55 barely move, as G13 and G23 are close.
* Right, onto an inclined wall: a +45° ply lying in a wall that turns from
  horizontal (a flange) to vertical (a web) about the x axis, its stiffness in the
  x-y-z axes of a beam. The shear stiffness moves from the x-y to the x-z pair.

The constants are illustrative, not data of record. The script ends with a
reference check: the in-plane part of the rotated 3D stiffness, condensed to plane
stress, equals Q-bar from the 2D rotation, and the general rotation equals the
in-plane one when the wall is flat.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from _shared.checks import reference_check
from _shared.plotting import SERIES, TEXT_SECONDARY, plt, save
from laminate_constitutive_model import (
    DuplicateMaterialError,
    ElasticProperties3D,
    HygrothermalProperties,
    MaterialCard,
    MaterialNotFoundError,
    MaterialRepository,
    StrengthProperties3D,
    create_default_library,
    ply_axes_3d,
    rotate_stiffness_3d,
    rotate_stiffness_to_axes,
    transform_reduced_stiffness,
)

CARD = MaterialCard(
    name="Example glass/epoxy",
    # E3 = E2, v13 = v12 and v23 = E2 / (2 G23) - 1: a transversely isotropic ply
    elastic=ElasticProperties3D.from_ply_constants(E1=42e9, E2=11e9, v12=0.28, G12=4.2e9, G13=4.2e9, G23=3.8e9),
    strength=StrengthProperties3D(Xt=1000e6, Xc=650e6, Yt=40e6, Yc=140e6, S12=60e6),
    hygrothermal=HygrothermalProperties(alpha1=6e-6, alpha2=30e-6),
    density=1950.0,
    description="Illustrative constants for this example only",
)
X, Y = np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0])
TERMS = ((0, 0, "C11"), (1, 1, "C22"), (5, 5, "C66"), (3, 3, "C44"), (4, 4, "C55"))


def condensed(C):
    """Plane-stress stiffness of a 3D stiffness: invert, keep [11, 22, 12], invert back."""
    S = np.linalg.inv(C)
    idx = [0, 1, 5]
    return np.linalg.inv(S[np.ix_(idx, idx)])


class TestedCards(MaterialRepository):
    """A read-only store of cards, standing in for a lab's materials database.

    Code that takes a ``MaterialRepository`` works with this as with the in-memory
    ``MaterialLibrary``: only ``register``, ``get``, ``remove`` and ``names`` are
    required, and ``contains`` and ``in`` come with the base class.
    """

    def __init__(self, records):
        self._cards = {card.name: card for card in records}

    def register(self, card, overwrite=False):
        raise PermissionError("tested cards are read-only; add them through the lab's database")

    def get(self, name):
        if name not in self._cards:
            raise MaterialNotFoundError(f"No tested card named '{name}'")
        return self._cards[name]

    def remove(self, name):
        raise PermissionError("tested cards are read-only")

    def names(self):
        return list(self._cards)


def manage_library(library):
    """Lookups, the two errors, overwrite and remove, and a repository of your own."""
    print("\nManaging cards:")
    print(f"  'Example glass/epoxy' in library: {'Example glass/epoxy' in library}")
    try:
        library.register(CARD)
    except DuplicateMaterialError as err:
        print(f"  register again -> DuplicateMaterialError: {err}")
    stiffer = MaterialCard(CARD.name, CARD.elastic.with_updates(E1=45e9), CARD.strength, CARD.hygrothermal,
                           CARD.density, "E1 raised after a test")
    library.register(stiffer, overwrite=True)
    print(f"  overwrite=True -> E1 = {library.get(CARD.name).elastic.E1 / 1e9:.0f} GPa")
    library.register(CARD, overwrite=True)
    try:
        library.get("Example glass/epxoy")
    except MaterialNotFoundError as err:
        print(f"  misspelt name -> MaterialNotFoundError: {err}")
    scratch = MaterialCard("scratch", CARD.elastic, CARD.strength)
    library.register(scratch)
    library.remove("scratch")
    print(f"  register then remove 'scratch' -> 'scratch' in library: {'scratch' in library}")

    tested = TestedCards([CARD])
    print(f"  TestedCards (a MaterialRepository): names {tested.names()}, "
          f"contains the card: {CARD.name in tested}")


def main():
    library = create_default_library()
    library.register(CARD)
    card = library.get("Example glass/epoxy")
    C = card.elastic.stiffness_matrix()
    print(f"{card.name}: {card.description}")
    print(f"  E3 = {card.elastic.E3 / 1e9:.1f} GPa, v23 = {card.elastic.v23:.3f}, v13 = {card.elastic.v13:.2f}")
    print(f"  library now holds: {', '.join(library.names())}")
    manage_library(library)

    theta = np.arange(-90, 91, 2.5)
    about_normal = np.array([rotate_stiffness_3d(C, t) for t in theta]) / 1e9
    beta = np.arange(0, 91, 2.5)  # wall inclination about x: 0 = flange in x-y, 90 = web in x-z
    walls = []
    for b in beta:
        d2 = np.array([0.0, np.cos(np.radians(b)), np.sin(np.radians(b))])
        walls.append(rotate_stiffness_to_axes(C, ply_axes_3d(45.0, X, d2)))
    walls = np.array(walls) / 1e9

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), layout="constrained")
    for (i, j, label), colour in zip(TERMS, SERIES):
        ax1.plot(theta, about_normal[:, i, j], color=colour, label=label)
        ax2.plot(beta, walls[:, i, j], color=colour, label=label)
    ax1.set_xticks(np.arange(-90, 91, 45))
    ax1.set_xlabel("ply angle θ about the normal [°]")
    ax1.set_ylabel("stiffness in laminate axes [GPa]")
    ax1.set_title("About the normal: the in-plane terms swing")
    ax2.set_xticks(np.arange(0, 91, 15))
    ax2.set_xlabel("wall inclination about x [°]  (0 = flange, 90 = web)")
    ax2.set_ylabel("stiffness in beam axes [GPa]")
    ax2.set_title("+45° ply in a turning wall: C66 hands over to C55")
    handles, labels = ax1.get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside upper center", ncol=5)
    fig.supxlabel("Illustrative glass/epoxy: E1 = 42, E2 = E3 = 11, G12 = G13 = 4.2, G23 = 3.8 GPa, ν12 = 0.28. "
             "Voigt order [11, 22, 33, 23, 13, 12].", fontsize=7.5, color=TEXT_SECONDARY,
                  x=0.01, ha="left")
    save(fig, __file__, "material_card_3d.png")

    Q = card.elastic.reduced_stiffness()
    plane = max(np.abs(condensed(rotate_stiffness_3d(C, t)) - transform_reduced_stiffness(Q, t)).max() for t in theta)
    general = max(np.abs(rotate_stiffness_to_axes(C, ply_axes_3d(t, X, Y)) - rotate_stiffness_3d(C, t)).max()
                  for t in theta)
    scale = np.abs(C).max()
    reference_check("condensed rotated 3D stiffness against Q̄, and the flat-wall rotation against the in-plane one",
                    [plane / scale, general / scale], [0.0, 0.0], 1e-12)


if __name__ == "__main__":
    main()
