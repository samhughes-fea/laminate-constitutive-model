"""Hot/wet knockdown: first-ply failure of a laminate across its operating temperature.

Composite properties fall as the temperature rises, the matrix-dominated ones (E2,
G12, Yt, Yc, S12) fastest. A ``TemperatureDependentMaterial`` holds cards measured at
several temperatures and interpolates between them; ``laminate_at_temperature``
rebuilds a laminate from the card at its operating temperature.

* Left, the matrix-dominated constants of the table against temperature, as a
  fraction of their room-temperature value.
* Right, the first-ply failure load of a quasi-isotropic laminate under Nx against
  operating temperature: properties alone, then with the residual stress of the
  cool-down from cure, then with 1 % absorbed moisture as well.

The knockdown factors are illustrative, not allowables. The script ends with a
reference check: at room temperature the table gives back the base card's
first-ply failure load, and at 120 °C it gives that of a card knocked down by hand.
"""

import sys
from dataclasses import replace
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from _shared.checks import reference_check
from _shared.plotting import SERIES, TEXT_SECONDARY, plt, save
from laminate_constitutive_model import (
    HygrothermalState,
    Laminate,
    MaterialCard,
    TemperatureDependentMaterial,
    create_default_library,
    first_ply_failure,
    laminate_at_temperature,
)

PLY_T = 0.125e-3
ANGLES = [0, 45, -45, 90, 90, -45, 45, 0]
STRESS_FREE = 177.0  # cure temperature [°C], taken as stress-free
NX = [1e3, 0.0, 0.0]  # 1 N/mm, scaled by first_ply_failure
# illustrative knockdowns of the room-temperature card (fraction kept)
KNOCKDOWN = {
    80.0: dict(E2=0.92, G12=0.88, Yt=0.93, Yc=0.85, S12=0.85, Xc=0.93),
    120.0: dict(E2=0.80, G12=0.70, Yt=0.85, Yc=0.70, S12=0.70, Xc=0.85),
}
SHOWN = ("E2", "G12", "Yt", "Yc", "S12")


def knocked_down(card, factors, temperature):
    """The card with each named constant multiplied by its factor."""
    el = {k: v * getattr(card.elastic, k) for k, v in factors.items() if hasattr(card.elastic, k)}
    st = {k: v * getattr(card.strength, k) for k, v in factors.items() if k in ("Xt", "Xc", "Yt", "Yc", "S12")}
    if "Yt" in st:
        st["Zt"] = st["Yt"]  # transversely isotropic: the through-thickness strengths follow
    if "Yc" in st:
        st["Zc"] = st["Yc"]
    if "S12" in st:
        st["S13"] = st["S12"]
    strength = replace(card.strength, **st)
    return MaterialCard(card.name, card.elastic.with_updates(**el), strength, card.hygrothermal, card.density,
                        f"{card.name} at {temperature:g} °C (illustrative)")


def fpf(laminate, state=None):
    """First-ply failure Nx [N/mm] under Tsai-Wu."""
    return first_ply_failure(laminate, N=NX, criterion="tsai_wu", state=state).load_factor


def main():
    base = create_default_library().get("IM7/8552")
    table = TemperatureDependentMaterial({20.0: base, **{t: knocked_down(base, f, t) for t, f in KNOCKDOWN.items()}})
    lam = Laminate.from_angles(base, ANGLES, PLY_T)
    tables = {base.name: table}

    temps = np.linspace(20.0, 120.0, 51)
    fractions = {k: [] for k in SHOWN}
    curves = {"properties only": [], "+ cure residual stress": [], "+ 1 % moisture": []}
    for t in temps:
        card = table.at_temperature(t)
        for k in SHOWN:
            source, ref = (card.elastic, base.elastic) if k in ("E2", "G12") else (card.strength, base.strength)
            fractions[k].append(getattr(source, k) / getattr(ref, k))
        hot = laminate_at_temperature(lam, tables, t)
        curves["properties only"].append(fpf(hot))
        curves["+ cure residual stress"].append(fpf(hot, HygrothermalState(delta_temperature=t - STRESS_FREE)))
        curves["+ 1 % moisture"].append(fpf(hot, HygrothermalState(delta_temperature=t - STRESS_FREE,
                                                                    delta_moisture=0.01)))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), layout="constrained")
    for k, colour in zip(SHOWN, SERIES):
        ax1.plot(temps, fractions[k], color=colour, label=k, ls=(0, (5, 2)) if k == "S12" else "-")  # S12 on Yc
    for t in (20.0, *KNOCKDOWN):
        ax1.axvline(t, color=TEXT_SECONDARY, lw=0.5, ls=":")
    ax1.set_xlabel("operating temperature [°C]")
    ax1.set_ylabel("fraction of the 20 °C value")
    ax1.set_title("Interpolated linearly between three cards")
    ax1.legend(loc="lower left")
    for (name, values), colour in zip(curves.items(), SERIES):
        ax2.plot(temps, values, color=colour, label=name)
    ax2.set_xlabel("operating temperature [°C]")
    ax2.set_ylabel("first-ply failure Nx [N/mm]")
    ax2.set_title("Heat costs strength, but relieves the cure stress")
    ax2.legend(loc="lower right")
    fig.supxlabel(f"IM7/8552 [0/45/-45/90]s, h = 1 mm, Tsai-Wu. Stress-free at {STRESS_FREE:g} °C. "
                  "Knockdown factors are illustrative, not allowables.", fontsize=7.5, color=TEXT_SECONDARY)
    save(fig, __file__, "hot_wet_knockdown.png")

    print(f"{table!r}")
    print(f"{'T [°C]':>7}" + "".join(f"{n:>26}" for n in curves) + "   [first-ply Nx, N/mm]")
    for t in (20.0, 50.0, 80.0, 100.0, 120.0):
        i = int(np.argmin(abs(temps - t)))
        print(f"{t:7.0f}" + "".join(f"{curves[n][i]:26.0f}" for n in curves))

    hand_120 = Laminate.from_angles(knocked_down(base, KNOCKDOWN[120.0], 120.0), ANGLES, PLY_T)
    reference_check("first-ply Nx from the table at 20 °C and 120 °C against the base card and a hand-knocked-down card",
                    [fpf(laminate_at_temperature(lam, tables, 20.0)), fpf(laminate_at_temperature(lam, tables, 120.0))],
                    [fpf(lam), fpf(hand_120)], 1e-12)


if __name__ == "__main__":
    main()
