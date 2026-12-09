"""Failure exposures of many stress states at once, and their gradients.

The criterion objects of example 01 evaluate one stress state per call. A shell or
section model has a stress state at every ply sample of every element, so the
package also has array functions: ``ply_exposures`` takes stresses of any shape
(..., 6) and returns every criterion's exposure f (failure at f = 1) in one call,
and ``ply_exposure_gradients`` adds df/dstress, the ply-level half of a design
sensitivity.

* Left, the Puck exposure over the sigma2-tau12 plane, 40 000 states in one call,
  with the f = 1 contour: the envelope of example 01, now as a field.
* Middle, the time per state of the array call against a loop over the criterion
  objects.
* Right, the error of a central finite difference against the analytic gradient,
  as the step shrinks: truncation error falls as h^2 until round-off takes over.

The script ends with a reference check: the array exposures equal 1 / strength_ratio
from the criterion objects, state by state.
"""

import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from _shared.checks import reference_check
from _shared.plotting import SEQUENTIAL, SERIES, TEXT_SECONDARY, plt, save
from laminate_constitutive_model import (
    HashinCriterion,
    MaximumStressCriterion,
    PuckCriterion,
    TsaiWuCriterion,
    create_default_library,
    ply_exposure_gradients,
    ply_exposures,
)

OBJECTS = {"max_stress": MaximumStressCriterion(), "tsai_wu": TsaiWuCriterion(),
           "hashin": HashinCriterion("3d"), "puck": PuckCriterion()}
LABELS = {"max_stress": "Maximum stress", "tsai_wu": "Tsai-Wu", "hashin": "Hashin 3D", "puck": "Puck"}


def random_states(strength, n, seed=0):
    """Plane stress states [s1, s2, 0, 0, 0, t12] spread over the strengths."""
    rng = np.random.default_rng(seed)
    stress = np.zeros((n, 6))
    stress[:, 0] = rng.uniform(-1.2, 1.2, n) * strength.Xt
    stress[:, 1] = rng.uniform(-1.2, 1.2, n) * strength.Yc
    stress[:, 5] = rng.uniform(-1.2, 1.2, n) * strength.S12
    return stress


def main():
    strength = create_default_library().get("T300/5208").strength

    # one call on a 200 x 200 grid of the sigma2-tau12 plane
    s2 = np.linspace(-1.2 * strength.Yc, 2.0 * strength.Yt, 200)
    t12 = np.linspace(-1.5 * strength.S12, 1.5 * strength.S12, 200)
    S2, T12 = np.meshgrid(s2, t12)
    grid = np.zeros(S2.shape + (6,))
    grid[..., 1], grid[..., 5] = S2, T12
    puck = ply_exposures(grid, strength)["puck"]  # shape (200, 200)

    # array call against a loop over the objects
    states = random_states(strength, 2000)
    t0 = time.perf_counter()
    arrays = ply_exposures(states, strength)
    t_array = (time.perf_counter() - t0) / len(states)
    loop = {}
    t0 = time.perf_counter()
    for key, criterion in OBJECTS.items():
        loop[key] = np.array([1.0 / criterion.evaluate(s, strength).strength_ratio for s in states])
    t_loop = (time.perf_counter() - t0) / len(states)

    # finite-difference check of the Tsai-Wu gradient at one state
    s0 = np.array([200e6, 20e6, 0.0, 0.0, 0.0, 40e6])  # smooth: no mode or fracture-plane tie (mode_gap 0.62)
    g = ply_exposure_gradients(s0, strength, criteria=("tsai_wu", "puck"))
    steps = np.logspace(-2, 8, 41)  # Pa
    fd_error = {}
    for key in ("tsai_wu", "puck"):
        errs = []
        for h in steps:
            fd = np.zeros(6)
            for i in range(6):
                e = np.zeros(6)
                e[i] = h
                fd[i] = (ply_exposures(s0 + e, strength)[key] - ply_exposures(s0 - e, strength)[key]) / (2 * h)
            errs.append(np.abs(fd - g[key + "_gradient"]).max() / np.abs(g[key + "_gradient"]).max())
        fd_error[key] = np.array(errs)

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.5, 4.4), gridspec_kw={"width_ratios": [1.2, 0.8, 1.0]})
    im = ax1.pcolormesh(S2 / 1e6, T12 / 1e6, np.minimum(puck, 2.0), cmap=SEQUENTIAL, shading="auto", vmin=0, vmax=2)
    ax1.contour(S2 / 1e6, T12 / 1e6, puck, levels=[1.0], colors="#0b0b0b", linewidths=1.5)
    fig.colorbar(im, ax=ax1, label="Puck exposure f (clipped at 2)")
    ax1.set_xlabel("σ2 [MPa]")
    ax1.set_ylabel("τ12 [MPa]")
    ax1.set_title("40 000 states, one call")
    ax1.grid(False)

    ax2.bar([0, 1], [t_array * 1e6, t_loop * 1e6], color=[SERIES[0], SERIES[1]])
    ax2.set_xticks([0, 1], labels=["ply_exposures\n(4 criteria)", "criterion objects\n(4 criteria)"])
    ax2.set_yscale("log")
    ax2.set_ylabel("time per state [µs]")
    ax2.set_title(f"{t_loop / t_array:.0f}× faster as arrays")
    ax2.grid(axis="x", visible=False)

    for key, colour in zip(("tsai_wu", "puck"), SERIES):
        ax3.loglog(steps, fd_error[key], color=colour, marker="o", ms=3, label=LABELS[key])
    ax3.set_xlabel("finite-difference step h [Pa]")
    ax3.set_ylabel("relative error of the FD gradient")
    ax3.set_title("Analytic gradients pass the FD check")
    ax3.legend()
    fig.text(0.0, -0.04, "T300/5208 strengths. Timing on the machine that drew this figure; random plane-stress states "
             "spread over ±1.2 times the strengths. Gradient check at σ = [200, 20, 0, 0, 0, 40] MPa.",
             fontsize=7.5, color=TEXT_SECONDARY)
    fig.tight_layout()
    save(fig, __file__, "exposures_at_scale.png")

    print(f"array: {t_array * 1e6:.1f} µs per state, objects: {t_loop * 1e6:.1f} µs per state "
          f"({t_loop / t_array:.0f}x)")
    for key in ("tsai_wu", "puck"):
        best = int(np.argmin(fd_error[key]))
        print(f"{LABELS[key]}: smallest FD error {fd_error[key][best]:.1e} at h = {steps[best]:.0e} Pa")
    reference_check("array exposures against 1 / strength_ratio of the criterion objects (4 criteria, 2000 states)",
                    [arrays[k] for k in OBJECTS], [loop[k] for k in OBJECTS], 1e-9)


if __name__ == "__main__":
    main()
