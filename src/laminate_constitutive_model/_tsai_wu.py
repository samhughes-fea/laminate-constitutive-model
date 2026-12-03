"""Tsai-Wu strength tensors, shared by ``TsaiWuCriterion`` and the array exposures.

Kept in its own module so that ``laminate_failure_criteria`` and
``laminate_ply_exposure`` both import it and neither imports the other for it.
"""

from __future__ import annotations

from typing import Tuple, Union

import numpy as np

from .laminate_materials_3d import StrengthProperties3D


def check_interaction(interaction: Union[str, float]) -> None:
    """Raise ``ValueError`` unless ``interaction`` is "hoffman", "tsai-wu" or a number in (-1, 1)."""
    if isinstance(interaction, str):
        if interaction not in ("hoffman", "tsai-wu"):
            raise ValueError("interaction must be 'hoffman', 'tsai-wu' or a float")
    elif not -1.0 < float(interaction) < 1.0:
        raise ValueError("a numeric interaction coefficient must lie in (-1, 1)")


def tsai_wu_coefficients(strength: StrengthProperties3D,
                         interaction: Union[str, float] = "hoffman") -> Tuple[np.ndarray, np.ndarray]:
    """The linear (6,) [1/Pa] and quadratic (6, 6) [1/Pa^2] Tsai-Wu strength tensors."""
    check_interaction(interaction)
    Xt, Xc, Yt, Yc, Zt, Zc = strength.Xt, strength.Xc, strength.Yt, strength.Yc, strength.Zt, strength.Zc
    F = np.array([1 / Xt - 1 / Xc, 1 / Yt - 1 / Yc, 1 / Zt - 1 / Zc, 0.0, 0.0, 0.0])
    Fd = np.array([1 / (Xt * Xc), 1 / (Yt * Yc), 1 / (Zt * Zc),
                   1 / strength.S23**2, 1 / strength.S13**2, 1 / strength.S12**2])
    FF = np.diag(Fd)
    if interaction == "hoffman":
        C3 = 0.5 * (Fd[0] + Fd[1] - Fd[2])
        C2 = Fd[0] - C3
        C1 = Fd[1] - C3
        F12, F13, F23 = -C3, -C2, -C1
    else:
        f = -0.5 if interaction == "tsai-wu" else float(interaction)
        F12 = f * np.sqrt(Fd[0] * Fd[1])
        F13 = f * np.sqrt(Fd[0] * Fd[2])
        F23 = f * np.sqrt(Fd[1] * Fd[2])
    FF[0, 1] = FF[1, 0] = F12
    FF[0, 2] = FF[2, 0] = F13
    FF[1, 2] = FF[2, 1] = F23
    return F, FF
