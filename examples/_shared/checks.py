"""The reference check every example ends with.

Each example prints one computed number next to a closed form or a published value
and fails if the relative error is over the tolerance. ``run_all.py`` and the tests
workflow run every example, so a broken example fails CI. The same check is
repeated in ``scripts/validation.py``, which writes it into the V manual tables.
"""

from __future__ import annotations

import numpy as np


def reference_check(label: str, computed, reference, tolerance: float) -> float:
    """Print and assert ``max|computed - reference| / max|reference| <= tolerance``.

    Returns the relative error, so a script can reuse it.
    """
    c, r = np.asarray(computed, dtype=float), np.asarray(reference, dtype=float)
    scale = float(np.abs(r).max()) or 1.0
    error = float(np.abs(c - r).max() / scale)
    status = "ok" if error <= tolerance else "FAILED"
    print(f"check: {label}: relative error {error:.1e} (tolerance {tolerance:.0e}) {status}")
    if error > tolerance:
        raise AssertionError(f"{label}: relative error {error:.3e} exceeds {tolerance:.0e}")
    return error
