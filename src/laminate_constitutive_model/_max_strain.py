"""Equivalent stresses of the maximum strain criterion, shared by the criterion and the array exposures.

With the allowable strain in each component taken as strength / modulus, a strain
over its allowable is ``(S s)_i / (S_ii X_i)``: the maximum stress ratio of the
equivalent stress ``(S s)_i / S_ii`` [R9].
"""

from __future__ import annotations

import numpy as np

from .laminate_materials_3d import ElasticMaterial3D


def equivalent_stress_matrix(elastic: ElasticMaterial3D, through_thickness: bool = False) -> np.ndarray:
    """The 6 x 6 matrix from stress to equivalent stress, ``S_ij / S_ii``.

    The 33 row is zero unless ``through_thickness``, so that e33 is then not checked.
    """
    if not callable(getattr(elastic, "compliance_matrix", None)):
        raise TypeError("the maximum strain criterion needs the ply's elastic constants (an ElasticMaterial3D, "
                        f"such as MaterialCard.elastic), got {type(elastic).__name__}")
    S = np.asarray(elastic.compliance_matrix(), dtype=np.float64)
    M = S / np.diag(S)[:, None]
    if not through_thickness:
        M[2] = 0.0
    return M
