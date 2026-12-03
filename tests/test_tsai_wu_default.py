"""The Tsai-Wu default is the textbook interaction F12* = -1/2 (decision 0001)."""

import numpy as np
import pytest

from laminate_constitutive_model import (
    StrengthProperties3D,
    TsaiWuCriterion,
    create_criterion,
    ply_exposures,
    tsai_wu_exposure,
)

S = StrengthProperties3D(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=200e6, S12=70e6)


def test_default_interaction_is_textbook():
    assert TsaiWuCriterion().interaction == "tsai-wu"
    assert create_criterion("tsai_wu").interaction == "tsai-wu"
    _, FF = TsaiWuCriterion().coefficients(S)
    assert FF[0, 1] == pytest.approx(-0.5 * np.sqrt(FF[0, 0] * FF[1, 1]), rel=1e-12)
    assert FF[0, 2] == pytest.approx(-0.5 * np.sqrt(FF[0, 0] * FF[2, 2]), rel=1e-12)
    assert FF[1, 2] == pytest.approx(-0.5 * np.sqrt(FF[1, 1] * FF[2, 2]), rel=1e-12)


def test_array_exposures_use_the_same_default():
    rng = np.random.default_rng(3)
    stress = rng.normal(scale=60e6, size=(50, 6))
    textbook = tsai_wu_exposure(stress, S, "tsai-wu")
    assert np.allclose(tsai_wu_exposure(stress, S), textbook, rtol=1e-12)
    assert np.allclose(ply_exposures(stress, S)["tsai_wu"], textbook, rtol=1e-12)
    assert not np.allclose(tsai_wu_exposure(stress, S, "hoffman"), textbook, rtol=1e-6)
