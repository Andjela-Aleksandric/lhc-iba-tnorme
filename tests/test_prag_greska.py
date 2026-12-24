"""Regression tests for the tolerance-threshold interpolation."""
import pandas as pd
import pytest

from luk_min.prag_greska import prag_sr


def frame(alpha, mass):
    return pd.DataFrame({"alpha": alpha, "N_sr": mass})


def test_first_point_already_above_tolerance_is_not_wrapped():
    estimate, status = prag_sr(frame([1.0, 1.1, 1.2], [0.08, 0.10, 0.12]))
    assert estimate == pytest.approx(1.0)
    assert status == "ispod_opsega"


def test_no_crossing_returns_upper_endpoint():
    estimate, status = prag_sr(frame([1.0, 1.1, 1.2], [0.0, 0.02, 0.04]))
    assert estimate == pytest.approx(1.2)
    assert status == "nije_dostignut"


def test_linear_interpolation_at_first_crossing():
    estimate, status = prag_sr(frame([1.0, 1.1, 1.2], [0.0, 0.04, 0.08]))
    assert estimate == pytest.approx(1.125)
    assert status == "interpolisan_prvi_prelaz"


def test_input_is_sorted_before_interpolation():
    estimate, status = prag_sr(frame([1.2, 1.0, 1.1], [0.08, 0.0, 0.04]))
    assert estimate == pytest.approx(1.125)
    assert status == "interpolisan_prvi_prelaz"


def test_duplicate_alpha_is_rejected():
    with pytest.raises(ValueError):
        prag_sr(frame([1.0, 1.0], [0.0, 0.1]))
