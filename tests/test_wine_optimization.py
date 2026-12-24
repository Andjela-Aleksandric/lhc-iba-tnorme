"""Regression tests for robust scalar fitting and calibration-range reporting."""
import numpy as np
import pytest

from experiments.wine.trojke import iz_korelacije, uci
from experiments.wine.run import rank_parameter, frank_log, schweizer_sklar


def test_grid_assisted_optimizer_finds_best_of_two_local_wells():
    loss = lambda z: (z-0.2)**2 * ((z-0.8)**2 + 1e-3)
    parameter = uci(loss, 0.0, 1.0)
    assert parameter == pytest.approx(0.2, abs=2e-4)


def test_spearman_calibration_reports_both_saturated_endpoints():
    # Convex interpolation between the comonotone copula M and independence Pi:
    # its Spearman rho is exactly 1-z.
    operator = lambda u, v, z: (1-z)*np.minimum(u, v) + z*u*v
    low_rho = iz_korelacije(operator, -0.2, 0.0, 1.0)
    high_rho = iz_korelacije(operator, 1.2, 0.0, 1.0)
    assert low_rho == (1.0, "donja_korelaciona_granica")
    assert high_rho == (0.0, "gornja_korelaciona_granica")


def test_spearman_calibration_solves_interior_target():
    operator = lambda u, v, z: (1-z)*np.minimum(u, v) + z*u*v
    parameter, status = iz_korelacije(operator, 0.35, 0.0, 1.0)
    assert parameter == pytest.approx(0.65, abs=2e-8)
    assert status == "unutrasnje"


def test_pair_calibration_uses_diagonal_split_quadrature_exactly_for_lhc():
    operator = lambda u, v, z: (1-z)*np.minimum(u, v) + z*u*v
    parameter = rank_parameter(operator, 0.35, (0.0, 1.0))
    assert parameter == pytest.approx(0.65, abs=2e-12)


def test_pair_calibration_rejects_out_of_range_target():
    operator = lambda u, v, z: (1-z)*np.minimum(u, v) + z*u*v
    with pytest.raises(ValueError):
        rank_parameter(operator, -0.2, (0.0, 1.0))



def test_pair_calibration_rejects_non_monotone_or_wrong_direction_rho_map():
    operator = lambda u, v, z: np.minimum(u, v) + 0.01*z
    with pytest.raises(ValueError, match="non-increasing"):
        rank_parameter(operator, 0.35, (0.0, 1.0))
