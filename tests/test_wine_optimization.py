"""Regression tests for finite-grid fitting and calibration-range reporting."""
import numpy as np
import pytest

from experiments.wine.trojke import iz_korelacije, uci
from experiments.wine.run import rank_parameter, best_parameter, frank_log, U, V, AREA


def test_exhaustive_grid_fitting_finds_best_of_two_local_wells():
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


def test_pair_calibration_uses_triangle_quadrature_exactly_for_lhc():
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



def test_pair_fit_is_exact_minimum_on_declared_grid():
    x = np.array([0.2, 0.4])
    y = np.array([0.5, 0.7])
    observed = np.array([0.13, 0.31])
    grid_size = 101
    lo, hi = -1.0, 1.0
    operator = lambda a, b, z: np.minimum(a, b) + z*(a*b-np.minimum(a,b))
    grid = np.linspace(lo, hi, grid_size)
    losses = [np.mean((operator(x, y, z)-observed)**2) for z in grid]
    expected = float(grid[int(np.argmin(losses))])
    assert best_parameter(operator, x, y, observed, (lo, hi), grid_size) == expected


def test_triad_fit_is_exact_minimum_on_declared_grid():
    grid = np.linspace(-1.0, 1.0, 101)
    loss = lambda z: (z-0.23)**2 + 0.1*(z+0.4)**2
    expected = float(grid[int(np.argmin([loss(z) for z in grid]))])
    assert uci(loss, -1.0, 1.0, grid_size=101) == expected



@pytest.mark.parametrize("target,bounds,expected_sign", [
    (0.35, (-64.0, 0.0), -1),
    (-0.20, (0.0, 64.0), 1),
])
def test_frank_calibration_uses_the_correct_parameter_branch(target, bounds, expected_sign):
    z = rank_parameter(frank_log, target, bounds)
    rho_recovered = 12*np.sum(AREA*frank_log(U, V, z))-3
    assert expected_sign*z > 0
    assert rho_recovered == pytest.approx(target, abs=2e-6)
