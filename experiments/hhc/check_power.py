"""Binary GP conditions and ternary associativity for HHC. Run with Python + NumPy.

From the repo root: python experiments/hhc/check_power.py
The grid checks supplement the analytical proof; sampled maxima are diagnostics.
"""
import csv
import math
import sys

import numpy as np


def hhc(x, y, p):
    if p < 1 or math.isnan(p):
        raise ValueError("The HHC branch and its endpoints require p >= 1.")
    if math.isinf(p):
        return np.asarray((x == 1) & (y == 1), dtype=float)
    return np.power(x * y, p)


def check(p):
    axis = np.linspace(0, 1, 401)
    x, y = axis[:, None], axis[None, :]
    h = hhc(x, y, p)
    atoms = [h, x - h, y - h, 1 - x - y + h]
    tol = 1e-12
    assert np.allclose(sum(atoms), 1, rtol=0, atol=tol)
    assert np.min(h) >= 0 and np.max(h) <= 1
    small = np.linspace(0, 1, 51)
    a, b, c = small[:, None, None], small[None, :, None], small[None, None, :]
    gap = np.max(np.abs(hhc(hhc(a, b, p), c, p) - hhc(a, hhc(b, c, p), p)))
    boundary_gap = np.max(axis - hhc(axis, 1, p))
    union_max = np.max(x + y - h)
    min_atom = min(np.min(atom) for atom in atoms)
    flags = (
        np.max(np.abs(h - h.T)) <= tol,
        gap <= tol,
        min(np.diff(h, axis=0).min(), np.diff(h, axis=1).min()) >= -tol,
        boundary_gap <= tol,
        min_atom >= -tol,
    )
    assert flags == (True, p == 1 or math.isinf(p), True, p == 1, p == 1)
    assert np.isclose(union_max - 1, boundary_gap, atol=tol)
    if 1 < p < math.inf:
        optimum = math.exp(-math.log(p) / (p - 1))
        exact_gap = optimum * (1 - 1 / p)
        assert np.isclose(optimum - hhc(optimum, 1, p), exact_gap)
        assert np.isclose(hhc(hhc(0.5, 1, p), 1, p), 0.5 ** (p*p))
    alpha = 2 if math.isinf(p) else 2 - 3 / (p + 1)**2
    return [p, round(alpha, 8), *map(int, flags), round(float(gap), 8),
            round(float(min_atom), 8), round(float(union_max), 8)]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout)
    writer.writerow(["p", "alpha", "t1", "t2", "t3", "t4", "t5",
                     "assoc_gap_grid", "min_atom_grid", "max_union_grid"])
    for exponent in [1, 1.001, 1.1, 1.5, 2, 3, 10, math.inf]:
        writer.writerow(check(exponent))
