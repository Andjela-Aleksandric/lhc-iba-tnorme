"""Nezavisne provere identiteta atoma i analitickih granica."""
from fractions import Fraction as F
from itertools import product
from math import comb

import numpy as np

from tnorme import frank, schweizer_sklar


def iteracija(T, values):
    out = values[0]
    for value in values[1:]:
        out = T(out, value)
    return out


def atom(T, positive, negative):
    total = 0
    for bits in product((0, 1), repeat=len(negative)):
        values = [positive] + [y for y, bit in zip(negative, bits) if bit]
        total += (-1) ** sum(bits) * iteracija(T, values)
    return total


def copula_volume(T, lower, upper):
    total = 0
    for bits in product((0, 1), repeat=len(lower)):
        corner = [lo if bit else hi for lo, hi, bit in zip(lower, upper, bits)]
        total += (-1) ** sum(bits) * iteracija(T, corner)
    return total


def test_atom_equals_copula_volume_for_exact_tnorms():
    rng = np.random.default_rng(2026)
    families = (
        (min, lambda x, y: x),
        (lambda x, y: x * y, lambda x, y: x / y),
        (lambda x, y: max(F(0), x + y - 1), lambda x, y: 1 - y + x),
    )
    for k in range(2, 8):
        for T, residual in families:
            for _ in range(30):
                positive = F(int(rng.integers(0, 21)), 20)
                ys = [F(int(rng.integers(0, 21)), 20) for _ in range(k)]
                lhs = atom(T, positive, ys)
                lower = [T(positive, ys[0]), *ys[1:]]
                upper = [positive, *([F(1)] * (k - 1))]
                assert lhs == copula_volume(T, lower, upper)

                intervals = []
                for _ in range(k):
                    a, b = sorted((F(int(rng.integers(0, 21)), 20),
                                   F(int(rng.integers(0, 21)), 20)))
                    intervals.append((a, b))
                lo, hi = zip(*intervals)
                ys = [residual(a, b) if b else F(1) for a, b in intervals]
                upper_intersection = iteracija(T, hi)
                assert copula_volume(T, lo, hi) == atom(T, upper_intersection, ys)


def _eulerian_q(n):
    q = [1]
    for k in range(2, n):
        q = [((i + 1) * (q[i] if i < len(q) else 0)
              + (i - k) * (q[i - 1] if i else 0))
             for i in range(len(q) + 1)]
    return q


def _poly(q, x):
    value = F(0)
    for coefficient in reversed(q):
        value = value * x + coefficient
    return value


def test_frank_eulerian_boundary_sign_near_boundary():
    roots = {3: F(1), 4: F(267949192431, 10**12),
             5: F(101020514434, 10**12), 6: F(43096288203, 10**12),
             7: F(19524243012, 10**12)}
    for n, approximation in roots.items():
        q = _eulerian_q(n)
        low, high = approximation - F(1, 10**8), approximation + F(1, 10**8)
        assert _poly(q, low) > 0
        assert _poly(q, high) < 0


def test_schweizer_sklar_boundary_and_outside():
    rng = np.random.default_rng(2026)
    for n in range(3, 13):
        boundary = 1 / (n - 1)
        xs = rng.random((n, 2000))
        for p in (boundary, boundary * 0.99):
            atoms = _all_atoms(lambda z: _iterate_ss(z, p), xs)
            assert atoms.min() >= -2e-10
        atoms = _all_atoms(lambda z: _iterate_ss(z, boundary + 0.02), xs)
        assert atoms.min() < -1e-9


def _iterate_ss(values, p):
    out = values[0]
    for value in values[1:]:
        out = schweizer_sklar(out, value, p)
    return out


def _all_atoms(T, values):
    n = values.shape[0]
    intersections = np.empty((1 << n, values.shape[1]))
    for mask in range(1 << n):
        intersections[mask] = T(np.where(
            np.array([(mask >> i) & 1 for i in range(n)])[:, None], values, 1.0))
    atoms = intersections.copy()
    for bit in range(n):
        for mask in range(1 << n):
            if not (mask >> bit) & 1:
                atoms[mask] -= atoms[mask | (1 << bit)]
    return atoms
