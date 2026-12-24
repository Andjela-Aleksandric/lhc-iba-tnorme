"""Parametarske granice i racionalna izolacija korena.

Formule koje ovaj modul kodira:
- Frank: s <= 1 + r_n;
- Hamacher: p <= 1 + r_(n+1);
- Schweizer–Sklar: p <= 1/(n-1).

Racunska konstrukcija je uparena sa analitickim izvodom u
docs/MATHEMATICAL_SCOPE.md. Frank/Hamacher granice slede iz n-monotonosti
generatora i interlacing svojstva Eulerijanskih polinoma; Sturm-ov niz zatim tacno
izoluje prvi pozitivan koren za dimenzije izracunate u ovom modulu.

Racionalno polovljenje daje interval [a,b] sa Q_n(a)>=0 i Q_n(b)<0.
Decimalni parametar R[n] je float aproksimacija sredine tog intervala i nije
egzaktan koren.
"""
from fractions import Fraction
from pathlib import Path
import numpy as np, pandas as pd

def polinomi(nmax):
    """Koeficijenti Q_n (od najnizeg stepena), n = 2..nmax."""
    Q = {2: [1]}
    for k in range(2, nmax):
        q = Q[k] + [0]
        Q[k + 1] = [q[i] * (1 + i) + (q[i - 1] * (i - k) if i else 0) for i in range(len(q))]
    return Q

def vrednost(q, z):
    v = Fraction(0)
    for c in reversed(q): v = v * z + c
    return v

def _trim(poly):
    poly = list(poly)
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return poly


def _derivative(poly):
    if len(poly) <= 1:
        return [Fraction(0)]
    return _trim([Fraction(i) * poly[i] for i in range(1, len(poly))])


def _remainder(dividend, divisor):
    """Exact polynomial remainder; coefficient order is increasing degree."""
    rem = _trim(dividend)
    divisor = _trim(divisor)
    if divisor == [0]:
        raise ZeroDivisionError("Polynomial division by zero.")
    while rem != [0] and len(rem) >= len(divisor):
        factor = rem[-1] / divisor[-1]
        shift = len(rem) - len(divisor)
        for i, coefficient in enumerate(divisor):
            rem[shift+i] -= factor * coefficient
        rem = _trim(rem)
    return rem


def sturm_sequence(poly):
    """Build an exact Sturm sequence over rational coefficients."""
    p0 = _trim([Fraction(x) for x in poly])
    p1 = _derivative(p0)
    if p1 == [0]:
        return [p0]
    sequence = [p0, p1]
    while True:
        rem = _remainder(sequence[-2], sequence[-1])
        if rem == [0]:
            break
        sequence.append([-x for x in rem])
    return sequence


def _sign_variations_at(sequence, x):
    signs = []
    for poly in sequence:
        value = vrednost(poly, x)
        if value > 0:
            signs.append(1)
        elif value < 0:
            signs.append(-1)
    return sum(left != right for left, right in zip(signs, signs[1:]))


def sturm_root_count(poly, left, right):
    """Exact number of distinct real roots in (left,right), endpoints not roots."""
    left, right = Fraction(left), Fraction(right)
    if not left < right:
        raise ValueError("Require left < right.")
    if vrednost(poly, left) == 0 or vrednost(poly, right) == 0:
        raise ValueError("Sturm interval endpoints must not be roots.")
    sequence = sturm_sequence(poly)
    return (_sign_variations_at(sequence, left)
            - _sign_variations_at(sequence, right))


def koreni_intervali(nmax, koraka=60):
    """Rational isolating intervals, certified by exact Sturm root counts.

    For each n>=3 returns (a,b) with Q_n(a)>0, Q_n(b)<0 and exactly
    one root of Q_n in (0,b); hence the isolated root is the first positive root.
    All polynomial arithmetic and endpoint evaluations use Fraction.
    """
    intervals, hi = {}, Fraction(2)
    for n, q in polinomi(nmax).items():
        if n == 2:
            continue
        lo, upper = Fraction(0), hi
        exact_root = None
        for _ in range(koraka):
            mid = (lo + upper) / 2
            value = vrednost(q, mid)
            if value == 0:
                exact_root = mid
                break
            if value > 0:
                lo = mid
            else:
                upper = mid

        if exact_root is not None:
            delta = Fraction(1, 2**(koraka+1))
            lower = exact_root - delta
            upper = exact_root + delta
            while (lower <= lo or upper >= hi
                   or vrednost(q, lower) <= 0
                   or vrednost(q, upper) >= 0):
                delta /= 2
                lower = exact_root - delta
                upper = exact_root + delta
            lo = lower

        if not (vrednost(q, lo) > 0 and vrednost(q, upper) < 0):
            raise ArithmeticError(f"Could not isolate the sign-changing root for Q_{n}.")

        # Sturm's theorem certifies that there is exactly one positive root up to upper.
        if sturm_root_count(q, Fraction(0), upper) != 1:
            raise ArithmeticError(f"Q_{n} does not have exactly one positive root in (0,b).")
        if sturm_root_count(q, lo, upper) != 1:
            raise ArithmeticError(f"Root interval for Q_{n} is not isolating.")

        intervals[n] = (lo, upper)
        hi = upper
    return intervals


R_INTERVALI = koreni_intervali(13)
R = {n: float((a+b)/2) for n, (a,b) in R_INTERVALI.items()}


def koreni(nmax, koraka=60):
    """Kompatibilni decimalni prikaz sredina racionalnih izolacionih intervala."""
    intervals = koreni_intervali(nmax, koraka)
    return {n: float((a+b)/2) for n, (a,b) in intervals.items()}

def parametar(fam, n):
    """Return a candidate boundary and an honest statement of its proof status.

    The status distinguishes analytically derived bounds from numerical
    candidates. The Frank and Hamacher derivations, including the Eulerian-root
    argument, are written out in docs/MATHEMATICAL_SCOPE.md.
    """
    if n < 2:
        raise ValueError("The number of attributes must be at least two.")
    if fam == "Schweizer-Sklar":
        return 1.0 / (n - 1), "analiticki_dokaz"
    if fam == "Frank":
        return (np.inf if n == 2 else 1 + R[n]), "analiticki_dokaz; koren tacno izolovan za izracunate dimenzije"
    if fam == "Hamacher":
        return 1 + R[n + 1], "analiticki_dokaz; koren tacno izolovan za izracunate dimenzije"
    if fam in ("Dombi", "Aczel-Alsina"):
        return 1.0, "kandidat; potpuni dokaz nije ukljucen"
    if fam == "Sugeno-Weber":
        return (0.0 if n == 2 else np.inf), "kandidat; potpuni dokaz nije ukljucen"
    if fam == "osnova":
        if n == 2:
            return 1.0, "kandidat; potpuni dokaz nije ukljucen"
        if n == 3:
            return 0.5, "kandidat; potpuni dokaz nije ukljucen"
        return None, "samo M; numericki/analiticki status nije razradjen"
    if fam == "Yager":
        if n == 2:
            return 1.0, "kandidat; potpuni dokaz nije ukljucen"
        if n == 3:
            return np.log(2) / np.log(1.5), "lokalna numericka provera; karakterizacija nije dokazana"
        return None, "samo M; potpuni dokaz nije ukljucen"
    if fam == "Mayor-Torrens":
        if n == 2:
            return 1.0, "kandidat; potpuni dokaz nije ukljucen"
        if n == 3:
            return 2 / 3, "lokalna numericka provera; karakterizacija nije dokazana"
        return None, "samo M; potpuni dokaz nije ukljucen"
    raise KeyError(fam)


if __name__ == "__main__":
    rows = []
    for n in range(3, 13):
        rlo, rhi = R_INTERVALI[n]
        hlo, hhi = R_INTERVALI[n+1]
        rows.append(dict(
            n=n,
            frank_s=1 + R[n],
            frank_r_lower=str(rlo),
            frank_r_upper=str(rhi),
            hamacher_p=1 + R[n+1],
            hamacher_r_lower=str(hlo),
            hamacher_r_upper=str(hhi),
            schweizer_sklar_p=1 / (n-1),
        ))
    d = pd.DataFrame(rows)
    d.to_csv(Path(__file__).resolve().parent / "granice.csv", index=False, float_format="%.15g")
    print(d.to_string(index=False))
