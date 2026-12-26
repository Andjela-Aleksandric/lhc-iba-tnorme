"""Nezavisna stroga provera granica: intervalna aritmetika i tacan racun sa celim brojevima.

1. Iza granice: atom u svedoku racuna se binarnom formulom t-norme (bez generatora iz dokaza) u
   intervalnoj aritmetici. Ako je gornji kraj intervala manji od nule, atom je sigurno negativan.
2. Frank i Hamaher do granice: polinom k-tog izvoda generatora izvodi se uzastopnim diferenciranjem i
   poredi sa Ojlerovim polinomom iz eksplicitne formule. Pozitivnost na [0, donji kraj za r_n] sledi iz
   pozitivnih Bernstajnovih koeficijenata, a promena znaka iz vrednosti na gornjem kraju (razlomci).
Ovo je racunska provera i ne zamenjuje citanje dokaza.
Pokretanje iz korena repozitorijuma:  python -m experiments.atomi.sertifikat
"""
from fractions import Fraction
from math import comb
from pathlib import Path

import mpmath as mp
import pandas as pd
from mpmath import iv

from experiments.atomi.svedoci import NS, svedok
from granice import R_INTERVALI
from tnorme import FAM

iv.dps = 80
OUT = Path(__file__).resolve().parent


def _nenegativan(x):
    return iv.mpf([max(x.a, 0), max(x.b, 0)])


def _stepen(x, q):
    """x^q za x >= 0 i q > 0, i kada interval sadrzi nulu."""
    if x.b == 0:
        return iv.mpf(0)
    if x.a > 0:
        return x ** q
    return iv.mpf([0, (iv.mpf(x.b) ** q).b])


def _min(a, b):
    return iv.mpf([min(a.a, b.a), min(a.b, b.b)])


def _mt(a, b, l):
    """Major-Torens za ulaze i meduredultate koji su jasno odvojeni od l."""
    if (a.b <= l.a) and (b.b <= l.a):
        return _nenegativan(a + b - l)
    if a.a > l.b or b.a > l.b:
        return _min(a, b)
    raise ValueError("ulaz nije odvojen od granice kvadrata")


BINARNO = {
    "Schweizer-Sklar": lambda a, b, p: _stepen(_nenegativan(_stepen(a, p) + _stepen(b, p) - 1), 1 / p),
    "Frank": lambda a, b, s: iv.log(1 + (s ** a - 1) * (s ** b - 1) / (s - 1)) / iv.log(s),
    "Hamacher": lambda a, b, p: a * b / (p + (1 - p) * (a + b - a * b)),
    "Yager": lambda a, b, p: _nenegativan(1 - _stepen(_stepen(1 - a, p) + _stepen(1 - b, p), 1 / p)),
    "Dombi": lambda a, b, p: 1 / (1 + _stepen(_stepen(1 / a - 1, p) + _stepen(1 / b - 1, p), 1 / p)),
    "Aczel-Alsina": lambda a, b, p: iv.exp(-_stepen(_stepen(-iv.log(a), p) + _stepen(-iv.log(b), p), 1 / p)),
    "Sugeno-Weber": lambda a, b, p: _nenegativan((a + b - 1 + p * a * b) / (1 + p)),
    "Mayor-Torrens": _mt,
}


def atom_intervalno(fam, p, potvrdjeni, negirani):
    p, S, N = iv.mpf(p), [iv.mpf(x) for x in potvrdjeni], [iv.mpf(x) for x in negirani]

    def T(x):
        if not x:
            return iv.mpf(1)
        if fam == "osnova":
            m = x[0]
            for b in x[1:]:
                m = _min(m, b)
            return (1 - p) * m + p * _nenegativan(sum(x, iv.mpf(0)) - (len(x) - 1))
        r = x[0]
        for b in x[1:]:
            r = BINARNO[fam](r, b, p)
        return r

    z = iv.mpf(0)
    for m in range(2 ** len(N)):
        A = [N[i] for i in range(len(N)) if m >> i & 1]
        z += (-1) ** len(A) * T(S + A)
    return z


def izvod_log(k):
    """Celobrojni P_k za koji je D^k ln(1+u) = (-1)^k u P_k(u) / (1+u)^k, gde je D = -u d/du."""
    P = [1]
    for j in range(1, k):
        Q = [0] * (len(P) + 1)
        for i, c in enumerate(P):          # (1+u)(P + u P') - j u P
            Q[i] += c * (1 + i)
            Q[i + 1] += c * (1 + i) - j * c
        while len(Q) > 1 and Q[-1] == 0:
            Q.pop()
        P = Q
    # D = -u d/du unosi (-1) po koraku, pa je P_k bez znaka
    return P


def ojlerov(m):
    """Koeficijenti A_m iz eksplicitne formule sa binomnim koeficijentima."""
    if m == 0:
        return [1]
    return [sum((-1) ** j * comb(m + 1, j) * (k + 1 - j) ** m for j in range(k + 1)) for k in range(m)]


def bernstajn(c, b):
    """Bernstajnovi koeficijenti polinoma c na [0, b]."""
    n = len(c) - 1
    return [sum(Fraction(comb(i, j), comb(n, j)) * c[j] * b ** j for j in range(i + 1)) for i in range(n + 1)]


def tabela_svedoka():
    r = []
    for fam in ["osnova"] + list(FAM):
        for n in NS:
            s = svedok(fam, n)
            if s is None:
                continue
            p, S, N, _ = s
            z = atom_intervalno(fam, p, S, N)
            r.append((fam, n, mp.nstr(mp.mpf(z.a), 10), mp.nstr(mp.mpf(z.b), 10), bool(z.b < 0)))
    return pd.DataFrame(r, columns=["familija", "n", "donji_kraj", "gornji_kraj", "sigurno_negativan"])


def tabela_korena(nmax=9):
    """r_k za k = 3..nmax: Frank za n koristi r_n, a Hamaher r_(n+1)."""
    r = []
    for k in range(3, nmax + 1):
        A = ojlerov(k - 1)
        c = [(-1) ** i * a for i, a in enumerate(A)]             # A_{k-1}(-z)
        lo, hi = R_INTERVALI[k]
        r.append((k, izvod_log(k) == c, all(x > 0 for x in bernstajn(c, lo)[:-1]) and bernstajn(c, lo)[-1] >= 0,
                  sum(x * hi ** i for i, x in enumerate(c)) <= 0, float(lo), float(hi - lo)))
    return pd.DataFrame(r, columns=["k", "izvod_je_ojlerov", "pozitivan_do_r", "nepozitivan_iza_r", "r", "sirina"])


if __name__ == "__main__":
    a, b = tabela_svedoka(), tabela_korena()
    a.to_csv(OUT / "sertifikat_svedoci.csv", index=False)
    b.to_csv(OUT / "sertifikat_koreni.csv", index=False)
    print(a.to_string(), b.to_string(), sep="\n")
