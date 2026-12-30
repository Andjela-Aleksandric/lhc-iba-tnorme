"""Dopustivost u IBA pri istoj itosti: granice, svedoci iz dokaza i najveca dopustiva itost.

Pokretanje: python -m experiments.hiperkonjunkcija.dopustivost
Izlazi: najveca_dopustiva_itost.csv, svedoci.csv, primer_dva.csv, primer_tri.csv,
najmanji_atom_n3.csv
"""
import itertools
from pathlib import Path

import mpmath as mp
import numpy as np
import pandas as pd

from experiments.hiperkonjunkcija import operatori as op
from granice import parametar

OVDE = Path(__file__).parent
# familije kod kojih je najveca dopustiva itost odredjena konacnom granicom parametra
GRANICE_IZNAD = ("Schweizer-Sklar", "Frank", "Hamacher", "Yager", "Mayor-Torrens")


def atomi(T, x):
    """Atomi za jednu tacku. T prima niz od bar dva ulaza; za prazan skup je 1, a za jedan ulaz sam ulaz."""
    n = len(x)
    g = [1 if not K else x[K[0]] if len(K) == 1 else T([x[i] for i in K])
         for K in ([i for i in range(n) if m >> i & 1] for m in range(2 ** n))]
    for i in range(n):
        for m in range(2 ** n):
            if not m >> i & 1:
                g[m] = g[m] - g[m | 1 << i]
    return g


def na_nizu(f, *arg):
    def T(v):
        with np.errstate(divide="ignore"):
            return float(f(*arg, np.array([v]))[0])
    return T


def gl_iz_n(alfa, n):
    """GL operator ciji je parametar odredjen itoscu za n ulaza, a primenjuje se i na svaki manji skup."""
    aP = op.itost_proizvoda(n)
    if alfa <= aP:
        lam = (alfa - 1) / (aP - 1)
        return lambda v: (1 - lam) * min(v) + lam * float(np.prod(v))
    c = op.eksponent(alfa, n)
    return lambda v: float(np.prod(v)) ** c


def najveca_itost(n, m=17):
    X = op.tacke(n, m)
    P, aP, red = X.prod(1), op.itost_proizvoda(n), []
    for ime in GRANICE_IZNAD:
        g = parametar(ime, n)[0]
        if ime in ("Yager", "Mayor-Torrens") and n > 3:      # tada je dopustiv samo minimum
            continue
        T = op.FAMILIJE[ime][0](np.log(g) if ime == "Frank" else g, X) if np.isfinite(g) else np.maximum(0, X.sum(1) - n + 1)
        a = aP + (n + 1) / (n - 1) * (P - T).mean()
        d = np.abs(T - op.gl(a, X)).mean()
        red.append((n, ime, g, aP, a, op.itost_lukasijevica(n), 100 * (a - aP) / (op.itost_lukasijevica(n) - aP), d))
    return red


def svedok_ss(n, lam):
    """Najmanja vrednost atoma nijedan na jednakim ulazima za Svajcer-Sklara (100 cifara)."""
    mp.mp.dps = 100
    lam = mp.mpf(lam.numerator) / lam.denominator if hasattr(lam, "numerator") else mp.mpf(lam)
    naj = mp.inf
    for j in range(1, 400):
        t = mp.mpf(j) / 400
        for t in (t, t ** 6, t ** 12):
            naj = min(naj, mp.fsum((-1) ** k * mp.binomial(n, k) * max(mp.mpf(0), 1 - k * t) ** (1 / lam) for k in range(n + 1)))
    return naj


def najmanji_atom_n3(k=40):
    """Najmanji atom na mrezi koraka 1/k za tri ulaza, u zavisnosti od itosti."""
    o = np.arange(1, k + 1) / k
    o[-1] = 1 - 1e-12
    G = np.array(list(itertools.combinations_with_replacement(o, 3)))
    X, red = op.tacke(3, 15), []

    def najmanji(T):
        g = {(): np.ones(len(G)), **{(i,): G[:, i] for i in range(3)}}
        g |= {K: T(G[:, K]) for K in ((0, 1), (0, 2), (1, 2), (0, 1, 2))}
        return min(sum((-1) ** len(A) * g[tuple(sorted(S + A))] for r in range(4 - len(S))
                       for A in itertools.combinations([i for i in range(3) if i not in S], r)).min() for S in g)

    for alfa in np.round(np.arange(1.01, 1.4101, 0.01), 2):
        aP = op.itost_proizvoda(3)
        lam, c = (alfa - 1) / (aP - 1), op.eksponent(alfa, 3)
        T = (lambda Z: (1 - lam) * Z.min(1) + lam * Z.prod(1)) if alfa <= aP else (lambda Z: Z.prod(1) ** c)
        r = {"GL": najmanji(T)}
        for ime in ("Schweizer-Sklar", "Aczel-Alsina"):
            p = op.uskladi(ime, op.sr_za_itost(alfa, 3), X)[0]
            r[ime] = najmanji(lambda Z: op.FAMILIJE[ime][0](p, Z))
        red += [(alfa, a, min(b, 0) if b > -1e-9 else b) for a, b in r.items()]
    pd.DataFrame(red, columns="itost operator najmanji_atom".split()).to_csv(OVDE / "najmanji_atom_n3.csv", index=False, float_format="%.8f")


def main():
    red = [r for n in range(2, 11) for r in najveca_itost(n)]
    pd.DataFrame(red, columns="n familija granica_parametra itost_proizvoda najveca_itost itost_lukasijevica deo_opsega_proc srednja_razlika_od_gl".split()
                 ).to_csv(OVDE / "najveca_dopustiva_itost.csv", index=False, float_format="%.8g")

    red = []
    for n in range(2, 9):
        g = mp.mpf(1) / (n - 1)
        red.append((n, "Schweizer-Sklar na granici", float(svedok_ss(n, g))))
        red.append((n, "Schweizer-Sklar 5 % iznad granice", float(svedok_ss(n, g * mp.mpf("1.05")))))
        a = (op.itost_proizvoda(n) + op.itost_lukasijevica(n)) / 2
        red.append((n, "GL na sredini visokog opsega", atomi(gl_iz_n(a, n), [0.5] + [1.0] * (n - 1))[0]))
        # atom u kome prva dva ulaza nisu ispunjena, a svi ostali jesu; ulazi jednaki 1 izostavljaju se (T(x, 1) = x)
        red.append((n, "Aczel-Alsina 0,8", atomi(na_nizu(op.aczel_alsina, 0.8), [np.exp(-0.01)] * 2)[0]))
    pd.DataFrame(red, columns="n operator najmanji_atom".split()).to_csv(OVDE / "svedoci.csv", index=False, float_format="%.6g")

    # dva kriterijuma, A = 0,5 i B = 1; itost 1,38
    red, alfa = [], 1.38
    X = op.tacke(2, 17)
    ss = op.uskladi("Schweizer-Sklar", op.sr_za_itost(alfa, 2), X)[0]
    aa = op.uskladi("Aczel-Alsina", op.sr_za_itost(alfa, 2), X)[0]
    for ime, T in (("Proizvod", lambda v: v[0] * v[1]), ("GL", gl_iz_n(alfa, 2)),
                   ("Schweizer-Sklar", na_nizu(op.schweizer_sklar, ss)), ("Aczel-Alsina", na_nizu(op.aczel_alsina, aa))):
        for x in ((0.5, 1.0), (0.9, 0.9)):
            a = atomi(T, list(x))
            red.append((ime, *x, a[3], a[1], a[2], a[0], a[1] + a[2] + a[3], a[0] + a[2] + a[3]))
    pd.DataFrame(red, columns="operator A B A_i_B samo_A samo_B nijedan A_ili_B ako_A_onda_B".split()).to_csv(
        OVDE / "primer_dva.csv", index=False, float_format="%.6f")

    # tri kriterijuma, itost ispod (1,15) i iznad (1,30) itosti proizvoda 1,25
    red, n = [], 3
    X = op.tacke(3, 17)
    for alfa in (1.15, 1.30):
        clan = {"GL": gl_iz_n(alfa, 3)}
        for ime in ("Schweizer-Sklar", "Aczel-Alsina"):
            clan[ime] = na_nizu(op.FAMILIJE[ime][0], op.uskladi(ime, op.sr_za_itost(alfa, 3), X)[0])
        for ime, T in clan.items():
            for x in ((0.6, 0.9, 0.95), (0.8, 0.9, 0.9)):
                a = atomi(T, list(x))
                red.append((alfa, ime, *x, a[7], a[3] + a[5] + a[7], sum(a[1:]), 1 - a[7] - a[1] - a[2] - a[4] - a[0], min(a)))
    pd.DataFrame(red, columns="itost operator A B C sva_tri A_i_B_ili_C bar_jedan tacno_dva najmanji_atom".split()).to_csv(
        OVDE / "primer_tri.csv", index=False, float_format="%.6f")


if __name__ == "__main__":
    main()
    najmanji_atom_n3()
    for f in ("najveca_dopustiva_itost", "svedoci", "primer_dva", "primer_tri"):
        print(f, pd.read_csv(OVDE / f"{f}.csv").to_string(index=False), sep="\n")
