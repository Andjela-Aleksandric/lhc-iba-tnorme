"""Tacne granice parametra za koje su svi atomi nenegativni za n atributa.

Frank:            s <= 1 + r_n
Hamaher:          p <= 1 + r_{n+1}     (inverzni generator je izvod Frankovog, do mnozioca)
Svajcer-Sklar:    p <= 1 / (n - 1)
r_n je prvi pozitivan koren polinoma Q_n: Q_2 = 1, Q_{k+1} = [1 - (k-1)z] Q_k + z(1+z) Q_k'.
Koreni se odredjuju polovljenjem nad razlomcima, bez zaokruzivanja.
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

def koreni(nmax, koraka=60):
    """r_n za n = 3..nmax. Koreni se preplicu, pa je r_{n+1} jedini koren u (0, r_n)."""
    r, hi = {}, Fraction(2)
    for n, q in polinomi(nmax).items():
        if n == 2: continue
        lo, h = Fraction(0), hi
        for _ in range(koraka):
            m = (lo + h) / 2
            if vrednost(q, m) >= 0: lo = m
            else: h = m
        r[n] = float((lo + h) / 2); hi = h
    return r

R = koreni(13)

def parametar(fam, n):
    """(parametar na granici, osnov) ili (None, "samo M"); osnov je "dokaz" ili "dokaz neophodnosti".

    Za n >= 4 Jager, Major-Torens i osnova dopustaju samo minimum, a Sugeno-Veber za n >= 3
    samo proizvod. "Dokaz neophodnosti": iznad granice postoji negativan atom, a da ga ispod nema
    provereno je numericki.
    """
    if fam == "Schweizer-Sklar": return 1.0 / (n - 1), "dokaz"
    if fam == "Frank":           return (np.inf if n == 2 else 1 + R[n]), "dokaz"
    if fam == "Hamacher":        return 1 + R[n + 1], "dokaz"
    if fam in ("Dombi", "Aczel-Alsina"): return 1.0, "dokaz"
    if fam == "Sugeno-Weber":    return (0.0 if n == 2 else np.inf), "dokaz"
    if n >= 4 and fam in ("Yager", "Mayor-Torrens", "osnova"): return None, "samo M"
    if fam == "osnova":          return {2: 1.0, 3: 0.5}[n], "dokaz"
    if fam == "Yager":           return {2: 1.0, 3: np.log(2) / np.log(1.5)}[n], "dokaz" if n == 2 else "dokaz neophodnosti"
    if fam == "Mayor-Torrens":   return {2: 1.0, 3: 2 / 3}[n], "dokaz" if n == 2 else "dokaz neophodnosti"
    raise KeyError(fam)

if __name__ == "__main__":
    d = pd.DataFrame([dict(n=n, frank_s=1 + R[n], hamacher_p=1 + R[n + 1], schweizer_sklar_p=1 / (n - 1)) for n in range(3, 13)])
    d.to_csv(Path(__file__).resolve().parent / "granice.csv", index=False, float_format="%.12g")
    print(d.to_string(index=False))
