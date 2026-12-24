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

def koreni_intervali(nmax, koraka=80):
    """Racionalni intervali koji izoluju znak-promenu za svaki racunati koren.

    Za svaki n>=3 vraca (a,b) sa Q_n(a)>=0 i Q_n(b)<0.
    Ovaj postupak sertifikuje postojanje korena u intervalu, ali ne dokazuje
    jedinstvenost korena niti da je izolovani koren prvi pozitivan bez
    zasebnog argumenta interlacing-a / lokacije svih pozitivnih korena.
    """
    intervals, hi = {}, Fraction(2)
    for n, q in polinomi(nmax).items():
        if n == 2:
            continue
        lo, upper = Fraction(0), hi
        for _ in range(koraka):
            mid = (lo + upper) / 2
            if vrednost(q, mid) >= 0:
                lo = mid
            else:
                upper = mid
        intervals[n] = (lo, upper)
        # Sledeci koren se izoluje u intervalu [0, gornja granica prethodnog].
        hi = upper
    return intervals


R_INTERVALI = koreni_intervali(13)
R = {n: float((a+b)/2) for n, (a,b) in R_INTERVALI.items()}


def koreni(nmax, koraka=80):
    """Kompatibilni decimalni prikaz sredina racionalnih izolacionih intervala."""
    intervals = koreni_intervali(nmax, koraka)
    return {n: float((a+b)/2) for n, (a,b) in intervals.items()}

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
