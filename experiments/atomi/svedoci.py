"""Svedoci: za svaku familiju i n = 2 do 8 jedna tacka sa negativnim atomom tik iza tacne granice.

Granice su dokazane u docs/MATHEMATICAL_SCOPE.md. Ova skripta je nezavisna provera obe strane:
  - iza granice: tacka iz dokaza i vrednost atoma racunata sa 60 cifara (mora biti negativna),
  - na granici:  najmanji atom na velikom uzorku ulaza (ne sme biti negativan preko 1e-10).
Pokretanje iz korena repozitorijuma:  python -m experiments.atomi.svedoci
"""
from pathlib import Path
import numpy as np, pandas as pd
import mpmath as mp
from granice import parametar
from n_arno import atoms, nary_assoc
from tnorme import FAM

mp.mp.dps = 60
mpf = mp.mpf
OUT = Path(__file__).resolve().parent
NS = range(2, 9)
KORAK = mpf("0.01")                    # relativno rastojanje od granice

# Aditivni generator (fi) i njegov inverz (psi) za Arhimedove familije.
def psi(fam, p):
    if fam == "Schweizer-Sklar":
        return lambda t: max(1 - p*t, mpf(0))**(1/p)
    if fam == "Frank":
        return lambda t: mp.log(1 + (p-1)*mp.exp(-t))/mp.log(p)
    if fam == "Hamacher":
        return lambda t: p/(mp.exp(t) + p - 1)
    if fam == "Yager":
        return lambda t: max(1 - t**(1/p), mpf(0))
    if fam == "Dombi":
        return lambda t: 1/(1 + t**(1/p))
    if fam == "Aczel-Alsina":
        return lambda t: mp.exp(-t**(1/p))
    if fam == "Sugeno-Weber":
        return lambda t: max(((1+p)**(1-t) - 1)/p, mpf(0))
    raise KeyError(fam)


def atom(T, potvrdjeni, negirani):
    """Vrednost atoma direktnim sabiranjem po podskupovima negiranih atributa."""
    r = mpf(0)
    k = len(negirani)
    for m in range(2**k):
        A = [negirani[i] for i in range(k) if m >> i & 1]
        r += (-1)**len(A) * T(potvrdjeni + A)
    return r


def T_generator(fam, p):
    """n-arna t-norma nad generatorskim koordinatama t_i, x_i = psi(t_i)."""
    f = psi(fam, p)
    return lambda t: f(mp.fsum(t))


def svedok(fam, n):
    """(parametar, potvrdjeni, negirani, vrednost, broj koriscenih atributa); ostali atributi su 1."""
    g, _ = parametar(fam, n)
    if fam == "osnova":
        t = mpf(g)*(1+KORAK) if g > 0 else KORAK
        T = lambda x: (1-t)*min([mpf(1)]+x) + t*max(mpf(0), mp.fsum(x) - len(x) + 1)
        if n == 2:
            return None                # cela familija je dopustiva za n = 2
        x = ([], [mpf(1)/2]*3) if n == 3 else ([mpf(2)/3], [mpf(2)/3]*3)
        return t, *x, atom(T, *x)
    if fam == "Mayor-Torrens":
        if n == 2:
            return None
        l = mpf(g)*(1+KORAK) if g > 0 else KORAK
        def T(x):
            r = mpf(1)
            for b in x:
                r = max(r+b-l, mpf(0)) if r <= l and b <= l else min(r, b)
            return r
        x = ([], [l/2]*3) if n == 3 else ([2*l/3], [2*l/3]*3)
        return l, *x, atom(T, *x)
    if fam == "Frank" and n == 2:
        return None
    if fam == "Sugeno-Weber":
        if n == 2:
            p = -KORAK; T = T_generator(fam, p); f = psi(fam, p)
            t = [mpf("0.25")]*2
            return p, [], [f(z) for z in t], atom(T, [], t)
        p = mpf(100); c = 1+p; L = mp.log(c)
        a = 1 - 1/(2*c)
        t = [-mp.log(a)/L]*2 + [1 + mp.log(a)/L]     # a1 = a2 = a, a3 = 1/(c a)
        f = psi(fam, p); T = T_generator(fam, p)
        return p, [], [f(z) for z in t], atom(T, [], t)
    # Ostale familije: k jednakih generatorskih koordinata, najdublja tacka na mrezi.
    if fam == "Yager" and n >= 4:
        p = mpf(10); f = psi(fam, p); T = T_generator(fam, p)
        t = mpf("0.1"); u = [1-2*t]; w = [t]*3
        return p, [f(u[0])], [f(z) for z in w], atom(T, u, w)
    gornja = fam in ("Schweizer-Sklar", "Frank", "Hamacher")
    if fam in ("Frank", "Hamacher"):   # granica je blizu 1, pa se pomera rastojanje od proizvoda
        from granice import R_INTERVALI
        a, b = R_INTERVALI[n if fam == "Frank" else n+1]
        r = (mpf(a.numerator)/a.denominator + mpf(b.numerator)/b.denominator)/2
        p = 1 + r*(1+KORAK)
    elif fam == "Schweizer-Sklar":
        p = (1+KORAK)/(n-1)
    else:
        p = (mp.log(2)/mp.log(mpf(3)/2) if fam == "Yager" and n == 3 else mpf(1))*(1-KORAK)
    f = psi(fam, p); T = T_generator(fam, p)
    k = n if gornja or fam == "Yager" else 2
    kandidati = [mpf(10)**(-mpf(j)/8) for j in range(0, 81)] + [mpf(j)/40 for j in range(1, 41)]
    if fam in ("Frank", "Hamacher"):
        kandidati = kandidati[1:81]
    dijagonala = lambda t: mp.fsum((-1)**j*mp.binomial(k, j)*f(j*t) for j in range(k+1))
    t = min(kandidati, key=dijagonala)
    return p, [], [f(t)]*k, dijagonala(t)


def najmanji_na_granici(fam, n, rng):
    g, _ = parametar(fam, n)
    X = np.concatenate([rng.random((n, 20_000)), 1 - 10.0**rng.uniform(-4, 0, (n, 20_000)),
                        np.tile(np.linspace(0.001, 0.999, 999), (n, 1))], axis=1)
    if fam == "osnova":
        T = lambda X: (1-g)*X.min(0) + g*np.maximum(X.sum(0)-(len(X)-1), 0)
    else:
        T = nary_assoc(FAM[fam]["f"], g)
    return float(atoms(T, X).min())


def tabela():
    rng = np.random.default_rng(2026)
    rows = []
    for fam in ["osnova"] + list(FAM):
        for n in NS:
            g, _ = parametar(fam, n)
            s = svedok(fam, n)
            r = dict(familija=fam, n=n, granica=float(g), najmanji_atom_na_granici=najmanji_na_granici(fam, n, rng))
            if s is None:
                r.update(parametar_iza=None, potvrdjeni="", negirani="", atom_iza=None)
            else:
                p, S, N, v = s
                zapis = lambda z: " ".join(mp.nstr(q, 12) for q in z)
                r.update(parametar_iza=float(p), potvrdjeni=zapis(S), negirani=zapis(N), atom_iza=mp.nstr(v, 8))
            rows.append(r)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    d = tabela()
    d.to_csv(OUT / "svedoci.csv", index=False, float_format="%.12g")
    print(d.drop(columns=["potvrdjeni", "negirani"]).to_string())
