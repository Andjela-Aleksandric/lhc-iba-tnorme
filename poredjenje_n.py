"""Odstupanje familija od direktnog n-arnog LHC na intervalu od M do P, za n = 2 do 6.

Parametar familije bira se na dva nacina:
  binarno - ista konjunktivnost za dva atributa, kao u poredjenje.py (za kopule to znaci isti
            Spirmanov koeficijent svakog para atributa),
  n-arno  - ista srednja vrednost n-arnog operatora na uzorku, odnosno ista n-arna konjunktivnost.
Isti slucajni ulazi koriste se za sve familije.
rel_proc je 100 * E|T - H| / E[H], a se_proc je standardna greska te ocene (delta metod).
"""
import numpy as np, pandas as pd
from scipy.optimize import brentq
from tnorme import FAM
from n_arno import nary_assoc, nary_lhc
from poredjenje import param_for_alpha, OVDE, U_LO, U_HI

N = 200_000
TEZINE = np.round(np.linspace(0, 1, 41), 4)
FAMILIJE = ("Frank", "Aczel-Alsina", "Schweizer-Sklar", "Yager", "Mayor-Torrens")


def odstupanje(T, H):
    """Relativno odstupanje u procentima i njegova standardna greska."""
    d = np.abs(T - H)
    k = d.mean() / H.mean()
    return 100 * k, 100 * np.std(d - k * H, ddof=1) / (np.sqrt(len(H)) * H.mean())


def param_n_arno(fam, X, H, lam):
    """Parametar za koji n-arna familija ima istu srednju vrednost kao H; None ako ga nema."""
    F = FAM[fam]
    if lam == 0: return F["special"]["M"]
    if lam == 1 and "P" in F["special"]: return F["special"]["P"]
    g = lambda u: nary_assoc(F["f"], F["to_p"](u))(X).mean() - H.mean()
    lo, hi = max(U_LO, 1e-3), min(U_HI, 1 - 1e-3)
    if g(lo) * g(hi) > 0: return None
    return float(F["to_p"](brentq(g, lo, hi, xtol=1e-9)))


if __name__ == "__main__":
    X = np.random.default_rng(2026).random((6, N))
    rows = []
    for lam in TEZINE:
        for fam in FAMILIJE:
            p2 = param_for_alpha(fam, 1 + lam / 4)
            for n in range(2, 7):
                H = nary_lhc(float(lam))(X[:n])
                for nacin, p in (("binarno", p2), ("n-arno", param_n_arno(fam, X[:n], H, lam))):
                    if p is None:
                        continue
                    Tn = nary_assoc(FAM[fam]["f"], p)(X[:n])
                    rel, se = odstupanje(Tn, H)
                    rows.append(dict(uskladjivanje=nacin, familija=fam, lam=lam, parametar=p, n=n,
                                     rel_proc=rel, se_proc=se, sr_apsolutno=np.abs(Tn - H).mean(),
                                     max_aps=np.abs(Tn - H).max()))
    df = pd.DataFrame(rows)
    df.to_csv(OVDE / "rezultati_poredjenja_n.csv", index=False, float_format="%.10g")
    print(df.groupby(["uskladjivanje", "familija", "n"]).agg(
        tacaka=("lam", "size"), sr=("rel_proc", "mean"), najvece=("rel_proc", "max"), se=("se_proc", "max"),
        sr_aps=("sr_apsolutno", "mean"), max_aps=("max_aps", "max")).round(4).to_string())
