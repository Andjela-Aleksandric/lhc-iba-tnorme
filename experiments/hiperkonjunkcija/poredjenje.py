"""GL hiperkonjunkcija naspram osam familija t-normi pri istoj n-arnoj itosti.

Pokretanje: python -m experiments.hiperkonjunkcija.poredjenje [n ...]
Za svako n i svaki opseg uzima se 12 ravnomerno rasporedjenih itosti. Srednja vrednost svakog clana
familije uskladjena je sa GL operatorom na istim tackama. Kolona isti_redosled_proc je udeo slucajnih
parova alternativa koje oba operatora redjaju isto. Racun se ponavlja sa dva semena.
"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from experiments.hiperkonjunkcija import operatori as op

OVDE = Path(__file__).parent
SEMENA = (2027, 99)


def jedan(posao):
    n, seme = posao
    X = op.tacke(n, 15 if n < 7 else 16, seme)
    aP, aW = op.itost_proizvoda(n), op.itost_lukasijevica(n)
    red = []
    pr = np.random.default_rng(seme).permutation(len(X)).reshape(2, -1)
    znak = lambda v: np.sign(v[pr[0]] - v[pr[1]])
    for opseg, a, b in (("niska", 1.0, aP), ("visoka", aP, aW)):
        for alfa in np.linspace(a, b, 14)[1:-1]:
            H = op.gl(alfa, X)
            for ime in op.FAMILIJE:
                r = op.uskladi(ime, H.mean(), X)
                if r is None:
                    red.append((n, seme, opseg, alfa, ime, np.nan, np.nan, np.nan, np.nan, np.nan))
                    continue
                d = np.abs(r[1] - H)
                red.append((n, seme, opseg, alfa, ime, r[0], d.mean(), 100 * d.mean() / H.mean(), d.max(),
                            100 * (znak(r[1]) == znak(H)).mean()))
    return red


def main(ns):
    with ProcessPoolExecutor(4) as ex:
        redovi = [r for d in ex.map(jedan, [(n, s) for n in sorted(ns, reverse=True) for s in SEMENA]) for r in d]
    df = pd.DataFrame(redovi, columns="n seme opseg itost familija parametar srednja relativna_proc najveca isti_redosled_proc".split())
    df = df.sort_values(["seme", "n", "opseg", "itost", "familija"], ascending=[False, True, True, True, True])
    df[df.seme == SEMENA[0]].drop(columns="seme").to_csv(OVDE / "poredjenje_po_itosti.csv", index=False, float_format="%.8g")
    g = df.groupby(["seme", "n", "opseg", "familija"]).agg(
        srednja=("srednja", "mean"), najveca_po_itosti=("srednja", "max"), relativna_proc=("relativna_proc", "mean"),
        najveca=("najveca", "max"),
        isti_redosled_proc=("isti_redosled_proc", "mean"), pokriveno=("srednja", lambda z: z.notna().mean())).reset_index()
    a, b = (g[g.seme == s].drop(columns="seme").set_index(["n", "opseg", "familija"]) for s in SEMENA)
    a["srednja_drugo_seme"] = b["srednja"]
    a.reset_index().to_csv(OVDE / "poredjenje.csv", index=False, float_format="%.6g")
    return a.reset_index()


if __name__ == "__main__":
    z = main([int(x) for x in sys.argv[1:]] or range(2, 11))
    puno = z[z.pokriveno == 1].sort_values(["n", "opseg", "srednja"])
    print(puno.groupby(["n", "opseg"]).head(3).to_string(index=False))
