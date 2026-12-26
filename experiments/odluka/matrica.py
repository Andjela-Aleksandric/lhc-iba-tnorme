"""Da li Gausova kopula tacno postize sve zadate Spirmanove koeficijente.

Uslov je da matrica 2 sin(pi rho_ij / 6) bude pozitivno semidefinitna. Ako vazi za sve atribute skupa,
vazi i za svaki njihov podskup (glavna podmatrica). U suprotnom se negativne sopstvene vrednosti svode na
nulu, pa je dato i najvece odstupanje ostvarenog koeficijenta od zadatog.
Pokretanje iz korena repozitorijuma:  python -m experiments.odluka.matrica
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from experiments.odluka.odluka import OBLIK, korelacije_unutar, skup
from experiments.odluka.preseci import PONAVLJANJA, podela


def provera(R):
    S = 2 * np.sin(np.pi * R / 6)
    np.fill_diagonal(S, 1.0)
    e, Q = np.linalg.eigh(S)
    K = (Q * np.maximum(e, 0)) @ Q.T
    s = np.sqrt(np.diag(K))
    return e[0], np.abs(6 / np.pi * np.arcsin(np.clip(K / np.outer(s, s), -1, 1) / 2) - R).max()


if __name__ == "__main__":
    r = []
    for ime, broj in PONAVLJANJA.items():
        for k in range(broj):
            r.append((ime, "preseci", *provera(spearmanr(podela(ime, k)[0]).statistic)))
    for ime in OBLIK:
        r.append((ime, "odluka", *provera(korelacije_unutar(*skup(ime)))))
    d = pd.DataFrame(r, columns=["skup", "eksperiment", "najmanja_sopstvena", "odstupanje"])
    d["tacno"] = d.najmanja_sopstvena >= -1e-10
    z = d.groupby(["eksperiment", "skup"]).agg(matrica=("tacno", "size"), tacno=("tacno", "sum"),
                                               najmanja_sopstvena=("najmanja_sopstvena", "min"),
                                               najvece_odstupanje=("odstupanje", "max"))
    z.to_csv(Path(__file__).resolve().parent / "matrica.csv", float_format="%.6f")
    print(z)
