"""Cena dopustivosti na 40 podela: greska na parovima sa rho < 0 kada parametar mora da ostane
dopustiv za n atributa. Postupak za jednu podelu je funkcija cena u trojke.py.

Pokretanje iz korena repozitorijuma:  python -m experiments.wine.cena_podele [broj_podela]
"""
import sys
from multiprocessing import Pool
from pathlib import Path

import pandas as pd

from experiments.wine.trojke import cena

OUT = Path(__file__).resolve().parent


def posao(seme):
    greske, parova = cena(seme)
    return greske.rename(seme), parova


if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    with Pool() as pool:
        rez = pool.map(posao, range(N), chunksize=1)
    d = pd.concat([r[0] for r in rez], axis=1).T
    s = pd.DataFrame({"srednji_mae": d.mean(), "sd": d.std(ddof=1)})
    s["podela"], s["prosecno_parova"] = N, sum(r[1] for r in rez) / N
    s.rename_axis("model").to_csv(OUT / "cena_podele.csv", float_format="%.6f")
    print(s.round(3).to_string())
