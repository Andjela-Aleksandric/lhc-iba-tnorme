"""Eksperiment 1: nenegativnost atoma na intervalu W -> M (konjunktivnost 1 .. 3/2), n = 2..6.

Za svaku familiju i 21 vrednost konjunktivnosti (korak 0,025) trazi se najmanji atom na [0,1]^n
slucajnom pretragom (uniformne tacke, tacke uz ivice, dijagonala, dve vrednosti) i lokalnom optimizacijom.
Izlaz: rez_eksperiment1.csv u ovoj fascikli.
"""
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from zajednicko import *
import pandas as pd
from multiprocessing import Pool

ALPHE = np.round(np.linspace(1.0, 1.5, 21), 4)
OPER = ["osnova"] + list(FAM)
NS = (2, 3, 4, 5, 6)

def posao(arg):
    fam, a = arg
    Tn, p = operator(fam, a)
    out = []
    if Tn is None:
        return [dict(operator=fam, alpha=a, parametar=np.nan, n=n, min_atom=np.nan, skup=None, tacka=None) for n in NS]
    for n in NS:
        rng = np.random.default_rng(1000 * n + int(a * 1000))
        v, x, m = najmanji_atom(Tn, n, rng, N=20000 if n < 6 else 8000)
        S = "{" + ",".join(str(i + 1) for i in range(n) if m >> i & 1) + "}"
        out.append(dict(operator=fam, alpha=a, parametar=p, n=n, min_atom=float(v), skup=S,
                        tacka=" ".join(f"{z:.5f}" for z in x)))
    print(fam, a, [round(r["min_atom"], 6) for r in out], flush=True)
    return out

if __name__ == "__main__":
    jobs = [(f, a) for f in OPER for a in ALPHE]
    with Pool(4) as P:
        res = P.map(posao, jobs, chunksize=1)
    df = pd.DataFrame([r for rr in res for r in rr])
    df.to_csv(os.path.join(os.path.dirname(__file__), "rez_eksperiment1.csv"), index=False)
