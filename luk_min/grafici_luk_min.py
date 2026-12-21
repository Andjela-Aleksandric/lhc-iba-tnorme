"""Slike za eksperimente na intervalu W -> M."""
import os, pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
H = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": "#e3e3e3",
                     "grid.linewidth": 0.6, "axes.formatter.use_locale": False})
zarez = FuncFormatter(lambda v, p: f"{v:g}".replace(".", ","))
BOJE = {"Schweizer-Sklar": "#1f5fa8", "Hamacher": "#d1495b", "Frank": "#111111",
        "Yager": "#8a6d00", "Dombi": "#7b3fa0", "Sugeno-Weber": "#2a9d8f",
        "Aczel-Alsina": "#e07a1f", "Mayor-Torrens": "#7f7f7f", "osnova": "#111111"}
CIR = {"Schweizer-Sklar": "Швајцер-Склар", "Hamacher": "Хамахер", "Frank": "Франк", "Yager": "Јагер",
       "Dombi": "Домби", "Sugeno-Weber": "Сугено-Вебер", "Aczel-Alsina": "Ацел-Алсина",
       "Mayor-Torrens": "Мајор-Торенс", "osnova": "основа (1−t)M + tW"}
RED = ["osnova", "Frank", "Schweizer-Sklar", "Aczel-Alsina", "Hamacher", "Sugeno-Weber", "Yager", "Mayor-Torrens", "Dombi"]

def stil(op):
    return dict(color=BOJE[op], lw=1.8 if op in ("Frank", "osnova") else 1.3,
                ls="--" if op == "osnova" else "-", label=CIR[op])

def panel(ax, d, col, n, ylab=None):
    for op in RED:
        g = d[(d.operator == op) & (d.n == n)].dropna(subset=[col]).sort_values("alpha")
        if len(g): ax.plot(g.alpha, g[col], **stil(op))
    ax.axvline(1.25, color="#999999", lw=0.8, ls=":")
    ax.set_title(f"n = {n}", fontsize=9.5)
    ax.set_xlim(1, 1.5); ax.set_xlabel("конјунктивност α")
    ax.xaxis.set_major_formatter(zarez); ax.yaxis.set_major_formatter(zarez)
    if ylab: ax.set_ylabel(ylab)
    if col != "min_atom": ax.axhline(0.05, color="#bbbbbb", lw=0.8, ls="--")

def legenda(fig, ax):
    h, l = [], []
    for a in np.ravel(ax):
        for hh, ll in zip(*a.get_legend_handles_labels()):
            if ll not in l: h.append(hh); l.append(ll)
    fig.legend(h, l, loc="lower center", ncol=5, frameon=False, fontsize=8)

if __name__ == "__main__":
    d1 = pd.read_csv(os.path.join(H, "rez_eksperiment1.csv"))
    d1["min_atom"] = d1.min_atom.clip(upper=0)
    fig, ax = plt.subplots(1, 4, figsize=(10.5, 3.5), sharey=True)
    for k, n in enumerate((2, 3, 4, 6)):
        panel(ax[k], d1, "min_atom", n, "најмањи атом" if k == 0 else None)
    legenda(fig, ax); fig.tight_layout(rect=(0, 0.12, 1, 1))
    fig.savefig(os.path.join(H, "slika_e1_min_atom.png"), dpi=200); plt.close(fig)

    p2 = os.path.join(H, "rez_eksperiment2.csv")
    if os.path.exists(p2):
        d2 = pd.read_csv(p2)
        fig, ax = plt.subplots(2, 3, figsize=(10.5, 6.2))
        for k, n in enumerate((3, 4, 6)):
            panel(ax[0, k], d2, "N_sr", n, "просечна негативна маса N" if k == 0 else None)
            panel(ax[1, k], d2, "B_marg_sr", n, "просечна грешка V(Aᵢ), варијанта Б" if k == 0 else None)
        legenda(fig, ax); fig.tight_layout(rect=(0, 0.07, 1, 1))
        fig.savefig(os.path.join(H, "slika_e2.png"), dpi=200); plt.close(fig)
    print("ok")
