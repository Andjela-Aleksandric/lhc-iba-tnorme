from pathlib import Path
import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": "#e3e3e3",
                     "grid.linewidth": 0.6})
OVDE = Path(__file__).resolve().parent
d = pd.read_csv(OVDE / "rezultati_poredjenja.csv")
cnt = d.groupby(["interval", "familija"]).t.transform("count")
d = d[cnt > 1]

BOJE = {"Schweizer-Sklar": "#1f5fa8", "Hamacher": "#d1495b", "Frank": "#111111",
        "Yager": "#8a6d00", "Dombi": "#7b3fa0", "Sugeno-Weber": "#2a9d8f",
        "Aczel-Alsina": "#e07a1f", "Mayor-Torrens": "#7f7f7f"}
CIR = {"Schweizer-Sklar": "Швајцер–Склар", "Hamacher": "Хамахер", "Frank": "Франк", "Yager": "Јагер",
       "Dombi": "Домби", "Sugeno-Weber": "Сугено–Вебер", "Aczel-Alsina": "Ацел–Алсина",
       "Mayor-Torrens": "Мајор–Торенс"}
PAN = [("M-P", "λ", "M → Π  (основа: LHC)", 1.0, 1.25),
       ("P-W", "μ", "Π → W  (основа: (1−μ)Π + μW)", 1.25, 1.5),
       ("W-D", "ν", "W → D  (основа: (1−ν)W + νD)", 1.5, 2.0)]

def fig(col, ylab, fname, ylim=None):
    fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.6), sharey=False)
    for k, (iv, sym, title, a0, a1) in enumerate(PAN):
        s = d[d.interval == iv]
        for fam, g in s.groupby("familija"):
            ax[k].plot(g.t, g[col], color=BOJE[fam], lw=1.8 if fam == "Frank" else 1.3,
                       label=CIR[fam])
        ax[k].set_title(title, fontsize=9.5)
        ax[k].set_xlabel(f"параметар основе {sym}")
        sec = ax[k].secondary_xaxis("top", functions=(lambda t, a0=a0, a1=a1: a0 + t * (a1 - a0),
                                                       lambda a, a0=a0, a1=a1: (a - a0) / (a1 - a0)))
        sec.set_xlabel("конјунктивност α", fontsize=8)
        ax[k].set_xlim(0, 1)
        if ylim and ylim[k] is not None: ax[k].set_ylim(*ylim[k])
    ax[0].set_ylabel(ylab)
    h, l = [], []
    for a in ax:
        for hh, ll in zip(*a.get_legend_handles_labels()):
            if ll not in l: h.append(hh); l.append(ll)
    fig.legend(h, l, loc="lower center", ncol=8, frameon=False, fontsize=8)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    fig.savefig(OVDE / fname, dpi=200); plt.close(fig)

if __name__ == "__main__":
    fig("rel_proc", "процентуално одступање од основе (%)", "slika_rel.png", ylim=[(0, 22), (0, 46), (0, 200)])
    fig("norm_proc", "одступање у % ширине интервала", "slika_norm.png")
    fig("udeo_ispod_W", "удео парова са T(a,b) < W(a,b)", "slika_t5.png")
    print("ok")
