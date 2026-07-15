"""
plot_gene.py — registry-driven figures for any PD gene.
    python3 plot_gene.py GBA1 gba1_missense_processed.csv
"""
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import pd_genes

OUT = "/mnt/user-data/outputs"
PALETTE = ["#8da0cb", "#66c2a5", "#fc8d62", "#e78ac3", "#a6d854", "#ffd92f", "#b3b3b3"]


def needle(gene, df, length, doms):
    fig, ax = plt.subplots(figsize=(12, 4.2))
    x, y = df["position"].values, df["revel"].fillna(0).values
    ax.vlines(x, 0, y, color="#b0b0b0", lw=0.4, alpha=0.5, zorder=2)
    ax.scatter(x, y, s=5, color="#7f7f7f", alpha=0.4, zorder=3)
    kp = df[df["known_pathogenic"] == True]  # noqa
    ax.scatter(kp["position"], kp["revel"], s=80, color="#d62728",
               edgecolor="black", lw=0.6, zorder=5)
    for _, r in kp.iterrows():
        ax.annotate(r["variant"], (r["position"], r["revel"]),
                    textcoords="offset points", xytext=(0, 8), ha="center",
                    fontsize=8, weight="bold", color="#d62728")
    y0, h = -0.14, 0.09
    ax.add_patch(Rectangle((1, y0), length, h, facecolor="#eee", edgecolor="none"))
    for i, (s, e, name) in enumerate(doms):
        ax.add_patch(Rectangle((s, y0), e - s, h, facecolor=PALETTE[i % len(PALETTE)],
                               edgecolor="white", lw=0.5))
        ax.text((s + e) / 2, y0 + h / 2, name, ha="center", va="center",
                fontsize=7, weight="bold")
    ax.axhline(0.75, ls="--", lw=1, color="#c0392b")
    ax.text(length, 0.76, "REVEL 0.75", ha="right", va="bottom", fontsize=7, color="#c0392b")
    ax.set_xlim(0, length); ax.set_ylim(-0.16, 1.05)
    ax.set_xlabel(f"{gene} residue position"); ax.set_ylabel("REVEL")
    ax.set_title(f"{gene} missense variants (n={len(df)}); known-pathogenic labeled")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(f"{OUT}/fig_{gene.lower()}_needle.png", dpi=150); plt.close(fig)


def scatter(gene, df):
    d = df.dropna(subset=["revel", "cadd"])
    fig, ax = plt.subplots(figsize=(7.5, 5.5))
    ax.scatter(d["revel"], d["cadd"], s=8, alpha=0.25, color="#7f7f7f")
    kp = d[d["known_pathogenic"] == True]  # noqa
    ax.scatter(kp["revel"], kp["cadd"], s=90, color="#d62728", edgecolor="black", lw=0.6)
    for _, r in kp.iterrows():
        ax.annotate(r["variant"], (r["revel"], r["cadd"]), textcoords="offset points",
                    xytext=(6, 4), fontsize=8, weight="bold", color="#d62728")
    ax.axvline(0.75, ls="--", lw=1, color="#c0392b")
    r = np.corrcoef(d["revel"], d["cadd"])[0, 1]
    ax.set_xlabel("REVEL"); ax.set_ylabel("CADD")
    ax.set_title(f"{gene}: REVEL vs CADD (n={len(d)}, r={r:.2f})")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(f"{OUT}/fig_{gene.lower()}_scatter.png", dpi=150); plt.close(fig)


if __name__ == "__main__":
    gene, path = sys.argv[1].upper(), sys.argv[2]
    df = pd.read_csv(path)
    cfg = pd_genes.get(gene)
    doms = pd_genes.domains(gene) or [(1, cfg["length"], gene)]
    needle(gene, df, cfg["length"], doms)
    scatter(gene, df)
    rev = df["revel"].dropna()
    print(f"{gene}: {len(df)} missense | REVEL median {rev.median():.2f} | "
          f">0.75 {(rev>0.75).sum()} ({(rev>0.75).mean():.0%})")
    print(f"wrote fig_{gene.lower()}_needle.png, fig_{gene.lower()}_scatter.png")
