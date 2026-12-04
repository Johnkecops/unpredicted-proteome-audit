#!/usr/bin/env python3
"""
Module: 03_generate_figures.py
Purpose: Render all six publication-grade static PNG figures (220 DPI) from data/processed/*.json into figures/.
Author: Dr. Arli Aditya Parikesit
Date: 2026
Parameters:
    - DPI: 220
    - Input directory: data/processed/
    - Output directory: figures/
References:
    - Fallon et al. (2024) Science 385:671-678 (DOI: 10.1126/science.ado3290)
    - Kizina et al. (2022) Appl. Environ. Microbiol. 88:e02407-21 (DOI: 10.1128/aem.02407-21)
    - Stellwagen & Renberg (2019) G3 9:1909-1919 (DOI: 10.1534/g3.119.400065)
    - Baclaocos et al. (2019) J. Mol. Biol. 431:4381-4407 (DOI: 10.1016/j.jmb.2019.08.007)
"""

import json
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = ROOT / "data" / "processed"
FIG_DIR = ROOT / "figures"


def main():
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 220,
        "savefig.bbox": "tight",
    })

    # Fig 0: Comparative Scale vs Predictor Ceilings
    fig, ax = plt.subplots(figsize=(10, 4.4))
    labels = [
        "5. P. falciparum PFE0570w\n(Q8I3Z1 | 26 poly-N, 19.8% Asn)",
        "4. SelenoP (A0A6I9ZNU3 / E. complanata)\n(15-132 Sec U | Alphabet excluded)",
        "3. A. trifasciata AgSp1 Glue\n(A0A514KHK2 | 93 rpts, 2,401 T+S)",
        "2. Ca. V. archaeovorus 33-TM\n(A0A410P257 | 33 TM, dark matter)",
        "1. P. parvum PKZILLA-1\n(A0AB34IYJ6 | 142 doms, 45 Ppant)",
    ]
    lengths = [10061, 582, 14089, 39677, 45212]
    colors = ["#8b5cf6", "#ec4899", "#10b981", "#f59e0b", "#3b82f6"]
    y = np.arange(len(labels))
    bars = ax.barh(y, lengths, color=colors, height=0.58, alpha=0.9)
    for bar, val in zip(bars, lengths):
        lbl = f"{val:,} aa" if val > 600 else "391-582 aa (15-132 U)"
        ax.text(val + 650, bar.get_y() + bar.get_height() / 2, lbl, va="center", fontsize=9, fontweight="bold")
    for lim, txt, col, yoff in [
        (2048, "ESMFold (~2k)", "#64748b", 4.35),
        (2700, "AFDB (2.7k)", "#475569", 3.95),
        (5120, "AlphaFold 3 (5.1k tokens)", "#ef4444", 4.35),
        (34350, "Human Titin (34.4k)", "#0f172a", 4.35),
    ]:
        ax.axvline(lim, color=col, linestyle="--", linewidth=1.2, alpha=0.8)
        ax.text(lim + 350, yoff, txt, color=col, fontsize=8.5, va="top", fontweight="bold")
    ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=9)
    ax.set_xlabel("Polypeptide Length (amino acids)")
    ax.set_xlim(0, 52500); ax.set_ylim(-0.6, 4.65)
    ax.set_title("Top 5 Unresolved & Unpredicted Proteins vs. Structure-Prediction Sequence Ceilings", fontsize=11.5, fontweight="bold", pad=10)
    plt.savefig(FIG_DIR / "fig0_scale_and_ceilings.png"); plt.close()

    # Fig 1: PKZILLA-1
    pk = json.loads((PROC_DIR / "pkzilla1_clean.json").read_text())
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 4.6), gridspec_kw={"height_ratios": [1.6, 1]})
    dcols = {"KS": "#3b82f6", "ACP": "#f59e0b", "KR": "#10b981", "DH": "#ef4444", "ER": "#8b5cf6", "FMO": "#a855f7", "cMT": "#7c3aed", "SpnB": "#14b8a6", "CAL": "#ec4899", "CAL_C": "#f472b6"}
    ax1.axhline(0, color="#64748b", linewidth=2, zorder=1)
    for d in pk["domains"]:
        h = 0.55 if d["t"] == "ACP" else 0.72
        ax1.add_patch(mpatches.Rectangle((d["s"], -h / 2), max(120, d["e"] - d["s"]), h, facecolor=dcols.get(d["t"], "#64748b"), edgecolor="none", alpha=0.92, zorder=2))
    for st in pk["sites"]:
        if st["k"] == "PP":
            ax1.plot([st["p"], st["p"]], [0.28, 0.72], color="#f59e0b", lw=0.7, alpha=0.8)
        else:
            ax1.plot([st["p"], st["p"]], [-0.28, -0.72], color="#ef4444", lw=0.7, alpha=0.8)
    for lim, txt in [(2700, "AFDB 2.7k"), (5120, "AF3 5.1k"), (34350, "Titin 34.4k")]:
        ax1.axvline(lim, color="#475569", ls="--", lw=1, alpha=0.7)
        ax1.text(lim + 350, 0.88, txt, fontsize=8, color="#334155")
    ax1.set_xlim(0, 45500); ax1.set_ylim(-1.05, 1.05); ax1.set_yticks([])
    ax1.set_xlabel("Residue Position (1 to 45,212 aa; 4.76 MDa)")
    ax1.set_title("PKZILLA-1 (A0AB34IYJ6): 142 InterPro/UniProt Domains, 45 Ppant-Ser (top) & 41 Active Sites (bottom)", fontsize=11, fontweight="bold")
    cnts = Counter(d["t"] for d in pk["domains"])
    cats = ["ACP", "KS", "KR", "DH", "ER", "FMO", "SpnB", "CAL", "CAL_C", "cMT"]
    vals = [cnts[c] for c in cats]
    ax2.bar(cats, vals, color=[dcols[c] for c in cats], alpha=0.9)
    for i, v in enumerate(vals):
        ax2.text(i, v + 1.0, str(v), ha="center", fontsize=8.5, fontweight="bold")
    ax2.set_ylabel("Domain Count"); ax2.set_ylim(0, 53)
    plt.tight_layout(); plt.savefig(FIG_DIR / "fig1_pkzilla1_architecture.png"); plt.close()

    # Fig 2: Velamenicoccus archaeovorus 33-TM
    vel = json.loads((PROC_DIR / "a0a410p257_clean.json").read_text())
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 4.6), sharex=True, gridspec_kw={"height_ratios": [1.2, 1.2]})
    xs = np.linspace(0, vel["len"], len(vel["kd"]))
    ax1.plot(xs, vel["kd"], color="#334155", lw=1.1, label="Kyte-Doolittle max 19-aa hydropathy")
    ax1.axhline(1.6, color="#f59e0b", ls="--", lw=1.1, label="TM threshold (KD = 1.6)")
    ax1.fill_between(xs, 1.6, vel["kd"], where=np.array(vel["kd"]) >= 1.6, color="#f59e0b", alpha=0.35)
    ax1.set_ylabel("KD Hydropathy"); ax1.legend(loc="upper right", fontsize=8, frameon=False)
    ax1.set_title("Ca. Velamenicoccus archaeovorus Giant 33-TM Protein (A0A410P257; 39,677 aa, 4.38 MDa)", fontsize=11, fontweight="bold")
    ax2.axhspan(-0.35, 0.35, color="#f59e0b", alpha=0.10); ax2.axhline(0, color="#64748b", lw=1.8)
    for tm in vel["tms"]:
        ax2.add_patch(mpatches.Rectangle((tm["s"], -0.45), max(120, tm["e"] - tm["s"]), 0.90, facecolor="#f59e0b", alpha=0.92))
    ccols = {"CARB_LYT": "#10b981", "TRANSLOC": "#3b82f6", "SIGNAL": "#8b5cf6", "OTHER": "#ec4899"}
    for d in vel["domains"]:
        ax2.add_patch(mpatches.Rectangle((d["s"], -0.28), max(220, d["e"] - d["s"]), 0.56, facecolor=ccols.get(d["c"], "#64748b"), alpha=0.95, zorder=3))
    for c in vel["coils"]:
        ax2.add_patch(mpatches.Rectangle((c["s"], 0.45), max(150, c["e"] - c["s"]), 0.22, facecolor="#06b6d4", alpha=0.9))
    ax2.text(10400, -0.78, "TM1-16 + SecA", ha="center", fontsize=8.5, fontweight="bold", color="#b45309")
    ax2.text(17800, -0.78, "TM17-33 + DnaJ", ha="center", fontsize=8.5, fontweight="bold", color="#b45309")
    ax2.text(31000, -0.78, "Glycogen + Signaling + M48 Cassette", ha="center", fontsize=8.5, fontweight="bold", color="#6d28d9")
    ax2.set_ylim(-0.98, 0.85); ax2.set_yticks([]); ax2.set_xlabel("Residue Position (1 to 39,677 aa)")
    plt.tight_layout(); plt.savefig(FIG_DIR / "fig2_velamenicoccus_33tm.png"); plt.close()

    # Fig 3: AgSp1
    ag = json.loads((PROC_DIR / "a0a514khk2_clean.json").read_text())
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 4.5), sharex=True, gridspec_kw={"height_ratios": [1.3, 1]})
    xs = np.linspace(0, ag["len"], len(ag["ts_bins"]))
    ax1.plot(xs, ag["pg_bins"], color="#10b981", lw=1.2, label="Pro + Gly % (41.6% overall)")
    ax1.plot(xs, ag["ts_bins"], color="#ec4899", lw=1.3, label="Thr + Ser % O-glycan acceptors (17.0% overall; 2,401 sites)")
    ax1.set_ylabel("Residue Fraction (%)"); ax1.set_ylim(0, 62); ax1.legend(loc="upper right", fontsize=8, frameon=False)
    ax1.set_title("Aggregate Spidroin 1 Wet Glue (A0A514KHK2; 14,089 aa, 1.38 MDa core; 98.6% Unstructured)", fontsize=11, fontweight="bold")
    ax2.axhline(0, color="#64748b", lw=1.8)
    for dr in ag["disorders"]:
        ax2.add_patch(mpatches.Rectangle((dr["s"], -0.52), dr["e"] - dr["s"], 1.04, facecolor="#f59e0b", alpha=0.18))
    for rp in ag["repeats"]:
        col = "#10b981" if rp["i"] <= 46 else "#8b5cf6"
        ax2.add_patch(mpatches.Rectangle((rp["s"], -0.28), max(40, rp["e"] - rp["s"] - 15), 0.56, facecolor=col, alpha=0.88))
    for d in ag["domains"]:
        ax2.add_patch(mpatches.Rectangle((d["s"], -0.45), max(140, d["e"] - d["s"]), 0.90, facecolor="#3b82f6", zorder=4))
    ax2.text(5100, -0.78, "Repeat Array 1 (46 x 129-aa)", ha="center", fontsize=8.5, fontweight="bold", color="#047857")
    ax2.text(10600, -0.78, "Repeat Array 2 (47 x 113-aa inside 4,995-aa IDR)", ha="center", fontsize=8.5, fontweight="bold", color="#6d28d9")
    ax2.text(150, 0.58, "NTD", ha="left", fontsize=8.5, fontweight="bold", color="#1d4ed8")
    ax2.text(13950, 0.58, "CTD", ha="right", fontsize=8.5, fontweight="bold", color="#1d4ed8")
    ax2.set_ylim(-0.98, 0.85); ax2.set_yticks([]); ax2.set_xlabel("Residue Position (1 to 14,089 aa)")
    plt.tight_layout(); plt.savefig(FIG_DIR / "fig3_agsp1_bottlebrush.png"); plt.close()

    # Fig 4: Selenoprotein P
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.0), gridspec_kw={"width_ratios": [1.35, 1]})
    u_pos = [59, 268, 287, 310, 312, 314, 328, 340, 353, 355, 362, 377, 379, 386, 388]
    c_pos = [12, 28, 62, 140, 168, 172, 175, 186, 291, 297, 311, 330, 338]
    ax1.axhline(0, color="#64748b", lw=2)
    ax1.add_patch(mpatches.Rectangle((23, -0.25), 231, 0.5, facecolor="#3b82f6", alpha=0.85))
    ax1.add_patch(mpatches.Rectangle((259, -0.25), 131, 0.5, facecolor="#8b5cf6", alpha=0.85))
    ax1.text(138, 0, "NTD Redox (23-254)", ha="center", va="center", color="white", fontsize=8.5, fontweight="bold")
    ax1.text(324, 0, "14-Sec CTD", ha="center", va="center", color="white", fontsize=8.5, fontweight="bold")
    for p in u_pos:
        ax1.plot([p, p], [0.25, 0.72], color="#ec4899", lw=1.3); ax1.scatter([p], [0.72], color="#ec4899", s=24, zorder=4)
    for p in c_pos:
        ax1.plot([p, p], [-0.25, -0.62], color="#06b6d4", lw=1.1); ax1.scatter([p], [-0.62], color="#06b6d4", s=18, zorder=4)
    ax1.text(59, 0.85, "U59xxC62", ha="center", fontsize=8, fontweight="bold", color="#be185d")
    ax1.text(325, 0.85, "14 C-term Sec (UCUHU, UQU, UKU)", ha="center", fontsize=8, fontweight="bold", color="#be185d")
    ax1.set_xlim(0, 400); ax1.set_ylim(-0.95, 1.05); ax1.set_yticks([])
    ax1.set_xlabel("Residue Position (A0A6I9ZNU3, 391 aa)")
    ax1.set_title("A. A. jubatus 15-Sec SELENOP (U above, C below)", fontsize=10, fontweight="bold")
    phs = np.linspace(3.5, 10.0, 200)
    ax2.plot(phs, 100.0 / (1.0 + 10.0 ** (5.2 - phs)), color="#ec4899", lw=2, label="Sec (pKa 5.2): 99.4% R-Se- at pH 7.4")
    ax2.plot(phs, 100.0 / (1.0 + 10.0 ** (8.3 - phs)), color="#06b6d4", lw=2, label="Cys (pKa 8.3): 11.2% R-S- at pH 7.4")
    ax2.axvline(7.4, color="#334155", ls="--", lw=1.1)
    ax2.set_xlabel("pH"); ax2.set_ylabel("Ionized Fraction (%)")
    ax2.set_title("B. Sec vs. Cys Ionization (Why U->C Fails)", fontsize=10, fontweight="bold")
    ax2.legend(loc="lower right", fontsize=8, frameon=False)
    plt.tight_layout(); plt.savefig(FIG_DIR / "fig4_selenop_hypersec.png"); plt.close()

    # Fig 5: P. falciparum PFE0570w
    pf = json.loads((PROC_DIR / "q8i3z1_clean.json").read_text())
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 4.5), sharex=True, gridspec_kw={"height_ratios": [1.3, 1]})
    xs = np.linspace(0, pf["len"], len(pf["n_bins"]))
    ax1.plot(xs, pf["n_bins"], color="#ef4444", lw=1.3, label="Asparagine % (19.8% overall; peak 72% at N36)")
    ax1.plot(xs, pf["chg_bins"], color="#06b6d4", lw=1.1, label="Charged K+D+E % (peak 86%)")
    ax1.set_ylabel("Residue Fraction (%)"); ax1.set_ylim(0, 92); ax1.legend(loc="upper left", fontsize=8, frameon=False)
    ax1.set_title("P. falciparum PFE0570w (Q8I3Z1; 10,061 aa, 1.19 MDa, 26 Poly-Asn Prion Tracts)", fontsize=11, fontweight="bold")
    ax2.axhline(0, color="#64748b", lw=1.8)
    for dr in pf["disorders"]:
        ax2.add_patch(mpatches.Rectangle((dr["s"], -0.5), dr["e"] - dr["s"], 1.0, facecolor="#f59e0b", alpha=0.16))
    for cc in pf["coils"]:
        ax2.add_patch(mpatches.Rectangle((cc["s"], -0.62), max(50, cc["e"] - cc["s"]), 0.22, facecolor="#06b6d4", alpha=0.9))
    for d in pf["domains"]:
        ax2.add_patch(mpatches.Rectangle((d["s"], -0.28), max(80, d["e"] - d["s"]), 0.56, facecolor=d["c"], alpha=0.95, zorder=3))
        ax2.text((d["s"] + d["e"]) / 2, -0.82, d["lbl"], ha="center", fontsize=8, fontweight="bold", color=d["c"])
    for pn in pf["polyN"]:
        cx = (pn["s"] + pn["e"]) / 2
        h = 0.28 + min(0.55, (pn["l"] / 36.0) * 0.55)
        ax2.plot([cx, cx], [0.05, h], color="#ef4444", lw=1.2)
        ax2.scatter([cx], [h], color="#ef4444", s=12 + pn["l"] * 0.8, zorder=4)
        if pn["l"] >= 16:
            ax2.text(cx, h + 0.08, f"N{pn['l']}", ha="center", fontsize=8, fontweight="bold", color="#b91c1c")
    ax2.set_ylim(-1.02, 1.08); ax2.set_yticks([]); ax2.set_xlabel("Residue Position (1 to 10,061 aa)")
    plt.tight_layout(); plt.savefig(FIG_DIR / "fig5_pfe0570w_polyN.png"); plt.close()
    print("[DONE] Generated 6 static PNG figures in figures/.")


if __name__ == "__main__":
    main()
