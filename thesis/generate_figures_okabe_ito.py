#!/usr/bin/env python3
"""
Generate publication-grade 300 DPI thesis figures (Figures 4.1 - 4.4) strictly
conforming to the Okabe-Ito (2008) colorblind-safe palette and Times New Roman typography.

Official Okabe-Ito Palette:
  Blue          : #0072B2
  Vermilion     : #D55E00
  Bluish Green  : #009E73
  Orange        : #E69F00
  Sky Blue      : #56B4E9
  Reddish Purple: #CC79A7
  Black         : #000000
  Neutral Grey  : #888888 (for inactive/excluded points)
"""

from __future__ import annotations

import re
import sys
from itertools import combinations
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio.Align import substitution_matrices
from Bio.SeqUtils.ProtParam import ProteinAnalysis

# Strict Okabe-Ito palette
OI_BLUE = "#0072B2"
OI_VERMILION = "#D55E00"
OI_GREEN = "#009E73"
OI_ORANGE = "#E69F00"
OI_SKY = "#56B4E9"
OI_PURPLE = "#CC79A7"
OI_PURPLE_TEXT = "#8F3B6D"  # Higher-luminance-contrast shade of OI_PURPLE for small text legibility
OI_BLACK = "#000000"
OI_GREY = "#888888"
OI_LIGHT_GREY = "#CFCFCF"

# Global publication styling (Times New Roman + crisp vector PDF/300 DPI PNG)
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "axes.edgecolor": "#222222",
    "axes.linewidth": 0.9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.color": "#222222",
    "ytick.color": "#222222",
    "text.color": "#111111",
    "legend.frameon": True,
    "legend.edgecolor": "#CCCCCC",
    "legend.facecolor": "#FFFFFF",
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
})

ROOT = Path(__file__).resolve().parent
WORK = ROOT.parent
OAS = WORK.parent / "oas-paper"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def save_fig(fig: plt.Figure, stem: str) -> None:
    png_p = FIG_DIR / f"{stem}.png"
    pdf_p = FIG_DIR / f"{stem}.pdf"
    fig.savefig(png_p, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf_p, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {png_p.name} and {pdf_p.name}")


# ---------------------------------------------------------------------------
# Figure 4.1: PfRH5 Evolutionary Conservation & Crystal Interface Mapping
# ---------------------------------------------------------------------------

def build_fig4_1() -> None:
    aln_path = OAS / "data/aligned_data/clustalo-I20260505-003037-0370-87111402-p2m.aln-clustal_num"
    BLOSUM62 = substitution_matrices.load("BLOSUM62")

    # Parse Clustal alignment block-by-block
    seqs: dict[str, list[str]] = {}
    for line in aln_path.read_text(encoding="utf-8").splitlines():
        if re.match(r"^(sp|tr)\|", line):
            parts = line.split()
            seqs.setdefault(parts[0], []).append(parts[1] if len(parts) > 1 else "")
    aligned = {k: "".join(v) for k, v in seqs.items()}

    ref_id = "sp|Q8IFM5|RH5_PLAF7"
    ref_seq = aligned[ref_id]
    pfrh5_ids = []
    for sid, seq in aligned.items():
        same = sum(1 for a, b in zip(ref_seq, seq) if a != "-" and b != "-" and a == b)
        tot = sum(1 for a, b in zip(ref_seq, seq) if a != "-" and b != "-")
        if tot and (same / tot * 100.0) > 50.0 and ("PLAFA" in sid or "PLAF7" in sid):
            pfrh5_ids.append(sid)

    # Per-Q8IFM5-residue mean pairwise BLOSUM62
    res_nums, res_scores = [], []
    pos = 0
    for col, ch in enumerate(ref_seq):
        if ch == "-":
            continue
        pos += 1
        col_res = [aligned[sid][col] for sid in pfrh5_ids if aligned[sid][col] != "-"]
        if len(col_res) == 1:
            sc = float(BLOSUM62[col_res[0]][col_res[0]])
        else:
            pair_sc = [BLOSUM62[a][b] for a, b in combinations(col_res, 2) if a in BLOSUM62.alphabet and b in BLOSUM62.alphabet]
            sc = float(np.mean(pair_sc)) if pair_sc else np.nan
        res_nums.append(pos)
        res_scores.append(sc)

    df_c = pd.DataFrame({"res": res_nums, "score": res_scores})
    df_c["roll7"] = df_c["score"].rolling(7, center=True, min_periods=3).mean()
    # Restrict to 4WAT resolved span 146-513
    df_span = df_c[(df_c["res"] >= 146) & (df_c["res"] <= 513)].copy()

    contacts_9ad4 = [193, 202, 205, 206, 209, 212, 213, 216,
                     327, 328, 331, 335, 337, 338, 339, 340, 341, 342, 344]
    contacts_bsg = [194, 197, 200, 201, 203, 204, 207,
                    347, 349, 350, 352, 354, 357, 358, 362,
                    447, 448, 449]

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8.2, 6.7), gridspec_kw={"height_ratios": [1.30, 1.0], "hspace": 0.92})

    # Panel A: Conservation profile + crystal contacts
    ax1.axvspan(178, 220, color=OI_SKY, alpha=0.22, label="Region 5 (178–220)")
    ax1.axvspan(320, 347, color=OI_GREEN, alpha=0.26, label="Region 6 Bullseye (320–347, 100% ID)")
    ax1.axvspan(348, 402, color=OI_ORANGE, alpha=0.18, label="Region 7 (348–402, 100% ID)")
    ax1.axvspan(429, 451, color=OI_PURPLE, alpha=0.22, label="Region 8 (429–451)")
    ax1.axvspan(248, 299, facecolor="#E6E6E6", alpha=0.55, hatch="///", edgecolor="#AAAAAA", linewidth=0.4,
                label="Disordered Loop (4WAT gap 248–299)")

    ax1.plot(df_span["res"], df_span["roll7"], color=OI_BLACK, linewidth=1.6, label="7-aa Rolling Mean BLOSUM62", zorder=3)
    ax1.scatter(contacts_9ad4, [9.25] * len(contacts_9ad4), marker="v", s=34, color=OI_BLUE,
                edgecolor="white", linewidth=0.35, label="9AD4 mAb Contacts (4U0R, n = 19)", zorder=5)
    ax1.scatter(contacts_bsg, [8.15] * len(contacts_bsg), marker="^", s=34, color=OI_VERMILION,
                edgecolor="white", linewidth=0.35, label="Basigin Contacts (4U0Q, n = 18)", zorder=5)

    ax1.set_xlim(140, 520)
    ax1.set_ylim(0, 10.6)
    ax1.set_xlabel("PfRH5 Residue Position (UniProt Q8IFM5 / PDB 4WAT Resolved Span 146–513)", fontsize=9.5)
    ax1.set_ylabel("Mean Pairwise BLOSUM62", fontsize=9.5)
    ax1.set_title("A. PfRH5 Evolutionary Conservation Profile (11 P. falciparum Sequences) and ≤4.5 Å Crystal Contacts",
                  fontsize=10.5, fontweight="bold", pad=8)
    ax1.grid(axis="y", linestyle=":", alpha=0.45, color="#AAAAAA")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=3, fontsize=7.6, frameon=True, columnspacing=1.0)

    # Panel B: Regional Contact Overlap Grouped Bar Chart
    cats = ["Region 5\n(178–220)", "Region 6\n(320–347)", "Region 7\n(348–402)", "Region 8\n(429–451)"]
    c_9ad4 = [8, 11, 0, 0]
    c_bsg = [7, 1, 7, 3]
    x = np.arange(len(cats))
    w = 0.34

    b1 = ax2.bar(x - w / 2, c_9ad4, width=w, color=OI_BLUE, edgecolor="#111111", linewidth=0.7,
                 label="9AD4 Neutralizing mAb (PDB 4U0R, n = 19)")
    b2 = ax2.bar(x + w / 2, c_bsg, width=w, color=OI_VERMILION, edgecolor="#111111", linewidth=0.7,
                 label="Human Basigin / CD147 (PDB 4U0Q, n = 18)")

    for bars in (b1, b2):
        for bar in bars:
            h = int(bar.get_height())
            ax2.text(bar.get_x() + bar.get_width() / 2, h + 0.32, str(h), ha="center", va="bottom",
                     fontsize=8.8, fontweight="bold")

    ax2.set_xticks(x)
    ax2.set_xticklabels(cats, fontsize=9)
    ax2.set_ylim(0, 13.8)
    ax2.set_ylabel("Contact Residues (≤4.5 Å)", fontsize=9.5)
    ax2.set_title("B. Regional Overlap of Neutralizing Antibody (9AD4) and Host Receptor (Basigin) Footprints",
                  fontsize=10.5, fontweight="bold", pad=8)
    ax2.grid(axis="y", linestyle=":", alpha=0.45, color="#AAAAAA")
    ax2.legend(loc="upper right", fontsize=8.2, frameon=True)

    save_fig(fig, "fig4_1_pfrh5_conservation_contacts")


# ---------------------------------------------------------------------------
# Figure 4.2: Stage 1-3 Candidate Attrition Funnel & Baseline Docking
# ---------------------------------------------------------------------------

def build_fig4_2() -> None:
    df50 = pd.read_csv(OAS / "notebook/iglm_pf_rh5_candidates.csv")
    df12 = pd.read_csv(OAS / "notebook/top10_leads.csv")
    df_dock = pd.read_csv(OAS / "data/generated/haddock3_gpu_crossvalidation_scores.csv")

    df50["Charge_pH74"] = df50["CDRH3_Sequence"].apply(lambda s: ProteinAnalysis(str(s)).charge_at_pH(7.4))
    short_ids = set(df12["Candidate_ID"])
    parent_ids = {"PfRH5_Lead_Ab_023", "PfRH5_Lead_Ab_040", "PfRH5_Lead_Ab_004"}

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.4), gridspec_kw={"wspace": 0.28})

    # Panel A: Stage 1 -> Stage 2
    ax1.axhspan(-2.0, 2.0, color=OI_GREEN, alpha=0.12, label="Therapeutic Charge Window [-2, +2]")
    ax1.axvline(3.0, color=OI_ORANGE, linestyle="--", linewidth=1.2, label="Perplexity Cutoff (< 3.0)")

    excl = df50[~df50["Candidate_ID"].isin(short_ids)]
    s2_other = df50[df50["Candidate_ID"].isin(short_ids - parent_ids)]
    s2_par = df50[df50["Candidate_ID"].isin(parent_ids)]

    ax1.scatter(excl["Perplexity"], excl["Charge_pH74"], c=OI_GREY, alpha=0.65, s=36, marker="o",
                edgecolor="white", linewidth=0.3, label="Stage-1 Excluded (n = 38)")
    ax1.scatter(s2_other["Perplexity"], s2_other["Charge_pH74"], c=OI_BLUE, s=46, marker="s",
                edgecolor="#111111", linewidth=0.5, label="Stage-2 Shortlisted (n = 9)")
    ax1.scatter(s2_par["Perplexity"], s2_par["Charge_pH74"], c=OI_VERMILION, s=78, marker="D",
                edgecolor="#111111", linewidth=0.8, zorder=5, label="Stage-3 Parent Leads (n = 3)")

    ann_a = {
        "PfRH5_Lead_Ab_023": ("Ab_023 (−3.45)", (3.70, -4.15)),
        "PfRH5_Lead_Ab_004": ("Ab_004 (−2.31)", (4.30, -2.10)),
        "PfRH5_Lead_Ab_040": ("Ab_040 (−1.41)", (3.55, -0.85)),
    }
    for _, row in s2_par.iterrows():
        cid = row["Candidate_ID"]
        lbl, (tx, ty) = ann_a[cid]
        ax1.annotate(
            lbl,
            xy=(row["Perplexity"], row["Charge_pH74"]),
            xytext=(tx, ty),
            fontsize=8.0, fontweight="bold", color=OI_VERMILION,
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.85),
            arrowprops=dict(arrowstyle="->", color=OI_VERMILION, lw=0.9, shrinkA=2, shrinkB=5),
        )

    ax1.set_xlim(1.5, 8.2)
    ax1.set_ylim(-4.8, 2.3)
    ax1.set_xlabel("IgLM Sequence Perplexity (Lower = More Human-Like)", fontsize=9.2)
    ax1.set_ylabel("CDR-H3 Net Charge at pH 7.4", fontsize=9.2)
    ax1.set_title("A. Stage 1 to 2 Generative Screen (N = 50 → N = 12)", fontsize=10.2, fontweight="bold", pad=8)
    ax1.grid(True, linestyle=":", alpha=0.45, color="#BBBBBB")
    ax1.legend(loc="upper right", fontsize=7.4, frameon=True)

    # Panel B: Stage 3 Baseline GPU-HADDOCK3 (N = 12, sampling = 1,000)
    ax2.axhline(0.23, color=OI_ORANGE, linestyle="--", linewidth=1.2, label="CAPRI Acceptable (DockQ ≥ 0.23)")
    ax2.axhline(0.80, color=OI_BLUE, linestyle="-.", linewidth=1.2, label="CAPRI High Quality (DockQ ≥ 0.80)")

    d_other = df_dock[~df_dock["Candidate_ID"].isin(parent_ids)]
    d_par = df_dock[df_dock["Candidate_ID"].isin(parent_ids)]

    ax2.scatter(d_other["HADDOCK_Cluster_Score"], d_other["DockQ"], c=OI_SKY, s=46, marker="o",
                edgecolor=OI_BLUE, linewidth=0.7, label="Other Stage-2 Leads (n = 9)")
    ax2.scatter(d_par["HADDOCK_Cluster_Score"], d_par["DockQ"], c=OI_VERMILION, s=82, marker="D",
                edgecolor="#111111", linewidth=0.8, zorder=5, label="Promoted Parents (n = 3)")

    ann_b = {
        "PfRH5_Lead_Ab_023": ("Ab_023\n(DockQ 0.812,\nCharge −3.45 FAIL)", (-108.0, 0.59)),
        "PfRH5_Lead_Ab_004": ("Ab_004\n(DockQ 0.226,\nCharge −2.31 FAIL)", (-94.0, 0.37)),
        "PfRH5_Lead_Ab_040": ("Ab_040\n(DockQ 0.076,\nCharge −1.41 PASS)", (-93.0, 0.14)),
    }
    for _, row in d_par.iterrows():
        cid = row["Candidate_ID"]
        lbl, (tx, ty) = ann_b[cid]
        ax2.annotate(
            lbl,
            xy=(row["HADDOCK_Cluster_Score"], row["DockQ"]),
            xytext=(tx, ty),
            fontsize=7.7, fontweight="bold", color=OI_VERMILION,
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.85),
            arrowprops=dict(arrowstyle="->", color=OI_VERMILION, lw=0.9, shrinkA=2, shrinkB=5),
        )

    ax2.set_xlim(-68, -135)  # Stronger (more negative) HADDOCK scores to the right
    ax2.set_ylim(-0.02, 0.96)
    ax2.set_xlabel("Baseline HADDOCK3 Cluster Score (More Negative = Stronger)", fontsize=9.2)
    ax2.set_ylabel("Best-Model DockQ Score (vs. PDB 6RCV)", fontsize=9.2)
    ax2.set_title("B. Stage-3 GPU-HADDOCK3 Baseline (N = 12, Sampling = 1,000)", fontsize=10.2, fontweight="bold", pad=8)
    ax2.grid(True, linestyle=":", alpha=0.45, color="#BBBBBB")
    ax2.legend(loc="upper left", fontsize=7.4, frameon=True)

    save_fig(fig, "fig4_2_iglm_mcda_funnel")


# ---------------------------------------------------------------------------
# Figure 4.3: Autonomous Closed-Loop Optimization Trajectory & Paired Gain
# ---------------------------------------------------------------------------

def build_fig4_3() -> None:
    df = pd.read_csv(WORK / "experiments/results/autonomous_lead_optimization_summary.csv")
    df["Short_ID"] = df["Variant_ID"].str.replace("PfRH5_Lead_", "", regex=False)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.3, 4.8), gridspec_kw={"wspace": 0.28})

    # Panel A: Dual-Gate Optimization Phase Space
    ax1.fill_between([-2.0, 0.35], 0.23, 0.96, color=OI_GREEN, alpha=0.13,
                     label="Dual-Gate Pass Zone (Charge [−2, +2], DockQ ≥ 0.23)")
    ax1.axvline(-2.0, color=OI_VERMILION, linestyle="--", linewidth=1.1)
    ax1.axhline(0.23, color=OI_VERMILION, linestyle="--", linewidth=1.0, label="CAPRI Acceptable (0.23)")
    ax1.axhline(0.49, color=OI_GREY, linestyle=":", linewidth=1.0, label="CAPRI Medium (0.49) / High (0.80)")
    ax1.axhline(0.80, color=OI_BLUE, linestyle="-.", linewidth=1.0)

    winners = {"Ab_023_v4d", "Ab_040_v2", "Ab_004_v3"}
    failed = df[~df["Short_ID"].isin(winners)]
    ax1.scatter(failed["Mutated_Net_Charge"], failed["Best_DockQ"], marker="x", s=46, color="#555555",
                linewidth=1.3, zorder=3, label="Failed / Runner-Up Rounds (n = 8)")

    # Distinct Okabe-Ito family colors with high text contrast
    families = [
        ("Ab_023", -3.45, 0.812, -0.45, 0.829, OI_BLUE, OI_BLUE,
         "Ab_023 v1\n(Charge Trap)", (-3.40, 0.865),
         "Ab_023 v4d [Winner]\n(DockQ 0.829, High)", (-0.65, 0.87)),
        ("Ab_040", -1.41, 0.076, -1.41, 0.639, OI_VERMILION, OI_VERMILION,
         "Ab_040 v1\n(0.076)", (-2.55, 0.065),
         "Ab_040 v2 [Winner]\n(0.639, 8.4× Gain)", (-1.05, 0.69)),
        ("Ab_004", -2.31, 0.226, -1.31, 0.418, OI_PURPLE, OI_PURPLE_TEXT,
         "Ab_004 v1\n(0.226)", (-2.95, 0.275),
         "Ab_004 v3 [Winner]\n(0.418, 1.85× Gain)", (-0.42, 0.375)),
    ]

    for idx, (fam, x0, y0, x1, y1, col, tcol, lbl0, pos0, lbl1, pos1) in enumerate(families):
        ax1.annotate(
            "", xy=(x1, y1), xytext=(x0, y0),
            arrowprops=dict(arrowstyle="-|>", color=col, lw=1.7, shrinkA=6, shrinkB=7),
            zorder=4,
        )
        ax1.scatter([x0], [y0], s=68, facecolors="white", edgecolors=col, linewidth=1.8, zorder=5,
                    label="Parent (v1, 1 Met Liability)" if idx == 0 else None)
        ax1.scatter([x1], [y1], s=145, marker="*", color=col, edgecolor="#111111", linewidth=0.7, zorder=6,
                    label="Promoted Winner (0 Met, Dual-Gate PASS)" if idx == 0 else None)
        ax1.text(pos0[0], pos0[1], lbl0, fontsize=7.6, fontweight="bold", color=tcol, ha="center", va="bottom")
        ax1.text(pos1[0], pos1[1], lbl1, fontsize=7.6, fontweight="bold", color=tcol, ha="center", va="bottom")

    ax1.set_xlim(-3.95, 0.35)
    ax1.set_ylim(-0.02, 0.97)
    ax1.set_xlabel("CDR-H3 Net Charge at pH 7.4", fontsize=9.2)
    ax1.set_ylabel("Best-Model DockQ Score", fontsize=9.2)
    ax1.set_title("A. Dual-Gate Optimization Phase Space (11 GPU Variants)", fontsize=10.1, fontweight="bold", pad=8)
    ax1.grid(True, linestyle=":", alpha=0.45, color="#BBBBBB")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=2, fontsize=7.3, frameon=True)

    # Panel B: Paired Parent vs. Optimized Lead Docking Quality
    labels = ["Ab_023\n(v1 → v4d)", "Ab_040\n(v1 → v2)", "Ab_004\n(v1 → v3)"]
    p_dockq = [0.812, 0.076, 0.226]
    w_dockq = [0.829, 0.639, 0.418]
    p_irmsd = ["1.03 Å", "12.41 Å", "5.39 Å"]
    w_irmsd = ["0.93 Å", "1.77 Å", "2.40 Å"]

    x = np.arange(len(labels))
    bw = 0.34
    b_par = ax2.bar(x - bw / 2, p_dockq, width=bw, color=OI_LIGHT_GREY, edgecolor="#222222", linewidth=0.8,
                    label="Parent (v1) DockQ")
    b_win = ax2.bar(x + bw / 2, w_dockq, width=bw, color=OI_GREEN, edgecolor="#111111", linewidth=0.8,
                    label="Optimized Winner DockQ")

    ax2.axhline(0.23, color=OI_VERMILION, linestyle="--", linewidth=1.1, label="CAPRI Acceptable (0.23)")
    ax2.axhline(0.80, color=OI_BLUE, linestyle="-.", linewidth=1.1, label="CAPRI High Quality (0.80)")

    for bar, dq, rmsd in zip(b_par, p_dockq, p_irmsd):
        ax2.text(bar.get_x() + bar.get_width() / 2, dq + 0.018, f"{dq:.3f}\n({rmsd})",
                 ha="center", va="bottom", fontsize=7.4, color="#333333")
    for bar, dq, rmsd in zip(b_win, w_dockq, w_irmsd):
        ax2.text(bar.get_x() + bar.get_width() / 2, dq + 0.018, f"{dq:.3f}\n({rmsd})",
                 ha="center", va="bottom", fontsize=7.5, fontweight="bold", color="#111111")

    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, fontsize=8.8)
    ax2.set_ylim(0, 1.03)
    ax2.set_ylabel("Best-Model DockQ (I-RMSD in Parentheses)", fontsize=9.2)
    ax2.set_title("B. Parent vs. Optimized Lead Docking Quality", fontsize=10.1, fontweight="bold", pad=8)
    ax2.grid(axis="y", linestyle=":", alpha=0.45, color="#BBBBBB")
    ax2.legend(loc="upper center", bbox_to_anchor=(0.50, -0.17), ncol=2, fontsize=7.3, frameon=True)

    save_fig(fig, "fig4_3_autonomous_optimization_trajectory")


# ---------------------------------------------------------------------------
# Figure 4.4: HADDOCK3 Energy Decomposition & NVIDIA H100 Runtime Telemetry
# ---------------------------------------------------------------------------

def build_fig4_4() -> None:
    df_base = pd.read_csv(OAS / "data/generated/haddock3_gpu_crossvalidation_scores.csv").set_index("Candidate_ID")
    df_opt = pd.read_csv(WORK / "experiments/results/autonomous_lead_optimization_summary.csv")
    df_opt["Short_ID"] = df_opt["Variant_ID"].str.replace("PfRH5_Lead_", "", regex=False)
    df_opt_idx = df_opt.set_index("Short_ID")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.3, 4.5), gridspec_kw={"wspace": 0.30})

    # Panel A: Energy Decomposition (Parents vs Winners)
    items = [
        ("Ab_023\nv1", df_base.loc["PfRH5_Lead_Ab_023"]),
        ("Ab_023\nv4d*", df_opt_idx.loc["Ab_023_v4d"]),
        ("Ab_040\nv1", df_base.loc["PfRH5_Lead_Ab_040"]),
        ("Ab_040\nv2*", df_opt_idx.loc["Ab_040_v2"]),
        ("Ab_004\nv1", df_base.loc["PfRH5_Lead_Ab_004"]),
        ("Ab_004\nv3*", df_opt_idx.loc["Ab_004_v3"]),
    ]
    lbls = [it[0] for it in items]
    e_vdw = [float(it[1]["E_vdw_kcal_mol"]) for it in items]
    e_elec_w = [0.2 * float(it[1]["E_elec_kcal_mol"]) for it in items]
    e_desolv = [float(it[1]["E_desolv_kcal_mol"]) for it in items]

    x = np.arange(len(lbls))
    bw = 0.26
    ax1.bar(x - bw, e_vdw, width=bw, color=OI_BLUE, edgecolor="#111111", linewidth=0.5, label=r"$E_{\mathrm{vdw}}$ (kcal/mol)")
    ax1.bar(x, e_elec_w, width=bw, color=OI_ORANGE, edgecolor="#111111", linewidth=0.5, label=r"$0.2 \times E_{\mathrm{elec}}$ (HADDOCK-weighted)")
    ax1.bar(x + bw, e_desolv, width=bw, color=OI_GREEN, edgecolor="#111111", linewidth=0.5, label=r"$E_{\mathrm{desolv}}$ (kcal/mol)")
    ax1.axhline(0, color="#222222", linewidth=0.8)

    ax1.set_xticks(x)
    ax1.set_xticklabels(lbls, fontsize=8.4)
    ax1.set_ylim(-84, 3)
    ax1.set_ylabel("Intermolecular Energy Contribution (kcal/mol)", fontsize=9.2)
    ax1.set_title("A. HADDOCK3 Energy Decomposition (* = Winner)", fontsize=10.1, fontweight="bold", pad=8)
    ax1.grid(axis="y", linestyle=":", alpha=0.45, color="#BBBBBB")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.50, -0.17), ncol=2, fontsize=7.6, frameon=True)

    # Panel B: H100 Runtime Horizontal Bar Chart (Sorted Ascending)
    df_rt = df_opt.sort_values("Runtime_s", ascending=True).reset_index(drop=True)
    winners = {"Ab_023_v4d", "Ab_040_v2", "Ab_004_v3"}
    bar_colors = [OI_GREEN if v in winners else OI_SKY for v in df_rt["Short_ID"]]
    edge_colors = ["#111111" if v in winners else OI_BLUE for v in df_rt["Short_ID"]]

    y = np.arange(len(df_rt))
    ax2.barh(y, df_rt["Runtime_s"], color=bar_colors, edgecolor=edge_colors, linewidth=0.75, height=0.72)
    for yi, rt in zip(y, df_rt["Runtime_s"]):
        ax2.text(rt + 4.5, yi, f"{rt:.1f} s", va="center", ha="left", fontsize=7.8)

    ax2.set_yticks(y)
    ax2.set_yticklabels(df_rt["Short_ID"], fontsize=8.3)
    ax2.set_xlim(0, 405)
    ax2.set_xlabel("Wall-Clock Runtime per Variant on NVIDIA H100 (Seconds, N = 250)", fontsize=8.9)
    ax2.set_title("B. GPU-HADDOCK3 Turnaround Across All 11 Variants", fontsize=10.1, fontweight="bold", pad=8)
    ax2.grid(axis="x", linestyle=":", alpha=0.45, color="#BBBBBB")

    from matplotlib.patches import Patch
    handles = [
        Patch(facecolor=OI_GREEN, edgecolor="#111111", linewidth=0.75, label="Promoted Dual-Gate Winners (n = 3)"),
        Patch(facecolor=OI_SKY, edgecolor=OI_BLUE, linewidth=0.75, label="Intermediate / Runner-Up Rounds (n = 8)"),
    ]
    ax2.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=1, fontsize=7.6, frameon=True)

    save_fig(fig, "fig4_4_energetic_decomposition_runtime")


if __name__ == "__main__":
    build_fig4_1()
    build_fig4_2()
    build_fig4_3()
    build_fig4_4()
    print("All 4 Okabe-Ito 300 DPI figures generated cleanly!")
