# -*- coding: utf-8 -*-
"""
Dot plots of the per-replicate modification rates in control and KO samples (thesis Section 2.4.6;
Figure 25, Figure 26 and Figures S12-S14). Each point is one biological replicate.

Input (modification_transcriptome_wide.ipynb):
  $ONT_PROJECT_DIR/final_output/mod/all_modification_pileup_stats.tsv            whole transcriptome
  $ONT_PROJECT_DIR/final_output/mod/all_modification_pileup_stats_wo_3UTR.tsv    without 3'UTRs
  $ONT_PROJECT_DIR/final_output/mod/all_modification_pileup_stats_only_3UTR.tsv  3'UTRs only
Output ($ONT_OUTPUT_DIR/modification_dotplots/):
  modification_dotplot_transcriptome_wide.png   all four modifications (Figure 25)
  modification_dotplot_<modification>.png       whole transcriptome, without and only 3'UTRs
                                                (Figure 26, Figures S12-S14)

Usage:
  python scripts/modification_dotplots.py
"""
import ast

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import os

PROJECT_DIR = os.environ["ONT_PROJECT_DIR"]  # data and results of the ONT analysis (see config.sh)
OUTPUT_DIR = os.environ["ONT_OUTPUT_DIR"]    # figures and tables

PATH_ALL = os.path.join(PROJECT_DIR, "final_output/mod/all_modification_pileup_stats.tsv")
PATH_NO3 = os.path.join(PROJECT_DIR, "final_output/mod/all_modification_pileup_stats_wo_3UTR.tsv")
PATH_ONLY3 = os.path.join(PROJECT_DIR, "final_output/mod/all_modification_pileup_stats_only_3UTR.tsv")

OUT_DIR = os.path.join(OUTPUT_DIR, "modification_dotplots")

GROUPS = ["ctl", "fmr1", "fxr1", "fxr2"]
GROUP_LABELS = {"ctl": "CTL", "fmr1": "FMR1-KO", "fxr1": "FXR1-KO", "fxr2": "FXR2-KO"}
GROUP_COLORS = {"ctl": "#4C78A8", "fmr1": "#F58518", "fxr1": "#54A24B", "fxr2": "#B279A2"}

# map the modification labels of the three tables (modkit codes or names) onto one label and order
MOD_CANON = {"a": "m6A", "m": "5mC", "inosine": "Inosine", "17596": "Inosine",
             "pseudouridine": "Pseudouridine", "17802": "Pseudouridine"}
MOD_ORDER = ["m6A", "Inosine", "5mC", "Pseudouridine"]

SUBSET_ORDER = ["All", "No 3′UTR", "Only 3′UTR"]

JITTER_SD = 0.05
DOT_SIZE = 22
DOT_ALPHA = 0.85


def read_df(path):
    conv = {col: (lambda s: ast.literal_eval(s) if isinstance(s, str) else s) for col in GROUPS}
    df = pd.read_csv(path, converters=conv, sep="\t")
    df["mod_canon"] = df["modification"].astype(str).str.lower().map(MOD_CANON)
    return df.set_index("mod_canon")


def get_array(df, mod, col):
    v = df.loc[mod, col]
    if isinstance(v, str):
        v = ast.literal_eval(v)
    return np.array([float(x) for x in v], dtype=float)


def scatter_group(ax, x, y, color, seed):
    rng = np.random.default_rng(seed)
    jitter = rng.normal(0.0, JITTER_SD, size=y.size)
    ax.scatter(np.full_like(y, x) + jitter, y, s=DOT_SIZE, alpha=DOT_ALPHA,
               color=color, edgecolors="black", linewidths=0.4, zorder=3)


def style_axis(ax):
    ax.grid(True, axis="y", linestyle=":", linewidth=0.6, alpha=0.6)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def plot_transcriptome_wide(df_all, out_path):
    fig, ax = plt.subplots(figsize=(11, 5.5))

    mod_spacing = 3.4
    offsets = np.linspace(-1.0, 1.0, len(GROUPS))
    mod_centers = []

    for mi, mod in enumerate(MOD_ORDER):
        base_x = mi * mod_spacing
        mod_centers.append(base_x)
        for gi, g in enumerate(GROUPS):
            y = get_array(df_all, mod, g)
            x = base_x + offsets[gi]
            scatter_group(ax, x, y, GROUP_COLORS[g], seed=1000 + mi * 13 + gi)

    ax.set_xticks(mod_centers)
    ax.set_xticklabels(MOD_ORDER, fontsize=12)
    ax.set_ylabel("Modification rate\n(modified calls / valid coverage)", fontsize=13)
    style_axis(ax)

    handles = [plt.Line2D([0], [0], marker="o", linestyle="", color=GROUP_COLORS[g],
                           markeredgecolor="black", markeredgewidth=0.4,
                           label=GROUP_LABELS[g], markersize=7) for g in GROUPS]
    ax.legend(handles=handles, title="Group", loc="upper left",
              bbox_to_anchor=(1.01, 1.0), frameon=False, borderaxespad=0.0)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_path}")


def plot_per_modification(df_all, df_no3, df_only3, mod, out_path):
    subset_dfs = {"All": df_all, "No 3′UTR": df_no3, "Only 3′UTR": df_only3}

    fig, ax = plt.subplots(figsize=(9, 5.5))

    subset_spacing = 3.4
    offsets = np.linspace(-1.0, 1.0, len(GROUPS))
    subset_centers = []

    for si, subset in enumerate(SUBSET_ORDER):
        base_x = si * subset_spacing
        subset_centers.append(base_x)
        df = subset_dfs[subset]
        for gi, g in enumerate(GROUPS):
            y = get_array(df, mod, g)
            x = base_x + offsets[gi]
            scatter_group(ax, x, y, GROUP_COLORS[g], seed=2000 + si * 13 + gi)

    ax.set_xticks(subset_centers)
    ax.set_xticklabels(SUBSET_ORDER, fontsize=12)
    ax.set_ylabel("Modification rate\n(modified calls / valid coverage)", fontsize=13)
    style_axis(ax)

    handles = [plt.Line2D([0], [0], marker="o", linestyle="", color=GROUP_COLORS[g],
                           markeredgecolor="black", markeredgewidth=0.4,
                           label=GROUP_LABELS[g], markersize=7) for g in GROUPS]
    ax.legend(handles=handles, title="Group", loc="upper left",
              bbox_to_anchor=(1.01, 1.0), frameon=False, borderaxespad=0.0)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_path}")


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    df_all = read_df(PATH_ALL)
    df_no3 = read_df(PATH_NO3)
    df_only3 = read_df(PATH_ONLY3)

    plot_transcriptome_wide(df_all, f"{OUT_DIR}/modification_dotplot_transcriptome_wide.png")

    for mod in MOD_ORDER:
        plot_per_modification(df_all, df_no3, df_only3, mod,
                               f"{OUT_DIR}/modification_dotplot_{mod}.png")


if __name__ == "__main__":
    main()
