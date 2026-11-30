#!/usr/bin/env python3
"""
Per-sample 3'-bias scores by condition (thesis Section 2.4.4; Figure S4).

Input : $ONT_PROJECT_DIR/3biascalculation/3bias.tsv (3bias_metric.py --min_mean 5 and
        rename_3bias_samples.py): one score per sample, the median per-gene log2 ratio of the
        3' to the 5' half of the exons over genes with a mean of at least five reads
Condition is taken from the sample name prefix (ctl, fmr1, fxr1, fxr2).

Statistics (threeprime_bias_stats.txt): one-way ANOVA across the four groups, point-biserial
correlation between condition (control = 0, KO = 1) and score, Welch t-test of each KO versus control.

Output ($ONT_OUTPUT_DIR/3bias_scores/): threeprime_bias_by_condition.{pdf,png},
threeprime_bias_stats.txt

Usage:
  python scripts/make_3bias_score_plot.py
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

PROJECT_DIR = os.environ["ONT_PROJECT_DIR"]  # data and results of the ONT analysis (see config.sh)
OUTPUT_DIR = os.environ["ONT_OUTPUT_DIR"]    # figures and tables

BIAS_FILE = os.path.join(PROJECT_DIR, "3biascalculation/3bias.tsv")
OUTDIR = os.path.join(OUTPUT_DIR, "3bias_scores")

GROUP_ORDER = ["ctl", "fmr1", "fxr1", "fxr2"]
GROUP_LABELS = {"ctl": "Control", "fmr1": "FMR1 KO", "fxr1": "FXR1 KO", "fxr2": "FXR2 KO"}
# Okabe-Ito-derived categorical colours (KO colours as in m6a_dml_position_plot.py)
GROUP_COLORS = {"ctl": "#5c5c58", "fmr1": "#2a78d6", "fxr1": "#eb6834", "fxr2": "#1baf7a"}
INK = "#1a1a19"
INK_MUTED = "#52514e"
SURFACE = "#ffffff"

RNG = np.random.default_rng(0)


def parse_condition(sample_id):
    for prefix in GROUP_ORDER:
        if sample_id.startswith(prefix):
            return prefix
    raise ValueError(f"Unrecognised sample_id prefix: {sample_id}")


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    df = pd.read_csv(BIAS_FILE, sep="\t")
    df["condition"] = df["sample_id"].apply(parse_condition)

    groups = {g: df.loc[df["condition"] == g, "threeprime_bias"].to_numpy() for g in GROUP_ORDER}

    # ---------------- statistics ----------------
    f_stat, anova_p = stats.f_oneway(*[groups[g] for g in GROUP_ORDER])

    is_ko = (df["condition"] != "ctl").astype(int).to_numpy()
    r_pb, r_pb_p = stats.pointbiserialr(is_ko, df["threeprime_bias"].to_numpy())

    ttest_lines = []
    for ko in ["fmr1", "fxr1", "fxr2"]:
        t_stat, t_p = stats.ttest_ind(groups["ctl"], groups[ko], equal_var=False)
        ttest_lines.append(f"  Control vs {GROUP_LABELS[ko]}: t={t_stat:.3f}, p={t_p:.4f}")

    stats_text = (
        f"One-way ANOVA across 4 groups: F={f_stat:.3f}, p={anova_p:.3e}\n"
        f"Point-biserial correlation (condition [control=0, any KO=1] vs bias score): "
        f"r_pb={r_pb:.3f}, p={r_pb_p:.3e}\n"
        f"Pairwise Welch t-tests vs. control:\n" + "\n".join(ttest_lines) + "\n"
    )
    print(stats_text)
    with open(f"{OUTDIR}/threeprime_bias_stats.txt", "w") as fh:
        fh.write(stats_text)

    # ---------------- figure ----------------
    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    fig.patch.set_facecolor(SURFACE)
    ax.set_facecolor(SURFACE)

    for i, g in enumerate(GROUP_ORDER):
        vals = groups[g]
        jitter = RNG.uniform(-0.12, 0.12, size=len(vals))
        ax.scatter(np.full(len(vals), i) + jitter, vals, s=70, color=GROUP_COLORS[g],
                   edgecolor="black", linewidth=0.6, zorder=3)
        mean = vals.mean()
        ax.hlines(mean, i - 0.22, i + 0.22, color=INK, linewidth=2.2, zorder=4)

    ax.set_xticks(range(len(GROUP_ORDER)))
    ax.set_xticklabels([GROUP_LABELS[g] for g in GROUP_ORDER], fontsize=12)
    ax.set_ylabel("Per-sample 3'-bias score", fontsize=13, color=INK_MUTED)
    ax.set_xlim(-0.5, len(GROUP_ORDER) - 0.5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(INK_MUTED)
    ax.spines["bottom"].set_color(INK_MUTED)
    ax.tick_params(colors=INK_MUTED)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"{OUTDIR}/threeprime_bias_by_condition.{ext}", dpi=300, facecolor=SURFACE)
    plt.close(fig)
    print(f"Wrote {OUTDIR}/threeprime_bias_by_condition.{{pdf,png}}")
    print(f"Wrote {OUTDIR}/threeprime_bias_stats.txt")


if __name__ == "__main__":
    main()
