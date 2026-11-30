#!/usr/bin/env python3
"""
Concordance of significant gene-level modification changes with LFQ protein abundance changes
(thesis Section 2.4.6; Figure 29).

For each modification shown in Figure 29 (m6A, A-to-I, Psi) and KO, the genes with a
significant modification change (corrected_p_value_<KO> < 0.05, modification_gene_GLM.py) are split
into: no protein data; protein data without significant change; significant protein change in the
same direction (concordant) or in the opposite direction (discordant). Directions: sign of
bb_diff_<KO> (KO minus control modification rate) and of FC (<KO> vs C) - 1.

The pairwise Tukey HSD P-values of the protein table ('p-value (<KO> vs C)') are BH-corrected here
across all tested proteins, separately for each KO (fdr_p_value_<KO>_vs_C); a protein change is
significant at FDR < 0.05. The table also contains the sum over all modifications and KOs.

Input:
  $ONT_PROJECT_DIR/final_output/mod/mod_genes_GLM/<modification>_modification_results.tsv
  $ONT_PROJECT_DIR/final_output/differential_expression_protein/total_proteins_analysis.tsv (LFQ)
Output ($ONT_OUTPUT_DIR/modification_protein_concordance/):
  modification_protein_concordance.{tsv,pdf,png}   counts and percentages, figure
  total_proteins_with_fdr.tsv                      protein table with the added FDR columns

Usage:
  python scripts/modification_protein_concordance.py
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.stats.multitest as smm

PROJECT_DIR = os.environ["ONT_PROJECT_DIR"]  # data and results of the ONT analysis (see config.sh)
OUTPUT_DIR = os.environ["ONT_OUTPUT_DIR"]    # figures and tables

MOD_DIR = f"{PROJECT_DIR}/final_output/mod/mod_genes_GLM"
PROTEIN_FILE = f"{PROJECT_DIR}/final_output/differential_expression_protein/total_proteins_analysis.tsv"
OUTDIR = os.path.join(OUTPUT_DIR, "modification_protein_concordance")

MODIFICATIONS = ["m6A", "Inosine", "Pseudouridine"]
MOD_LABELS = {"m6A": "m6A", "Inosine": "A-to-I", "Pseudouridine": "Ψ"}
KOS = ["FMR1", "FXR1", "FXR2"]

VARIANTS = [
    {"key": "fdr", "p_col": lambda ko: f"fdr_p_value_{ko}_vs_C",
     "prefix": "modification_protein_concordance",
     "ns_label": "Protein data, not significant\n(BH-FDR ≥ 0.05)"},
]

# Okabe-Ito colour-blind-safe colours
COL_NODATA = "#56B4E9"      # sky blue -- no protein data
COL_NS = "#0072B2"          # blue -- protein data, not significant
COL_DISCORDANT = "#D55E00"  # vermillion -- protein data, significant, opposite direction
COL_CONCORDANT = "#009E73"  # bluish green -- protein data, significant, same direction
SURFACE = "#ffffff"
TEXT_MUTED = "#52514e"
HATCH_COLOR = "#9a9a95"

BAR_W = 0.8
GAP_WITHIN = 0.65
GAP_BETWEEN = 1.8


def modification_table(modification):
    return pd.read_csv(f"{MOD_DIR}/{modification}_modification_results.tsv", sep="\t")


def add_fdr_columns(proteins):
    """BH-correct each KO-vs-C pairwise P-value across all tested proteins."""
    for ko in KOS:
        p = proteins[f"p-value ({ko} vs C)"].to_numpy()
        fdr = np.full(p.shape, np.nan)
        valid = ~np.isnan(p)
        if valid.sum() > 0:
            fdr[valid] = smm.multipletests(p[valid], alpha=0.05, method="fdr_bh")[1]
        proteins[f"fdr_p_value_{ko}_vs_C"] = fdr
    return proteins


def concordance(mod_df, proteins, ko, p_col):
    sig = mod_df.loc[mod_df[f"corrected_p_value_{ko}"] < 0.05, ["gene", f"bb_diff_{ko}"]]
    n_sig = len(sig)

    merged = sig.merge(
        proteins[["Gene names", f"FC ({ko} vs C)", p_col]],
        left_on="gene", right_on="Gene names", how="inner",
    )
    n_data = len(merged)

    prot_sig = merged[merged[p_col] < 0.05]
    same_dir = np.sign(prot_sig[f"bb_diff_{ko}"]) == np.sign(prot_sig[f"FC ({ko} vs C)"] - 1)
    n_concordant = int(same_dir.sum())
    n_discordant = int((~same_dir).sum())

    return n_sig, n_data, n_concordant, n_discordant


def build_table(mod_tables, proteins, p_col_fn):
    rows = []
    for modification in MODIFICATIONS:
        mod_df = mod_tables[modification]
        for ko in KOS:
            n_sig, n_data, n_conc, n_disc = concordance(mod_df, proteins, ko, p_col_fn(ko))
            rows.append({"modification": modification, "KO": ko, "n_sig": n_sig,
                         "n_with_protein_data": n_data, "n_concordant": n_conc,
                         "n_discordant": n_disc})

    df = pd.DataFrame(rows)
    pooled = {"modification": "All combined", "KO": "All",
              "n_sig": df["n_sig"].sum(), "n_with_protein_data": df["n_with_protein_data"].sum(),
              "n_concordant": df["n_concordant"].sum(), "n_discordant": df["n_discordant"].sum()}
    df_out = pd.concat([df, pd.DataFrame([pooled])], ignore_index=True)
    df_out["pct_with_protein_data"] = 100 * df_out["n_with_protein_data"] / df_out["n_sig"]
    n_prot_sig = df_out["n_concordant"] + df_out["n_discordant"]
    df_out["pct_protein_significant_of_data"] = 100 * n_prot_sig / df_out["n_with_protein_data"]
    return df, df_out


def make_figure(df, prefix, ns_label):
    groups = [(m, KOS) for m in MODIFICATIONS]

    x = 0.0
    bar_x, xticks, xticklabels, group_centers, group_labels = {}, [], [], [], []
    for gname, kos in groups:
        centers = []
        for ko in kos:
            bar_x[(gname, ko)] = x
            xticks.append(x)
            xticklabels.append(f"{ko} KO")
            centers.append(x)
            x += BAR_W + GAP_WITHIN
        group_centers.append(sum(centers) / len(centers))
        group_labels.append(gname)
        x += GAP_BETWEEN - GAP_WITHIN

    fig, ax = plt.subplots(figsize=(15, 7.5))
    fig.patch.set_facecolor(SURFACE)
    ax.set_facecolor(SURFACE)

    for gname, kos in groups:
        for ko in kos:
            row = df[(df["modification"] == gname) & (df["KO"] == ko)].iloc[0]
            xpos = bar_x[(gname, ko)]
            n_sig = int(row["n_sig"])
            if n_sig == 0:
                ax.bar(xpos, 100, width=BAR_W, color="none", edgecolor=HATCH_COLOR,
                       hatch="////", linewidth=0.8)
                ax.text(xpos, 103, "n=0", ha="center", va="bottom",
                        fontsize=11, color=TEXT_MUTED)
                continue
            n_data = row["n_with_protein_data"]
            n_conc, n_disc = row["n_concordant"], row["n_discordant"]
            pct_conc = 100 * n_conc / n_sig
            pct_disc = 100 * n_disc / n_sig
            pct_ns = 100 * (n_data - n_conc - n_disc) / n_sig
            pct_nodata = 100 - pct_ns - pct_disc - pct_conc

            bottom = 0
            for pct, color in ((pct_nodata, COL_NODATA), (pct_ns, COL_NS),
                               (pct_disc, COL_DISCORDANT), (pct_conc, COL_CONCORDANT)):
                ax.bar(xpos, pct, width=BAR_W, bottom=bottom, color=color)
                bottom += pct
            ax.text(xpos, 103, f"n={n_sig}", ha="center", va="bottom",
                    fontsize=11, color=TEXT_MUTED)

    for gc, gname in zip(group_centers, group_labels):
        label = MOD_LABELS.get(gname, gname)
        ax.text(gc, -26, label, ha="center", va="top", fontsize=14,
                fontweight="bold", color="#0b0b0b")

    ax.set_xticks(xticks)
    ax.set_xticklabels(xticklabels, fontsize=11, color=TEXT_MUTED)
    ax.set_ylim(0, 112)
    ax.set_ylabel("% of significantly modified genes", fontsize=13)
    ax.set_yticks(range(0, 101, 20))
    ax.tick_params(axis="y", labelsize=11)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(TEXT_MUTED)
    ax.spines["bottom"].set_visible(False)
    ax.tick_params(axis="y", colors=TEXT_MUTED)
    ax.tick_params(axis="x", length=0)

    handles = [
        plt.Rectangle((0, 0), 1, 1, color=COL_NODATA, label="No protein data"),
        plt.Rectangle((0, 0), 1, 1, color=COL_NS, label=ns_label),
        plt.Rectangle((0, 0), 1, 1, facecolor="none", edgecolor=HATCH_COLOR, hatch="////",
                       label="No significant genes"),
        plt.Rectangle((0, 0), 1, 1, color=COL_DISCORDANT, label="Significant, discordant\n(opposite direction)"),
        plt.Rectangle((0, 0), 1, 1, color=COL_CONCORDANT, label="Significant, concordant\n(same direction)"),
    ]
    ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.03, 0.5),
              ncol=1, frameon=False, fontsize=12, handlelength=1.3, labelspacing=1.3)

    fig.subplots_adjust(left=0.08, right=0.62, top=0.92, bottom=0.2)
    for ext in ("pdf", "png"):
        fig.savefig(f"{OUTDIR}/{prefix}.{ext}", dpi=300, facecolor=SURFACE)
    plt.close(fig)


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    proteins = pd.read_csv(PROTEIN_FILE, sep="\t")
    proteins = add_fdr_columns(proteins)
    proteins.to_csv(f"{OUTDIR}/total_proteins_with_fdr.tsv", sep="\t", index=False)

    mod_tables = {m: modification_table(m) for m in MODIFICATIONS}

    for variant in VARIANTS:
        df, df_out = build_table(mod_tables, proteins, variant["p_col"])
        df_out.to_csv(f"{OUTDIR}/{variant['prefix']}.tsv", sep="\t", index=False)
        print(f"=== {variant['key']} ===")
        print(df_out.to_string(index=False))
        print()
        make_figure(df, variant["prefix"], variant["ns_label"])

    print(f"Wrote tables and figures to {OUTDIR}")


if __name__ == "__main__":
    main()
