"""
Direction of the significant gene-level modification changes (thesis Section 2.4.6; Figure 27).

For each modification (m6A, Inosine, 5mC, Pseudouridine) and KO, the genes with
corrected_p_value_<KO> < 0.05 in the beta-binomial GLM results (modification_gene_GLM.py) are
classified by the sign of bb_diff_<KO> (mu_KO - mu_ctl on the probability scale): positive =
hypermodified in the KO, negative = hypomodified.

Input : $ONT_PROJECT_DIR/final_output/mod/mod_genes_GLM/<modification>_modification_results.tsv
Output ($ONT_OUTPUT_DIR/modification_directionality/):
  directional_profile.tsv            n, pct_down, pct_up per modification and KO
  modification_directionality.png    diverging bar chart, one panel per modification

Usage:
  python scripts/modification_directionality_analysis.py
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJECT_DIR = os.environ["ONT_PROJECT_DIR"]  # data and results of the ONT analysis (see config.sh)
OUTPUT_DIR = os.environ["ONT_OUTPUT_DIR"]    # figures and tables

GLM_DIR = os.path.join(PROJECT_DIR, "final_output/mod/mod_genes_GLM")
OUTDIR = os.path.join(OUTPUT_DIR, "modification_directionality")

MODS = ["m6A", "Inosine", "5mC", "Pseudouridine"]
MOD_LABELS = {"m6A": "m6A", "Inosine": "A-to-I", "5mC": "5mC", "Pseudouridine": "Pseudouridine"}
KOS = ["FMR1", "FXR1", "FXR2"]
KO_LABELS = {"FMR1": "FMR1-KO", "FXR1": "FXR1-KO", "FXR2": "FXR2-KO"}

SIG_THRESHOLD = 0.05

COLOR_DOWN = "#0072B2"  # hypo-modified (KO < ctl) - Okabe-Ito blue
COLOR_UP = "#D55E00"    # hyper-modified (KO > ctl) - Okabe-Ito vermillion


def directional_profile(values):
    values = np.asarray(values)
    n = len(values)
    if n == 0:
        return {"n": 0, "pct_down": float("nan"), "pct_unchanged": float("nan"), "pct_up": float("nan")}
    return {
        "n": n,
        "pct_down": 100 * (values < 0).sum() / n,
        "pct_unchanged": 100 * (values == 0).sum() / n,
        "pct_up": 100 * (values > 0).sum() / n,
    }


def load_results(mod):
    return pd.read_csv(f"{GLM_DIR}/{mod}_modification_results.tsv", sep="\t")


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    profile_rows = []

    for mod in MODS:
        df = load_results(mod)
        for ko in KOS:
            sig = df[df[f"corrected_p_value_{ko}"] < SIG_THRESHOLD]
            profile_rows.append({
                "modification": mod, "KO": ko,
                **directional_profile(sig[f"bb_diff_{ko}"]),
            })

    profile_df = pd.DataFrame(profile_rows)
    profile_df.to_csv(f"{OUTDIR}/directional_profile.tsv", sep="\t", index=False)

    pd.set_option("display.width", 160)
    print(f"=== Directional profile of significant genes (FDR < {SIG_THRESHOLD}) ===")
    print(profile_df.to_string(index=False))

    # ---------------- figure: 2x2, one panel per modification ----------------
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), sharex=True)
    axes = axes.ravel()
    y_pos = np.arange(len(KOS))

    for mi, mod in enumerate(MODS):
        ax = axes[mi]
        sub = profile_df[profile_df["modification"] == mod].set_index("KO").loc[KOS]

        ax.barh(y_pos, -sub["pct_down"], color=COLOR_DOWN, edgecolor="black", linewidth=0.5, label="Hypo (KO < ctl)")
        ax.barh(y_pos, sub["pct_up"], color=COLOR_UP, edgecolor="black", linewidth=0.5, label="Hyper (KO > ctl)")
        ax.axvline(0, color="black", linewidth=0.8)

        for yi, (ko, row) in enumerate(sub.iterrows()):
            n_down = int(round(row["pct_down"] / 100 * row["n"])) if row["n"] else 0
            n_up = int(round(row["pct_up"] / 100 * row["n"])) if row["n"] else 0
            if row["n"] == 0:
                ax.text(0, yi, "n=0", ha="center", va="center", fontsize=9, style="italic")
                continue
            # labels for long bars sit inside (white text) so they never
            # approach the axis edge and collide with the y tick labels;
            # short bars get an outside label instead (would be illegible
            # crammed inside a thin bar)
            if row["pct_down"] >= 12:
                ax.text(-row["pct_down"] / 2, yi, f"{n_down}", ha="center", va="center", fontsize=9, color="white")
            else:
                ax.text(-row["pct_down"] - 2, yi, f"{n_down}", ha="right", va="center", fontsize=9)
            if row["pct_up"] >= 12:
                ax.text(row["pct_up"] / 2, yi, f"{n_up}", ha="center", va="center", fontsize=9, color="white")
            else:
                ax.text(row["pct_up"] + 2, yi, f"{n_up}", ha="left", va="center", fontsize=9)

        ax.set_yticks(y_pos)
        ax.set_yticklabels([KO_LABELS[k] for k in KOS], fontsize=11)
        ax.set_title(MOD_LABELS[mod], fontsize=13)
        ax.set_xlim(-105, 105)
        # fixed regardless of data: a NaN-width bar (n=0 KO) is dropped from
        # matplotlib's autoscale, which would otherwise shrink the y-range to
        # only the rows with a real bar and make those bars look thicker
        ax.set_ylim(y_pos[0] - 0.6, y_pos[-1] + 0.6)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(True, axis="x", linestyle=":", linewidth=0.6, alpha=0.6)
        if mi in (2, 3):
            ax.set_xlabel(f"% of significant genes\n(FDR < {SIG_THRESHOLD})", fontsize=11)

    handles = [
        plt.Rectangle((0, 0), 1, 1, facecolor=COLOR_DOWN, edgecolor="black", linewidth=0.5, label="Hypo-modified (KO < ctl)"),
        plt.Rectangle((0, 0), 1, 1, facecolor=COLOR_UP, edgecolor="black", linewidth=0.5, label="Hyper-modified (KO > ctl)"),
    ]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 1.04), ncol=2, frameon=False, fontsize=11)

    fig.tight_layout()
    out_path = f"{OUTDIR}/modification_directionality.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"\nSaved: {out_path}")
    print(f"Saved: {OUTDIR}/directional_profile.tsv")


if __name__ == "__main__":
    main()
