#!/usr/bin/env python3
"""
Genome-wide intron retention (IR) screen from the iread output (thesis Section 2.4.5; Table 16 and
Figure 16).

The IR ratio of an intron is fragments / total_fragments (iread output columns). For each KO the
per-intron IR ratios of the four KO and four control replicates are compared with Welch's t-test
(at least two replicates with a value per group); introns for which the test statistic is undefined
get no P-value. P-values are BH-corrected per KO across the tested introns. The number of introns
with at least one fragment and of introns flagged as retained by iread is summarised per sample.

Input : iread output <condition>_<sample>.ir.txt (loop_iread.sh), file names starting with
        ctl_, fmr1, fxr1 or fxr2; default $ONT_PROJECT_DIR/intron_retention/iread
Output ($ONT_OUTPUT_DIR/intron_retention/ or --outdir):
  intron_retention_summary.tsv / .txt         tested introns, P < 0.05 and FDR < 0.05 per KO (Table 16)
  intron_retention_per_intron_results.tsv     per-intron statistics
  intron_retention_sample_coverage.tsv        per-sample coverage summary
  intron_retention_pvalue_histograms.png      with --plot (Figure 16)

Usage:
  python scripts/intron_retention_analysis.py --plot
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests

PROJECT_DIR = os.environ["ONT_PROJECT_DIR"]  # data and results of the ONT analysis (see config.sh)
OUTPUT_DIR = os.environ["ONT_OUTPUT_DIR"]    # figures and tables

CONDITIONS = ["ctl_", "fmr1", "fxr1", "fxr2"]
KOS = ["fmr1", "fxr1", "fxr2"]


def load_samples(folder):
    data = {cond: {} for cond in CONDITIONS}
    for file in sorted(glob.glob(os.path.join(folder, "*.txt"))):
        filename = os.path.basename(file)
        cond = filename[:4]
        if cond not in CONDITIONS:
            print(f"Skipping file {filename}: condition not recognized")
            continue
        df = pd.read_csv(file, sep="\t", index_col=0)
        data[cond][filename] = df
    return data


def coverage_summary(data):
    rows = []
    for cond, samples in data.items():
        for filename, df in samples.items():
            rows.append(
                {
                    "sample": filename,
                    "condition": cond.rstrip("_"),
                    "n_introns_annotated": len(df),
                    "n_introns_with_ge1_fragment": int((df["fragments"] > 0).sum()),
                    "n_introns_flagged_retained": int(
                        (df["retention_at_given_cutoff"] == "yes").sum()
                    ),
                    "total_fragments": df["total_fragments"].iloc[0],
                }
            )
    return pd.DataFrame(rows).sort_values(["condition", "sample"]).reset_index(drop=True)


def combine_replicates(samples, cond_name):
    ratios = [
        (df["fragments"] / df["total_fragments"]).to_frame(name=f"{cond_name}_rep{i + 1}")
        for i, df in enumerate(samples.values())
    ]
    return pd.concat(ratios, axis=1)


def compare_to_control(merged_df, control_values, cond):
    cond_values = merged_df.filter(like=f"{cond}_").values

    valid = ((~np.isnan(cond_values)).sum(axis=1) >= 2) & (
        (~np.isnan(control_values)).sum(axis=1) >= 2
    )
    mean_diffs = np.nanmean(cond_values, axis=1) - np.nanmean(control_values, axis=1)

    tstats, pvals = np.full(len(merged_df), np.nan), np.full(len(merged_df), np.nan)
    for i in np.where(valid)[0]:
        c = cond_values[i, ~np.isnan(cond_values[i])]
        k = control_values[i, ~np.isnan(control_values[i])]
        t, p = ttest_ind(c, k, equal_var=False)
        tstats[i], pvals[i] = t, p

    out = pd.DataFrame(
        {f"{cond}_mean_diff": mean_diffs, f"{cond}_tstat": tstats, f"{cond}_pval": pvals},
        index=merged_df.index,
    )
    mask = out[f"{cond}_pval"].notna()
    out[f"{cond}_pval_adj"] = np.nan
    if mask.sum() > 0:
        _, padj, _, _ = multipletests(out.loc[mask, f"{cond}_pval"], method="fdr_bh")
        out.loc[mask, f"{cond}_pval_adj"] = padj
    return out


def summarise_comparison(per_intron_df, cond):
    p = per_intron_df[f"{cond}_pval"].dropna()
    padj = per_intron_df.loc[p.index, f"{cond}_pval_adj"]
    md = per_intron_df.loc[p.index, f"{cond}_mean_diff"]
    return {
        "comparison": f"{cond}_vs_ctl",
        "n_introns_annotated": len(per_intron_df),
        "n_introns_tested": int(len(p)),
        "n_nominal_p_lt_0.05": int((p < 0.05).sum()),
        "n_fdr_lt_0.05": int((padj < 0.05).sum()),
        "min_pval_adj": padj.min() if len(padj) else np.nan,
        "mean_abs_ir_ratio_diff": md.abs().mean() if len(md) else np.nan,
        "median_abs_ir_ratio_diff": md.abs().median() if len(md) else np.nan,
        "max_abs_ir_ratio_diff": md.abs().max() if len(md) else np.nan,
    }


def write_text_report(path, coverage_df, summary_df):
    with open(path, "w") as fh:
        fh.write("Intron retention screen (iread) -- FXP KO vs control, direct RNA ONT\n")
        fh.write("=" * 70 + "\n\n")
        fh.write(
            f"Annotated introns screened: {coverage_df['n_introns_annotated'].iloc[0]}\n"
        )
        fh.write(
            "Introns with >=1 supporting fragment per sample: "
            f"{coverage_df['n_introns_with_ge1_fragment'].min()}-"
            f"{coverage_df['n_introns_with_ge1_fragment'].max()} "
            f"(median {int(coverage_df['n_introns_with_ge1_fragment'].median())}) "
            f"out of {coverage_df['n_introns_annotated'].iloc[0]}\n"
        )
        fh.write(
            "Introns flagged retained by iread's own cutoff, summed over all "
            f"{len(coverage_df)} libraries: "
            f"{coverage_df['n_introns_flagged_retained'].sum()}\n\n"
        )
        for _, row in summary_df.iterrows():
            fh.write(f"-- {row['comparison']} --\n")
            fh.write(
                f"  introns tested: {row['n_introns_tested']} / {row['n_introns_annotated']}\n"
            )
            fh.write(
                f"  nominal p<0.05: {row['n_nominal_p_lt_0.05']}   "
                f"FDR<0.05: {row['n_fdr_lt_0.05']}   "
                f"min adj. p: {row['min_pval_adj']:.3f}\n"
            )
            fh.write(
                f"  |IR ratio difference| mean={row['mean_abs_ir_ratio_diff']:.2e}  "
                f"median={row['median_abs_ir_ratio_diff']:.2e}  "
                f"max={row['max_abs_ir_ratio_diff']:.2e}\n\n"
            )


def plot_pvalue_histograms(per_intron_df, outdir):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, len(KOS), figsize=(4 * len(KOS), 3.5), sharey=True)
    for ax, cond in zip(axes, KOS):
        p = per_intron_df[f"{cond}_pval"].dropna()
        ax.hist(p, bins=20, range=(0, 1), color="#4477AA", edgecolor="white")
        ax.set_title(f"{cond.upper()} vs CTL (n={len(p)})")
        ax.set_xlabel("p-value")
    axes[0].set_ylabel("introns")
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "intron_retention_pvalue_histograms.png"), dpi=200)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--folder",
        default=os.path.join(PROJECT_DIR, "intron_retention/iread"),
        help="folder with iread *.ir.txt output, filenames starting with ctl_/fmr1/fxr1/fxr2",
    )
    ap.add_argument(
        "--outdir",
        default=os.path.join(OUTPUT_DIR, "intron_retention"),
        help="output directory",
    )
    ap.add_argument("--plot", action="store_true", help="also write p-value histogram PNG")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    data = load_samples(args.folder)

    coverage_df = coverage_summary(data)
    coverage_df.to_csv(
        os.path.join(args.outdir, "intron_retention_sample_coverage.tsv"), sep="\t", index=False
    )

    control_df = combine_replicates(data["ctl_"], "ctl")
    ko_dfs = {cond: combine_replicates(data[cond], cond) for cond in KOS}
    merged_df = control_df.join(list(ko_dfs.values()), how="outer")
    control_values = merged_df.filter(like="ctl_").values

    per_intron_frames = []
    summary_rows = []
    for cond in KOS:
        res = compare_to_control(merged_df, control_values, cond)
        per_intron_frames.append(res)
        summary_rows.append(summarise_comparison(res, cond))

    per_intron_df = pd.concat(per_intron_frames, axis=1)
    per_intron_df.index.name = "intron_id"
    per_intron_df.sort_values("fmr1_pval").to_csv(
        os.path.join(args.outdir, "intron_retention_per_intron_results.tsv"), sep="\t"
    )

    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(
        os.path.join(args.outdir, "intron_retention_summary.tsv"), sep="\t", index=False
    )

    write_text_report(
        os.path.join(args.outdir, "intron_retention_summary.txt"), coverage_df, summary_df
    )

    if args.plot:
        plot_pvalue_histograms(per_intron_df, args.outdir)

    print(f"Wrote results to {args.outdir}")


if __name__ == "__main__":
    main()
