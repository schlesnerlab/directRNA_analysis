"""
Input table of the gene-level heat maps (thesis Section 2.4.4; Figure 21 with 3'-bias covariate,
Figure S10 without): genes with edgeR FDR < 0.05 in all three KO-versus-control comparisons, ranked
by the product of their three FDRs (used only for ranking), the top 50 genes, with the CPM counts
of all samples (results_ctl_<KO>/de_analysis/cpm_gene_counts.tsv).

Usage:
  with 3'-bias covariate:
    python scripts/build_gene_heatmap_data.py --results-root "$ONT_PROJECT_DIR/results_ctl_{KO}" \
        --de-subdir de_3bias --output $ONT_OUTPUT_DIR/heatmaps/data_for_gene_heatmap_with_cpm_3bias.tsv
  without covariate:
    python scripts/build_gene_heatmap_data.py --results-root "$ONT_PROJECT_DIR/results_ctl_{KO}" \
        --output $ONT_OUTPUT_DIR/heatmaps/data_for_gene_heatmap_with_cpm.tsv
The heat maps are drawn with make_de_heatmaps_clustered.py.
"""

import argparse

import pandas as pd

KOS = ["FMR1", "FXR1", "FXR2"]


def load_dge(results_root, de_subdir, ko):
    path = f"{results_root.format(KO=ko)}/{de_subdir}/dge_results_complete.tsv" if de_subdir \
        else f"{results_root.format(KO=ko)}/dge_results_complete.tsv"
    dge = pd.read_csv(path, sep="\t")
    # the tables without covariate carry a duplicated 'gene_name' / 'gene_name.1' pair
    if "gene_name.1" in dge.columns:
        dge = dge.drop(columns=["gene_name"]).rename(columns={"gene_name.1": "gene_name"})
    return dge


def append_means_per_gene(main_df, count_dfs):
    for count_df in count_dfs:
        for col in count_df.columns:
            if col != "gene_id" and col not in main_df.columns:
                main_df[col] = 0.0
    for idx, row in main_df.iterrows():
        gene = row["gene_name"]
        for count_df in count_dfs:
            matching = count_df[count_df["gene_id"].apply(lambda x: gene in x)]
            if not matching.empty:
                means = matching.drop(columns=["gene_id"]).mean()
                for col in means.index:
                    main_df.at[idx, col] = means[col]
    return main_df


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--results-root", required=True,
        help="path template with {KO} placeholder, e.g. $ONT_PROJECT_DIR/results_ctl_{KO}",
    )
    parser.add_argument(
        "--de-subdir", default="",
        help="subdirectory under results-root holding dge_results_complete.tsv "
             "(e.g. 'de_3bias'; leave empty for the non-adjusted layout)",
    )
    parser.add_argument("--output", required=True)
    parser.add_argument("--fdr", type=float, default=0.05)
    parser.add_argument("--top-n", type=int, default=50)
    args = parser.parse_args()

    dge = {ko: load_dge(args.results_root, args.de_subdir, ko) for ko in KOS}

    filtered = {ko: d[d["FDR"] < args.fdr] for ko, d in dge.items()}

    criterion = f"FDR<{args.fdr}"
    common_genes = set(filtered["FMR1"]["gene_name"]) \
        & set(filtered["FXR1"]["gene_name"]) \
        & set(filtered["FXR2"]["gene_name"])
    print(f"Genes passing {criterion} in all 3 KOs: {len(common_genes)}")

    def fdr_of(ko, gene):
        return filtered[ko].loc[filtered[ko]["gene_name"] == gene, "FDR"].values[0]

    rows = []
    for gene in common_genes:
        rows.append({"gene_name": gene, **{f"FDR_{ko}": fdr_of(ko, gene) for ko in KOS}})
    df = pd.DataFrame(rows)
    df["p_values_multiplied"] = df["FDR_FMR1"] * df["FDR_FXR1"] * df["FDR_FXR2"]
    df = df.sort_values("p_values_multiplied").drop(columns=["p_values_multiplied"]).head(args.top_n)

    count_dfs = []
    for ko in KOS:
        counts = pd.read_csv(f"{args.results_root.format(KO=ko)}/de_analysis/cpm_gene_counts.tsv", sep="\t")
        counts.columns = counts.columns.str.replace("_sum$", "", regex=True)
        count_dfs.append(counts)

    result_df = append_means_per_gene(df.reset_index(drop=True), count_dfs)
    result_df = result_df.drop(columns=[c for c in result_df.columns if c.startswith("FDR_")])
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    result_df.to_csv(args.output, sep="\t", index=False)
    print(f"Wrote {len(result_df)} genes to {args.output}")


if __name__ == "__main__":
    main()
