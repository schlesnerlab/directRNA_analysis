#!/usr/bin/env python3
"""
Differentially expressed gene sets (edgeR FDR < 0.05) and their g:Profiler
enrichment, for the models without and with 3'-bias covariate (thesis Section 2.4.4).

For each KO, the genes with FDR < 0.05 and the genes significant in all three KOs are queried with
the g:Profiler Python client (Homo sapiens, default settings). The tables are the input of
make_gprofiler_dotplots.py, make_gprofiler_across_conditions_dotplot.py and make_de_gene_venn.py.

Input: $ONT_PROJECT_DIR/results_ctl_<KO>/dge_results_complete.tsv (without covariate) and
       $ONT_PROJECT_DIR/results_ctl_<KO>/de_3bias/dge_results_complete.tsv (with covariate),
       written by the DE notebooks
Output ($ONT_OUTPUT_DIR/gprofiler_tables/ or --outdir):
  {KO}_genes_fdr_005.txt, {KO}_genes_fdr_005_3bias.txt       gene sets, one symbol per line
  {KO}-gprofiler.tsv, {KO}-gprofiler_3bias.tsv
  shared_genes_fdr_005.txt, shared_genes_fdr_005_3bias.txt   genes significant in all three KOs
  genes_across_conditions-gprofiler.tsv, genes_across_conditions_3bias-gprofiler.tsv
  gene_set_sizes.tsv

Usage:
  python scripts/make_de_gene_sets_and_gprofiler.py
"""
import argparse
import os

import pandas as pd
from gprofiler import GProfiler

PROJECT_DIR = os.environ["ONT_PROJECT_DIR"]  # data and results of the ONT analysis (see config.sh)
OUTPUT_DIR = os.environ["ONT_OUTPUT_DIR"]    # figures and tables

OUTDIR = os.path.join(OUTPUT_DIR, "gprofiler_tables")
KOS = ["FMR1", "FXR1", "FXR2"]
FDR = 0.05


def load_dge(ko, adjusted):
    path = (
        f"{PROJECT_DIR}/results_ctl_{ko}/de_3bias/dge_results_complete.tsv"
        if adjusted
        else f"{PROJECT_DIR}/results_ctl_{ko}/dge_results_complete.tsv"
    )
    dge = pd.read_csv(path, sep="\t")
    if "gene_name.1" in dge.columns:
        # The non-adjusted FXR1/FXR2 tables carry a duplicated 'gene_name'
        # header; the first occurrence is the row index, the real symbol is
        # the second.
        dge = dge.drop(columns=["gene_name"]).rename(columns={"gene_name.1": "gene_name"})
    return dge.dropna(subset=["FDR"])


def write_gene_list(genes, path):
    with open(path, "w") as fh:
        for gene in sorted(genes):
            fh.write(f"{gene}\n")
    print(f"  wrote {len(genes):5d} genes -> {os.path.basename(path)}")


def run_gprofiler(gp, genes, path, label):
    if not genes:
        print(f"  [{label}] empty gene set, skipping enrichment")
        return 0
    res = gp.profile(organism="hsapiens", query=sorted(genes), ordered=False)
    res.to_csv(path, sep="\t", index=False)
    print(f"  [{label}] {len(res):4d} enriched terms -> {os.path.basename(path)}")
    return len(res)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", default=OUTDIR)
    ap.add_argument("--fdr", type=float, default=FDR)
    ap.add_argument(
        "--skip-gprofiler", action="store_true",
        help="only write the gene lists (no network calls)",
    )
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    gp = None if args.skip_gprofiler else GProfiler(return_dataframe=True)
    rows = []

    for adjusted, tag in [(False, ""), (True, "_3bias")]:
        model = "3'-bias adjusted" if adjusted else "no 3'-bias adjustment"
        print(f"\n===== {model} =====")
        sets = {}
        for ko in KOS:
            dge = load_dge(ko, adjusted)
            sets[ko] = set(dge.loc[dge["FDR"] < args.fdr, "gene_name"].dropna())
            write_gene_list(sets[ko], os.path.join(args.outdir, f"{ko}_genes_fdr_005{tag}.txt"))

        shared = set.intersection(*sets.values())
        write_gene_list(shared, os.path.join(args.outdir, f"shared_genes_fdr_005{tag}.txt"))

        for ko in KOS:
            n_terms = (
                run_gprofiler(
                    gp, sets[ko],
                    os.path.join(args.outdir, f"{ko}-gprofiler{tag}.tsv"),
                    f"{ko}{tag}",
                )
                if gp else None
            )
            rows.append({"model": model, "gene_set": ko, "n_genes": len(sets[ko]), "n_terms": n_terms})

        n_terms = (
            run_gprofiler(
                gp, shared,
                os.path.join(args.outdir, f"genes_across_conditions{tag}-gprofiler.tsv"),
                f"shared{tag}",
            )
            if gp else None
        )
        rows.append({"model": model, "gene_set": "shared across all 3 KOs",
                     "n_genes": len(shared), "n_terms": n_terms})

    summary = pd.DataFrame(rows)
    summary_path = os.path.join(args.outdir, "gene_set_sizes.tsv")
    summary.to_csv(summary_path, sep="\t", index=False)
    print(f"\n{summary.to_string(index=False)}")
    print(f"\nWrote {summary_path}")


if __name__ == "__main__":
    main()
