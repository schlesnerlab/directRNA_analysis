#!/usr/bin/env python3
"""
Venn diagram of the genes differentially expressed (edgeR FDR < 0.05) in FMR1, FXR1 and FXR2 KO
versus control (thesis Section 2.4.4; Figure 20).

Reads the per-KO gene sets written by make_de_gene_sets_and_gprofiler.py.

Usage:
  with 3'-bias covariate (Figure 20A):
    python scripts/make_de_gene_venn.py --out $ONT_OUTPUT_DIR/venn_diagrams/de_genes_venn_3bias.png
  without covariate (Figure 20B):
    python scripts/make_de_gene_venn.py --pattern '{KO}_genes_fdr_005.txt' --out $ONT_OUTPUT_DIR/venn_diagrams/de_genes_venn.png
"""
import argparse
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib_venn import venn3

OUTPUT_DIR = os.environ["ONT_OUTPUT_DIR"]    # figures and tables

OUTDIR = os.path.join(OUTPUT_DIR, "venn_diagrams")
KOS = ["FMR1", "FXR1", "FXR2"]
REGION_FONTSIZE = 24
SET_LABEL_FONTSIZE = 26


def load_genes(indir, pattern, ko):
    path = os.path.join(indir, pattern.format(KO=ko))
    with open(path) as fh:
        return set(l.strip() for l in fh if l.strip())


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--indir",
        default=os.path.join(OUTPUT_DIR, "gprofiler_tables"),
        help="folder holding the per-KO FDR-only gene lists",
    )
    ap.add_argument(
        "--pattern",
        default="{KO}_genes_fdr_005_3bias.txt",
        help="gene-list filename pattern with a {KO} placeholder "
        "('{KO}_genes_fdr_005.txt' for the non-adjusted model)",
    )
    ap.add_argument("--out", default=os.path.join(OUTDIR, "de_genes_venn_3bias.png"))
    args = ap.parse_args()

    os.makedirs(OUTDIR, exist_ok=True)
    sets = {ko: load_genes(args.indir, args.pattern, ko) for ko in KOS}
    for ko, genes in sets.items():
        print(f"{ko}: {len(genes)} significant genes")

    A, B, C = sets["FMR1"], sets["FXR1"], sets["FXR2"]
    regions = {
        "100": A - B - C,
        "010": B - A - C,
        "001": C - A - B,
        "110": (A & B) - C,
        "101": (A & C) - B,
        "011": (B & C) - A,
        "111": A & B & C,
    }
    print(f"Intersection of all three: {len(regions['111'])} genes -> {sorted(regions['111'])}")

    fig, ax = plt.subplots(figsize=(12, 11))
    v = venn3(
        [A, B, C],
        set_labels=("FMR1 KO", "FXR1 KO", "FXR2 KO"),
        ax=ax,
    )

    for region_id, genes in regions.items():
        label = v.get_label_by_id(region_id)
        if label is None:
            continue
        label.set_text(str(len(genes)))
        label.set_fontsize(REGION_FONTSIZE)

    for set_label in v.set_labels:
        if set_label is not None:
            set_label.set_fontsize(SET_LABEL_FONTSIZE)

    fig.savefig(args.out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
