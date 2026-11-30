#!/usr/bin/env python3
"""
Venn diagrams of the ALS/FTD gene panel (thesis Table S5) intersected with the DGE and DTU results
of the three KOs, model without 3'-bias covariate, with the gene symbols drawn inside the regions
(thesis Section 2.4.4; Figure 24, Table 17, Table S9).

  ALS panel : $ONT_ALS_GENE_LIST, default references/als_ftd_genes.txt
  DGE hit   : edgeR FDR < 0.05 (results_ctl_<KO>/dge_results_complete.tsv)
  DTU hit   : gene with at least one transcript at stageR-adjusted transcript-level P < 0.05
              (results_ctl_<KO>/de_analysis/results_dtu_stageR_ofdr05.tsv)
The tables also contain the model with 3'-bias covariate (de_3bias/).

Layout: both figures use the same canvas size, axis range and font size and are saved without a
tight bounding box, so they appear at the same scale when included at the same width. The font size
is the largest at which every gene block fits inside its region in both panels. The circles have
equal size (not area-proportional).

Output ($ONT_OUTPUT_DIR/als_gene_venns/):
  als_across_ko_venn_dge.{pdf,png}, als_across_ko_venn_dtu.{pdf,png}
  als_intersections.tsv        model, KO, gene, in_dge, in_dtu
  als_intersection_counts.tsv  counts per model and KO

Usage:
  python scripts/make_als_gene_venns.py
"""
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib_venn import venn3
from matplotlib_venn.layout.venn3 import DefaultLayoutAlgorithm as Venn3Layout

PROJECT_DIR = os.environ["ONT_PROJECT_DIR"]  # data and results of the ONT analysis (see config.sh)
OUTPUT_DIR = os.environ["ONT_OUTPUT_DIR"]    # figures and tables

EQUAL_CIRCLES = Venn3Layout(fixed_subset_sizes=(1,) * 7)

ALS_LIST = os.environ.get("ONT_ALS_GENE_LIST", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "references", "als_ftd_genes.txt"))
OUTDIR = os.path.join(OUTPUT_DIR, "als_gene_venns")
KOS = ["FMR1", "FXR1", "FXR2"]
REGION_IDS = ("100", "010", "001", "110", "101", "011", "111")

# Identical for both figures, so that they appear at the same scale.
FIG_IN = 9.0
# AX_LIM trades two competing needs and is therefore searched, not fixed:
# a tighter range enlarges the circles (more room for gene blocks) but leaves
# less space for the three set labels, which sit outside the circles.
AX_LIM_CANDIDATES = (1.02, 1.10, 1.20, 1.32, 1.45, 1.60)
FONT_CANDIDATES = (26, 24, 22, 20, 19, 18, 17, 16, 15, 14, 13, 12, 11, 10, 9, 8)
COLUMN_CHOICES = (1, 2, 3)
SET_LABEL_RATIO = 1.15   # set-label size relative to the gene-name font
TEXTWIDTH_IN = 6.3       # only used to report the on-page font size

C_KO = ("#2a78d6", "#eb6834", "#1baf7a")
SURFACE = "#ffffff"


def als_panel():
    with open(ALS_LIST) as fh:
        return set(l.strip() for l in fh if l.strip())


def dge_hits(ko, adjusted):
    path = (
        f"{PROJECT_DIR}/results_ctl_{ko}/de_3bias/dge_results_complete.tsv"
        if adjusted
        else f"{PROJECT_DIR}/results_ctl_{ko}/dge_results_complete.tsv"
    )
    d = pd.read_csv(path, sep="\t")
    if "gene_name.1" in d.columns:
        d = d.drop(columns=["gene_name"]).rename(columns={"gene_name.1": "gene_name"})
    d = d.dropna(subset=["FDR"])
    return set(d.loc[d["FDR"] < 0.05, "gene_name"])


def dtu_hits(ko, adjusted):
    sub = "de_3bias" if adjusted else "de_analysis"
    d = pd.read_csv(f"{PROJECT_DIR}/results_ctl_{ko}/{sub}/results_dtu_stageR_ofdr05.tsv",
                    sep="\t", quotechar='"')
    return set(d.loc[d["transcript"] < 0.05, "geneID"])


def name_block(genes, ncols):
    names = sorted(genes)
    if not names:
        return ""
    ncols = max(1, min(ncols, len(names)))
    nrows = -(-len(names) // ncols)
    cols = [names[i:i + nrows] for i in range(0, len(names), nrows)]
    width = max(len(n) for n in names) + 1
    lines = []
    for r in range(nrows):
        cells = [c[r] if r < len(c) else "" for c in cols]
        lines.append("".join(c.ljust(width) for c in cells).rstrip())
    return "\n".join(lines)


def circle_geom(v, idx):
    c = v.centers[idx]
    cx, cy = (c.x, c.y) if hasattr(c, "x") else (c[0], c[1])
    return cx, cy, v.radii[idx]


def block_inside_region(fig, ax, v, rid, artist, margin=0.99, n_probe=24):
    """Does the block's footprint satisfy the region's membership pattern?

    Sampled on the ellipse inscribed in the text bounding box rather than on its
    corners. Venn regions are bounded by arcs, so a rectangle's corners poke out
    of a region that comfortably holds the text itself; testing corners rejects
    layouts that are visually fine and drives the font far below what fits.
    """
    if artist is None or not artist.get_text().strip():
        return True
    bb = artist.get_window_extent(fig.canvas.get_renderer())
    inv = ax.transData.inverted()
    x0, y0 = inv.transform(((bb.xmin + bb.xmax) / 2, (bb.ymin + bb.ymax) / 2))
    x1, y1 = inv.transform((bb.xmax, bb.ymax))
    a, b = abs(x1 - x0), abs(y1 - y0)
    probes = [(x0, y0)] + [
        (x0 + a * math.cos(2 * math.pi * k / n_probe),
         y0 + b * math.sin(2 * math.pi * k / n_probe))
        for k in range(n_probe)
    ]
    for idx, digit in enumerate(rid):
        cx, cy, rad = circle_geom(v, idx)
        for x, y in probes:
            d = ((x - cx) ** 2 + (y - cy) ** 2) ** 0.5
            if digit == "1" and d > rad * margin:
                return False
            if digit == "0" and d < rad:
                return False
    return True


def texts_overlap(fig):
    r = fig.canvas.get_renderer()
    boxes = [t.get_window_extent(r).expanded(1.03, 1.06)
             for ax in fig.axes for t in ax.texts if t.get_text().strip()]
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            a, b = boxes[i], boxes[j]
            if a.xmin < b.xmax and b.xmin < a.xmax and a.ymin < b.ymax and b.ymin < a.ymax:
                return True
    return False


def texts_within_axes(fig, ax, ax_lim):
    r = fig.canvas.get_renderer()
    inv = ax.transData.inverted()
    for t in ax.texts:
        if not t.get_text().strip():
            continue
        bb = t.get_window_extent(r)
        for p in ((bb.xmin, bb.ymin), (bb.xmax, bb.ymax),
                  (bb.xmin, bb.ymax), (bb.xmax, bb.ymin)):
            x, y = inv.transform(p)
            if abs(x) > ax_lim * 0.995 or abs(y) > ax_lim * 0.995:
                return False
    return True


def build(sets, model, idx, font, ncols, ax_lim):
    fig, ax = plt.subplots(figsize=(FIG_IN, FIG_IN))
    fig.patch.set_facecolor(SURFACE)
    ax.set_facecolor(SURFACE)

    A, B, C = (sets[(model, ko)][idx] for ko in KOS)
    v = venn3([A, B, C], set_labels=tuple(f"{k} KO" for k in KOS), ax=ax,
              set_colors=C_KO, alpha=0.5, layout_algorithm=EQUAL_CIRCLES)
    regions = {"100": A - B - C, "010": B - A - C, "001": C - A - B,
               "110": (A & B) - C, "101": (A & C) - B, "011": (B & C) - A,
               "111": A & B & C}

    for sl in (v.set_labels or []):
        if sl:
            sl.set_fontsize(font * SET_LABEL_RATIO)

    for rid in REGION_IDS:
        lab = v.get_label_by_id(rid)
        if lab is None:
            continue
        genes = regions[rid]
        lab.set_text(name_block(genes, ncols))
        if genes:
            lab.set_fontsize(font)
            lab.set_fontfamily("monospace")
            lab.set_linespacing(1.04)

    ax.set_xlim(-ax_lim, ax_lim)
    ax.set_ylim(-ax_lim, ax_lim)
    ax.set_aspect("equal")
    ax.set_axis_off()
    fig.subplots_adjust(left=0.01, right=0.99, bottom=0.01, top=0.99)
    fig.canvas.draw()

    ok = (not texts_overlap(fig)
          and texts_within_axes(fig, ax, ax_lim)
          and all(block_inside_region(fig, ax, v, r, v.get_label_by_id(r))
                  for r in REGION_IDS))
    return fig, ok


def best_layout(sets, model):
    """Largest font laying out BOTH panels cleanly under one shared axis range."""
    for font in FONT_CANDIDATES:
        for ax_lim in AX_LIM_CANDIDATES:
            chosen = {}
            for idx in (0, 1):
                for ncols in COLUMN_CHOICES:
                    fig, ok = build(sets, model, idx, font, ncols, ax_lim)
                    plt.close(fig)
                    if ok:
                        chosen[idx] = ncols
                        break
            if len(chosen) == 2:
                return font, ax_lim, chosen
    return FONT_CANDIDATES[-1], AX_LIM_CANDIDATES[-1], {0: 1, 1: 1}


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    als = als_panel()
    print(f"ALS panel: {len(als)} genes")

    rows, counts, sets = [], [], {}
    for adjusted, model in [(False, "no 3'-bias adjustment"), (True, "3'-bias adjusted")]:
        for ko in KOS:
            g, t = als & dge_hits(ko, adjusted), als & dtu_hits(ko, adjusted)
            sets[(model, ko)] = (g, t)
            counts.append({"model": model, "KO": ko, "n_dge": len(g), "n_dtu": len(t),
                           "n_both": len(g & t), "n_dge_only": len(g - t),
                           "n_dtu_only": len(t - g)})
            for gene in sorted(g | t):
                rows.append({"model": model, "KO": ko, "gene": gene,
                             "in_dge": gene in g, "in_dtu": gene in t})

    pd.DataFrame(rows).to_csv(f"{OUTDIR}/als_intersections.tsv", sep="\t", index=False)
    pd.DataFrame(counts).to_csv(f"{OUTDIR}/als_intersection_counts.tsv",
                                sep="\t", index=False)

    model = "no 3'-bias adjustment"
    font, ax_lim, ncols_by_panel = best_layout(sets, model)
    eff = font * min(1.0, TEXTWIDTH_IN / FIG_IN)
    print(f"Gene-name font: {font} pt on a {FIG_IN}x{FIG_IN} in canvas, "
          f"axis range +/-{ax_lim} -> ~{eff:.1f} pt when both are included at "
          f"{TEXTWIDTH_IN} in wide")

    for idx, name in [(0, "dge"), (1, "dtu")]:
        ncols = ncols_by_panel[idx]
        fig, ok = build(sets, model, idx, font, ncols, ax_lim)
        print(f"  {name.upper()}: {ncols} text column(s), layout valid: {ok}")
        for ext in ("pdf", "png"):
            # no bbox_inches='tight': both files must keep identical dimensions
            fig.savefig(f"{OUTDIR}/als_across_ko_venn_{name}.{ext}", dpi=300,
                        facecolor=SURFACE)
        plt.close(fig)

    print(f"\nWrote figures and tables to {OUTDIR}")


if __name__ == "__main__":
    main()
