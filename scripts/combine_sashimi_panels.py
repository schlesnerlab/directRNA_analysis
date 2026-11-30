#!/usr/bin/env python3
"""
Combine the cropped per-sample sashimi plots of HSP90AB1 (crop_sashimi_panels.py) into one figure,
top to bottom: 4 control, 4 FMR1 KO, 4 FXR1 KO, 4 FXR2 KO samples, with a thin separator between
the conditions (thesis Section 2.4.5; Figure S5).

Usage:
  python scripts/combine_sashimi_panels.py
"""
import argparse
import glob
import os

from PIL import Image

PROJECT_DIR = os.environ["ONT_PROJECT_DIR"]  # data and results of the ONT analysis (see config.sh)

CONDITIONS = ["ctl_", "fmr1", "fxr1", "fxr2"]


def load_group(cut_dir, prefix):
    files = sorted(glob.glob(os.path.join(cut_dir, f"{prefix}*_cut-1.png")))
    return [Image.open(f) for f in files]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--cut_png_dir",
        default=os.path.join(PROJECT_DIR, "intron_retention/sashimi_plots_HSP90AB1_min_10_reads/cut_png"),
    )
    ap.add_argument(
        "--out",
        default=os.path.join(PROJECT_DIR, "intron_retention/sashimi_plots_HSP90AB1_min_10_reads/HSP90AB1_all_conditions_combined.png"),
    )
    ap.add_argument("--separator_px", type=int, default=10, help="thickness of the separator bar")
    ap.add_argument("--gap_px", type=int, default=14, help="white space above/below each separator")
    args = ap.parse_args()

    groups = [load_group(args.cut_png_dir, p) for p in CONDITIONS]
    for prefix, imgs in zip(CONDITIONS, groups):
        assert len(imgs) == 4, f"expected 4 images for {prefix}, found {len(imgs)}"

    max_width = max(im.width for group in groups for im in group)
    panel_height = groups[0][0].height

    n_panels = sum(len(g) for g in groups)
    n_separators = len(groups) - 1
    total_height = (
        n_panels * panel_height + n_separators * (args.separator_px + 2 * args.gap_px)
    )

    canvas = Image.new("RGB", (max_width, total_height), "white")

    y = 0
    for gi, imgs in enumerate(groups):
        for im in imgs:
            padded = Image.new("RGB", (max_width, im.height), "white")
            padded.paste(im.convert("RGB"), (0, 0))
            canvas.paste(padded, (0, y))
            y += im.height
        if gi < len(groups) - 1:
            y += args.gap_px
            bar = Image.new("RGB", (max_width, args.separator_px), (160, 160, 160))
            canvas.paste(bar, (0, y))
            y += args.separator_px + args.gap_px

    canvas.save(args.out)
    pdf_out = os.path.splitext(args.out)[0] + ".pdf"
    canvas.save(pdf_out)
    print(f"Wrote {args.out} and {pdf_out} ({max_width}x{total_height}px)")


if __name__ == "__main__":
    main()
