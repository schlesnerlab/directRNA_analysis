#!/usr/bin/env python3
"""
Crop the per-sample ggsashimi plots of HSP90AB1 (sashimi.sh) to the plot area and rasterise them
(300 dpi) for the combined figure (combine_sashimi_panels.py; thesis Figure S5).

Input : $ONT_PROJECT_DIR/intron_retention/sashimi_plots_HSP90AB1_min_10_reads/<bam name>.pdf
Output: <bam name>_cut.pdf in the same folder and cut_png/<bam name>_cut-1.png
Requires pypdf, pdf2image and poppler (conda_ont.yaml).

Usage:
  python scripts/crop_sashimi_panels.py
"""
import argparse
import glob
import os

from pdf2image import convert_from_path
from pypdf import PdfReader, PdfWriter

PROJECT_DIR = os.environ["ONT_PROJECT_DIR"]  # data and results of the ONT analysis (see config.sh)

# Share of the page width / height removed on the left / at the bottom, per condition
CROP = {"ctl": (0.183, 0.30), "fmr1": (0.205, 0.30), "fxr1": (0.195, 0.30)}
CROP_DEFAULT = (0.195, 0.30)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pdf_dir", default=os.path.join(PROJECT_DIR, "intron_retention", "sashimi_plots_HSP90AB1_min_10_reads"))
    args = ap.parse_args()

    png_dir = os.path.join(args.pdf_dir, "cut_png")
    os.makedirs(png_dir, exist_ok=True)
    pdf_files = [f for f in sorted(glob.glob(os.path.join(args.pdf_dir, "*.pdf")))
                 if not f.endswith("_cut.pdf") and "combined" not in os.path.basename(f)]

    for input_pdf in pdf_files:
        base = os.path.basename(input_pdf)[:-4]
        output_pdf = os.path.join(args.pdf_dir, f"{base}_cut.pdf")

        reader = PdfReader(input_pdf)
        writer = PdfWriter()
        page = reader.pages[0]
        width = float(page.mediabox.width)
        height = float(page.mediabox.height)

        left, bottom = next((v for k, v in CROP.items() if base.startswith(k)), CROP_DEFAULT)
        page.mediabox.lower_left = (left * width, bottom * height)
        page.mediabox.upper_right = (width, height)

        writer.add_page(page)
        with open(output_pdf, "wb") as f_out:
            writer.write(f_out)

        image = convert_from_path(output_pdf, dpi=300)[0]
        image.save(os.path.join(png_dir, f"{base}_cut-1.png"), "PNG")
        print(f"{input_pdf} -> {output_pdf}")


if __name__ == "__main__":
    main()
