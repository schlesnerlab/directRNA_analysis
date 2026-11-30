"""
Keep the top N rows (default 50) of a heat-map input table of the DE notebooks
(data_for_transcripts_heatmap_with_tpm.tsv), for the transcript heat maps (thesis Section 2.4.4;
Figure 23 and Figure S11).

The notebook tables are sorted in descending order by p_value_gene, the scaled -log10 of the
product of the three KO-specific P-values (used only for ranking); this script only truncates.

Usage:
  python scripts/truncate_heatmap_data_top_n.py \
      --input $ONT_PROJECT_DIR/final_output/differential_expression_3bias_corrected/data_for_transcripts_heatmap_with_tpm.tsv \
      --output $ONT_OUTPUT_DIR/heatmaps/data_for_transcripts_heatmap_with_tpm_top50_3bias.tsv --top-n 50
"""

import argparse
import os

import pandas as pd

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--input", required=True)
parser.add_argument("--output", required=True)
parser.add_argument("--top-n", type=int, default=50)
args = parser.parse_args()

df = pd.read_csv(args.input, sep="\t")
assert df["p_value_gene"].is_monotonic_decreasing, \
    "input is not sorted by p_value_gene descending - re-check before truncating"
os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
df.head(args.top_n).to_csv(args.output, sep="\t", index=False)
print(f"Wrote top {args.top_n} of {len(df)} rows to {args.output}")
