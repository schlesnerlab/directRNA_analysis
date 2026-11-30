#!/usr/bin/env python3
"""
Gene-level differential modification analysis with a beta-binomial GLM (thesis Section 2.4.6;
Table 18).

For each gene of protein_coding_genes_with_strand.bed and each replicate, the modified calls
(N_mod) and the valid coverage (score) of all positions of the filtered pileup BED files
(*filtered*, Snakefile_modification) on the same strand within the gene are summed. Per gene and
KO, the counts of the four control and four KO replicates are fitted with a beta-binomial
regression, logit(mu) = b0 + b1 * condition, by maximum likelihood (L-BFGS-B); the condition effect
is tested with a likelihood-ratio test (chi-squared, 1 df). P-values are BH-adjusted across genes
per KO.

Output columns per gene: per-replicate modification rates (ctl, fmr1, fxr1, fxr2), p_value_<KO>,
corrected_p_value_<KO> (BH), bb_or_<KO> (odds ratio) and bb_diff_<KO> (mu_KO - mu_ctl). The rows
are sorted by the product of the three corrected P-values.

Usage (modification codes: a = m6A, m = 5mC, 17596 = inosine, 17802 = pseudouridine;
the output prefix ends with "/"):
  python scripts/modification_gene_GLM.py $ONT_PROJECT_DIR/dorado_modification/modification_pileup_beds_with_threshold \
      a,m,17596,17802 $ONT_PROJECT_DIR/final_output/mod/mod_genes_GLM/
Output: <prefix><modification>_modification_results.tsv
"""
import pandas as pd
import numpy as np
from pathlib import Path
import argparse
import pyranges as pr

# For BH correction
import statsmodels.stats.multitest as smm

# Beta-binomial regression pieces
from scipy.special import expit, betaln, gammaln
from scipy.optimize import minimize
from scipy.stats import chi2
import os

PROJECT_DIR = os.environ["ONT_PROJECT_DIR"]  # data and results of the ONT analysis (see config.sh)


EPS = 1e-9                 # floor for probabilities
MIN_KAPPA = 1e-1           # lower bound on dispersion
MAX_KAPPA = 1e5            # upper bound on dispersion
BIG_PENALTY = 1e300        # large finite value instead of inf

# ---------------------------
# Parsing & IO
# ---------------------------

def parse_arguments():
    parser = argparse.ArgumentParser(formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('bed_dir', type=str, help='Path to the input bed directory.')
    parser.add_argument('modification_to_be_analyzed', type=str, help='Comma-separated modification codes to analyze.')
    parser.add_argument('output_file', type=str, help='Prefix/path for the output files.')
    return parser.parse_args()

def load_data(file_path):
    # Expect tab-separated with columns including at least:
    # chrom/start/end/mod BC/score/strand/N_mod (others are ignored)
    df = pd.read_csv(file_path, sep='\t')
    # Normalize column names expected downstream
    df.rename(columns={'chrom': 'Chromosome', 'start': 'Start', 'end': 'End'}, inplace=True)
    # Types
    df['mod BC'] = df['mod BC'].astype(str)
    df['score'] = df['score'].astype(int)
    df['N_mod'] = df['N_mod'].astype(int)
    return df

def load_reference_file(reference_file):
    return pd.read_csv(reference_file, sep='\t',
                       header=None, names=['Chromosome', 'Start', 'End', 'gene', 'strand'])

# ---------------------------
# Genomic aggregation helpers
# ---------------------------

def calculate_percent_mod_per_file(sample_df, reference_df, modifications, ncbi_to_chr):
    """
    Returns: dict[gene][mod] -> percent (float in [0,1] or NaN)
    """
    # Ensure integer coords
    sample_df = sample_df.copy()
    reference_df = reference_df.copy()
    sample_df['Start'] = sample_df['Start'].astype(int)
    sample_df['End'] = sample_df['End'].astype(int)
    reference_df['Start'] = reference_df['Start'].astype(int)
    reference_df['End'] = reference_df['End'].astype(int)

    # Map NCBI -> chr
    sample_df['Chromosome'] = sample_df['Chromosome'].map(ncbi_to_chr)

    sample_pr = pr.PyRanges(sample_df[['Chromosome', 'Start', 'End', 'mod BC', 'score', 'N_mod', 'strand']])
    reference_pr = pr.PyRanges(reference_df[['Chromosome', 'Start', 'End', 'gene', 'strand']])

    overlaps = sample_pr.join(reference_pr).df

    # Same strand only
    if 'strand_b' in overlaps.columns:
        overlaps = overlaps[overlaps['strand'] == overlaps['strand_b']]

    # Init
    percent_mod_data = {gene: {mod: np.nan for mod in modifications} for gene in reference_df['gene'].unique()}

    # Group and compute percent
    grouped = overlaps.groupby(['gene', 'mod BC'])
    for (gene_ref, mod), g in grouped:
        if mod in modifications:
            score_sum = g['score'].sum()
            nmod_sum = g['N_mod'].sum()
            percent = nmod_sum / score_sum if score_sum > 0 else np.nan
            percent_mod_data[gene_ref][mod] = percent

    return percent_mod_data

def calculate_counts_per_file(sample_df, reference_df, modifications, ncbi_to_chr):
    """
    Returns: dict[gene][mod] -> (N_mod_sum, total_sum) with NaN if no coverage
    """
    sample_df = sample_df.copy()
    reference_df = reference_df.copy()
    sample_df['Start'] = sample_df['Start'].astype(int)
    sample_df['End'] = sample_df['End'].astype(int)
    reference_df['Start'] = reference_df['Start'].astype(int)
    reference_df['End'] = reference_df['End'].astype(int)

    sample_df['Chromosome'] = sample_df['Chromosome'].map(ncbi_to_chr)

    sample_pr = pr.PyRanges(sample_df[['Chromosome', 'Start', 'End', 'mod BC', 'score', 'N_mod', 'strand']])
    reference_pr = pr.PyRanges(reference_df[['Chromosome', 'Start', 'End', 'gene', 'strand']])

    overlaps = sample_pr.join(reference_pr).df

    if 'strand_b' in overlaps.columns:
        overlaps = overlaps[overlaps['strand'] == overlaps['strand_b']]

    # Init counts
    counts_data = {gene: {mod: (np.nan, np.nan) for mod in modifications} for gene in reference_df['gene'].unique()}

    grouped = overlaps.groupby(['gene', 'mod BC'])
    for (gene_ref, mod), g in grouped:
        if mod in modifications:
            score_sum = int(g['score'].sum())
            nmod_sum = int(g['N_mod'].sum())
            if score_sum > 0:
                counts_data[gene_ref][mod] = (nmod_sum, score_sum)
            else:
                counts_data[gene_ref][mod] = (np.nan, np.nan)

    return counts_data

def create_condition_rate_df(reference_df, modifications, files, ncbi_to_chr):
    """
    Returns a wide DF:
      gene | mod1 [list of 4 rates] | mod2 [list of 4 rates] | ...
    """
    condition_data = {gene: {mod: [] for mod in modifications} for gene in reference_df['gene'].unique()}
    for file in files:
        df = load_data(file)
        percent_mod = calculate_percent_mod_per_file(df, reference_df, modifications, ncbi_to_chr)
        for gene, md in percent_mod.items():
            for mod in modifications:
                condition_data[gene][mod].append(md[mod])
    return pd.DataFrame.from_dict(condition_data, orient='index').reset_index().rename(columns={'index': 'gene'})

def create_condition_counts_df(reference_df, modifications, files, ncbi_to_chr):
    """
    Returns a wide DF:
      gene | mod1 [list of 4 tuples (y, n)] | mod2 [...]
    """
    condition_counts = {gene: {mod: [] for mod in modifications} for gene in reference_df['gene'].unique()}
    for file in files:
        df = load_data(file)
        counts_mod = calculate_counts_per_file(df, reference_df, modifications, ncbi_to_chr)
        for gene, md in counts_mod.items():
            for mod in modifications:
                condition_counts[gene][mod].append(md[mod])
    return pd.DataFrame.from_dict(condition_counts, orient='index').reset_index().rename(columns={'index': 'gene'})

# ---------------------------
# Beta-binomial regression per gene (2-group)
# ---------------------------

def _logit(p):
    # robust logit
    p = np.clip(p, EPS, 1.0 - EPS)
    return np.log(p) - np.log1p(-p)

def _inv_logit(eta):
    # numerically stable sigmoid
    return expit(eta)

def _bb_logpmf(y, n, alpha, beta):
    """log PMF of BetaBinomial(y | n, alpha, beta) with eps floors."""
    # Floors prevent betaln(0,.) and similar invalid calls
    alpha = np.clip(alpha, EPS, None)
    beta  = np.clip(beta,  EPS, None)
    # log C(n, y) + [ln B(y+α, n−y+β) − ln B(α, β)]
    return (gammaln(n + 1.0) - gammaln(y + 1.0) - gammaln(n - y + 1.0)
            + betaln(y + alpha, n - y + beta) - betaln(alpha, beta))

def _neg_ll_bb_glm(params, y, n, X, has_beta1=True):
    """
    params:
      if has_beta1: [beta0, beta1, log_kappa]
      else:         [beta0, log_kappa]
    kappa > 0; alpha = mu*kappa, beta = (1-mu)*kappa
    """
    if has_beta1:
        beta0, beta1, log_kappa = params
        eta = beta0 + beta1 * X[:, 1]         # X is [intercept, condition]
    else:
        beta0, log_kappa = params
        eta = beta0 + 0.0 * X[:, 1]

    mu = _inv_logit(eta)
    mu = np.clip(mu, EPS, 1.0 - EPS)

    # Enforce kappa bounds inside objective too (keeps numdiff stable)
    kappa = np.exp(log_kappa)
    kappa = np.clip(kappa, MIN_KAPPA, MAX_KAPPA)

    alpha = mu * kappa
    beta  = (1.0 - mu) * kappa

    # keep only valid count rows
    mask = np.isfinite(y) & np.isfinite(n) & (n > 0) & (y >= 0) & (y <= n)
    if not np.any(mask):
        return BIG_PENALTY

    yv, nv, av, bv = y[mask], n[mask], alpha[mask], beta[mask]
    ll_vec = _bb_logpmf(yv, nv, av, bv)

    if not np.all(np.isfinite(ll_vec)):
        return BIG_PENALTY

    return -np.sum(ll_vec)

def fit_beta_binomial_lrt(y, n, cond):
    """
    y: array successes
    n: array totals
    cond: array in {0,1}
    Returns dict with: pval, beta1, diff (mu1-mu0), oratio (odds ratio), ll_full, ll_red
    """
    y = np.asarray(y, dtype=float)
    n = np.asarray(n, dtype=float)
    cond = np.asarray(cond, dtype=float)

    # design X: [1, cond]
    X = np.column_stack([np.ones_like(cond), cond])

    # valid rows
    mask = np.isfinite(y) & np.isfinite(n) & (n > 0) & (y >= 0) & (y <= n)
    yv, nv, Xv = y[mask], n[mask], X[mask]
    if yv.size == 0 or np.unique(Xv[:, 1]).size < 2:
        return dict(pval=np.nan, beta1=np.nan, diff=np.nan, oratio=np.nan,
                    ll_full=np.nan, ll_red=np.nan)

    # Initial values
    overall_p = np.clip(yv.sum() / nv.sum(), 1e-6, 1 - 1e-6)
    beta0_start = _logit(overall_p)

    m0 = (Xv[:, 1] == 0)
    m1 = ~m0
    p0 = np.clip((yv[m0].sum() / nv[m0].sum()) if nv[m0].sum() > 0 else overall_p, 1e-6, 1 - 1e-6)
    p1 = np.clip((yv[m1].sum() / nv[m1].sum()) if nv[m1].sum() > 0 else overall_p, 1e-6, 1 - 1e-6)
    beta1_start = _logit(p1) - _logit(p0)

    log_kappa_start = np.log(50.0)  # moderate overdispersion

    # Bounds: beta0, beta1 unbounded; log_kappa in [log(MIN_KAPPA), log(MAX_KAPPA)]
    bnds_red  = [(None, None), (np.log(MIN_KAPPA), np.log(MAX_KAPPA))]
    bnds_full = [(None, None), (None, None), (np.log(MIN_KAPPA), np.log(MAX_KAPPA))]

    # Reduced model (no condition effect)
    res_red = minimize(
        _neg_ll_bb_glm, x0=np.array([beta0_start, log_kappa_start]),
        args=(yv, nv, Xv, False), method='L-BFGS-B',
        bounds=bnds_red, options=dict(maxiter=500, ftol=1e-9)
    )

    if not res_red.success:
        res_red = minimize(
            _neg_ll_bb_glm, x0=np.array([0.0, np.log(10.0)]),
            args=(yv, nv, Xv, False), method='L-BFGS-B',
            bounds=bnds_red, options=dict(maxiter=500, ftol=1e-9)
        )

    # Full model (with condition effect)
    res_full = minimize(
        _neg_ll_bb_glm, x0=np.array([beta0_start, beta1_start, log_kappa_start]),
        args=(yv, nv, Xv, True), method='L-BFGS-B',
        bounds=bnds_full, options=dict(maxiter=800, ftol=1e-9)
    )

    if not res_full.success:
        for alt in [(0.0, 0.0, np.log(10.0)),
                    (beta0_start, 0.0, np.log(5.0)),
                    (beta0_start, beta1_start, np.log(5.0))]:
            res_full2 = minimize(
                _neg_ll_bb_glm, x0=np.array(alt),
                args=(yv, nv, Xv, True), method='L-BFGS-B',
                bounds=bnds_full, options=dict(maxiter=800, ftol=1e-9)
            )
            if res_full2.success and res_full2.fun <= res_full.fun:
                res_full = res_full2

    if (not res_red.success) or (not res_full.success):
        return dict(pval=np.nan, beta1=np.nan, diff=np.nan, oratio=np.nan,
                    ll_full=np.nan, ll_red=np.nan)

    ll_red  = -res_red.fun
    ll_full = -res_full.fun

    # Guard: numerical jitter can make ll_full < ll_red very slightly
    stat = max(0.0, 2.0 * (ll_full - ll_red))
    pval = chi2.sf(stat, df=1)

    beta0_hat, beta1_hat = res_full.x[0], res_full.x[1]
    mu0 = _inv_logit(beta0_hat)
    mu1 = _inv_logit(beta0_hat + beta1_hat)
    diff = float(mu1 - mu0)
    oratio = float(np.exp(beta1_hat))

    return dict(pval=float(pval), beta1=float(beta1_hat), diff=diff, oratio=oratio,
                ll_full=float(ll_full), ll_red=float(ll_red))

# ---------------------------
# Multiple testing helper
# ---------------------------

def fdr_bh(p_values):
    p_values = np.array(p_values, dtype=float)
    valid = np.isfinite(p_values)
    adj = np.full_like(p_values, np.nan, dtype=float)
    if valid.sum() > 0:
        adj_valid = smm.multipletests(p_values[valid], alpha=0.05, method='fdr_bh')[1]
        adj[valid] = adj_valid
    return adj

# ---------------------------
# Main
# ---------------------------

if __name__ == "__main__":
    args = parse_arguments()

    dir_path = Path(args.bed_dir)
    bed_files = [str(entry) for entry in dir_path.iterdir() if 'filtered' in entry.name]

    ctl_files  = [f for f in bed_files if 'ctl'  in f]
    fmr1_files = [f for f in bed_files if 'fmr1' in f]
    fxr1_files = [f for f in bed_files if 'fxr1' in f]
    fxr2_files = [f for f in bed_files if 'fxr2' in f]

    modifications = args.modification_to_be_analyzed.split(',')
    output_file_path = args.output_file

    # Gene annotation with strand (add_strand_to_genes_bed.py)
    reference_file = os.path.join(PROJECT_DIR, 'protein_coding_genes_with_strand.bed')
    reference_df = load_reference_file(reference_file)

    # Mapping of NCBI sequence names to UCSC chr IDs
    ncbi_to_chr = {
        'NC_000001.11': 'chr1',  'NC_000002.12': 'chr2',  'NC_000003.12': 'chr3',
        'NC_000004.12': 'chr4',  'NC_000005.10': 'chr5',  'NC_000006.12': 'chr6',
        'NC_000007.14': 'chr7',  'NC_000008.11': 'chr8',  'NC_000009.12': 'chr9',
        'NC_000010.11': 'chr10', 'NC_000011.10': 'chr11', 'NC_000012.12': 'chr12',
        'NC_000013.11': 'chr13', 'NC_000014.9':  'chr14', 'NC_000015.10': 'chr15',
        'NC_000016.10': 'chr16', 'NC_000017.11': 'chr17', 'NC_000018.10': 'chr18',
        'NC_000019.10': 'chr19', 'NC_000020.11': 'chr20', 'NC_000021.9':  'chr21',
        'NC_000022.11': 'chr22', 'NC_000023.11': 'chrX',  'NC_000024.10': 'chrY',
        'NC_012920.1':  'chrM'
    }

    # Per-replicate modification rates
    ctl_df  = create_condition_rate_df(reference_df, modifications, ctl_files,  ncbi_to_chr)
    fmr1_df = create_condition_rate_df(reference_df, modifications, fmr1_files, ncbi_to_chr)
    fxr1_df = create_condition_rate_df(reference_df, modifications, fxr1_files, ncbi_to_chr)
    fxr2_df = create_condition_rate_df(reference_df, modifications, fxr2_files, ncbi_to_chr)

    # Build counts tables for beta-binomial GLM
    ctl_counts_df  = create_condition_counts_df(reference_df, modifications, ctl_files,  ncbi_to_chr)
    fmr1_counts_df = create_condition_counts_df(reference_df, modifications, fmr1_files, ncbi_to_chr)
    fxr1_counts_df = create_condition_counts_df(reference_df, modifications, fxr1_files, ncbi_to_chr)
    fxr2_counts_df = create_condition_counts_df(reference_df, modifications, fxr2_files, ncbi_to_chr)

    # Per-modification analysis
    for mod in modifications:
        genes = ctl_df['gene']

        p_FMR1, p_FXR1, p_FXR2 = [], [], []
        or_FMR1, or_FXR1, or_FXR2 = [], [], []
        diff_FMR1, diff_FXR1, diff_FXR2 = [], [], []

        for gene in genes:
            # Extract per-replicate (y, n) for each condition
            ctl_counts = ctl_counts_df.loc[ctl_counts_df['gene'] == gene, mod].values[0]
            fmr1_counts = fmr1_counts_df.loc[fmr1_counts_df['gene'] == gene, mod].values[0]
            fxr1_counts = fxr1_counts_df.loc[fxr1_counts_df['gene'] == gene, mod].values[0]
            fxr2_counts = fxr2_counts_df.loc[fxr2_counts_df['gene'] == gene, mod].values[0]

            def run_test(a_counts, b_counts):
                # Expect lists of 4 tuples (y, n); handle NaNs/zeros inside fit
                if not (isinstance(a_counts, list) and isinstance(b_counts, list) and
                        len(a_counts) == 4 and len(b_counts) == 4):
                    return np.nan, np.nan, np.nan
                # Build vectors
                y = []
                n = []
                c = []
                for t in a_counts:
                    ya, na = t
                    y.append(ya); n.append(na); c.append(0)
                for t in b_counts:
                    yb, nb = t
                    y.append(yb); n.append(nb); c.append(1)
                y = np.array(y, dtype=float)
                n = np.array(n, dtype=float)
                c = np.array(c, dtype=float)

                res = fit_beta_binomial_lrt(y, n, c)
                return res['pval'], res['oratio'], res['diff']

            p1, or1, d1 = run_test(ctl_counts, fmr1_counts)
            p2, or2, d2 = run_test(ctl_counts, fxr1_counts)
            p3, or3, d3 = run_test(ctl_counts, fxr2_counts)

            p_FMR1.append(p1); p_FXR1.append(p2); p_FXR2.append(p3)
            or_FMR1.append(or1); or_FXR1.append(or2); or_FXR2.append(or3)
            diff_FMR1.append(d1); diff_FXR1.append(d2); diff_FXR2.append(d3)

        # FDR correction
        q_FMR1 = fdr_bh(p_FMR1)
        q_FXR1 = fdr_bh(p_FXR1)
        q_FXR2 = fdr_bh(p_FXR2)

        # Assemble output
        temp_ctl  = ctl_df[['gene', mod]].rename(columns={mod: 'ctl'})
        temp_fmr1 = fmr1_df[['gene', mod]].rename(columns={mod: 'fmr1'})
        temp_fxr1 = fxr1_df[['gene', mod]].rename(columns={mod: 'fxr1'})
        temp_fxr2 = fxr2_df[['gene', mod]].rename(columns={mod: 'fxr2'})

        df_mod = temp_ctl.merge(temp_fmr1, on='gene') \
                         .merge(temp_fxr1, on='gene') \
                         .merge(temp_fxr2, on='gene')

        df_mod['p_value_FMR1'] = p_FMR1
        df_mod['p_value_FXR1'] = p_FXR1
        df_mod['p_value_FXR2'] = p_FXR2

        df_mod['corrected_p_value_FMR1'] = q_FMR1
        df_mod['corrected_p_value_FXR1'] = q_FXR1
        df_mod['corrected_p_value_FXR2'] = q_FXR2

        # Effect sizes
        df_mod['bb_or_FMR1'] = or_FMR1
        df_mod['bb_or_FXR1'] = or_FXR1
        df_mod['bb_or_FXR2'] = or_FXR2

        df_mod['bb_diff_FMR1'] = diff_FMR1  # μ_KO − μ_CTL on probability scale
        df_mod['bb_diff_FXR1'] = diff_FXR1
        df_mod['bb_diff_FXR2'] = diff_FXR2

        # Sort by the product of the corrected P-values (ranking only)
        df_mod['p_values_multiplied'] = (
            df_mod['corrected_p_value_FMR1'] *
            df_mod['corrected_p_value_FXR1'] *
            df_mod['corrected_p_value_FXR2']
        )
        df_mod.sort_values(by='p_values_multiplied', ascending=True, inplace=True)
        df_mod.drop(columns=['p_values_multiplied'], inplace=True)

        # Output file name per modification
        if mod == '17596':
            out = f'{output_file_path}Inosine_modification_results.tsv'
        elif mod == '17802':
            out = f'{output_file_path}Pseudouridine_modification_results.tsv'
        elif mod == 'a':
            out = f'{output_file_path}m6A_modification_results.tsv'
        elif mod == 'm':
            out = f'{output_file_path}5mC_modification_results.tsv'
        else:
            out = f'{output_file_path}{mod}_modification_results.tsv'

        df_mod.to_csv(out, index=False, sep='\t')
