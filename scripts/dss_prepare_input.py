"""
DSS input files from the filtered modkit pileup BED files (thesis Section 2.4.6; Snakefile_modification).

For each modification code and BED file: 1-based positions, positions with at least
minimum_coverage_threshold reads, NCBI sequence names mapped to chromosome names (other sequences
dropped), columns chr, pos, N (valid coverage), X (modified calls), split by strand into
<out_prefix>_<modification>/<sample>_plus.bed and <sample>_minus.bed.

Usage:
  python scripts/dss_prepare_input.py <input_dir> <out_prefix> a,m,17596,17802 10
"""
import pandas as pd
import numpy as np
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import argparse
import itertools

def parse_arguments():
    """
    Parses command-line arguments.

    Returns:
        args: Parsed arguments.
    """
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    
    parser.add_argument('input_dir', type=str, help='Directory containing filtered calls.')
    parser.add_argument('out_prefix', type=str, help='Output folder prefix, combined with the modification name.')
    parser.add_argument('modifications', type=str, help='Comma separated list of modifications to be analyzed.')
    parser.add_argument('minimum_coverage_threshold', type=int, help='Min number of reads for a position to be retained')

    return parser.parse_args()




def process_file(file, modification, minimum_coverage_threshold, out_prefix): 
    if file.is_file():
        df = pd.read_csv(file, sep='\t', usecols=[0, 1, 3, 4, 5, 11])#, header=None, names=['chr', 'pos', 'mod_base_code','N','strand','X'])
        df.rename(columns={'chrom': 'chr','start' : 'pos','mod BC' : 'mod_base_code','score':'N','N_mod':'X'}, inplace=True)
        df['mod_base_code'].astype(str)
        # Change 0-based bed file coordinates to 1-based
        df['pos'] = df['pos'] + 1
        df = df[df['mod_base_code'] == modification]
        df.drop(columns=['mod_base_code'], inplace=True)

        # Keep positions with the minimum coverage
        df = df[(df['N'] >= minimum_coverage_threshold)]

        df['chr'] = df['chr'].map(ncbi_to_chr)
        df['chr'] = df['chr'].fillna(df['chr'])

        df.drop_duplicates(inplace=True)
        df = df[~df['chr'].isna()]

        if modification == '17596':
            real_modification = 'Inosine'
        elif modification == '17802':
            real_modification = 'Pseudouridine'
        elif modification == 'a':
            real_modification = 'm6A'
        elif modification == 'm':
            real_modification = '5mC'


        new_file_path = file.with_name(file.name).parent.parent / f"{out_prefix}_{real_modification}" / file.name
        if new_file_path.stem.endswith('_filtered'):
            new_stem = new_file_path.stem[:-len('_filtered')]
        else:
            new_stem = new_file_path.stem

        df_plus = df[df['strand'] == '+']
        df_minus = df[df['strand'] == '-']
        df_plus = df_plus.drop(columns=['strand'])
        df_minus = df_minus.drop(columns=['strand'])

        df_plus.to_csv(new_file_path.with_name(new_stem + '_plus.bed'), sep='\t', index=False)
        df_minus.to_csv(new_file_path.with_name(new_stem + '_minus.bed'), sep='\t', index=False)


if __name__ == '__main__':
    
    args = parse_arguments()

    modification_to_be_analyzed = args.modifications.split(',')
    minimum_coverage_threshold = args.minimum_coverage_threshold

    directory = Path(args.input_dir)
    new_folder_name = args.out_prefix

    files = list(directory.iterdir())

    # Mapping of NCBI sequence names to chromosome IDs
    ncbi_to_chr = {
        'NC_000001.11': 'chr1',
        'NC_000002.12': 'chr2',
        'NC_000003.12': 'chr3',
        'NC_000004.12': 'chr4',
        'NC_000005.10': 'chr5',
        'NC_000006.12': 'chr6',
        'NC_000007.14': 'chr7',
        'NC_000008.11': 'chr8',
        'NC_000009.12': 'chr9',
        'NC_000010.11': 'chr10',
        'NC_000011.10': 'chr11',
        'NC_000012.12': 'chr12',
        'NC_000013.11': 'chr13',
        'NC_000014.9':  'chr14',
        'NC_000015.10': 'chr15',
        'NC_000016.10': 'chr16',
        'NC_000017.11': 'chr17',
        'NC_000018.10': 'chr18',
        'NC_000019.10': 'chr19',
        'NC_000020.11': 'chr20',
        'NC_000021.9':  'chr21',
        'NC_000022.11': 'chr22',
        'NC_000023.11': 'chrX',
        'NC_000024.10': 'chrY',
        'NC_012920.1':  'chrM'   # Mitochondrial DNA
    }

    for modification in modification_to_be_analyzed:
        with ProcessPoolExecutor() as executor:
            # Use itertools to pass additional arguments to the function
            executor.map(process_file, files, itertools.repeat(modification), itertools.repeat(minimum_coverage_threshold), itertools.repeat(new_folder_name))

