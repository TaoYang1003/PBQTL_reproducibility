import pandas as pd
import gzip
import argparse
from tqdm import tqdm
import os
from multiprocessing import Pool

def process_chromosome(args):
    CHR, file_cis_qtl_fdr, nominal_dir, study_name = args
    print(f"Processing chromosome {CHR}")
    pval_threshold = pd.read_csv(file_cis_qtl_fdr, sep='\t')
    file_path = f"{nominal_dir}/{study_name}.cis_qtl_pairs.{CHR}.parquet"
    eqtls_lr = pd.read_parquet(file_path)

    eqtls_lr = eqtls_lr[eqtls_lr['phenotype_id'].isin(pval_threshold['phenotype_id'])]
    eqtls_lr = eqtls_lr[~eqtls_lr['pval_nominal'].isnull()]

    genes = eqtls_lr['phenotype_id'].unique()
    dataSig_tmp = pd.DataFrame(columns=['phenotype_id', 'variant_id', 'start_distance', 'af', 'ma_samples', 'ma_count', 'pval_nominal', 'slope', 'slope_se'])

    for gene in tqdm(genes, desc=f"Processing genes for chromosome {CHR}"):
        eqtls_gene = eqtls_lr[eqtls_lr['phenotype_id'] == gene]
        infogene = pval_threshold[pval_threshold['phenotype_id'] == gene]
        if infogene['is_eGene'].values[0] == True:
            p_cutoff = infogene['pval_nominal_threshold'].values[0]
            idx_eSNP = eqtls_gene['pval_nominal'] < p_cutoff
            if idx_eSNP.sum() > 0:
                dataSig_tmp = pd.concat([dataSig_tmp, eqtls_gene[idx_eSNP]])

    return dataSig_tmp

def gogogo(file_cis_qtl_fdr, nominal_dir, output_dir, study_name):
    os.makedirs(output_dir, exist_ok=True)

    # Prepare arguments for multiprocessing
    args_list = [(CHR, file_cis_qtl_fdr, nominal_dir, study_name) for CHR in range(1, 19)]

    # Use multiprocessing to process chromosomes in parallel
    with Pool(processes=18) as pool:
        results = pool.map(process_chromosome, args_list)

    # Combine results from all chromosomes
    dataSig = pd.concat(results)

    # Save the combined results to a file
    output_file = f"{output_dir}/{study_name}.cis_qtl_pairs.significant.txt"
    dataSig.to_csv(output_file, sep='\t', index=False)

    # Compress the output file
    with open(output_file, 'rb') as f_in:
        with gzip.open(f"{output_file}.gz", 'wb') as f_out:
            f_out.writelines(f_in)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='extract eQTL pipeline')
    parser.add_argument('--egene', '-e', type=str, default='/disk227/yupf/ZZ_FAANG/05_EQTL/qtl/tensorQTL_perm/FAANG/FAANGegene.txt')
    parser.add_argument('--nominal', '-n', type=str, default='/disk227/yupf/ZZ_FAANG/05_EQTL/qtl/tensorQTL_nominal/FAANG')
    parser.add_argument('--outdir', '-o', type=str, default='/disk227/yupf/ZZ_FAANG/05_EQTL/qtl/result')
    parser.add_argument('--study', '-s', type=str, default='FAANG')
    args = parser.parse_args()

    gogogo(args.egene, args.nominal, args.outdir, args.study)
