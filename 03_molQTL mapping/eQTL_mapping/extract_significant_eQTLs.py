import pandas as pd
import gzip
import argparse
from tqdm import tqdm
import os

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='extract eQTL pipeline')
    parser.add_argument('--egene','-e',type=str, default='/disk227/yupf/ZZ_FAANG/05_EQTL/qtl/tensorQTL_perm/FAANG/FAANGegene.txt')
    parser.add_argument('--nominal','-n',type=str, default='/disk227/yupf/ZZ_FAANG/05_EQTL/qtl/tensorQTL_nominal/FAANG')# fastq path
    parser.add_argument('--outdir','-o',type=str, default='/disk227/yupf/ZZ_FAANG/05_EQTL/qtl/tensorQTL_perm/FAANG')# outdir path
    parser.add_argument('--study','-s',type=str, default='FAANG')
    args = parser.parse_args()
# global variables
file_cis_qtl_fdr = args.egene
nominal_dir = args.nominal
output_dir = args.outdir
study_name = args.study
# file_cis_qtl_fdr = "/disk222/yupf/RNA-seq/SNPcalling/beagle/funngdata/funng/funng_egene.txt"
# nominal_dir = "/disk222/yupf/RNA-seq/SNPcalling/beagle/funngdata/funng"
# output_dir = "/disk222/yupf/RNA-seq/SNPcalling/beagle/funngdata/funng"
# study_name = "funng_"

def gogogo(file_cis_qtl_fdr, nominal_dir, output_dir, study_name):
    os.makedirs(output_dir,exist_ok=True)
    pval_threshold = pd.read_csv(file_cis_qtl_fdr, sep='\t')
    dataSig = pd.DataFrame(columns=['phenotype_id', 'variant_id', 'start_distance', 'af', 'ma_samples', 'ma_count', 'pval_nominal', 'slope', 'slope_se'])

    for CHR in range(1, 19):
        print(CHR)
        file_path = f"{nominal_dir}/{study_name}.cis_qtl_pairs.{CHR}.parquet"
        eqtls_lr = pd.read_parquet(file_path)

        eqtls_lr = eqtls_lr[eqtls_lr['phenotype_id'].isin(pval_threshold['phenotype_id'])]
        eqtls_lr = eqtls_lr[~eqtls_lr['pval_nominal'].isnull()]

        genes = eqtls_lr['phenotype_id'].unique()
        dataSig_tmp = pd.DataFrame(columns=['phenotype_id', 'variant_id', 'start_distance', 'af', 'ma_samples', 'ma_count', 'pval_nominal', 'slope', 'slope_se'])

        for gene in tqdm(genes, desc="Processing genes"):
            eqtls_gene = eqtls_lr[eqtls_lr['phenotype_id'] == gene]
            infogene = pval_threshold[pval_threshold['phenotype_id'] == gene]
            if infogene['is_eGene'].values[0] == True:
                p_cutoff = infogene['pval_nominal_threshold'].values[0]
                idx_eSNP = eqtls_gene['pval_nominal'] < p_cutoff
                if idx_eSNP.sum() > 0:
                    dataSig_tmp = pd.concat([dataSig_tmp, eqtls_gene[idx_eSNP]])

        dataSig = pd.concat([dataSig, dataSig_tmp])

    dataSig.to_csv(f"{output_dir}/{study_name}.cis_qtl_pairs.significant.txt", sep='\t', index=False)
    with open(f"{output_dir}/{study_name}.cis_qtl_pairs.significant.txt", 'rb') as f_in:
        with gzip.open(f"{output_dir}/{study_name}.cis_qtl_pairs.significant.txt.gz", 'wb') as f_out:
            f_out.writelines(f_in)

gogogo(file_cis_qtl_fdr, nominal_dir, output_dir, study_name)