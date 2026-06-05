### permutation
import pandas as pd
import os
import torch
import tensorqtl
from tensorqtl import genotypeio, cis, trans, post
import argparse
from tqdm import tqdm

os.environ["CUDA_VISIBLE_DEVICES"] = "0,1"
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
print(f"torch: {torch.__version__} (CUDA {torch.version.cuda}), device: {device}")
print(f"pandas {pd.__version__}")

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='tensorqtl pipeline')
    parser.add_argument('--wpath','-p',type=str, default='./')
    parser.add_argument('--geno','-g',type=str, default='./')
    parser.add_argument('--tis','-t',type=str, default='./')
    args = parser.parse_args()

    wpath=args.wpath
    tis=args.tis
    geno=args.geno
    
    ##########################################permutation################################################
    # define paths to data
    # Expresson levels (Inverse nominal transformed TMM)
    expression_bed=f"{wpath}/cov/bed/{tis}.expr_tmm_inv.bed.gz"
    # Covariates can be provided as a tab-delimited text file (covariates x samples) or dataframe (samples x covariates), with row and column headers.
    covariates_file=f'{wpath}/cov/covar/{tis}.covariates.txt'
    # Genotypes must be in PLINK format. Minor allele frequencies >=0.05; with the minor allele observed in at least 6 samples.
    plink_prefix_path=f"{geno}{tis}"
    # output path
    prefix=f"{wpath}/qtl/tensorQTL_perm/{tis}/{tis}"
    os.makedirs(f'{wpath}/qtl/tensorQTL_perm/{tis}',exist_ok=True)
    covariates_df = pd.read_csv(covariates_file, sep='\t', index_col=0)
    file_path = f'{wpath}/cov/bed/{tis}.expr_tmm_inv.bed.gz'
    exp = pd.read_csv(file_path, compression='gzip', sep='\t')
    covariates_df[exp.iloc[:,4:].columns].to_csv(covariates_file,sep='\t')
    os.system(f'python3 -m tensorqtl {plink_prefix_path} {expression_bed} {prefix} \
        --covariates {covariates_file} \
        --mode cis')
    #############################################nominal##################################################
    prefix=f"{wpath}/qtl/tensorQTL_nominal/{tis}/{tis}"
    os.makedirs(f'{wpath}/qtl/tensorQTL_nominal/{tis}',exist_ok=True)
    # load phenotypes and covariates
    phenotype_df, phenotype_pos_df = tensorqtl.read_phenotype_bed(expression_bed)
    covariates_df = pd.read_csv(covariates_file, sep='\t', index_col=0)[phenotype_df.columns].T
    pr = genotypeio.PlinkReader(plink_prefix_path)
    # load genotypes and variants into data frames
    genotype_df = pr.load_genotypes()
    variant_df = pr.bim.set_index('snp')[['chrom', 'pos']]
    cis.map_nominal(genotype_df, variant_df, 
                phenotype_df, 
                phenotype_pos_df,
                prefix, covariates_df)
    #############################################independent##################################################
    prefix=f"{wpath}/qtl/tensorQTL_independent/{tis}/{tis}"
    os.makedirs(f'{wpath}/qtl/tensorQTL_independent/{tis}',exist_ok=True)        
    os.system(f'python3 -m tensorqtl {plink_prefix_path} {expression_bed} {prefix} \
            --covariates {covariates_file} \
            --cis_output {wpath}/qtl/tensorQTL_perm/{tis}/{tis}.cis_qtl.txt.gz \
            --mode cis_independent')