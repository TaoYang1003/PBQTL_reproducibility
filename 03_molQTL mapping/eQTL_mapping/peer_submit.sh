#!/bin/bash

source /disk221/software/miniconda3/bin/activate /disk221/software/miniconda3/envs/peer

file_counts=$1 # Counts file. Row is gene, column is sample; rowname is gene id, colname is sample id
file_tpm=$2 # TPM file. Row is gene, column is sample; rowname is gene id, colname is sample id
tss_annot_file='/disk222/yupf/RNA-seq/prepare_eQTL/Sscrofa11.1.108.tss'
vcf=$3 # Input data for genotype PCA. genotype data from imputation (VCF format)
tis=$4
out=$5

echo "Script name: $0"
echo "file_counts: $file_counts"
echo "file_tpm: $file_tpm"
echo "tss_annot_file: /disk222/yupf/RNA-seq/prepare_eQTL/Sscrofa11.1.108.tss"
echo "vcf: $vcf"
echo "tis: $tis"
echo "outdir: $out"



Rscript peer.r $file_counts $file_tpm $tss_annot_file $vcf $tis $out