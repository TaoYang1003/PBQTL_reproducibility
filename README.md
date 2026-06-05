# PBQTL_reproducibility

This repository contains the code that was used for the PBQTL project.

## Reproduce

You can find the main code used in the PBQTL project in the scripts of this repository. We subdivided the scripts into eight main categories:

| Folder | Content |
| --- | --- |
| `01_WGS data processing` | SNP and structural variant calling, genotype filtering, imputation, and preparation of variant sets for downstream analyses |
| `02_RNA-seq data processing` | RNA-seq expression quantification, normalization, gene expression matrix generation, and splicing phenotype processing |
| `03_molQTL mapping` | cis-eQTL, cis-sQTL, cell-type interaction QTL mapping, covariate preparation, and covariance matrix generation |
| `04_molQTL tissue sharing` | Molecular QTL tissue-sharing analyses using mashr and related cross-tissue models |
| `05_effect_size_eQTL` | Allelic fold-change and eQTL effect-size estimation |
| `06_validation` | Validation analyses, including ASE, linear mixed model-based checks, and OmiGA-related analyses |
| `07_GWAS colocalization` | Colocalization analyses between GWAS signals and molecular QTLs, including gene-level coloc summaries |
| `08_Comparative_analysis` | Comparative genomic analyses, including coordinate liftover and cross-reference preparation |

## Notes

Large raw data files and intermediate analysis outputs are not included in this repository. Scripts may require users to modify input and output paths according to their local computing environment.

