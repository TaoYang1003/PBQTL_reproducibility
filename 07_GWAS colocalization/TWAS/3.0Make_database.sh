#!/bin/bash
Tissues=("O_lobe" "F_lobe" "T_lobe" "P_lobe" "c_medulla" "c_cortex" "M_phalon" "lamus" "campus" "nucleus" "e_cerebri" "c_striatum")

# Make the database
for tissue in ${Tissues[*]}
do
# Merge the result files of 2.Build_models_parallel_RUN.R------------
  bash "/disk213/yangtao/GWAS_eQTL_association/TWAS/TWAS_application2.0/3.1combined.sh" ${tissue}
# Build the model DB files for each tissue------------
  Rscript "/disk213/yangtao/GWAS_eQTL_association/TWAS/TWAS_application2.0/3.2create_filter_db.R" ${tissue}
done

# Combine and compress covariate files for all chromosomes of each tissue model----------------
bash "/disk213/yangtao/GWAS_eQTL_association/TWAS/TWAS_application2.0/3.3make_allchr_covariances_gz.sh"

# source /disk221/software/miniconda3/bin/activate /disk221/software/miniconda3/envs/labBase
# bash 3.0Make_database.sh