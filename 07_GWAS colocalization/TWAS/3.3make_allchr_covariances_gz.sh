#!/bin/bash
Tissues=(
"O_lobe"
"F_lobe"
"T_lobe"
"P_lobe"
"c_medulla"
"c_cortex"
"H_physis"
"M_phalon"
"lamus"
"campus"
"nucleus"
"e_cerebri"
"c_striatum"
)
cd /disk213/yangtao/GWAS_eQTL_association/TWAS/TWAS_application2.0/

###Cycle submit task
for tissue in ${Tissues[*]}
do
	for ttt in "1" "2" "3" "4" "5" "6" "7" "8" "9" "10" "11" "12" "13" "14" "15" "16" "17" "18"
	do
		awk 'NR>1{print $0}' ./covariances/${tissue}/${tissue}_Model_training_chr${ttt}_covariances.txt >> ./covariances/${tissue}/chr.tmp #Remove column names and merge files
	done
	sed -i '1i\GENE RSID1 RSID2 VALUE' ./covariances/${tissue}/chr.tmp # Add column name
	gzip -c ./covariances/${tissue}/chr.tmp > ./covariances/${tissue}/${tissue}_Model_training_covariances.txt.gz
	rm ./covariances/${tissue}/chr.tmp #Delete temporary files
done
