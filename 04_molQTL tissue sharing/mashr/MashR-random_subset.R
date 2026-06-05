#!/BIGDATA2/scau_hzhang_1/software/microsoft-r-open/microsoft-r-open-MRO4.0.2-X11/bin/Rscript
library(data.table)
"%&%" = function(a,b) paste0(a,b)

ARGS <- commandArgs(trailingOnly = TRUE)
dir_output = ARGS[1]
subset_size = as.numeric(ARGS[2])

DF_all_pairs = list()
for (CHR in 1:18){
    message(CHR)
    tmp = fread(dir_output %&% "/nominal_pairs_Chr" %&% CHR %&% ".MashR_input.txt.gz", sep="\t", nThread=20)
    colnames(tmp) = gsub("_Chr(.)*.nominal_pairs_zval", "", colnames(tmp))
    DF_all_pairs[[CHR]] = tmp
}

# 合并所有数据，并自动补全列（缺失的组织用 NA 补齐）
DF_all_pairs_dt = rbindlist(DF_all_pairs, fill=TRUE)
if (nrow(DF_all_pairs_dt) < subset_size){
    print("# of rows: " %&% nrow(DF_all_pairs_dt))
    random_subset = DF_all_pairs_dt
} else {
    set.seed(9823)
    random_subset = DF_all_pairs_dt[floor(seq(1, nrow(DF_all_pairs_dt), length.out=subset_size)),]
}
saveRDS(random_subset, dir_output %&% "/MashR.random_subset.RDS")

cat("Done\n")

#nohup Rscript "/disk213/yangtao/eQTL/Tissue_share/NEW/MJ_molQTL/MashR-random_subset.R" "/disk213/yangtao/eQTL/Tissue_share/NEW/MJ_molQTL/sQTL/random_pairs/" 1000000 > /disk213/yangtao/eQTL/Tissue_share/NEW/MJ_molQTL/sQTL/random_pairs/set.log 2>&1 &