#!/bin/bash

dir_nominal=${1}
dir_output=${2}
tis_i=${3}
CHR=${4}

# 创建输出目录（避免 mkdir 出错）
mkdir -p "${dir_output}"

# Example:O_lobe c_medulla c_cortex F_lobe H_physis T_lobe M_phalon e_cerebri P_lobe）例外 striatum lamus（例外） campus nucleus 例外
# nohup bash -c 'for CHR in {1..18}; do bash "/disk213/yangtao/eQTL/Tissue_share/NEW/sQTL_new/mashR2.2.sh" /disk201/yangtao/GB_version1/molQTL/L/exQTL/qtl/tensorQTL_nominal/L_new_panel/ "/disk213/yangtao/eQTL/Tissue_share/NEW/MJ_molQTL/exQTL/nominal_pairs/" 0 ${CHR}; done' > "/disk213/yangtao/eQTL/Tissue_share/NEW/MJ_molQTL/exQTL/nominal_pairs/"l.log 2>&1 &
#bash "/disk213/yangtao/eQTL/Tissue_share/mashR2.2.sh" /disk213/yangtao/eQTL/NEW/c_cortex/qtl/tensorQTL_nominal/test/ /disk213/yangtao/eQTL/Tissue_share/NEW/random_pairs2/ 0 6

# nucleu注意路径


############################################################################################
#   1: combine_signif_pairs_tjy.py   2: extract_pairs_tjy.py   3: mashr_prepare_input.py   #
#   1: extract info of SNPs across all studies                                             #
#   2: prepare files using info from Step 1                                                #
#   3: prepare input file by combining files from Step 2                                   #
############################################################################################

# Step 2. Extract all nominal pairs from nominal results for each tissue
perm_files=($(find "${dir_nominal}" -name "*.cis_qtl.txt.gz"))
NAMEs=(${perm_files[@]##*/})                # 去掉路径
NAMEs=(${NAMEs[@]/.cis_qtl.txt.gz/})        # 去掉后缀

name=${NAMEs[${tis_i}]}
nominal_files=($(find "${dir_nominal}" -name "${name}.cis_qtl_pairs.${CHR}.parquet"))

# 写入当前染色体的 nominal 文件列表
nominal_list_file="${dir_output}/${name}_Chr${CHR}.nominal_files.txt"
rm -f "${nominal_list_file}"

for l in "${nominal_files[@]}"
do
    echo "${l}" >> "${nominal_list_file}"
done

# extract_pairs
python "/disk213/yangtao/eQTL/Tissue_share/NEW/sQTL_new/extrac_pairs_v3.py" "${nominal_list_file}" \
    "${dir_output}/nominal_pairs.combined_signifpairs.txt.gz" \
    "${name}_Chr${CHR}.nominal_pairs" \
    --chrom "${CHR}" -o "${dir_output}"

# 删除临时文件
rm -f "${nominal_list_file}"
