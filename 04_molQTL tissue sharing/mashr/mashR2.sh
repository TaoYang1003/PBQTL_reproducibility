#!/bin/bash

dir_nominal=${1}
dir_output=${2}

# Step 1: 确保输出目录存在
mkdir -p "${dir_output}"

# Step 2: 遍历 dir_nominal 中所有 .txt 文件（如：nucleus.cis_qtl_pairs.significant.txt）
for txt_file in ${dir_nominal}/*.txt
do
{
    # 提取组织名（如 nucleus）
    filename=$(basename ${txt_file})
    tissue_name=$(echo ${filename} | cut -d'.' -f1)

    echo "[INFO] Processing tissue: ${tissue_name}"

    # 写入当前组织的 nominal 文件列表（只有一个文件）
    echo "${txt_file}" > "${dir_output}/${tissue_name}.nominal_files.txt"

    # 调用提取脚本 extract_pairs_tjy.py
    python "/disk213/yangtao/eQTL/Tissue_share/extract_pairs_tjy.py" "${dir_output}/${tissue_name}.nominal_files.txt" \
        "${dir_output}/strong_pairs.combined_signifpairs.txt.gz" \
        "${tissue_name}" -o "${dir_output}"

    # 输出: ${dir_output}/${tissue_name}.extracted_pairs.txt.gz
} &
done

wait
echo "[DONE] All nominal pairs extraction finished."
