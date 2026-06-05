#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import pandas as pd
from statsmodels.stats.multitest import multipletests

# ========= 参数 =========
tissues = ["O_lobe"]
#tissues = [
 #   "F_lobe", "T_lobe", "P_lobe",
 #   "c_medulla", "c_cortex", "H_physis", "M_phalon",
 #   "lamus", "campus", "nucleus", "e_cerebri", "c_striatum"
#]
fdr_cutoffs = [0.05]

check_dir = "/disk213/yangtao/eQTL/cell_tpye_cieQTL/BayesPrism/ieQTL/tensor/Check/"
base_result_dir = "/disk213/yangtao/eQTL/cell_tpye_cieQTL/BayesPrism/ieQTL/tensor/result/"
base_tensor_dir = "/disk213/yangtao/eQTL/cell_tpye_cieQTL/BayesPrism/ieQTL/tensor/"
base_fraction_dir = "/disk213/yangtao/eQTL/cell_tpye_cieQTL/BayesPrism/Dcon_cell_fraction/"

# ========= 函数 =========
def extract_iegene_t(ieqtl, fdr_cutoff, prefix, outdir):
    """提取显著ieGene"""
    df = pd.read_csv(ieqtl, sep='\t', compression='gzip')

    # FDR校正
    df['pval_g_adj'] = multipletests(df['pval_g'], method='fdr_bh')[1]
    df['pval_i_adj'] = multipletests(df['pval_i'], method='fdr_bh')[1]

    # 筛选ieGene
    df['is_ieGene'] = (
        (df['pval_g_adj'] < fdr_cutoff) &
        (df['pval_i_adj'] < fdr_cutoff) &
        (df['pval_adj_bh'] < fdr_cutoff)
    )

    iegene_df = df[df['is_ieGene']]
    out_file = os.path.join(outdir, f"{prefix}_iegene.txt")
    iegene_df.to_csv(out_file, sep="\t", index=False)

    return out_file, len(iegene_df)


# ========= 主程序 =========
for tissue in tissues:
    # 获取该组织的细胞类型
    inv_percent_file = os.path.join(base_fraction_dir, tissue, "inv_percent.txt")
    celltypes = pd.read_csv(inv_percent_file, sep="\t", index_col=0).columns.tolist()

    # 为该组织建立结果文件夹
    tissue_result_dir = os.path.join(base_result_dir, tissue)
    os.makedirs(tissue_result_dir, exist_ok=True)

    # 带 FDR 前缀的输出目录
    out_dir_with_prefix = os.path.join(
        os.path.dirname(tissue_result_dir),
        f"0.05_{os.path.basename(tissue_result_dir)}"
    )
    os.makedirs(out_dir_with_prefix, exist_ok=True)

    all_results = []

    for ct in celltypes:
        check_file = os.path.join(check_dir, f"{tissue}_{ct}check.txt")

        if not os.path.exists(check_file):
            print(f"[WARNING] Check file missing: {check_file}, skip {tissue}_{ct}")
            continue

        with open(check_file) as f:
            content = f.read().strip()

        if "ieqtl completed!" not in content:
            print(f"[SKIP] {tissue}_{ct} - {content}")
            continue

        # ieQTL结果路径
        ieqtl = os.path.join(base_tensor_dir, tissue, f"{tissue}_{ct}.cis_qtl_top_assoc.txt.gz")

        if not os.path.exists(ieqtl):
            print(f"[WARNING] ieQTL result not found: {ieqtl}, skip {tissue}_{ct}")
            continue

        for fdr_cutoff in fdr_cutoffs:
            prefix = f"{tissue}_{ct}_{fdr_cutoff}"
            out_file = os.path.join(tissue_result_dir, f"{prefix}_iegene.txt")

            # ========= 判断 ieGene 文件是否存在 =========
            if os.path.exists(out_file):
                print(f"[INFO] ieGene file already exists, skip generation: {out_file}")
                # 统计数量（读取已有文件行数减去表头）
                n_iegene = sum(1 for _ in open(out_file)) - 1
            else:
                # 生成 ieGene 文件
                out_file, n_iegene = extract_iegene_t(ieqtl, fdr_cutoff, prefix, tissue_result_dir)
                print(f"[INFO] {tissue}_{ct} | FDR={fdr_cutoff} | ieGenes={n_iegene} | saved: {out_file}")

            all_results.append([f"{tissue}_{ct}", fdr_cutoff, n_iegene, out_file])

            # ========= 调用 extract2.py =========
            cmd = (
                f"python /disk212/yupf/database/scRNA-seq/NewAtlas/eQTL/ieQTL/extract2.py "
                f"-e {out_file} "
                f"-n {os.path.join(base_tensor_dir, tissue)} "
                f"-o {out_dir_with_prefix} "
                f"-s {tissue}_{ct}"
            )
            print(f"[CMD] {cmd}")
            os.system(cmd)

    # 保存该组织的汇总表
    summary_df = pd.DataFrame(all_results, columns=["Celltype", "FDR", "Num_ieGenes", "File"])
    summary_out = os.path.join(tissue_result_dir, f"{tissue}_ieQTL_summary.csv")
    summary_df.to_csv(summary_out, index=False)
    print(f"[SUMMARY] {tissue} saved: {summary_out}")