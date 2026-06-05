#!/usr/bin/env python3

import pandas as pd
import numpy as np
import argparse
from pathlib import Path

parser = argparse.ArgumentParser()

parser.add_argument("--tissue", required=True)
parser.add_argument("--qtl", required=True, help="QTL 文件 (至少包含 chr,pos)")
parser.add_argument("--bim_prefix", required=True, help="BIM 文件前缀，如 1000G.EUR.QC.")
parser.add_argument("--outdir", required=True)
parser.add_argument("--window", default=500000, type=int, help="QTL上下游窗口大小(bp)")

args = parser.parse_args()

tissue = args.tissue
qtl_file = args.qtl
bim_prefix = args.bim_prefix
outdir = Path(args.outdir)
window = args.window

outdir.mkdir(parents=True, exist_ok=True)

# -----------------------------
# 读取 QTL
# -----------------------------
qtl = pd.read_csv(qtl_file, sep="\t", header=None)

qtl.columns = ["CHR", "BP"]

qtl["CHR"] = (
    qtl["CHR"]
    .astype(str)
    .str.replace("chr", "", regex=False)
    .replace({"X": "23", "Y": "24"})
    .astype(int)
)

qtl["BP"] = qtl["BP"].astype(int)

print(f"Loaded QTL positions: {len(qtl)}")
print(f"Window size: ±{window} bp")

total_annotated = 0

# -----------------------------
# 循环染色体
# -----------------------------
# -----------------------------
# 逐染色体处理
# -----------------------------

total_annotated = 0
total_qtl = len(qtl)
total_qtl_hit = 0

for chr_id in range(1, 23):

    print(f"\nProcessing chr{chr_id}")

    bim_file = f"{bim_prefix}{chr_id}.bim"

    bim = pd.read_csv(bim_file, sep="\t", header=None)
    bim.columns = ["CHR", "SNP", "CM", "BP", "A1", "A2"]

    bim["CHR"] = bim["CHR"].astype(int)
    bim["BP"] = bim["BP"].astype(int)

    # 必须排序
    bim = bim.sort_values("BP").reset_index(drop=True)

    bim_bp = bim["BP"].values
    annot = np.zeros(len(bim), dtype=int)

    # 当前染色体 QTL
    chr_qtl = qtl[qtl["CHR"] == chr_id]
    qtl_positions = chr_qtl["BP"].values

    print(f"chr{chr_id} QTL count: {len(qtl_positions)}")

    qtl_hit = 0

    for qpos in qtl_positions:

        start = qpos - window
        end = qpos + window

        left = np.searchsorted(bim_bp, start, side="left")
        right = np.searchsorted(bim_bp, end, side="right")

        # 判断该QTL window内是否有SNP
        if right > left:
            qtl_hit += 1

        annot[left:right] = 1

    bim[tissue] = annot

    match_count = annot.sum()
    total_annotated += match_count
    total_qtl_hit += qtl_hit

    print(f"chr{chr_id} annotated SNPs = {match_count}")
    print(f"chr{chr_id} QTL annotated = {qtl_hit}")
    print(f"chr{chr_id} QTL not covered = {len(qtl_positions) - qtl_hit}")

    out = bim[["CHR", "BP", "SNP", "CM", tissue]]

    outfile = outdir / f"{tissue}.{chr_id}.annot"

    out.to_csv(outfile, sep="\t", index=False)

    print(f"Saved: {outfile}")

print("\nAll chromosomes finished.")

print("\n===== Genome summary =====")

print(f"Total QTL: {total_qtl}")
print(f"Annotated QTL: {total_qtl_hit}")
print(f"Unannotated QTL: {total_qtl - total_qtl_hit}")

print(f"Total annotated SNPs: {total_annotated}")