#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import argparse
from multiprocessing import Pool
import pandas as pd

# ========= 参数 =========
wkdir = "/disk213/yangtao/eQTL/cell_tpye_cieQTL/BayesPrism/NEW_maf_threshold_interaction0.05/"

# ========= 命令行参数 =========
parser = argparse.ArgumentParser(
    description="Run interaction eQTL (TensorQTL) for specified tissues"
)

parser.add_argument(
    "-t", "--tissues",
    nargs="+",
    required=True,
    help="Tissue names, e.g. -t T_lobe F_lobe H_physis"
)

parser.add_argument(
    "-p", "--processes",
    type=int,
    default=4,
    help="Number of parallel processes (default: 4)"
)

args = parser.parse_args()
tissues = args.tissues
n_processes = args.processes


# ========= 主运行函数 =========
def run(i):
    inv_percent_file = (
        f"/disk213/yangtao/eQTL/cell_tpye_cieQTL/BayesPrism/"
        f"Dcon_cell_fraction/{i}/inv_percent.txt"
    )

    data = pd.read_csv(inv_percent_file, sep="\t", index_col=0)
    celltypes = list(data.columns)

    for ct in celltypes:
        check_dir = f"{wkdir}/Check"
        os.makedirs(check_dir, exist_ok=True)

        checkfile = f"{check_dir}/{i}_{ct}check.txt"
        if os.path.exists(checkfile):
            print(f"{i}_{ct} is already running or done!")
            continue

        open(checkfile, "w").close()
        print(f"********* run: {i}_{ct} start *********")

        geno_prefix = f"/disk213/yangtao/eQTL/NEW/1_raw_results/{i}/{i}"
        interaction = (
            f"/disk213/yangtao/eQTL/cell_tpye_cieQTL/BayesPrism/"
            f"Dcon_cell_fraction/{i}/{ct}_inv_percent.txt"
        )
        expr = (
            f"/disk213/yangtao/eQTL/cell_tpye_cieQTL/NEW/"
            f"eQTL_bed/{i}.expr_tmm_inv.bed.gz"
        )
        covar = (
            f"/disk213/yangtao/eQTL/cell_tpye_cieQTL/NEW/"
            f"covariates/{i}.covariates.txt"
        )

        output_dir = f"{wkdir}/{i}"
        os.makedirs(output_dir, exist_ok=True)
        os.chdir(output_dir)

        prefix = f"{i}_{ct}"

        cmd = (
            f"python3 -m tensorqtl "
            f"{geno_prefix} {expr} {prefix} "
            f"--covariates {covar} "
            f"--interaction {interaction} "
            f"--mode cis_nominal "
            f"--maf_threshold_interaction 0.05 "
            f"--best_only"
        )
        cmd += f" 2> {prefix}.stderr.log"
        os.system(cmd)

        result_file = f"{wkdir}/{i}/{i}_{ct}.cis_qtl_top_assoc.txt.gz"
        with open(checkfile, "w") as f:
            if os.path.exists(result_file):
                f.write(f"{i}_{ct} ieQTL completed!\n")
            else:
                f.write(f"{i}_{ct} ieQTL failed!\n")


# ========= 多进程调度 =========
def multirun():
    with Pool(processes=n_processes) as pool:
        pool.map(run, tissues)


if __name__ == "__main__":
    multirun()
