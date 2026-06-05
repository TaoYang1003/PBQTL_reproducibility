#!/usr/bin/env bash
set -euo pipefail

# ================= 解析参数 =================
tissue=""

while getopts "t:" opt; do
  case $opt in
    t) tissue=$OPTARG ;;
    *) echo "Usage: $0 -t <tissue>"; exit 1 ;;
  esac
done

if [[ -z "$tissue" ]]; then
  echo "Error: tissue not specified"
  echo "Usage: $0 -t <tissue>"
  exit 1
fi

echo ">>> Tissue: $tissue"

# ================= 路径设置 =================
BASE_DIR="/disk213/yangtao/eQTL/Comparative_genetics/LDSC/Enrichment_1"
RES_DIR="${BASE_DIR}/LDSC_resource"

LDSC="/disk213/liangcongcong/miniconda/envs/ldsc/bin/ldsc.py"

BASELINE="${RES_DIR}/baseline_v1.2/baseline."
WEIGHTS="${RES_DIR}/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC."
FRQ="${RES_DIR}/1000G_Phase3_frq/1000G.EUR.QC."

GWAS_DIR="${BASE_DIR}/Munged_GWAS"
ANNOT_DIR="${BASE_DIR}/Annot_${tissue}"

OUT_DIR="${BASE_DIR}/Final_Results"
mkdir -p "${OUT_DIR}"

# ================= 性状列表 =================
TRAIT_FILE="/disk213/yangtao/eQTL/Comparative_genetics/LDSC/stage1_UKB_GWAS_trait.csv"

# 读取第一列，去掉表头，然后每行加上 .v1.1
traits=($(tail -n +2 $TRAIT_FILE | cut -d',' -f1 | awk '{print $0".v1.1"}'))

# ================= LDSC =================
for trait in "${traits[@]}"; do

    sumstats="${GWAS_DIR}/${trait}.sumstats.gz"
    out="${OUT_DIR}/${trait}_${tissue}_ldsc"

    echo ">>> Running LDSC: ${trait} | ${tissue}"

    python "${LDSC}" \
        --h2 "${sumstats}" \
        --ref-ld-chr "${BASELINE},${ANNOT_DIR}/${tissue}." \
        --w-ld-chr "${WEIGHTS}" \
        --frqfile-chr "${FRQ}" \
        --overlap-annot \
        --print-coefficients \
        --out "${out}"

    echo ">>> Finished: ${trait}"

done

echo "All analyses completed."