#!/bin/bash

source /disk213/liangcongcong/miniconda/bin/activate ldsc

BASE_DIR="/disk213/yangtao/eQTL/Comparative_genetics/LDSC/Enrichment_1"
LDSC_PY="/disk213/liangcongcong/miniconda/envs/ldsc/bin/ldsc.py"

usage() {
    echo -e "Usage: $0 -t <tissue_name>\n"
    echo "Options:"
    echo "  -t Tissue name (e.g., F_lobe, T_lobe, H_physis...)"
    exit 1
}

# 解析命令行参数
while getopts "t:" opt; do
    case "$opt" in
        t) TISSUE=$OPTARG;;
        *) usage;;
    esac
done

if [ -z "$TISSUE" ]; then
    usage
fi

echo ">>> Tissue set to: $TISSUE"

BED_FILE="/disk213/yangtao/eQTL/Comparative_genetics/LDSC/${TISSUE}.bed"
QTL_POS="/disk213/yangtao/eQTL/Comparative_genetics/LDSC/eQTL_bed/${TISSUE}.bed"

OFF_PLINK="$BASE_DIR/LDSC_resource/1000G_EUR_Phase3_plink/1000G.EUR.QC."
HM3_SNPS="$BASE_DIR/LDSC_resource/hm3_no_MHC.list.txt"

ANNOT_DIR="$BASE_DIR/eQTL_2/Annot_${TISSUE}"
mkdir -p $ANNOT_DIR


echo ">>> Step1: 生成 annotation (±bp)"

for chr in {1..22}; do

    if [ -f "$ANNOT_DIR/${TISSUE}.${chr}.annot.gz" ]; then
        echo ">>> [跳过] chr${chr} annot 已存在"
        continue
    fi

    python3 "/disk213/yangtao/eQTL/Comparative_genetics/LDSC/06_helper_make_annot.py" \
        --tissue $TISSUE \
        --qtl $QTL_POS \
        --bim_prefix $OFF_PLINK \
        --outdir $ANNOT_DIR \
        --window 100000

    break

done


echo ">>> Step2: 计算 LD score"

for chr in {1..22}; do

    if [ -f "$ANNOT_DIR/${TISSUE}.${chr}.l2.ldscore.gz" ]; then
        echo ">>> [跳过] chr${chr} LD score 已存在"
        continue
    fi

    echo ">>> Processing chr${chr}"

    gzip -f $ANNOT_DIR/${TISSUE}.${chr}.annot

    python $LDSC_PY \
        --l2 \
        --ld-wind-kb 1000 \
        --bfile ${OFF_PLINK}${chr} \
        --annot $ANNOT_DIR/${TISSUE}.${chr}.annot.gz \
        --out $ANNOT_DIR/${TISSUE}.${chr} \
        --print-snps $HM3_SNPS

done

echo ">>> LD Score finished"