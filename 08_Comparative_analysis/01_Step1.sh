#!/bin/bash

INPUT_DIR="/disk213/yangtao/eQTL/NEW/3_maf0.05_result/independent_result"
OUT_DIR="/disk213/yangtao/eQTL/Comparative_genetics/LDSC/eQTL_bed"
mkdir -p $OUT_DIR

CHAIN_FILE="/disk223/liangcongcong/1_ALLProgress_2000/7_Enrichment/7_Enrichment_1/Human_Genome/susScr11ToHg19.over.chain"
LIFTOVER_BIN="/disk213/liangcongcong/miniconda/bin/liftOver"

PY_SCRIPT="/disk213/yangtao/eQTL/Comparative_genetics/LDSC/convert_variant_to_bed.py"

for FILE in ${INPUT_DIR}/*.cis_independent_qtl.txt
do
    tissue=$(basename $FILE .cis_independent_qtl.txt)
    echo "======================================"
    echo "Processing tissue: $tissue"

    TEMP_BED="${OUT_DIR}/${tissue}_raw.bed"
    HUMAN_BED="${OUT_DIR}/${tissue}_hg19_raw.bed"
    UNMAPPED_BED="${OUT_DIR}/${tissue}_unmapped.bed"
    CLEAN_BED="${OUT_DIR}/${tissue}.bed"

    # ---------------------------
    # Step 1: Python 生成 BED
    # ---------------------------
    python3 $PY_SCRIPT --input $FILE --output $TEMP_BED

    # ---------------------------
    # Step 2: liftOver
    # ---------------------------
    #source /disk213/liangcongcong/miniconda/bin/activate /disk213/liangcongcong/miniconda/envs/liftOver

    $LIFTOVER_BIN -minMatch=0.1 $TEMP_BED $CHAIN_FILE $HUMAN_BED $UNMAPPED_BED

    # ---------------------------
    # Step 3: 清理 BED 格式
    # ---------------------------
    sed 's/^chr//g' $HUMAN_BED | sed 's/^X/23/g' > $CLEAN_BED

    # 删除临时文件
    rm -f $TEMP_BED $HUMAN_BED $UNMAPPED_BED

    echo "[INFO] Finished liftOver for tissue $tissue, cleaned BED: $CLEAN_BED"
done

echo "======================================"
echo "All tissues processed successfully."