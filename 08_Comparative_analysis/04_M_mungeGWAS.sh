#!/bin/bash
# 路径示例: /disk213/yangtao/eQTL/Comparative_genetics/LDSC/Enrichment_1/08_M_mungeGWAS.sh
# 使用方法: bash 08_M_mungeGWAS.sh -t F_lobe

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

# --------------------
BASE_DIR="/disk213/yangtao/eQTL/Comparative_genetics/LDSC/Enrichment_1/"
ANNOT_DIR="$BASE_DIR/Annot_${TISSUE}"
MUNGE_DIR="$BASE_DIR/Munged_GWAS"
RES_DIR="$BASE_DIR/LDSC_resource"

mkdir -p $ANNOT_DIR $MUNGE_DIR

# 激活 ldsc 环境
source /disk213/liangcongcong/miniconda/bin/activate ldsc
MUNGE_SCRIPT="/disk213/liangcongcong/miniconda/envs/ldsc/bin/munge_sumstats.py"

# --------------------
# 第一步：修正 .M 文件
echo ">>> 正在修正 .M 文件 for $TISSUE..."
for i in {1..22}; do
    count=$(zcat $ANNOT_DIR/${TISSUE}.${i}.annot.gz | awk 'NR>1 && $5==1 {sum++} END {print sum+0}')
    echo $count | tr -d ' ' > $ANNOT_DIR/${TISSUE}.${i}.l2.M
    echo $count | tr -d ' ' > $ANNOT_DIR/${TISSUE}.${i}.l2.M_5_50
    echo "染色体 ${i}: 匹配到 ${count} 个 SNP"
done

# --------------------
# 第二步：准备参考 SNP 列表
REF_SNPLIST="$RES_DIR/munge_ref.snplist"
if [ ! -f "$REF_SNPLIST" ]; then
    echo ">>> 正在生成参考 SNP 列表..."
    echo -e "SNP\tA1\tA2" > $REF_SNPLIST
    for chr in {1..22}; do
        awk '{print $2, $5, $6}' \
            $RES_DIR/1000G_EUR_Phase3_plink/1000G.EUR.QC.${chr}.bim \
            >> $RES_DIR/munge_temp.txt
    done
    sort -u $RES_DIR/munge_temp.txt >> $REF_SNPLIST
    rm $RES_DIR/munge_temp.txt
fi

# --------------------
# 第三步：格式化 GWAS summary statistics
# traits 可以通用
# traits 从 CSV 文件生成
TRAIT_FILE="/disk213/yangtao/eQTL/Comparative_genetics/LDSC/stage1_UKB_GWAS_trait.csv"

# 读取第一列，去掉表头，然后每行加上 .v1.1
traits=($(tail -n +2 $TRAIT_FILE | cut -d',' -f1 | awk '{print $0".v1.1"}'))

# 测试打印
echo "Loaded traits: ${traits[@]}"

for trait in "${traits[@]}"; do
    RAW_GWAS="/disk194/gujm/PublicData/ukb/${trait}.fastGWA.gz"
    OUT_FILE="$MUNGE_DIR/${trait}.sumstats.gz"

    # 如果已经存在 sumstats 文件，则跳过
    if [ -f "$OUT_FILE" ]; then
        echo ">>> [跳过] 性状 ${trait} 已存在"
        continue
    fi

    if [ -f "$RAW_GWAS" ]; then
        echo ">>> [处理中] 性状: ${trait}"
        python $MUNGE_SCRIPT \
            --sumstats "$RAW_GWAS" \
            --snp SNP \
            --a1 A1 \
            --a2 A2 \
            --p P \
            --signed-sumstats BETA,0 \
            --N-col N \
            --merge-alleles "$REF_SNPLIST" \
            --out "$MUNGE_DIR/${trait}" \
            --chunksize 500000
    else
        echo ">>> [警告] GWAS 文件不存在: ${RAW_GWAS}"
    fi
done

echo ">>> Tissue $TISSUE 的 M 文件修正和 GWAS munge 处理完成"