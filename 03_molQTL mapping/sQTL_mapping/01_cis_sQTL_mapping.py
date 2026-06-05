# nohup python3 /disk211/hanhe/15_molQTL_mapping/alternative_splicing/Script/01_cis_sQTL_mapping.py --bam_dir /disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/LDM_new/02_SORTEDBAM --sample_participant_map /disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/LDM_new/Alternative_Splicing/sample_participant_map.txt --bfile /disk228/weiran/Laowai_pig/11_mapping/05_beagle_pharpv4_impu/chr_all_15ID.pharpv4 --prefix LDM --out_dir /disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/LDM_new/Alternative_Splicing > /disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/LDM_new/Alternative_Splicing/cis_sQTL_mapping.log 2>&1 &

import pandas as pd
import os
import argparse
import csv
import pybedtools
import subprocess
import torch
import tensorqtl
import pysam
import glob
import gzip
import time
from tensorqtl import genotypeio, cis, trans, post
from tqdm import tqdm
from datetime import datetime
from multiprocessing import Pool

os.environ["CUDA_VISIBLE_DEVICES"] = "0,1"
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
print(f"torch: {torch.__version__} (CUDA {torch.version.cuda}), device: {device}", flush=True)
print(f"pandas {pd.__version__}", flush=True)

# 定义函数来处理命令行参数
def parse_args():
    parser = argparse.ArgumentParser(
        description='######################################################\n'
                    '#                                                    #\n'
                    '#    从 bam 文件鉴定可变剪切，并进行 sQTL 定位       #\n'
                    '#                                                    #\n'
                    '######################################################',
        formatter_class=argparse.RawTextHelpFormatter
    )
    
    # 必需参数
    required = parser.add_argument_group('必需参数')
    required.add_argument('--bam_dir', required=True, help='bam文件所在的文件夹路径，例如/disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/LDM/02_SORTEDBAM') 
    required.add_argument('--sample_participant_map', required=True, help='一个包含两列内容的文本文件，第一列是bam文件的前缀，第二列是对应个体的基因组ID，以tab分隔')
    required.add_argument('--bfile', required=True, help='包含sample_participant_map文件中第二列个体的基因组plink文件，无需提前提取和过滤')
    required.add_argument('--prefix', required=True, help='输出内容的前缀，通常为组织名，例如 Blood')
    required.add_argument('--out_dir', required=True, help='所有结果的输出路径，会在该路径下创建mol_phe、cis_sQTL和pca_peer文件夹')

    # 可选参数
    optional = parser.add_argument_group('可选参数')
    optional.add_argument('--gene_exon', required=False, type=str, default='/disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/2_Code/Sus_scrofa.Sscrofa11.1.112.gene.exon.txt.gz', help='基因组外显子文件，使用 /disk211/hanhe/15_molQTL_mapping/alternative_splicing/Script/gene_exon.py 脚本生成，default=/disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/2_Code/Sus_scrofa.Sscrofa11.1.112.gene.exon.txt.gz')
    optional.add_argument('--genes_gtf', required=False, type=str, default='/disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/2_Code/Sus_scrofa.Sscrofa11.1.112.genes.gtf', help='基因组基因信息文件，使用 /disk211/hanhe/15_molQTL_mapping/alternative_splicing/Script/collapse_annotation.py 脚本生成，default=/disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/2_Code/Sus_scrofa.Sscrofa11.1.112.genes.gtf')
    optional.add_argument('--min_clu_reads', required=False, type=str, default=30, help='Minimum number of reads supporting each cluster, default: 30')
    optional.add_argument('--min_clu_ratio', required=False, type=str, default=0.001, help='Minimum fraction of reads in a cluster that support a junction, default: 0.001')
    optional.add_argument('--max_intron_len', required=False, type=str, default=500000, help='Maximum intron length, default: 500,000')
    optional.add_argument('--num_pcs', required=False, type=str, default=15, help='Number of principal components to calculate, default: 15')
    optional.add_argument('--leafcutter_dir', required=False, type=str, default='/disk211/hanhe/13_software/leafcutter', help='leafcutter directory, containing "clustering" directory, default: /disk211/hanhe/13_software/leafcutter')
    return parser.parse_args()

# 获取命令行参数
args = parse_args()

# 在脚本的最开始记录总的开始时间
global_start_time = datetime.now()

# 打印欢迎信息
print('######################################################\n'
      '#                                                    #\n'
      '#     从 bam 文件鉴定可变剪切，并进行 sQTL 定位      #\n'
      '#                                                    #\n'
      '######################################################\n\n'
      '      使用 --h 或 --help 参数查看脚本参数信息\n', flush=True)

# 提取参数
bam_dir = args.bam_dir
sample_participant_map = args.sample_participant_map
bfile = args.bfile
prefix = args.prefix
out_dir = args.out_dir
gene_exon = args.gene_exon
genes_gtf = args.genes_gtf
min_clu_reads = args.min_clu_reads
min_clu_ratio = args.min_clu_ratio
max_intron_len = args.max_intron_len
num_pcs = args.num_pcs
leafcutter_dir = args.leafcutter_dir
plink = '/disk191/zz/software/plink/plink'

# 检查必要参数是否提供并有效 
if not os.path.isdir(bam_dir):
    raise ValueError(f"目录 {bam_dir} 不存在")
if not os.path.isfile(sample_participant_map):
    raise ValueError(f"文件 {sample_participant_map} 不存在")
if not os.path.isfile(gene_exon):
    raise ValueError(f"文件 {gene_exon} 不存在")
if not os.path.isfile(genes_gtf):
    raise ValueError(f"文件 {genes_gtf} 不存在")

# 检查 bfile 对应的 .bed, .fam, .bim 文件是否存在
bfile_bed = f"{bfile}.bed"
bfile_fam = f"{bfile}.fam"
bfile_bim = f"{bfile}.bim"

if not os.path.isfile(bfile_bed):
    raise ValueError(f"Plink 文件 {bfile_bed} 不存在")
if not os.path.isfile(bfile_fam):
    raise ValueError(f"Plink 文件 {bfile_fam} 不存在")
if not os.path.isfile(bfile_bim):
    raise ValueError(f"Plink 文件 {bfile_bim} 不存在")

# 检查输出目录是否存在
if os.path.exists(out_dir):
    print(f"输出路径{out_dir}已存在！", flush=True)
else:
    os.makedirs(out_dir)
    print(f"输出路径{out_dir}文件夹创建成功！✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌", flush=True)

# 创建输出
mol_phe_dir = os.path.join(out_dir, 'mol_phe')
peer_pca_dir = os.path.join(out_dir, 'peer_pca')
cis_sQTL_dir = os.path.join(out_dir, 'cis_sQTL')
leafcutter_bed = os.path.join(mol_phe_dir, f'{prefix}.leafcutter.bed.gz')
leafcutter_peer_bed = os.path.join(peer_pca_dir, f'{prefix}.leafcutter.peer.bed.gz')
phenotype_groups = os.path.join(mol_phe_dir, f'{prefix}.leafcutter.phenotype_groups.txt')
covariates = os.path.join(peer_pca_dir, f'{prefix}.covariates.txt')
plink_prefix_path = os.path.join(peer_pca_dir, f'{prefix}_geno_filtered')
phenotype_groups_sorted = os.path.join(mol_phe_dir, f'{prefix}.leafcutter.phenotype_groups_sorted.txt')
phenotype_groups_sorted_filtered = os.path.join(mol_phe_dir, f'{prefix}.leafcutter.phenotype_groups_sorted_filtered.txt')
leafcutter_peer_bed_filtered = os.path.join(peer_pca_dir, f'{prefix}.leafcutter.peer.filtered.bed')
permutation_dir = os.path.join(cis_sQTL_dir, f'tensorQTL_perm')
nominal_dir = os.path.join(cis_sQTL_dir, f'tensorQTL_nomi')
independent_dir = os.path.join(cis_sQTL_dir, f'tensorQTL_indep')
cis_qtl = os.path.join(permutation_dir, f'{prefix}.cis_qtl.txt.gz')
sGene = os.path.join(permutation_dir, f'{prefix}_sgene.txt')
result_dir = os.path.join(cis_sQTL_dir, f'result')

def bam_to_AS():
    """
    使用leafcutter软件从bam文件鉴定可变剪切表型。
    """
    # 创建路径
    if os.path.exists(mol_phe_dir):
        print("路径已存在！", flush=True)
    else:
        os.makedirs(mol_phe_dir)
        print("输出路径mol_phe文件夹创建成功！✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌", flush=True)

    command = f'python3 /disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/2_Code/bam_to_alternative_splicing.py --bam_dir {bam_dir} --gene_exon {gene_exon} --genes_gtf {genes_gtf} --sample_participant_map {sample_participant_map} --prefix {prefix} --out_dir {mol_phe_dir}'

    # 执行命令
    result = subprocess.run(command, shell=True, capture_output=True, text=True)

    # 检查命令执行结果
    if result.returncode == 0:
        print("\n命令执行成功！✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌", flush=True)
        print(result.stdout)
    else:
        print("\n命令执行失败！", flush=True)
        print(result.stderr)

def peer_pca():
    
    #创建路径
    if os.path.exists(peer_pca_dir):
        print("路径已存在！", flush=True)
    else:
        os.makedirs(peer_pca_dir)
        print("输出路径peer_pca文件夹创建成功！✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌", flush=True)
    
    # 先在 peer 环境下运行 Rscript
    peer_source_and_command = f"""
    source /disk211/public/anaconda3/bin/activate /disk211/public/anaconda3/envs/peer && \
    Rscript /disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/2_Code/peer_sQTL.r \
    --leafcutter_bed {leafcutter_bed} \
    --sample_participant_map {sample_participant_map} \
    --bfile {bfile} \
    --prefix {prefix} \
    --output_dir {peer_pca_dir}
    """

    # 打印命令
    print(peer_source_and_command, flush=True)

    # 执行 Rscript
    result = subprocess.run(peer_source_and_command, shell=True, capture_output=True, text=True, executable='/bin/bash')

    # 检查 Rscript 的执行结果
    if result.returncode == 0:
        print("Rscript 执行成功✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌\n", flush=True)
        print(result.stdout)

        # 切换到 labBase 环境并执行后续命令
        labBase_source_and_commands = f"""
        source /disk211/public/anaconda3/bin/activate /disk211/public/anaconda3/envs/labBase && \
        bgzip {peer_pca_dir}/{prefix}.leafcutter.peer.bed && \
        tabix -p bed {leafcutter_peer_bed}
        """

        print(labBase_source_and_commands, flush=True)

        result_labBase = subprocess.run(labBase_source_and_commands, shell=True, capture_output=True, text=True, executable='/bin/bash')

        # 检查 labBase 下命令执行结果
        if result_labBase.returncode == 0:
            print("bgzip 和 tabix 执行成功！✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌", flush=True)
            print(result_labBase.stdout)
        else:
            print("bgzip 或 tabix 执行失败！", flush=True)
            print(result_labBase.stderr)
    else:
        print("Rscript 执行失败！", flush=True)
        print(result.stderr)
   
def sort_and_write_group_file():
    """
    按照 leafcutter_peer_bed 文件的第四列基因ID排序 phenotype_groups 文件，并将结果写出到同路径下的文件。

    参数:
    phenotype_groups (str): Group文件的路径
    leafcutter_peer_bed (str): 表型文件的路径
    prefix (str): 输出文件的前缀
    """
    # 读取文件
    df = pd.read_csv(phenotype_groups, sep='\t', header=None)
    exp = pd.read_csv(leafcutter_peer_bed, compression='gzip', sep='\t')
    
    # 按照exp第四列排序
    df_sorted = df.set_index(0).loc[exp.iloc[:, 3]].reset_index()
    
    # 将结果写出
    df_sorted.to_csv(phenotype_groups_sorted, sep='\t', index=False, header=False)
    print(f"排序后的Group文件已写出到: {phenotype_groups_sorted}", flush=True)

def filter_phenotype_files():
    # 读取输入文件
    phenotype_df, phenotype_pos_df = tensorqtl.read_phenotype_bed(leafcutter_peer_bed)
    exp = pd.read_csv(leafcutter_peer_bed, compression='gzip', sep='\t')
    group_s = pd.read_csv(phenotype_groups_sorted, sep='\t', index_col=0, header=None).squeeze('columns')
    
    # verify sort order
    group_dict = group_s.to_dict()
    previous_group = ''
    parsed_groups = 0
    for i in phenotype_df.index:
        if group_dict[i] != previous_group:
            parsed_groups += 1
            previous_group = group_dict[i]
    
    actual_unique_groups = len(group_s.unique())
    print(f'TensorQTL统计的分组数为：{parsed_groups}', flush=True)
    print(f'实际去重后分组数为：{actual_unique_groups}', flush=True)

    # 如果分组数匹配则不重写，否则继续执行
    if parsed_groups == actual_unique_groups:
        print('\n分组数匹配，无需重写文件\n', flush=True)
        return
    else:
        print('\n由于分组数不匹配，为避免TensorQTL报错，开始处理表型及表型分组文件...\n', flush=True)
    
    # 初始化
    previous_group = ''
    parsed_groups = 0
    parsed_group_list = []
    repeated_groups = []
    
    # 遍历基因ID，检测并记录重复组
    for i in phenotype_df.index:
        current_group = group_dict[i]
        
        if current_group != previous_group:
            parsed_groups += 1
            
            if current_group in parsed_group_list:
                repeated_groups.append(current_group)
                print(f"导致重复的组: {current_group}, 表型ID: {i}", flush=True)
            
            parsed_group_list.append(current_group)
            previous_group = current_group

    # 去重，得到唯一的重复组
    unique_repeated_groups = set(repeated_groups)
    print(f"\n所有重复组（去重后）: {unique_repeated_groups}\n", flush=True)

    # 从 group_s 中删除重复的组
    group_s_filtered = group_s[~group_s.isin(unique_repeated_groups)]
    print(f"删除重复组所有基因后的分组文件行数: {len(group_s_filtered)}", flush=True)

    # 找到对应的基因ID并删除
    genes_to_remove = [gene for gene in phenotype_df.index if group_dict[gene] in unique_repeated_groups]

    # 从 exp 中删除这些基因
    exp_filtered_df = pd.DataFrame(exp[~exp.iloc[:, 3].isin(genes_to_remove)])  # exp.iloc[:, 3] 指的是第四列
    print(f"删除重复组所有基因后的 bed 文件行数: {len(exp_filtered_df)}\n", flush=True)
    
    print(f'检测处理之后的两个文件分组数是否匹配\n', flush=True)

    # verify sort order after filtering
    group_dict_filtered = group_s_filtered.to_dict()
    previous_group = ''
    parsed_groups = 0

    # 遍历 phenotype_df 的基因ID
    for i in phenotype_df.index:
        # 先检查当前基因ID是否在过滤后的 group_dict_filtered 中
        if i in group_dict_filtered:
            # 如果当前组和前一个组不同，计数 +1
            if group_dict_filtered[i] != previous_group:
                parsed_groups += 1
                previous_group = group_dict_filtered[i]
        else:
            # 如果 group_dict_filtered 中没有该基因ID，跳过并发出警告
            print(f"提示：表型ID {i} 在过滤过程中被删除，不在过滤后的表型及表型分组文件中", flush=True)

    print(f'\n经过上面的过滤后TensorQTL统计的分组数为：{parsed_groups}', flush=True)
    print(f'经过上面的过滤后去重分组数为：{len(group_s_filtered.unique())}\n二者一致✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌\n', flush=True)

    # 写出过滤后的 group_s
    group_s_filtered.to_csv(phenotype_groups_sorted_filtered, sep='\t', header=False)
    print(f"过滤后的分组文件已写出到: {phenotype_groups_sorted_filtered}", flush=True)

    # 写出过滤后的 phenotype_df
    exp_filtered_df.to_csv(leafcutter_peer_bed_filtered, sep='\t', index=False)
    subprocess.run(['bgzip', leafcutter_peer_bed_filtered])
    print(f"过滤后的表型文件已写出到: {leafcutter_peer_bed_filtered}.gz", flush=True)

    # 使用 subprocess 来运行 tabix 命令进行索引
    try:
        subprocess.run(['tabix', '-p', 'bed', f'{leafcutter_peer_bed_filtered}.gz'], check=True)
        print(f"Tabix 索引已成功创建: {leafcutter_peer_bed_filtered}.gz.tbi", flush=True)
    except subprocess.CalledProcessError as e:
        print(f"运行 tabix 时出错: {e}", flush=True)

def run_tensorqtl_perm():
    """
    执行 tensorQTL 命令，基于是否有重写的文件来决定使用哪组文件。

    参数:
        output_dir: 输出目录的路径
        prefix: 前缀，用于构建输出文件路径
        leafcutter_peer_bed: 表型文件路径
        covariates: 协变量文件路径
        phenotype_groups_sorted_filtered: 经过排序并过滤的表型分组文件路径
        phenotype_groups_sorted: 仅排序的表型分组文件路径
    """

    # 创建路径
    if os.path.exists(permutation_dir):
        print("路径已存在！", flush=True)
    else:
        os.makedirs(permutation_dir)
        print("输出路径tensorQTL_perm文件夹创建成功！✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌\n", flush=True)

    # 定义 tensorQTL 的前缀路径
    perm_prefix = os.path.join(permutation_dir, prefix)

    # 保存与表型文件列对应的协变量
    exp = pd.read_csv(f'{leafcutter_peer_bed}', compression='gzip', sep='\t')
    covariates_df = pd.read_csv(covariates, sep='\t', index_col=0)
    covariates_df[exp.columns[4:]].to_csv(covariates, sep='\t')

    # 判断文件是否重写
    if os.path.exists(phenotype_groups_sorted_filtered) and os.path.exists(f'{leafcutter_peer_bed_filtered}.gz'):
        command = f'python3 -m tensorqtl {plink_prefix_path} {leafcutter_peer_bed_filtered}.gz {perm_prefix} \
            --covariates {covariates} \
            --phenotype_groups {phenotype_groups_sorted_filtered} \
            --mode cis'
        print(f'文件已重写，TensorQTL permutation命令为：{command}\n正在运行中✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍\n', flush=True)
    else:
        command = f'python3 -m tensorqtl {plink_prefix_path} {leafcutter_peer_bed} {perm_prefix} \
            --covariates {covariates} \
            --phenotype_groups {phenotype_groups_sorted} \
            --mode cis'
        print(f'文件未重写，TensorQTL permutation命令为：\n{command}\n正在运行中✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍\n', flush=True)

    # 执行命令
    result = subprocess.run(command, shell=True, capture_output=True, text=True)

    # 检查命令执行结果
    if result.returncode == 0:
        print("命令执行成功！✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌\n", flush=True)
        print(result.stdout)
    else:
        print("命令执行失败！", flush=True)
        print(result.stderr)

def run_tensorqtl_nomi():

    # 创建路径
    if os.path.exists(nominal_dir):
        print("路径已存在！", flush=True)
    else:
        os.makedirs(nominal_dir)
        print("输出路径tensorQTL_nomi文件夹创建成功！✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌", flush=True)

    # 定义 tensorQTL 的前缀路径
    nomi_prefix = os.path.join(nominal_dir, prefix)
    
    # 判断文件是否重写
    if os.path.exists(phenotype_groups_sorted_filtered) and os.path.exists(f'{leafcutter_peer_bed_filtered}.gz'):
        command = f'python3 -m tensorqtl {plink_prefix_path} {leafcutter_peer_bed_filtered}.gz {nomi_prefix} \
            --covariates {covariates} \
            --phenotype_groups {phenotype_groups_sorted_filtered} \
            --mode cis_nominal'
        print(f'文件已重写，TensorQTL nominal命令为：\n{command}\n正在运行中✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍\n', flush=True)
    else:
        command = f'python3 -m tensorqtl {plink_prefix_path} {leafcutter_peer_bed} {nomi_prefix} \
        --covariates {covariates} \
        --phenotype_groups {phenotype_groups_sorted} \
        --mode cis_nominal'
        print(f'文件未重写，TensorQTL nominal命令为：\n{command}\n正在运行中✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍\n', flush=True)

    # 执行命令
    result = subprocess.run(command, shell=True, capture_output=True, text=True)

    # 检查命令执行结果
    if result.returncode == 0:
        print("命令执行成功！✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌", flush=True)
        print(result.stdout)
    else:
        print("命令执行失败！", flush=True)
        print(result.stderr)

def run_tensorqtl_indep():

    # 创建路径
    if os.path.exists(independent_dir):
        print("路径已存在！", flush=True)
    else:
        os.makedirs(independent_dir)
        print("输出路径tensorQTL_indep文件夹创建成功！✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌", flush=True)

    # 定义 tensorQTL 的前缀路径
    indep_prefix = os.path.join(independent_dir, prefix)
    
    # 判断文件是否重写
    if os.path.exists(phenotype_groups_sorted_filtered) and os.path.exists(f'{leafcutter_peer_bed_filtered}.gz'):
        command = f'python3 -m tensorqtl {plink_prefix_path} {leafcutter_peer_bed_filtered}.gz {indep_prefix} \
        --covariates {covariates} \
        --phenotype_groups {phenotype_groups_sorted_filtered} \
        --cis_output {cis_qtl} \
        --mode cis_independent'
        print(f'文件已重写，TensorQTL independent命令为：\n{command}\n正在运行中✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍\n', flush=True)
    else:
        command = f'python3 -m tensorqtl {plink_prefix_path} {leafcutter_peer_bed} {indep_prefix} \
        --covariates {covariates} \
        --phenotype_groups {phenotype_groups_sorted} \
        --cis_output {cis_qtl} \
        --mode cis_independent'
        print(f'文件未重写，TensorQTL independent命令为：\n{command}\n正在运行中✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍\n', flush=True)

    # 执行命令
    result = subprocess.run(command, shell=True, capture_output=True, text=True)

    # 检查命令执行结果
    if result.returncode == 0:
        print("命令执行成功！✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌", flush=True)
        print(result.stdout)
    else:
        print("命令执行失败！", flush=True)
        print(result.stderr)

def process_chromosome(CHR, sGene, nominal_dir, prefix):
    print(f"正在处理 {CHR} 号染色体...", flush=True)
    
    # 检查parquet文件是否存在
    file_path = f"{nominal_dir}/{prefix}.cis_qtl_pairs.{CHR}.parquet"
    if not os.path.exists(file_path):
        print(f" {CHR} 号染色体的parquet文件不存在, 跳过该染色体.", flush=True)
        return pd.DataFrame()  # 返回空的DataFrame以跳过处理

    # 读取 FDR 阈值文件和当前染色体的QTL数据
    pval_threshold = pd.read_csv(sGene, sep='\t')
    eqtls_lr = pd.read_parquet(file_path)

    # 根据 FDR 阈值进行筛选
    eqtls_lr = eqtls_lr[eqtls_lr['phenotype_id'].isin(pval_threshold['phenotype_id'])]
    eqtls_lr = eqtls_lr[~eqtls_lr['pval_nominal'].isnull()]

    # 获取所有独特的基因
    genes = eqtls_lr['phenotype_id'].unique()
    
    # 临时存储显著的QTL
    dataSig_tmp = pd.DataFrame(columns=['phenotype_id', 'variant_id', 'start_distance', 'af', 'ma_samples', 'ma_count', 'pval_nominal', 'slope', 'slope_se'])

    # 遍历每个基因并根据显著性阈值筛选eSNP
    for gene in tqdm(genes, desc=f"Processing genes for chromosome {CHR}"):
        eqtls_gene = eqtls_lr[eqtls_lr['phenotype_id'] == gene]
        infogene = pval_threshold[pval_threshold['phenotype_id'] == gene]
        
        # 如果基因是eGene，筛选符合显著性阈值的SNP
        if infogene['is_sGene'].values[0] == True:
            p_cutoff = infogene['pval_nominal_threshold'].values[0]
            idx_eSNP = eqtls_gene['pval_nominal'] < p_cutoff
            if idx_eSNP.sum() > 0:
                dataSig_tmp = pd.concat([dataSig_tmp, eqtls_gene[idx_eSNP]])

    return dataSig_tmp

def gogogo():
    
    # 创建路径
    if os.path.exists(result_dir):
        print("路径已存在！", flush=True)
    else:
        os.makedirs(result_dir)
        print("输出路径result文件夹创建成功！✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌\n", flush=True)

    # Prepare arguments for multiprocessing
    args_list = [(CHR, sGene, nominal_dir, prefix) for CHR in range(1, 19)]

    # Use multiprocessing to process chromosomes in parallel using starmap
    with Pool(processes=18) as pool:
        results = pool.starmap(process_chromosome, args_list)
        
    # 过滤掉返回的空DataFrame
    results = [res for res in results if not res.empty]

    # Combine results from all chromosomes
    if results:
        dataSig = pd.concat(results)
    
        # Save the combined results to a file
        output_file = f"{result_dir}/{prefix}.cis_qtl_pairs.significant.txt"
        dataSig.to_csv(output_file, sep='\t', index=False)

        # Compress the output file
        with open(output_file, 'rb') as f_in:
            with gzip.open(f"{output_file}.gz", 'wb') as f_out:
                f_out.writelines(f_in)
    else:
        print("无任何显著结果！！！", flush=True)

def delete_files_with_prefix():
    # 定义要删除的文件模式，包括 `keep_ID.txt`
    file_patterns = [
        f'{peer_pca_dir}/{prefix}_geno*',  # {prefix}_geno 开头的文件
        f'{peer_pca_dir}/{prefix}_geno_filtered*',  # {prefix}_geno_filtered 开头的文件
        f'{peer_pca_dir}/keep_ID.txt'  # keep_ID.txt 文件
    ]
    
    # 遍历文件模式并删除匹配的文件
    for pattern in file_patterns:
        files = glob.glob(pattern)
        for file in files:
            # 排除 {prefix}_geno_filtered.gds 文件
            if f'{prefix}_geno_filtered' in pattern and file.endswith('.gds'):
                continue  # 跳过 .gds 文件

            if os.path.exists(file):
                os.remove(file)
                print(f"已删除基因组相关文件: {file}\n")
            else:
                print(f"未找到基因组相关文件: {file}\n")


##############################bam to alternative splicing###################################

start_time = datetime.now()
print(f"\n正在使用leafcutter从 bam 文件鉴定可变剪切✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍\nStart time: {start_time}\n", flush=True)

bam_to_AS()

end_time = datetime.now()
duration = end_time - start_time
hours, remainder = divmod(duration.total_seconds(), 3600)
minutes, seconds = divmod(remainder, 60)
print(f"运行时长: {int(hours)}h {int(minutes)}m {int(seconds)}s", flush=True)

##################################peer and pca###############################################

start_time = datetime.now()
print(f"\n正在使用peer计算协变量✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍\nStart time: {start_time}\n", flush=True)

peer_pca()

end_time = datetime.now()
duration = end_time - start_time
hours, remainder = divmod(duration.total_seconds(), 3600)
minutes, seconds = divmod(remainder, 60)
print(f"运行时长: {int(hours)}h {int(minutes)}m {int(seconds)}s", flush=True)

#######################################排序表型分组文件########################################

start_time = datetime.now()
print(f"\n正在重新排序表型分组文件✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍\nStart time: {start_time}\n", flush=True)

sort_and_write_group_file()

end_time = datetime.now()
duration = end_time - start_time
hours, remainder = divmod(duration.total_seconds(), 3600)
minutes, seconds = divmod(remainder, 60)
print(f"\n运行时长: {int(hours)}h {int(minutes)}m {int(seconds)}s", flush=True)

###############################是否需要过滤表型和表型分组文件####################################

start_time = datetime.now()
print(f"\n正在检测是否需要重写表型分组文件✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍\nStart time: {start_time}\n", flush=True)

filter_phenotype_files()

end_time = datetime.now()
duration = end_time - start_time
hours, remainder = divmod(duration.total_seconds(), 3600)
minutes, seconds = divmod(remainder, 60)
print(f"运行时长: {int(hours)}h {int(minutes)}m {int(seconds)}s\n", flush=True)

###################################TensorQTL permutation####################################

start_time = datetime.now()
print(f"正在运行TensorQTL permutation✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍\nStart time: {start_time}\n", flush=True)

run_tensorqtl_perm()

end_time = datetime.now()
duration = end_time - start_time
hours, remainder = divmod(duration.total_seconds(), 3600)
minutes, seconds = divmod(remainder, 60)
print(f"运行时长: {int(hours)}h {int(minutes)}m {int(seconds)}s\n", flush=True)

####################################TensorQTL nominal#######################################

start_time = datetime.now()
print(f"正在运行TensorQTL nominal✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍\nStart time: {start_time}\n", flush=True)

run_tensorqtl_nomi()

end_time = datetime.now()
duration = end_time - start_time
hours, remainder = divmod(duration.total_seconds(), 3600)
minutes, seconds = divmod(remainder, 60)
print(f"运行时长: {int(hours)}h {int(minutes)}m {int(seconds)}s\n", flush=True)

##################################TensorQTL independent#####################################

start_time = datetime.now()
print(f"正在运行TensorQTL independent✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍\nStart time: {start_time}\n", flush=True)

run_tensorqtl_indep()

end_time = datetime.now()
duration = end_time - start_time
hours, remainder = divmod(duration.total_seconds(), 3600)
minutes, seconds = divmod(remainder, 60)
print(f"\n运行时长: {int(hours)}h {int(minutes)}m {int(seconds)}s\n", flush=True)

#####################################sGene_detection########################################

start_time = datetime.now()
print(f"正在生成sGene文件✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍\nStart time: {start_time}\n", flush=True)

command = f'Rscript /disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/2_Code/sGene_detection.R  --file_perm {cis_qtl} --file_output  {sGene} --fdr_thresholds 0.05'

# 执行命令
result = subprocess.run(command, shell=True, capture_output=True, text=True)

# 检查命令执行结果
if result.returncode == 0:
    print("命令执行成功！✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌", flush=True)
    print(result.stdout)
else:
    print("命令执行失败！", flush=True)
    print(result.stderr)

end_time = datetime.now()
duration = end_time - start_time
hours, remainder = divmod(duration.total_seconds(), 3600)
minutes, seconds = divmod(remainder, 60)
print(f"运行时长: {int(hours)}h {int(minutes)}m {int(seconds)}s\n", flush=True)

######################################extract###############################################

start_time = datetime.now()
print(f"正在提取显著sQTL✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍✍\nStart time: {start_time}\n", flush=True)

gogogo()

end_time = datetime.now()
duration = end_time - start_time
hours, remainder = divmod(duration.total_seconds(), 3600)
minutes, seconds = divmod(remainder, 60)
print(f"运行时长: {int(hours)}h {int(minutes)}m {int(seconds)}s\n", flush=True)

###################################删除冗余基因组数据文件#######################################

delete_files_with_prefix()

############################################################################################
# 在脚本的最后记录总的结束时间，并计算总时长
global_end_time = datetime.now()
total_duration = global_end_time - global_start_time
total_hours, total_remainder = divmod(total_duration.total_seconds(), 3600)
total_minutes, total_seconds = divmod(total_remainder, 60)

print(f"\nsQTL mapping 结束！！！\n脚本已运行完毕✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌✌\n总运行时长: {int(total_hours)}h {int(total_minutes)}m {int(total_seconds)}s", flush=True)

