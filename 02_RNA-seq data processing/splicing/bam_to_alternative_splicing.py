import os
import argparse
import subprocess
import pybedtools
import pandas as pd
from datetime import datetime

# 定义函数来处理命令行参数
def parse_args():
    parser = argparse.ArgumentParser(
        description='######################################################\n'
                    '#                                                    #\n'
                    '#    从 bam 文件鉴定可变剪切，继而进行 sQTL 定位     #\n'
                    '#                                                    #\n'
                    '######################################################',
        formatter_class=argparse.RawTextHelpFormatter
    )
    
    # 必需参数
    required = parser.add_argument_group('必需参数')
    required.add_argument('--bam_dir', required=True, help='bam文件所在的文件夹路径')
    required.add_argument('--sample_participant_map', required=True, help='一个包含两列内容的文本文件，第一列是bam文件的前缀，第二列是对应个体的基因组ID，以tab分隔')
    required.add_argument('--gene_exon', required=True, help='基因组外显子文件，使用 /disk211/hanhe/15_molQTL_mapping/alternative_splicing/04_gene_exon.py 脚本生成')
    required.add_argument('--genes_gtf', required=True, help='基因组基因信息文件，使用 /disk211/hanhe/15_molQTL_mapping/alternative_splicing/03_collapse_annotation.py 脚本生成')
    required.add_argument('--prefix', required=True, help='输出内容的前缀，通常为组织名，例如 Blood')
    required.add_argument('--out_dir', required=True, help='可变剪切表型结果输出路径，会在给定的路径下创建一个mol_phe文件夹')
    
    # 可选参数
    optional = parser.add_argument_group('可选参数')
    optional.add_argument('--min_clu_reads', required=False, type=str, default=30, help='Minimum number of reads supporting each cluster, default: 30')
    optional.add_argument('--min_clu_ratio', required=False, type=str, default=0.001, help='Minimum fraction of reads in a cluster that support a junction, default: 0.001')
    optional.add_argument('--max_intron_len', required=False, type=str, default=500000, help='Maximum intron length, default: 500,000')
    optional.add_argument('--num_pcs', required=False, type=str, default=15, help='Number of principal components to calculate, default: 15')
    optional.add_argument('--leafcutter_dir', required=False, type=str, default='/disk213/yangtao/software/leafcutter/', help='leafcutter directory, containing "clustering" directory, default: /disk211/hanhe/13_software/leafcutter')
    return parser.parse_args()

def generate_bam_list(bam_dir, out_dir):
    output_file = os.path.join(out_dir, 'bam_list.txt')
    with open(output_file, 'w') as f:
        for root, dirs, files in os.walk(bam_dir):
            for file in files:
                if file.endswith('STARAligned.sortedByCoord.out.filtered.bam'):   
                    f.write(os.path.join(root, file) + '\n')
    return output_file

# 获取命令行参数
args = parse_args()

# 提取参数
bam_dir = args.bam_dir
sample_participant_map = args.sample_participant_map
gene_exon = args.gene_exon
genes_gtf = args.genes_gtf
prefix = args.prefix
out_dir = args.out_dir
min_clu_reads = args.min_clu_reads
min_clu_ratio = args.min_clu_ratio
max_intron_len = args.max_intron_len
num_pcs = args.num_pcs
leafcutter_dir = args.leafcutter_dir

bam2junc_script = '/disk213/yangtao/eQTL/sQTL/2_Code/bam2junc.pl'
fastqtl_script = '/disk213/yangtao/eQTL/sQTL/2_Code/Revise_cluster_prepare_fastqtl.py'

# 检查必要参数是否提供并有效
if not os.path.isdir(bam_dir):
    raise ValueError(f"目录 {bam_dir} 不存在")
if not os.path.isfile(sample_participant_map):
    raise ValueError(f"文件 {sample_participant_map} 不存在")
if not os.path.isfile(gene_exon):
    raise ValueError(f"文件 {gene_exon} 不存在")
if not os.path.isfile(genes_gtf):
    raise ValueError(f"文件 {genes_gtf} 不存在")
if not os.path.isdir(out_dir):
    raise ValueError(f"目录 {out_dir} 不存在")

# 生成bam文件列表
start_time = datetime.now()
print(f"\n正在生成bam_list.txt文件……\nStart time: {start_time}", flush=True)

os.makedirs(out_dir, exist_ok=True)

bam_list_file = os.path.join(out_dir, 'bam_list.txt')
# 检查bam_list.txt是否已经存在，若存在则跳过生成
if not os.path.exists(bam_list_file):
    bam_list_file = generate_bam_list(bam_dir, out_dir)

end_time = datetime.now()
print(f"\nbam_list.txt已成功生成。\nEnd time: {end_time}", flush=True)
duration = end_time - start_time
hours, remainder = divmod(duration.total_seconds(), 3600)
minutes, seconds = divmod(remainder, 60)
print(f"运行时长: {int(hours)}h {int(minutes)}m {int(seconds)}s")

# 检查juncfiles.txt是否已经生成，若存在则跳过运行bam2junc.pl
juncfiles_file = os.path.join(out_dir, 'juncfiles.txt')
if not os.path.exists(juncfiles_file):
    start_time = datetime.now()
    print(f"\n正在运行bam2junc.pl脚本,将bam文件转化为junc文件并生成juncfiles.txt……\nStart time: {start_time}", flush=True)

    command = ['perl', bam2junc_script, '--bam_list', bam_list_file]
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"运行脚本出错: {result.stderr.strip()}", flush=True)

    end_time = datetime.now()
    print(f"\nbam文件已成功转化为junc文件，juncfiles.txt文件已成功生成。\nEnd time: {end_time}", flush=True)
    duration = end_time - start_time
    hours, remainder = divmod(duration.total_seconds(), 3600)
    minutes, seconds = divmod(remainder, 60)
    print(f"运行时长: {int(hours)}h {int(minutes)}m {int(seconds)}s", flush=True)
else:
    print(f"juncfiles.txt 已存在，跳过bam2junc.pl脚本。")

# 检查可变剪切表型文件是否存在，若存在则跳过运行fastqtl脚本
leafcutter_bed_file = os.path.join(out_dir, f'{prefix}.leafcutter.bed.gz')
PCs_file = os.path.join(out_dir, f'{prefix}.leafcutter.PCs.txt')

if not os.path.exists(leafcutter_bed_file) or not os.path.exists(PCs_file):
    start_time = datetime.now()
    print(f"\n正在运行Revise_cluster_prepare_fastqtl.py脚本，使用leafcutter鉴定可变剪切表型……\nStart time: {start_time}", flush=True)

    juncfiles_path = os.path.join(out_dir, 'juncfiles.txt')

    command = ['python3', fastqtl_script, juncfiles_path, gene_exon, genes_gtf, prefix, sample_participant_map, '--min_clu_reads', str(min_clu_reads), '--min_clu_ratio', str(min_clu_ratio), '--max_intron_len', str(max_intron_len), '--num_pcs', str(num_pcs), '--leafcutter_dir', leafcutter_dir, '--output_dir', out_dir]
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"运行脚本出错: {result.stderr.strip()}", flush=True)
    
    end_time = datetime.now()
    print(f"\n可变剪切表型信息已写入{prefix}.leafcutter.bed.gz文件，主成分计算结果已写入{prefix}.leafcutter.PCs.txt文件。\nEnd time: {end_time}", flush=True)
    duration = end_time - start_time
    hours, remainder = divmod(duration.total_seconds(), 3600)
    minutes, seconds = divmod(remainder, 60)
    print(f"运行时长: {int(hours)}h {int(minutes)}m {int(seconds)}s", flush=True)
else:
    print(f"{prefix}.leafcutter.bed.gz 和 {prefix}.leafcutter.PCs.txt 已存在，跳过fastqtl脚本。")

# 修改PCs文件个体ID以匹配基因组ID
if os.path.exists(PCs_file):
    bed_df = pd.read_csv(pybedtools.BedTool(leafcutter_bed_file).fn, sep='\t', header=0)
    PCs = pd.read_table(PCs_file, header=0)
    new_columns = bed_df.columns[4:]
    PCs.columns = list(PCs.columns[:1]) + list(new_columns)
    PCs.to_csv(PCs_file, sep='\t', index=False)

print("\n运行已结束！✌✌✌✌✌✌✌")
