import pandas as pd
import os
import subprocess
import multiprocessing
import argparse
import sys
import shutil  

def parse_args():
    parser = argparse.ArgumentParser(
        description='######################################################\n'
                    '#                                                    #\n'
                    '#                       ASE分析                      #\n'
                    '#                                                    #\n'
                    '######################################################\n\n'
                    '等位基因特异性表达(Allele-Specific Expression, ASE)分析工具\n'
                    '此脚本使用phASER软件对RNA-seq数据进行ASE分析。\n'
                    '它处理每个样本的BAM文件，并使用VCF文件进行基因型分型和相位。\n',
        formatter_class=argparse.RawTextHelpFormatter,
        epilog='示例用法:\n'
               'python ASE.py --bam_dir /path/to/bam_files --input_vcf /path/to/variants.vcf.gz \\\n'
               '              --meta_info /path/to/samples.txt --out_dir /path/to/output\n\n'
               '元信息文件格式:\n'
               '第一列必须是样本ID，每行一个样本。\n'
               '例如:\n'
               'sample1 other_info1\n'
               'sample2 other_info2\n'
               '...\n\n'
               '注意: 本脚本会为每个样本创建独立的输出目录和日志文件。'
    )
    
    # 必需参数
    required = parser.add_argument_group('必需参数')
    required.add_argument('--bam_dir', type=str, required=True, 
                         help='BAM文件目录路径。脚本将在此目录下查找如下格式的文件：\n'
                              '/bam_dir/sample_id/sample_id_STARAligned.sortedByCoord.out.filtered.bam\n'
                              '示例: /disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/Blood_new/02_SORTEDBAM')
    required.add_argument('--tissue', type=str, required=True, 
                         help='组织名称，结果会以其为前缀，并且以其为前缀寻找该组织的eQTL结果\n'
                              '示例: Blood')
    required.add_argument('--input_vcf', type=str, required=True, 
                         help='输入VCF文件路径。此文件应包含所有样本的基因型信息。\n'
                              '示例: /disk228/weiran/Laowai_pig/11_mapping/05_beagle_pharpv4_impu/chr_all_15ID.pharpv4.vcf.gz')
    required.add_argument('--meta_info', type=str, required=True, 
                         help='包含样本信息的元数据文件路径。第一列必须是样本ID。\n'
                              '示例: /disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/Blood_new/meta_info.txt')
    required.add_argument('--out_dir', type=str, required=True, 
                         help='输出目录路径。每个样本将在此目录下创建一个子目录。\n'
                              '示例: /disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/Blood_new/ASE')
                              
    # 可选参数
    optional = parser.add_argument_group('可选参数')
    optional.add_argument('--threads', type=int, default=10,
                         help='最大并行处理线程数 (默认: 10，或系统CPU核心数，取较小值)')
    
    # 确保没有参数时显示帮助信息
    if len(sys.argv) == 1:
        parser.print_help(sys.stderr)
        sys.exit(1)
    
    # 解析参数
    args = parser.parse_args()
    
    # 如果 --out_dir 不存在，则创建该路径
    if not os.path.exists(args.out_dir):
        os.makedirs(args.out_dir)
        print(f"Created output directory: {args.out_dir}")
    else:
        print(f"Output directory already exists: {args.out_dir}")
        
    return args

args = parse_args()

bam_dir = args.bam_dir
input_vcf = args.input_vcf
meta_info_file = args.meta_info
out_dir = args.out_dir
threads_max = args.threads
tissue = args.tissue

if not os.path.exists(input_vcf):
    raise FileNotFoundError(f"The input VCF file {input_vcf} does not exist.")
if not os.path.exists(meta_info_file):
    raise FileNotFoundError(f"The meta_info file {meta_info_file} does not exist.")

phase_dir = f"{out_dir}/1_phase"
gene_ae_dir = f"{out_dir}/2_gene_ae"
expr_matrix_dir = f"{out_dir}/3_expr_matrix"

# 读取meta_info文件，提取sample信息
def read_meta_info(meta_file):
    samples = []
    with open(meta_file, 'r') as f:
        for line in f:
            # 假设第一列是sample名称
            if line.strip():  # 确保不是空行
                sample = line.strip().split()[0]  # 获取第一列
                samples.append(sample)
    return samples

def phasing(sample):
    
    individual_out_dir = f"{phase_dir}/{sample}"
    
    if not os.path.exists(individual_out_dir):
        os.makedirs(individual_out_dir)
        print(f"Created output directory for sample {sample}: {individual_out_dir}")
    else:
        print(f"Output directory for sample {sample} already exists: {individual_out_dir}")
        
    # 设置日志文件路径
    log_file = f"{individual_out_dir}/{sample}_phasing.log"
    
    bam = f"{bam_dir}/{sample}/{sample}_STARAligned.sortedByCoord.out.filtered.bam"

    tmp_dir = f"{individual_out_dir}/{sample}_tmp"
    
    if not os.path.exists(tmp_dir):
        os.makedirs(tmp_dir)
        print(f"Created temporary directory for sample {sample}: {tmp_dir}")
    else:
        print(f"Temporary directory for sample {sample} already exists: {tmp_dir}")
    
    # 检查bam文件是否存在
    if not os.path.exists(bam):
        print(f"Warning: BAM file for sample {sample} does not exist at path: {bam}")
        return f"BAM file not found for sample {sample}"

    phasing_command = f"""
        python /disk191/hanhe/software/phASER/phaser/phaser.py \
            --vcf {input_vcf} \
            --bam {bam} \
            --paired_end 1 \
            --mapq 255 \
            --baseq 10 \
            --sample {sample} \
            --threads 8 \
            --temp_dir {tmp_dir} \
            --gw_phase_vcf 1 \
            --o {individual_out_dir}/{sample} \
            > {log_file} 2>&1
        """
    
    print(f"Running phasing command for sample {sample}: {phasing_command}")
    
    try:
        subprocess.run(phasing_command, shell=True, check=True)
        # 成功运行后，删除临时目录
        if os.path.exists(tmp_dir):
            try:
                shutil.rmtree(tmp_dir)
                print(f"Successfully removed temporary directory for sample {sample}: {tmp_dir}")
            except Exception as e:
                print(f"Warning: Failed to remove temporary directory for sample {sample}: {e}")
        return f"Phasing completed for sample {sample}, temporary files removed"
    except subprocess.CalledProcessError as e:
        print(f"Error processing sample {sample}: {e}")
        return f"Error processing sample {sample}: {e}"
    

def gene_ae(sample):

    individual_out_dir = f"{phase_dir}/{sample}"
    
    gene_ae_command = f"""
        python /disk191/hanhe/software/phASER/phaser_gene_ae/phaser_gene_ae.py \
            --haplotypic_counts {individual_out_dir}/{sample}.haplotypic_counts.txt \
            --features /disk191/hanhe/software/SSC114_4.genes.bed \
            --o {gene_ae_dir}/{sample}_phaser.gene_ae.txt
        """
        
    print(f"Running gene ae command for sample {sample}: {gene_ae_command}")
    try:
        subprocess.run(gene_ae_command, shell=True, check=True)
        return f"Gene ae completed for sample {sample}"
    except subprocess.CalledProcessError as e:
        print(f"Error processing sample {sample}: {e}")
        return f"Error processing sample {sample}: {e}"


def process_sample(sample):
    """
    对单个样本依次进行phasing和gene_ae处理
    """
    # 先执行phasing
    phasing_result = phasing(sample)
    print(phasing_result)
    
    # 定义haplotypic_counts文件路径
    individual_out_dir = f"{phase_dir}/{sample}"
    haplotypic_counts_file = f"{individual_out_dir}/{sample}.haplotypic_counts.txt"
    
    # 通过检查haplotypic_counts.txt文件是否存在来判断phasing是否成功
    if os.path.exists(haplotypic_counts_file):
        gene_ae_result = gene_ae(sample)
        print(gene_ae_result)
        return f"Sample {sample} processing completed: Phasing and Gene AE"
    else:
        print(f"Warning: Haplotypic counts file not found for sample {sample}: {haplotypic_counts_file}")
        return f"Sample {sample} processing incomplete: Phasing failed or haplotypic counts file not generated"

def expr_matrix():
    """
    处理表达矩阵，使用gene_ae_dir中所有样本的输出作为输入
    """

    # 检查gene_ae_dir中的文件数量是否与样本数量一致
    gene_ae_files = [f for f in os.listdir(gene_ae_dir) if f.endswith('_phaser.gene_ae.txt')]
    num_gene_ae_files = len(gene_ae_files)
    num_samples = len(sample_list)
    
    print(f"Found {num_gene_ae_files} gene AE files and {num_samples} samples.")
    
    if num_gene_ae_files != num_samples:
        raise ValueError(f"Number of gene AE files ({num_gene_ae_files}) does not match number of samples ({num_samples}). Some samples may have failed processing.")
    
    expr_matrix_command = f"""
        python /disk191/hanhe/software/phASER/phaser_pop/phaser_expr_matrix.py \
            --gene_ae_dir {gene_ae_dir} \
            --features /disk191/hanhe/software/SSC114_4.genes.bed \
            --t 4 \
            --o {expr_matrix_dir}/{tissue}.phaser_expr
        """
    
    print(f"Running expression matrix command for tissue {tissue}: {expr_matrix_command}")
    try:
        subprocess.run(expr_matrix_command, shell=True, check=True)
        return f"Expression matrix generation completed"
    except subprocess.CalledProcessError as e:
        print(f"Error generating expression matrix: {e}")
        return f"Error generating expression matrix: {e}"

####################################################
# 读取meta_info文件中的样本列表并提取第一列作为sample
sample_list = read_meta_info(meta_info_file)

print(f"Found {len(sample_list)} samples in the meta info file.")
if len(sample_list) == 0:
    raise ValueError("No samples found in the meta info file. Please check the format.")

# 创建phase_dir目录
if not os.path.exists(phase_dir):
    os.makedirs(phase_dir)
    print(f"Created phase directory: {phase_dir}")
else:
    print(f"Phase directory already exists: {phase_dir}")

# 创建gene_ae_dir目录
if not os.path.exists(gene_ae_dir):
    os.makedirs(gene_ae_dir)
    print(f"Created gene AE directory: {gene_ae_dir}")
else:
    print(f"Gene AE directory already exists: {gene_ae_dir}")

# 设置多线程数
num_processes = min(threads_max, multiprocessing.cpu_count())
print(f"Using {num_processes} processes for parallel execution.")

# 使用多线程处理样本，直接调用process_sample函数处理每个样本的phasing和gene_ae
with multiprocessing.Pool(processes=num_processes) as pool:
    results = pool.map(process_sample, sample_list)

# 输出个体处理结果
for result in results:
    print(result)
    
# 检查所有样本是否都完成了gene_ae处理
print("\nChecking gene_ae completion status...")
gene_ae_files = [f for f in os.listdir(gene_ae_dir) if f.endswith('_phaser.gene_ae.txt')]
num_gene_ae_files = len(gene_ae_files)
num_samples = len(sample_list)

print(f"Found {num_gene_ae_files} gene AE files out of {num_samples} samples.")

# 创建expr_matrix_dir目录
if not os.path.exists(expr_matrix_dir):
    os.makedirs(expr_matrix_dir)
    print(f"Created expression matrix directory: {expr_matrix_dir}")
else:
    print(f"Expression matrix directory already exists: {expr_matrix_dir}")

# 如果gene_ae文件数量与样本数量一致，执行表达矩阵生成
if num_gene_ae_files == num_samples:
    print("\nAll samples have completed gene_ae processing. Proceeding to expression matrix generation.")
    expr_result = expr_matrix()
    print(expr_result)
else:
    print(f"\nWARNING: Only {num_gene_ae_files} out of {num_samples} samples have completed gene_ae processing.")
    print("Expression matrix generation will be skipped.")
    print("Check the logs for errors in the failed samples.")
    
print("\nASE analysis pipeline completed.")