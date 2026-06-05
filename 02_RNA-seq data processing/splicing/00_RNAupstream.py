###################################################################################
###########################ALL IN ONE FOR RNA-SEQ##################################
###############################AUTHOR:YUPF#########################################
#################################2024.9.26#########################################
################################UPSTREAM+GTX#######################################
#################此脚本需配合多线程提交脚本00_upstream_run.pl共同使用####################
###################################################################################

import os
import time
import argparse
import subprocess
import logging

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='RNAseq pipeline', formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument('--name','-n',type=str, default='adata', help='自定义的的样本名称，可以是run name，也可以自定义')
    parser.add_argument('--path','-p',type=str, default='./', help='fastq的路径文件夹')
    parser.add_argument('--file', '-f',type=str, default='./', help='fastq file name, fastq文件的名称前缀（一般可能为run name）')
    parser.add_argument('--outdir','-o',type=str, default='./', help='outdir path, 输出文件夹, 会在此文件夹下生成层级目录')
    parser.add_argument('--singleparied','-s',type=str, default='PARIED', help='single/paired, 单端or双端，决定分析中不同的参数,默认为双端')
    parser.add_argument('--gtx','-g',type=str, default='yes', help='是否使用gtx进行callsnp，默认则为yes，如果要call，服务器中最多同时20个gtx运行，注意提交次数，建议最多提交5个多线程')
    parser.add_argument('--vcf', '-v',type=str, required=False)
    parser.add_argument('--indvcf',type=str, required=False)
    parser.add_argument('--index',type=str, required=False, default='/disk212/yupf/database/scRNA-seq/SsDuroc/STAR_para', help='default=/disk212/yupf/database/scRNA-seq/SsDuroc/STAR_para')
    parser.add_argument('--fasta',type=str, required=False, default='/disk212/yupf/database/scRNA-seq/SsDuroc/fasta/Sus_scrofa.Sscrofa11.1.dna.toplevel.fa', help = 'default=/disk212/yupf/database/scRNA-seq/SsDuroc/fasta/Sus_scrofa.Sscrofa11.1.dna.toplevel.fa')
    parser.add_argument('--gtf',type=str, required=False, default='/disk211/hanhe/9_database/Sus_scrofa.Sscrofa11.1.112.gtf', help = 'default=/disk211/hanhe/9_database/Sus_scrofa.Sscrofa11.1.112.gtf')
    args = parser.parse_args()

### global variables
path=args.path
name=args.name
file=args.file
outdir=args.outdir
pair=args.singleparied
check=args.outdir+"/CHECK"
star_index=args.index
vcf=args.vcf
gtf=args.gtf
fasta=args.fasta
trimmomatic="/disk211/public/anaconda3/envs/labBase/share/trimmomatic-0.39-2"
gtx=args.gtx
GATK='/disk191/zzy/software/gatk-4.2.0.0/gatk'

### outputfile
indvcf = args.indvcf if args.indvcf else f"{outdir}/04_SNPCALLING/vcf/{name}_DNA.vcf"
bam_star=f"{outdir}/02_SORTEDBAM/{name}/{name}_STARAligned.sortedByCoord.out.bam"
bam_spilt=f"{outdir}/02_SORTEDBAM/{name}/{name}_spilt_STARAligned.sortedByCoord.out.bam"
bam_bqsr=f"{outdir}/02_SORTEDBAM/{name}/{name}_spilt_bqsr.sortedByCoord.out.bam"
bam_filter=f"{outdir}/02_SORTEDBAM/{name}/{name}_STARAligned.sortedByCoord.out.filtered.bam"
bqsrOutrecal=f"{outdir}/02_SORTEDBAM/{name}/{name}_spilt_bqsr.bam.recal.grp"
gvcf=f'{outdir}/04_SNPCALLING/gVCF/{name}.g.vcf'
assembled_gtf=f'{outdir}/03_EXPRESSION/gtf/{name}_assembled_transcripts.gtf'
tpm=f'{outdir}/03_EXPRESSION/stringtie/{name}.tsv'
count=f'{outdir}/03_EXPRESSION/featurecount/{name}.featureCounts.txt'

### add check and log
checkfile=f'{check}/{name}check.txt'
logging.basicConfig(filename=f'{outdir}/LOG/{name}.log',format='%(asctime)s - %(levelname)s - %(message)s', level=logging.INFO)

### log info function
def log_info(proc):
    while  True:
        output = proc.stdout.readline().decode('utf-8')
        if output == '' and proc.poll() is not None:
            break
        logging.info(output.strip())
    proc.wait()

### extract vcf from genotype file
# cmd0=f"bcftools view -s {name} {vcf} --threads 50 -Ov > {indvcf} && tabix {indvcf}"
cmd0=f"bcftools view -s {name} {vcf} --threads 50 -Ov > {indvcf}"

### CMD for double paired upstream
cmd1=f"trimmomatic PE -phred33 {path}/{file}_1.*.gz {path}/{file}_2.*.gz {outdir}/00_QC/{name}_1.clean.fq.gz {outdir}/00_QC/{name}_1_unpaired.fastq.gz {outdir}/00_QC/{name}_2.clean.fq.gz {outdir}/00_QC/{name}_2_unpaired.fastq.gz -threads 8 \
    ILLUMINACLIP:{trimmomatic}/adapters/TruSeq3-PE.fa:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36 && \
    STAR \
    --genomeDir {star_index} \
    --sjdbGTFfile {gtf} \
    --readFilesIn {outdir}/00_QC/{name}_1.clean.fq.gz {outdir}/00_QC/{name}_2.clean.fq.gz \
    --readFilesCommand zcat \
    --runThreadN 10 \
    --outSAMtype BAM SortedByCoordinate \
    --outFileNamePrefix {outdir}/02_SORTEDBAM/{name}/{name}_STAR \
    --outSAMattrRGline  ID:{name} SM:{name} LB:Bulk PL:illumina \
    --outSAMstrandField intronMotif \
    --outSAMunmapped Within \
    --outFilterMismatchNmax 3 \
    --twopassMode Basic \
    --chimSegmentMin 10 \
    --chimOutType Junctions \
    --chimOutJunctionFormat 1 \
    --outFilterType BySJout \
    --alignSJoverhangMin 8 \
    --alignSJDBoverhangMin 1 \
    --varVCFfile {indvcf} \
    --waspOutputMode SAMtag && \
    samtools view -@ 30 -h -q 225 {bam_star} | grep -v -w 'vw:i:[2-7]' | samtools view -@ 30 -b > {bam_filter} && \
    samtools index -@ 30 {bam_star} && \
    samtools index -@ 30 {bam_filter}"

cmd_novcf1=f'trimmomatic PE -phred33 {path}/{file}_1.*.gz {path}/{file}_2.*.gz {outdir}/00_QC/{name}_1.clean.fq.gz {outdir}/00_QC/{name}_1_unpaired.fastq.gz {outdir}/00_QC/{name}_2.clean.fq.gz {outdir}/00_QC/{name}_2_unpaired.fastq.gz -threads 8 \
    ILLUMINACLIP:{trimmomatic}/adapters/TruSeq3-PE.fa:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36 && \
    STAR \
    --genomeDir {star_index} \
    --sjdbGTFfile {gtf} \
    --quantMode TranscriptomeSAM \
    --outSAMtype BAM SortedByCoordinate \
    --outSAMunmapped Within \
    --readFilesCommand zcat \
    --outFilterMismatchNmax 3 \
    --readFilesIn {outdir}/00_QC/{name}_1.clean.fq.gz {outdir}/00_QC/{name}_2.clean.fq.gz \
    --outFileNamePrefix {outdir}/02_SORTEDBAM/{name}/{name}_STAR \
    --outSAMattrRGline  ID:{name} SM:{name} LB:Bulk PL:illumina && \
    samtools index -@ 10 {bam_star}'
    
### CMD for single paired upstream
cmd2=f"trimmomatic SE -phred33 {path}/{file}.*.gz {outdir}/00_QC/{name}.clean.fq.gz  -threads 8 \
    ILLUMINACLIP:{trimmomatic}/adapters/TruSeq3-PE.fa:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36 && \
    STAR \
    --genomeDir {star_index} \
    --sjdbGTFfile {gtf} \
    --readFilesIn {outdir}/00_QC/{name}.clean.fq.gz \
    --readFilesCommand zcat \
    --runThreadN 30 \
    --outSAMtype BAM SortedByCoordinate \
    --outFileNamePrefix {outdir}/02_SORTEDBAM/{name}/{name}_STAR \
    --outSAMattrRGline  ID:{name} SM:{name} LB:Bulk PL:illumina \
    --outSAMstrandField intronMotif \
    --outSAMunmapped Within \
    --outFilterMismatchNmax 3 \
    --twopassMode Basic \
    --chimSegmentMin 10 \
    --chimOutType Junctions \
    --chimOutJunctionFormat 1 \
    --outFilterType BySJout \
    --alignSJoverhangMin 8 \
    --alignSJDBoverhangMin 1 \
    --varVCFfile {indvcf} \
    --waspOutputMode SAMtag \
    samtools view -@ 30 -h -q 225 {bam_star} | grep -v -w 'vw:i:[2-7]' | samtools view -@ 30 -b > {bam_filter} && \
    samtools index -@ 30 {bam_star} && \
    samtools index -@ 30 {bam_filter}"

cmd_novcf2=f'trimmomatic SE -phred33 {path}/{file}.*.gz {outdir}/00_QC/{name}.clean.fq.gz  -threads 8 \
    ILLUMINACLIP:{trimmomatic}/adapters/TruSeq3-PE.fa:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36 && \
    STAR \
    --genomeDir {star_index} \
    --sjdbGTFfile {gtf} \
    --quantMode TranscriptomeSAM \
    --outSAMtype BAM SortedByCoordinate \
    --outSAMunmapped Within \
    --readFilesCommand zcat \
    --outFilterMismatchNmax 3 \
    --readFilesIn {outdir}/00_QC/{name}.clean.fq.gz \
    --outFileNamePrefix {outdir}/02_SORTEDBAM/{name}/{name}_STAR \
    --outSAMattrRGline  ID:{name} SM:{name} LB:Bulk PL:illumina && \
    samtools index -@ 10 {bam_star}'

### CMD for counts and tpm quantification
cmd3=f'stringtie -p 10 -e -B \
    -G {gtf} \
    -o {assembled_gtf} \
    -A {tpm} {bam_star} && \
    featureCounts -T 10 -p -t exon -g gene_id \
    -a {gtf} \
    -o {count} {bam_star}'

### gtx vc process
cmd4=f'{GATK} --java-options \"-Djava.io.tmpdir=./\" SplitNCigarReads --spark-runner LOCAL \
    -R {fasta} \
    -I {bam_star} \
    -O {bam_spilt} && \
    gtx bqsr -i {bam_spilt} \
    -o {bam_bqsr} \
    -r {fasta} \
    --bqsr {bqsrOutrecal} --known-sites /disk191/sharedata/dbsnp/pig_indel_build150.vcf.gz \
    --known-sites /disk191/sharedata/dbsnp/pig_snp_build150.vcf.gz && \
    gtx vc -r  {fasta} \
    -i {bam_bqsr} \
    -o {gvcf} \
    -g --tmp-dir {outdir}/04_SNPCALLING/gVCF/{name} -t 25 && \
    rm -r {outdir}/04_SNPCALLING/gVCF/{name}.g.vcf && rm {bam_spilt} '

### checkfile check running : if exist ,skip; else run
if os.path.exists(checkfile):
    print(f'{name} is running!')
else:
    os.chdir(check)
    with open(f'{name}check.txt', 'w') as f:
        pass
    print(f'*********run:{name} start*********')

### running upstream
    t1=time.time()
    os.chdir(path)
    os.makedirs(f'{outdir}/02_SORTEDBAM/{name}',exist_ok=True)
    os.makedirs(f'{outdir}/04_SNPCALLING/gVCF/',exist_ok=True)
    os.makedirs(f'{outdir}/04_SNPCALLING/gVCF/{name}',exist_ok=True)
    os.makedirs(f'{outdir}/04_SNPCALLING/vcf/',exist_ok=True)
    
    if vcf and indvcf:
        print('vcf and indvcf provided repeatedly, use indvcf')
        # # extract DNA vcf for WASP
    elif vcf:
        process0=subprocess.Popen(cmd0 , shell=True,  stdout=subprocess.PIPE, stderr=subprocess.STDOUT) 
        log_info(process0)
    elif indvcf:
        pass
    else:
        cmd1=cmd_novcf1
        cmd2=cmd_novcf2
        
    if pair=='PAIRED':# #Paired end reads
        if gtx=='yes':
            process1 = subprocess.Popen(cmd1 + f' && ' + cmd4 + f' && rm -r {outdir}/04_SNPCALLING/gVcf/{name}', shell=True,  stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        else:
            process1 = subprocess.Popen(cmd1 , shell=True,  stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    else:# #Singled end reads
        if gtx=='yes':
            process1 = subprocess.Popen(cmd2 + f' && ' + cmd4 + f' && rm -r {outdir}/04_SNPCALLING/gVcf/{name}', shell=True,  stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        else:
            process1 = subprocess.Popen(cmd2 , shell=True,  stdout=subprocess.PIPE, stderr=subprocess.STDOUT)  
    log_info(process1)

### quantification
    process2 = subprocess.Popen(cmd3 , shell=True,  stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    log_info(process2)
    
    t2=time.time()
    t=(t2-t1)/60
    print(f'*********run:{name} done Consumption time:{t} mins*********\n')

### check if counts and tpm file exist
    if os.path.exists(f'{outdir}/03_EXPRESSION/featurecount/{name}.featureCounts.txt'):
        with open(f'{check}/{name}check.txt', 'w') as f:
            f.write(f"{name} expression completed!")
    else:
        with open(f'{check}/{name}check.txt', 'w') as f:
            f.write(f"{name} expression failed!")

### check if gvcf file exist
    if gtx=='yes':
        if os.path.exists(f'{outdir}/04_SNPCALLING/gVCF/{name}/{name}.g.vcf'):
            with open(f'{check}/{name}check.txt', 'w') as f:
                f.write(f"{name} snp calling completed!")
        else:
            with open(f'{check}/{name}check.txt', 'w') as f:
                f.write(f"{name} snp calling failed!")

