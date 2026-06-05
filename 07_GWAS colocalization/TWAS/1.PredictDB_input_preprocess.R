# Prepare corresponding data(gene_annot/snp_annot/genotype_chr/expression_chr/covariates)==================
# create files------------------
library(GALLO)
library(data.table)
library(stringr)

tissues <- c(
  "F_lobe", 
  "T_lobe", 
  "c_cortex", 
  "c_medulla", 
  "O_lobe", 
  "P_lobe", 
  "e_cerebri", 
  "H_physis", 
  "c_striatum", 
  "nucleus", 
  "M_phalon",
  "lamus",
  "campus")

base_paths <- c(
  "/disk213/yangtao/GWAS_eQTL_association/TWAS/TWAS_application2.0/summary",
  "/disk213/yangtao/GWAS_eQTL_association/TWAS/TWAS_application2.0/weights",
  "/disk213/yangtao/GWAS_eQTL_association/TWAS/TWAS_application2.0/covariances"
)

for (tissue in tissues) {
  for (path in base_paths) {
    tissue_path <- file.path(path, tissue)
    dir.create(tissue_path, showWarnings = FALSE, recursive = TRUE)

    # 需要按染色体分子目录的路径
    if (grepl("summary|weights|covariances", path)) {
      for (chr in 1:18) {
        dir.create(str_glue("{tissue_path}/{chr}"), showWarnings = FALSE, recursive = TRUE)
      }
    }
  }
}


# gene_annotation------------------
qtf.inp <- import_gff_gtf(db_file="/disk223/hanhe/9_database/Sus_scrofa.Sscrofa11.1.115.gtf",file_type="gtf")
tissue_gene_annotation_dir <- "/disk213/yangtao/GWAS_eQTL_association/TWAS/TWAS_application2.0/tissue_gene_annotation"
dir.create(tissue_gene_annotation_dir, showWarnings = FALSE, recursive = TRUE)

for (tissue in tissues) {

  # tissue <- "Blood" # 测试

  expression <- data.frame(fread(paste0("/disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/",tissue,"_new/03_EXPRESSION/pharpv4_eQTL/peer_pca/",tissue,".expr_tmm_inv.bed.gz")))
  gene_annotation <- qtf.inp[which(qtf.inp$gene_id%in%expression$gene_id),]
  gene_annotation$gene_name[is.na(gene_annotation$gene_name)] <- gene_annotation$gene_id[is.na(gene_annotation$gene_name)]
  gene_annotation <- gene_annotation[,c(1,6,7,2,3,8)]
  colnames(gene_annotation) <- c("chr","gene_id","gene_name","start","end","gene_type")
  gene_annotation <- gene_annotation[match(expression$gene_id,gene_annotation$gene_id),]
  if (nrow(expression)==nrow(gene_annotation)) {
    print("right")
  } else {
    print("wrong")
  }
  fwrite(gene_annotation,paste0("/disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/5_TWAS/tissue_gene_annotation/",tissue,".gene_annot.txt"),sep="\t")
}


# snp/haplo_annotation/chr------------------
# 对rsid分染色体
# rsid <- function(i) {
#   setwd('/disk191/liucheng/FramGTEx_DATA/pigGTEx/rsid')
#   bcftools <- '/disk191/zzy/software/bcftools-1.12/bcftools'
#   system(paste0(bcftools,' view -Oz -r ',i,' 9823_GCA_000003025.6_current_ids.vcf.gz -o chr',i,'.vcf.gz'))
# }
# 从genotype_bim文件提取snp/haplo相关信息并匹配snp的rsid
snp_annot_fun <- function(tissue) {

  # tissue <- "Blood"
  
  library(data.table)
  library(stringr)

  plink2 <- "/disk223/hanhe/13_software/plink2/plink2"
  plink <- "/disk223/hanhe/13_software/plink/plink"

  input_prefix <- str_glue("/disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/1_VCF/chr_all_pharpv4")
  dna_dir <- str_glue("/disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/5_TWAS/tissue_genotype/{tissue}")
  snp_annot_dir <- str_glue("/disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/5_TWAS/tissue_snp_annotation/{tissue}")
  genotype_matrix_dir <- str_glue("/disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/5_TWAS/tissue_genotype_matrix/{tissue}")
  
  dir.create(dna_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(snp_annot_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(genotype_matrix_dir, showWarnings = FALSE, recursive = TRUE)

  meta_info <- fread(str_glue("/disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/{tissue}_new/meta_info.txt"), header = FALSE)[,1]
  fwrite(meta_info, str_glue("{dna_dir}/keep_id.txt"), col.names = FALSE)

  # 提取出组织的各样本
  cmd <- str_glue("{plink2} --bfile {input_prefix} --keep {dna_dir}/keep_id.txt --make-bed --out {dna_dir}/{tissue}_all")
  system(cmd)

  # 保留单碱基 SNP
  cmd <- str_glue("{plink2} --bfile {dna_dir}/{tissue}_all --snps-only --make-bed --out {dna_dir}/{tissue}_all_snps_only")
  system(cmd)

  # 过滤
  cmd <- str_glue("{plink2} --bfile {dna_dir}/{tissue}_all_snps_only --maf 0.05 --hwe 1e-6 --make-bed --out {dna_dir}/{tissue}_clean")
  system(cmd)

  file.remove(str_glue("{dna_dir}/{tissue}_all{ext}", ext = c(".bed", ".bim", ".fam", ".log", "_snps_only.bed", "_snps_only.bim", "_snps_only.fam", "_snps_only.log")))

  # 改写 fam 样本ID格式
  fam <- fread(str_glue("{dna_dir}/{tissue}_clean.fam"), header = FALSE)

  expression <- data.frame(fread(paste0("/disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/",tissue,"_new", "/03_EXPRESSION/pharpv4_eQTL/peer_pca/",tissue,".expr_tmm_inv.bed.gz")), check.names = FALSE)

  id_rank <- colnames(expression)[5:ncol(expression)]
  fam <- fam[match(id_rank, V2)]

  fam$V2 <- gsub("-", "", fam$V2)
  fwrite(fam, str_glue("{dna_dir}/{tissue}_clean.fam"), sep = "\t", col.names = FALSE)


  # 改写 bim 文件编码格式
  bim <- fread(str_glue("{dna_dir}/{tissue}_clean.bim"), header = FALSE)
  # head(bim)
  bim[, V2 := paste0(V1, "_", V4)]
  # head(bim)
  fwrite(bim, str_glue("{dna_dir}/{tissue}_clean.bim"), sep = "\t", col.names = FALSE)


  for (chr in 1:18) {

    # chr <- 1 # 测试

    chr_prefix <- str_glue("{dna_dir}/chr{chr}")

    # 1) 拆分 plink bed
    cmd <- str_glue("{plink2} --bfile {dna_dir}/{tissue}_clean --chr {chr} --make-bed --out {chr_prefix}")
    system(cmd)

    # 2) 生成 snp annotation
    bim <- fread(str_glue("{chr_prefix}.bim"))

    snp_annot <- bim[, .(
      chromosome = V1,
      pos        = V4,
      varID      = V2,
      ref_vcf    = V6,
      alt_vcf    = V5,
      rsid       = V2
    )]

    fwrite(snp_annot, str_glue("{snp_annot_dir}/{tissue}.snp_annot.chr{chr}.txt"), sep = "\t")


    # 3) 生成 raw 并处理
    cmd <- str_glue("{plink} --bfile {chr_prefix} --recode A --out {chr_prefix}")
    system(cmd)

    raw <- fread(str_glue("{chr_prefix}.raw"))
    raw <- t(raw)
    colnames(raw) <- raw[2,]
    raw <- raw[-(1:6),]
    rownames(raw) <- as.character(substr(rownames(raw),1,nchar(rownames(raw))-2))
    raw <- cbind(rownames(raw),raw)
    colnames(raw)[1] <- "varID"

    fwrite(raw, str_glue("{genotype_matrix_dir}/{tissue}.genotype.chr{chr}.txt"), sep = "\t", row.names = FALSE)
  }
}


library(parallel)
cl <- makeCluster(55)
system.time(res <- parLapply(cl,c("Blood", "Bone", "Cecum", "Duodenum", "Ileum", "LDM", "Liver", "Prostate", "RF", "SF", "Testis"),snp_annot_fun))
stopCluster(cl)

# snp_annot <- function(i) {
#   library(data.table)
#   tissues <- c(
#   "Blood", 
#   "Bone", 
#   "Cecum", 
#   "Duodenum", 
#   "Ileum", 
#   "LDM", 
#   "Liver", 
#   "Prostate", 
#   "RF", 
#   "SF", 
#   "Testis")
#   for (tissue in tissues) {

#     snp_annotation <- data.frame(fread(paste0("/disk191/liucheng/FramGTEx_DATA/pigGTEx/genotype/SNP/",tissue,"/chr",i,".bim")))
#     snp_annotation <- snp_annotation[,c(1,4,2,6,5,2)]
#     colnames(snp_annotation) <- c("chromosome","pos","varID","ref_vcf","alt_vcf","rsid")
    
#     rsid <- data.frame(fread(paste0("/disk191/liucheng/FramGTEx_DATA/pigGTEx/rsid/chr",i,".vcf.gz"),skip = 450))
#     rsid <- rsid[nchar(rsid$ALT)==1 & nchar(rsid$REF)==1,]
#     match_row <- snp_annotation$pos%in%rsid$POS
#     snp_annotation$rsid[match_row] <- rsid$ID[match(snp_annotation$pos[match_row],rsid$POS)]
#     fwrite(snp_annotation, paste0("/disk211/liucheng/TWASmethod.haplo_8.30/pigGTEx/PredictDB/SNP/tissue_snp_annotation/",tissue,"/",tissue,".snp_annot.chr",i,".txt"),sep="\t")
#   }
# }


# haplo_annot <- function(i) {
#   haplo <- "SW_20"
#   library(data.table)
#   tissues <- c('Adipose','Artery','Blastocyst','Blastomere','Blood','Brain','Cartilage','Colon','Duodenum','Embryo','Fetal_thymus','Frontal_cortex','Heart','Hypothalamus','Ileum','Jejunum','Kidney','Large_intestine','Liver','Lung','Lymph_node','Macrophage','Milk','Morula','Muscle','Oocyte','Ovary','Pituitary','Placenta','Small_intestine','Spleen','Synovial_membrane','Testis','Uterus')
#   for (tissue in tissues) {
#     snp_annotation <- data.frame(fread(paste0("/disk191/liucheng/FramGTEx_DATA/pigGTEx/genotype/Haplotype/",haplo,"/",tissue,"/chr",i,".bim")))
#     snp_annotation <- snp_annotation[,c(1,4,2,6,5,2)]
#     colnames(snp_annotation) <- c("chromosome","pos","varID","ref_vcf","alt_vcf","rsid")
#     fwrite(snp_annotation, paste0("/disk211/liucheng/TWASmethod.haplo_8.30/pigGTEx/PredictDB/Haplotype/",haplo,"/tissue_snp_annotation/",tissue,"/",tissue,".snp_annot.chr",i,".txt"),sep="\t")
#   }
# }


# genotype/chr------------------
# 将vcf.gz拆分染色体并转码为raw012编码
# chr_raw <- function(tissue) {
#   setwd(paste0("/disk191/liucheng/FramGTEx_DATA/pigGTEx/genotype/SNP/",tissue))
#   bcftools <- '/disk191/zzy/software/bcftools-1.12/bcftools'
#   plink<-'/disk191/chenzt/software/plink'
#   for (i in 1:18) {
#     system(paste0(bcftools,' view -Oz -r ',i,' /disk191/liucheng/FramGTEx_DATA/pigGTEx/genotype/VCF_tissues/',tissue,'.filtered_maf0.05_mac6.geno.vcf.gz -o chr',i,'.vcf.gz'))
#     system(paste0(plink," --vcf chr",i,".vcf.gz --recodeA --double-id --out chr",i))
#   }
# }

# 将raw文件处理成输入格式
# geno_SNP_fun <- function(tissue){
#   library(data.table)
#   for (i in 1:18) {
#     genotype <- fread(paste0("/disk191/liucheng/FramGTEx_DATA/pigGTEx/genotype/SNP/",tissue,"/chr",i,".raw"))
#     genotype <- t(genotype)
#     colnames(genotype) <- genotype[1,]
#     genotype <- genotype[-(1:6),]
#     rownames(genotype) <- as.character(substr(rownames(genotype),1,nchar(rownames(genotype))-2))
#     genotype <- cbind(rownames(genotype),genotype)
#     colnames(genotype)[1] <- "varID"
#     fwrite(genotype,paste0("/disk211/liucheng/TWASmethod.haplo_8.30/pigGTEx/PredictDB/SNP/tissue_genotype_matrix/",tissue,"/",tissue,".genotype.chr",i,".txt"), row.names = F, sep = "\t")
#   }
# }
# geno_haplo <- function(tissue){
#   haplo <- "SW_20"
#   library(data.table)
#   for (i in 1:18) {
#     genotype <- fread(paste0("/disk191/liucheng/FramGTEx_DATA/pigGTEx/genotype/Haplotype/",haplo,"/",tissue,"/chr",i,".raw"))
#     genotype <- t(genotype)
#     colnames(genotype) <- genotype[2,]
#     genotype <- genotype[-(1:6),]
#     rownames(genotype) <- as.character(substr(rownames(genotype),1,nchar(rownames(genotype))-2))
#     genotype <- cbind(rownames(genotype),genotype)
#     colnames(genotype)[1] <- "varID"
#     fwrite(genotype,paste0("/disk211/liucheng/TWASmethod.haplo_8.30/pigGTEx/PredictDB/Haplotype/",haplo,"/tissue_genotype_matrix/",tissue,"/",tissue,".genotype.chr",i,".txt"), row.names = F, sep = "\t")
#   }
# }


# expression------------------
express_fun <- function(tissue){
  library(data.table)
  # tissue <- "Blood" # 测试
  tissue_expression_dir <- "/disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/5_TWAS/tissue_expression"
  dir.create(tissue_expression_dir, showWarnings = FALSE, recursive = TRUE)

  expression <- data.frame(fread(paste0("/disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/",tissue,"_new", "/03_EXPRESSION/pharpv4_eQTL/peer_pca/",tissue,".expr_tmm_inv.bed.gz")), check.names = FALSE)
  colnames(expression) <- gsub("-", "", colnames(expression))
  expression <- expression[,-(1:3)]
  colnames(expression)[1] <- "Gene_Name"
  n <- expression$Gene_Name
  expression_transpose <- data.frame(t(expression[,-1]))
  colnames(expression_transpose) <- n
  write.table(expression_transpose,paste0(tissue_expression_dir,"/",tissue,".transformed_expression.txt"), sep = "\t", row.names = T)
}

library(parallel)
cl <- makeCluster(22)
system.time(res <- parLapply(cl,c("Blood", "Bone", "Cecum", "Duodenum", "Ileum", "LDM", "Liver", "Prostate", "RF", "SF", "Testis"),express_fun))
stopCluster(cl)


# Calculate peer covariates------------------
# 已有计算过的pc&peer只需处理格式
tissue_covar_dir <- "/disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/5_TWAS/tissue_covar"
dir.create(tissue_covar_dir, showWarnings = FALSE, recursive = TRUE)

for (tissue in tissues) {
  # tissue <- "Blood" # 测试
  covariates <- read.table(paste0("/disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/",tissue,"_new/03_EXPRESSION/pharpv4_eQTL/peer_pca/",tissue,".covariates.txt"), check.names = FALSE)
  colnames(covariates) <- gsub("-", "", colnames(covariates))
  write.table(covariates,paste0(tissue_covar_dir,"/",tissue,".covariates.txt"),sep = "\t")
}



# # Train the models==================
# library(parallel)
# cl <- makeCluster(18)
# system.time(res <- parLapply(cl,1:18,A))
# stopCluster(cl)

# library(parallel)
# cl <- makeCluster(34)
# system.time(res <- parLapply(cl,c('Adipose','Artery','Blastocyst','Blastomere','Blood','Brain','Cartilage','Colon','Duodenum','Embryo','Fetal_thymus','Frontal_cortex','Heart','Hypothalamus','Ileum','Jejunum','Kidney','Large_intestine','Liver','Lung','Lymph_node','Macrophage','Milk','Morula','Muscle','Oocyte','Ovary','Pituitary','Placenta','Small_intestine','Spleen','Synovial_membrane','Testis','Uterus'),A))
# stopCluster(cl)

# library(parallel)
# cl <- makeCluster(10)
# system.time(res <- parLapply(cl,c('Adipose','Artery','Blastocyst','Blastomere','Blood','Brain','Cartilage','Colon','Duodenum','Embryo'),A))
# stopCluster(cl)

# library(parallel)
# cl <- makeCluster(10)
# system.time(res <- parLapply(cl,c('Fetal_thymus','Frontal_cortex','Heart','Hypothalamus','Ileum','Jejunum','Kidney','Large_intestine','Liver','Lung'),A))
# stopCluster(cl)

# library(parallel)
# cl <- makeCluster(14)
# system.time(res <- parLapply(cl,c('Lymph_node','Macrophage','Milk','Morula','Muscle','Oocyte','Ovary','Pituitary','Placenta','Small_intestine','Spleen','Synovial_membrane','Testis','Uterus'),A))
# stopCluster(cl)

source /disk211/public/anaconda3/bin/activate /disk211/public/anaconda3/envs/labBase




library(RSQLite)
con <- dbConnect(RSQLite::SQLite(),'/disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/5_TWAS/dbs/LinQuan_Blood_new_ElasticNet_models_filtered_signif.db')
tables <- dbListTables(con)
data1 <- dbReadTable(con,'construction')
data2 <- dbReadTable(con,'model_summaries')
data3 <- dbReadTable(con,'sample_info')
data4 <- dbReadTable(con,'weights')

length(unique(data4$gene))
