### by Jinyan Teng (kingyan312@live.cn) on September 29, 2020
options(stringsAsFactors = FALSE)
library(edgeR)
library(peer)
library(preprocessCore)
#library(RNOmni)
library(data.table)
library(R.utils)
library(SNPRelate)
library(sva)
library(bladderbatch)
library("FactoMineR")
library("factoextra")
library(ggplot2)
#----------------------------------------------------------------------------
### functions
"%&%" = function(a, b) { paste0(a, b) }
# Transform rows to a standard normal distribution
inverse_normal_transform = function(x) {
    qnorm(rank(x) / (length(x)+1))
}
#----------------------------------------------------------------------------
# <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
### data input <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
# <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
ARGS <- commandArgs(trailingOnly = TRUE)
file_counts = ARGS[1] # Counts file. Row is gene, column is sample; rowname is gene id, colname is sample id
file_tpm = ARGS[2] # TPM file. Row is gene, column is sample; rowname is gene id, colname is sample id
tss_annot_file = ARGS[3] # TSS annotation file
gpath = ARGS[4] # Input data for genotype PCA. genotype data from imputation (VCF format)
tis = ARGS[5] # Prefix of output file, like tisue name
outpath = ARGS[6]

# tis = 'col'
# file_counts = '/disk191_2/yupf/GUT_RNA/04_SNPCALLING/eQTL/counts/'%&% tis %&%'_counts.txt'
# file_tpm = '/disk191_2/yupf/GUT_RNA/04_SNPCALLING/eQTL/tpm'%&% tis %&%'_tpm.txt'
# tss_annot_file = '/disk222/yupf/RNA-seq/prepare_eQTL/Sscrofa11.1.108.tss'
# gpath = '/disk191_2/yupf/GUT_RNA/04_SNPCALLING/eQTL/geno/'%&% tis %&%'/'
# mpath= '/disk191_2/yupf/GUT_RNA/04_SNPCALLING/eQTL/geno/'%&% tis %&%'/'%&% tis %&%'_project.txt'

# tis=strsplit(tis, "_")[[1]][1]
# tiss=tis

if (!file.exists(file_counts)) { stop("Can not find the file_counts") }
if (!file.exists(file_tpm)) { stop("Can not find the file_tpm") }
if (!file.exists(tss_annot_file)) { stop("Can not find the tss_annot_file") }
if (!file.exists(gpath)) { stop("Can not find the genotype_path") }

setwd(outpath)
#----------------------------------------------------------------------------
#----------------------------------------------------------------------------
### main program
#----------------------------------------------------------------------------
# Input data for TMM calculation
# Read counts matrix. Row is gene, column is sample; rowname is gene id, colname is sample id
Counts=read.table(file_counts,header = TRUE,sep='\t',row.names=1)
# TPM matrix. Row is gene, column is sample; rowname is gene id, colname is sample id
TPM = fread(file_tpm,data.table=F)
rownames(TPM)=TPM$`Gene ID`
TPM <- TPM[-1]

## 1. prepare TMM
samids = colnames(Counts) # sample id
expr_counts = Counts
expr = DGEList(counts=expr_counts) # counts
nsamples = length(samids) # sample number
ngenes = nrow(expr_counts) # gene number

# calculate TMM
y = calcNormFactors(expr, method="TMM")
TMM = cpm(y,normalized.lib.sizes=T)

# expression thresholds
count_threshold = 6
tpm_threshold = 0.1
sample_frac_threshold = 0.2
sample_count_threshold = 10

# keep the genes with >=0.1 tpm and >=6 read counts in >=20% samples.
expr_tpm = TPM[rownames(expr_counts),samids]
tpm_th = rowSums(expr_tpm >= tpm_threshold)
count_th = rowSums(expr_counts >= count_threshold)
ctrl1 = tpm_th >= (sample_frac_threshold * nsamples)
ctrl2 = count_th >= (sample_frac_threshold * nsamples)
mask = ctrl1 & ctrl2
mask = ctrl2
TMM_pass = TMM[mask,] ##row is gene; column is sample

###expression values (TMM) were inverse normal transformed across samples.
TMM_inv = t(apply(TMM_pass, MARGIN = 1, FUN = inverse_normal_transform)) #apply to each row, each row represents one gene, observed values for all the samples. scale across samples.
#----------------------------------------------------------------------------
### 2. prepare bed file
dir.create("bed",showWarnings=F)

region_annot = fread(tss_annot_file) # load gtf file
geneid = region_annot$gene_id

expr_matrix = TMM_inv[rownames(TMM_inv) %in% geneid,] # expr_matrix TMM_inv

# prepare bed file for tensorQTL
bed_annot = region_annot[region_annot$gene_id %in% rownames(expr_matrix),]
bed = data.frame(bed_annot,expr_matrix[bed_annot$gene_id,])
bed = bed[bed[,1] %in% as.character(1:18),]
bed[,1] = as.numeric(bed[,1])
bed = bed[order(bed[,1],bed[,2]),]
colnames(bed)[1] = "#Chr"

# output bed file
fwrite(bed,file = "./bed/" %&% tis %&% ".expr_tmm_inv.bed", sep = "\t")
system("bgzip ./bed/" %&% tis %&% ".expr_tmm_inv.bed")
system("tabix -p bed ./bed/" %&% tis %&% ".expr_tmm_inv.bed.gz")
#----------------------------------------------------------------------------
# ### 3.combat correct
# dir.create("combat",showWarnings=F)
# rownames(bed) = bed$gene_id
# bed$gene_id = NULL
# bed$`#Chr` = NULL
# bed$start = NULL
# bed$end = NULL
# meta=read.table(mpath,sep='\t',row.names = 1,header=T)
# #
# exp = bed
# pca.plot = function(dat,col){
  
#   df.pca <- PCA(t(dat), graph = FALSE)
#   fviz_pca_ind(df.pca,
#                geom.ind = "point",
#                col.ind = col ,
#                addEllipses = TRUE,
#                legend.title = "Groups"
#   )
# }
# p1=pca.plot(exp,factor(meta$BioProject))
# combat_exp <- ComBat(dat = exp, batch = meta$BioProject,par.prior = F)
# p2=pca.plot(combat_exp,factor(meta$BioProject))
# ggsave('./combat/' %&% tis %&% '_PCA_before.pdf',p1,dpi = 300, width = 6, height = 6)
# ggsave('./combat/' %&% tis %&% '_PCA_after.pdf',p2,dpi = 300, width = 6, height = 6)
# bed = data.frame(bed_annot,combat_exp[bed_annot$gene_id,])
# bed = bed[bed[,1] %in% as.character(1:18),]
# bed[,1] = as.numeric(bed[,1])
# bed = bed[order(bed[,1],bed[,2]),]
# colnames(bed)[1] = "#Chr"
# # output bed file
# fwrite(bed,file = "./bed/" %&% tis %&% ".expr_tmm_inv_combat.bed", sep = "\t")
# system("bgzip ./bed/" %&% tis %&% ".expr_tmm_inv_combat.bed")
# system("tabix -p bed ./bed/" %&% tis %&% ".expr_tmm_inv_combat.bed.gz")

#----------------------------------------------------------------------------
dir.create("pca_peer",showWarnings=F)
rownames(bed) = bed$gene_id
bed$gene_id = NULL
bed$`#Chr` = NULL
bed$start = NULL
bed$end = NULL
#
expr_peer = bed
#
k = 30
model = PEER()
PEER_setPhenoMean(model, as.matrix(t(expr_peer))) #NULL response means no err# #N rows (samples); G columns (Genes) #have been sorted based on genotype samples
dim(PEER_getPhenoMean(model))
PEER_setNk(model, k)
PEER_setNmax_iterations(model, 1000)
PEER_getNk(model)
covs = read.csv("/disk213/yangtao/eQTL/NEW/1_raw_results/F_lobe/F_lobe.csv",header=FALSE)
PEER_setCovariates(model, as.matrix(covs))
PEER_update(model)
factors = PEER_getX(model)

rownames(factors) = colnames(expr_peer)
colnames(factors) = paste0("peer",c(1:k))

Alpha = PEER_getAlpha(model)

alpha0 = data.frame(Peer=c(1:k),Alpha=Alpha,Relevance = 1.0 / Alpha)
residuals0 = t(PEER_getResiduals(model))
residuals0 = data.frame(GENE_ID=rownames(expr_peer),residuals0)
colnames(residuals0) = colnames(expr_peer)
covariates0 <- data.frame(SampleID = colnames(expr_peer), factors)

# output
cat("PEER_Nk" %&% k %&% ": writing results ... ")
write.table(covariates0, "./pca_peer/" %&% tis %&% ".PEER_covariates.Nk" %&% k %&% ".txt", sep = "\t", row.names = F, quote = FALSE)
write.table(alpha0, "./pca_peer/" %&% tis %&% ".PEER_alpha.Nk" %&% k %&% ".txt", sep = "\t", row.names = F, quote = FALSE)
write.table(residuals0, "./pca_peer/" %&% tis %&% ".PEER_residuals.Nk" %&% k %&% ".txt", sep = "\t", row.names = F, quote = FALSE)
#----------------------------------------------------------------------------
### 4. Genotype PCA
# snpgdsVCF2GDS(vcf.fn, "./pca_peer/" %&% tis %&% ".ccm.gds", method = "biallelic.only")
# genofile <- openfn.gds("./pca_peer/" %&% tis %&% ".ccm.gds")
bed.fn <- gpath %&% tis %&% ".bed"
fam.fn <- gpath %&% tis %&% ".fam"
bim.fn <- gpath %&% tis %&% ".bim"
snpgdsBED2GDS(bed.fn, fam.fn, bim.fn, gpath %&% tis %&% ".gds")
genofile <- snpgdsOpen(gpath %&% tis %&% ".gds")

ccm_pca <- snpgdsPCA(genofile,num.thread=23)

pca_genotype <- ccm_pca$eigenvect[, 1:30]
colnames(pca_genotype) <- paste0("pc", 1:30)
rownames(pca_genotype) <- ccm_pca$sample.id
pca_genotype0 = data.frame(SampleID=ccm_pca$sample.id,pca_genotype)
pca_var0 = data.frame(pc=1:30,eigenval=ccm_pca$eigenval[1:30],varprop=ccm_pca$varprop[1:30])

# output
fwrite(pca_genotype0, "./pca_peer/" %&% tis %&% ".PCA_eigenvect.txt", sep = "\t", row.names = F, quote = FALSE)
fwrite(pca_var0, "./pca_peer/" %&% tis %&% ".PCA_var.txt", sep = "\t", row.names = F, quote = FALSE)
#----------------------------------------------------------------------------
### 5. merge all covariates
dir.create("covar",showWarnings=F)
pca_vect = pca_genotype0
peer_vect = covariates0
n_samples = nrow(pca_vect)

if(n_samples<200){
    cov_pc = pca_vect[,2:6]
} else if(n_samples>=200){
    cov_pc = pca_vect[,2:11]
}
cov_peer = peer_vect[,2:11]
cov0 = as.matrix(t(cbind(pca_vect[,1],cov_pc,cov_peer)))
colnames(cov0) = cov0[1,]
cov0 = cov0[-1,]
cov_output = data.frame(rownames(cov0),cov0)
colnames(cov_output)[1] = ""

# output
fwrite(cov_output,"./covar/" %&% tis %&% ".covariates.txt",sep="\t",quote=F)
#----------------------------------------------------------------------------
cat("done.\n")
#----------------------------------------------------------------------------
#----------------------------------------------------------------------------
#----------------------------------------------------------------------------
