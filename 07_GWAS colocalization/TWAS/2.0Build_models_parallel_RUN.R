#========================
# Load libraries
#========================
library(parallel)
suppressMessages(library(dplyr))
suppressMessages(library(glmnet))
suppressMessages(library(reshape2))
suppressMessages(library(methods))
#Rscript "/disk213/yangtao/GWAS_eQTL_association/TWAS/TWAS_application2.0/2.0Build_models_parallel_RUN.R" -tissue M_phalon > /disk213/yangtao/GWAS_eQTL_association/TWAS/TWAS_application2.0/logs/M_phalon_step2.log 2>&1 &
"%&%" <- function(a,b) paste(a,b, sep='')

#========================
# Parse command arguments
#========================
args <- commandArgs(trailingOnly = TRUE)

tissue_index <- which(args == "-tissue")

if(length(tissue_index) == 0){
  stop("Usage: Rscript run_TWAS.R -tissue F_lobe")
}

tissue <- args[tissue_index + 1]

#========================
# Work path
#========================
work_path <- "/disk213/yangtao/GWAS_eQTL_association/TWAS/TWAS_application2.0/"

setwd(work_path)

#========================
# Functions
#========================
get_gene_annotation <- function(gene_annot_file, chrom,
                                gene_types=c('protein_coding', 'lncRNA')){

  gene_df <- read.table(
    gene_annot_file,
    header = TRUE,
    stringsAsFactors = FALSE
  ) %>%
    filter((chr == chrom) & gene_type %in% gene_types)

  gene_df
}

get_gene_expression <- function(expression_file, gene_annot){

  expr_df <- as.data.frame(
    read.table(
      expression_file,
      header = TRUE,
      stringsAsFactors = FALSE,
      row.names = 1
    )
  )

  expr_df <- expr_df %>%
    select(one_of(intersect(gene_annot$gene_id, colnames(expr_df))))

  expr_df
}

#========================
# Main loop
#========================
for (chrom in 1:18) {

  gene_annot_file <- "./tissue_gene_annotation/" %&%
    tissue %&% ".gene_annot.txt"

  expression_file <- "./tissue_expression/" %&%
    tissue %&% ".transformed_expression.txt"

  covariates_file <- "./tissue_covar/" %&%
    tissue %&% ".covariates.txt"

  snp_annot_file <- "./tissue_snp_annotation/" %&%
    tissue %&% "/" %&%
    tissue %&% ".snp_annot.chr" %&%
    chrom %&% ".txt"

  genotype_file <- "./tissue_genotype_matrix/" %&%
    tissue %&% "/" %&%
    tissue %&% ".genotype.chr" %&%
    chrom %&% ".txt"

  prefix <- "Model_training"

  gene_annot <- get_gene_annotation(gene_annot_file, chrom)

  expr_df <- get_gene_expression(expression_file, gene_annot)

  n_gene <- length(expr_df)

  parallel_main <- function(i){

    source("/disk213/yangtao/GWAS_eQTL_association/TWAS/TWAS_application2.0/2.1parallel_nested_cv_elnet.R")

    main(
      snp_annot_file,
      gene_annot,
      genotype_file,
      expr_df,
      covariates_file,
      as.numeric(chrom),
      prefix,
      tissue,
      as.numeric(i),
      null_testing = FALSE
    )
  }

  cl <- makeCluster(64, type = "FORK")

  clusterEvalQ(cl, {
    library(dplyr)
    library(glmnet)
    library(reshape2)
    library(methods)
  })

  clusterExport(
    cl,
    c(
      "snp_annot_file",
      "gene_annot",
      "genotype_file",
      "expr_df",
      "covariates_file",
      "prefix",
      "tissue",
      "chrom",
      "parallel_main"
    )
  )

  parLapply(cl, 1:n_gene, parallel_main)

  stopCluster(cl)
}