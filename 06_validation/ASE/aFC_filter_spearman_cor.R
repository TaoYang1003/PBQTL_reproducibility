library(data.table)
library(stringr)
library(dplyr)
library(ggplot2)

# 你已有的函数：生成基因列表
generate_gene_list <- function(tissue) {
  expr_file <- str_glue("/disk213/yangtao/eQTL/phASER/NEW/{tissue}/3_expr_matrix/{tissue}.phaser_expr.gw_phased.bed.gz")
  expr_mat <- fread(expr_file)
  sample_cols <- names(expr_mat)[5:ncol(expr_mat)]
  
  calculate_total_reads <- function(allele_string) {
    if (allele_string == ".") return(0)
    alleles <- as.numeric(str_split(allele_string, "\\|", simplify = TRUE))
    sum(alleles)
  }
  
  gene_list <- expr_mat[, {
    total_reads <- sapply(.SD, calculate_total_reads)
    valid_samples <- sum(total_reads >= 8)
    if (valid_samples >= 10) .(gene = name) else NULL
  }, by = 1:nrow(expr_mat), .SDcols = sample_cols]
  
  unique(gene_list$gene)
}

# 你已有的函数：aFC相关分析
aFC_spearman_cor <- function(tissue, gene_list) {
  phaser_aFC <- fread(str_glue("/disk213/yangtao/eQTL/phASER/NEW/{tissue}/4_cis_var/{tissue}.txt"), header = TRUE)
  
  filtered_phaser_aFC <- phaser_aFC %>%
    filter(gene %in% gene_list) %>%
    filter(var_het_n >= 10 & var_hom_n >= 10) %>%
    mutate(var_id = paste(gene, var_id, sep = "_")) %>%
    select(var_id, var_het_afc)
  
  eQTL_aFC <- fread(str_glue("/disk213/yangtao/eQTL/aFC/indep_output/{tissue}.txt"), header = TRUE)
  eQTL_aFC$gene <- eQTL_aFC$pid
  
  eQTL_aFC <- eQTL_aFC %>% filter(gene %in% gene_list)
  eQTL_aFC$sid <- paste(eQTL_aFC$pid, eQTL_aFC$sid, sep = "_")
  
  aFC <- inner_join(
    filtered_phaser_aFC %>% select(var_id, ASE_aFC = var_het_afc),
    eQTL_aFC %>% select(var_id = sid, eQTL_aFC = log2_aFC),
    by = "var_id"
  )
  
  if (nrow(aFC) == 0) {
    return(list(aFC = data.frame(), annot_text = "No matching variants found"))
  }
  
  cor_result <- cor.test(aFC$ASE_aFC, aFC$eQTL_aFC, method = "spearman")
  rho <- round(cor_result$estimate, 2)
  p_val <- formatC(cor_result$p.value, format = "e", digits = 2)
  n <- nrow(aFC)
  annot_text <- str_glue("ρ = {rho}, P = {p_val}\n N = {n}")
  
  list(aFC = aFC, annot_text = annot_text)
}

# 你的组织列表
tissues <- c("T_lobe", "O_lobe", "campus2","H_physis", "P_lobe", "c_medulla")

# 循环批量处理
for (tissue in tissues) {
  cat("Processing tissue:", tissue, "\n")
  
  gene_list <- generate_gene_list(tissue)
  cat("满足条件的基因数量:", length(gene_list), "\n")
  
  result <- aFC_spearman_cor(tissue, gene_list)
  aFC <- result$aFC
  annot_text <- result$annot_text
  
  if (nrow(aFC) > 0) {
    p <- ggplot(aFC, aes(x = eQTL_aFC, y = ASE_aFC)) +
      geom_point(alpha = 0.6, size = 2.5) +
      geom_smooth(method = "lm", color = "black", fill = "gray80", se = TRUE) +
      annotate("text", 
               x = min(aFC$eQTL_aFC, na.rm = TRUE), 
               y = max(aFC$ASE_aFC, na.rm = TRUE) + 0.2 * diff(range(aFC$ASE_aFC, na.rm = TRUE)),
               label = annot_text, hjust = 0, vjust = 1, size = 8) +
      labs(
        x = expression("Cis-eQTL aFC (log"[2]*")"),
        y = expression("ASE aFC (log"[2]*")")
      ) +
      theme_minimal(base_size = 14) +
      theme(
        panel.grid = element_blank(),
        axis.line = element_line(color = "black", linewidth = 0.6),
        axis.line.y.right = element_blank(),
        axis.line.x.top = element_blank(),
        axis.text = element_text(size = 20, color = "black"),
        axis.title = element_text(size = 30, color = "black"),
        axis.ticks = element_line(color = "black", linewidth = 0.6),
        axis.ticks.length = unit(0.25, "cm"),
        panel.border = element_blank()
      )
    
    print(p)
    
    # 保存PDF，文件名自动带组织名
    ggsave(str_glue("/disk213/yangtao/eQTL/phASER/Plot/{tissue}_aFC_correlation.pdf"), 
           plot = p, width = 8, height = 6)
    
  } else {
    cat("没有足够的数据生成图表\n")
  }
  
  # 可选：保存基因列表
  writeLines(gene_list, str_glue("/disk213/yangtao/eQTL/phASER/NEW/{tissue}/{tissue}_filtered_genes.txt"))
  
  cat("Finished tissue:", tissue, "\n\n")
}
