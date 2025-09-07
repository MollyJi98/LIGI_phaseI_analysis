#########################scdrs#########################
library(Seurat)
library(SeuratDisk)

load('Cell_FL_scDRS.Rdata') 
ls() 

table(All.merge$stage)
#    5  6.86     9    11    15    18    20    22 
# 4203  4790  8280  9531 12071 13170  7490 12217 

da_15_22 <- subset(All.merge, subset = stage >= 15)

save(da_15_22,file="Cell_FL_scDRS_15_22.Rdata") #26568 44948

SaveH5Seurat(da_15_22, filename = "Cell_FL_scDRS_15_22.h5Seurat",overwrite = T)
Convert("Cell_FL_scDRS_15_22.h5Seurat", dest = "h5ad",assay="RNA",overwrite = T)

# covdata
covariate_data <- da_15_22@meta.data
covariate_data_sorted <- as.data.frame(covariate_data[, c("gender","nCount_RNA","nFeature_RNA")])
rownames(covariate_data_sorted)<-rownames(covariate_data)
names(covariate_data_sorted)[1]<-"gender"
covariate_data_sorted$gender<-ifelse(covariate_data_sorted$gender=="F",2,1)
covariate_data_sorted$Cell_ID<-rownames(covariate_data_sorted)
covariate_data_sorted<-covariate_data_sorted[,c("Cell_ID","gender","nCount_RNA","nFeature_RNA")]

# check
cov_cells <- rownames(covariate_data_sorted)
h5ad_cells <- colnames(da_15_22)  

# save
write.table(covariate_data_sorted, file = "covariates_for_scdrs.cov", row.names = FALSE,quote=F,sep="\t")

# umap
da_15_22@meta.data$broad_celltype[is.na(da_15_22@meta.data$broad_celltype)] <- "NK"

da_15_22@meta.data$broad_celltype <- factor(
  da_15_22@meta.data$broad_celltype,
  levels = c("B", "Chondrocyte", "Distal epithelial", "Fibroblast", "Lymph endothelial", 
             "Meg-ery", "Mesothelial", "Myofibro & SMC", "Other myeloid", "PNS", 
             "Proximal epithelial", "T & ILC", "Vas endothelial", "NK"))

da_15_22@meta.data$new_celltype<-factor(da_15_22@meta.data$new_celltype)
unique_celltypes <- length(unique(da_15_22@meta.data$new_celltype))
print(unique_celltypes)


mycolor <- rainbow(14, s = 0.6, v = 0.8)
pdf(file='broad_celltype_anno.pdf',width=10,heigh=6)
DimPlot(object=da_15_22,pt.size=0.01,group.by='broad_celltype',raster=FALSE,cols=mycolor, label = T,repel = T)
dev.off()



##########################################################################################################
########################################all magma########################################
##########################################################################################################

scdrs compute_score \
    --h5ad-file Cell_FL_scDRS_15_22.h5ad \
    --h5ad-species human \
    --gs-file scdrs_gene_set_file_all_magma_top1000gene_combined.tsv \
    --gs-species human \
    --cov-file covariates_for_scdrs.cov \
    --flag-filter-data True \
    --flag-raw-count False \
    --flag-return-ctrl-raw-score False \
    --flag-return-ctrl-norm-score True \
    --out-folder /top_1000_magma/result/



library(data.table)
library(dplyr)
library(writexl)

load('Cell_FL_scDRS.Rdata')
da_15_22 <- subset(All.merge, subset = stage >= 15)
covariate_data <- da_15_22@meta.data
covariate_data$V1 <- rownames(covariate_data)

files <- list.files("./top_1000_magma/result", pattern = "\\.score\\.gz$", full.names = TRUE)

all_results <- list()

# loop
for (file in files) {
    GWAS_pheno <- gsub(".score.gz", "", basename(file))
    first_res <- fread(file)
    first_res_combind <- merge(first_res, covariate_data, by = "V1")
    # pvalfdr
    first_res_combind$pval_adj <- p.adjust(first_res_combind$pval, method = "fdr")
    result <- first_res_combind %>%
      group_by(broad_celltype) %>%
      summarize(
        total_count = n(),  
        count_pval_lt_0_05 = sum(pval < 0.05),  
        count_pval_lt_0_1_adj = sum(pval_adj < 0.1),  
        count_pval_lt_0_05_adj = sum(pval_adj < 0.05),  
        proportion_pval_lt_0_05 = count_pval_lt_0_05 / total_count, 
        proportion_pval_lt_0_1_adj = count_pval_lt_0_1_adj / total_count, 
        proportion_pval_lt_0_05_adj = count_pval_lt_0_05_adj / total_count
      mutate(GWAS_pheno = GWAS_pheno) %>%  
      as.data.frame()

    all_results[[GWAS_pheno]] <- result
}

final_result <- bind_rows(all_results)

# write
write.table(final_result, "combine_res_all_files_propotion.txt",quote=F,sep="\t",row.name=F)





# scdrs-downstream
input_dir="./top_1000_magma/result"
h5ad_file="Cell_FL_scDRS_15_22.h5ad"
output_dir="./top_1000_magma/downstream"


for score_file in "$input_dir"/*.full_score.gz; do
    base_name=$(basename "$score_file" .full_score.gz)
    
    # 运行 scDRS 下游处理
    scdrs perform-downstream \
    --h5ad-file "$h5ad_file" \
    --score-file "$score_file" \
    --out-folder "$output_dir" \
    --group-analysis broad_celltype \
    --gene-analysis \
    --flag-filter-data True \
    --flag-raw-count True
done

library(data.table)
library(openxlsx)
library(ggplot2)
library(dplyr)

propotion<-fread('combine_res_all_files_propotion.txt')

# mctest res
input_dir <- "./top_1000_magma/downstream"
output_file <- "combined_result_mctest_top_1000_magma.txt"


file_list <- list.files(path = input_dir, pattern = "\\.scdrs_group\\.broad_celltype$", full.names = TRUE)
combined_data <- data.frame()

for (file in file_list) {
  temp_data <- read.table(file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  file_name <- basename(file)
  gwas_pheno <- sub("\\.scdrs_group\\.broad_celltype$", "", file_name)
  temp_data$GWAS_pheno <- gwas_pheno
  temp_data$assoc_mcp_adj<-p.adjust(temp_data$assoc_mcp,method="fdr")
  temp_data$hetero_mcp_adj<-p.adjust(temp_data$hetero_mcp,method="fdr")
  combined_data <- rbind(combined_data, temp_data)
}


mc<-combined_data
final_result <- data.frame()
gwas_pheno_list <- intersect(unique(propotion$GWAS_pheno), unique(mc$GWAS_pheno))

# loop
for (pheno in gwas_pheno_list) {
  propotion_subset <- propotion[propotion$GWAS_pheno == pheno, ]
  mc_subset <- mc[mc$GWAS_pheno == pheno, ]
  merged_subset <- merge(propotion_subset[,c(1,3,6)], mc_subset, by.x = "broad_celltype", by.y = "group")
  final_result <- rbind(final_result, merged_subset)
}

# save
write.table(final_result, "propotion_mctest_all_phe_res.txt", row.names = FALSE,sep="\t",quote=F)


##################heatmap_plot####################
library(ggplot2)
library(reshape2)
library(dplyr)


heatmap_data <- final_result %>%
  select(GWAS_pheno, broad_celltype, proportion_pval_lt_0_05, assoc_mcp_adj, assoc_mcp) %>%
  mutate(
    GWAS_pheno = gsub("original_firstorder_|original_shape_", "", GWAS_pheno), 
    proportion_bin = cut(
      proportion_pval_lt_0_05,
      breaks = seq(0, 1, by = 0.1),
      labels = paste0(seq(0, 90, by = 10), "%-", seq(10, 100, by = 10), "%"),
      include.lowest = TRUE
    ),
    significance = case_when(
      assoc_mcp_adj < 0.05 ~ "**",  
      assoc_mcp < 0.05 ~ "*",      
      TRUE ~ NA_character_
    )
  ) %>%
  mutate(GWAS_pheno = factor(GWAS_pheno, levels = rev(unique(GWAS_pheno)))) 

# color
color_palette <- colorRampPalette(c("#fff9f9", "firebrick3"))(10)

cell_order <- c(
  # leukocyte/erythroid
  "B", "NK", "T & ILC", "Other myeloid", "Meg-ery",
  # epithelial
  "Distal epithelial", "Proximal epithelial",
  # endothelial
  "Lymph endothelial", "Vas endothelial",
  # fibroblast
  "Fibroblast", "Myofibro & SMC",
  # other
  "Mesothelial", "Chondrocyte", "PNS"
)
heatmap_data$broad_celltype <- factor(heatmap_data$broad_celltype, levels = cell_order)

# 分割数据
firstorder_data <- heatmap_data %>% slice(1:252)  
shape_data <- heatmap_data %>% slice(253:448)     

# plot
plot_heatmap <- function(data, title, output_file) {
  p <- ggplot(data, aes(x = broad_celltype, y = GWAS_pheno, fill = proportion_bin)) +
    geom_tile(color = "white") +  
    scale_fill_manual(
      values = color_palette,
      na.value = "gray90",
      guide = guide_legend(title = "Proportion")
    ) +
    theme_minimal() +
    labs(x = "Broad Cell Type", y = "GWAS Phenotype", title = title) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 6, color = "black"),  
      axis.text.y = element_text(size = 6, color = "black"),
      plot.title = element_text(hjust = 0.5, size = 6, face = "bold"),  
      axis.ticks = element_line(color = "black", size = 0.5), 
      panel.grid.major = element_blank(), 
      panel.grid.minor = element_blank() 
    ) +
    coord_fixed(ratio = 0.9) +
    geom_text(data = data %>% filter(!is.na(significance)),
              aes(label = significance),
              color = "black", size = 3, vjust = 0.5, hjust = 0.5)

  ggsave(output_file, plot = p, width = 6, height = 5)
}


plot_heatmap(firstorder_data, "Firstorder Phenotypes", "firstorder_heatmap.pdf")
plot_heatmap(shape_data, "Shape Phenotypes", "shape_heatmap.pdf")
