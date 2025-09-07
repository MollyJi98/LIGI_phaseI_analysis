###################################################################################################################
########################################coloc heatmap########################################
###################################################################################################################

rm(list=ls())
library(ComplexHeatmap)
library(reshape2)
library(gtools)
library(tidyr)  
 
coloc <- read.csv('coloc_results_for_use.csv') 
all=read.csv('allegene_coloc_result.csv') #all coloc result
head(all)


########################################pph4（firstorder）########################################
firstorder=read.xlsx("coloc_gene_for_plot-jc.xlsx",sheet=1) 
filtered <- all[grep("^original_firstorder", all$phenotype), ]

filtered <- filtered[filtered$gene_id %in% firstorder$gene_id, ]
filtered$reg_gene <- paste(filtered$Cytoband,'(',filtered$gene_name,')',sep = "")
filtered <- filtered[,c('phenotype','PPH4','reg_gene')]

heatmap_matrix <- dcast(filtered, phenotype ~ reg_gene, value.var = "PPH4")
heatmap_matrix2 <- heatmap_matrix %>%  
  separate(phenotype, into = c("part1", "part2", "part3", "part4"), sep = "_") %>%  
  mutate(phenotype_new = paste(part1, part2, part3, sep = "_")) %>%  
  select(-part1, -part2, -part3, -part4)  

heatmap_matrix3 <- heatmap_matrix2 %>%  
  group_by(phenotype_new) %>%  
  summarise(across(1:17, ~max(., na.rm = TRUE)), .groups = 'drop')   %>% as.data.frame()

rownames(heatmap_matrix3) <- heatmap_matrix3$phenotype_new
heatmap_matrix3$phenotype_new <- NULL  

heatmap_matrix3 <- t(heatmap_matrix3) #17  90
colnames(heatmap_matrix3) <- gsub("original_firstorder_", "", colnames(heatmap_matrix3))

rownames <- rownames(heatmap_matrix3)
custom_sort <- function(rownames) {
  numeric_part <- as.numeric(gsub("[^0-9].*$", "", rownames))
  non_numeric_part <- gsub("^[0-9]*", "", rownames)
  sorted_indices <- order(numeric_part, non_numeric_part)
  return(sorted_indices)
}

sorted_indices <- custom_sort(rownames)
sorted_heatmap_matrix <- heatmap_matrix3[sorted_indices, ] #17,19


# save
pdf("Heatmap_firstorder_colocsig_0.7_combinelobe.pdf", width = 12, height = 6)

pheatmap(sorted_heatmap_matrix,
         cluster_rows=FALSE,
         cluster_cols = FALSE,
         border = "white" ,
         cellwidth = 8, cellheight = 8, 
         display_numbers = matrix(ifelse(sorted_heatmap_matrix >= 0.9, "**",ifelse(sorted_heatmap_matrix >= 0.7, "*","")), nrow = nrow(sorted_heatmap_matrix)),
         fontsize_number = 6, 
         color = colorRampPalette(c( "#5b98e0","white","firebrick3" ))(50), 
         annotation_legend="pph4",
         fontsize_row = 6, 
         fontsize_col = 6,
         angle_col = c("45"),  
         show_rownames=TRUE,
         show_colnames=TRUE
)


dev.off()



########################################pph4（shape）########################################
shape=read.xlsx("coloc_gene_for_plot-jc.xlsx",sheet=2) #

filtered <- all[grep("^original_shape", all$phenotype), ]

filtered <- filtered[filtered$gene_id %in% shape$gene_id, ]
filtered$reg_gene <- paste(filtered$Cytoband,'(',filtered$gene_name,')',sep = "")
filtered <- filtered[,c('phenotype','PPH4','reg_gene')]

heatmap_matrix <- dcast(filtered, phenotype ~ reg_gene, value.var = "PPH4")
heatmap_matrix2 <- heatmap_matrix %>%  
  separate(phenotype, into = c("part1", "part2", "part3", "part4"), sep = "_") %>%  
  mutate(phenotype_new = paste(part1, part2, part3, sep = "_")) %>%  
  select(-part1, -part2, -part3, -part4)  

heatmap_matrix3 <- heatmap_matrix2 %>%  
  group_by(phenotype_new) %>%  
  summarise(across(1:28, ~max(., na.rm = TRUE)), .groups = 'drop')   %>% as.data.frame()

rownames(heatmap_matrix3) <- heatmap_matrix3$phenotype_new
heatmap_matrix3$phenotype_new <- NULL  

heatmap_matrix3 <- t(heatmap_matrix3) #28  14
colnames(heatmap_matrix3) <- gsub("original_shape_", "", colnames(heatmap_matrix3))


rownames <- rownames(heatmap_matrix3)
custom_sort <- function(rownames) {
  numeric_part <- as.numeric(gsub("[^0-9].*$", "", rownames))
  non_numeric_part <- gsub("^[0-9]*", "", rownames)
  sorted_indices <- order(numeric_part, non_numeric_part)
  return(sorted_indices)
}

sorted_indices <- custom_sort(rownames)
sorted_heatmap_matrix <- heatmap_matrix3[sorted_indices, ] 


pdf("Heatmap_shape_colocsig_0.7_combinelobe.pdf", width = 12, height = 6)

pheatmap(sorted_heatmap_matrix,
         cluster_rows=FALSE, 
         cluster_cols = FALSE, 
         border = "white" ,
         cellwidth = 8, cellheight = 8,  
         display_numbers = matrix(ifelse(sorted_heatmap_matrix >= 0.9, "**",ifelse(sorted_heatmap_matrix >= 0.7, "*","")), nrow = nrow(sorted_heatmap_matrix)),
         fontsize_number = 6, 
         color = colorRampPalette(c( "#5b98e0","white","firebrick3" ))(50), 
         fontsize_row = 6,
         fontsize_col = 6,
         angle_col = c("45"),  
         show_rownames=TRUE,
         show_colnames=TRUE
)

dev.off()

