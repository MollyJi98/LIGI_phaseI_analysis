#####################################################UR#####################################################
#####################################################UR#####################################################
#####################################################UR#####################################################
#####################################################UR#####################################################
#####################################################UR#####################################################
#####################################################UR#####################################################
#####################################################UR#####################################################
#####################################################UR#####################################################
#####################################################UR#####################################################
#####################################################UR#####################################################


rm(list=ls())
install.packages("Hmisc")

library(data.table)
library(Hmisc)

phe=fread("Phenotype.txt")
phe=phe[,-c(1:2)]
sample <- read.csv('35469sample_GWAS.csv')
table(sample$x %in% phe$IID) #T
phe <- subset(phe, IID %in% sample$x)


UR <- phe[,c(2:33)]


########################UR ########################
#colnames(UR) <- gsub("original_firstorder_|original_shape_|_UR", "", colnames(UR))
colnames(UR) <- gsub("original_|_UR", "", colnames(UR))
UR <- UR[,c(15:32,1:14)] #
UR <- UR[,c(3,16,7,12,6,15,17,11,1:2,4:5,8:10,13:14,18,31,19:20,29,21:28,30,32)]


# p
cor_results <- rcorr(as.matrix(UR), type = "pearson")
cor_matrix <- cor_results$r
p_matrix <- cor_results$P

star_mat <- ifelse(p_matrix < 0.05/32, "**", 
                   ifelse(p_matrix < 0.05, "*", ""))

# upperupper
#  cor_matrix   
#  cor_matrix ， NA  
UR_matrix <- matrix(NA, nrow = nrow(cor_matrix), ncol = ncol(cor_matrix))  
UR_matrix[upper.tri(UR_matrix, diag = FALSE)] <- cor_matrix[upper.tri(cor_matrix, diag = FALSE)]

# 
#  cor_matrix
combined_star_mat <- matrix("", nrow = nrow(cor_matrix), ncol = ncol(cor_matrix))
combined_star_mat[upper.tri(combined_star_mat, diag = FALSE)] <- star_mat[upper.tri(star_mat, diag = FALSE)]

##########################################################################################################
#####################################################
#####################################################
#####################################################
#####################################################
R
library(ComplexHeatmap)

dir_path <- "./step4_lobe_inner_ldsc/result/UR"

# 
files <- list.files(dir_path, full.names = TRUE)

# 
result_df <- data.frame()

# 
for (file in files) {
  # 
  content <- readLines(file)
  
  if (!any(grepl("Genetic Correlation: ", content))) {
    next
  }

  genetic_corr <- grep("Genetic Correlation: ", content, value = TRUE)
  genetic_corr <- sub(".*Genetic Correlation:\\s*(.*?)\\(.*", "\\1", genetic_corr)
  
  p_value <- grep("P: ", content, value = TRUE)
  p_value <- sub(".*P:\\s*", "", p_value)
  
  filename <- basename(file)
  filename <- sub("_rg.log$", "", filename)
  
  result_df <- rbind(result_df, data.frame(File = filename, Genetic_Correlation = genetic_corr, p = p_value))
}

result_df <- transform(result_df, phe1 = sub("\\..*$", "", File), phe2 = sub("^[^.]*\\.", "", File))

result_df <- result_df[, c("phe1", "phe2", "Genetic_Correlation", "p")]
result_df$Genetic_Correlation<-as.numeric(result_df$Genetic_Correlation)
result_df$p<-ifelse(result_df$p=="0.",0,result_df$p)
result_df$p<-as.numeric(result_df$p)
result_df$p.adj<-p.adjust(result_df$p,method="fdr")

#############################################
# 
unique_phe <- unique(c(result_df$phe1, result_df$phe2))

# 
cor_matrix <- matrix(NA, nrow = length(unique_phe), ncol = length(unique_phe), dimnames = list(unique_phe, unique_phe))
rownames(cor_matrix) <- sub("original_", "", rownames(cor_matrix))
rownames(cor_matrix) <- sub("_UR", "", rownames(cor_matrix))
colnames(cor_matrix) <- sub("original_", "", colnames(cor_matrix))
colnames(cor_matrix) <- sub("_UR", "", colnames(cor_matrix))

#  p 
p_value_matrix <- matrix(NA, nrow = length(unique_phe), ncol = length(unique_phe), dimnames = list(unique_phe, unique_phe))
rownames(p_value_matrix) <- sub("original_", "", rownames(p_value_matrix))
rownames(p_value_matrix) <- sub("_UR", "", rownames(p_value_matrix))
colnames(p_value_matrix) <- sub("original_", "", colnames(p_value_matrix))
colnames(p_value_matrix) <- sub("_UR", "", colnames(p_value_matrix))

#  p.adj 
p_adj_matrix <- matrix(NA, nrow = length(unique_phe), ncol = length(unique_phe), dimnames = list(unique_phe, unique_phe))
rownames(p_adj_matrix) <- sub("original_", "", rownames(p_adj_matrix))
rownames(p_adj_matrix) <- sub("_UR", "", rownames(p_adj_matrix))
colnames(p_adj_matrix) <- sub("original_", "", colnames(p_adj_matrix))
colnames(p_adj_matrix) <- sub("_UR", "", colnames(p_adj_matrix))

#  p 
for (i in 1:nrow(result_df)) {
  row_index <- which(unique_phe == result_df[i, "phe1"])
  col_index <- which(unique_phe == result_df[i, "phe2"])
  
  cor_matrix[row_index, col_index] <- result_df[i, "Genetic_Correlation"]
  cor_matrix[col_index, row_index] <- result_df[i, "Genetic_Correlation"]
  
  p_value_matrix[row_index, col_index] <- result_df[i, "p"]
  p_value_matrix[col_index, row_index] <- result_df[i, "p"]

  p_adj_matrix[row_index, col_index] <- result_df[i, "p.adj"]
  p_adj_matrix[col_index, row_index] <- result_df[i, "p.adj"]
}

# diag
diag(cor_matrix) <- 1
diag(p_value_matrix) <- 1
diag(p_adj_matrix) <- 1

cor_matrix[cor_matrix > 1] <- 1
cor_matrix[cor_matrix < -1] <- -1

# 
target_order <- c("firstorder_Energy", "firstorder_TotalEnergy","firstorder_Maximum", "firstorder_Range",
                  "firstorder_Kurtosis", "firstorder_Skewness",
                  "firstorder_Uniformity", "firstorder_10Percentile",
                  "firstorder_90Percentile", "firstorder_Entropy", "firstorder_InterquartileRange",
                  "firstorder_MeanAbsoluteDeviation", "firstorder_Mean", "firstorder_Median",
                  "firstorder_RobustMeanAbsoluteDeviation", "firstorder_RootMeanSquared",
                  "firstorder_Variance", "shape_SurfaceVolumeRatio", "shape_Elongation",
                  "shape_Flatness", "shape_Sphericity", "shape_LeastAxisLength",
                  "shape_MajorAxisLength", "shape_Maximum2DDiameterColumn",
                  "shape_Maximum2DDiameterRow", "shape_Maximum2DDiameterSlice",
                  "shape_Maximum3DDiameter", "shape_MeshVolume", "shape_MinorAxisLength",
                  "shape_SurfaceArea", "shape_VoxelVolume")     

# 
cor_matrix <- cor_matrix[target_order, target_order]
p_value_matrix <- p_value_matrix[target_order, target_order]
p_adj_matrix <- p_adj_matrix[target_order, target_order]


star_mat <- matrix("", nrow = nrow(cor_matrix), ncol = ncol(cor_matrix))
star_mat <- ifelse(p_adj_matrix < 0.05/32, "**", 
                   ifelse(p_value_matrix < 0.05, "*", ""))
rownames(star_mat) <- rownames(cor_matrix)
colnames(star_mat) <- colnames(cor_matrix)


### ### ### ### ### minimum
###
ur_names <- rownames(UR_matrix)
cor_names <- rownames(cor_matrix)

#  cor_matrix 
missing_variable <- setdiff(ur_names, cor_names)
missing_variable
#[1] "firstorder_Minimum"
#  32x32 ， NA
new_cor_matrix <- matrix(NA, nrow = 32, ncol = 32)
#  cor_matrix 
new_cor_matrix[1:31, 1:31] <- cor_matrix
# 
rownames(new_cor_matrix) <- c(cor_names, missing_variable)
colnames(new_cor_matrix) <- c(cor_names, missing_variable)
#  UR_matrix 
new_cor_matrix <- new_cor_matrix[ur_names, ur_names]
###
ur_names <- rownames(combined_star_mat)
star_names <- rownames(star_mat)
#  star_mat 
missing_variable <- setdiff(ur_names, star_names)
missing_variable
new_star_mat <- matrix("", nrow = 32, ncol = 32)
#  star_mat 
new_star_mat[1:31, 1:31] <- star_mat
# 
rownames(new_star_mat) <- c(star_names, missing_variable)
colnames(new_star_mat) <- c(star_names, missing_variable)
#  combined_star_mat 
new_star_mat <- new_star_mat[ur_names, ur_names]

# lowerlower
# new_cor_matrix   
UR_matrix[lower.tri(UR_matrix, diag = FALSE)] <- new_cor_matrix[lower.tri(new_cor_matrix, diag = FALSE)]
combined_star_mat[lower.tri(combined_star_mat, diag = FALSE)] <- new_star_mat[lower.tri(new_star_mat, diag = FALSE)]

### ### ### ### ###
pdf("Heatmap_UR.pdf", width = 8, height = 8)

pheatmap(UR_matrix,name="rg_UR",
         cluster_rows=FALSE, 
         cluster_cols = FALSE, 
         border = "white" ,
         cellwidth = 8, cellheight = 8, 
         scale="none",
         display_numbers = combined_star_mat,
         fontsize_number = 6, # 
         color = colorRampPalette(c( "#5b98e0","white","firebrick3" ))(50), 
         annotation_legend="rg",
         fontsize_row = 6, 
         fontsize_col = 6,
         angle_col = c("90"),  
         show_rownames=TRUE
)

dev.off()


#############same for the other 4 lobes#############
