################################strata################################

#################################leadsnp#################################
R
rm(list=ls())
library(data.table)
library(dplyr)
#################################ZJ#################################
# 
input_dir <- "./Assoc_Lung_phenotype_low_fenceng/ZJ"
output_dir <- "./8.strata/1.data_extraction/ZJ"
snp_file <- "./8.strata/172_lead_snps_firstorder_shape.txt"

# SNP
snps <- fread(snp_file)
# 
snps[, SNP_ID := paste(CHR, BP, sep = ":")]

# original.low.imputed.bolt.stats.gz
file_list <- list.files(input_dir, pattern = "^original.*\\.low\\.imputed\\.bolt\\.stats\\.gz$", full.names = TRUE)

# 
for (file in file_list) {
  data <- fread(file)
  data[, SNP_ID := paste(CHR, BP, sep = ":")]
  # SNP
  extracted_data <- data[SNP_ID %in% snps$SNP_ID]
  
  # 
  base_name <- sub("\\.lung\\.low\\.imputed\\.bolt\\.stats\\.gz$", "", basename(file))
  output_file <- file.path(output_dir, paste0(base_name, "_172_lead_snps.txt"))

  fwrite(extracted_data, file = output_file, sep = "\t")
}


# 
file_path <- "./8.strata/1.data_extraction/ZJ"
file_list <- list.files(path = file_path, pattern = "*.txt", full.names = TRUE)

# phenotype
read_and_add_phenotype <- function(file) {
  df <- fread(file)  # fread
  phenotype <- gsub("_assoc.ZJ_172_lead_snps.txt$", "", basename(file))
  df[, phenotype := phenotype]
  return(df)
}

# 
data_list <- lapply(file_list, read_and_add_phenotype)
merged_df <- rbindlist(data_list)
fwrite(merged_df, file = "./8.strata/1.data_extraction/ZJ/merged_result_ZJ_all.csv")



result_df <- merged_df %>%
  group_by(SNP_ID) %>%
  filter(P_BOLT_LMM == min(P_BOLT_LMM)) %>%
  sample_n(1) %>%
  ungroup()

fwrite(result_df, file = "./8.strata/1.data_extraction/ZJ/merged_result_ZJ.csv")




#################################JS#################################
# 
input_dir <- "./Assoc_Lung_phenotype_low_fenceng/JS"
output_dir <- "./8.strata/1.data_extraction/JS"
snp_file <- "./8.strata/172_lead_snps_firstorder_shape.txt"

# SNP
snps <- fread(snp_file)
snps[, SNP_ID := paste(CHR, BP, sep = ":")]

# original.low.imputed.bolt.stats.gz
file_list <- list.files(input_dir, pattern = "^original.*\\.low\\.imputed\\.bolt\\.stats\\.gz$", full.names = TRUE)

for (file in file_list) {
  data <- fread(file)
  data[, SNP_ID := paste(CHR, BP, sep = ":")]
  extracted_data <- data[SNP_ID %in% snps$SNP_ID]
  base_name <- sub("\\.lung\\.low\\.imputed\\.bolt\\.stats\\.gz$", "", basename(file))
  output_file <- file.path(output_dir, paste0(base_name, "_172_lead_snps.txt"))
  fwrite(extracted_data, file = output_file, sep = "\t")
}



# 
file_path <- "./8.strata/1.data_extraction/JS"
file_list <- list.files(path = file_path, pattern = "*.txt", full.names = TRUE)

read_and_add_phenotype <- function(file) {
  df <- fread(file)  # fread
  phenotype <- gsub("_assoc.JS_172_lead_snps.txt$", "", basename(file))
  df[, phenotype := phenotype]
  return(df)
}

# 
data_list <- lapply(file_list, read_and_add_phenotype)
merged_df <- rbindlist(data_list)
fwrite(merged_df, file = "./8.strata/1.data_extraction/JS/merged_result_JS_all.csv") #


result_df <- merged_df %>%
  group_by(SNP_ID) %>%
  filter(P_BOLT_LMM == min(P_BOLT_LMM)) %>%
  sample_n(1) %>%
  ungroup()

fwrite(result_df, file = "./8.strata/1.data_extraction/JS/merged_result_JS.csv")





####################################################################################
R
rm(list=ls())
library(data.table)
library(dplyr)
##################################################################
# 
input_dir <- "./Assoc_Lung_phenotype_low_fenceng/nonsmoke"
output_dir <- "./8.strata/1.data_extraction/nonsmoke"
snp_file <- "./8.strata/172_lead_snps_firstorder_shape.txt"

# SNP
snps <- fread(snp_file)
snps[, SNP_ID := paste(CHR, BP, sep = ":")]

# original.low.imputed.bolt.stats.gz
file_list <- list.files(input_dir, pattern = "^original.*\\.low\\.imputed\\.bolt\\.stats\\.gz$", full.names = TRUE)


for (file in file_list) {
  data <- fread(file)
  data[, SNP_ID := paste(CHR, BP, sep = ":")]
  extracted_data <- data[SNP_ID %in% snps$SNP_ID]
  
  base_name <- sub("\\.lung\\.low\\.imputed\\.bolt\\.stats\\.gz$", "", basename(file))
  output_file <- file.path(output_dir, paste0(base_name, "_172_lead_snps.txt"))
  fwrite(extracted_data, file = output_file, sep = "\t")
}


file_path <- "./8.strata/1.data_extraction/nonsmoke"

file_list <- list.files(path = file_path, pattern = "*.txt", full.names = TRUE)

read_and_add_phenotype <- function(file) {
  df <- fread(file)  # fread
  phenotype <- gsub("_assoc.nonsmoke_172_lead_snps.txt$", "", basename(file))
  df[, phenotype := phenotype]
  return(df)
}

# 
data_list <- lapply(file_list, read_and_add_phenotype)
merged_df <- rbindlist(data_list)
fwrite(merged_df, file = "./8.strata/1.data_extraction/nonsmoke/merged_result_nonsmoke_all.csv")


result_df <- merged_df %>%
  group_by(SNP_ID) %>%
  filter(P_BOLT_LMM == min(P_BOLT_LMM)) %>%
  sample_n(1) %>%
  ungroup()

fwrite(result_df, file = "./8.strata/1.data_extraction/nonsmoke/merged_result_nonsmoke.csv")

