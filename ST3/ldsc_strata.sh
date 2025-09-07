########################################20240513 ldsc for strata analysis by JC########################################

########################################step 1########################################
cd ./
mkdir ./ldsc #ldsc
mkdir ./ldsc/ldsc_step1 #ldsc step1
mkdir ./ldsc/ldsc_step1/ZJ
mkdir ./ldsc/ldsc_step1/JS
mkdir ./ldsc/ldsc_step1/nonsmoke
mkdir ./ldsc/ldsc_step1/smoke



###################ZJ###################
R
library(data.table)
setwd('./ZJ')

# 
file_path <- "./ZJ" #
ldsc_step1_path <- "./ldsc/ldsc_step1/ZJ/" #
file_pattern <- "ZJ.lung.low.imputed.bolt.stats.gz" #

#  SNP_chrpos_matching
link <- fread('./ldsc/SNP_chrpos_matching.txt')

#  ZJ.lung.low.imputed.bolt.stats.gz 
files <- list.files(file_path, pattern = file_pattern, full.names = TRUE)

# 
for (file in files) {

  a <- fread(file)
  #  chrpos 
  a$chrpos <- paste(a$CHR, a$BP, sep = ":")
  #  link  chrpos 
  a1 <- subset(a, a$chrpos %in% link$chrpos)
  #  rsid
  a2 <- merge(a1, link, by = "chrpos")

  a3 <- a2[, c("SNP", "CHR", "BP", "GENPOS", "ALLELE1", "ALLELE0", "A1FREQ", "INFO", "CHISQ_LINREG", "P_LINREG", 
               "BETA", "SE", "CHISQ_BOLT_LMM_INF", "P_BOLT_LMM_INF", "CHISQ_BOLT_LMM", "P_BOLT_LMM", "chrpos", "RSID")]
  
  output_file_name <- paste0(ldsc_step1_path, gsub(".ZJ.lung.low.imputed.bolt.stats.gz", "_for_LDSC.txt", basename(file)))
  
  # 
  write.table(a3, file = output_file_name, quote = FALSE, sep = "\t", row.names = FALSE)
}

##!/bin/sh
##cd ./ldsc/ldsc_step1/JS
#module load bioinfo
#module load R
#Rscript step1_JS.r
###################JS rs（step1_JS.r）###################
R
library(data.table)
setwd('./JS')

# 
file_path <- "./JS" #
ldsc_step1_path <- "./ldsc/ldsc_step1/JS/" #
file_pattern <- "JS.lung.low.imputed.bolt.stats.gz" #

#  SNP_chrpos_matching
link <- fread('./ldsc/SNP_chrpos_matching.txt')
files <- list.files(file_path, pattern = file_pattern, full.names = TRUE)

# 
for (file in files) {
  a <- fread(file)
  a$chrpos <- paste(a$CHR, a$BP, sep = ":")
  a1 <- subset(a, a$chrpos %in% link$chrpos)
  a2 <- merge(a1, link, by = "chrpos")
  a3 <- a2[, c("SNP", "CHR", "BP", "GENPOS", "ALLELE1", "ALLELE0", "A1FREQ", "INFO", "CHISQ_LINREG", "P_LINREG", 
               "BETA", "SE", "CHISQ_BOLT_LMM_INF", "P_BOLT_LMM_INF", "CHISQ_BOLT_LMM", "P_BOLT_LMM", "chrpos", "RSID")]
  output_file_name <- paste0(ldsc_step1_path, gsub(".JS.lung.low.imputed.bolt.stats.gz", "_for_LDSC.txt", basename(file)))
  write.table(a3, file = output_file_name, quote = FALSE, sep = "\t", row.names = FALSE)
}



###################smoke###################
R
library(data.table)
setwd('./smoke')

# 
file_path <- "./smoke" #
ldsc_step1_path <- "./ldsc/ldsc_step1/smoke/" #
file_pattern <- "smoke.lung.low.imputed.bolt.stats.gz" #

#  SNP_chrpos_matching
link <- fread('./ldsc/SNP_chrpos_matching.txt')
files <- list.files(file_path, pattern = file_pattern, full.names = TRUE)

for (file in files) {

  a <- fread(file)
  a$chrpos <- paste(a$CHR, a$BP, sep = ":")
  a1 <- subset(a, a$chrpos %in% link$chrpos)
  a2 <- merge(a1, link, by = "chrpos")
  a3 <- a2[, c("SNP", "CHR", "BP", "GENPOS", "ALLELE1", "ALLELE0", "A1FREQ", "INFO", "CHISQ_LINREG", "P_LINREG", 
               "BETA", "SE", "CHISQ_BOLT_LMM_INF", "P_BOLT_LMM_INF", "CHISQ_BOLT_LMM", "P_BOLT_LMM", "chrpos", "RSID")]
  output_file_name <- paste0(ldsc_step1_path, gsub(".smoke.lung.low.imputed.bolt.stats.gz", "_for_LDSC.txt", basename(file)))
  write.table(a3, file = output_file_name, quote = FALSE, sep = "\t", row.names = FALSE)
}


###################nonsmoke###################
R
library(data.table)
setwd('./nonsmoke')

# 
file_path <- "./nonsmoke" #
ldsc_step1_path <- "./ldsc/ldsc_step1/nonsmoke/" #
file_pattern <- "nonsmoke.lung.low.imputed.bolt.stats.gz" #

link <- fread('./ldsc/SNP_chrpos_matching.txt')
files <- list.files(file_path, pattern = file_pattern, full.names = TRUE)

# 
for (file in files) {
  a <- fread(file)
  a$chrpos <- paste(a$CHR, a$BP, sep = ":") 
  a1 <- subset(a, a$chrpos %in% link$chrpos)
  a2 <- merge(a1, link, by = "chrpos")
  a3 <- a2[, c("SNP", "CHR", "BP", "GENPOS", "ALLELE1", "ALLELE0", "A1FREQ", "INFO", "CHISQ_LINREG", "P_LINREG", 
               "BETA", "SE", "CHISQ_BOLT_LMM_INF", "P_BOLT_LMM_INF", "CHISQ_BOLT_LMM", "P_BOLT_LMM", "chrpos", "RSID")]
  output_file_name <- paste0(ldsc_step1_path, gsub(".nonsmoke.lung.low.imputed.bolt.stats.gz", "_for_LDSC.txt", basename(file)))
  write.table(a3, file = output_file_name, quote = FALSE, sep = "\t", row.names = FALSE)
}







########################################step 2. munge########################################
mkdir ./ldsc #ldsc
mkdir ./ldsc/ldsc_step2 #ldsc step2
mkdir ./ldsc/ldsc_step2/ZJ
mkdir ./ldsc/ldsc_step2/JS
mkdir ./ldsc/ldsc_step2/nonsmoke
mkdir ./ldsc/ldsc_step2/smoke


#munge_sumstats#
source activate ldsc

##############################（ZJ）##############################
cd ./ldsc/ldsc_step2/ZJ
input_dir="./ldsc/ldsc_step1/ZJ"
file_list=$(ls "$input_dir"/original_*_for_LDSC.txt)

# 
for file in $file_list; do
    filename=$(basename "$file" _for_LDSC.txt)
    awk -F'\t' 'BEGIN{OFS="\t"; print "CHR", "BP", "A1", "A2", "BETA", "P", "FRQ", "INFO", "SNP"} NR>1 {printf "%d\t%d\t%s\t%s\t%.6f\t%.200f\t%.3f\t%.3f\t%s\n", $2, $3, $5, $6, $11+0, $16+0, $7+0, $8+0, $18}' "$file" \
    > output.txt
    output_name="${filename}_munge"
    ./software/anaconda3/envs/ldsc/bin/python ./Software/ldsc-master/munge_sumstats.py --N 25100 --info-min 0.3 --sumstats output.txt --out "${output_name}"
    rm output.txt
done


##############################（JS）##############################
cd ./ldsc/ldsc_step2/JS
input_dir="./ldsc/ldsc_step1/JS"

file_list=$(ls "$input_dir"/original_*_for_LDSC.txt)

for file in $file_list; do
    filename=$(basename "$file" _for_LDSC.txt)
    awk -F'\t' 'BEGIN{OFS="\t"; print "CHR", "BP", "A1", "A2", "BETA", "P", "FRQ", "INFO", "SNP"} NR>1 {printf "%d\t%d\t%s\t%s\t%.6f\t%.200f\t%.3f\t%.3f\t%s\n", $2, $3, $5, $6, $11+0, $16+0, $7+0, $8+0, $18}' "$file" \
    > output.txt
    output_name="${filename}_munge"
    ./software/anaconda3/envs/ldsc/bin/python ./Software/ldsc-master/munge_sumstats.py --N 10369 --info-min 0.3 --sumstats output.txt --out "${output_name}"
    rm output.txt
done


##############################（smoke）##############################
cd ./ldsc/ldsc_step2/smoke
input_dir="./ldsc/ldsc_step1/smoke"

file_list=$(ls "$input_dir"/original_*_for_LDSC.txt)

# 
for file in $file_list; do
    filename=$(basename "$file" _for_LDSC.txt)
    awk -F'\t' 'BEGIN{OFS="\t"; print "CHR", "BP", "A1", "A2", "BETA", "P", "FRQ", "INFO", "SNP"} NR>1 {printf "%d\t%d\t%s\t%s\t%.6f\t%.200f\t%.3f\t%.3f\t%s\n", $2, $3, $5, $6, $11+0, $16+0, $7+0, $8+0, $18}' "$file" \
    > output.txt

    output_name="${filename}_munge"
    ./software/anaconda3/envs/ldsc/bin/python ./Software/ldsc-master/munge_sumstats.py --N 15313 --info-min 0.3 --sumstats output.txt --out "${output_name}"

    rm output.txt
done


##############################（nonsmoke）##############################
cd ./ldsc/ldsc_step2/nonsmoke
input_dir="./ldsc/ldsc_step1/nonsmoke"

file_list=$(ls "$input_dir"/original_*_for_LDSC.txt)
for file in $file_list; do
    filename=$(basename "$file" _for_LDSC.txt)
    awk -F'\t' 'BEGIN{OFS="\t"; print "CHR", "BP", "A1", "A2", "BETA", "P", "FRQ", "INFO", "SNP"} NR>1 {printf "%d\t%d\t%s\t%s\t%.6f\t%.200f\t%.3f\t%.3f\t%s\n", $2, $3, $5, $6, $11+0, $16+0, $7+0, $8+0, $18}' "$file" \
    > output.txt

    output_name="${filename}_munge"

    ./software/anaconda3/envs/ldsc/bin/python ./Software/ldsc-master/munge_sumstats.py --N 20148 --info-min 0.3 --sumstats output.txt --out "${output_name}"

    rm output.txt
done



########################################step 3. ########################################
conda activate ldsc
mkdir ./ldsc/ldsc_step3/ZJ_JS
mkdir ./ldsc/ldsc_step3/smoke_nonsmoke


###########ZJ&JS#################
#!/bin/bash
source activate ldsc

cd ./ldsc/ldsc_step3/ZJ_JS

ldsc_step2_path="./ldsc/ldsc_step2"
file_a_path="$ldsc_step2_path/ZJ"
file_b_path="$ldsc_step2_path/JS"
output_dir="$(pwd)"
ldscores_dir="./Software/ldsc-master/eas_ldscores"

file_a=$(mktemp)
file_b=$(mktemp)


find "$file_a_path" -maxdepth 1 -type f -name '*.gz' | sort > "$file_a"
find "$file_b_path" -maxdepth 1 -type f -name '*.gz' | sort > "$file_b"
paste "$file_a" "$file_b" > merged_files.txt

# filename1  filename2
while IFS= read -r line; do
    filename1=$(echo "$line" | awk '{print $1}')
    filename2=$(echo "$line" | awk '{print $2}')
    a="${filename1##*/}"
    a="${a%%_munge.sumstats.gz}"
    b="${filename2##*/}"
    b="${b%%_munge.sumstats.gz}"
    ./software/anaconda3/envs/ldsc/bin/python ./Software/ldsc-master/ldsc.py \
    --rg "$filename1","$filename2" \
    --ref-ld-chr "${ldscores_dir}/" \
    --w-ld-chr "${ldscores_dir}/" \
    --out "${output_dir}/${a}.${b}_rg"
done < merged_files.txt

# 
rm "$file_a" "$file_b" merged_files.txt


###########smoke&nonsmoke#################
#!/bin/bash

source activate ldsc

cd ./ldsc/ldsc_step3/smoke_nonsmoke

ldsc_step2_path="./ldsc/ldsc_step2"
file_a_path="$ldsc_step2_path/smoke"
file_b_path="$ldsc_step2_path/nonsmoke"
output_dir="$(pwd)"
ldscores_dir="./Software/ldsc-master/eas_ldscores"

file_a=$(mktemp)
file_b=$(mktemp)

find "$file_a_path" -maxdepth 1 -type f -name '*.gz' | sort > "$file_a"
find "$file_b_path" -maxdepth 1 -type f -name '*.gz' | sort > "$file_b"

paste "$file_a" "$file_b" > merged_files.txt
while IFS= read -r line; do
    filename1=$(echo "$line" | awk '{print $1}')
    filename2=$(echo "$line" | awk '{print $2}')
    a="${filename1##*/}"
    a="${a%%_munge.sumstats.gz}"
    b="${filename2##*/}"
    b="${b%%_munge.sumstats.gz}"
    ./software/anaconda3/envs/ldsc/bin/python ./Software/ldsc-master/ldsc.py \
    --rg "$filename1","$filename2" \
    --ref-ld-chr "${ldscores_dir}/" \
    --w-ld-chr "${ldscores_dir}/" \
    --out "${output_dir}/${a}.${b}_rg"
done < merged_files.txt

# 
rm "$file_a" "$file_b" merged_files.txt




##################################smoker&nonsmoker##################################
# 
library(dplyr)
library(stringr)

# 
input_dir <- './ldsc_step3/smoke_nonsmoke'

# log
file_paths <- list.files(input_dir, pattern = "\\.log$", full.names = TRUE)

# 
results_df <- data.frame(file_name = character(), genetic_correlation = character(), p_value = character(), stringsAsFactors = FALSE)

# 
for (file_path in file_paths) {
  # 
  file_content <- readLines(file_path)
  
  # "Genetic Correlation: "
  gc_line <- file_content[grep("Genetic Correlation: ", file_content)]
  
  # "P: "
  p_line <- file_content[grep("P: ", file_content)]

  gc_value <- if (length(gc_line) > 0) {
    str_extract(gc_line, "(?<=Genetic Correlation: ).*?(?= \\()")
  } else {
    NA
  }

  p_value <- if (length(p_line) > 0) {
    str_extract(p_line, "(?<=P: ).*")
  } else {
    NA
  }
  
  # 
  file_name <- basename(file_path)
  
  # 
  results_df <- results_df %>% 
    add_row(file_name = file_name, genetic_correlation = gc_value, p_value = p_value)
}

# CSV
output_file <- 'genetic_correlations_smoke_nonsmoke.csv'
write.csv(results_df, output_file, row.names = FALSE)



input_dir <- './ldsc_step3/ZJ_JS'
file_paths <- list.files(input_dir, pattern = "\\.log$", full.names = TRUE)
results_df <- data.frame(file_name = character(), genetic_correlation = character(), p_value = character(), stringsAsFactors = FALSE)


for (file_path in file_paths) {
  file_content <- readLines(file_path)
  gc_line <- file_content[grep("Genetic Correlation: ", file_content)]
  p_line <- file_content[grep("P: ", file_content)]
  gc_value <- if (length(gc_line) > 0) {
    str_extract(gc_line, "(?<=Genetic Correlation: ).*?(?= \\()")
  } else {
    NA
  }
  
  p_value <- if (length(p_line) > 0) {
    str_extract(p_line, "(?<=P: ).*")
  } else {
    NA
  }
  
  # 
  file_name <- basename(file_path)
  
  # 
  results_df <- results_df %>% 
    add_row(file_name = file_name, genetic_correlation = gc_value, p_value = p_value)
}

# CSV
output_file <- 'genetic_correlations_ZJ_JS.csv'
write.csv(results_df, output_file, row.names = FALSE)
