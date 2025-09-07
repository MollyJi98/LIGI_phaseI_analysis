########################clumping for lead snp################

###################################################step1##########################################
# 
input_dir="./0_sig_remove_outlier_snps/5e-8"  #gwas significcant data(<5e-8)
output_dir="./lead_snps_160phe" #desired output dir

# txt loop
for file in "$input_dir"/*.txt; do
    filename=$(basename "$file" .txt)
    awk 'BEGIN {OFS="\t"} {if(NR==1) print "SNP", "P"; else print $18, $16}' "$file" > "${filename}_temp.txt"
    output_file="${filename/_5e-8}_clumping_0.1"
    plink --bfile ./chr_all_1kgv3_2015_EAS \
          --clump "${filename}_temp.txt" \
          --clump-kb 1000 \
          --clump-p1 0.05 \
          --clump-p2 0.05 \
          --clump-r2 0.1 \
          --out "${output_dir}/${output_file}"
done




####################################step2#############################################
R
# 
input_dir <- "./lead_snps_160phe"
output_file <- "lead_snps_160_phenotypes.txt"

# .clumped
file_list <- list.files(input_dir, pattern = "\\.clumped$", full.names = TRUE)
merged_data <- data.frame()

# 
for (file in file_list) {
  data <- read.table(file, header = TRUE, stringsAsFactors = FALSE)
  file_name <- basename(file)
  file_name <- gsub("_assoc_sig_clumping_0\\.1\\.clumped$", "", file_name)
  
  data$File_Name <- file_name
  merged_data <- rbind(merged_data, data)
}

# 
write.table(merged_data, file = output_file, sep = "\t", row.names = FALSE, quote = FALSE)


#annotion
perl ./annovar/table_annovar.pl \
    lead_snps_160phe_for_annovar.txt \
    ./annovar/humandb/ \
    -buildver hg19 \
    -out lead_snps_160phe_for_annovar_res \
    -remove -protocol refGene,cytoBand,exac03,avsnp147,dbnsfp30a -operation g,r,f,f,f -nastring . -csvout -polish








####################################step3 reclumping#############################################
#first order
plink --bfile ./chr_all_1kgv3_2015_EAS \
      --clump lead_snp_firstorder_for_clumping2.txt \
      --clump-kb 1000 \
      --clump-p1 0.05 \
      --clump-r2 0.1 \
      --out lead_snp_firstorder_for_clumping2_res


#shape
plink --bfile ./chr_all_1kgv3_2015_EAS \
      --clump lead_snp_shape_for_clumping2.txt \
      --clump-kb 1000 \
      --clump-p1 0.05 \
      --clump-r2 0.1 \
      --out lead_snp_shape_for_clumping2_res
 
