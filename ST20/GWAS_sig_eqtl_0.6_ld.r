########################900lead snp ld(>0.6)########################

#!/bin/bash

input_file="390_lead_snps.txt"
output_dir="./ld_0.6_extract"
bfile="./chr_all_1kgv3_2015_EAS"


while IFS= read -r rs_id; do
    rs_id=$(echo "$rs_id" | tr -d '[:space:]')
    if [ -z "$rs_id" ]; then
        continue
    fi

    #  PLINK 
    plink --bfile "$bfile" \
          --r2 \
          --ld-snp "$rs_id" \
          --ld-window-kb 1000 \
          --ld-window 99999 \
          --ld-window-r2 0.6 \
          --out "${output_dir}/${rs_id}_LD_snps"
done < "$input_file"

#
ls -l ./ld_0.6_extract/*_snps.ld | wc -l #388

#
cd ./ld_0.6_extract
find ./ld_0.6_extract -name "*.ld" -exec cat {} + > 388_leadsnps_merged_data_ld_0.6.txt 


R
rm(list=ls())
setwd('./ld_0.6_extract')

library(data.table)
library(dplyr)
library(purrr)

#ldeqtl
ld_data<-fread('388_leadsnps_merged_data_ld_0.6.txt')
eqtl<-fread('eqtl_RES_unique_snpNgene_withMHC.txt')

#chr:bp
ld_data$chr_bp<-paste(ld_data$"CHR_B",ld_data$"BP_B",sep=":")
eqtl$chr_bp<-paste(eqtl$"CHR.x",eqtl$BP,sep=":")

#ld
eqtl2<-subset(eqtl,eqtl$chr_bp %in% ld_data$chr_bp) #91645
#fdreqtl
eqtl3<-subset(eqtl2,eqtl2$qvalue<0.05)
write.table(eqtl3,'388_ld_0.6_eqtl_RES_unique_snpNgene_sig_withMHC.txt', quote=F ,sep = "\t", row.names = FALSE)


lead_snp<-fread('908-3_lead_snps.txt')
result <- lead_snp %>%
  split(.$phenotype) %>%
  map_dfr(~ {
    phenotype_data <- .
    phenotype_ld <- ld_data %>%
      inner_join(phenotype_data, by = c("SNP_A" = "SNP"))
    phenotype_ld$phenotype <- unique(phenotype_data$phenotype)
    phenotype_ld
  })

write.table(result,'908-3_ld_0.6_lead_snps_for_merge.txt', quote=F ,sep = "\t", row.names = FALSE)

gwas_sig<-fread('all_traits_sig_merge_new.txt') #gwas


result_filtered <- result %>%
  group_by(phenotype) %>%
  do({
    #  phenotype 
    current_result <- .
    
    #  gwas_sig  File_Name
    file_name <- gwas_sig %>% 
      filter(File_Name == current_result$phenotype[1]) %>% 
      pull(File_Name) %>% 
      unique()
    
    #  File_Name
    if (length(file_name) > 0) {
      #  gwas_sig  chrpos
      valid_chrpos <- gwas_sig %>%
        filter(File_Name == current_result$phenotype[1]) %>%
        select(chrpos,ALLELE1,ALLELE0, BETA, SE, P_BOLT_LMM)
      
      #  gwas_sig  chrpos， BETA, SE,  P_BOLT_LMM 
      filtered_result <- current_result %>%
        filter(chr_bp %in% valid_chrpos$chrpos) %>%
        left_join(valid_chrpos, by = c("chr_bp" = "chrpos"))
      
      filtered_result
    } else {
      #  File_Name，
      data.frame()
    }
  }) %>%
  ungroup()
result_filtered<-as.data.frame(result_filtered)  
write.table(result_filtered,'908-3_ld_0.6_lead_snps_merge_gwas.txt', quote=F ,sep = "\t", row.names = FALSE)

#eqtl
result_filtered2<-subset(result_filtered,result_filtered$chr_bp %in% eqtl3$chr_bp) #7459
#eqtl
result_filtered3 <- result_filtered2 %>%
  inner_join(eqtl3, by = c("chr_bp" = "chr_bp"), relationship = "many-to-many")


write.table(result_filtered3,'908-3_ld_0.6_eqtl_RES_unique_snpNgene_sig_withMHC_merge_GWAS_eqtl_res.txt', quote=F ,sep = "\t", row.names = FALSE)
