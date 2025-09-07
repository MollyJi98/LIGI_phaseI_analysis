######################summary to susieparquet######################

#!/bin/bash
# 
input_path="./step2_160phe_leadsnp"
output_path="./step3_munge"

# mergesnp.txt
mergesnp_files=($(find "$input_path" -name "*mergesnps.txt"))

# 
for file_path in "${mergesnp_files[@]}"; do
    filename=$(basename -- "$file_path")
    output_filename="${filename%_mergesnp.txt}"

    # 
    output_file="${output_path}/${output_filename}.parquet"

    # python
    python ./polyfun-master/munge_polyfun_sumstats.py \
      --sumstats "$file_path" \
      --n 35469 \
      --out "$output_file" \
      --min-info 0.3 \
      --min-maf 0.01
done

ls ./step3_munge/*.parquet | wc -l #804，mhc



############################################SUSIE############################################

#!/bin/bash
# 
input_dir="./step3_munge"
output_dir="./step4_susie/result_susie"

# .parquet
for file in "$input_dir"/*.parquet; do
    filename=$(basename "$file")
    
    # "_"
    IFS='_' read -ra parts <<< "$filename"
    
    # 
    type="${parts[0]}"
    type2="${parts[1]}"
    feature="${parts[2]}"
    lobe="${parts[3]}"
    a="${parts[4]}"
    
    # "."
    IFS='.' read -ra a_parts <<< "$a"
    
    CHR="${a_parts[0]}"
    START="${a_parts[1]}"
    END2="${a_parts[2]}"
    
    # python
    python ./polyfun-master/finemapper.py \
        --geno "./step1_extract_160phe_plinkfile/CHR${CHR}.${START}.${END2}" \
        --sumstats "$file" \
        --n 35469 \
        --chr "$CHR" \
        --start "$START" \
        --end "$END2" \
        --method susie \
        --allow-missing \
        --non-funct \
        --max-num-causal 5 \
        --out "${output_dir}/finemap.${type}_${type2}_${feature}_${lobe}_${CHR}.${START}.${END2}.gz"
done





###############credibleset annovar###############
all=fread('./all_traits_result_susie.txt')
library(dplyr)

# CHRBP，
distinct_all <- distinct(all, CHR, BP, .keep_all = TRUE)
anno_all<-distinct_all[,c(2,3,3,4,5)]
names(anno_all)<-c("CHR","START","END","REF","ALT")

write.table(anno_all, "./susie_result_160trait_credible_set_snps_for_annovar_ALL.txt", quote=F ,sep = "\t", row.names = FALSE)

#
perl ./annovar/table_annovar.pl \
    ./susie_result_160trait_credible_set_snps_for_annovar_ALL.txt \
    ./annovar/humandb/ \
    -buildver hg19 \
    -out susie_result_160trait_credible_set_snps_annotion_ALL \
    -remove -protocol refGene,cytoBand,exac03,avsnp147,dbnsfp30a -operation g,r,f,f,f -nastring . -csvout -polish



