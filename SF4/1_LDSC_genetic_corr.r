###########ldsc#######

#UR.sh 
#same for other 4 lung lobes
#!/bin/bash
cd ./step1_sumstats_result
# 
sumstats_dir="./step1_sumstats_result"
ldscores_dir="./ldsc/ldsc-master/eas_ldscores"
output_dir="./step4_lobe_inner_ldsc/result/UR"

#  _UR_munge.sumstats.gz ，
files=$(ls -1 ${sumstats_dir}/*_UR_munge.sumstats.gz | sort)

# 
for file1 in $files; do
    for file2 in $files; do
        filename1=$(basename -- "$file1")
        filename2=$(basename -- "$file2")

        a=$(basename -- "$filename1" "_munge.sumstats.gz")
        b=$(basename -- "$filename2" "_munge.sumstats.gz")

        # 
        if [[ "$a" != "$b" && "$file1" < "$file2" ]]; then
            #  ldsc.py 
            ./ldsc-master/ldsc.py \
            --rg $filename1,$filename2 \
            --ref-ld-chr ${ldscores_dir}/ \
            --w-ld-chr ${ldscores_dir}/ \
            --out ${output_dir}/${a}.${b}_rg
        fi
    done
done
