#####################gwas adj height#####################
for PHENO in $(cut -f3 ./adj_height_phenotype | sort | uniq)
do
    echo "Running GWAS for ${PHENO} on selected SNPs"

    for CHR in {1..23}
    do
        plink2 \
            --bpfile ./ZJ2.8_JS_combine_chr${CHR}.1KG.NJMU \
            --pheno PHENO.txt \
            --pheno-name ${PHENO} \
            --covar covar.txt \
            --covar-name sex,age,BMI,pack_year,region,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,height \
            --extract range regions_to_extract.range \
            --glm hide-covar \
            --covar-variance-standardize \
            --out ./GWAS_adj_height/${PHENO}_assoc.adjheight.imputed.chr${CHR}
    done

    # PHENO
    head -1 ./GWAS_adj_height/${PHENO}_assoc.adjheight.imputed.chr1.${PHENO}.glm.linear > ./GWAS_adj_height/${PHENO}_assoc.adjheight.imputed.ALLchr.txt

    for CHR in {1..23}
    do
        tail -n +2 ./GWAS_adj_height/${PHENO}_assoc.adjheight.imputed.chr${CHR}.${PHENO}.glm.linear >> ./GWAS_adj_height/${PHENO}_assoc.adjheight.imputed.ALLchr.txt
    done

    #  log  log ，
    for CHR in {1..23}
    do
        mv ./GWAS_adj_height/${PHENO}_assoc.adjheight.imputed.chr${CHR}.log \
           ./GWAS_adj_height/log/
        rm -f ./GWAS_adj_height/${PHENO}_assoc.adjheight.imputed.chr${CHR}*
    done

    echo "Completed GWAS and cleanup for ${PHENO}"
done

