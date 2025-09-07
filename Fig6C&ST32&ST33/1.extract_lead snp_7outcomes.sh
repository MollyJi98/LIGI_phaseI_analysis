########################################################################################################################################
#####################################################################################################
########################################################################################################################################


R
library(data.table)

# 
test<-fread('160phe_unique_leadsnps-v2.txt') #all lead snps
test$CHR_BP<-paste(test$CHR,test$BP,sep=":")
outcome<-fread('NSCLC_for_merge_effect.txt') #bp
colnames(outcome) <- paste0(colnames(outcome), "_LC")
outcome$CHR_BP<-paste(outcome$CHR_LC,outcome$BP_LC,sep=":")
outcome_2<-subset(outcome,outcome$CHR_BP %in% test$CHR_BP )

# CHR_BP
outcome_2_unique <- outcome_2[!duplicated(outcome_2$CHR_BP), ]

test2<-merge(test,outcome_2_unique,by="CHR_BP")

test2$BETA_LC_new<- ifelse(test2$EA==test2$A1_LC & test2$NEA==test2$A2_LC, test2$BETA_LC, ifelse(test2$EA == test2$A2_LC & test2$NEA ==test2$A1_LC,-test2$BETA_LC,"Wrongsnp"))

# excel
write.table(test2, "lead_snp_trait_clumping_merge_outcome.xlsx",, quote = FALSE, sep = '\t', row.names = FALSE )