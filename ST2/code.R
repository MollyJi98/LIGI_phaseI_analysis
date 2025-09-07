#
library(data.table)
cov=fread('cov.txt')
phe=fread('Phe.txt')
cov=cov[,-c(1:2)]
phe=phe[,-c(1:2)]

data <- merge(phe,cov,by="IID")
dim(data)
table(data$smoke,data$sex)
data$smoke2 <- ifelse(data$smoke==999&data$sex==1,1,ifelse(data$smoke==999&data$sex==2,0,data$smoke))
table(data$smoke2 )
data <- as.data.frame(data)
data$smoke2 <- as.factor(data$smoke2)
data$ETS_at_home <- as.factor(data$ETS_at_home)
data$ETS_at_work <- as.factor(data$ETS_at_work)
data$cancer_history <- as.factor(data$cancer_history)

result_all <- list()

for (i in 2:166) {
  phenotype <- names(data)[i]
  formula_str <- paste(phenotype, "~ sex + age + region + smoke2 + pack_year + BMI + ETS_at_home + ETS_at_work")
  fit <- glm(as.formula(formula_str), family = gaussian(link = "identity"), data = data)
  
  # 
  coef_summary <- summary(fit)$coefficients
  coef_df <- as.data.frame(coef_summary)
  coef_df$Variable <- rownames(coef_df)
  rownames(coef_df) <- NULL
  coef_df$Phenotype <- phenotype
  
  result_all[[i]] <- coef_df
}

# 
result_all_df <- do.call(rbind, result_all)

# 
selected_vars <- c("sex", "age", "smoke21", "BMI")
filtered_df <- result_all_df %>%
  filter(Variable %in% selected_vars)
filtered_df <- filtered_df %>%
  group_by(Variable) %>%
  mutate(Pval_adj = p.adjust(`Pr(>|t|)`, method = "fdr")) %>%
  ungroup()


write.table(filtered_df,'BMI_beta.xlsx',quote = F,sep = '\t',row.names = F)


filtered_df <- filtered_df %>%
  mutate(
    OR = exp(Estimate),
    CI = paste0(
      round(exp(Estimate - 1.96 * `Std. Error`), 2),
      " - ",
      round(exp(Estimate + 1.96 * `Std. Error`), 2)
    )
  )

# FDR  P 
filtered_df <- filtered_df %>%
  group_by(Variable) %>%
  mutate(Pval_adj = p.adjust(`Pr(>|t|)`, method = "fdr")) %>%
  ungroup()

final_table <- filtered_df %>%
  select(Phenotype, Variable, OR, CI, `Pr(>|t|)`, Pval_adj)

head(final_table)
write.table(final_table,'result.xlsx',quote = F,sep = '\t',row.names = F)


