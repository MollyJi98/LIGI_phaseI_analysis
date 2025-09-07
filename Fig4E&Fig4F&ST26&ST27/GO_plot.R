rm(list=ls())

# BiocManager::install("org.Hs.eg.db") #
# BiocManager::install("clusterProfiler")
# install.packages("ggplot2")

library("clusterProfiler")
library(org.Hs.eg.db)
library("ggplot2")
library(openxlsx)


#############################gwama res##########################
#文件预处理
inputFile=read.xlsx("result.xlsx",sheet = "GWAMA_sig")
first <-  inputFile$first_all
shape <-  inputFile$shape_all

###################################################################################
#######################################first#######################################
###################################################################################

diff_entrez<-bitr(
  first,
  fromType = 'SYMBOL',
  toType = 'ENTREZID',
  OrgDb = 'org.Hs.eg.db'
)
head(diff_entrez)


#######################################first-GO################################################
go_enrich<-clusterProfiler::enrichGO(gene = diff_entrez$ENTREZID,
                                     ont = 'all',
                                     keyType = "ENTREZID",
                                     OrgDb = org.Hs.eg.db,
                                     pAdjustMethod = "BH",
                                     pvalueCutoff = 0.05,
                                     qvalueCutoff = 0.05)
#RNTREZ to Symbol
go_enrich<-DOSE::setReadable(go_enrich,
                             OrgDb = org.Hs.eg.db,
                             keyType = 'ENTREZID')

go_result<-go_enrich@result
go_result

write.table(go_result,"GO_RES_first_final_with_GWAMA3.xlsx", quote=F ,sep = "\t", row.names = FALSE)


###################################################################################
#######################################shape#######################################
###################################################################################
diff_entrez<-bitr(
  shape,
  fromType = 'SYMBOL',
  toType = 'ENTREZID',
  OrgDb = 'org.Hs.eg.db'
)
head(diff_entrez)


#######################################shape-GO################################################
go_enrich<-clusterProfiler::enrichGO(gene = diff_entrez$ENTREZID,
                                     ont = 'all',
                                     keyType = "ENTREZID",
                                     OrgDb = org.Hs.eg.db,
                                     pAdjustMethod = "BH",
                                     pvalueCutoff = 0.05,
                                     qvalueCutoff = 0.05)
go_enrich<-DOSE::setReadable(go_enrich,
                             OrgDb = org.Hs.eg.db,
                             keyType = 'ENTREZID')

go_result<-go_enrich@result
go_result

write.table(go_result,"GO_RES_shape_final_with_GWAMA3.xlsx", quote=F ,sep = "\t", row.names = FALSE)





############################plot#####################
library(ggplot2)
library(openxlsx)
first_go <- read.xlsx('/GO_RES_first_final_with_GWAMA3.xlsx')


df <- first_go[order(first_go$p.adjust), ]
df <- subset(df,df$ONTOLOGY=="BP")

p2 <- ggplot(df[1:15,], aes(x = -log10(p.adjust), y = reorder(Description, -p.adjust), size = -log10(p.adjust))) +
  geom_point(aes(color = p.adjust), alpha = 0.9) +
  scale_size_continuous(range = c(3, 9)) +
  scale_color_gradient(low = "#5b98e0", high = "firebrick3") +
  labs(title = "GO Pathway Enrichment Analysis of first order traits associated gene",
       x = "-log10(p-adjust)",
       y = "Pathway",
       size = "-log10(p-adjust)") +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 10, hjust = 1)) 

p2
ggsave("go_res_plot_firstorder.pdf", plot = p2, device = "pdf",width = 12,height = 4)



shape_go <- read.xlsx('GO_RES_shape_final_with_GWAMA3.xlsx')

df <- shape_go[order(shape_go$p.adjust), ]

p2 <- ggplot(df[1:15,], aes(x = -log10(p.adjust), y = reorder(Description, -p.adjust), size = -log10(p.adjust))) +
  geom_point(aes(color = p.adjust), alpha = 0.9) +
  scale_size_continuous(range = c(3, 10)) +
  scale_color_gradient(low = "#5b98e0", high = "firebrick3") +
  labs(title = "GO Pathway Enrichment Analysis of shape traits associated gene",
       x = "-log10(p-adjust)",
       y = "Pathway",
       size = "-log10(p-adjust)") +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 10, hjust = 1))
p2

ggsave("go_res_plot_shape.pdf", plot = p2, device = "pdf",width = 12,height = 4)

