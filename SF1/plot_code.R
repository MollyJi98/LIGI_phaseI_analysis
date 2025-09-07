#############
#pca，pc
library(data.table)
library(ggplot2)

cov=fread('cov.txt')
phe=fread('phe.txt')

ZJID=cov[cov$region==1,]$IID
JSID=cov[cov$region==0,]$IID

ZJ <-subset(phe[,-c(1,34,67,100,133,166)],phe$IID %in% ZJID)
JS <-subset(phe[,-c(1,34,67,100,133,166)],phe$IID %in% JSID)

ZJ.pca <- prcomp(ZJ, scale. = FALSE,rank. = 15)
U.ZJ <- ZJ.pca$x
zj_pc2 <-as.data.frame(U.ZJ[,1:2])
zj_pc2$group <- 'Zhejiang'


JS.pca <- prcomp(JS, scale. = FALSE,rank. = 15)
U.JS <- JS.pca$x
js_pc2 <- as.data.frame(U.JS[,1:2])
js_pc2$group <- 'Jiangsu'


pc2 <- rbind(zj_pc2,js_pc2)

p1 <- ggplot(pc2, aes(PC1, PC2, color = group))+
  geom_point(size = 2.0, shape = 16, alpha = 0.5)+
  theme_bw ()+theme (panel.grid = element_blank ())
p1

ggsave("plot.pdf", plot = p1, width = 8, height = 8)