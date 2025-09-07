###################TF,GF###################
library(openxlsx)
library(ComplexHeatmap)
library(extrafont)

data <- read.xlsx('TF_Results_ALL_for_plot.xlsx')
firstorder <- read.xlsx('TF_Results_ALL_for_plot.xlsx',sheet = 2)
shape <- read.xlsx('TF_Results_ALL_for_plot.xlsx',sheet = 3)


###################first order###################
dim(firstorder)
data_h <- firstorder[,c(1,7:96)]
row.names(data_h) <- data_h$Marker
data_h <- data_h[,-1]


columns <- colnames(data_h)
order_suffix <- c("UR", "CR", "LR", "UL", "LL")
suffixes <- sapply(columns, function(x) sub(".*_", "", x))
sorted_columns <- columns[order(match(suffixes, order_suffix))]
data_h <- data_h[, sorted_columns]

new_colnames <- sapply(sorted_columns, function(x) sub("_.*", "", x))
colnames(data_h) <- new_colnames

data_heatmap <- as.matrix(data_h) #6,90

star_mat <- matrix("", nrow = nrow(data_heatmap), ncol = ncol(data_heatmap))
#star_mat 
star_mat[data_heatmap < 0.05] <- "*"
star_mat[data_heatmap < 0.05/90] <- "**"
#star_mat <- t(star_mat)

pdf("Heatmap_TF_GF_firstorder_assoc-v2.pdf", width = 15, height = 10)

pheatmap(-log(data_heatmap),
         cluster_rows=FALSE, 
         cluster_cols = FALSE, 
         border = "white" ,
         cellwidth = 7, cellheight = 7, 
         scale="none",
         display_numbers = star_mat,
         # number_color = "#4daf4a",
         fontsize_number = 6,
         color = colorRampPalette(c( "white","firebrick3" ))(50),
         annotation_legend="rg",
         fontsize_row = 6,
         fontsize_col = 6,
         angle_col = c("45"), 
         show_rownames=TRUE,
         show_colnames=TRUE
)

dev.off()

###################shape###################
dim(shape)
data_h <- shape[,c(1,7:76)]
row.names(data_h) <- data_h$Marker
data_h <- data_h[,-1]

columns <- colnames(data_h)
order_suffix <- c("UR", "CR", "LR", "UL", "LL")
suffixes <- sapply(columns, function(x) sub(".*_", "", x))
sorted_columns <- columns[order(match(suffixes, order_suffix))]
data_h <- data_h[, sorted_columns]

new_colnames <- sapply(sorted_columns, function(x) sub("_.*", "", x))
colnames(data_h) <- new_colnames

data_heatmap <- as.matrix(data_h) #33,70

star_mat <- matrix("", nrow = nrow(data_heatmap), ncol = ncol(data_heatmap))
star_mat[data_heatmap < 0.05] <- "*"
star_mat[data_heatmap < 0.05/70] <- "**"

pdf("Heatmap_TF_GF_shape_assoc-v2.pdf", width = 15, height = 10)

pheatmap(-log(data_heatmap),
         cluster_rows=FALSE, 
         cluster_cols = FALSE, 
         border = "white" ,
         cellwidth = 7, cellheight = 7, 
         scale="none",
         display_numbers = star_mat, 
         fontsize_number = 6, 
         color = colorRampPalette(c( "white","firebrick3" ))(50), 
         annotation_legend="rg",
         fontsize_row = 6, 
         fontsize_col = 6,
         angle_col = c("45"),  
         show_rownames=TRUE,
         show_colnames=TRUE
)

dev.off()
