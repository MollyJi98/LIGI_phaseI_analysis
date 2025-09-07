#################upset#################
#devtools::install_github("krassowski/complex-upset")
rm(list=ls())
library(openxlsx)
library(ComplexUpset)
library(ggplot2)

data_first <- read.xlsx("first_shape_7_for_upset.xlsx",sheet = 1)
upset_first <- data_first[,c(10:16)]
data_shape <- read.xlsx("first_shape_7_for_upset.xlsx",sheet = 2)
upset_shape <- data_shape[,c(10:16)]

###########################################
upset_first$type <- "firstorder"
upset_shape$type <- "shape"
data_combine <- rbind(upset_first,upset_shape)

upset_data <- data_combine[rowSums(data_combine[,1:7]) > 0, ]

#  upset
upset_plot <- upset(
  upset_data,
  intersect = colnames(upset_data)[1:7],  # 
  width_ratio = 0.7,
  sort_intersections_by = "cardinality", 
  stripes = upset_stripes(color = c("#f6f6f6", "white")),
  base_annotations = list(
    'Intersection size' = (
      intersection_size(
        counts = TRUE,
        aes(fill = type)  #  type 
      ) + 
          scale_fill_manual(values = c("firstorder" = "firebrick3", "shape" = "#5b98e0")) +  # 
        theme_minimal()
    )
  )
)  + 
  # 
  scale_color_manual(values = c("gray","#000c7d")) + # 
  scale_size_manual(values = c(1,1)) + # 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        axis.text.x = element_blank(),  # x
        axis.ticks.x = element_blank())  # x

# 
upset_plot

ggsave(upset_plot, filename = "ComplexUpset_combine.pdf",
       width = 15, height = 4, device = cairo_pdf)

