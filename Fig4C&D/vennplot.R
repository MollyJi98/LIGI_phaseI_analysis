#############venn#############
#first order&shape
library(openxlsx)
library(ggvenn)
weien <- read.xlsx("data",sheet="GWAMA_sig")
first <- weien[,c(1:4)]
names(first) <- c('MAGMA','posmap','coloc','SuSIE')
shape <- weien[,c(6:9)]
names(shape) <- c('MAGMA','posmap','coloc','SuSIE')

#first#
venn_dat  <- first
venn_list <- as.list(venn_dat)              
venn_list <- purrr::map(venn_list, na.omit) 

# 绘图
ggvenn(
  data = venn_list,         
  columns = NULL,          
  show_elements = F,       
  label_sep = "\n",      
  show_percentage = T,   
  digits = 1,             
  fill_color = c("#f7c9c1", "#c9eaf2", "#b2e2db", "#c5cbdb"), 
  fill_alpha = 0.5,       
  stroke_color = "white",  
  stroke_alpha = 0.5,     
  stroke_size = 0.5,      
  stroke_linetype = "solid", 
  set_name_color = "black", 
  set_name_size = 6,       
  text_color = "black",    
  text_size = 4           
)

# 保存图片
ggsave("venn_firstorder.pdf", width = 8, height = 6)



#shape#
venn_dat  <- shape
venn_list <- as.list(venn_dat)             
venn_list <- purrr::map(venn_list, na.omit) 

# 绘图
ggvenn(
  data = venn_list,         
  columns = NULL,          
  show_elements = F,      
  label_sep = "\n",     
  show_percentage = T,    
  digits = 1,             
  fill_color = c("#f7c9c1", "#c9eaf2", "#b2e2db", "#c5cbdb"), 
  fill_alpha = 0.5,        
  stroke_color = "white",  
  stroke_alpha = 0.5,    
  stroke_size = 0.5,       
  stroke_linetype = "solid", 
  set_name_color = "black",
  set_name_size = 6,      
  text_color = "black", 
  text_size = 4        
)

# 保存图片
ggsave("venn_shape.pdf", width = 8, height = 6)
