########################################################################
# 
sumstats_dir="./step1_sumstats_result"
output_dir="./step5_phe_different_lobe_ldsc"
ldscores_dir="./ldsc/ldsc-master/eas_ldscores"

# 
cd "$sumstats_dir"
find . -name '*_munge.sumstats.gz' | sort | split -l 5 -d -a 3 - "$output_dir/input_files"

# 
for folder in "$output_dir"/input_files*; do
    files=()
    while IFS= read -r file; do
        files+=("$file")
    done < "$folder"
    first_file="${files[0]}"
    folder_name=$(basename "$first_file" | sed 's/_CR_munge.sumstats.gz//')
    mkdir -p "$output_dir/$folder_name"

    #
    for ((i = 0; i < ${#files[@]}; i++)); do
        for ((j = i + 1; j < ${#files[@]}; j++)); do
            filename1=$(basename "${files[i]}" | sed 's/_munge.sumstats.gz//')
            filename2=$(basename "${files[j]}" | sed 's/_munge.sumstats.gz//')

            #  ldsc.py 
            ./ldsc.py \
                --rg "${files[i]}","${files[j]}" \
                --ref-ld-chr "${ldscores_dir}/" \
                --w-ld-chr "${ldscores_dir}/" \
                --out "${output_dir}/${folder_name}/${filename1}.${filename2}_rg"
        done
    done
done



########################################################################
# 
library(dplyr)

# Define the function to read the 62nd line of a file
read_62nd_line <- function(file_path) {
  lines <- readLines(file_path, warn = FALSE)
  if (length(lines) >= 62) {
    return(lines[62])
  } else {
    return(NA)
  }
}

# Define the base directory
base_dir <- "./step5_phe_different_lobe_ldsc/"
sub_dirs <- list.dirs(base_dir, recursive = FALSE)
result_list <- list()

# Loop through each subdirectory
for (sub_dir in sub_dirs) {
  # Get list of all .log files in the current subdirectory
  log_files <- list.files(sub_dir, pattern = "\\.log$", full.names = TRUE, recursive = TRUE)
  
  # Initialize an empty data frame to store the results for the current subdirectory
  sub_dir_data <- data.frame(line_62 = character(), filename = character(), stringsAsFactors = FALSE)
  
  # Loop through each log file and extract the 62nd line
  for (log_file in log_files) {
    line_62 <- read_62nd_line(log_file)
    filename <- sub("_rg\\.log$", "", basename(log_file))
    sub_dir_data <- rbind(sub_dir_data, data.frame(line_62 = line_62, filename = filename, stringsAsFactors = FALSE))
  }
  
  # Add the data frame for the current subdirectory to the result list
  result_list[[basename(sub_dir)]] <- sub_dir_data
}



library(dplyr)

read_62nd_line <- function(file_path) {
  lines <- readLines(file_path, warn = FALSE)
  if (length(lines) >= 62) {
    return(lines[62])
  } else {
    return(NA)
  }
}

# 
base_dir <- "./step5_phe_different_lobe_ldsc/"

sub_dirs <- list.dirs(base_dir, recursive = FALSE)
sub_dirs <- sub_dirs[grepl("^original_", basename(sub_dirs))]

result_list <- list()


for (sub_dir in sub_dirs) {
  log_files <- list.files(sub_dir, pattern = "\\.log$", full.names = TRUE, recursive = TRUE)
  
  # 
  sub_dir_data <- data.frame(line_62 = character(), filename = character(), stringsAsFactors = FALSE)
  
  # .log62
  for (log_file in log_files) {
    line_62 <- read_62nd_line(log_file)
    filename <- sub("_rg\\.log$", "", basename(log_file))
    sub_dir_data <- rbind(sub_dir_data, data.frame(line_62 = line_62, filename = filename, stringsAsFactors = FALSE))
  }
  
  # 
  result_list[[basename(sub_dir)]] <- sub_dir_data
}

# 
for (name in names(result_list)) {
  df <- result_list[[name]]
  
  # Rstrsplit
  split_lines <- strsplit(df$line_62, "\\s+")
  split_df <- do.call(rbind, lapply(split_lines, function(x) {
    if (length(x) == 12) {
      return(x)
    } else {
      return(rep(NA, 12)) 
    }
  }))
  
  colnames(split_df) <- c("p1", "p2", "rg", "se", "z", "p", "h2_obs", "h2_obs_se", "h2_int", "h2_int_se", "gcov_int", "gcov_int_se")
  df <- cbind(df, split_df)
  df <- df %>% select(-line_62)  # line_62
  
  # 
  result_list[[name]] <- df
}


##################################################################################å
# 
library(ggplot2)
library(gridExtra)

# 
plot_heatmap <- function(corr_matrix, pval_matrix, title) {
  rownames(corr_matrix) <- gsub(".*_", "", rownames(corr_matrix))
  colnames(corr_matrix) <- gsub(".*_", "", colnames(corr_matrix))
  rownames(pval_matrix) <- gsub(".*_", "", rownames(pval_matrix))
  colnames(pval_matrix) <- gsub(".*_", "", colnames(pval_matrix))
  
  # 
  melted_corr_matrix <- data.frame(
    Phenotype1 = rep(rownames(corr_matrix), each = ncol(corr_matrix)),
    Phenotype2 = rep(colnames(corr_matrix), times = nrow(corr_matrix)),
    Correlation = as.vector(corr_matrix),
    PValue = as.vector(pval_matrix)
  )

  # 
  melted_corr_matrix$label <- ifelse(is.na(melted_corr_matrix$Correlation), "NA",
                                     ifelse(melted_corr_matrix$PValue < 0.05, "*", ""))

  melted_corr_matrix$Correlation[is.na(melted_corr_matrix$Correlation)] <- NA

  ggplot(melted_corr_matrix, aes(x = Phenotype1, y = Phenotype2, fill = Correlation)) +
    geom_tile(color = "white") +
    geom_text(aes(label = paste0(round(Correlation, 2), ifelse(label == "NA", "", label))),
              color = "black", size = 3) +
    scale_fill_gradient2(low = "#5b98e0", high = "firebrick3", mid = "white", midpoint = 0,
                         limit = c(-1, 1), space = "Lab", name = "rg") +
    theme_minimal() +
    theme(
      axis.title.x = element_blank(),  
      axis.title.y = element_blank(), 
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(size = 15, face = "bold"),  
      axis.text = element_text(size = 15), 
      legend.text = element_text(size = 10), 
      legend.title = element_text(size = 10) 
    ) +
    ggtitle(title)
}

# 
heatmaps <- list()

#  result_list 
for (name in names(result_list)) {
  df <- result_list[[name]]

  df$p1 <- gsub("./original_|_munge.sumstats.gz|firstorder_|shape_", "", df$p1)
  df$p2 <- gsub("./original_|_munge.sumstats.gz|firstorder_|shape_", "", df$p2)

  #  RobustMeanAbsoluteDeviation  RMAD，MeanAbsoluteDeviation  MAD
  df$p1 <- gsub("RobustMeanAbsoluteDeviation", "RMAD", df$p1)
  df$p2 <- gsub("RobustMeanAbsoluteDeviation", "RMAD", df$p2)
  df$p1 <- gsub("MeanAbsoluteDeviation", "MAD", df$p1)
  df$p2 <- gsub("MeanAbsoluteDeviation", "MAD", df$p2)

  df <- df[!is.na(df$p1) & !is.na(df$p2),]

  phenotypes <- unique(c(df$p1, df$p2))
  corr_matrix <- matrix(NA, nrow = length(phenotypes), ncol = length(phenotypes))
  pval_matrix <- matrix(NA, nrow = length(phenotypes), ncol = length(phenotypes))
  colnames(corr_matrix) <- phenotypes
  rownames(corr_matrix) <- phenotypes
  colnames(pval_matrix) <- phenotypes
  rownames(pval_matrix) <- phenotypes

  #  p 
  for (i in 1:nrow(df)) {
    p1 <- df$p1[i]
    p2 <- df$p2[i]
    rg <- as.numeric(df$rg[i])
    p <- as.numeric(df$p[i])
    corr_matrix[p1, p2] <- ifelse(is.na(rg), 0, ifelse(rg < -1, -1, ifelse(rg > 1, 1, rg)))
    corr_matrix[p2, p1] <- ifelse(is.na(rg), 0, ifelse(rg < -1, -1, ifelse(rg > 1, 1, rg)))  # 
    pval_matrix[p1, p2] <- ifelse(is.na(p), NA, p)
    pval_matrix[p2, p1] <- ifelse(is.na(p), NA, p)  # 
  }

  diag(corr_matrix) <- 1
  diag(pval_matrix) <- 0 

  plot_title <- gsub("Correlation Heatmap for ", "", gsub("original_", "", name))
  heatmap_plot <- plot_heatmap(corr_matrix, pval_matrix, plot_title)

  ggsave(paste0("./step5_phe_different_lobe_ldsc/plot/", plot_title, "_correlation_heatmap.pdf"),
         plot = heatmap_plot, width = 5, height = 5, device = cairo_pdf)

  heatmaps[[name]] <- heatmap_plot
}

rows_per_page <- 4
cols_per_page <- 4

num_plots <- length(heatmaps)
plots_per_page <- rows_per_page * cols_per_page
num_pages <- ceiling(num_plots / plots_per_page)

# 
for (i in 1:num_pages) {
  start_index <- (i - 1) * plots_per_page + 1
  end_index <- min(i * plots_per_page, num_plots)
  current_page_plots <- heatmaps[start_index:end_index]

  #  4x4 
  current_combined_plot <- marrangeGrob(grobs = current_page_plots, ncol = cols_per_page, nrow = rows_per_page, top = NULL)

  # 
  ggsave(paste0("./step5_phe_different_lobe_ldsc/plot/combined_correlation_heatmap_page_", i, ".pdf"),
         plot = current_combined_plot, width = 16, height = 16, device = cairo_pdf, limitsize = FALSE)
}
