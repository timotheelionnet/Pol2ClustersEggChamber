# Load required libraries
library(ggplot2)
library(dplyr)
library(readr)
library(tidyr)

# CUSTOMIZABLE GENE LIST - Option 4: Read genes from a file
gene_list_file <- "histone_genes.txt"

if (file.exists(gene_list_file)) {
  genes <- readLines(gene_list_file)
  genes <- genes[nzchar(trimws(genes))]
  cat("Reading genes from", gene_list_file, "\n")
  cat("Found", length(genes), "genes in the file:\n")
  cat(paste(genes, collapse = ", "), "\n\n")
} else {
  cat("Warning: histone_genes.txt not found. Using default histone genes.\n")
  cat("To use custom genes, create a file called 'histone_genes.txt' with one gene per line.\n\n")
  genes <- c("His_combined", "His2A:CG31618", "His4:CG31611_2", "His2B:CG17949_2", "His3:CG31613_2", "His1:CG31617")
}

cat("Analyzing the following genes:\n")
cat(paste(genes, collapse = ", "), "\n")
cat("Total genes to analyze:", length(genes), "\n\n")

# Function to extract data for a specific gene
extract_gene_data <- function(gene_name) {
  files <- list.files(pattern = "_gene_sums.tab$")
  all_data <- list()
  
  for (file in files) {
    file_data <- read_tsv(file, show_col_types = FALSE, col_names = FALSE)
    
    if (ncol(file_data) >= 4) {
      colnames(file_data) <- c("Gene", "Chr", "Start", "Sum_Signal", 
                              if(ncol(file_data) > 4) paste0("Col", 5:ncol(file_data)) else NULL)
    } else {
      next
    }
    
    gene_data <- file_data %>% 
      filter(Gene == gene_name) %>%
      mutate(Sample = gsub("_gene_sums.tab$", "", file)) %>%
      select(Gene, Chr, Start, Sum_Signal, Sample)
    
    if (nrow(gene_data) > 0) {
      all_data[[file]] <- gene_data
    }
  }
  
  if (length(all_data) > 0) {
    return(do.call(rbind, all_data))
  } else {
    return(data.frame())
  }
}

# Extract data for all genes
all_gene_data <- data.frame()

for (gene in genes) {
  cat("Extracting data for:", gene, "\n")
  gene_data <- extract_gene_data(gene)
  
  if (nrow(gene_data) > 0) {
    all_gene_data <- rbind(all_gene_data, gene_data)
    cat("Found", nrow(gene_data), "entries for", gene, "\n")
  } else {
    cat("Warning: No data found for gene:", gene, "\n")
  }
}

if (nrow(all_gene_data) == 0) {
  stop("No data found for any of the specified genes. Please check your gene names and file structure.")
}

found_genes <- unique(all_gene_data$Gene)
missing_genes <- setdiff(genes, found_genes)

cat("\nSUMMARY:\n")
cat("Requested genes:", length(genes), "\n")
cat("Found genes:", length(found_genes), "\n")
if (length(missing_genes) > 0) {
  cat("Missing genes:", paste(missing_genes, collapse = ", "), "\n")
}
cat("Proceeding with analysis for:", paste(found_genes, collapse = ", "), "\n\n")

# Parse sample names to extract condition and replicate
data <- all_gene_data %>%
  mutate(
    condition = gsub("-rep\\d+$", "", Sample),
    replicate = gsub(".*-rep(\\d+)$", "\\1", Sample),
    replicate = as.numeric(replicate)
  )

# Function to calculate all six comparisons for plotting together
calculate_all_comparisons_for_plot <- function(raw_data) {
  results <- data.frame()
  genes <- unique(raw_data$Gene)
  
  for (gene in genes) {
    gene_data <- raw_data %>% filter(Gene == gene)
    
    cat("\nProcessing gene:", gene, "\n")
    
    # Calculate background averages
    avg_no_halo_dmso <- gene_data %>% filter(condition == "No_Halo_DMSO") %>% summarise(avg = mean(Sum_Signal)) %>% pull(avg)
    avg_no_halo_tri <- gene_data %>% filter(condition == "No_Halo_TRI") %>% summarise(avg = mean(Sum_Signal)) %>% pull(avg)
    avg_no_halo_no_dmso <- gene_data %>% filter(condition == "No_Halo_No-DMSO") %>% summarise(avg = mean(Sum_Signal)) %>% pull(avg)
    avg_no_halo_fp <- gene_data %>% filter(condition == "No_Halo_FP") %>% summarise(avg = mean(Sum_Signal)) %>% pull(avg)
    
    # Calculate control averages (background-subtracted)
    avg_rpb1_dmso_bg <- gene_data %>% filter(condition == "Rpb1_DMSO") %>% summarise(avg = mean(Sum_Signal)) %>% pull(avg) - avg_no_halo_dmso
    avg_spt5_dmso_bg <- gene_data %>% filter(condition == "Spt5_DMSO") %>% summarise(avg = mean(Sum_Signal)) %>% pull(avg) - avg_no_halo_dmso
    avg_paf1_dmso_bg <- gene_data %>% filter(condition == "PAF1_DMSO") %>% summarise(avg = mean(Sum_Signal)) %>% pull(avg) - avg_no_halo_dmso
    avg_rpb1_no_dmso_bg <- gene_data %>% filter(condition == "Rpb1_No_DMSO") %>% summarise(avg = mean(Sum_Signal)) %>% pull(avg) - avg_no_halo_no_dmso
    
    all_replicates <- unique(gene_data$replicate)
    
    for (rep in all_replicates) {
      rep_data <- gene_data %>% filter(replicate == rep)
      conditions <- setNames(rep_data$Sum_Signal, rep_data$condition)
      
      comparisons_list <- list()
      
      # 1. Rpb1 TRI vs DMSO
      if (all(c("Rpb1_DMSO", "Rpb1_TRI") %in% names(conditions))) {
        rpb1_dmso_bg <- conditions["Rpb1_DMSO"] - avg_no_halo_dmso
        rpb1_tri_bg <- conditions["Rpb1_TRI"] - avg_no_halo_dmso
        comparisons_list[["1_Rpb1_TRI"]] <- data.frame(
          Gene = gene, Replicate = rep, 
          Comparison_ID = "1_Rpb1_TRI", 
          Comparison_Order = 1,
          Comparison_Label = "1. Rpb1-TRI vs Rpb1-DMSO",
          Protein = "Rpb1", Treatment_Type = "TRI",
          Control_Ratio = rpb1_dmso_bg / avg_rpb1_dmso_bg,
          Treatment_Ratio = rpb1_tri_bg / avg_rpb1_dmso_bg
        )
      }
      
      # 2. Spt5 TRI vs DMSO  
      if (all(c("Spt5_DMSO", "Spt5_TRI") %in% names(conditions))) {
        spt5_dmso_bg <- conditions["Spt5_DMSO"] - avg_no_halo_dmso
        spt5_tri_bg <- conditions["Spt5_TRI"] - avg_no_halo_tri
        comparisons_list[["2_Spt5_TRI"]] <- data.frame(
          Gene = gene, Replicate = rep,
          Comparison_ID = "2_Spt5_TRI", 
          Comparison_Order = 2,
          Comparison_Label = "2. Spt5-TRI vs Spt5-DMSO",
          Protein = "Spt5", Treatment_Type = "TRI",
          Control_Ratio = spt5_dmso_bg / avg_spt5_dmso_bg,
          Treatment_Ratio = spt5_tri_bg / avg_spt5_dmso_bg
        )
      }
      
      # 3. PAF1 TRI vs DMSO
      if (all(c("PAF1_DMSO", "PAF1_TRI") %in% names(conditions))) {
        paf1_dmso_bg <- conditions["PAF1_DMSO"] - avg_no_halo_dmso
        paf1_tri_bg <- conditions["PAF1_TRI"] - avg_no_halo_tri
        comparisons_list[["3_PAF1_TRI"]] <- data.frame(
          Gene = gene, Replicate = rep,
          Comparison_ID = "3_PAF1_TRI", 
          Comparison_Order = 3,
          Comparison_Label = "3. PAF1-TRI vs PAF1-DMSO",
          Protein = "PAF1", Treatment_Type = "TRI",
          Control_Ratio = paf1_dmso_bg / avg_paf1_dmso_bg,
          Treatment_Ratio = paf1_tri_bg / avg_paf1_dmso_bg
        )
      }
      
      # 4. Rpb1 FP vs No_DMSO
      if (all(c("Rpb1_No_DMSO", "Rpb1_FP") %in% names(conditions))) {
        rpb1_no_dmso_bg <- conditions["Rpb1_No_DMSO"] - avg_no_halo_no_dmso
        rpb1_fp_bg <- conditions["Rpb1_FP"] - avg_no_halo_no_dmso
        comparisons_list[["4_Rpb1_FP"]] <- data.frame(
          Gene = gene, Replicate = rep,
          Comparison_ID = "4_Rpb1_FP", 
          Comparison_Order = 4,
          Comparison_Label = "4. Rpb1-FP vs Rpb1-No_DMSO",
          Protein = "Rpb1", Treatment_Type = "FP",
          Control_Ratio = rpb1_no_dmso_bg / avg_rpb1_no_dmso_bg,
          Treatment_Ratio = rpb1_fp_bg / avg_rpb1_no_dmso_bg
        )
      }
      
      # 5. Spt5 FP vs DMSO
      if (all(c("Spt5_DMSO", "Spt5_FP") %in% names(conditions))) {
        spt5_dmso_bg <- conditions["Spt5_DMSO"] - avg_no_halo_dmso
        spt5_fp_bg <- conditions["Spt5_FP"] - avg_no_halo_fp
        comparisons_list[["5_Spt5_FP"]] <- data.frame(
          Gene = gene, Replicate = rep,
          Comparison_ID = "5_Spt5_FP", 
          Comparison_Order = 5,
          Comparison_Label = "5. Spt5-FP vs Spt5-DMSO",
          Protein = "Spt5", Treatment_Type = "FP",
          Control_Ratio = spt5_dmso_bg / avg_spt5_dmso_bg,
          Treatment_Ratio = spt5_fp_bg / avg_spt5_dmso_bg
        )
      }
      
      # 6. PAF1 FP vs DMSO
      if (all(c("PAF1_DMSO", "PAF1_FP") %in% names(conditions))) {
        paf1_dmso_bg <- conditions["PAF1_DMSO"] - avg_no_halo_dmso
        paf1_fp_bg <- conditions["PAF1_FP"] - avg_no_halo_fp
        comparisons_list[["6_PAF1_FP"]] <- data.frame(
          Gene = gene, Replicate = rep,
          Comparison_ID = "6_PAF1_FP", 
          Comparison_Order = 6,
          Comparison_Label = "6. PAF1-FP vs PAF1-DMSO",
          Protein = "PAF1", Treatment_Type = "FP",
          Control_Ratio = paf1_dmso_bg / avg_paf1_dmso_bg,
          Treatment_Ratio = paf1_fp_bg / avg_paf1_dmso_bg
        )
      }
      
      if (length(comparisons_list) > 0) {
        rep_results <- do.call(rbind, comparisons_list)
        results <- rbind(results, rep_results)
      }
    }
  }
  
  return(results)
}

# Calculate all comparisons
all_comparisons <- calculate_all_comparisons_for_plot(data)

# Export normalized ratios to text file
export_data <- all_comparisons %>%
  select(Gene, Replicate, Comparison_Label, Protein, Treatment_Type, Control_Ratio, Treatment_Ratio) %>%
  arrange(Gene, Comparison_Label, Replicate)

write.table(export_data, "normalized_ratios_all_comparisons.txt", 
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\nExported normalized ratios to: normalized_ratios_all_comparisons.txt\n")

# Reshape data for plotting
plot_data <- all_comparisons %>%
  pivot_longer(cols = c(Control_Ratio, Treatment_Ratio), 
               names_to = "Group", values_to = "Normalized_Ratio") %>%
  mutate(
    Group = case_when(
      Group == "Control_Ratio" ~ "Control",
      Group == "Treatment_Ratio" ~ "Treatment"
    ),
    Position_ID = paste0(sprintf("%02d", Comparison_Order), "_", Comparison_ID),
    Group_Label = case_when(
      Group == "Control" & Treatment_Type == "TRI" ~ paste0(Protein, "-DMSO"),
      Group == "Control" & Treatment_Type == "FP" & Protein == "Rpb1" ~ paste0(Protein, "-No_DMSO"),
      Group == "Control" & Treatment_Type == "FP" & Protein != "Rpb1" ~ paste0(Protein, "-DMSO"),
      Group == "Treatment" ~ paste0(Protein, "-", Treatment_Type),
      TRUE ~ "Unknown"
    ),
    Color_Group = case_when(
      Protein == "Rpb1" & Group == "Control" ~ "light_blue",
      Protein == "Rpb1" & Group == "Treatment" ~ "dark_blue",
      Protein == "Spt5" & Group == "Control" ~ "light_orange", 
      Protein == "Spt5" & Group == "Treatment" ~ "dark_orange",
      Protein == "PAF1" & Group == "Control" ~ "light_teal",
      Protein == "PAF1" & Group == "Treatment" ~ "dark_teal"
    )
  ) %>%
  mutate(
    X_Position = paste0(Position_ID, "_", Group),
    X_Label = Group_Label
  ) %>%
  arrange(Comparison_Order, Group)

# Define colors
color_palette <- c(
  "light_blue" = "#87CEEB",
  "dark_blue" = "#4682B4", 
  "light_orange" = "#FFB366",
  "dark_orange" = "#FF8C00",
  "light_teal" = "#7FDBDA",
  "dark_teal" = "#008B8B"
)

# Create individual comparison plots FIRST
cat("\n=== Creating individual comparison plots ===\n")

individual_protein_comparisons <- list(
  "Rpb1_TRI" = list(comparison = 1, label = "Rpb1-TRI vs Rpb1-DMSO"),
  "Rpb1_FP" = list(comparison = 4, label = "Rpb1-FP vs Rpb1-No_DMSO"),
  "Spt5_TRI" = list(comparison = 2, label = "Spt5-TRI vs Spt5-DMSO"),
  "Spt5_FP" = list(comparison = 5, label = "Spt5-FP vs Spt5-DMSO"),
  "PAF1_TRI" = list(comparison = 3, label = "PAF1-TRI vs PAF1-DMSO"),
  "PAF1_FP" = list(comparison = 6, label = "PAF1-FP vs PAF1-DMSO")
)

for (comparison_name in names(individual_protein_comparisons)) {
  comparison_info <- individual_protein_comparisons[[comparison_name]]
  comparison_order <- comparison_info$comparison
  comparison_label <- comparison_info$label
  
  cat("Creating individual plots for", comparison_name, "\n")
  
  individual_plot_data <- plot_data %>% 
    filter(Comparison_Order == comparison_order)
  
  for (gene in unique(individual_plot_data$Gene)) {
    gene_individual_data <- individual_plot_data %>% filter(Gene == gene)
    
    treatment_avgs <- gene_individual_data %>%
      filter(Group == "Treatment") %>%
      group_by(X_Position) %>%
      summarise(mean_ratio = mean(Normalized_Ratio), .groups = 'drop')
    
    x_order <- gene_individual_data %>%
      select(X_Position, X_Label, Comparison_Order, Group) %>%
      distinct() %>%
      arrange(Comparison_Order, Group) %>%
      pull(X_Position)
    
    x_labels <- gene_individual_data %>%
      select(X_Position, X_Label) %>%
      distinct() %>%
      arrange(match(X_Position, x_order)) %>%
      pull(X_Label)
    
    gene_individual_data$X_Position <- factor(gene_individual_data$X_Position, levels = x_order)
    
    # Dynamic Y-axis scaling
    max_value <- max(gene_individual_data$Normalized_Ratio, na.rm = TRUE)
    min_value <- min(gene_individual_data$Normalized_Ratio, na.rm = TRUE)
    
    y_min <- min(-0.3, min_value - 0.1)
    y_max <- max(2.0, max_value + 0.2)
    
    if (y_max > 2.0) {
      y_max <- ceiling(y_max * 2) / 2
    }
    
    if (y_max <= 2.0) {
      y_breaks <- seq(0, 2.0, 0.5)
    } else {
      y_breaks <- seq(0, y_max, 0.5)
    }
    
    plot_y_max <- y_max + (y_max - y_min) * 0.1
    
    # Create plot
    p_individual <- ggplot(gene_individual_data, aes(x = X_Position, y = Normalized_Ratio, color = Color_Group)) +
      geom_point(size = 5, alpha = 0.7) +
      stat_summary(fun = mean, geom = "crossbar", width = 0.5, 
                   color = "black", linewidth = 0.8, alpha = 0.7) +
      geom_text(data = treatment_avgs,
                aes(x = X_Position, y = mean_ratio, label = sprintf("%.2f", mean_ratio)),
                color = "black", vjust = -0.5, size = 10, fontface = "bold", inherit.aes = FALSE) +  # Increased from size = 7 to size = 10
      scale_color_manual(values = color_palette, guide = "none") +
      scale_y_continuous(limits = c(y_min, plot_y_max), breaks = y_breaks) +
      scale_x_discrete(labels = NULL) +
      geom_hline(yintercept = 1, linetype = "dashed", color = "gray50", alpha = 0.7) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", alpha = 0.7) +
      theme_minimal() +
      theme(
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 24, face = "bold"),  # Increased from size = 20 to size = 24
        axis.title = element_text(size = 26, face = "bold"),   # Increased from size = 22 to size = 26
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        plot.title = element_blank(),
        plot.subtitle = element_blank()
      )
    
    # Save the plot with width reduced by 40% more (5.25 * 0.6 = 3.15)
    gene_safe <- gsub(":", "_", gene)
    ggsave(paste0(gene_safe, "_", comparison_name, "_individual_comparison.png"), 
           plot = p_individual, width = 3.15, height = 8, dpi = 300)
    ggsave(paste0(gene_safe, "_", comparison_name, "_individual_comparison.pdf"), 
           plot = p_individual, width = 3.15, height = 8)
    
    cat("Created", comparison_name, "individual comparison plot for", gene, "\n")
  }
}

# Export data for each individual comparison separately
for (comparison_name in names(individual_protein_comparisons)) {
  comparison_info <- individual_protein_comparisons[[comparison_name]]
  comparison_order <- comparison_info$comparison
  
  individual_export_data <- export_data %>%
    filter(gsub("\\D", "", Comparison_Label) == as.character(comparison_order)) %>%
    arrange(Gene, Comparison_Label, Replicate)
  
  filename <- paste0("normalized_ratios_", comparison_name, "_individual.txt")
  write.table(individual_export_data, filename, sep = "\t", row.names = FALSE, quote = FALSE)
  
  cat("Exported", comparison_name, "individual ratios to:", filename, "\n")
}

cat("\n=== Individual comparison plots completed ===\n")

print("Individual comparison plots created:")
print("  - [gene]_Rpb1_TRI_individual_comparison.png/pdf")
print("  - [gene]_Rpb1_FP_individual_comparison.png/pdf")  
print("  - [gene]_Spt5_TRI_individual_comparison.png/pdf")
print("  - [gene]_Spt5_FP_individual_comparison.png/pdf")
print("  - [gene]_PAF1_TRI_individual_comparison.png/pdf")
print("  - [gene]_PAF1_FP_individual_comparison.png/pdf")
print(paste("Analyzed", length(unique(plot_data$Gene)), "genes"))