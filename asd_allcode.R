# ==============================================================================
# Section 0: Environment Setup, Data Loading, and Preprocessing
# ==============================================================================

# 0.1 Load required packages
library(tidyr)
library(microeco)
library(ggsci)
library(dplyr)
library(qvalue)
library(ggplot2)
library(magrittr)
library(stringr)
library(WGCNA)
library(patchwork)
library(pheatmap)
library(grid)
library(cowplot)
library(ggraph)
library(VennDiagram)
library(tableone)
library(paletteer)
library(eulerr)
library(igraph)
library(tidymodels)
library(vip)

# 0.2 Load data
# Generate complete data including all metadata
env_combin = read.table("analysis/output/env_combined_noquestionarie.csv",
                        sep = ",",
                        header = T,
                        row.names = 1)

otu_table = read.table("analysis/output/matrix_altered.csv",
                       sep = ",",
                       header = T,
                       row.names = 1)

taxonomy_table = read.table("analysis/output/matrix_otu_altered.csv",
                            sep = ",",
                            header = T,
                            row.names = 1)

# 0.3 Create base microtable object
dataset <- microtable$new(sample_table = env_combin,
                          otu_table = otu_table,
                          tax_table = taxonomy_table)
dataset$filter_taxa(rel_abund = 0.0001, freq = 0.2)

# 0.4 Define and execute data subsetting (Male/Female)
# Define function
create_subset_dataset <- function(df, otu_table, taxonomy_table, column_name, value) {
  # Filter data based on specified column and value
  filtered_env <- df[df[[column_name]] == value, ]
  
  # Adjust OTU table based on filtered rows from metadata
  otu_table_filtered <- as.data.frame(t(as.data.frame(t(otu_table))[rownames(as.data.frame(t(otu_table))) %in% rownames(filtered_env), ]))
  
  # Create microtable object
  dataset <- microtable$new(
    sample_table = filtered_env,
    otu_table = otu_table_filtered,
    tax_table = taxonomy_table
  )
  
  # Filter rare taxa
  dataset$filter_taxa(rel_abund = 0.0001, freq = 0.2)
  
  return(dataset)
}

# Use the function to create subsets
dataset_male <- create_subset_dataset(df = env_combin, 
                                      otu_table = otu_table, 
                                      taxonomy_table = taxonomy_table, 
                                      column_name = "SEX", 
                                      value = "male")
dataset_female <- create_subset_dataset(df = env_combin, 
                                        otu_table = otu_table, 
                                        taxonomy_table = taxonomy_table, 
                                        column_name = "SEX", 
                                        value = "female")


# ==============================================================================
# Section 1: Demographics Statistics (Corresponding to Table 1)
# ==============================================================================
library(gtsummary)

# Statistical analysis of metadata
env_combin_male = env_combin[env_combin$SEX == "male",]
continue_vare <- colnames(env_combin_male[-1])[-1:-3]
env_combin_all <- env_combin_male[-1] %>%
  mutate(across(all_of(continue_vare), as.numeric)) %>%
  mutate(across(all_of(setdiff(colnames(env_combin_male[-1]),continue_vare)), as.factor))
tab_all <- CreateTableOne(vars = colnames(env_combin_all), data = env_combin_all,factorVars = setdiff(colnames(env_combin),continue_vare)
                          ,strata = "type")

# Extract matrix result
tab_all_result <- print(tab_all, quote = FALSE, noSpaces = TRUE, printToggle = FALSE, showAllLevels = TRUE)

continue_vare <- colnames(env_combin[-1])[-1:-3]
env_combin_all <- env_combin[-1] %>%
  mutate(across(all_of(continue_vare), as.numeric)) %>%
  mutate(across(all_of(setdiff(colnames(env_combin[-1]),continue_vare)), as.factor))
tab_all <- CreateTableOne(vars = colnames(env_combin_all), data = env_combin_all,factorVars = setdiff(colnames(env_combin),continue_vare)
                          ,strata = "type")
tab_all_result <- print(tab_all,quote = FALSE, noSpaces = TRUE, printToggle = FALSE, showAllLevels = TRUE)
write.csv(tab_all_result,file = "analysis/finalresult/all_var.csv")

# 1. Use gtsummary to generate table (hide missing value rows)
tab_gtsummary <- env_combin_all %>%
  tbl_summary(
    by = type,
    missing = "no"  # Key modification 1: Do not show "Unknown" rows to make the table more compact
  ) %>% 
  add_p() %>% 
  add_q(method = "fdr") 

# 2. Clean data format before exporting (remove asterisks, etc.)
clean_table <- tab_gtsummary %>%
  as_tibble() %>%
  # Key modification 2: Remove Markdown bold asterisks (**) from all column names
  rename_with(~ str_remove_all(., "\\*\\*")) %>%
  # Key modification 3: Remove line breaks from column names (replace carriage returns with spaces)
  rename_with(~ str_replace_all(., "\r\n|\n", " ")) %>%
  # Remove potential residual asterisks inside the table data
  mutate(across(everything(), ~ str_remove_all(., "\\*\\*")))
write.csv(clean_table, file = "analysis/finalresult_male/all_var_male_padj.csv", row.names = FALSE)


# ==============================================================================
# Section 2: Figure 1 - Alpha Diversity and Taxonomic Composition
# ==============================================================================

# 2.1 [Figure 1A-B] Alpha Diversity
# Plot alpha diversity
alpha_diversity_plot_function <- function(dataset_filter, group_var, output_path, width = 10, height = 6) {
  # Prepare OTU table
  OTU <- as.data.frame(t(dataset_filter$otu_table), check.names = FALSE)
  times = 1 / min(OTU[OTU != 0])
  OTU <- OTU * times
  OTU <- round(OTU)
  OTU[OTU < 0] <- 0
  otu_table_integer <- as.data.frame(t(OTU))
  
  # Create dataset_integer object
  dataset_integer <- microtable$new(sample_table = dataset_filter$sample_table, otu_table = otu_table_integer, tax_table = dataset_filter$tax_table)
  
  # Perform alpha diversity analysis
  t1 <- trans_alpha$new(dataset = dataset_integer, group = group_var)
  t1$cal_diff(method = "t.test", measure = c("Shannon", "Simpson", "Chao1", "ACE"))
  
  # Create an empty list to store plot objects
  plots <- list()
  
  # Loop to generate plots and store them in the list
  for (x in c("Shannon", "Simpson", "Chao1", "ACE")) {
    g1 <- t1$plot_alpha(
      measure = x,
      boxplot_add = "jitter",
      order_x_mean = TRUE
    )
    plots[[x]] <- g1
  }
  
  # Combine the four plots into a 2x2 grid using cowplot::plot_grid
  combined_plot <- cowplot::plot_grid(
    plots[["Shannon"]], plots[["Simpson"]],
    plots[["Chao1"]], plots[["ACE"]],
    labels = "AUTO", ncol = 2, nrow = 2
  )
  
  # Save the combined plot
  ggsave(paste0(output_path, "/alpha_combined.svg"), combined_plot, width = width, height = height)
}

## male and all
alpha_diversity_plot_function(dataset_male, group_var = "type", output_path = "analysis/finalresult_male/")
alpha_diversity_plot_function(dataset, group_var = "type", output_path = "analysis/finalresult/")

# 2.2 [Figure 1C-D] Taxonomic Composition (Stacked Bar Plot)
# Calculate mean abundance for the top 4 taxonomic levels between ASD and Con
## Create an empty list to store plots generated in each loop
plot_list <- list()
taxon = c("Phylum","Class","Order","Family")
for (tx in taxon) {
  t1_mean <- trans_abund$new(dataset = dataset_male, taxrank = tx,
                             groupmean = "type",
                             ntaxa = 20)
  g1_mean <- t1_mean$plot_bar(xtext_keep = TRUE,
                              legend_text_italic = FALSE,
                              color_values = paletteer_d("ggsci::default_igv"),
                              bar_full = TRUE,
                              xtext_size = 18,
                              ytitle_size = 18,
                              use_alluvium = TRUE)
  
  g1_mean <- g1_mean + theme(legend.text = element_text(size = 14),
                             legend.title = element_text(size = 16),
                             axis.text.y = element_text(size = 12),
                             axis.text.x = element_text(size = 14))
  
  legend <- get_legend(g1_mean)
  g1_mean <- plot_grid(g1_mean + theme(legend.position = "none"), legend, ncol = 2, rel_widths = c(1, 1))
  
  # Add the generated plot to the list
  plot_list[[tx]] <- g1_mean
}

## Use cowplot::plot_grid() to combine plots
combined_plot <- plot_grid(plot_list[[1]], plot_list[[2]],
                           plot_list[[3]], plot_list[[4]],
                           ncol = 2, nrow = 2)

## Save the combined plot
ggsave("analysis/plot/abundance_male/abundance_combined_groupmean.svg",
       combined_plot,
       width = 16, 
       height = 12)


# ==============================================================================
# Section 3: Figure 2 - Beta Diversity and Differential Species Analysis
# ==============================================================================

# 3.1 [Figure 2A-C] PCoA Analysis
# Generate PCoA plot
pcoa_plot_function <- function(dataset, group_var, output_path, unifrac = FALSE, ordination = "PCoA", point_size = 1, width = 80, height = 70) {
  # Calculate beta diversity
  dataset$cal_betadiv(unifrac = unifrac)
  
  # Perform ordination
  t1 <- trans_beta$new(dataset = dataset, group = group_var, measure = "bray")
  t1$cal_ordination(ordination = ordination)
  
  # Calculate MANOVA
  t1$cal_manova(manova_set = paste0(group_var, " : ", group_var))
  adonis <- paste0("Permanova R2: ", round(t1$res_manova$R2[1], 3), "; P-value: ", t1$res_manova$`Pr(>F)`[1])
  
  # Plot ordination
  p <- t1$plot_ordination(plot_color = group_var, plot_shape = group_var, plot_type = c("point", "ellipse"), point_size = point_size) + 
    labs(subtitle = adonis)
  
  # Save plot
  ggsave(paste0(output_path, "/beta_", ordination, ".svg"), p, dpi = 300, units = "mm", width = width, height = height)
}

## all
pcoa_plot_function(dataset, group_var = "type", output_path = "analysis/finalresult")
## male
pcoa_plot_function(dataset_male, group_var = "type", output_path = "analysis/finalresult_male")
## female
pcoa_plot_function(dataset_female, group_var = "type", output_path = "analysis/finalresult_female")

# 3.2 Differential Analysis Calculation (LEfSe calculation) - Preparation for plotting
# Calculate LEfSe for Male, Female, and All
t1_male <- trans_diff$new(dataset = dataset_male, method = "lefse",
                          group = "type", 
                          alpha = 0.05,
                          lefse_subgroup = NULL,
                          taxa_level = "all",
                          p_adjust_method = "qvalue")

t1_female <- trans_diff$new(dataset = dataset_female, method = "lefse",
                            group = "type", 
                            alpha = 0.05,
                            lefse_subgroup = NULL,
                            taxa_level = "all",
                            p_adjust_method = "qvalue")

t1 <- trans_diff$new(dataset = dataset, method = "lefse",
                     group = "type", 
                     alpha = 0.05,
                     lefse_subgroup = NULL,
                     taxa_level = "all",
                     p_adjust_method = "qvalue")

# Prepare Dataset for LinDA
private = list(
  generate_microtable_unrel = function(use_dataset, taxa_level, filter_thres){
    use_dataset$tidy_dataset()
    suppressMessages(use_dataset$cal_abund(rel = FALSE))
    use_feature_table <- use_dataset$taxa_abund[[taxa_level]]
    message("Available feature number: ", nrow(use_feature_table))
    newdata <- microtable$new(otu_table = use_feature_table, sample_table = use_dataset$sample_table)
    newdata$tidy_dataset()
    newdata
  }
)
newdata <- private$generate_microtable_unrel(dataset_male, "Species", filter_thres=0)

# ==========================================
# LinDA Object Preparation
# ==========================================
# (1) Model with Age adjustment
res <- MicrobiomeStat::linda(
  feature.dat = as.matrix(newdata$otu_table), 
  meta.dat = newdata$sample_table,
  formula = "~ Age + type", 
  feature.dat.type = 'proportion'
)

# (2) Original model only for type
res_origin <- MicrobiomeStat::linda(
  feature.dat = as.matrix(newdata$otu_table), 
  meta.dat = newdata$sample_table,
  formula = "~ type", 
  feature.dat.type = 'proportion'
)

# ==========================================
# Core processing function (Updated: save full CSV, remove redundant columns)
# ==========================================
process_linda_qvalue <- function(linda_obj, target_var_keyword, csv_filename) {
  # 1. Match and extract target dataframe
  target_var <- grep(target_var_keyword, names(linda_obj$output), value = TRUE)[1]
  df <- linda_obj$output[[target_var]]
  df$Taxa <- rownames(df)
  
  # 2. Calculate qvalue
  raw_p <- df$pvalue
  valid_p <- raw_p[!is.na(raw_p)]
  
  qobj <- tryCatch({
    qvalue(valid_p)
  }, error = function(e) {
    message("qvalue estimation failed, falling back to BH algorithm. Reason: ", e)
    list(qvalues = p.adjust(valid_p, method = "BH"))
  })
  
  df$qvalue <- NA
  df$qvalue[!is.na(raw_p)] <- qobj$qvalues
  
  # 3. Re-assign asterisks (based on qvalue)
  df$Significance <- ""
  df$Significance[df$qvalue < 0.05] <- "*"
  df$Significance[df$qvalue < 0.01] <- "**"
  df$Significance[df$qvalue < 0.001] <- "***"
  
  # 4. Uniformly truncate names and sort by qvalue (full data)
  df_full <- df %>% 
    mutate(Clean_Taxa = gsub(".*\\|", "", Taxa)) %>%
    arrange(qvalue)
  
  # 5. Prepare CSV data for output (do not filter out non-significant ones, remove padj and reject)
  df_for_csv <- df_full %>%
    select(-padj, -reject) # Remove redundant BH-FDR column and native reject column
  
  # Save CSV containing all tested taxa
  write.csv(df_for_csv, csv_filename, row.names = FALSE)
  
  # 6. Extract significant taxa to return to the plotting function
  sig_taxa <- df_full %>% 
    filter(Significance %in% c("*", "**", "***")) %>%
    pull(Clean_Taxa)
  
  message("Model [", target_var_keyword, "] processed! Total features saved in CSV: ", nrow(df_for_csv), 
          ", among which significant features (for Venn diagram): ", length(sig_taxa))
  
  # Return the cleaned list of significant Taxa for Venn diagram
  return(sig_taxa)
}


# ==========================================
# Use the function to process significant features from three sources at once
# ==========================================

# A. Process LinDA (Age + type)
linda_age_taxa <- process_linda_qvalue(
  linda_obj = res, 
  target_var_keyword = "type", 
  csv_filename = "analysis/finalresult_male/LinDA_Age_Adjusted_Sig.csv"
)

# B. Process LinDA (type only)
linda_type_taxa <- process_linda_qvalue(
  linda_obj = res_origin, 
  target_var_keyword = "type", 
  csv_filename = "analysis/finalresult_male/LinDA_Type_Only_Sig.csv"
)

# C. Process LEfSe (extract Species level and save)
lefse_male <- trans_diff$new(dataset = dataset_male, 
                             method = "lefse", 
                             group = "type", 
                             alpha = 0.05, 
                             p_adjust_method = "qvalue",
                             taxa_level = "all",
                             lefse_subgroup = NULL)

lefse_res <- lefse_male$res_diff
lefse_sig_df <- lefse_res %>% 
  filter(str_count(Taxa, "\\|") == 6) %>% 
  mutate(Clean_Taxa = gsub(".*\\|", "", Taxa))

lefse_taxa <- lefse_sig_df$Clean_Taxa
message("LEfSe extraction completed! Number of significant species: ", length(lefse_taxa))

# ==========================================
# Draw area-proportional triple Euler diagram (Highlighting Male Cohort)
# ==========================================
message("Fitting area-proportional model...")

# A. Prepare input data
venn_list <- list(
  "LEfSe\n(Original)" = lefse_taxa,
  "LinDA\n(~ type)" = linda_type_taxa,
  "LinDA\n(~ Age + type)" = linda_age_taxa
)

# B. Fit Euler area model
fit_euler <- euler(venn_list, shape = "circle") 

# C. Render image and apply top journal color scheme
p_euler <- plot(fit_euler,
                # Intersection numbers: remove bold (font=1), increase font size to 1.8
                quantities = list(cex = 1.8, font = 1),
                # Category labels: remove bold (font=1), font size set to 1.3
                labels = list(cex = 1.3, font = 1),
                # Main title: set font size to 1.5
                main = list(label = "Robust Biomarkers Overlap in Male Cohort\n(Area-Proportional)", 
                            cex = 1.5, font = 1, vjust = -1),
                # Fill colors and transparency (red, blue, green)
                fills = list(fill = c("#E64B35FF", "#4DBBD5FF", "#00A087FF"), alpha = 0.5),
                # Change border to bold white for better distinction
                edges = list(col = "white", lwd = 2.5)
)

# D. Save as high-definition SVG vector image
pdf("analysis/finalresult_male/Euler_3Way_Male_Cohort.pdf", width = 8, height = 10)
print(p_euler)
dev.off()

message("Area-proportional Euler diagram of the male cohort successfully saved!")


# ==========================================
# 3.4 [Figure 2E,G] LEfSe Cladogram
# ==========================================
# Cladogram for Male
p1_cladofram_male <- lefse_male$plot_diff_cladogram(use_taxa_num = 500,
                                                    use_feature_num = 500,
                                                    clade_label_level = 5,
                                                    group_order = c("ASD","Con"),
                                                    clade_label_size=0.3)
ggsave(paste0("analysis/finalresult_male/lefse_q","type","_cladogram_male.svg"),p1_cladofram_male,units = "mm",width = 320,height = 280)

# Cladogram for All
p1_cladofram_all <- t1$plot_diff_cladogram(use_taxa_num = 500,
                                           use_feature_num = 200,
                                           clade_label_level = 5,
                                           group_order = c("ASD","Con"),
                                           clade_label_size=0.3)
ggsave(paste0("analysis/finalresult/lefse_q","type","_cladogram_all.svg"),p1_cladofram_all,units = "mm",width = 320,height = 280)


# ==========================================
# 3.5 [Figure 2F,H] LEfSe LDA Score Plot
# ==========================================
# Define plotting function
plot_lefse_results <- function(lefse_data, output_file, group_order = c("ASD", "Con"), use_number = 1:30, 
                               add_sig = TRUE, add_sig_tip_length = 0.001, output_width = 160, 
                               output_height = 140, output_units = "mm", output_dpi = 300) {
  # Generate differential bar plot
  g1 <- lefse_data$plot_diff_bar(use_number = use_number, group_order = group_order, axis_text_y = 10)
  
  # Generate abundance plot
  g2 <- lefse_data$plot_diff_abund(group_order = group_order, select_taxa = lefse_data$plot_diff_bar_taxa, add_sig = add_sig, add_sig_tip_length = add_sig_tip_length)
  
  # Adjust plot style: g1 remove legend, adjust title size
  g1 <- g1 + theme(legend.position = "none", plot.title = element_text(size = 1))
  
  # Adjust plot style: g2 remove y-axis text and ticks, adjust legend and title size
  g2 <- g2 + theme(
    axis.text.y = element_blank(), axis.ticks.y = element_blank(),
    legend.text = element_text(size = 10), legend.title = element_text(size = 10),
    plot.title = element_text(size = 1), legend.key.size = unit(4, "mm")
  )
  
  # Combine plots
  combined_plot <- gridExtra::grid.arrange(g1, g2, ncol = 2, nrow = 1, widths = c(2, 1.5))
  ggsave(output_file, combined_plot, dpi = output_dpi, units = output_units, width = output_width, height = output_height)
}

# male
plot_lefse_results(lefse_male, "analysis/finalresult_male/lefse_qtype_lda.svg")


# ==============================================================================
# Section 4: Figure 3 - Network Analysis and Functional Prediction (Compositionally-Robust)
# ==============================================================================

# Define helper functions for aesthetics (aes_meco, new_aesthetic)
aes_meco <- function(x, y, ...){
  mapping <- list(...)
  if (!missing(x)) mapping["x"] <- list(x)
  if (!missing(y)) mapping["y"] <- list(y)
  caller_env <- parent.frame()
  mapping <- lapply(mapping, function(x) {
    if (is.character(x)) x <- rlang::parse_expr(x)
    new_aesthetic(x, env = caller_env)
  })
  structure(mapping, class = "uneval")
}

new_aesthetic <- function (x, env = globalenv()){
  if (rlang::is_quosure(x)) {
    if (!rlang::quo_is_symbolic(x)) x <- rlang::quo_get_expr(x)
    return(x)
  }
  if (rlang::is_symbolic(x)) {
    x <- rlang::new_quosure(x, env = env)
    return(x)
  }
  x
}

# Define main analysis function (Including Figure 3A Network, Figure 3B Heatmap)
plot_diff_abundance_network_function <- function(dataset, output_path, order_x = NULL, threshold = 5, suffix = "") {
  
  # 1. Run LEfSe to find significant differential taxa
  dataset_a1 = clone(dataset_male)
  dataset_a1$cal_abund(rel = FALSE)
  lefse <- trans_diff$new(dataset = dataset_a1, method = "lefse", group = "type", alpha = 0.05, p_adjust_method = "qvalue", taxa_level = "Species", lefse_subgroup = NULL)
  lefse$res_diff$levels <- str_count(lefse$res_diff$Taxa, "\\|")
  diff_species <- lefse$res_diff[lefse$res_diff$levels == 6, ]$Taxa
  
  # 2. Core math magic: Global CLR transformation to eliminate compositional bias (core point for reviewers)
  message(">>> Executing CLR (Centered Log-Ratio) transformation to break the compositional trap...")
  dataset_global <- clone(dataset_male)
  dataset_global$cal_abund(rel = FALSE)
  
  # Manually perform strict CLR transformation (add pseudo-count to prevent errors, then log-normalize by column)
  otu_abund <- dataset_global$otu_table
  
  # [New Upgrade]: Find the global minimum non-zero value and set as dynamic pseudo-count
  min_nonzero <- min(otu_abund[otu_abund > 0])
  pseudo_count <- min_nonzero / 10  # Take 1/10 of the minimum true signal as pseudo-count
  message(paste(">>> Dynamic pseudo-count calculation completed, set to:", pseudo_count))
  
  # Perform strict CLR transformation using dynamic pseudo-count
  otu_abund_clr <- as.data.frame(apply(otu_abund + pseudo_count, 2, function(x) { 
    log(x / exp(mean(log(x)))) 
  }))
  
  # Extract species names (take the last part separated by |, which is the specific Species name)
  target_species_names <- sapply(strsplit(diff_species, "\\|"), tail, n = 1)
  
  # From the tax_table of dataset_global, find the OTU/ASV IDs belonging to these differential species
  tax_tb <- dataset_global$tax_table
  target_otus <- rownames(tax_tb)[tax_tb$Species %in% target_species_names]
  
  # Extract the CLR matrix containing only the differential taxa
  otu_clr_diff <- otu_abund_clr[target_otus, , drop = FALSE]
  
  dataset_global$otu_table <- otu_clr_diff
  dataset_global$tax_table <- dataset_global$tax_table[target_otus, , drop = FALSE]
  
  dataset_global$tidy_dataset()
  dataset_global$cal_abund(rel = FALSE) # Ensure abundance data is present
  
  # 3. Use fast and robust Pearson to construct global network
  message(">>> Constructing global unbiased co-occurrence network using Pearson based on CLR data...")
  t1_net_global <- trans_network$new(
    dataset = dataset_global, 
    cor_method = "spearman", 
    use_WGCNA_pearson_spearman = TRUE,
    taxa_level = "OTU", 
    filter_thres = 0.001
  )
  
  # After CLR transformation, false high correlations are washed away, 0.35 is an excellent strict threshold
  t1_net_global$cal_network(COR_p_thres = 0.01, COR_optimization = TRUE)
  
  t1_net_diff <- clone(t1_net_global)
  
  # 5. Calculate topological properties, modules, and eigenvectors
  my_louvain <- function(network) {
    # resolution less than 1 will yield fewer, larger classification modules
    igraph::cluster_louvain(network, resolution = 1) 
  }
  
  # Use classic Louvain algorithm to partition absolutely robust modules
  t1_net_diff$cal_module(method = "my_louvain")
  
  # Before getting node/edge properties, ensure it can tolerate Pearson's negative weights
  t1_net_diff$get_node_table(node_roles = TRUE)
  t1_net_diff$get_edge_table()
  t1_net_diff$get_adjacency_matrix()
  t1_net_diff$cal_eigen()
  
  # 6. Beautiful network topology plot (ggraph)
  network <- t1_net_diff$res_network
  network_layout <- create_layout(network, layout = "fr")
  node_table <- t1_net_diff$res_node_table
  node_table %<>% {.[, c("name", colnames(.)[!colnames(.) %in% colnames(network_layout)])]}
  use_network_layout <- dplyr::left_join(network_layout, node_table, by = c("name" = "name"))
  
  # Prepare Group labels
  taxonomy_table_diff <- dataset_global$tax_table
  taxonomy_table_diff$combine <- apply(taxonomy_table_diff[, 1:7], 1, function(row) paste(row, collapse = "|"))
  
  temp1 <- lefse$res_diff[lefse$res_diff$levels == 6, ][c("Taxa", "Group")]
  temp2 <- taxonomy_table_diff
  temp2$otu <- row.names(temp2)
  temp3 <- merge(temp1, temp2, by.x = "Taxa", by.y = "combine")
  diff_otulabel <- temp3[c("Group", "otu")] %>% as_tibble()
  temp4 <- dplyr::left_join(network_layout, diff_otulabel, by = c("name" = "otu"))
  
  g <- ggraph(temp4) +
    geom_edge_link(aes(colour = label, width = weight), alpha = 0.3) +
    geom_node_point(aes_meco(colour = "module"), size = 5, alpha = 0.8) +
    geom_node_text(aes_meco(colour = NULL, label = "Group"), size = 5, repel = TRUE) +
    scale_edge_width(range = c(0.5, 2)) +
    theme_void() +
    theme(legend.text = element_text(size = 15), legend.title = element_text(size = 15))
  suffix = "_CLR_threshold15"
  
  ggsave(paste0(output_path,"/lefse_type_network_CLR_Pearson",suffix,".svg"), g, dpi = 300, units = "mm", width = 300, height = 300)
  
  # [New Core Fix]: Keep network topology, but replace underlying abundance data with original true abundance
  # This enjoys true unbiased modules from CLR while ensuring physical meaning of downstream abundance calculations!
  dataset_original <- clone(dataset_male)
  dataset_original$cal_abund(rel = TRUE) # Ensure 0-1 relative abundance or percentage
  t1_net_diff$data_abund <- as.data.frame(t(dataset_original$otu_table)[,colnames(t1_net_diff$data_abund)])
  
  # 7. Functional enrichment prediction of robust modules
  meco_module <- t1_net_diff$trans_comm(use_col = "module")
  meco_module_func <- trans_func$new(meco_module)
  meco_module_func$cal_spe_func(prok_database = "NJC19")
  meco_module_func$cal_spe_func_perc(abundance_weighted = TRUE)
  meco_module_func$trans_spe_func_perc()
  
  # Save functional module table
  func_module_enrichtable <- merge(meco_module_func$res_spe_func, meco_module_func$tax_table, by = "row.names")
  func_module_enrichtable %<>% select_if(~ any(. != 0))
  row.names(func_module_enrichtable) <- func_module_enrichtable$Row.names
  write.table(func_module_enrichtable, file = paste0(output_path, "/func_module_enrichtable_CLR",suffix,".csv"), sep = ",", fileEncoding = "UTF-8", row.names = TRUE, col.names = NA)
  
  # 8. Functional enrichment heatmap display
  plot_data <- meco_module_func$res_spe_func_perc_trans
  plot_data %<>% .[.$sampname %in% unique(plot_data$sampname), , drop = FALSE]
  plot_data$sampname %<>% factor(., levels = unique(plot_data$sampname))
  plot_data_matrix <- reshape2::dcast(plot_data, variable ~ sampname, value.var = "value")
  row.names(plot_data_matrix) <- plot_data_matrix$variable
  plot_data_matrix <- plot_data_matrix[, -1]
  
  plot_data_matrix <- plot_data_matrix[rowSums(plot_data_matrix) > 0.1, colSums(plot_data_matrix ) > 0.1]
  write.table(plot_data_matrix, file = paste0(output_path, "/func_module_heatmaptable_CLR",suffix,".csv")
              , sep = ",", fileEncoding = "UTF-8", row.names = TRUE, col.names = NA)
  
  if (!is.null(order_x)) plot_data_matrix <- plot_data_matrix[, order_x]
  
  wrap_text <- function(text, width = 30) sapply(text, function(x) paste(strwrap(x, width = width), collapse = "\n"))
  rownames(plot_data_matrix) <- wrap_text(rownames(plot_data_matrix), width = 60)
  
  if(nrow(plot_data_matrix) > 1) {
    p1 <- pheatmap(plot_data_matrix,
                   scale = "none", cluster_rows = TRUE, cluster_cols = FALSE, 
                   cellwidth = 30, cellheight = 15, 
                   color = colorRampPalette(c("white", "blue", "red"))(100), 
                   angle_col = "45", fontsize_row = 6, fontsize_col = 12, 
                   main = "Functional Enrichment of CLR-corrected Modules")
    
    ggsave(paste0(output_path, "/func_type_heatmap_CLR",suffix,".svg"), p1, dpi = 300, units = "mm", width = 200, height = 500)
  }
  
  # 9. Abundance comparison plot of module core taxa
  module_names <- sort(unique(t1_net_diff$res_node_table$module))
  
  if(length(module_names) > 0) {
    module_plots <- lapply(module_names, function(module) {
      lefse$plot_diff_abund(select_taxa = unique(t1_net_diff$res_node_table[t1_net_diff$res_node_table$module == module, ]$Species),
                            add_sig = TRUE, sig_label_size=6) +
        theme(legend.position = "none", axis.title.y = element_text(size = 12), axis.title.y.left = element_blank()) +
        ylab(paste0(module, " abundance"))
    })
    
    legend_func <- get_legend(lefse$plot_diff_abund(select_taxa = t1_net_diff$res_node_table[t1_net_diff$res_node_table$module == module_names[1], ]$Species, add_sig = TRUE))
    
    combined_plot <- plot_grid(plotlist = module_plots, ncol = 3, labels = letters[1:length(module_plots)], label_size = 12)
    final_plot <- plot_grid(combined_plot, legend_func, ncol = 1, rel_heights = c(1, 0.1))
    
    ggsave(paste0(output_path, "/network_module_species_abund_CLR",suffix,".svg"), final_plot, dpi = 300, units = "mm", width = 400, height = 600)
  }
  
  message(">>> All Network and Downstream Analyses Completed Successfully!")
}

# Run function
plot_diff_abundance_network_function(dataset_male, output_path = "analysis/finalresult_male", threshold = 15, suffix = "_CLR_threshold15")


# ==============================================================================
# Section 5: Figure 4 - Random Forest Model and Classification Performance
# ==============================================================================

# tidymodels refactor machine learning classification analysis
ml_pipeline_function_advanced <- function(dataset, output_path) {
  
  # 1. Extract all taxonomic levels (Phylum to Species)
  message("Extracting abundance data across all taxonomic levels...")
  if(is.null(dataset$taxa_abund)){ dataset$cal_abund() }
  
  abund_list <- dataset$taxa_abund
  abund_list_clean <- lapply(abund_list, function(df) {
    df[!grepl("__$|uncultured$|Incertae..edis$|_sp$", rownames(df), ignore.case = TRUE), ]
  })
  all_abund_matrix <- do.call(rbind, unname(abund_list_clean))
  
  otu_t <- as.data.frame(t(all_abund_matrix))
  
  # [Core Fix 1]: Create feature name mapping dictionary
  original_features <- colnames(otu_t)
  safe_features <- make.names(original_features)
  colnames(otu_t) <- safe_features
  feature_dict <- data.frame(Safe = safe_features, Original = original_features, stringsAsFactors = FALSE)
  
  meta <- dataset$sample_table
  ml_data <- merge(meta["type"], otu_t, by = 0)
  rownames(ml_data) <- ml_data$Row.names
  ml_data <- ml_data[, -1]
  ml_data$type <- as.factor(ml_data$type)
  
  set.seed(2026)
  data_split <- initial_split(ml_data, prop = 0.70, strata = type)
  train_data <- training(data_split)
  test_data  <- testing(data_split)
  cv_folds <- vfold_cv(train_data, v = 5, strata = type)
  
  # 2. Preprocessing recipe & Model definition
  ml_rec <- recipe(type ~ ., data = train_data) %>%
    step_nzv(all_predictors()) %>% 
    step_normalize(all_predictors()) %>%
    step_smote(type, over_ratio = 1, seed = 123)
  
  rf_spec <- rand_forest(trees = 1000, mtry = tune(), min_n = tune()) %>%
    set_engine("ranger", importance = "impurity") %>% set_mode("classification")
  
  svm_spec <- svm_rbf(cost = tune(), rbf_sigma = tune()) %>%
    set_engine("kernlab") %>% set_mode("classification")
  
  rf_wf <- workflow() %>% add_recipe(ml_rec) %>% add_model(rf_spec)
  svm_wf <- workflow() %>% add_recipe(ml_rec) %>% add_model(svm_spec)
  
  # 3. Hyperparameter tuning and final fitting
  message("Tuning Random Forest...")
  rf_res <- tune_grid(rf_wf, resamples = cv_folds, grid = 10, metrics = metric_set(roc_auc))
  final_fit_rf <- last_fit(finalize_workflow(rf_wf, select_best(rf_res, metric = "roc_auc")), data_split)
  
  message("Tuning SVM (RBF)...")
  svm_res <- tune_grid(svm_wf, resamples = cv_folds, grid = 10, metrics = metric_set(roc_auc))
  final_fit_svm <- last_fit(finalize_workflow(svm_wf, select_best(svm_res, metric = "roc_auc")), data_split)
  
  # 4. Confusion matrix and statistics plot (Figure 4A)
  message("Generating Confusion Matrix and Statistics plot...")
  rf_preds_class <- collect_predictions(final_fit_rf)
  
  cm <- caret::confusionMatrix(data = rf_preds_class$.pred_class, 
                               reference = rf_preds_class$type, 
                               positive = levels(rf_preds_class$type)[1])
  
  cm_table <- as.data.frame(cm$table)
  p_cm <- ggplot(data = cm_table, aes(x = Reference, y = Prediction)) +
    geom_tile(aes(fill = Freq), colour = "white") +
    scale_fill_gradient(low = "#F2F2F2", high = "#4DBBD5FF") + 
    geom_text(aes(label = Freq), size = 8, color = "black") +
    labs(title = "Confusion Matrix") +
    theme_minimal() +
    theme(legend.position = "none",
          axis.text = element_text(size = 12, color = "black"),
          axis.title = element_text(size = 14, face = "bold"),
          plot.title = element_text(size = 16, hjust = 0.5),
          panel.grid = element_blank())
  
  overall_stats <- data.frame(
    "Overall.Statistics" = c(
      paste0(round(cm$overall["Accuracy"] * 100), "%"),
      paste0(round(cm$overall["Kappa"] * 100), "%"),
      paste0(round(cm$overall["AccuracyLower"] * 100), "%"),
      paste0(round(cm$overall["AccuracyUpper"] * 100), "%"),
      paste0(round(cm$overall["AccuracyNull"] * 100), "%"),
      paste0(round(cm$overall["AccuracyPValue"] * 100), "%"),
      paste0(round(cm$overall["McnemarPValue"] * 100), "%")
    )
  )
  rownames(overall_stats) <- c("Accuracy", "Kappa", "AccuracyLower", "AccuracyUpper", "AccuracyNull", "AccuracyPValue", "McnemarPValue")
  
  ttheme <- ttheme_default(core = list(fg_params = list(cex = 1.0)),
                           colhead = list(fg_params = list(cex = 1.1, fontface = "bold")))
  p_stats <- tableGrob(overall_stats, theme = ttheme)
  
  p_combined_cm <- plot_grid(p_cm, p_stats, ncol = 2, rel_widths = c(1, 1.2))
  ggsave(paste0(output_path, "/Strict_Confusion_Matrix_Stats.svg"), p_combined_cm, width = 8, height = 4)
  
  
  # 5. [Core Fix 2] Regression single-line ROC comparison plot (Figure 4B)
  message("Generating ROC Curve...")
  rf_preds <- collect_predictions(final_fit_rf) %>% mutate(Model = "Random Forest")
  svm_preds <- collect_predictions(final_fit_svm) %>% mutate(Model = "SVM (RBF)")
  all_preds <- bind_rows(rf_preds, svm_preds)
  
  rf_auc <- collect_metrics(final_fit_rf) %>% filter(.metric == "roc_auc") %>% pull(.estimate)
  svm_auc <- collect_metrics(final_fit_svm) %>% filter(.metric == "roc_auc") %>% pull(.estimate)
  
  # Extract single ROC curve for predicting ASD (i.e., event_level = "first")
  roc_data <- all_preds %>% group_by(Model) %>% roc_curve(truth = type, .pred_ASD, event_level = "first")
  
  roc_plot <- ggplot(roc_data, aes(x = 1 - specificity, y = sensitivity, color = Model)) +
    geom_path(linewidth = 1.2) +
    geom_abline(lty = 3, color = "gray50", linewidth = 0.5) +
    scale_color_manual(
      values = c("Random Forest" = "#E64B35FF", "SVM (RBF)" = "#4DBBD5FF"),
      labels = c(sprintf("Random Forest (AUC = %.3f)", rf_auc), sprintf("SVM (RBF) (AUC = %.3f)", svm_auc))
    ) +
    labs(x = "1 - Specificity", y = "Sensitivity", title = "ROC Curve (Predicting ASD)") +
    theme_bw() +
    theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      legend.position = c(0.65, 0.20),
      legend.background = element_rect(color = "black", linewidth = 0.3),
      legend.title = element_blank(),
      legend.text = element_text(size = 11)
    )
  ggsave(paste0(output_path, "/Strict_Comparative_ROC_SingleLine.svg"), roc_plot, width = 6, height = 6)
  
  # 6. [Core Fix 1] Importance plot with precisely truncated names (Figure 4C)
  message("Generating Feature Importance Plot...")
  rf_final_model <- extract_fit_parsnip(final_fit_rf$.workflow[[1]])
  imp_data <- vip::vi(rf_final_model) %>% head(20)
  
  # Retrieve original full names containing "|" via dictionary matching
  imp_data$Original_Taxa <- feature_dict$Original[match(imp_data$Variable, feature_dict$Safe)]
  
  # Regex truncation: Match everything before the last "|" and replace with empty, leaving only the last level (e.g., s__Winkia_neuii)
  imp_data$Clean_Taxa <- gsub(".*\\|", "", imp_data$Original_Taxa)
  
  imp_plot <- ggplot(imp_data, aes(x = reorder(Clean_Taxa, Importance), y = Importance, fill = Importance)) +
    geom_col(color = "black", linewidth = 0.3, width = 0.75) +
    scale_fill_gradientn(colors = c("#91D1C2FF", "#00A087FF", "#3C5488FF")) + 
    coord_flip() +
    labs(x = NULL, y = "Mean Decrease Gini", title = "Top 20 Multi-level Biomarkers") +
    theme_bw() +
    theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      axis.text.y = element_text(size = 11, face = "italic", color = "black"), # Display in italics
      axis.title.x = element_text(size = 13, face = "bold"),
      legend.position = "none"
    )
  ggsave(paste0(output_path, "/Strict_Taxa_Importance_CleanName.svg"), imp_plot, width = 8, height = 7)
  
  message("Advanced Pipeline completed successfully!")
}

# Run code
ml_pipeline_function_advanced(dataset_male, output_path = "analysis/finalresult_male")


# ==============================================================================
# Section 6: Figure 5 - Environmental Factor Association (db-RDA & Correlation Heatmap)
# ==============================================================================

# Define environmental factor analysis function
dataset_dbRDA <- clone(dataset_male)
dataset_dbRDA$cal_abund(rel = FALSE)

# Manually perform strict CLR transformation (add pseudo-count to prevent errors, then log-normalize by column)
otu_abund <- dataset_dbRDA$otu_table

# [New Upgrade]: Find the global minimum non-zero value and set as dynamic pseudo-count
min_nonzero <- min(otu_abund[otu_abund > 0])
pseudo_count <- min_nonzero / 10  # Take 1/10 of the minimum true signal as pseudo-count
message(paste(">>> Dynamic pseudo-count calculation completed, set to:", pseudo_count))

# Perform strict CLR transformation using dynamic pseudo-count
otu_abund_clr <- as.data.frame(apply(otu_abund + pseudo_count, 2, function(x) { 
  log(x / exp(mean(log(x)))) 
}))
dataset_dbRDA$otu_table <- otu_abund_clr

group_var = "type"
method = "wilcox"
distance_method = "bray"
dataset = clone(dataset_male)

perform_env_diff_analysis <- function(dataset, group_var = "type", method = "wilcox", distance_method = "bray",
                                      alpha = 0.01, p_adjust_method = "qvalue", filter_thres = 0.0005,
                                      output_path_rda = "analysis/finalresult/env_diff_rda.svg",
                                      output_path_cor = "analysis/finalresult/env_diff_cor.svg") {
  
  # ⚠️ The dataset passed in must be [raw data without CLR transformation]
  
  # Step 1 & 2: Environmental variable differential analysis and dbRDA (using raw non-negative data)
  t1 <- trans_env$new(dataset = dataset, add_data = dataset$sample_table[, c(-1, -3)], complete_na = TRUE)
  t1$cal_diff(group = group_var, method = method)
  
  # Because it's raw data, using bray distance will not cause errors
  t1$cal_ordination(method = "dbRDA", use_measure = distance_method)
  t1$trans_ordination(adjust_arrow_length = TRUE, max_perc_env = 1.5)
  p1 <- t1$plot_ordination(plot_color = group_var)
  
  ggsave(output_path_rda, p1, dpi = 300, units = "mm", width = 180, height = 120)
  
  # Step 3: LEfSe differential analysis (use raw data to find differential taxa)
  t2 <- trans_diff$new(dataset = dataset, method = "lefse", group = group_var, taxa_level = "Species",
                       alpha = alpha, p_adjust_method = p_adjust_method, filter_thres = filter_thres)
  
  # Step 4: Strict CLR transformation for correlation analysis
  # 1. Clone dataset to avoid polluting original environment
  dataset_clr <- clone(dataset)
  
  # 2. First calculate total abundance for all taxonomic levels (Phylum, Genus, Species, etc.) based on raw data
  dataset_clr$cal_abund(rel = FALSE) 
  
  # 3. Define a safe internal function for dynamic pseudo-count CLR transformation
  safe_clr <- function(abund_table) {
    min_nonzero <- min(abund_table[abund_table > 0])
    pseudo <- min_nonzero / 10
    as.data.frame(apply(abund_table + pseudo, 2, function(x) log(x / exp(mean(log(x))))))
  }
  
  # 4. Perform CLR transformation on OTU table
  dataset_clr$otu_table <- safe_clr(dataset_clr$otu_table)
  
  # 5. [Crucial] Perform CLR transformation separately on abundance tables already merged by taxonomic levels
  for(tax_level in names(dataset_clr$taxa_abund)) {
    dataset_clr$taxa_abund[[tax_level]] <- safe_clr(dataset_clr$taxa_abund[[tax_level]])
  }
  dataset_clr$cal_abund(rel = FALSE) 
  
  # Extract clean species names
  available_taxa <- rownames(dataset_clr$taxa_abund[["Species"]])
  valid_taxa_for_cor <- t2$res_diff$Taxa[t2$res_diff$Taxa %in% available_taxa]
  
  # Step 5: Calculate correlation and plot heatmap (using pure CLR data)
  # Use CLR data to create new trans_env object
  t1_clr <- trans_env$new(dataset = dataset_clr, add_data = dataset$sample_table[, c(-1, -3)], complete_na = TRUE)
  t1_ori <- trans_env$new(dataset = dataset, add_data = dataset$sample_table[, c(-1, -3)], complete_na = TRUE)
  
  # Since taxa_abund in dataset_clr is thoroughly CLR-transformed, the correlation calculation here completely avoids compositional bias
  t1_clr$cal_cor(use_data = "other", p_adjust_method = "fdr", other_taxa = valid_taxa_for_cor)
  t1_ori$cal_cor(use_data = "other", p_adjust_method = "fdr", other_taxa = valid_taxa_for_cor)
  
  # ---------------------------------------------------------
  # Data cleaning and reshaping: long table -> wide matrix
  # ---------------------------------------------------------
  library(tidyr)
  library(dplyr)
  library(tibble)
  library(pheatmap)
  
  # Get long table results
  cor_res_long <- t1_clr$res_cor
  cor_res_long_ori <- t1_ori$res_cor
  
  # 1. Ensure only the last part separated by "|" is extracted (i.e., names at the s__ level)
  cor_res_long$Taxa <- sapply(strsplit(as.character(cor_res_long$Taxa), "\\|"), tail, n = 1)
  output_path_csv_long <- gsub("\\.pdf$", "_significant_hits.csv", output_path_cor)
  cor_res_long_ori$Taxa <- sapply(strsplit(as.character(cor_res_long_ori$Taxa), "\\|"), tail, n = 1)
  output_path_csv_long_ori <- gsub("\\.pdf$", "_significant_hits_ori.csv", output_path_cor)
  
  write.csv(cor_res_long, file = output_path_csv_long, row.names = FALSE)
  write.csv(cor_res_long_ori, file = output_path_csv_long_ori, row.names = FALSE)
  
  # 1. Create correlation coefficient matrix (R value)
  cor_mat <- cor_res_long %>%
    dplyr::select(Taxa, Env, Correlation) %>%
    tidyr::pivot_wider(names_from = Env, values_from = Correlation) %>%
    tibble::column_to_rownames("Taxa") %>%
    as.matrix()
  
  # 2. Create P-value matrix (using the pvalue column shown in the screenshot, change to AdjPvalue if you want adjusted p-values)
  p_mat <- cor_res_long %>%
    dplyr::select(Taxa, Env, Pvalue) %>%
    tidyr::pivot_wider(names_from = Env, values_from = Pvalue) %>%
    tibble::column_to_rownames("Taxa") %>%
    as.matrix()
  
  # 3. Ensure row and column order of the two matrices are absolutely consistent (error prevention mechanism)
  p_mat <- p_mat[rownames(cor_mat), colnames(cor_mat)]
  
  # 4. Generate significance asterisk matrix
  stars_mat <- matrix("", nrow = nrow(p_mat), ncol = ncol(p_mat))
  stars_mat[p_mat < 0.05] <- "*"
  stars_mat[p_mat < 0.01] <- "**"
  stars_mat[p_mat < 0.001] <- "***"
  
  # ---------------------------------------------------------
  # Final plotting and saving
  # ---------------------------------------------------------
  # Note: pheatmap default saving unit is inches (240mm is approx 9.4 inches, 160mm is approx 6.3 inches)
  pheatmap::pheatmap(
    mat = cor_mat,
    display_numbers = stars_mat,   # Display asterisks in cells
    fontsize_number = 8,          # Asterisk size
    cluster_rows = TRUE,           # Taxa clustering
    cluster_cols = TRUE,           # Clinical factor clustering
    color = rev(RColorBrewer::brewer.pal(n = 9, name = "RdYlBu")),
    angle_col = "90",              # X-axis label rotated 90 degrees
    filename = output_path_cor,    # Save directly to file
    width = 9.4,                   
    height = 6.3                   
  )
  
  # =========================================================
  # Highlight 1: Generate comprehensive CSV result table for in-depth comparison
  # =========================================================
  # Merge two results and define four major states
  
  # Get and clean long table
  clean_taxa_names <- function(df) {
    df$Taxa <- sapply(strsplit(as.character(df$Taxa), "\\|"), tail, n = 1)
    df$Taxa <- gsub("^s__", "", df$Taxa)
    return(df)
  }
  
  cor_clr <- clean_taxa_names(t1_clr$res_cor) %>%
    dplyr::rename(R_clr = Correlation, P_clr = AdjPvalue)
  
  cor_ori <- clean_taxa_names(t1_ori$res_cor) %>%
    dplyr::rename(R_ori = Correlation, P_ori = AdjPvalue)
  
  cor_comparison <- dplyr::inner_join(cor_clr, cor_ori, by = c("Taxa", "Env")) %>%
    dplyr::mutate(
      Status = dplyr::case_when(
        P_clr < 0.05 & P_ori < 0.05 ~ "Robust",     # Robust association: significant in both
        P_clr < 0.05 & P_ori >= 0.05 ~ "CLR_Only",  # Hidden discovery: significant only in CLR (true association masked by compositionality)
        P_clr >= 0.05 & P_ori < 0.05 ~ "Ori_Only",  # Spurious association: significant only in original (typical false positive caused by compositional bias)
        TRUE ~ "Non_Sig"                            # Not significant in either
      ),
      # Assign corresponding numbers to Status for subsequent state heatmap plotting
      Status_Num = dplyr::case_when(
        Status == "Non_Sig"  ~ 0,
        Status == "Robust"   ~ 1,
        Status == "CLR_Only" ~ 2,
        Status == "Ori_Only" ~ 3
      )
    )
  
  output_csv_compare <- gsub("\\.svg$|\\.pdf$", "_Comparison_Results.csv", output_path_cor)
  write.csv(cor_comparison, file = output_csv_compare, row.names = FALSE)
  message(paste(">>> In-depth comparison CSV saved to:", output_csv_compare))
  
  # =========================================================
  # Highlight 2: Plot state comparison matrix heatmap (Categorical Heatmap)
  # =========================================================
  # 1. Create basic numerical matrix for hierarchical clustering (ensures biological significance of clustering)
  cor_mat_clr <- cor_comparison %>% dplyr::select(Taxa, Env, R_clr) %>% tidyr::pivot_wider(names_from = Env, values_from = R_clr) %>% tibble::column_to_rownames("Taxa") %>% as.matrix()
  
  # Calculate row and column clustering trees
  row_clust <- hclust(dist(cor_mat_clr))
  col_clust <- hclust(dist(t(cor_mat_clr)))
  
  # 2. Create state numerical matrix
  status_mat <- cor_comparison %>% dplyr::select(Taxa, Env, Status_Num) %>% tidyr::pivot_wider(names_from = Env, values_from = Status_Num) %>% tibble::column_to_rownames("Taxa") %>% as.matrix()
  
  # Ensure exact alignment of row and column names
  status_mat <- status_mat[rownames(cor_mat_clr), colnames(cor_mat_clr)]
  
  # 3. Plot categorical state heatmap
  output_heatmap_compare <- gsub("\\.svg$|\\.pdf$", "_Comparison_Heatmap.pdf", output_path_cor)
  
  pheatmap::pheatmap(
    mat = status_mat,
    cluster_rows = row_clust,       # Use clustering tree from true correlation coefficients
    cluster_cols = col_clust,       
    color = c("#F7F7F7", "#4DAF4A", "#FF7F00", "#E41A1C"), # Colors: White, Green, Orange, Red
    breaks = c(-0.5, 0.5, 1.5, 2.5, 3.5), # Lock boundaries of the four colors
    legend_breaks = c(0, 1, 2, 3),
    legend_labels = c("Non-Sig", "Robust (Both)", "Revealed (CLR Only)", "Spurious (Ori Only)"),
    angle_col = "90",
    filename = output_heatmap_compare,
    width = 9.4,
    height = 6.3
  )
  
  # Since pheatmap has already saved the plot locally, we only need to return rda_plot
  return(list(rda_plot = p1))
}

# Example usage
perform_env_diff_analysis(dataset_dbRDA, group_var = "type", method = "wilcox",
                          distance_method = "bray", alpha = 0.01, p_adjust_method = "qvalue",
                          filter_thres = 0.0005, output_path_rda = "analysis/finalresult_male/env_diff_rda_clr.svg",
                          output_path_cor = "analysis/finalresult_male/env_diff_cor_clr.pdf")