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

# 0.2 Load data
# Generate complete data including all metadata
env_combin = read.table("analysis/output/env_combined_noquestionarie.csv"
                        ,sep = ","
                        #,fileEncoding ="UTF-8"
                        #,dec = " "
                        ,header = T
                        ,row.names = 1
)
otu_table = read.table("analysis/output/matrix_altered.csv"
                       ,sep = ","
                       #,fileEncoding ="UTF-8"
                       #,dec = " "
                       ,header = T
                       ,row.names = 1
)
taxonomy_table = read.table("analysis/output/matrix_otu_altered.csv"
                            ,sep = ","
                            #,fileEncoding ="UTF-8"
                            #,dec = " "
                            ,header = T
                            ,row.names = 1
)

# 0.3 Create base microtable object
dataset <- microtable$new(sample_table = env_combin
                          , otu_table = otu_table
                          , tax_table = taxonomy_table
)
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

# Statistical analysis of metadata
env_combin_male = env_combin[env_combin$SEX == "male",]
continue_vare <- colnames(env_combin_male[-1])[-1:-3]
env_combin_all <- env_combin_male[-1] %>%
  mutate(across(all_of(continue_vare), as.numeric)) %>%
  mutate(across(all_of(setdiff(colnames(env_combin_male[-1]),continue_vare)), as.factor))
tab_all <- CreateTableOne(vars = colnames(env_combin_all), data = env_combin_all,factorVars = setdiff(colnames(env_combin),continue_vare)
                          ,strata = "type")
tab_all_result <- print(tab_all,quote = FALSE, noSpaces = TRUE, printToggle = FALSE, showAllLevels = TRUE)
write.csv(tab_all_result,file = "analysis/finalresult_male/all_var_male.csv")

continue_vare <- colnames(env_combin[-1])[-1:-3]
env_combin_all <- env_combin[-1] %>%
  mutate(across(all_of(continue_vare), as.numeric)) %>%
  mutate(across(all_of(setdiff(colnames(env_combin[-1]),continue_vare)), as.factor))
tab_all <- CreateTableOne(vars = colnames(env_combin_all), data = env_combin_all,factorVars = setdiff(colnames(env_combin),continue_vare)
                          ,strata = "type")
tab_all_result <- print(tab_all,quote = FALSE, noSpaces = TRUE, printToggle = FALSE, showAllLevels = TRUE)
write.csv(tab_all_result,file = "analysis/finalresult/all_var.csv")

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
                             ntaxa = 20
                             #show = 0.00003
  )
  g1_mean <- t1_mean$plot_bar(xtext_keep = TRUE,
                              legend_text_italic = FALSE,
                              color_values = paletteer_d("ggsci::default_igv"),
                              bar_full = TRUE,
                              xtext_size = 18,
                              ytitle_size = 18,
                              use_alluvium = TRUE
  )
  
  g1_mean <- g1_mean + theme(legend.text = element_text(size = 14),
                             legend.title = element_text(size = 16),
                             axis.text.y = element_text(size = 12),
                             axis.text.x = element_text(size = 14)
  )
  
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
       width = 16,  # Width can be adjusted as needed
       height = 12)  # Height can be adjusted as needed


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
                          p_adjust_method = "qvalue"
)
t1_female <- trans_diff$new(dataset = dataset_female, method = "lefse",
                            group = "type", 
                            alpha = 0.05,
                            lefse_subgroup = NULL,
                            taxa_level = "all",
                            p_adjust_method = "qvalue"
)
t1 <- trans_diff$new(dataset = dataset, method = "lefse",
                     group = "type", 
                     alpha = 0.05,
                     lefse_subgroup = NULL,
                     taxa_level = "all",
                     p_adjust_method = "qvalue"
)

# Save LEfSe result tables
# LEfSe analysis (Male)
lefse_male <- trans_diff$new(dataset = dataset_male, 
                             method = "lefse", 
                             group = "type", 
                             alpha = 0.05, 
                             p_adjust_method = "qvalue",
                             taxa_level = "all",
                             lefse_subgroup = NULL)
table(lefse_male$res_diff[lefse_male$res_diff$levels ==6,]$Group)
write.table(lefse_male$res_diff,file = paste0("analysis/finalresult_male/lefse_","type","q_t.csv")
            ,sep = ","
            ,fileEncoding="UTF-8"
            ,row.names = TRUE
            ,col.names = NA
)
write.table(lefse_male$res_abund,file = paste0("analysis/finalresult_male/lefse_","type","abund.csv")
            ,sep = ","
            ,fileEncoding="UTF-8"
            ,row.names = TRUE
            ,col.names = NA
)

## female
lefse_female <- trans_diff$new(dataset = dataset_female, 
                               method = "KW", 
                               group = "type", 
                               alpha = 0.05, 
                               p_adjust_method = "qvalue",
                               taxa_level = "all",
                               lefse_subgroup = NULL)

write.table(lefse_female$res_diff,file = paste0("analysis/finalresult_female/lefse_","type","q.csv")
            ,sep = ","
            ,fileEncoding="UTF-8"
            ,row.names = TRUE
            ,col.names = NA
)
write.table(lefse_female$res_abund,file = paste0("analysis/finalresult_female/lefse_","type","abund.csv")
            ,sep = ","
            ,fileEncoding="UTF-8"
            ,row.names = TRUE
            ,col.names = NA
)
## all
lefse_all <- trans_diff$new(dataset = dataset,
                            method = "KW", 
                            group = "type", 
                            alpha = 0.05, 
                            p_adjust_method = "qvalue",
                            taxa_level = "all",
                            lefse_subgroup = NULL)
write.table(lefse_all$res_diff,file = paste0("analysis/finalresult/lefse_","type","q.csv")
            ,sep = ","
            ,fileEncoding="UTF-8"
            ,row.names = TRUE
            ,col.names = NA
)
write.table(lefse_all$res_abund,file = paste0("analysis/finalresult/lefse_","type","abund.csv")
            ,sep = ","
            ,fileEncoding="UTF-8"
            ,row.names = TRUE
            ,col.names = NA
)


# 3.3 [Figure 2D] Venn Diagram
# Generate Venn diagram for overall vs. male-specific differences
venn.plot <- venn.diagram(
  x = list(
    Set1 = t1_male$res_abund$Taxa,
    Set2 = t1$res_abund$Taxa
  ),
  category.names = c("only male", "all"),
  filename = "analysis/finalresult_male/venn_diagram.png",
  output = TRUE,
  imagetype = "png",
  fill = c("red", "blue"),
  alpha = 0.5,
  cex = 1.5,
  cat.cex = 1.5,
  height = 3000,
  width = 3000
)
## Display Venn diagram
grid.newpage()
grid.draw(venn.plot)

# 3.4 [Figure 2E,G] LEfSe Cladogram
# Cladogram for Male
p1_cladofram_male <- lefse_male$plot_diff_cladogram(use_taxa_num = 500
                                                    , use_feature_num = 500
                                                    , clade_label_level = 5
                                                    , group_order = c("ASD","Con")
                                                    ,clade_label_size=0.3
                                                    #,annotation_shape = 5
                                                    #,annotation_shape_size= 1
                                                    
)

ggsave(paste0("analysis/finalresult_male/lefse_q","type","_cladogram_male.svg"),p1_cladofram_male,units = "mm",width = 320,height = 280)

# Cladogram for All
p1_cladofram_all <- t1$plot_diff_cladogram(use_taxa_num = 500
                                           , use_feature_num = 200
                                           , clade_label_level = 5
                                           , group_order = c("ASD","Con")
                                           ,clade_label_size=0.3
                                           #,annotation_shape = 5
                                           #,annotation_shape_size= 1
                                           
)
ggsave(paste0("analysis/finalresult/lefse_q","type","_cladogram_male.svg"),p1_cladofram_all,units = "mm",width = 320,height = 280)

# 3.5 [Figure 2F,H] LEfSe LDA Score Plot
# Define plotting function
plot_lefse_results <- function(lefse_data, output_file, group_order = c("ASD", "Con"), use_number = 1:30, 
                               add_sig = TRUE, add_sig_tip_length = 0.001, output_width = 160, 
                               output_height = 140, output_units = "mm", output_dpi = 300) {
  # Generate differential bar plot
  g1 <- lefse_data$plot_diff_bar(
    use_number = use_number, 
    group_order = group_order,
    axis_text_y = 10
  )
  
  # Generate abundance plot
  g2 <- lefse_data$plot_diff_abund(
    group_order = group_order, 
    select_taxa = lefse_data$plot_diff_bar_taxa,
    add_sig = add_sig,
    add_sig_tip_length = add_sig_tip_length
  )
  
  # Adjust plot style: g1 remove legend, adjust title size
  g1 <- g1 + theme(legend.position = "none", plot.title = element_text(size = 1))
  
  # Adjust plot style: g2 remove y-axis text and ticks, adjust legend and title size
  g2 <- g2 + theme(
    axis.text.y = element_blank(), 
    axis.ticks.y = element_blank(),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 10),
    plot.title = element_text(size = 1),
    legend.key.size = unit(4, "mm")
  )
  
  # Combine plots
  combined_plot <- gridExtra::grid.arrange(g1, g2, ncol = 2, nrow = 1, widths = c(2, 1.5))
  
  # Save plots
  ggsave(output_file, combined_plot, dpi = output_dpi, units = output_units, 
         width = output_width, height = output_height)
}

# male
# plot_lefse_results(lefse_male, "analysis/finalresult_male/lefse_qtype_lda.svg")
plot_lefse_results(lefse_male, "analysis/finalresult_male/lefse_qtype_lda.svg")
# all
plot_lefse_results(lefse_all, "analysis/finalresult/lefse_qtype_lda.svg")


# ==============================================================================
# Section 4: Figure 3 - Network Analysis and Functional Prediction
# ==============================================================================

# Define helper functions for aesthetics (aes_meco, new_aesthetic)
aes_meco <- function(x, y, ...){
  mapping <- list(...)
  if (!missing(x)) 
    mapping["x"] <- list(x)
  if (!missing(y)) 
    mapping["y"] <- list(y)
  caller_env <- parent.frame()
  mapping <- lapply(mapping, function(x) {
    if (is.character(x)) {
      x <- rlang::parse_expr(x)
    }
    new_aesthetic(x, env = caller_env)
  })
  structure(mapping, class = "uneval")
}
new_aesthetic <- function (x, env = globalenv()){
  if (rlang::is_quosure(x)) {
    if (!rlang::quo_is_symbolic(x)) {
      x <- rlang::quo_get_expr(x)
    }
    return(x)
  }
  if (rlang::is_symbolic(x)) {
    x <- rlang::new_quosure(x, env = env)
    return(x)
  }
  x
}

# Define main analysis function (Including Figure 3A Network, Figure 3B Heatmap, and Supplementary Fig 2)
plot_diff_abundance_network_function <- function(dataset, output_path, order_x = NULL,threshold=5,suffix="") {
  # Perform LEfSe analysis
  lefse <- trans_diff$new(dataset = dataset, method = "lefse", group = "type", alpha = 0.05, p_adjust_method = "qvalue", taxa_level = "all", lefse_subgroup = NULL)
  lefse$res_diff$levels <- str_count(lefse$res_diff$Taxa, "\\|")
  diff_species <- lefse$res_diff[lefse$res_diff$levels == 6, ]$Taxa
  
  # Create taxonomy and OTU tables for differential species
  taxonomy_table_diff <- dataset$tax_table
  taxonomy_table_diff$combine <- apply(taxonomy_table_diff[, 1:7], 1, function(row) paste(row, collapse = "|"))
  taxonomy_table_diff <- taxonomy_table_diff[taxonomy_table_diff$combine %in% diff_species, ][1:7]
  otu_table_diff <- dataset$otu_table[intersect(rownames(dataset$otu_table), rownames(taxonomy_table_diff)), ]
  
  # Create dataset for differential species
  dataset_diff <- microtable$new(sample_table = dataset$sample_table, otu_table = otu_table_diff, tax_table = taxonomy_table_diff)
  dataset_diff$cal_abund()
  
  # Construct network and calculate modules
  t1_net_diff <- trans_network$new(dataset = dataset_diff, cor_method = "spearman", use_WGCNA_pearson_spearman = TRUE, filter_thres = 0.001)
  t1_net_diff$cal_network(COR_p_thres = 0.05, COR_optimization = TRUE)
  t1_net_diff$cal_module(method = "cluster_louvain")
  
  # Get node and edge properties
  t1_net_diff$get_node_table(node_roles = TRUE)
  t1_net_diff$get_edge_table()
  t1_net_diff$get_adjacency_matrix()
  t1_net_diff$cal_eigen()
  
  # Prepare network layout and node properties
  network <- t1_net_diff$res_network
  network_layout <- create_layout(network, layout = "fr")
  node_table <- t1_net_diff$res_node_table
  node_table %<>% {.[, c("name", colnames(.)[!colnames(.) %in% colnames(network_layout)])]}
  use_network_layout <- dplyr::left_join(network_layout, node_table, by = c("name" = "name"))
  
  # Create the network plot
  temp1 <- lefse$res_diff[lefse$res_diff$levels == 6, ][c("Taxa", "Group")]
  temp2 <- taxonomy_table_diff
  temp2$combine <- apply(taxonomy_table_diff[, 1:7], 1, function(row) paste(row, collapse = "|"))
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
  ggsave(paste0(output_path,"/lefse_","type","network_labelbytype",suffix,".svg"),g,dpi = 300,units = "mm",width = 300,height = 300)
  
  # Functional enrichment analysis
  meco_module <- t1_net_diff$trans_comm(use_col = "module")
  meco_module_func <- trans_func$new(meco_module)
  meco_module_func$cal_spe_func(prok_database = "NJC19")
  meco_module_func$cal_spe_func_perc(abundance_weighted = TRUE)
  meco_module_func$plot_spe_func_perc()
  
  # Save functional module enrichment table
  func_module_enrichtable <- merge(meco_module_func$res_spe_func, meco_module_func$tax_table, by = "row.names")
  func_module_enrichtable %<>% select_if(~ any(. != 0))
  row.names(func_module_enrichtable) <- func_module_enrichtable$Row.names
  write.table(func_module_enrichtable, file = paste0(output_path, "/func_module_enrichtable",suffix,".csv"), sep = ",", fileEncoding = "UTF-8", row.names = TRUE, col.names = NA)
  
  # Prepare data for heatmap plot
  plot_data <- meco_module_func$res_spe_func_perc_trans
  plot_data %<>% .[.$sampname %in% unique(plot_data$sampname), , drop = FALSE]
  plot_data$sampname %<>% factor(., levels = unique(plot_data$sampname))
  plot_data_matrix <- reshape2::dcast(plot_data, variable ~ sampname, value.var = "value")
  row.names(plot_data_matrix) <- plot_data_matrix$variable
  plot_data_matrix <- plot_data_matrix[, -1]
  
  # Filter rows with non-zero values
  plot_data_matrix <- plot_data_matrix[rowSums(plot_data_matrix > threshold) > 0, ]
  
  # Adjust column order if specified
  if (!is.null(order_x)) {
    plot_data_matrix <- plot_data_matrix[, order_x]
  }
  
  # Wrap row names for better visualization
  wrap_text <- function(text, width = 30) {
    sapply(text, function(x) paste(strwrap(x, width = width), collapse = "\n"))
  }
  rownames(plot_data_matrix) <- wrap_text(rownames(plot_data_matrix), width = 60)
  
  # Create heatmap
  p1 <- pheatmap(plot_data_matrix,
                 scale = "none", # No scaling
                 cluster_rows = TRUE, # Cluster rows
                 cluster_cols = FALSE, # Do not cluster columns
                 cellwidth = 30, # Adjust cell width
                 cellheight = 15, # Adjust cell height
                 color = colorRampPalette(c("white", "blue", "red"))(100), # Set color gradient
                 angle_col = "45", # Set column label angle
                 fontsize_row = 6, # Set row label font size
                 fontsize_col = 12, # Set column label font size
                 main = "Functional Enrichment of Differential Microbial Taxa Across Different Group Categories")
  
  # Save heatmap plot
  ggsave(paste0(output_path, "/func_type_heatmap_new",suffix,".svg"), p1, dpi = 300, units = "mm", width = 200,height = 500)
  
  module_names <- sort(unique(t1_net_diff$res_node_table$module))
  module_plots <- lapply(module_names, function(module) {
    lefse$plot_diff_abund(select_taxa = unique(t1_net_diff$res_node_table[t1_net_diff$res_node_table$module == module, ]$Species),
                          add_sig = TRUE,sig_label_size=6) +
      theme(legend.position = "none") +
      ylab(paste0(module, " relative abundance"))+ theme(axis.title.y = element_text(size = 12)) +
      theme(axis.title.y.left = element_blank())
  })
  
  # Get legend
  legend_func <- get_legend(lefse$plot_diff_abund(select_taxa = t1_net_diff$res_node_table[t1_net_diff$res_node_table$module == module_names[1], ]$Species,
                                                  add_sig = TRUE))
  
  # Combine module plots into a grid
  combined_plot <- plot_grid(plotlist = module_plots, ncol = 3, labels = letters[1:length(module_plots)], label_size = 12)
  final_plot <- plot_grid(combined_plot, legend_func, ncol = 1, rel_heights = c(1, 0.1))
  
  # Save combined plot
  ggsave(paste0(output_path, "/network_module_species_abund",suffix,".svg"), final_plot, dpi = 300, units = "mm", width = 400, height = 600)
}

# Run network analysis (male cohort)
plot_diff_abundance_network_function(dataset_male, output_path = "analysis/finalresult_male",threshold=15,suffix="_threshold15")


# ==============================================================================
# Section 5: Figure 4 - Random Forest Model and Classification Performance
# ==============================================================================

# Perform classification analysis (Random Forest)
classification_analysis_function <- function(dataset, output_path) {
  library(dplyr)
  library(cowplot)
  
  # Classification analysis
  t2_classify <- trans_classifier$new(dataset = dataset, y.response = "type", x.predictors = "All")
  t2_classify$cal_feature_sel(boruta.maxRuns = 300, boruta.pValue = 0.01)
  t2_classify$cal_split(prop.train = 3/4)
  t2_classify$set_trainControl()
  t2_classify$cal_train(max.ntree = 2000)
  t2_classify$cal_predict()
  
  # Plot confusion matrix
  p1_classify <- t2_classify$plot_confusionMatrix()
  
  # Calculate and plot ROC curve
  t2_classify$cal_ROC()
  p2_classify <- t2_classify$plot_ROC(size = 0.5, alpha = 0.7)
  
  # Calculate and plot feature importance
  t2_classify$cal_feature_imp()
  p3_classify <- t2_classify$plot_feature_imp(use_number = 1:20) + ylab("IncNodePurity")
  
  # Combine confusion matrix and ROC plots
  p1_p2_classify <- plot_grid(p1_classify, p2_classify, ncol = 2, rel_widths = c(1, 1))
  
  # Save classification plots
  ggsave(paste0(output_path, "/ROC_confusionMatrix.svg"), p1_p2_classify, units = "mm", width = 280, height = 120)
  ggsave(paste0(output_path, "/ROC_incnodepurity.svg"), p3_classify, units = "mm", width = 280, height = 150)
}

## Example usage
classification_analysis_function(dataset_male, output_path = "analysis/finalresult_male")


# ==============================================================================
# Section 6: Figure 5 - Environmental Factor Association (db-RDA & Correlation Heatmap)
# ==============================================================================

# Define environmental factor analysis function
perform_env_diff_analysis <- function(dataset, group_var = "type", method = "wilcox", distance_method = "bray"
                                      ,alpha = 0.01, p_adjust_method = "qvalue", filter_thres = 0.0005
                                      ,output_path_rda = "analysis/finalresult/env_diff_rda.svg"
                                      ,output_path_cor = "analysis/finalresult/env_diff_cor.svg"
){
  # Step 1: Create trans_env object and perform differential analysis
  t1 <- trans_env$new(dataset = dataset, add_data = dataset$sample_table[, c(-1, -3)], complete_na = TRUE)
  t1$cal_diff(group = group_var, method = method)
  
  # Step 2: Perform dbRDA analysis using Bray-Curtis distance
  t1$cal_ordination(method = "dbRDA", use_measure = distance_method)
  t1$trans_ordination(adjust_arrow_length = TRUE, max_perc_env = 1.5)
  p1 <- t1$plot_ordination(plot_color = group_var)
  
  # Save RDA plot
  ggsave(output_path_rda, p1, dpi = 300, units = "mm", width = 180, height = 120)
  
  # Step 3: Create trans_diff object for differential analysis
  t2 <- trans_diff$new(dataset = dataset, method = "lefse", group = group_var, taxa_level = "Species",
                       alpha = alpha, p_adjust_method = p_adjust_method, filter_thres = filter_thres)
  
  # Step 4: Calculate correlation with other taxa and plot heatmap
  t1$cal_cor(use_data = "other", p_adjust_method = "fdr", other_taxa = t2$res_diff$Taxa)
  p2 <- t1$plot_cor(pheatmap = TRUE, color_palette = rev(RColorBrewer::brewer.pal(n = 9, name = "RdYlBu")))
  
  # Save correlation heatmap plot
  ggsave(output_path_cor, p2, dpi = 300, units = "mm", width = 240, height = 160)
  
  # Return the plots for further customization if needed
  return(list(rda_plot = p1, cor_plot = p2))
}

# Example usage
perform_env_diff_analysis(dataset_male, group_var = "type", method = "wilcox"
                          , distance_method = "bray", alpha = 0.01, p_adjust_method = "qvalue"
                          , filter_thres = 0.0005, output_path_rda = "analysis/finalresult_male/env_diff_rda.svg"
                          , output_path_cor = "analysis/finalresult_male/env_diff_cor.svg")


# ==============================================================================
# Section 7: Supplementary & Other Analyses
# ==============================================================================

# 7.1 Plot all differential taxa from Order to Genus (Supplementary Figure 1)
# Input is an object that has undergone differential analysis
plot_diff_abundance_function <- function(t1, output_path, group_order = c("ASD", "Con")
                                         , barwidth = 0.9, text_y_size = 14
                                         , add_sig_tip_length = 0.03, width = 320, height = 400) {
  # Count taxonomic levels and select specific taxa
  t1$res_diff$levels <- str_count(t1$res_diff$Taxa, "\\|")
  select_taxa_all <- t1$res_diff$Taxa %>% gsub(".*\\|", "", .)
  p_taxa <- grep("^p__", select_taxa_all, value = TRUE)
  c_taxa <- grep("^c__", select_taxa_all, value = TRUE)
  o_taxa <- grep("^o__", select_taxa_all, value = TRUE)
  f_taxa <- grep("^f__", select_taxa_all, value = TRUE)
  g_taxa <- grep("^g__", select_taxa_all, value = TRUE)
  s_taxa <- grep("^s__", select_taxa_all, value = TRUE)
  showtaxa <- c(p_taxa,c_taxa, o_taxa, f_taxa, g_taxa)
  showtaxa <- split(showtaxa, rep(1:2, length.out = length(showtaxa)))
  showtaxa_s <- split(s_taxa, rep(1:2, length.out = length(s_taxa)))
  times <- sum(sapply(showtaxa_s, length))/sum(sapply(showtaxa, length))
  height_s <- round(height*times)
  
  # Clone t1 and modify abundance values
  t1_select <- clone(t1)
  t1_select$res_abund[t1_select$res_abund$Mean > 0.0000001, ]$Mean %<>% log10() %<>% { . - min(.) }
  
  # Create plots
  legend_func <- get_legend(t1_select$plot_diff_abund(use_number = 1:100, select_taxa = showtaxa[[1]], group_order = group_order, add_sig = TRUE, add_sig_label = "Significance", barwidth = barwidth))
  
  p1 <- t1_select$plot_diff_abund(use_number = 1:100, select_taxa = showtaxa[[1]], group_order = group_order, add_sig = TRUE, add_sig_label = "Significance", barwidth = barwidth, text_y_size = text_y_size, add_sig_tip_length = add_sig_tip_length) +
    labs(y = NULL) +
    theme(legend.position = "none")
  
  p2 <- t1_select$plot_diff_abund(use_number = 1:100, select_taxa = showtaxa[[2]], group_order = group_order, add_sig = TRUE, add_sig_label = "Significance", barwidth = barwidth, text_y_size = text_y_size, add_sig_tip_length = add_sig_tip_length) +
    labs(y = NULL) +
    theme(legend.position = "none")
  p1_s <- t1_select$plot_diff_abund(use_number = 1:100, select_taxa = showtaxa_s[[1]], group_order = group_order, add_sig = TRUE, add_sig_label = "Significance", barwidth = barwidth, text_y_size = text_y_size, add_sig_tip_length = add_sig_tip_length) +
    labs(y = NULL) +
    theme(legend.position = "none")
  p2_s <- t1_select$plot_diff_abund(use_number = 1:100, select_taxa = showtaxa_s[[2]], group_order = group_order, add_sig = TRUE, add_sig_label = "Significance", barwidth = barwidth, text_y_size = text_y_size, add_sig_tip_length = add_sig_tip_length) +
    labs(y = NULL) +
    theme(legend.position = "none")
  p_total_part1 <- p1 + p2 + plot_layout(widths = c(1, 1),guides = 'collect') & ylab("Log10-transformed relative abundance (%)")
  p_total_part1_s <- p1_s + p2_s + plot_layout(widths = c(1, 1),guides = 'collect') & ylab("Log10-transformed relative abundance (%)")
  p_total <- cowplot::plot_grid(p_total_part1, legend_func, nrow = 1, align = "h", rel_widths = c(2, 0.4))
  p_total_s <- cowplot::plot_grid(p_total_part1_s, legend_func, nrow = 1, align = "h", rel_widths = c(2, 0.4))
  # Save the final plot
  ggsave(paste0(output_path, "/lefse_type_showtaxa_abund.svg"), p_total, dpi = 300, units = "mm", width = width, height = height)
  ggsave(paste0(output_path, "/lefse_type_showtaxa_abund_species.svg"), p_total_s, dpi = 300, units = "mm", width = width, height = height_s)
}
## Example usage
plot_diff_abundance_function(t1_male, output_path = "analysis/finalresult_male/")


# 7.2 Perform overall functional differential analysis
perform_functional_diff_analysis <- function(dataset, prok_database = "NJC19", group_var = "type"
                                             ,method = "wilcox", alpha = 0.05
                                             , output_path = "analysis/finalresult/functional_diff.svg"
                                             , group_order = NULL
) {
  
  # Step 1: Calculate species functions using the specified prokaryotic database
  t1 <- trans_func$new(dataset)
  t1$cal_spe_func(prok_database = prok_database)
  t1$cal_spe_func_perc(abundance_weighted = TRUE)
  
  # Step 2: Prepare functional data for differential analysis
  tmp <- list()
  tmp$func <- as.data.frame(t(t1$res_spe_func_perc), check.names = FALSE)
  dataset$taxa_abund <- tmp
  
  # Step 3: Perform differential abundance test using trans_diff class
  t2 <- trans_diff$new(dataset = dataset, method = method, group = group_var,
                       taxa_level = "all", p_adjust_method = "fdr", alpha = alpha,
                       filter_thres = 1
  )
  
  # Step 4: Filter significant results and plot differential abundance
  t2$res_diff %<>% subset(Significance %in% c("*", "**", "***"))
  p1 <- t2$plot_diff_bar(use_number = 1:30, group_order = group_order) + 
    theme(legend.position = "none") +
    scale_x_discrete(labels = scales::wrap_format(60))
  p2 <- t2$plot_diff_abund(add_sig = TRUE,use_number=1:30,group_order=group_order) + 
    ggplot2::ylab("Relative abundance (%)") +
    scale_x_discrete(labels = scales::wrap_format(60)) + 
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.border = element_blank())
  p <- p1 %>% aplot::insert_right(p2)
  # Save the plot
  ggsave(output_path, p, dpi = 300, units = "mm", width = 300, height = 200)
  
  # Return the plot object for further customization if needed
  return(p)
  
  #return(t2)
}
# 7.2 Plot all differential taxa according to each modules of function analysis (Supplementary Figure 1)
# Function to create dataset for differential species using LEfSe analysis
create_dataset_diff <- function(dataset, group_col, alpha = 0.05, taxa_level = "all", p_adjust_method = "qvalue") {
  # Perform LEfSe analysis
  lefse <- trans_diff$new(
    dataset = dataset, 
    method = "lefse", 
    group = group_col, 
    alpha = alpha, 
    p_adjust_method = p_adjust_method, 
    taxa_level = taxa_level, 
    lefse_subgroup = NULL
  )
  
  # Count levels of taxa and filter differential species at a specific level
  lefse$res_diff$levels <- str_count(lefse$res_diff$Taxa, "\\|")
  diff_species <- lefse$res_diff[lefse$res_diff$levels == 6, ]$Taxa
  
  # Create taxonomy and OTU tables for differential species
  taxonomy_table_diff <- dataset$tax_table
  taxonomy_table_diff$combine <- apply(taxonomy_table_diff[, 1:7], 1, function(row) paste(row, collapse = "|"))
  taxonomy_table_diff <- taxonomy_table_diff[taxonomy_table_diff$combine %in% diff_species, ][1:7]
  otu_table_diff <- dataset$otu_table[intersect(rownames(dataset$otu_table), rownames(taxonomy_table_diff)), ]
  
  # Create dataset for differential species
  dataset_diff <- microtable$new(
    sample_table = dataset$sample_table, 
    otu_table = otu_table_diff, 
    tax_table = taxonomy_table_diff
  )
  dataset_diff$cal_abund()
  
  return(dataset_diff)
}

# Example usage:
dataset_male_diff <- create_dataset_diff(dataset_male, group_col = "type")

# Example usage
perform_functional_diff_analysis(dataset_male, prok_database = "NJC19", group_var = "type", method = "wilcox", alpha = 0.05, output_path = "analysis/finalresult_male/functional_diff.svg")
func_diff_male = perform_functional_diff_analysis(dataset_male_diff, prok_database = "NJC19", group_var = "type", method = "wilcox", alpha = 0.05,group_order=c("Con","ASD"), output_path = "analysis/finalresult_male/functional_diff_diff.svg")