library(tidyverse)
library(ape)
library(ggtree)
library(patchwork)
library(ggplot2)

# ------------------------------------------------------------------
# v2: E1 z-score analysis restricted to the SAME ortholog set as the
# compartment-call analysis, i.e. 1:1 singleton orthogroups present
# (with a compartment call and an E1 z-score) in EVERY species of the
# tissue. n is therefore constant across species pairs within a tissue.
# All output files get the suffix "_v2".
# ------------------------------------------------------------------

v <- "_v2"

species_list <- c("Salp", "Omyk", "Ssal", "Tthy", "Eluc", "Upyg")
outgroup     <- c("Eluc", "Upyg")
spc_levels   <- c("Salp", "Omyk", "Ssal", "Tthy")

species_names <- tribble(
  ~spc, ~common_name, ~short, ~scientific,
  "Ssal", "Atlantic Salmon",   "Salmon",    "Salmo salar",
  "Salp", "Arctic Charr",      "Charr",     "Salvelinus alpinus",
  "Omyk", "Rainbow Trout",     "Trout",     "Oncorhynchus mykiss",
  "Tthy", "European Grayling", "Grayling",  "Thymallus thymallus",
  "Eluc", "Northern Pike",     "Pike",      "Esox lucius",
  "Upyg", "Eastern Mudminnow", "Mudminnow", "Umbra pygmaea"
)

output_dir <- "singleton_analysis_final"
dir.create(output_dir, showWarnings = FALSE)

comp_dir      <- "genes_assigned_compartment_zscore"
tissue_levels <- c("brain", "liver", "gill")
panel_order   <- c("brain", "liver", "gill")

short_lab  <- setNames(species_names$short, species_names$spc)
tip_labels <- short_lab

tree_title <- "E1 z-score-based NJ tree"

keep_cols <- c("Orthogroup", "HOG", "gene_id", "Type", "E1", "compartment", "E1_z")

# n from the compartment-call analysis, used as a check
expected_n <- c(brain = 3274, liver = 3336, gill = 3926)


# Reading input files, 1:1 singletons, complete in all species --------

make_E1_z_wide <- function(tissue) {
  
  files <- list.files(comp_dir,
                      pattern = paste0("_genes_wTSS_compartment_", tissue, "\\.tsv$"),
                      full.names = TRUE)
  
  names(files) <- sub("_genes_wTSS_compartment_.*$", "", basename(files))
  
  message(tissue, ": ", length(files), " species files (",
          paste(names(files), collapse = ", "), ")")
  
  ortho_data <- map_dfr(files,
                        ~ read_tsv(.x,
                                   col_select = all_of(keep_cols),
                                   col_types = cols(.default = col_character())),
                        .id = "spc") |>
    select(Orthogroup, HOG, spc, gene_id, Type, compartment, E1_z) |>
    mutate(E1_z = as.numeric(E1_z))
  
  singletons <- ortho_data |>
    filter(Type == "Singleton") |>
    add_count(Orthogroup, spc, name = "n_copies")
  
  counts <- singletons |>
    group_by(spc) |>
    summarise(n_singleton      = n(),
              n_1to1_singleton = sum(n_copies == 1),
              pct_1to1         = round(100 * n_1to1_singleton / n_singleton, 1),
              .groups = "drop") |>
    mutate(tissue = tissue, .before = 1)
  
  ortho_data_1to1 <- singletons |>
    filter(n_copies == 1) |>
    select(-n_copies)
  
  # --- v2: keep orthogroups complete in ALL species of this tissue ---
  n_spc <- length(files)
  
  shared_og <- ortho_data_1to1 |>
    filter(!is.na(E1_z), !is.na(compartment)) |>
    distinct(Orthogroup, spc) |>
    count(Orthogroup, name = "n_spc_present") |>
    filter(n_spc_present == n_spc) |>
    pull(Orthogroup)
  
  n_shared <- length(shared_og)
  message(sprintf("%s: %d orthogroups complete in all %d species (compartment-call analysis: %d)",
                  tissue, n_shared, n_spc, expected_n[[tissue]]))
  if (n_shared != expected_n[[tissue]]) {
    warning(sprintf("%s: n = %d does not match the compartment-call analysis (%d). Check filters.",
                    tissue, n_shared, expected_n[[tissue]]))
  }
  
  E1_z_wide <- ortho_data_1to1 |>
    filter(Orthogroup %in% shared_og) |>
    select(Orthogroup, spc, E1_z) |>
    distinct() |>
    pivot_wider(names_from = spc, values_from = E1_z)
  
  cat("\n--", tissue, "missingness (should be 0) --\n")
  E1_z_wide |>
    summarise(across(-Orthogroup, ~ sum(is.na(.)))) |>
    pivot_longer(everything(), names_to = "species", values_to = "n_missing") |>
    print(n = Inf)
  
  write_tsv(E1_z_wide,
            file.path(output_dir, paste0("E1_z_singletons_1to1_", tissue, v, ".tsv")))
  
  list(E1_z_wide = E1_z_wide, counts = counts,
       n_shared = tibble(tissue = tissue, n_species = n_spc, n_orthogroups = n_shared))
}

res <- set_names(tissue_levels) |> map(make_E1_z_wide)

E1_z_wide_list <- map(res, "E1_z_wide")

shared_counts <- map_dfr(res, "n_shared")
print(shared_counts)
write_tsv(shared_counts, file.path(output_dir, paste0("E1_z_shared_orthogroup_counts", v, ".tsv")))

singleton_counts <- map_dfr(res, "counts") |>
  mutate(tissue = factor(tissue, levels = tissue_levels)) |>
  arrange(tissue, spc)

print(singleton_counts, n = Inf)
write_tsv(singleton_counts, file.path(output_dir, paste0("E1_z_singleton_1to1_counts", v, ".tsv")))


# Pairwise correlation and Spearman heatmap, per tissue ---------------

species_order_all <- c("Upyg", "Eluc", "Tthy", "Ssal", "Omyk", "Salp")

plot_E1_z_cor <- function(tissue) {
  
  E1_z_wide <- read_tsv(file.path(output_dir, paste0("E1_z_singletons_1to1_", tissue, v, ".tsv")),
                        show_col_types = FALSE)
  
  species_order <- intersect(species_order_all, setdiff(names(E1_z_wide), "Orthogroup"))
  species_pairs <- combn(species_order, 2, simplify = FALSE)
  
  pairwise_cor <- map_dfr(species_pairs, function(pair) {
    sp1 <- pair[1]
    sp2 <- pair[2]
    
    pair_data <- E1_z_wide |>
      select(Orthogroup, all_of(sp1), all_of(sp2)) |>
      drop_na()
    
    n_pairs <- nrow(pair_data)
    if (n_pairs < 3) {
      return(tibble(species1 = sp1, species2 = sp2, n_orthologs = n_pairs,
                    pearson_r = NA_real_, spearman_rho = NA_real_,
                    p_value = NA_real_, p_value_spearman = NA_real_))
    }
    
    pearson_test  <- cor.test(pair_data[[sp1]], pair_data[[sp2]], method = "pearson")
    spearman_test <- cor.test(pair_data[[sp1]], pair_data[[sp2]],
                              method = "spearman", exact = FALSE)
    
    tibble(
      species1 = sp1, species2 = sp2, n_orthologs = n_pairs,
      pearson_r = unname(pearson_test$estimate),
      spearman_rho = unname(spearman_test$estimate),
      p_value = pearson_test$p.value,
      p_value_spearman = spearman_test$p.value
    )
  }) |>
    mutate(p_adj = p.adjust(p_value, method = "BH"),
           p_adj_spearman = p.adjust(p_value_spearman, method = "BH"),
           tissue = tissue, .before = 1)
  
  write_tsv(pairwise_cor,
            file.path(output_dir, paste0("E1_z_pairwise_cor_singleton_1to1_", tissue, v, ".tsv")))
  
  heatmap_data <- bind_rows(
    pairwise_cor |> select(species1, species2, pearson_r, spearman_rho, n_orthologs),
    pairwise_cor |> select(species1 = species2, species2 = species1,
                           pearson_r, spearman_rho, n_orthologs)
  ) |>
    mutate(species1 = factor(species1, levels = species_order),
           species2 = factor(species2, levels = species_order))
  
  heatmap_data <- heatmap_data |>
    filter(as.integer(species1) > as.integer(species2))
  
  p <- ggplot(heatmap_data, aes(x = species2, y = species1, fill = spearman_rho)) +
    geom_tile(color = "white", linewidth = 0.8) +
    geom_text(aes(label = sprintf("%.2f", spearman_rho)),
              color = "black", size = 5.5, fontface = "bold") +
    scale_fill_gradient2(low = "#4D8DC9", mid = "#DDDDDD", high = "#DD3300",
                         midpoint = 0.5, limits = c(0, 1),
                         oob = scales::squish, name = expression("Spearman's" ~ rho)) +
    scale_x_discrete(labels = short_lab) +
    scale_y_discrete(labels = short_lab) +
    labs(title = paste("Singleton ortholog E1 z-score conservation -", tissue),
         subtitle = "Pairwise Spearman correlation") +
    theme_minimal(base_size = 16) +
    theme(panel.grid = element_blank(),
          axis.title = element_blank(),
          axis.text = element_text(size = 14, color = "black"))
  
  print(p)
  
  ggsave(file.path(output_dir, paste0("E1_z_singleton_conservation_", tissue, v, ".png")),
         p, width = 8, height = 6, dpi = 200)
  
  list(cor = pairwise_cor, plot = p)
}

cor_res <- set_names(tissue_levels) |> map(plot_E1_z_cor)

all_pairwise_cor <- map_dfr(cor_res, "cor")
write_tsv(all_pairwise_cor,
          file.path(output_dir, paste0("E1_z_pairwise_cor_singleton_1to1_all_tissues", v, ".tsv")))


# Distance matrix (1 - Spearman rho), NJ + UPGMA and bootstrap --------

make_trees <- function(tissue, B = 1000) {
  
  pw <- read_tsv(file.path(output_dir, paste0("E1_z_pairwise_cor_singleton_1to1_", tissue, v, ".tsv")),
                 show_col_types = FALSE)
  
  sp_present <- intersect(species_order_all, unique(c(pw$species1, pw$species2)))
  outgrp     <- intersect(outgroup, sp_present)
  
  dist_matrix <- matrix(0, nrow = length(sp_present), ncol = length(sp_present),
                        dimnames = list(sp_present, sp_present))
  for (i in seq_len(nrow(pw))) {
    d <- 1 - pw$spearman_rho[i]
    dist_matrix[pw$species1[i], pw$species2[i]] <- d
    dist_matrix[pw$species2[i], pw$species1[i]] <- d
  }
  write_tsv(as_tibble(dist_matrix, rownames = "species"),
            file.path(output_dir, paste0("E1_z_dist_matrix_", tissue, v, ".tsv")))
  
  E1_z_dist  <- as.dist(dist_matrix)
  upgma_tree <- hclust(E1_z_dist, method = "average")
  nj_tree    <- nj(E1_z_dist)
  
  nj_unrooted <- nj_tree
  nj_unrooted$tip.label <- unname(tip_labels[nj_unrooted$tip.label])
  
  graphics.off()
  pdf(file.path(output_dir, paste0("E1_z_nj_unrooted_", tissue, v, ".pdf")), width = 7, height = 6)
  plot(nj_unrooted, type = "unrooted",
       main = paste("Unrooted NJ (check Eluc/Upyg placement) -", tissue))
  dev.off()
  
  nj_rooted <- tryCatch(
    root(nj_tree, outgroup = outgrp, resolve.root = TRUE),
    error = function(e) {
      cat("NOTE (", tissue, "): outgroup not monophyletic, rooting on Upyg alone.\n")
      root(nj_tree, outgroup = "Upyg", resolve.root = TRUE)
    }
  )
  
  # --- bootstrap on orthologs (same shared set) ---
  E1_z_wide <- read_tsv(file.path(output_dir, paste0("E1_z_singletons_1to1_", tissue, v, ".tsv")),
                        show_col_types = FALSE)
  E1_z_matrix <- t(as.matrix(E1_z_wide[, sp_present]))
  colnames(E1_z_matrix) <- E1_z_wide$Orthogroup
  
  cat(sprintf("%s: orthologs available for bootstrap: %d\n", tissue, ncol(E1_z_matrix)))
  
  build_corr_tree <- function(x) {
    cor_matrix <- cor(t(x), use = "pairwise.complete.obs", method = "spearman")
    ape::nj(as.dist(1 - cor_matrix))
  }
  
  set.seed(1)
  boot_result <- boot.phylo(nj_tree, E1_z_matrix, build_corr_tree,
                            B = B, rooted = FALSE, trees = TRUE)
  
  boot_trees_rooted <- lapply(
    boot_result$trees,
    function(t) tryCatch(root(t, outgroup = outgrp, resolve.root = TRUE),
                         error = function(e) NULL)
  )
  n_failed <- sum(vapply(boot_trees_rooted, is.null, logical(1)))
  if (n_failed > 0) {
    cat(sprintf("%s: %d of %d bootstrap replicates excluded (outgroup not monophyletic)\n",
                tissue, n_failed, length(boot_trees_rooted)))
  } else {
    cat(sprintf("%s: all %d bootstrap replicates had a monophyletic outgroup\n",
                tissue, length(boot_trees_rooted)))
  }
  boot_trees_rooted <- boot_trees_rooted[!vapply(boot_trees_rooted, is.null, logical(1))]
  class(boot_trees_rooted) <- "multiPhylo"
  
  bootstrap_support <- prop.clades(nj_rooted, boot_trees_rooted, rooted = TRUE)
  bootstrap_support[is.na(bootstrap_support)] <- 0
  
  nj_rooted$tip.label <- unname(tip_labels[nj_rooted$tip.label])
  upgma_tree$labels   <- unname(tip_labels[upgma_tree$labels])
  
  graphics.off()
  pdf(file.path(output_dir, paste0("E1_z_upgma_", tissue, v, ".pdf")), width = 12, height = 7)
  par(mfrow = c(1, 2), mar = c(4, 2, 3, 6))
  
  plot(nj_rooted, main = paste("Rooted NJ, with bootstrap support -", tissue),
       cex = 0.9, label.offset = 0.01, no.margin = FALSE,
       y.lim = c(-1, Ntip(nj_rooted)), font = 4)
  nodelabels(bootstrap_support, frame = "none", adj = c(0.5, -0.8),
             cex = 0.8, font = 2)
  add.scale.bar(x = 0, y = -0.5, cex = 0.8)
  
  plot(upgma_tree, main = paste("UPGMA -", tissue),
       xlab = "", sub = "", ylab = "1 - Spearman rho", cex = 0.9)
  
  par(mfrow = c(1, 1))
  dev.off()
  
  nj_gg <- nj_rooted
  nj_gg$node.label <- as.character(bootstrap_support)
  nj_gg$node.label[1] <- ""
  
  tree_plot <- ggtree(nj_gg, linewidth = 0.6) +
    geom_tiplab(fontface = "bold", size = 5, offset = 0.003) +
    geom_nodelab(size = 4.2, fontface = "bold", hjust = 1.15, vjust = -0.4) +
    geom_treescale(fontsize = 4.2, linesize = 0.5) +
    hexpand(0.7, direction = 1) +
    hexpand(0.15, direction = -1) +
    coord_cartesian(clip = "off") +
    labs(title = tree_title) +
    theme(plot.title = element_text(face = "bold", size = 15))
  
  list(dist = dist_matrix, nj = nj_rooted, upgma = upgma_tree,
       support = bootstrap_support, tree_plot = tree_plot)
}

tree_res <- set_names(tissue_levels) |> map(make_trees)


# Combined figure ------------------------------------------------------

panel_tags <- set_names(LETTERS[seq_along(panel_order)], panel_order)

heatmaps <- map(panel_order, function(t) {
  n_t <- unique(cor_res[[t]]$cor$n_orthologs)
  cor_res[[t]]$plot +
    labs(title = paste0(str_to_title(t), " (n = ", scales::comma(n_t), ")"), 
         subtitle = "Pairwise Spearman correlation",
         tag = panel_tags[[t]]) +
    theme(plot.title = element_text(face = "bold", size = 20),
          plot.subtitle = element_text(size = 15),
          plot.tag = element_text(face = "bold", size = 26))
})

trees <- map(panel_order, ~ tree_res[[.x]]$tree_plot)

combined <- patchwork::wrap_plots(heatmaps, nrow = 1) /
  patchwork::wrap_plots(trees, nrow = 1) +
  plot_layout(heights = c(1, 0.75), guides = "collect") +
  plot_annotation(title = "Singleton ortholog E1 z-score conservation (shared ortholog set)",
                  theme = theme(plot.title = element_text(face = "bold", size = 16)))

print(combined)

ggsave(file.path(output_dir, paste0("E1_z_singleton_conservation_combined", v, ".pdf")),
       combined, width = 21, height = 10, dpi = 300, bg = "white")
