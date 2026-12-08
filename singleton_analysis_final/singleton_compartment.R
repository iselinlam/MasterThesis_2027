library(tidyverse)
library(ape)
library(ggtree)
library(patchwork)

output_dir <- "singleton_analysis_final"

species_list <- c("Salp", "Omyk", "Ssal", "Tthy", "Eluc", "Upyg")
outgroup_all     <- c("Eluc", "Upyg")
spc_levels    <- c("Salp", "Omyk", "Ssal", "Tthy", "Eluc", "Upyg")
tissue_levels <- c("liver", "brain", "gill")
panel_order <- c("brain", "liver", "gill")

species_names <- tribble(
  ~spc, ~common_name, ~short, ~scientific, 
  "Ssal", "Atlantic Salmon", "Salmon","Salmo salar",
  "Salp", "Artic Charr", "Charr","Salvelinus alpinus",
  "Omyk", "Rainbow Trout", "Trout","Oncorhynchus mykiss",
  "Tthy", "European Grayling","Grayling", "Thymallus thymallus", 
  "Eluc", "Northern Pike","Pike", "Esox lucius",
  "Upyg", "Eastern Mudminnow", "Mudminnow","Umbra pygmaea"
)

short_lab <- setNames(species_names$short, species_names$spc)
name_map <- setNames(species_names$common_name, species_names$spc)

species_order_all <- c("Upyg", "Eluc", "Tthy", "Ssal", "Omyk", "Salp")

# read files - keep 1:1 singletons w/ A/B
combos <- expand_grid(spc = spc_levels, tissue = tissue_levels)

files_list <- list()

for (i in seq_len(nrow(combos))) {
  spc_i    <- combos$spc[i]
  tissue_i <- combos$tissue[i]
  file <- file.path("all_duplicates_with_compartments", # all duplicates meaning genes from allDup file
                    paste0(spc_i, "_genes_wTSS_compartment_", tissue_i, ".tsv"))

  if (!file.exists(file)) {
    message(spc_i, " - ", tissue_i, ": file not found, skipping")
    next
  }

  singleton_genes <- read_tsv(file, show_col_types = FALSE) |>
    mutate(spc = spc_i, tissue = tissue_i) |>
    filter(Type == "Singleton") |>
    add_count(Orthogroup, name = "n_copies") |>   # copies within this species
    filter(n_copies == 1) |>
    filter(compartment %in% c("A", "B")) |>       # compartment filter after copy count
    select(-n_copies, -seqname, -BeforeSS4R, -AfterSS4R, -Outgroup, -Tip,
           -tss_start, -tss_end)

  files_list[[paste(spc_i, tissue_i, sep = "_")]] <- singleton_genes
}

singleton_combined <- bind_rows(
  map(files_list, ~mutate(.x, chrom = as.character(chrom))))

write_tsv(singleton_combined, file.path(output_dir, "singleton_combined.tsv"))

species_per_tissue <- singleton_combined |>
  distinct(tissue, spc) |>
  group_by(tissue) |>
  summarise(n_spc = n(), spcs = paste(sort(spc), collapse = ", "))
print(species_per_tissue)

singleton_1to1 <- singleton_combined |>
  left_join(species_per_tissue |> select(tissue, n_spc), by = "tissue") |>
  group_by(tissue, Orthogroup) |>
  filter(n_distinct(spc) == dplyr::first(n_spc)) |>
  ungroup() |>
  select(-n_spc)

singleton_1to1 |>
  distinct(tissue, Orthogroup) |>
  count(tissue, name = "n_orthogroups") |>
  print()

walk(tissue_levels, function(t) {
  singleton_1to1 |>
    filter(tissue == t) |>
    write_tsv(file.path(output_dir,
                        paste0("singleton_1to1_", t, ".tsv")))
})

# Pairwise % identical compartment + heatmap

run_tissue_heatmap <- function(tissue) {
  
  # --- Read 1:1 singleton file and pivot to wide A/B calls ---
  dat <- read_tsv(file.path(output_dir,
                            paste0("singleton_1to1_", tissue, ".tsv")),
                  show_col_types = FALSE)
  
  compartment_wide <- dat |>
    select(Orthogroup, spc, compartment) |>
    distinct() |>
    pivot_wider(names_from = spc, values_from = compartment)
  
  sp_here  <- setdiff(colnames(compartment_wide), "Orthogroup")
  species_order <- intersect(species_order_all, sp_here)
  species_pairs <- combn(species_order, 2, simplify = FALSE)
  
  pairwise_conservation <- map_dfr(species_pairs, function(pair) {
    sp1 <- pair[1]
    sp2 <- pair[2]
    
    pair_data <- compartment_wide |>
      select(Orthogroup, all_of(sp1), all_of(sp2)) |>
      drop_na()
    
    n_pairs <- nrow(pair_data)
    
    if (n_pairs == 0) {
      return(tibble(species1 = sp1, species2 = sp2, n_orthologs = 0L,
                    n_conserved = NA_integer_, pct_conserved = NA_real_,
                    p_value = NA_real_))
    }
    
    n_conserved <- sum(pair_data[[sp1]] == pair_data[[sp2]])
    binom_test  <- binom.test(n_conserved, n_pairs, p = 0.5, alternative = "greater")
    
    tibble(species1 = sp1, species2 = sp2,
           n_orthologs = n_pairs, n_conserved = n_conserved,
           pct_conserved = 100 * n_conserved / n_pairs,
           p_value = binom_test$p.value)
  }) |>
    mutate(p_adj = p.adjust(p_value, method = "BH"),
           tissue = tissue)
  
  write_tsv(pairwise_conservation,
            file.path(output_dir,
                      paste0("singleton_compartment_conservation_", tissue, ".tsv")))
  
  heatmap_data <- pairwise_conservation |>
    select(species1, species2, pct_conserved, n_orthologs) |>
    bind_rows(
      pairwise_conservation |>
        select(species1 = species2, species2 = species1, pct_conserved, n_orthologs)
    ) |>
    mutate(species1 = factor(species1, levels = species_order),
           species2 = factor(species2, levels = species_order))
  
  p <- ggplot(heatmap_data, aes(x = species2, y = species1, fill = pct_conserved)) +
    geom_tile(color = "white", linewidth = 0.8) +
    geom_text(aes(label = sprintf("%.1f%%", pct_conserved)),
              color = "black", size = 5.2, fontface = "bold", vjust = -0.3) +
    geom_text(aes(label = paste0("n=", n_orthologs)),
              color = "black", size = 3.5, alpha = 0.85, vjust = 1.6) +
    scale_fill_gradient2(low = "#4D8DC9", mid = "#DDDDDD", high = "#DD3300",
                         midpoint = 50, limits = c(0, 100), name = "% conserved") +
    scale_x_discrete(labels = short_lab) +
    scale_y_discrete(labels = short_lab) +
    labs(title = paste("Singleton ortholog A/B compartment conservation -", tissue),
         subtitle = "Pairwise % identical compartment call") +
    theme_minimal(base_size = 16) +
    theme(panel.grid = element_blank(), axis.title = element_blank(),
          axis.text = element_text(size = 14, color = "black"))
  
  ggsave(file.path(output_dir,
                   paste0("singleton_compartment_conservation_", tissue, ".pdf")),
         p, width = 8, height = 6, dpi = 200, bg = "white")
  
  list(data = pairwise_conservation, plot = p)
}

results <- set_names(tissue_levels) |> map(run_tissue_heatmap)

write_tsv(map_df(results, "data"), file.path(output_dir, "singleton_compartment_conservation_all_tissues.tsv"))


# Distance (1- fraction conserved)

run_tissue_trees <- function(tissue, B = 1000) {
  
  pw <- read_tsv(file.path(output_dir,
                           paste0("singleton_compartment_conservation_", tissue, ".tsv")),
                 show_col_types = FALSE)
  
  sp_here <- intersect(species_order_all, unique(c(pw$species1, pw$species2)))
  n <- length(sp_here)
  dist_matrix <- matrix(0, n, n, dimnames = list(sp_here, sp_here))
  
  for (i in seq_len(nrow(pw))) {
    d <- 1 - pw$pct_conserved[i] / 100
    dist_matrix[pw$species1[i], pw$species2[i]] <- d
    dist_matrix[pw$species2[i], pw$species1[i]] <- d
  }
  write_tsv(as_tibble(dist_matrix, rownames = "species"),
            file.path(output_dir, paste0("compartment_dist_matrix_", tissue, ".tsv")))
  compartment_dist <- as.dist(dist_matrix)
  
  upgma_tree <- hclust(compartment_dist, method = "average")
  nj_tree    <- nj(compartment_dist)
  
  # Root on outgroups only if they are monophyletic in the NJ tree
  outgroup    <- intersect(outgroup_all, sp_here)
  use_rooting <- length(outgroup) == 2 && is.monophyletic(nj_tree, outgroup)
  message(tissue, ": outgroups monophyletic in NJ tree = ", use_rooting,
          " -> ", if (use_rooting) "rooting on outgroups" else "unrooted")
  
  nj_final <- if (use_rooting) {
    ape::root(nj_tree, outgroup = outgroup, resolve.root = TRUE) 
    } else nj_tree
  
  # --- 3. Per-ortholog compartment matrix for bootstrapping ---
  dat <- read_tsv(file.path(output_dir,
                            paste0("singleton_1to1_", tissue, ".tsv")),
                  show_col_types = FALSE)
  compartment_wide <- dat |>
    select(Orthogroup, spc, compartment) |>
    distinct() |>
    pivot_wider(names_from = spc, values_from = compartment)
  
  compartment_matrix <- t(as.matrix(compartment_wide[, sp_here]))
  compartment_matrix <- compartment_matrix[, colSums(is.na(compartment_matrix)) == 0]
  cat(sprintf("%s: %d orthologs used for bootstrap\n", tissue, ncol(compartment_matrix)))
  
  build_match_tree <- function(x) {
    sp <- rownames(x); ns <- length(sp)
    d <- matrix(0, ns, ns, dimnames = list(sp, sp))
    for (i in seq_len(ns - 1)) for (j in (i + 1):ns) {
      v <- 1 - mean(x[i, ] == x[j, ])
      d[i, j] <- v; d[j, i] <- v
    }
    ape::nj(as.dist(d))
  }
  
  set.seed(1)
  boot_result <- boot.phylo(nj_tree, compartment_matrix, build_match_tree,
                            B = B, rooted = FALSE, trees = TRUE)
  
  if (use_rooting) {
    boot_rooted <- lapply(boot_result$trees, function(t) {
      tryCatch(ape::root(t, outgroup = outgroup, resolve.root = TRUE),
               error = function(e) NULL)
    })
    boot_rooted <- Filter(Negate(is.null), boot_rooted)
    class(boot_rooted) <- "multiPhylo"
    support <- prop.clades(nj_final, boot_rooted, rooted = TRUE)  # counts out of B
    cat(sprintf("%s: %d/%d replicates had monophyletic outgroups\n",
                tissue, length(boot_rooted), B))
  } else {
    support <- prop.clades(nj_tree, boot_result$trees, rooted = FALSE)  # counts out of B
  }
  support[is.na(support)] <- 0
  
  nj_pdf <- nj_final
  nj_pdf$tip.label <- unname(name_map[nj_pdf$tip.label])
  upgma_pdf <- upgma_tree
  upgma_pdf$labels <- unname(name_map[upgma_pdf$labels])
  
  graphics.off()
  pdf(file.path(output_dir,
                paste0("compartment_nj_upgma_trees_", tissue, ".pdf")),
      width = 12, height = 5)
  par(mfrow = c(1, 2), mar = c(4, 2, 3, 6))
  
  if (use_rooting) {
    plot(nj_pdf, main = paste0("Rooted NJ (outgroup: Pike + Mudminnow) - ", tissue),
         cex = 0.9, label.offset = 0.01, y.lim = c(-1, Ntip(nj_pdf)), font = 2)
    nodelabels(support, frame = "none", adj = c(0.5, -0.8), cex = 0.8, font = 2)
    add.scale.bar(x = 0, y = -0.5, cex = 0.8)
  } else {
    plot(nj_pdf, type = "unrooted", main = paste0("Unrooted NJ - ", tissue),
         cex = 0.9, font = 2, no.margin = FALSE)
    nodelabels(support, frame = "none", cex = 0.8, font = 2)
    add.scale.bar(cex = 0.8)
  }
  mtext(sprintf("Node labels: bootstrap support (out of %d replicates)", B),
        side = 1, line = 2.5, cex = 0.8)
  
  plot(upgma_pdf, main = paste0("UPGMA (A/B compartment) - ", tissue),
       xlab = "", sub = "", ylab = "1 - % conserved", cex = 0.9)
  
  par(mfrow = c(1, 1))
  dev.off()
  
  nj_gg <- nj_final
  nj_gg$tip.label <- unname(short_lab[nj_gg$tip.label])
  nj_gg$node.label <- as.character(support)
  
  if (use_rooting) {
    tree_plot <- ggtree(nj_gg, linewidth = 0.6) +
      geom_tiplab(fontface = "bold", size = 5, offsett = 0.003) +
      geom_nodelab(size = 4.2, fontface = "bold", hjust = 1.15, vjust = -0.4) +
      geom_treescale(fontsize = 4.2, linesize = 0.5) +
      hexpand(0.4, direction = 1) +    
      hexpand(0.15, direction = -1) +  
      labs(title = "Rooted NJ")
  } else {
    tree_plot <- ggtree(nj_gg, layout = "unrooted", linewidth = 0.6) +
      geom_tiplab(fontface = "bold", size = 5) +
      geom_nodelab(size = 4.2, fontface = "bold", vjust = -0.5) +
      geom_treescale(fontsize = 4.2, linesize = 0.5) +
      labs(title = "Unrooted NJ (outgroups not monophyletic)")
  }
  tree_plot <- tree_plot +
    coord_cartesian(clip = "off") +
    theme(plot.title = element_text(face = "bold", size = 15))
  
  invisible(list(dist = compartment_dist, nj = nj_final, upgma = upgma_tree,
                 support = support, rooted = use_rooting, tree_plot = tree_plot))
}

tree_results <- set_names(tissue_levels) |> map(run_tissue_trees)

# combined figure
panel_tags <- set_names(LETTERS[seq_along(panel_order)], panel_order)

heatmaps <- map(panel_order, function(t){
  results[[t]]$plot +
    labs(title = str_to_title(t), subtitle = "Pairwise % identical compartment call",
         tag = panel_tags[[t]]) +
    theme(plot.title = element_text(face ="bold", size = 20),
          plot.subtitle = element_text(size = 15),
          plot.tag = element_text(face ="bold", size = 26))
})

trees <- map(panel_order, ~tree_results[[.x]]$tree_plot)

combined <- wrap_plots(heatmaps, nrow = 1) /
  wrap_plots(trees, nrow = 1) +
  plot_layout(heights = c(1, 0.75), guides = "collect") +
  plot_annotation(title = "Singleton ortholog A/B compartment conservation",
                  theme = theme(plot.title = element_text(face = "bold", size = 22)))

print(combined)
ggsave(file.path(output_dir, "singleton_compartment_conservation_combined.pdf"),
       combined, width = 19, height = 10, dpi = 300, bg = "white")
       