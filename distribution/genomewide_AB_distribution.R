library(tidyverse)
library(ggtree)
library(ape)
library(aplot)
library(patchwork)

spc_levels    <- c("Eluc", "Tthy", "Upyg", "Salp", "Ssal", "Omyk")
tissue_levels <- c("brain", "liver", "gill")

species_names <- tribble(
  ~spc, ~common_name, ~scientific, 
  "Ssal", "Atlantic Salmon", "Salmo salar",
  "Salp", "Arctic Charr", "Salvelinus_alpinus",
  "Omyk", "Rainbow Trout", "Oncorhynchus mykiss",
  "Tthy", "European Grayling", "Thymallus thymallus", 
  "Eluc", "Northern Pike", "Esox lucius",
  "Upyg", "Eastern Mudminnow", "Umbra pygmaea"
)

combos <- expand_grid(spc = spc_levels, tissue = tissue_levels)

results_list <- list()

# ab distribution of all genes

for (i in seq_len(nrow(combos))){
  spc <- combos$spc[i]
  tissue <- combos$tissue[i]
  file <- file.path("all_genes", paste0(spc, "_all_genes_compartment_", tissue, ".tsv"))
  
  if (!file.exists(file)) {
    message("Missing file:", spc, " - ", tissue)
    next
  }
  
  counts <- read_tsv(file, show_col_types = FALSE) |> 
    filter(compartment %in% c("A", "B")) |> 
    count(compartment, name = "n") |> 
    mutate(spc = spc, tissue = tissue, pct = 100 *n /sum(n))
  
  results_list[[paste(spc, tissue, sep = "_")]] <- counts
}
results_list

results <- bind_rows(results_list) |> 
  mutate(
    tissue = factor(tissue, levels = tissue_levels),
    spc = factor(spc, levels = spc_levels),
    compartment = factor(compartment, levels = c("A", "B"))
  )

tree <- read.tree(text = "((Upyg,Eluc),(Tthy,(Ssal,(Omyk,Salp))));")

salmonids <- getMRCA(tree, c("Tthy", "Ssal", "Omyk", "Salp"))
outgroups <- getMRCA(tree, c("Upyg", "Eluc"))

tree$tip.label <- species_names$common_name[match(tree$tip.label, species_names$spc)]

p_tree <- ggtree(tree, branch.length = "none") +
  geom_hilight(node = salmonids, fill = "grey85", alpha = 0.5, extendto = 18.5) +
  geom_tiplab(fontface = "bold", size = 4) +
  geom_point2(aes(subset = node == salmonids),
              shape = 23, size = 3, fill = "black",
              position = position_nudge(x = -0.5)) +
  xlim(0, 21)   # replaces hexpand()

bar_data <- results |>
  left_join(species_names |> select(spc, common_name), by = "spc")

totals <- bar_data |> 
  group_by(common_name, tissue) |> 
  summarise(total = sum(n), .groups = "drop")

p_bars <- ggplot(bar_data, aes(x = pct, y = common_name, fill = compartment)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.2,
           position = position_stack(reverse = TRUE)) +
  geom_text(
    aes(label = sprintf("%.1f%%", pct)),
    position = position_stack(vjust = 0.5, reverse = TRUE),
    size = 3, colour = "white", fontface = "bold"
  ) +
  geom_text(
    data = totals,
    aes(x = 102, y = common_name, label = paste0("n = ", scales::comma(total))),
    inherit.aes = FALSE, hjust = 0, size = 2.8, colour = "grey30"
  ) +
  facet_grid(. ~ tissue) +
  scale_x_continuous(limits = c(0, 130), breaks = seq(0, 100, 25),
                     expand = c(0, 0)) +
  scale_fill_manual(values = c(A = "#DD3300", B = "#4D8DC9")) +
  labs(x = "% of genes", y = NULL, fill = "Compartment") +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.y = element_blank(),          # names are on the tree
    panel.grid.major.y = element_blank(),
    panel.grid.minor.x = element_blank(),
    strip.text = element_text(face = "bold", size = 12),
    panel.spacing.x = unit(1.2, "lines"),   # stops "100" and "0" overlapping
    legend.position = "right"
  )

combined <- p_bars |> insert_left(p_tree, width = 0.5)
combined
ggsave(
  filename = "distribution/all_gene_AB_distribution_phylo.png",
  plot = aplot::as.patchwork(combined),
  width = 12, height = 6, dpi = 300
)

### genome wide ab distribution of hi-c bins
# 
# spc_levels    <- c("Eluc", "Tthy", "Upyg", "Salp", "Ssal", "Omyk")
# tissue_levels <- c("brain", "liver", "gill")
# 
# hic_files <- tribble(
#   ~spc,    ~tissue,  ~bin_file,
#   "Eluc",  "liver",  "compartment_liver_50kb/ab_compartment_L11_gene_density_El.50kb.tsv",
#   "Salp",  "liver",  "compartment_liver_50kb/ab_compartment_liver_gene_density_Sa.50kb.tsv",
#   "Ssal",  "liver",  "compartment_liver_50kb/ab_compartment_liver_gene_density_Ss.50kb.tsv",
#   "Tthy",  "liver",  "compartment_liver_50kb/ab_compartment_liver_gene_density_Tt.50kb.tsv",
#   "Upyg",  "liver",  "compartment_liver_50kb/ab_compartment_liver_gene_density_Up.50kb.tsv",
#   "Omyk",  "liver",  "compartment_liver_50kb/ab_compartment_liver_gene_density_Om.50kb.tsv",
#   "Eluc",  "brain",  "compartment_brain_50kb/ab_compartment_brain_gene_density_El.50kb.tsv",
#   "Salp",  "brain",  "compartment_brain_50kb/ab_compartment_B34_gene_density_Sa.50kb.tsv",
#   "Ssal",  "brain",  "compartment_brain_50kb/ab_compartment_B35_gene_density_Ss.50kb.tsv",
#   "Tthy",  "brain",  "compartment_brain_50kb/ab_compartment_brain_gene_density_Tt.50kb.tsv",
#   "Upyg",  "brain",  "compartment_brain_50kb/ab_compartment_B30_gene_density_Up.50kb.tsv",
#   "Omyk",  "brain",  "compartment_brain_50kb/ab_compartment_brain_gene_density_Om.50kb.tsv",
#   "Eluc",  "gill",   "compartment_gill_50kb/ab_compartment_gill_gene_density_El.50kb.tsv",
#   "Salp",  "gill",   "compartment_gill_50kb/ab_compartment_gill_gene_density_Sa.50kb.tsv",
#   "Ssal",  "gill",   "compartment_gill_50kb/ab_compartment_gill_gene_density_Ss.50kb.tsv",
#   "Upyg",  "gill",   "compartment_gill_50kb/ab_compartment_gill_gene_density_Up.50kb.tsv",
#   "Omyk",  "gill",   "compartment_gill_50kb/ab_compartment_gill_gene_density_Om.50kb.tsv"
# )
# 
# hic_results <- list()
# 
# for (i in seq_len(nrow(hic_files))) {
#   spc_i <- hic_files$spc[i]
#   tissue_i <- hic_files$tissue[i]
#   bin_file_i <- hic_files$bin_file[i]
#   
#   if (!file.exists(bin_file_i)) {
#     message(spc_i, " - ", tissue_i, ": file not found, skipping")
#     next
#   }
#   
#   bins <- read_tsv(bin_file_i, show_col_types = F) |> 
#     mutate(compartment = stringr::str_trim(as.character(compartment))) |> 
#     filter(compartment %in% c("A", "B"))
#   
#   E1_stats <- bins |> 
#     summarise(median_E1 = median(E1, na.rm = TRUE),
#               mean_E1 = mean(E1, na.rm = TRUE))
#   
#   ab_pct <- bins |> 
#     count(compartment, name = "n") |> 
#     complete(compartment= c("A", "B"), fill = list(n=0)) |> 
#     mutate(
#       p = n/sum(n),
#       pct = 100 * p, 
#       spc = spc_i,
#       tissue = tissue_i
#       ) |> 
#     bind_cols(E1_stats)
#     
#   hic_results[[paste(spc_i, tissue_i, sep = "_")]] <- ab_pct
# }
# 
# hic_results_plot <- bind_rows(hic_results) |>
#   mutate(
#     spc = factor(spc, levels = spc_levels),
#     tissue = factor(tissue, levels = tissue_levels),
#     compartment = factor(compartment, levels = c("A", "B"))
# )
# 
# write_tsv(hic_results_plot, "distribution/hic_genomewide_ab_distribution.tsv")

hic_results_plot <- read_tsv("distribution/hic_genomewide_ab_distribution.tsv", show_col_types = FALSE)
hic_results_plot <- hic_results_plot |> 
  mutate(
    tissue = factor(tissue, levels = tissue_levels),
    spc = factor(spc, levels = spc_levels),
    compartment = factor(compartment, levels = c("A", "B"))
  )
tree <- read.tree(text = "((Upyg,Eluc),(Tthy,(Ssal,(Omyk,Salp))));")

salmonids <- getMRCA(tree, c("Tthy", "Ssal", "Omyk", "Salp"))
outgroups <- getMRCA(tree, c("Upyg", "Eluc"))

tree$tip.label <- species_names$common_name[match(tree$tip.label, species_names$spc)]

p_tree <- ggtree(tree, branch.length = "none") +
  geom_hilight(node = salmonids, fill = "grey85", alpha = 0.5, extendto = 18.5) +
  geom_tiplab(fontface = "bold", size = 4) +
  geom_point2(aes(subset = node == salmonids),
              shape = 23, size = 3, fill = "black",
              position = position_nudge(x = -0.5)) +
  xlim(0, 21)   # replaces hexpand()

bar_data <- hic_results_plot |>
  left_join(species_names |> select(spc, common_name), by = "spc")

totals <- bar_data |> 
  group_by(common_name, tissue) |> 
  summarise(total = sum(n), .groups = "drop")

p_bars <- ggplot(bar_data, aes(x = pct, y = common_name, fill = compartment)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.2,
           position = position_stack(reverse = TRUE)) +
  geom_text(
    aes(label = paste0(sprintf("%.1f%%", pct))),
    position = position_stack(vjust = 0.5, reverse = TRUE),
    size = 3, colour = "white", fontface = "bold"
  ) +
  geom_text(
    data = totals,
    aes(x = 102, y = common_name, label = paste0("n = ", scales::comma(total))),
    inherit.aes = FALSE, hjust = 0, size = 2.8, colour = "grey30"
  ) +
  facet_grid(. ~ tissue) +
  scale_x_continuous(limits = c(0, 130), breaks = seq(0, 100, 25),
                     expand = c(0, 0)) +
  scale_fill_manual(values = c(A = "#DD3300", B = "#4D8DC9")) +
  labs(x = "% of bins", y = NULL, fill = "Compartment") +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.y = element_blank(),        # names are already on the tree
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold", size = 12),
    legend.position = "right"
  )

combined_bins <- p_bars |> insert_left(p_tree, width = 0.5)

combined_bins

ggsave(
  filename = "distribution/ab_distribution_hic_phylo.png",
  plot = aplot::as.patchwork(combined),
  width = 12, height = 6, dpi = 300
)

fig <- wrap_elements(full = aplot::as.patchwork(combined_bins)) /
  wrap_elements(full = aplot::as.patchwork(combined)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 16))
fig

ggsave("distribution/fig3_2_ab_compartments.pdf", fig, width = 14, height = 10)
