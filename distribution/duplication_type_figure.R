library(dplyr)
library(readr)
library(purrr)
library(stringr)
library(forcats)
library(ggplot2)
library(RColorBrewer)
library(tidyverse)
library(ape)
library(ggtree)   # BiocManager::install("ggtree")
library(aplot)    # aligns the tree and the bar plot

# ---- Species and tree ----
species_names <- tribble(
  ~spc,   ~common_name,        ~scientific,
  "Ssal", "Atlantic salmon",   "Salmo salar",
  "Salp", "Arctic charr",      "Salvelinus alpinus",
  "Omyk", "Rainbow trout",     "Oncorhynchus mykiss",
  "Tthy", "European grayling", "Thymallus thymallus",
  "Eluc", "Northern pike",     "Esox lucius",
  "Upyg", "Eastern mudminnow", "Umbra pygmaea"
)

tree <- read.tree(text = "((Upyg,Eluc),(Tthy,(Ssal,(Omyk,Salp))));")
salmonids <- getMRCA(tree, c("Tthy", "Ssal", "Omyk", "Salp"))
outgroups <- getMRCA(tree, c("Upyg", "Eluc"))
tree$tip.label <- species_names$common_name[match(tree$tip.label, species_names$spc)]

# ---- Classes ----
outgrp <- c("Eluc", "Upyg")

allDup <- read_tsv("allDup_compartments_new.tsv", show_col_types = FALSE) |>
  distinct(spc, gene_id, .keep_all = TRUE)   # one row per gene, in case the file has per-compartment rows

# HOGs containing salmonid Ss4R genes (use only "SS4Ronly" if that is your reference set)
ss4r_hogs <- allDup |>
  filter(Type %in% c("SS4Ronly", "SS4Rcomplex")) |>
  distinct(HOG) |>
  pull(HOG)

class_levels <- c("SS4Ronly", "SS4Rcomplex", "Singleton",
                  "Outgroup singleton, Ss4R ortholog",
                  "Outgroup singleton, other",
                  "Other duplication")

duplicates_plot <- allDup |>
  mutate(Class = case_when(
    spc %in% outgrp & Type == "Singleton" & HOG %in% ss4r_hogs ~ "Outgroup singleton, Ss4R ortholog",
    spc %in% outgrp & Type == "Singleton"                      ~ "Outgroup singleton, other",
    Type %in% c("SS4Ronly", "SS4Rcomplex", "Singleton")        ~ Type,
    TRUE                                                       ~ "Other duplication"
  )) |>
  count(spc, Class, name = "n") |>
  mutate(pct = 100 * n / sum(n), .by = spc) |>
  left_join(species_names, by = "spc") |>
  mutate(Class = factor(Class, levels = class_levels))

totals <- duplicates_plot |>
  summarise(total = sum(n), .by = common_name)

class_cols <- c(
  "SS4Ronly"                          = "#762A83",  # dark purple
  "SS4Rcomplex"                       = "#9970AB",  # medium purple
  "Singleton"                         = "#1B7837",  # dark green
  "Outgroup singleton, Ss4R ortholog" = "#C2A5CF",  # light purple
  "Outgroup singleton, other"         = "#A6DBA0",  # light green
  "Other duplication"                 = "grey85"
)

text_cols <- c(
  "SS4Ronly"                          = "white",
  "SS4Rcomplex"                       = "white",
  "Singleton"                         = "white",
  "Outgroup singleton, Ss4R ortholog" = "grey15",
  "Outgroup singleton, other"         = "grey15",
  "Other duplication"                 = "grey45"
)

# ---- Tree panel ----
p_tree <- ggtree(tree, branch.length = "none") +
  geom_hilight(node = salmonids, fill = "grey85", alpha = 0.5, extendto = 10) +
  geom_tiplab(fontface = "bold", size = 4) +
  geom_point2(aes(subset = node == salmonids),
              shape = 23, size = 3, fill = "black",
              position = position_nudge(x = -0.5)) +
  xlim(0, 11)

# ---- Bar panel ----
p_bars <- ggplot(duplicates_plot, aes(x = pct, y = common_name, fill = Class)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.2,
           position = position_stack(reverse = TRUE)) +
  geom_text(
    data = totals,
    aes(x = 100, y = common_name, label = scales::comma(total)),
    inherit.aes = FALSE, hjust = -0.15, size = 3, fontface = "bold", colour = "grey15"
  ) +
  geom_text(aes(label = if_else(pct >= 4, sprintf("%.1f%%", pct), ""),
                colour = Class,
                size = if_else(Class == "SS4Rcomplex", 2.2, 3)),
            position = position_stack(vjust = 0.5, reverse = TRUE),
            fontface = "bold", show.legend = FALSE) +
  scale_size_identity() +
  scale_x_continuous(limits = c(0, 115),
                     breaks = seq(0, 100, 25),
                     minor_breaks = seq(0, 100, 12.5),
                     expand = c(0, 0)) +
  scale_fill_manual(values = class_cols, drop = FALSE) +
  scale_colour_manual(values = text_cols, guide = "none") +
  labs(x = "% of genes", y = NULL, fill = "Duplication class") +
  guides(fill = guide_legend(ncol = 1)) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.y = element_blank(),
    panel.grid.major.y = element_blank(),
    legend.position = "right",
    plot.margin = margin(5.5, 5.5, 5.5, 5.5)
  )

x <- p_bars |> insert_left(p_tree, width = 0.5)
x

ggsave("distribution/count_type_duplicates.png", x, width = 12, height = 5, dpi = 300)
