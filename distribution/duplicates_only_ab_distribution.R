library(tidyverse)
library(dplyr)
library(patchwork)

spc_levels    <- c("Salp", "Omyk", "Ssal",  "Tthy")
tissue_levels <- c("brain", "liver", "gill")

species_names <- tribble(
  ~spc, ~common_name, ~scientific, 
  "Ssal", "Atlantic Salmon", "Salmo salar",
  "Salp", "Arctic Char", "Salvelinus_alpinus",
  "Omyk", "Rainbow Trout", "Oncorhynchus mykiss",
  "Tthy", "European Grayling", "Thymallus thymallus", 
  "Eluc", "Northern Pike", "Esox lucius",
  "Upyg", "Eastern Mudminnow", "Umbra pygmaea"
)

combos <- expand_grid(spc = spc_levels, tissue = tissue_levels)

# files_list <- list()
# 
# # only keeping ss4r only genes with 2 copies per spc
# for (i in seq_len(nrow(combos))) {
#   spc_i <- combos$spc[i]
#   tissue_i <-combos$tissue[i]
#   file <- file.path("all_duplicates_with_compartments", paste0(spc_i, "_genes_wTSS_compartment_", tissue_i,".tsv"))
#   
#   if (!file.exists(file)) {
#     message(spc_i, " - ", tissue_i, ": file not found, skipping")
#     next
#   }
#   ss4ronly <- read_tsv(file[1], show_col_types = F) |> 
#     mutate(spc = spc_i, tissue = tissue_i) |> 
#     filter(Type == "SS4Ronly", compartment %in% c("A", "B")) |> 
#     add_count(Orthogroup, name = "n_copies") |>
#     filter(n_copies == 2) |>
#     select(-n_copies, -seqname, -BeforeSS4R, -AfterSS4R, -Outgroup, -Tip, -tss_start, -tss_end)
#   
#   files_list[[paste(spc_i, tissue_i, sep = "_")]] <- ss4ronly
# }
# all_genes <- bind_rows(
#   map(files_list, ~mutate(.x, chrom = as.character(chrom))))
# 
# write_tsv(all_genes, "distribution/all_genes_SS4R.tsv")
all_genes <- read_tsv("distribution/all_genes_SS4R.tsv")

species_per_tissue <- all_genes |> 
  distinct(tissue, spc) |> 
  count(tissue, name = "n_expected_species")

ss4ronly_genes <- all_genes |> 
  inner_join(species_per_tissue, by = "tissue") |> 
  group_by(tissue, Orthogroup) |>
  filter(
    n_distinct(spc) == dplyr::first(n_expected_species),
    n() == 2 * dplyr::first(n_expected_species)
  ) |>
  ungroup() |> 
  select(-n_expected_species)

ss4r_count <- ss4ronly_genes |> 
  group_by(spc, tissue, Orthogroup) |> 
  summarise(
    copy1 = compartment[1],
    copy2 = compartment[2],
    .groups = "drop"
  ) %>%
  mutate(
    pair_state = case_when(
      copy1 == "A" & copy2 == "A" ~ "AA",
      copy1 == "B" & copy2 == "B" ~ "BB",
      TRUE ~ "AB"
    )
  )

ss4r_ab_distribution <- ss4r_count |>
  count(spc, tissue, pair_state) |>
  group_by(spc, tissue) |>
  mutate(
    n_pairs = sum(n),
    pct     = round(n / n_pairs, 3)
  ) |>
  ungroup() |>
  select(-n) |>
  pivot_wider(
    names_from   = pair_state,
    values_from  = pct,
    names_prefix = "obs_"
  )

total_pairs <- ss4r_ab_distribution |> 
  group_by(spc, tissue) |> 
  summarise(total = sum(n_pairs), .groups = "drop")
  
ab_genomewide <- read_tsv("distribution/ab_fractions_genes_genomewide.tsv") |> 
  filter(spc %in% spc_levels) 

ab_duplicates_distribution <- ab_genomewide |> 
  left_join(
    ss4r_ab_distribution, 
    by = c("spc", "tissue")
)

plot_data <- ab_duplicates_distribution |>
  select(spc, tissue, matches("^(exp|obs)_(AA|AB|BB)$")) |>
  pivot_longer(
    cols = matches("^(exp|obs)_(AA|AB|BB)$"),
    names_to = c("source", "class"),
    names_pattern = "^(exp|obs)_(AA|AB|BB)$",
    values_to = "proportion"
  ) |>
  mutate(
    source = recode(source, exp = "Expected", obs = "Observed"),
    class = factor(class, levels = c("AA", "AB", "BB")),
  ) |>
  group_by(spc, tissue, source) |>
  mutate(proportion = proportion / sum(proportion, na.rm = TRUE)) |>
  ungroup()

plot_data_for_figures <- plot_data |>
  filter(!(spc == "Tthy" & tissue == "gill")) |> 
  left_join(
    species_names |> select(spc, common_name), 
    by = "spc") |> 
  left_join(total_pairs, by = c("spc", "tissue"))

plots_by_spc <- split(
  plot_data_for_figures,
  plot_data_for_figures$spc
) |>
  lapply(function(dat) {
    
    dat <- dat |>
      mutate(
        source = factor(source,
                        levels = c("Observed", "Expected"),
                        labels = c("Obs", "Exp")),
        tissue = factor(tissue, levels = c("brain", "liver", "gill")),
        tissue_lab = paste0(tissue, "\n(n = ", scales::comma(total), ")"),
        tissue_lab = forcats::fct_reorder(tissue_lab, as.integer(tissue))
      )
    
    ggplot(dat, aes(x = source, y = proportion, fill = class)) +
      geom_col(
        width = 0.78,
        colour = "white",
        linewidth = 0.3,
        position = position_stack(reverse = TRUE)
      ) +
      geom_text(
        aes(label = scales::percent(proportion, accuracy = 0.1)),
        position = position_stack(vjust = 0.5, reverse = TRUE),
        colour = "white",
        fontface = "bold",
        size = 4
      ) +
      facet_grid(. ~ tissue_lab, scales = "free_x", space = "free_x") +
      scale_fill_manual(
        values = c(AA = "#B52A00", AB = "#7656A6", BB = "#2F6F9F"),
        name = "Pair type"
      ) +
      scale_y_continuous(
        labels = scales::percent,
        limits = c(0, 1),
        expand = expansion(mult = c(0, 0.03))
      ) +
      labs(
        title = unique(dat$common_name),
        x = NULL,
        y = "Fraction of gene pairs (%)"
      ) +
      theme_classic(base_size = 14) +
      theme(
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 14),
        legend.position = "bottom"
      )
  })

purrr::iwalk(
  plots_by_spc,
  ~ ggsave(
    path = "distribution",
    filename = paste0(.y, "_duplicates_distribution.png"),
    plot = .x,
    width = 9,
    height = 6,
    dpi = 300
  )
)

combined <- wrap_plots(plots_by_spc, ncol = 2) +
  plot_layout(guides = "collect", axis_titles = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(
    legend.position = "bottom",
    plot.tag = element_text(face = "bold", size = 18)
  )
combined
ggsave(
  filename = "distribution/all_species_duplicates_distribution.png",
  plot = combined,
  width = 18,
  height = 12,
  dpi = 300
)

