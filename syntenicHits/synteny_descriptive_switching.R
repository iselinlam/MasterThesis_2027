library(readr)
library(tidyverse)
library(data.table)
library(dplyr)

spc_order <- c("Salp", "Omyk", "Ssal", "Tthy", "Eluc", "Upyg")
salmonids <- c("Salp", "Omyk", "Ssal", "Tthy")
min_blk <- 10

final <- read_tsv("syntenicHits/final_gene_table_synteny.tsv.zip", show_col_types = FALSE)
head(final)

final <- final |> 
  mutate(switch = !sameComp,
         pairClass = case_when(
           genome1 %in% salmonids & genome2 %in% salmonids ~"salmonid-salmonid",
           genome1 %in% salmonids | genome2 %in% salmonids ~ "salmonid-outgroup",
           TRUE ~"outgroup-outgroup"))

# main hit set: syntenic pairs in the same orthogroup
syn_og <- final |> filter(sameOG == TRUE)
syn_anchor <- final |> filter(isAnchor == TRUE)
syn <- syn_og

# dispersion ratio: observed variance of block switches rates divided by the variance expected if every pair switched independently at the baseline rate
# > 1 = switches are clustered in blocks than independent switching predicts.
disp_ratio <- function(sw, n, p0) var(sw) / mean(p0 * (1-p0) /n)
# p0 : observed switch rate - baseline
# p_exp : 1- (pA1 * pA2 + (1-pA1) * (1-pA2)) : switch rate expected from A/B balance alone

# 1. genome-wide baseline per species pair x tissue
# switch rate: the share of pairs in different compartments: 1- concordance
baseline <- syn |> 
  group_by(pair, pairClass, tissue) |> 
  summarise(n = n(),
            p0 = mean(switch, na.rm = TRUE),
            pA1 = mean(compartment1 == "A", na.rm = TRUE),
            pA2 = mean(compartment2 == "A", na.rm = TRUE),
            r_E1 = cor(E1_g1, E1_g2, use = "complete.obs"),
            .groups = "drop") |> 
  mutate(p_exp = 1- (pA1 * pA2 + (1-pA1) * (1-pA2)))
# need to add pairClass here

baseline |> arrange(pair, tissue) |> print(n = Inf)

baseline |>
  pivot_longer(c(p0, p_exp), names_to = "type", values_to = "rate") |>
  mutate(type = factor(type, levels = c("p_exp", "p0"),
                       labels = c("Expected from A/B balance", "Observed"))) |>
  ggplot(aes(pair, rate, colour = tissue)) +
  geom_line(aes(group = interaction(pair, tissue)),
            position = position_dodge(width = 0.4), colour = "grey70") +
  geom_point(aes(shape = type), size = 2.2, position = position_dodge(width = 0.4)) +
  facet_grid(~ pairClass, scales = "free_x", space = "free_x") +
  scale_shape_manual(values = c(1, 16)) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = "Switch rate (pairs with A ≠ B)", shape = NULL, colour = "Tissue") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

baseline |> 
 mutate(gap = (p_exp-p0)) |> 
  ggplot(aes(pair,gap, colour = tissue)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_point(size = 2.5, position = position_dodge(width = 0.5)) +
  facet_grid(~ pairClass, scales = "free_x", space = "free_x") +
  scale_y_continuous(labels = scales::percent) +
  labs(x = NULL,
       y = "Expected − observed switch rate\n(excess conservation)",
       colour = "Tissue") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

# 2. switch rate per block: histogram + funnel plot (rate vs block size)
blk <- syn |> 
  filter(!is.na(blkID)) |> 
  group_by(pair, pairClass, tissue, blkID) |> 
  summarise(n = n(), nSw = sum(switch), sw = mean(switch), .groups = "drop")

# how much are left after cutoff
blk |> summarise(blocks_kept = mean(n >= min_blk),
                 pairs_kept = sum(n[n >= min_blk]) /sum(n))

blk <- blk |> 
  filter(n >= min_blk) |> 
  left_join(select(baseline, pair, tissue, p0), by = c("pair", "tissue")) |> 
  mutate(low = qbinom(0.025, n, p0) /n,
         high = qbinom(0.975, n, p0) / n,
         status = case_when(sw > high ~"Above funnel",
                            sw < low ~ "Below funnel",
                            TRUE ~ "Inside"))
# n is the number of pairs in that blkID
blk_summary <- blk |>
  group_by(pair, pairClass, tissue) |> 
  summarise(nBlocks = n(),
            meanSw = mean(sw),
            dispRatio = disp_ratio(sw, n, first(p0)),
            fracAbove = mean(status == "Above funnel"),
            fracBelow = mean(status == "Below funnel"),
            .groups = "drop")

blk_summary |> arrange(pair, tissue) |> print(n = Inf)

ggplot(blk, aes(sw)) +
  geom_histogram(binwidth = 0.05, boundary = 0) +
  geom_vline(data = baseline, aes(xintercept = p0), linetype = "dashed") +
  facet_grid(tissue ~ pair) +
  labs(x = "Switch rate per block", y = "Blocks") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

band <- baseline |>
  select(pair, tissue, p0) |>
  crossing(n = unique(round(10^seq(log10(min_blk), log10(max(blk$n)), length.out = 120)))) |>
  mutate(lo = qbinom(0.025, n, p0) / n,
         hi = qbinom(0.975, n, p0) / n)

ggplot(blk, aes(n, sw)) +
  geom_ribbon(data = band, aes(n, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "grey85") +
  geom_hline(data = baseline, aes(yintercept = p0), linetype = "dashed") +
  geom_point(aes(colour = status), alpha = 0.7, size = 1.2) +
  scale_colour_manual(values = c("Above funnel" = "#B24A22", "Below funnel" = "#2E66A3", "Inside" = "grey40")) +
  scale_x_log10() +
  facet_grid(tissue ~ pair) +
  labs(x = "Syntenic pairs in block (log scale)", y = "Switch rate", colour = NULL) +
  theme_bw() +
  theme(legend.position = "bottom") + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

test <- blk |> filter(tissue == "liver", pairClass == "salmonid-salmonid") |>  arrange(desc(sw))
syn |> filter(blkID == "Salmo_salar.Ssal_v3.1.pep_vs_Salvelinus_alpinus_Arthur.pep: 84", tissue == "liver") |>
  filter(compartment1 != compartment2)

# 3. switches along reference chromosome 
plot_chrom <- function(pair_sel, tissue_sel, chrs = NULL, win = 25) {
  d <- syn |>
    filter(pair == pair_sel, tissue == tissue_sel) |>
    arrange(chr1, start1)
  if (!is.null(chrs)) d <- filter(d, chr1 %in% chrs)
  
  d <- d |>
    group_by(chr1) |>
    mutate(rollSw = frollmean(as.numeric(switch), n = win, align = "center")) |>
    ungroup()
  
  blocks <- d |>
    filter(!is.na(blkID)) |>
    group_by(chr1, blkID) |>
    summarise(xmin = min(start1), xmax = max(end1), .groups = "drop") |>
    group_by(chr1) |>
    arrange(xmin, .by_group = TRUE) |>
    mutate(band = factor(row_number() %% 2)) |>
    ungroup()
  
  base_p0 <- baseline |> filter(pair == pair_sel, tissue == tissue_sel) |> pull(p0)
  
  ggplot(d) +
    geom_rect(data = blocks, aes(xmin = xmin / 1e6, xmax = xmax / 1e6, ymin = -0.12, ymax = 1, fill = band),
              alpha = 0.35, inherit.aes = FALSE) +
    geom_hline(yintercept = base_p0, linetype = "dashed") +
    geom_line(aes(start1 / 1e6, rollSw), colour = "grey20") +
    geom_point(aes(start1 / 1e6, y = -0.06, colour = switch), shape = "|", size = 3) +
    scale_fill_manual(values = c("grey75", "grey90"), guide = "none") +
    scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "#B24A22"),
                        labels = c("Same state", "Switch")) +
    facet_wrap(~ chr1, scales = "free_x", ncol = 1) +
    labs(x = paste(sub("-.*", "", pair_sel), "position (Mb)"),
         y = paste0("Rolling switch rate (", win, " pairs)"),
         colour = NULL,
         title = paste(pair_sel, tissue_sel)) +
    theme_bw() +
    theme(legend.position = "bottom")
}
top_chr <- blk |> 
  filter(pair == "Ssal-Eluc", tissue == "liver", status == "Above funnel") |> 
  left_join(distinct(syn, pair, tissue, blkID, chr1), by = c("pair", "tissue", "blkID")) |> 
  count(chr1, sort = TRUE) |> slice_head(n=3) |> pull(chr1)

plot_chrom("Ssal-Eluc", "liver", chrs = top_chr)

# 4. stratify by duplicate type 
dup_simple <- function(type) case_when(
  grepl("SS4R", type) ~"SS4R", # both SS4Ronly + SS4Rcomplex
  type == "Singleton" ~"Singleton",
  TRUE ~"Other"
)

syn <- syn |> 
  mutate(t1 = dup_simple(Type1),
         t2 = dup_simple(Type2),
         dupClass = paste(pmin(t1,t2), pmax(t1,t2), sep = "-"))

# how many pairs per class
syn |> count(pairClass, dupClass) |> arrange(pairClass, desc(n)) |> print(n = Inf)

dup_tbl <- syn |> 
  group_by(pairClass, pair, tissue, dupClass) |> 
  summarise(n = n(), sw = mean(switch), .groups = "drop") |> 
  filter(n >= 100)

ggplot(dup_tbl, aes(dupClass, sw, colour = tissue)) +
  geom_point(position = position_dodge(width = 0.5), size = 1.8) +
  facet_wrap(~ pairClass, scales = "free_x") +
  scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = "Switch rate") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# 5. orthogroups: non-independence and consistency (not a grouping unit)
# 5a. does clustering survive if each orthogroup counts once per block?
blk_og1 <- syn |> 
  filter(!is.na(blkID)) |> 
  group_by(pair, tissue, blkID, Orthogroup1) |> 
  summarise(switch = mean(switch) > 0.5, .groups = "drop") |> # one call per OG per block
  group_by(pair, tissue, blkID) |> 
  summarise(n = n(), sw = mean(switch), .groups = "drop") |> 
  filter(n >= min_blk) |> 
  left_join(select(baseline, pair, tissue, p0), by = c("pair", "tissue"))

blk_og1 |> 
  group_by(pair, tissue) |> 
  summarise(dispRatio_oneOG = disp_ratio(sw, n, first(p0)), .groups = "drop") |> 
  left_join(select(blk_summary, pair, tissue, dispRatio), by = c("pair", "tissue")) |> 
  print(n = Inf)
# clustering does not survive, dispRatio_oneOG is over 5 times higher in each pair
# not drived by repeated orthogroups?

# 5b. Consistency: an outgroup gene pair with two salmonid ohnologs
# do both ohnolog pairs switch together mor eoften than chance?
og_cons <- syn |> 
  filter(pairClass == "salmonid-outgroup") |> 
  group_by(pair, tissue, id2) |> 
  filter(n() == 2) |> 
  summarise(nSw = sum(switch), p = mean(switch), .groups = "drop")

og_cons |> 
  group_by(pair, tissue) |> 
  summarise(both = mean(nSw == 2),
            one = mean(nSw == 1),
            none = mean(nSw == 0),
            exp_both = mean(p)^2,
            .groups = "drop") |> 
  print(n = Inf)
# both >> exp_both -> the outgroup gene differs from both ohnolog copies
# change was likely on th eoutgroup branch or before ss4r

# 6. are the same blocks high-switching across tissues?

tissue_wide <- blk |> 
  select(pair, blkID, tissue, sw) |> 
  pivot_wider(names_from = tissue, values_from = sw)

tissue_wide |> 
  group_by(pair) |> 
  summarise(r_brain_liver = cor(brain, liver, use = "complete.obs"),
            r_gill_liver = cor(brain,liver, use = "complete.obs"),
            .groups = "drop")

ggplot(tissue_wide, aes(brain, liver)) +
  geom_abline(linetype = "dashed") +
  geom_point(alpha = 0.5, size = 1) +
  facet_wrap(~ pair) +
  labs(x = "Block switch rate, brain", y = "Block switch rate, liver") +
  theme_bw()
