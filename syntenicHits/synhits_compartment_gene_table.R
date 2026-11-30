library(tidyverse)
library(data.table)

species_names <- tribble(
  ~spc,   ~common_name,         ~scientific,            ~genespace_id,
  "Salp", "Arctic Char",        "Salvelinus alpinus",   "Salvelinus_alpinus_Arthur.pep",
  "Omyk", "Rainbow Trout",      "Oncorhynchus mykiss",  "Oncorhynchus_mykiss.USDA_OmykA_1.1.pep",
  "Ssal", "Atlantic Salmon",    "Salmo salar",          "Salmo_salar.Ssal_v3.1.pep",
  "Tthy", "European Grayling",  "Thymallus thymallus",  "Thymallus_thymallus.Garry.pep",
  "Eluc", "Northern Pike",      "Esox lucius",          "Esox_lucius.fEsoLuc1.pri.pep",
  "Upyg", "Eastern Mudminnow",  "Umbra pygmaea",        "GCA_040894045.1_UPYG_1.0.pep"
)
spc_order <- c("Salp", "Omyk", "Ssal", "Tthy", "Eluc", "Upyg")
lookup    <- setNames(species_names$spc, species_names$genespace_id)

strip_v <- function(x) sub("\\.[0-9]+$", "", x)

synhits_pairs <- rbindlist(lapply(list.files(file.path("syntenicHits"),
                                             "synHits.txt.gz$", full.names = TRUE), fread), fill = TRUE)
synhits_pairs <- synhits_pairs[genome1 != genome2]
synhits_pairs[, .N, by = .(genome1, genome2)]

synhits_pairs <- synhits_pairs %>%
  mutate(genome1 = factor(lookup[genome1], levels = spc_order),
         genome2 = factor(lookup[genome2], levels = spc_order))

unique(c(as.character(synhits_pairs$genome1), as.character(synhits_pairs$genome2)))
synhits_pairs[, .N, by = .(genome1, genome2)]

genes_compartment_tissue_list <- list.files("all_duplicates_with_compartments/", pattern = "_genes_wTSS_compartment_.*\\.tsv*", full.names = TRUE)
genes_compartment_tissue <- rbindlist(lapply(genes_compartment_tissue_list, function(f) {
  d <- fread(f)
  d[, tissue := sub(".*_compartment_(.*)\\.tsv$", "\\1", basename(f))]
}), use.names = TRUE)
genes_compartment_tissue <- genes_compartment_tissue |> 
  filter(!is.na(compartment))
genes_compartment_tissue[, .N, by = .(spc, tissue)]

comb <- fread("syntenicHits/combBed.txt", sep = "\t") |>
  mutate(genome = lookup[genome], id = strip_v(id)) |>
  select(genome, id, arrayID)

synhits_pairs[, `:=`(id1 = strip_v(id1), id2 = strip_v(id2))]

setDT(synhits_pairs)
rm(list = intersect(c("..c1", "..c2"), ls()))

swap <- as.integer(synhits_pairs$genome1) > as.integer(synhits_pairs$genome2)
c1 <- grep("1$", names(synhits_pairs), value = TRUE)
c1 <- c1[sub("1$", "2", c1) %in% names(synhits_pairs)]
c2 <- sub("1$", "2", c1)

tmp  <- synhits_pairs[swap, .SD, .SDcols = c1]
synhits_pairs[swap, (c1) := synhits_pairs[swap, .SD, .SDcols = c2]]
synhits_pairs[swap, (c2) := tmp]

synhits_pairs[as.integer(genome1) > as.integer(genome2), .N]   # should be 0
synhits_pairs[, .N, by = .(genome1, genome2)][order(genome1, genome2)]   # 15 rows

genes <- genes_compartment_tissue |> 
  rename(genome = spc, id = gene_id) |> 
  mutate(id = strip_v(id)) |>
  left_join(comb, by = c("genome", "id")) |> 
  select(-BeforeSS4R, -AfterSS4R, -SS4R, -Tip, -Outgroup, -seqname, -start, -end, -chrom, -tss_start,-tss_end, -strand, -busco_gene) |> 
  mutate(genome = as.character(genome))

genes |>
  group_by(genome, id, tissue) |>
  filter(n() > 1) |>
  summarise(across(everything(), n_distinct), .groups = "drop") |>
  select(where(~ !is.numeric(.x) || any(.x > 1))) |>
  summarise(across(where(is.numeric), ~ sum(.x > 1)))

# keep one row per gene × tissue
genes <- genes |>
  group_by(genome, id, tissue) |>
  slice_max(abs(E1), n = 1, with_ties = FALSE) |>
  ungroup()

stopifnot(nrow(count(genes, genome, id, tissue) |> filter(n > 1)) == 0)

g <- genes %>% select(genome, id, tissue, Orthogroup, HOG, Type, arrayID, E1, E2, E3, compartment)

final <- synhits_pairs %>%
  select(genome1, id1, chr1, start1, end1, genome2, id2, chr2, start2, end2,
         blkID, regID, isAnchor, isArrayRep1, isArrayRep2, sameOG, bitScore) %>%
  inner_join(rename_with(g, ~paste0(.x, "1"), -tissue),
             by = c("genome1", "id1"), relationship = "many-to-many") %>%
  inner_join(rename_with(g, ~paste0(.x, "2"), -tissue),
             by = c("genome2", "id2", "tissue")) %>%
  mutate(sameComp = compartment1 == compartment2)

final <- final |>
  mutate(pair = factor(paste(genome1, genome2, sep = "-"),
                       levels = combn(spc_order, 2, paste, collapse = "-")))

final <- final |>
  rename(E1_g1 = E11, E2_g1 = E21, E3_g1 = E31,
         E1_g2 = E12, E2_g2 = E22, E3_g2 = E32) |>
  mutate(tissue  = factor(tissue),
         sameOG  = Orthogroup1 == Orthogroup2,      # from allDup, replaces GENESPACE sameOG
         sameHOG = HOG1 == HOG2)

final <- final |> distinct()                
stopifnot(!anyNA(final$pair))                  
final |> count(pair, tissue)                   
write_tsv(final, file = "syntenicHits/final_gene_table_synteny.tsv")

raw <- synhits_pairs |> 
  as_tibble() |> 
  mutate(genome1 = as.character(genome1), genome2 = as.character(genome2)) |> 
  distinct(genome1, genome2, id1, id2) |> 
  count(genome1, genome2, name = "nSyn")
fin <- final |> 
  mutate(genome1 = as.character(genome1), genome2 = as.character(genome2)) |> 
  distinct(genome1, genome2, tissue, id1, id2) |> 
  count(genome1, genome2, tissue, name = "nFinal")
left_join(fin, raw, by = c("genome1", "genome2"), relationship = "many-to-one") |> 
  mutate(kept = nFinal/nSyn) |> 
  arrange(genome1, genome2, tissue)

genes |> group_by(genome, tissue) |>
  summarise(inSyn = mean(id %in% c(final$id1, final$id2)), .groups = "drop")
# % of genes in each spc x tissue that are in synteny


