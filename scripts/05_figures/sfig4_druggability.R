#!/usr/bin/env Rscript
# sfig4_druggability.R — Supplementary Figure 4
# Druggability / repurposing detail for Tier-1+2 MR targets.
#
# Panels:
#   a : Open Targets tractability tier distribution (pie + labelled gene roster)
#   b : DrugBank hit table (heatmap-style — gene × drug class, cell=status)
#   c : Approved / investigational compound map (bar by gene with status colours)

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork)
})
setwd(Sys.getenv("DRUGMR_ROOT","/mnt/data3t/drugableMR"))
source("scripts/utils/save_fig_with_meta.R")

NC_THEME <- theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        axis.text  = element_text(size = 6), axis.title = element_text(size = 7),
        legend.text  = element_text(size = 6), legend.title = element_text(size = 6),
        legend.key.size = unit(0.25, "cm"), legend.margin = margin(0,0,0,0),
        plot.title = element_text(size = 8, face = "bold"),
        plot.tag = element_text(size = 9, face = "bold"),
        strip.background = element_blank(), strip.text = element_text(size = 7),
        plot.margin = margin(1,2,1,2,"mm"))

TIER1 <- c("AGER","HLA-E","FKBPL","CHMP1A","MESD","RBP7")
TIER2 <- c("HLA-DRB5","ALDH2")
ALL8  <- c(TIER1, TIER2)

drug <- fread("results/tables/tier1_drug_annotation.tsv")
hits <- fread("results/tables/tier1_drugbank_hits.tsv")
setnames(drug, "gene_symbol", "gene")

# ================= PANEL a — Tractability tier summary =================
tier_tbl <- drug[gene %in% ALL8, .(gene, ot_tier, modalities, clinical_known)]
tier_tbl[, ot_tier := factor(as.character(ot_tier), levels = c("1","2","3"))]
tier_counts <- tier_tbl[, .N, by = ot_tier]
tier_counts[, label := sprintf("Tier %s (n=%d)", ot_tier, N)]
tier_counts[, label := factor(label, levels = label)]
# Labelled gene roster per tier
gene_roster <- tier_tbl[, .(genes = paste(sort(gene), collapse = ", ")), by = ot_tier]

pA <- ggplot(tier_counts, aes(x = "", y = N, fill = label)) +
  geom_col(width = 1, colour = "grey25", linewidth = 0.3) +
  coord_polar(theta = "y", start = 0) +
  geom_text(aes(label = sprintf("Tier %s\nn=%d", ot_tier, N)),
            position = position_stack(vjust = 0.5),
            size = 2.3, fontface = "bold", lineheight = 0.85) +
  scale_fill_manual(values = c("Tier 1 (n=1)" = "#BC3C29",
                               "Tier 2 (n=5)" = "#E18727",
                               "Tier 3 (n=1)" = "#0072B5"),
                    name = "Open Targets\ntractability") +
  labs(title = "OT tractability tier distribution (n=8 Tier-1+2)") +
  theme_void(base_size = 7, base_family = "Helvetica") +
  theme(plot.title = element_text(size = 8, face = "bold", hjust = 0.5),
        legend.text = element_text(size = 6), legend.title = element_text(size = 6),
        legend.key.size = unit(0.25, "cm"))

# ================= PANEL b — Modality × gene grid =================
# Parse modalities (comma-separated in file)
mod_long <- tier_tbl[, .(gene, ot_tier, mod = strsplit(modalities, ",")), by = 1:nrow(tier_tbl)]
mod_long <- mod_long[, .(modality = trimws(unlist(mod))), by = .(gene, ot_tier)]
mod_long <- unique(mod_long[modality != ""])
mod_long[, present := 1L]
all_mods <- c("SM","AB","OC","PM","EZ")
grid <- CJ(gene = ALL8, modality = all_mods)
grid <- merge(grid, mod_long[, .(gene, modality, present, ot_tier)],
              by = c("gene","modality"), all.x = TRUE)
grid[is.na(present), present := 0L]
grid[, gene := factor(gene, levels = ALL8)]
mod_label <- c(SM = "Small\nmolecule",
               AB = "Antibody /\nbiologic",
               OC = "Other\nmodality",
               PM = "PROTAC",
               EZ = "Enzyme")
grid[, modality := factor(modality, levels = all_mods,
                          labels = mod_label[all_mods])]

pB <- ggplot(grid, aes(x = modality, y = gene, fill = factor(present))) +
  geom_tile(colour = "grey75", linewidth = 0.3) +
  geom_text(data = grid[present == 1],
            aes(label = "\u2713"), size = 2.8, colour = "white", fontface = "bold") +
  scale_fill_manual(values = c(`0` = "white", `1` = "#0072B5"), guide = "none") +
  labs(x = NULL, y = NULL,
       title = "Druggable modality coverage (Open Targets)") +
  NC_THEME +
  theme(axis.text.x = element_text(face = "bold", size = 6, lineheight = 0.85),
        axis.text.y = element_text(face = "bold"),
        axis.line = element_blank(), axis.ticks = element_blank(),
        panel.grid = element_blank())

# ================= PANEL c — DrugBank compound hits =================
cat("DrugBank hit columns: ", paste(names(hits), collapse=", "), "\n")
# Real cols: matched_gene, role, drugbank_id, drug_name, drug_type, fda_status,
#           action, match, pubchem_cid, target_uniprot, target_gene_raw
setnames(hits, "matched_gene", "gene", skip_absent = TRUE)
hits_sub <- hits[gene %in% ALL8]
hits_sub[, status_cat := fcase(
  grepl("approved", fda_status, ignore.case=TRUE) & !grepl("withdrawn", fda_status, ignore.case=TRUE), "approved",
  grepl("invest|phase",  fda_status, ignore.case=TRUE), "investigational",
  grepl("experim|nutraceutical", fda_status, ignore.case=TRUE), "experimental",
  grepl("vet|withdrawn", fda_status, ignore.case=TRUE), "withdrawn/other",
  default = "listed")]
hits_sub[, status_cat := factor(status_cat,
                                  levels = c("approved","investigational","experimental",
                                             "listed","withdrawn/other"))]
drug_col <- "drug_name"
count_tbl <- hits_sub[, .N, by = .(gene, status_cat)]
# Include all 8 genes even those with 0 compounds so the bar chart is comprehensive
all_genes_empty <- data.table(gene = setdiff(ALL8, unique(count_tbl$gene)),
                               status_cat = factor("listed",
                                                    levels = levels(count_tbl$status_cat)),
                               N = 0)
count_tbl <- rbind(count_tbl, all_genes_empty)
count_tbl[, gene := factor(gene, levels = ALL8)]
pC_bar <- ggplot(count_tbl, aes(x = gene, y = N, fill = status_cat)) +
  geom_col(colour = "grey30", linewidth = 0.2) +
  geom_text(aes(label = N), position = position_stack(vjust = 0.5),
            size = 2, colour = "white", fontface = "bold") +
  scale_fill_manual(values = c("approved" = "#BC3C29",
                               "investigational" = "#E18727",
                               "experimental" = "#7E6148",
                               "listed" = "#4DBBD5",
                               "withdrawn/other" = "grey60"),
                    name = "DrugBank\nstatus") +
  labs(x = NULL, y = "# DrugBank compounds",
       title = "DrugBank compound hits per target") +
  NC_THEME +
  theme(axis.text.x = element_text(face = "bold", angle = 35, hjust = 1),
        legend.position = "right")

# Table panel — list of named compounds for 3 most druggable (AGER, HLA-E proxy, ALDH2)
named <- hits_sub[status_cat %in% c("approved","investigational"),
                   .(compound = get(drug_col), gene, status = status_cat)]
named <- unique(named)
# Short list, NC-legend-friendly
named_agg <- named[, .(compounds = paste(sprintf("%s (%s)", compound, status), collapse = "; ")),
                    by = gene]
named_agg[, gene := factor(gene, levels = ALL8)]
named_agg <- named_agg[order(gene)]

pC_tab <- ggplot(named_agg, aes(x = 0, y = gene)) +
  geom_text(aes(label = compounds), hjust = 0, size = 1.9, lineheight = 0.9) +
  coord_cartesian(xlim = c(0, 1), clip = "off") +
  labs(x = NULL, y = NULL, title = "Named approved / investigational compounds") +
  NC_THEME +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.line.x = element_blank(),
        axis.text.y = element_text(face = "bold"))

# ---- assemble ----
sfig4 <- (pA + pB + plot_layout(widths = c(0.9, 1.2))) /
         (pC_bar + pC_tab + plot_layout(widths = c(1, 1.6))) +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = list(c("a","b","c","c")),
                  theme = theme(plot.tag = element_text(size = 9, face = "bold")))

meta <- list(
  title = "Supplementary Figure 4. Druggability and repurposing detail for Tier-1+2 MR targets.",
  panels = list(
    a = "Open Targets tractability tier distribution (n=8)",
    b = "Modality coverage (SM/AB/OC/PM/EZ) × gene",
    c = "DrugBank — compound count per gene by status + named approved/investigational drugs"),
  tractability_roster = as.list(setNames(gene_roster$genes, paste0("tier_", gene_roster$ot_tier))),
  source_script = "scripts/05_figures/sfig4_druggability.R",
  source_data = list(
    panelA = "results/tables/tier1_drug_annotation.tsv",
    panelB = "results/tables/tier1_drug_annotation.tsv",
    panelC = "results/tables/tier1_drugbank_hits.tsv")
)

save_fig_with_meta(sfig4,
                   "results/figures/SFig4_druggability",
                   width_cm = 18, height_cm = 13,
                   meta = meta, base_size = 7)
cat("Saved SFig4_druggability.{pdf,png,meta.json}\n")
