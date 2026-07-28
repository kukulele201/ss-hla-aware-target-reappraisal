# _nc_palette.R  — project-wide palette + theme, sourced by all fig scripts
# Colors mapped consistently across Fig1-5 + SFig1-6.

# ---- Core NPG-inspired NC palette ----
PAL <- list(
  # Tier identity (consistent color per gene across all figures)
  tier1_FGF2   = "#E64B35",   # NPG red
  tier2_AKT3   = "#3C5488",   # NPG navy
  tier2_CXCL8  = "#00A087",   # NPG teal-green
  tier3_AGER   = "#8491B4",   # NPG grey-purple (HLA-caveated)
  # Evidence type
  positive_ctrl= "#4DBBD5",   # NPG light blue
  negative_ctrl= "#B09C85",   # NPG tan
  other        = "grey75",
  # Disease state
  normal         = "#bdbdbd",
  gingivitis     = "#F39B7F",  # NPG salmon
  periodontitis  = "#E64B35",  # NPG red
  # Omics layer
  pQTL         = "#E64B35",
  eQTL         = "#4DBBD5",
  bulk         = "#00A087",
  scRNA        = "#3C5488",
  # Coloc hypotheses
  PP_H4        = "#E64B35",
  PP_H3        = "#B09C85",
  PP_H1        = "grey85",
  # Generic diverging for heatmaps
  div_low      = "#3C5488",
  div_mid      = "grey95",
  div_high     = "#E64B35"
)

TIER_PAL <- c(FGF2 = PAL$tier1_FGF2, AKT3 = PAL$tier2_AKT3,
              CXCL8 = PAL$tier2_CXCL8, AGER = PAL$tier3_AGER)

PANEL_PAL <- c(`Tier-1`         = PAL$tier1_FGF2,
               `Tier-2`         = PAL$tier2_AKT3,
               `Tier-3 (HLA)`   = PAL$tier3_AGER,
               `Positive ctrl`  = PAL$positive_ctrl,
               `Negative ctrl`  = PAL$negative_ctrl,
               `Other`          = PAL$other)

DISEASE_PAL <- c(normal         = PAL$normal,
                 gingivitis     = PAL$gingivitis,
                 periodontitis  = PAL$periodontitis)

LAYER_PAL <- c(pQTL = PAL$pQTL, eQTL = PAL$eQTL,
               `Bulk tissue meta` = PAL$bulk,
               scRNA = PAL$scRNA)

# ---- Tightened NC theme override helpers ----
theme_nc_tight <- function(base_size = 7, family = "Helvetica") {
  ggplot2::theme_classic(base_size = base_size, base_family = family) +
  ggplot2::theme(
    axis.line        = ggplot2::element_line(linewidth = 0.3),
    axis.ticks       = ggplot2::element_line(linewidth = 0.3),
    axis.text        = ggplot2::element_text(size = base_size - 1, colour = "black"),
    axis.title       = ggplot2::element_text(size = base_size, colour = "black"),
    axis.title.x     = ggplot2::element_text(margin = ggplot2::margin(t = 1.5)),
    axis.title.y     = ggplot2::element_text(margin = ggplot2::margin(r = 1.5)),
    legend.text      = ggplot2::element_text(size = base_size - 1),
    legend.title     = ggplot2::element_text(size = base_size - 1),
    legend.key.size  = ggplot2::unit(0.28, "cm"),
    legend.margin    = ggplot2::margin(0, 0, 0, 0),
    legend.box.margin= ggplot2::margin(0, 0, 0, 0),
    plot.margin      = ggplot2::margin(1, 1, 1, 1, "mm"),
    plot.tag         = ggplot2::element_text(face = "bold", size = base_size + 2),
    strip.background = ggplot2::element_blank(),
    strip.text       = ggplot2::element_text(size = base_size, face = "bold"),
    panel.grid       = ggplot2::element_blank()
  )
}
