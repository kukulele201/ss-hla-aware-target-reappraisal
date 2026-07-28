suppressPackageStartupMessages({
  library(ggplot2)
  library(jsonlite)
})

save_fig_with_meta <- function(plot,
                               out_base,
                               width_cm    = 8,
                               height_cm   = 6,
                               dpi         = 300,
                               meta        = list(),
                               font_family = "Helvetica",
                               base_size   = 7,
                               apply_default_theme = FALSE) {
  # apply_default_theme = FALSE (default) assumes the caller has already
  # set a theme via theme_set() or + theme(...) in the plot chain. Setting
  # it to TRUE re-applies theme_classic()+NC tweaks, which REPLACES any
  # caller customizations (e.g. axis.text.x angle). Historical bug: this
  # default was TRUE, silently erasing axis-rotation settings downstream.
  stopifnot(is.character(out_base), length(out_base) == 1, nchar(out_base) > 0)
  dir.create(dirname(out_base), recursive = TRUE, showWarnings = FALSE)

  if (isTRUE(apply_default_theme) &&
      (inherits(plot, "ggplot") || inherits(plot, "gg"))) {
    theme_nc <- theme_classic(base_size = base_size, base_family = font_family) +
      theme(
        axis.line        = element_line(linewidth = 0.3),
        axis.ticks       = element_line(linewidth = 0.3),
        axis.title       = element_text(size = base_size + 1),
        legend.text      = element_text(size = base_size),
        legend.title     = element_text(size = base_size),
        legend.key.size  = unit(0.3, "cm"),
        plot.margin      = margin(2, 2, 2, 2, "mm"),
        strip.background = element_blank(),
        strip.text       = element_text(size = base_size + 1)
      )
    plot <- plot + theme_nc
  }

  pdf_path <- paste0(out_base, ".pdf")
  png_path <- paste0(out_base, ".png")
  meta_path <- paste0(out_base, ".meta.json")

  ggsave(pdf_path, plot, width = width_cm, height = height_cm, units = "cm",
         device = cairo_pdf, limitsize = FALSE)
  ggsave(png_path, plot, width = width_cm, height = height_cm, units = "cm",
         dpi = dpi, limitsize = FALSE)

  sys_meta <- list(
    saved_at     = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    width_cm     = width_cm,
    height_cm    = height_cm,
    dpi          = dpi,
    pdf_path     = pdf_path,
    png_path     = png_path,
    r_version    = R.version.string,
    ggplot2_version = as.character(packageVersion("ggplot2"))
  )
  full_meta <- utils::modifyList(sys_meta, as.list(meta))
  write_json(full_meta, meta_path, pretty = TRUE, auto_unbox = TRUE, na = "null")

  invisible(list(pdf = pdf_path, png = png_path, meta = meta_path))
}
