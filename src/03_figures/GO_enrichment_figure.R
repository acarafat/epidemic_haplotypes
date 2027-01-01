# GO overrepresentation figure (Figure S14), vector PDF.
# Based on input_prep.R, "# 2 Feb 2022" section.
# install.packages(c("ggplot2", "patchwork"))
library(ggplot2)
library(patchwork)

base   <- "data/gwas"
go_dir <- file.path(base, "GO")
out    <- "Results/GO_enrichment_figure.pdf"

# WARNING: "species.tsv" reproduces the published figure, whose Dominant panel is
# a copy of the B. canariense panel (input_prep.R overwrote dom with species.tsv).
# Rerun PANTHER on the dominant genes and put the new file name here.
# The existing dominant.tsv looks like an incomplete run.
dominant_file <- "species.tsv"

font <- "sans"   # e.g. "Arial" on a Mac

read_go <- function(f) {
  x <- read.csv(file.path(go_dir, f), sep = "\t")
  # PANTHER writes "> 100" for very large values; drawn at 100
  x$fold_enrichment <- as.numeric(gsub("[> ]", "", x$fold_enrichment))
  x
}
tabs <- lapply(c(dominant_file, "epidemic.tsv", "species.tsv", "all1.tsv", "I3.tsv", "R3.tsv"), read_go)
titles <- list("Dominant", "Epidemic", expression(italic("B. canariense")),
               "K1_R1_I1_G1", "K1_R1_I3_G1", "K1_R3_I1_G1")

# One color scale and one size scale for all panels, so the legend fits every panel
p_max <- max(sapply(tabs, function(x) max(x$p.value)))
g_max <- max(sapply(tabs, function(x) max(x$X.Genes)))

panel <- function(x, title) {
  ggplot(x, aes(fold_enrichment, reorder(GO_biological_processes, fold_enrichment))) +
    geom_point(aes(size = X.Genes, color = p.value)) +
    coord_cartesian(clip = "off") +
    scale_color_continuous(limits = c(0, p_max), name = "p-value") +
    scale_size_continuous(limits = c(1, g_max), range = c(1.3, 4.5),
                          breaks = c(100, 1000, 4000), name = "Reference genes\nin GO term") +
    scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0.1, 0.06))) +
    scale_y_discrete(expand = expansion(add = c(0.8, 0.6))) +
    labs(x = "Fold enrichment", y = NULL, title = title) +
    theme_gray(base_size = 7, base_family = font) +
    theme(plot.title = element_text(size = 8),
          axis.text = element_text(size = 6, color = "black"))
}

fig <- wrap_plots(Map(panel, tabs, titles), ncol = 2) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.key.height = unit(3, "mm"),
        legend.key.width = unit(6, "mm"), legend.title = element_text(size = 7),
        legend.text = element_text(size = 6))

# If cairo_pdf fails on a Mac, install XQuartz or remove the device argument
ggsave(out, fig, width = 7.2, height = 7, device = cairo_pdf)

