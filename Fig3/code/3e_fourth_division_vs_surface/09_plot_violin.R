# This is second_division_angle_analysis/plot_second_division_angle_distribution.R
# with ONLY the data, the group names, the colours and the output names changed.
# Angle plotted is angle_sealed_deg: the suspensor attachment face is excluded
# from the epidermal surface (10_seal_attachment_face.py). Marchantia is
# unaffected by that step, its values are identical to angle_deg.
# Every theme, geom, scale, coord and ggsave setting is left exactly as it is
# there, so the drawing is identical to the existing figures.
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2); library(svglite)
})

df <- read_csv("species_comparison_events.csv", show_col_types = FALSE)

long <- df %>%
  filter(is.finite(angle_sealed_deg)) %>%
  transmute(grp = species, outcome = outcome, angle = angle_sealed_deg) %>%
  mutate(grp = factor(grp, levels = c("Marchantia", "Arabidopsis")),
         stage = factor(outcome, levels = c("no inner cell", "inner cell formed")),
         x = as.integer(grp))

COL_MAR <- "#D9700E"; COL_ARA <- "#009E73"   # slide / fig3 species colours

base_theme <- theme_classic(base_size = 8, base_family = "Times New Roman") +
  theme(
    axis.line   = element_line(linewidth = 0.3),
    axis.ticks  = element_line(linewidth = 0.3),
    axis.ticks.length = unit(1, "mm"),
    axis.text   = element_text(size = 8, colour = "black"),
    axis.title  = element_text(size = 8),
    legend.title = element_text(size = 8),
    legend.text  = element_text(size = 8),
    legend.key.size = unit(3, "mm"),
    legend.position = c(0.99, 1.02), legend.justification = c(1, 1),
    legend.direction = "horizontal",
    legend.background = element_rect(fill = "white", colour = NA),
    legend.margin = margin(1, 1, 1, 1),
    plot.margin = margin(4, 4, 2, 3, "pt")
  )

p <- ggplot(long, aes(x, angle)) +
  geom_violin(aes(group = grp), fill = "grey85", colour = "grey45", linewidth = 0.25,
              width = 0.8, scale = "width") +
  geom_boxplot(aes(group = grp), width = 0.14, outlier.shape = NA,
               fill = "white", colour = "black", linewidth = 0.3) +
  geom_point(aes(colour = grp, shape = stage, group = stage),
             position = position_jitterdodge(jitter.width = 0.16, dodge.width = 0.55, seed = 1),
             size = 0.9) +
  scale_x_continuous(breaks = c(1, 2), labels = c("Marchantia", "Arabidopsis"), limits = c(0.4, 2.6)) +
  scale_y_continuous(breaks = seq(0, 90, 15)) +
  scale_colour_manual(values = c(Marchantia = COL_MAR, Arabidopsis = COL_ARA), guide = "none") +
  scale_shape_manual(values = c("no inner cell" = 16, "inner cell formed" = 17), name = NULL) +
  guides(shape = guide_legend(override.aes = list(colour = "grey25", size = 1.5))) +
  coord_cartesian(ylim = c(-2, 98), clip = "off") +
  labs(x = NULL, y = "Angle to epidermal\nsurface (°)") +
  base_theme

ggsave("figures/fig7_violin_species.png", p, width = 80, height = 52, units = "mm", dpi = 600, bg = "white")
ggsave("figures/fig7_violin_species.pdf", p, width = 80, height = 52, units = "mm", device = cairo_pdf)
ggsave("figures/fig7_violin_species.svg", p, width = 80, height = 52, units = "mm", device = svglite)
cat("Done.\n")
