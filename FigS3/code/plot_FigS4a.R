suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2); library(svglite)
})

df <- read_csv("epi_hypo_second_plane_angles_by_sample.csv", show_col_types = FALSE) %>%
  filter(is.finite(angle_top_second_vs_bottom_second_deg)) %>%
  mutate(stage = factor(embryo_stage, levels = c("4cell", "8cell"),
                        labels = c("4-cell (left)", "8-cell (right)")),
         angle = angle_top_second_vs_bottom_second_deg)

base_theme <- theme_classic(base_size = 8, base_family = "Times New Roman") +
  theme(
    axis.line   = element_line(linewidth = 0.3),
    axis.ticks  = element_line(linewidth = 0.3),
    axis.ticks.length = unit(1, "mm"),
    axis.text   = element_text(size = 8, colour = "black"),
    axis.text.x = element_text(face = "italic"),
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

p <- ggplot(df, aes(x = 1, y = angle)) +
  geom_violin(aes(group = 1), fill = "grey85", colour = "grey45", linewidth = 0.25,
              width = 0.6, scale = "width") +
  geom_boxplot(aes(group = 1), width = 0.12, outlier.shape = NA,
               fill = "white", colour = "black", linewidth = 0.3) +
  geom_point(aes(fill = stage, group = stage), shape = 16, colour = "grey25",
             position = position_jitterdodge(jitter.width = 0.13, dodge.width = 0.5, seed = 1), size = 0.9) +
  guides(fill = "none") +
  annotate("text", x = 1, y = 99, label = "Embryo stage: 4-cell (left), 8-cell (right)",
           family = "Times New Roman", size = 8 / .pt) +
  scale_x_continuous(breaks = 1, labels = "Marchantia", limits = c(0.4, 1.6)) +
  scale_y_continuous(breaks = seq(0, 90, 15)) +
  coord_cartesian(ylim = c(0, 100), clip = "off") +
  labs(x = NULL, y = "Angle between the second-division planes\nof the epibasal and hypobasal cells (°)") +
  base_theme

ggsave("FigS4a_angle.png", p, width = 62, height = 58, units = "mm", dpi = 600, bg = "white")
ggsave("FigS4a_angle.pdf", p, width = 62, height = 58, units = "mm", device = cairo_pdf)
ggsave("FigS4a_angle.svg", p, width = 62, height = 58, units = "mm", device = svglite)
cat("Done.\n")
