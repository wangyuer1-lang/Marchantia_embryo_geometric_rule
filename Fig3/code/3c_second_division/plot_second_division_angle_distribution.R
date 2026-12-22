suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2); library(svglite)
})

df <- read_csv("second_division_angles_by_sample.csv", show_col_types = FALSE)

long <- bind_rows(
  df %>% transmute(sample_id, embryo_stage, grp = "Hypobasal", angle = angle_top_second_vs_first_deg),
  df %>% transmute(sample_id, embryo_stage, grp = "Epibasal",  angle = angle_bottom_second_vs_first_deg)
) %>%
  filter(is.finite(angle)) %>%
  mutate(grp = factor(grp, levels = c("Epibasal", "Hypobasal")),
         stage = factor(embryo_stage, levels = c("4cell", "8cell"), labels = c("4-cell", "8-cell")),
         x = as.integer(grp))

COL_EPI <- "#E69F00"; COL_HYP <- "#0072B2"   # lineage colours (project convention)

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
  scale_x_continuous(breaks = c(1, 2), labels = c("Epibasal", "Hypobasal"), limits = c(0.4, 2.6)) +
  scale_y_continuous(breaks = seq(30, 90, 15)) +
  scale_colour_manual(values = c(Epibasal = COL_EPI, Hypobasal = COL_HYP), guide = "none") +
  scale_shape_manual(values = c("4-cell" = 16, "8-cell" = 17), name = "Embryo stage") +
  guides(shape = guide_legend(override.aes = list(colour = "grey25", size = 1.5))) +
  coord_cartesian(ylim = c(28, 98), clip = "off") +
  labs(x = NULL, y = "Angle to first\ndivision plane (°)") +
  base_theme

ggsave("second_division_angle_distribution.png", p, width = 80, height = 52, units = "mm", dpi = 600, bg = "white")
ggsave("second_division_angle_distribution.pdf", p, width = 80, height = 52, units = "mm", device = cairo_pdf)
ggsave("second_division_angle_distribution.svg", p, width = 80, height = 52, units = "mm", device = svglite)
cat("Done.\n")
