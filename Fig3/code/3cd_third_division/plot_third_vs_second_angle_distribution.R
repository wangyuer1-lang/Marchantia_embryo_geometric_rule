suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2); library(svglite)
})

COL_EPI <- "#E69F00"; COL_HYP <- "#0072B2"

df <- read_csv("third_vs_second_division_angles_by_event.csv", show_col_types = FALSE) %>%
  filter(is.finite(angle_third_vs_second_deg)) %>%
  mutate(grp = factor(ifelse(top_or_bottom == "top-derived", "Hypobasal", "Epibasal"),
                      levels = c("Epibasal", "Hypobasal")),
         angle = angle_third_vs_second_deg, x = as.integer(grp))

base_theme <- theme_classic(base_size = 8, base_family = "Times New Roman") +
  theme(
    legend.position = "none",
    axis.line   = element_line(linewidth = 0.3),
    axis.ticks  = element_line(linewidth = 0.3),
    axis.ticks.length = unit(1, "mm"),
    axis.text   = element_text(size = 8, colour = "black"),
    axis.title  = element_text(size = 8),
    plot.margin = margin(4, 4, 2, 3, "pt")
  )

p <- ggplot(df, aes(x, angle)) +
  geom_violin(aes(group = grp), fill = "grey85", colour = "grey45", linewidth = 0.25,
              width = 0.7, scale = "width") +
  geom_boxplot(aes(group = grp), width = 0.14, outlier.shape = NA,
               fill = "white", colour = "black", linewidth = 0.3) +
  geom_point(aes(colour = grp),
             position = position_jitter(width = 0.13, height = 0, seed = 1), size = 0.9) +
  scale_colour_manual(values = c(Epibasal = COL_EPI, Hypobasal = COL_HYP), guide = "none") +
  scale_x_continuous(breaks = c(1, 2), labels = c("Epibasal", "Hypobasal"), limits = c(0.4, 2.6)) +
  scale_y_continuous(breaks = seq(30, 90, 15)) +
  coord_cartesian(ylim = c(30, 92), clip = "off") +
  labs(x = NULL, y = "Angle to second\ndivision plane (°)") +
  base_theme

ggsave("third_vs_second_angle_distribution.png", p, width = 80, height = 52, units = "mm", dpi = 600, bg = "white")
ggsave("third_vs_second_angle_distribution.pdf", p, width = 80, height = 52, units = "mm", device = cairo_pdf)
ggsave("third_vs_second_angle_distribution.svg", p, width = 80, height = 52, units = "mm", device = svglite)
cat("Done.\n")
