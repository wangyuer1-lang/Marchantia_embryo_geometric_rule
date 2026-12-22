suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2); library(svglite)
})

COL_EPI <- "#E69F00"; COL_HYP <- "#0072B2"

df <- read_csv("realwall_pairwise_angles_by_event.csv", show_col_types = FALSE) %>%
  filter(is.finite(angle_3rd_vs_1st), is.finite(angle_3rd_vs_2nd)) %>%
  mutate(grp = factor(ifelse(top_or_bottom == "top-derived", "Hypobasal", "Epibasal"),
                      levels = c("Epibasal", "Hypobasal")))

base_theme <- theme_classic(base_size = 8, base_family = "Times New Roman") +
  theme(
    axis.line   = element_line(linewidth = 0.3),
    axis.ticks  = element_line(linewidth = 0.3),
    axis.ticks.length = unit(1, "mm"),
    axis.text   = element_text(size = 8, colour = "black"),
    axis.title  = element_text(size = 8),
    legend.title = element_blank(),
    legend.text  = element_text(size = 8),
    legend.key.size = unit(3, "mm"),
    legend.position = c(0.99, 0.02),
    legend.justification = c(1, 0),
    legend.background = element_blank(),
    plot.margin = margin(4, 4, 2, 3, "pt")
  )

p <- ggplot(df, aes(angle_3rd_vs_1st, angle_3rd_vs_2nd, colour = grp)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_point(size = 1.1) +
  scale_colour_manual(values = c(Epibasal = COL_EPI, Hypobasal = COL_HYP)) +
  scale_x_continuous(breaks = seq(0, 90, 30)) +
  scale_y_continuous(breaks = seq(0, 90, 30)) +
  coord_cartesian(xlim = c(0, 92), ylim = c(0, 92), clip = "off") +
  labs(x = "Angle to first division plane (°)",
       y = "Angle to second division plane (°)") +
  base_theme

ggsave("third_vs_first_and_second_scatter.png", p, width = 80, height = 52, units = "mm", dpi = 600, bg = "white")
ggsave("third_vs_first_and_second_scatter.pdf", p, width = 80, height = 52, units = "mm", device = cairo_pdf)
ggsave("third_vs_first_and_second_scatter.svg", p, width = 80, height = 52, units = "mm", device = svglite)
cat("Done.\n")
