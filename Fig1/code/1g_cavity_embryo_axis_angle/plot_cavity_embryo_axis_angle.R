library(ggplot2)
library(svglite)

df <- read.csv("cavity_vs_embryo_axis_angle_all.csv")
df <- df[df$status == "ok", ]
df$angle <- as.numeric(df$unsigned_pca_axis_angle_deg)

# exclude outlier 8cell_10 (60.61 deg, likely segmentation issue)
df <- df[df$sample_id != "260206_8cell_10", ]

n   <- nrow(df)
m   <- mean(df$angle)
sem <- sd(df$angle) / sqrt(n)

set.seed(7)
df$jitter <- runif(n, -0.12, 0.12)

p <- ggplot() +
  geom_col(aes(x = 0, y = m), width = 0.45,
           fill = "grey85", colour = "black", linewidth = 0.3) +
  geom_errorbar(aes(x = 0, ymin = m - sem, ymax = m + sem),
                width = 0.12, linewidth = 0.4, colour = "black") +
  geom_point(data = df, aes(x = jitter, y = angle),
             size = 1.2, shape = 16, colour = "black") +
  scale_y_continuous(breaks = seq(0, 30, 10),
                     expand = c(0, 0)) +
  scale_x_continuous(limits = c(-0.5, 0.5)) +
  labs(y = expression("Cavity–Embryo axis angle (°)"), x = NULL) +
  coord_cartesian(ylim = c(0, 36), clip = "off") +
  annotate("text", x = 0, y = -2.5,
           label = paste0("italic(n)", " == ", n),
           parse = TRUE, size = 8 / .pt, colour = "black") +
  theme_classic(base_size = 8, base_family = "Times New Roman") +
  theme(
    axis.text.x       = element_blank(),
    axis.ticks.x      = element_blank(),
    axis.line.x       = element_line(linewidth = 0.3),
    axis.line.y       = element_line(linewidth = 0.3),
    axis.ticks.y      = element_line(linewidth = 0.3),
    axis.ticks.length = unit(1, "mm"),
    axis.title.y      = element_text(size = 8, margin = margin(r = 4)),
    axis.text.y       = element_text(size = 8, colour = "black"),
    plot.margin       = margin(4, 4, 18, 2, "pt")
  )

w <- 27
h <- 40

ggsave("cavity_embryo_axis_angle.pdf", p, width = w, height = h, units = "mm", device = cairo_pdf)
ggsave("cavity_embryo_axis_angle.png", p, width = w, height = h, units = "mm", dpi = 600, bg = "white")
ggsave("cavity_embryo_axis_angle.jpg", p, width = w, height = h, units = "mm", dpi = 600, bg = "white")
ggsave("cavity_embryo_axis_angle.svg", p, width = w, height = h, units = "mm", device = svglite)

cat(paste0("Done. n=", n, ", mean=", round(m, 2), " deg, SEM=", round(sem, 2), " deg\n"))
