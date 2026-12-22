suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2)
  library(svglite); library(patchwork)
})

# unified with the radius figures
COL_EPI  <- "#E69F00"   # Epibasal  (orange)
COL_HYP  <- "#0072B2"   # Hypobasal (blue)
COL_GREY <- "grey25"

fmt_stars <- function(p) ifelse(p < 0.001, "***",
                          ifelse(p < 0.01, "**",
                          ifelse(p < 0.05, "*", "ns")))

base_theme <- theme_classic(base_size = 8, base_family = "Times New Roman") +
  theme(
    legend.position = "none",
    axis.line   = element_line(linewidth = 0.3),
    axis.ticks  = element_line(linewidth = 0.3),
    axis.ticks.length = unit(1, "mm"),
    axis.text   = element_text(size = 8, colour = "black"),
    axis.title.y = element_text(size = 8),
    axis.title.x = element_blank(),
    plot.title  = element_text(size = 8, face = "bold", hjust = 0.5, margin = margin(b = 1)),
    plot.margin = margin(3, 3, 2, 3, "pt")
  )

# ---------------- data (trusted lineage tables) ----------------
d1 <- read_csv("division1_cell_level_table.csv", show_col_types = FALSE)
d2 <- read_csv("division2_cell_level_pairs.csv", show_col_types = FALSE) %>%
  mutate(grp = ifelse(pair_level == "upper", "Hypobasal", "Epibasal"))
d3 <- read_csv("division3_cell_level_pairs.csv", show_col_types = FALSE) %>%
  mutate(grp = ifelse(grepl("upper", pair_level), "Hypobasal", "Epibasal"))

vol1 <- d1 %>% transmute(embryo = embryo_id, Epibasal = bottom_volume, Hypobasal = top_volume)
vol2 <- d2 %>% group_by(embryo = embryo_id, grp) %>%
  summarise(v = sum(cell_a_volume + cell_b_volume), .groups = "drop") %>%
  pivot_wider(names_from = grp, values_from = v)
vol3 <- d3 %>% group_by(embryo = embryo_id, grp) %>%
  summarise(v = sum(cell_a_volume + cell_b_volume), .groups = "drop") %>%
  pivot_wider(names_from = grp, values_from = v)

ai1 <- d1 %>% transmute(embryo = embryo_id, AI = AI)
ai2 <- d2 %>% group_by(embryo = embryo_id, grp) %>% summarise(AI = mean(AI), .groups = "drop") %>%
  pivot_wider(names_from = grp, values_from = AI)
ai3 <- d3 %>% group_by(embryo = embryo_id, grp) %>% summarise(AI = mean(AI), .groups = "drop") %>%
  pivot_wider(names_from = grp, values_from = AI)

to_long <- function(df) df %>% pivot_longer(c("Epibasal","Hypobasal"), names_to="grp", values_to="val")

# ---------------- panels (radius-style: boxplot + paired lines + coloured points + stars) ----------------
paired_panel <- function(wide, cols, ylab, xlab, ylim, ybreaks, xlabels) {
  long <- to_long(wide) %>% mutate(grp = factor(grp, levels = c("Epibasal","Hypobasal")))
  set.seed(1)
  long <- long %>% group_by(embryo) %>% mutate(xoff = runif(1, -0.07, 0.07)) %>% ungroup() %>%
    mutate(xn = as.integer(grp) + xoff)
  pval  <- wilcox.test(wide$Epibasal, wide$Hypobasal, paired = TRUE)$p.value
  stars <- fmt_stars(pval)
  rng <- diff(ylim); bar_y <- max(long$val) + rng * 0.06
  ggplot(long, aes(as.integer(grp), val)) +
    geom_line(aes(xn, group = embryo), colour = "grey80", linewidth = 0.2, alpha = 0.5) +
    geom_boxplot(aes(group = grp), width = 0.42, outlier.shape = NA,
                 fill = NA, colour = "black", linewidth = 0.3) +
    geom_point(aes(xn, colour = grp), size = 0.55) +
    annotate("segment", x = 1, xend = 2, y = bar_y, yend = bar_y, linewidth = 0.3) +
    annotate("segment", x = 1, xend = 1, y = bar_y - rng*0.012, yend = bar_y, linewidth = 0.3) +
    annotate("segment", x = 2, xend = 2, y = bar_y - rng*0.012, yend = bar_y, linewidth = 0.3) +
    annotate("text", x = 1.5, y = bar_y + rng*0.05, label = stars, size = 8/.pt,
             family = "Times New Roman", vjust = ifelse(stars == "ns", 0, 0.5)) +
    scale_x_continuous(breaks = c(1,2), labels = xlabels, limits = c(0.4, 2.6)) +
    scale_y_continuous(breaks = ybreaks) +
    scale_colour_manual(values = cols) +
    labs(title = xlab, x = NULL, y = ylab) + coord_cartesian(ylim = ylim, clip = "off") + base_theme
}

single_panel <- function(df, ylab, xlab, ylim, ybreaks) {
  set.seed(1)
  df <- df %>% mutate(xn = 1 + runif(n(), -0.07, 0.07))
  ggplot(df, aes(1, AI)) +
    geom_boxplot(aes(group = 1), width = 0.42, outlier.shape = NA,
                 fill = NA, colour = "black", linewidth = 0.3) +
    geom_point(aes(xn), colour = COL_GREY, size = 0.55) +
    scale_x_continuous(breaks = 1, labels = "", limits = c(0.4, 1.6)) +
    scale_y_continuous(breaks = ybreaks) +
    labs(title = xlab, x = NULL, y = ylab) + coord_cartesian(ylim = ylim, clip = "off") + base_theme
}

divlev <- c("1st division", "2nd division", "3rd division")
stagelev <- c("2-cell", "4-cell", "8-cell")
facet_theme <- base_theme +
  theme(strip.background = element_blank(),
        strip.text = element_text(size = 8, face = "bold"),
        panel.spacing = unit(2.5, "mm"))

# ---------------- Figure: domain volume (Epibasal vs Hypobasal), faceted ----------------
yv <- c(18, 47); bv <- seq(20, 45, 5); ylab_v <- expression(Volume~(10^3~mu*m^3))
voll <- bind_rows(vol1 %>% mutate(division = stagelev[1]),
                  vol2 %>% mutate(division = stagelev[2]),
                  vol3 %>% mutate(division = stagelev[3])) %>%
  mutate(division = factor(division, levels = stagelev),
         Epibasal = Epibasal / 1000, Hypobasal = Hypobasal / 1000)
voll_long <- voll %>% pivot_longer(c(Epibasal, Hypobasal), names_to = "grp", values_to = "val") %>%
  mutate(grp = factor(grp, levels = c("Epibasal","Hypobasal")), x = as.integer(grp))
seg_v <- voll %>% transmute(embryo, division, y1 = Epibasal, y2 = Hypobasal)
stat_v <- voll %>% group_by(division) %>%
  summarise(p = wilcox.test(Epibasal, Hypobasal, paired = TRUE)$p.value,
            ymax = max(c(Epibasal, Hypobasal)), .groups = "drop") %>%
  mutate(stars = fmt_stars(p), bar_y = 45, star_y = 45.6)

fig_vol <- ggplot(voll_long, aes(x, val)) +
  geom_violin(aes(group = grp), fill = "grey85", colour = "grey45", linewidth = 0.25,
              width = 0.62, scale = "width") +
  geom_segment(data = seg_v, aes(x = 1, xend = 2, y = y1, yend = y2, group = embryo),
               colour = "grey55", linewidth = 0.2, alpha = 0.5, inherit.aes = FALSE) +
  geom_boxplot(aes(group = grp), width = 0.14, outlier.shape = NA,
               fill = "white", colour = "black", linewidth = 0.3) +
  geom_point(aes(colour = grp), size = 0.5) +
  geom_segment(data = stat_v, aes(x = 1, xend = 2, y = bar_y, yend = bar_y),
               inherit.aes = FALSE, linewidth = 0.3) +
  geom_segment(data = stat_v, aes(x = 1, xend = 1, y = bar_y - 0.45, yend = bar_y),
               inherit.aes = FALSE, linewidth = 0.3) +
  geom_segment(data = stat_v, aes(x = 2, xend = 2, y = bar_y - 0.45, yend = bar_y),
               inherit.aes = FALSE, linewidth = 0.3) +
  geom_text(data = stat_v, aes(x = 1.5, y = star_y, label = stars), inherit.aes = FALSE,
            size = 8/.pt, family = "Times New Roman", vjust = 0) +
  facet_wrap(~division, nrow = 1) +
  scale_colour_manual(values = c(COL_EPI, COL_HYP)) +
  scale_x_continuous(breaks = c(1, 2), labels = c("Epibasal","Hypobasal"), limits = c(0.55, 2.45)) +
  scale_y_continuous(breaks = bv) + coord_cartesian(ylim = yv, clip = "off") +
  labs(x = NULL, y = ylab_v) + facet_theme
ggsave("domain_volume_violin.png", fig_vol, width = 98, height = 50, units = "mm", dpi = 600, bg = "white")
ggsave("domain_volume_violin.pdf", fig_vol, width = 98, height = 50, units = "mm", device = cairo_pdf)
ggsave("domain_volume_violin.svg", fig_vol, width = 98, height = 50, units = "mm", device = svglite)

# ---------------- Figure: volume asymmetry index (all sister pairs pooled per division) ----------------
ya <- c(0, 0.45); ba <- seq(0, 0.4, 0.1); ylab_a <- "Volume asymmetry index\n|V₁ − V₂| / (V₁ + V₂)"
ai_all <- bind_rows(
  d1 %>% transmute(division = divlev[1], AI = AI),
  d2 %>% transmute(division = divlev[2], AI = AI),
  d3 %>% transmute(division = divlev[3], AI = AI)) %>%
  mutate(division = factor(division, levels = divlev))

set.seed(1)
fig_ai <- ggplot(ai_all, aes(division, AI)) +
  geom_violin(fill = "grey85", colour = "grey45", linewidth = 0.25, width = 0.7, scale = "width") +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white", colour = "black", linewidth = 0.3) +
  geom_jitter(width = 0.08, height = 0, size = 0.45, colour = "grey30") +
  scale_x_discrete(labels = c("1st\ndivision","2nd\ndivision","3rd\ndivision")) +
  scale_y_continuous(breaks = ba) + coord_cartesian(ylim = ya, clip = "off") +
  labs(x = NULL, y = ylab_a) + base_theme
ggsave("volume_AI_violin.png", fig_ai, width = 57.5, height = 50, units = "mm", dpi = 600, bg = "white")
ggsave("volume_AI_violin.pdf", fig_ai, width = 57.5, height = 50, units = "mm", device = cairo_pdf)
ggsave("volume_AI_violin.svg", fig_ai, width = 57.5, height = 50, units = "mm", device = svglite)

cat("Done.\n")
