suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2); library(svglite)
})

# ---- data (long-axis / longest-chord method, Hypobasal vs Epibasal) ----
d <- read_csv("endcap_radius_longaxis_per_embryo.csv", show_col_types = FALSE) %>%
  mutate(stage = factor(stage,
                        levels = c("2cell", "4cell", "8cell"),
                        labels = c("2-cell", "4-cell", "8-cell")))

COL_EPI <- "#E69F00"   # Epibasal (tapered)
COL_HYP <- "#0072B2"   # Hypobasal (rounded)
end_lvls <- c("Epibasal", "Hypobasal")

fmt_stars <- function(p) ifelse(p < 0.001, "***",
                          ifelse(p < 0.01, "**",
                          ifelse(p < 0.05, "*", "ns")))

base_theme <- theme_classic(base_size = 8, base_family = "Times New Roman") +
  theme(
    strip.background = element_blank(),
    strip.text       = element_text(size = 8, face = "bold"),
    axis.line        = element_line(linewidth = 0.3),
    axis.ticks       = element_line(linewidth = 0.3),
    axis.ticks.length= unit(1, "mm"),
    axis.text        = element_text(size = 8, colour = "black"),
    axis.title       = element_text(size = 8),
    legend.position  = "none"
  )

## =====================================================================
## Figure 1 : paired plot  (Epibasal vs Hypobasal, per stage)
## =====================================================================
long <- d %>%
  select(stage, embryo, R_epibasal, R_hypobasal) %>%
  pivot_longer(c(R_epibasal, R_hypobasal), names_to = "end", values_to = "radius") %>%
  mutate(end = factor(end, levels = c("R_epibasal", "R_hypobasal"), labels = end_lvls))

seg <- d %>%
  transmute(stage, embryo,
            x1 = factor("Epibasal",  levels = end_lvls),
            x2 = factor("Hypobasal", levels = end_lvls),
            y1 = R_epibasal, y2 = R_hypobasal)

stats <- d %>%
  group_by(stage) %>%
  summarise(
    p    = suppressWarnings(wilcox.test(R_hypobasal, R_epibasal, paired = TRUE)$p.value),
    ymax = max(c(R_hypobasal, R_epibasal), na.rm = TRUE),
    n    = n(), .groups = "drop") %>%
  mutate(stars = fmt_stars(p),
         bar_y = ymax * 1.06, star_y = ymax * 1.10,
         n_label = paste0("italic(n)==", n))

p_pair <- ggplot() +
  geom_segment(data = seg, aes(x = x1, xend = x2, y = y1, yend = y2, group = embryo),
               colour = "grey78", alpha = 0.45, linewidth = 0.25) +
  geom_boxplot(data = long, aes(end, radius), width = 0.22, outlier.shape = NA,
               fill = NA, colour = "black", linewidth = 0.3) +
  geom_point(data = long %>% filter(end == "Epibasal"),  aes(end, radius),
             colour = COL_EPI, size = 0.6) +
  geom_point(data = long %>% filter(end == "Hypobasal"), aes(end, radius),
             colour = COL_HYP, size = 0.6) +
  geom_segment(data = stats, aes(x = 1, xend = 2, y = bar_y, yend = bar_y), linewidth = 0.3) +
  geom_segment(data = stats, aes(x = 1, xend = 1, y = bar_y - ymax*0.015, yend = bar_y), linewidth = 0.3) +
  geom_segment(data = stats, aes(x = 2, xend = 2, y = bar_y - ymax*0.015, yend = bar_y), linewidth = 0.3) +
  geom_text(data = stats, aes(x = 1.5, y = star_y, label = stars),
            size = 8/.pt, family = "Times New Roman") +
  geom_text(data = stats, aes(x = 0.55, y = ymax*1.16, label = n_label),
            parse = TRUE, size = 8/.pt, family = "Times New Roman", hjust = 0, colour = "grey30") +
  facet_wrap(~stage, nrow = 1) +
  labs(x = NULL, y = "End-cap radius (µm)") +
  base_theme + theme(plot.margin = margin(4, 4, 4, 8, "pt"))

ggsave("endcap_radius_paired_final.png", p_pair, width = 98, height = 47.5, units = "mm", dpi = 600, bg = "white")
ggsave("endcap_radius_paired_final.pdf", p_pair, width = 98, height = 47.5, units = "mm", device = cairo_pdf)
ggsave("endcap_radius_paired_final.svg", p_pair, width = 98, height = 47.5, units = "mm", device = svglite)

## =====================================================================
## Figure 2 : asymmetry index  AI = (Hyp - Epi)/(Hyp + Epi)  across stages
## =====================================================================
ai <- d %>% mutate(AI = (R_hypobasal - R_epibasal) / (R_hypobasal + R_epibasal))
ai_n <- ai %>% group_by(stage) %>% summarise(n = n(), .groups = "drop")

# pairwise Mann-Whitney with Holm correction
g <- split(ai$AI, ai$stage)
pw_raw <- c(wilcox.test(g[["2-cell"]], g[["4-cell"]])$p.value,
            wilcox.test(g[["4-cell"]], g[["8-cell"]])$p.value,
            wilcox.test(g[["2-cell"]], g[["8-cell"]])$p.value)
pw_adj <- p.adjust(pw_raw, method = "holm")
ymax <- max(ai$AI)
brk <- data.frame(
  x1    = c(1, 2, 1),
  x2    = c(2, 3, 3),
  y     = c(ymax * 1.08, ymax * 1.08, ymax * 1.22),
  label = fmt_stars(pw_adj),
  xm    = c(1.5, 2.5, 2.0))
tick <- ymax * 0.02

p_ai <- ggplot(ai, aes(stage, AI)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey70") +
  geom_boxplot(width = 0.45, outlier.shape = NA, fill = NA, colour = "black", linewidth = 0.3) +
  geom_jitter(width = 0.12, height = 0, size = 0.6, colour = "grey25") +
  geom_segment(data = brk, aes(x = x1, xend = x2, y = y, yend = y), linewidth = 0.3, inherit.aes = FALSE) +
  geom_segment(data = brk, aes(x = x1, xend = x1, y = y - tick, yend = y), linewidth = 0.3, inherit.aes = FALSE) +
  geom_segment(data = brk, aes(x = x2, xend = x2, y = y - tick, yend = y), linewidth = 0.3, inherit.aes = FALSE) +
  geom_text(data = brk, aes(x = xm, y = y + tick*1.2, label = label),
            inherit.aes = FALSE, size = 8/.pt, family = "Times New Roman",
            vjust = ifelse(brk$label == "ns", 0, 0.4)) +
  scale_y_continuous(breaks = seq(0, 0.6, 0.2)) +
  coord_cartesian(ylim = c(0, ymax * 1.30), clip = "off") +
  labs(x = NULL, y = "Radius asymmetry index\n(Hyp − Epi)/(Hyp + Epi)") +
  base_theme + theme(plot.margin = margin(6, 4, 4, 8, "pt"))

ggsave("endcap_radius_AI_final.png", p_ai, width = 57.5, height = 47.5, units = "mm", dpi = 600, bg = "white")
ggsave("endcap_radius_AI_final.pdf", p_ai, width = 57.5, height = 47.5, units = "mm", device = cairo_pdf)
ggsave("endcap_radius_AI_final.svg", p_ai, width = 57.5, height = 47.5, units = "mm", device = svglite)

cat(sprintf("pairwise AI (Holm): 2v4=%.3g %s | 4v8=%.3g %s | 2v8=%.3g %s\n",
            pw_adj[1], fmt_stars(pw_adj[1]), pw_adj[2], fmt_stars(pw_adj[2]),
            pw_adj[3], fmt_stars(pw_adj[3])))

cat("Done.\n")
for (s in levels(d$stage)) {
  sub <- d %>% filter(stage == s)
  cat(sprintf("  %s: n=%d  Hyp=%.2f  Epi=%.2f  p=%.2g\n",
              s, nrow(sub), mean(sub$R_hypobasal), mean(sub$R_epibasal),
              wilcox.test(sub$R_hypobasal, sub$R_epibasal, paired = TRUE)$p.value))
}
