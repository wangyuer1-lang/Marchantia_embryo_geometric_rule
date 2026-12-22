# Windows R can inherit an unsupported C.UTF-8 locale and fall back to C.
# Use its UTF-8 locale so image devices can write into Japanese/Chinese paths.
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}

library(png)
library(grid)
library(ggplot2)
library(patchwork)
library(cowplot)
library(svglite)

# Match Arial metrics while assembling the legend on R's default PDF device.
pdfFonts(Arial = pdfFonts()$Helvetica)
pdf(file = NULL)  # layout metrics only; avoid creating an incidental Rplots.pdf

args <- commandArgs(trailingOnly = TRUE)
rdir <- if (length(args) >= 1) args[1] else file.path(getwd(), "data_for_R")
out_dir <- if (length(args) >= 2) args[2] else getwd()
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
ax <- read.csv(file.path(rdir, "axis_endpoints.csv"),
               colClasses = c(sample = "character"))
stopifnot(all(ax$coordinate_system == "cavity_centroid_xy_prime"))
# The Python step has already placed every pair on ONE calibrated physical canvas.
# Do not crop/recenter individual panels: (0,0) is the cavity centroid in all of them.
for (name in c("x_min_um", "x_max_um", "y_min_um", "y_max_um", "pixel_um")) {
  stopifnot(length(unique(ax[[name]])) == 1)
}
xlim <- c(ax$x_min_um[1], ax$x_max_um[1])
ylim <- c(ax$y_min_um[1], ax$y_max_um[1])
xbreaks <- seq(ceiling(xlim[1]/20)*20, floor(xlim[2]/20)*20, 20)
ybreaks <- seq(ceiling(ylim[1]/20)*20, floor(ylim[2]/20)*20, 20)
plots <- list()
for (i in seq_len(nrow(ax))) {
  r <- ax[i, ]
  img <- readPNG(file.path(rdir, paste0("mip_", r$sample, ".png")))
  stopifnot(ncol(img) == r$img_w_px, nrow(img) == r$img_h_px,
            abs(r$cav_x1_um-r$cav_x0_um) < 1e-7,
            abs(r$angle_3d_deg-r$angle_projected_deg) < 1e-6)
  g <- rasterGrob(img, width=unit(1,"npc"), height=unit(1,"npc"), interpolate=FALSE)
  # Endpoint coordinates are already X',Y' in micrometres (Y' up).
  seg_df <- data.frame(
    xstart=c(r$cav_x0_um,r$emb_x0_um), ystart=c(r$cav_y0_um,r$emb_y0_um),
    xend=c(r$cav_x1_um,r$emb_x1_um), yend=c(r$cav_y1_um,r$emb_y1_um),
    ltype=c("solid","dashed")
  )
  pl <- ggplot() +
    annotation_custom(g, xmin=xlim[1], xmax=xlim[2], ymin=ylim[1], ymax=ylim[2]) +
    geom_segment(data=seg_df, aes(x=xstart,y=ystart,xend=xend,yend=yend,linetype=ltype),
                 linewidth=0.35,colour="black",show.legend=FALSE) +
    scale_linetype_identity() +
    coord_fixed(xlim=xlim,ylim=ylim,expand=FALSE) +
    scale_x_continuous(breaks=xbreaks) + scale_y_continuous(breaks=ybreaks) +
    labs(x="X\u2032 (\u00b5m)") +
    theme_classic(base_size=8,base_family="Arial") +
    theme(axis.line=element_line(linewidth=0.3,colour="black"),
          axis.ticks=element_line(linewidth=0.3,colour="black"),
          axis.ticks.length=unit(1,"mm"),axis.text=element_text(size=6,colour="black"),
          axis.title.x=element_text(size=7),axis.title.y=element_text(size=7),
          plot.margin=margin(2,2,2,2,"pt"))
  if (i == 1) {
    pl <- pl + labs(y="Y\u2032 (\u00b5m)")
  } else {
    pl <- pl + theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(),
                     axis.line.y=element_blank()) + labs(y=NULL)
  }
  plots[[i]] <- pl
}

# ---------- legend ----------
leg_df <- data.frame(
  x0 = c(0, 0, 0, 0), x1 = c(1, 1, 1, 1),
  y = 1:4,
  label = factor(c("Cavity", "Embryo", "Cavity axis", "Embryo axis"),
                 levels = c("Cavity", "Embryo", "Cavity axis", "Embryo axis"))
)

leg_grob <- ggplot(leg_df) +
  geom_rect(data = leg_df[1:2, ],
            aes(xmin = x0, xmax = x1, ymin = y - 0.3, ymax = y + 0.3, fill = label)) +
  geom_segment(data = leg_df[3:4, ],
               aes(x = x0, xend = x1, y = y, yend = y, linetype = label),
               linewidth = 0.4) +
  scale_fill_manual(name = NULL,
                    values = c("Cavity" = "#00B050", "Embryo" = "#FAED00"),
                    breaks = c("Cavity", "Embryo")) +
  scale_linetype_manual(name = NULL,
                        values = c("Cavity axis" = "solid", "Embryo axis" = "dashed"),
                        breaks = c("Cavity axis", "Embryo axis")) +
  theme_void(base_size = 7, base_family = "Arial") +
  theme(legend.key.height = unit(3, "mm"),
        legend.key.width  = unit(4, "mm"),
        legend.text       = element_text(size = 6.5, margin = margin(l = 1, r = 4)),
        legend.direction  = "horizontal",
        legend.box        = "horizontal",
        legend.spacing.x  = unit(2, "mm"))

leg <- get_legend(leg_grob)

# ---------- combine ----------
row <- wrap_plots(plots, nrow = 1)
final <- row / wrap_elements(leg) + plot_layout(heights = c(1, 0.08))

w_mm <- 78
h_mm <- 41

ggsave(file.path(out_dir, "cavity_embryo_axis_overlay_R.png"), final,
       width = w_mm, height = h_mm, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(out_dir, "cavity_embryo_axis_overlay_R.svg"), final,
       width = w_mm, height = h_mm, units = "mm", device = svglite)
ggsave(file.path(out_dir, "cavity_embryo_axis_overlay_R.pdf"), final,
       width = w_mm, height = h_mm, units = "mm", device = cairo_pdf)

cat("Done. Exported png, svg, pdf\n")
invisible(dev.off())

