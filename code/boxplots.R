# Figures 3 and 5: boxplot panels from covariate-adjusted connectivity.
#
# Values: y_adj = y - b_age*(Age - mean Age) - b_fd*(meanFD - mean meanFD), from the three-group ANCOVA
# with raw Age and meanFD (adjusted_values.csv); group means equal the estimated marginal means in Table 2.
# Brackets: pairwise comparisons significant at p < .05 in the corrected model; stars as in the Table 2
# footnote (* p < .05, ** p < .01, *** p < .001).

library(ggplot2)
library(gridExtra)

dir.create("boxplots", showWarnings = FALSE)

adj <- read.csv("adjusted_values.csv", check.names = FALSE)
spec <- read.csv("panels.csv", check.names = FALSE, encoding = "UTF-8")

GROUPS <- c("PBO", "OT", "HC")
FILL <- c("PBO" = "skyblue", "OT" = "salmon", "HC" = "seagreen3")
COL <- c("PBO" = "blue", "OT" = "red", "HC" = "darkgreen")
stars <- function(p) ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "")))

panel <- function(s) {
  d <- data.frame(Group = factor(adj$Group, levels = 1:3, labels = GROUPS), value = adj[[s$var]])
  lo <- min(d$value); hi <- max(d$value); span <- hi - lo
  # significant pairs, narrowest first so the widest bracket sits outermost
  pairs <- list(list(a = 1, b = 2, p = s$p_pbo_ot), list(a = 2, b = 3, p = s$p_hc_ot), list(a = 1, b = 3, p = s$p_pbo_hc))
  pairs <- Filter(function(z) z$p < .05, pairs)
  g <- ggplot(d, aes(x = Group, y = value, fill = Group)) +
    geom_boxplot(alpha = 0.6, width = 0.5, outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 2, alpha = 0.7, aes(color = Group)) +
    scale_fill_manual(values = FILL) +
    scale_color_manual(values = COL) +
    theme_minimal(base_size = 15) +
    labs(x = "", y = s$xlab, title = s$title) +
    theme(legend.position = "none",
          plot.title = element_text(face = "bold", hjust = 0.5, size = 22),
          axis.text.y = element_text(face = "bold", size = 16, colour = COL[GROUPS]),
          axis.title.x = element_text(size = 14, margin = margin(t = 10)))
  k <- 0
  for (z in pairs) {
    k <- k + 1
    yb <- hi + span * (0.06 + 0.11 * (k - 1))
    tick <- span * 0.025
    g <- g +
      annotate("segment", x = z$a, xend = z$b, y = yb, yend = yb, linewidth = 0.6) +
      annotate("segment", x = z$a, xend = z$a, y = yb - tick, yend = yb, linewidth = 0.6) +
      annotate("segment", x = z$b, xend = z$b, y = yb - tick, yend = yb, linewidth = 0.6) +
      annotate("text", x = (z$a + z$b) / 2, y = yb + span * 0.015, label = stars(z$p), hjust = 0, vjust = 0.75, size = 7)
  }
  g + coord_flip(ylim = c(lo - span * 0.04, hi + span * (0.12 + 0.11 * max(k, 1))), clip = "off")
}

set.seed(2026)
plots <- list()
for (i in seq_len(nrow(spec))) {
  s <- spec[i, ]
  p <- panel(s)
  plots[[s$fig]] <- p
  ggsave(file.path(out_dir, sprintf("Fig%s_%s.png", s$fig, s$var)), p, width = 9, height = 6, dpi = 300, bg = "white")
}
# review sheets, one per figure
for (f in c("3", "5")) {
  sel <- plots[startsWith(names(plots), f)]
  labs <- names(sel)
  sel <- Map(function(p, l) p + labs(tag = paste0(substr(l, 2, 2), ")")), sel, labs)
  ggsave(file.path(out_dir, sprintf("Figure%s_panels_review.png", f)),
         arrangeGrob(grobs = sel, ncol = 3), width = 27, height = 6 * ceiling(length(sel) / 3), dpi = 110, bg = "white")
}
cat("written", length(plots), "panels and 2 review sheets to", out_dir, "\n")
