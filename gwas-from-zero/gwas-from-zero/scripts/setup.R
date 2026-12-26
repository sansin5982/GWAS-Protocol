# Loaded at the top of every chapter: packages, folders, one figure style, and three small plotting helpers.
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
book <- normalizePath("..")
knitr::opts_knit$set(root.dir = file.path(book, "work"))
knitr::opts_chunk$set(comment = "", error = FALSE, message = FALSE, warning = FALSE, fig.show = "hide")
options(width = 110, datatable.print.class = FALSE, datatable.print.keys = FALSE)
knitr::knit_hooks$set(figcode = function(before, options, envir)
  if (before) '<details markdown="1">\n<summary>Show the code that draws this figure</summary>\n' else "\n</details>")

blue <- "#1F6FB4"; red <- "#C8372D"; orange <- "#E08214"; teal <- "#1B9E8A"; purple <- "#7B4EA3"; grey <- "#6B6B6B"
pop_colors <- c(CEU = "#1F6FB4", TSI = "#6BAED6", GIH = "#C8372D", CHB = "#1B9E8A", CHD = "#66C2A5", JPT = "#00441B",
                MEX = "#7B4EA3", ASW = "#FDAE61", LWK = "#E08214", MKK = "#8C5A2B", YRI = "#5A3310")
theme_set(theme_classic(base_size = 9) + theme(
  plot.title = element_text(size = 9.5), axis.text = element_text(size = 8, colour = "black"),
  legend.key.size = unit(3.5, "mm"), legend.text = element_text(size = 8), legend.title = element_text(size = 8.5),
  plot.tag = element_text(face = "bold", size = 11), strip.background = element_blank(), strip.text = element_text(size = 9)))

save_fig <- function(plot, name, width = 7.2, height = 3.2)
  ggsave(file.path(book, "figures", paste0(name, ".png")), plot, width = width, height = height, dpi = 300, bg = "white", device = ragg::agg_png)

# Genomic inflation: median test statistic divided by the median expected by chance
lambda <- function(p) median(qchisq(p, 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(0.5, 1)

# Manhattan plot. Small p-values matter most, so points with p > 0.01 are thinned to keep the file small.
manhattan <- function(d, title = NULL, line = 5e-8, thin = 12) {
  d <- as.data.table(d)[!is.na(P), .(CHR, POS, P)]
  d <- d[P < 0.01 | seq_len(.N) %% thin == 0]
  len <- d[, .(len = max(POS)), keyby = CHR][, start := shift(cumsum(as.numeric(len)), fill = 0)]
  d <- len[d, on = "CHR"][, x := start + POS]
  mid <- d[, .(mid = (min(x) + max(x)) / 2), by = CHR]
  ggplot(d, aes(x, -log10(P), colour = factor(CHR %% 2))) + geom_point(size = .5) +
    geom_hline(yintercept = -log10(line), linetype = 2, colour = red, linewidth = .4) +
    scale_colour_manual(values = c("#8FB8DA", "#1F4E79"), guide = "none") +
    scale_x_continuous(breaks = mid$mid, labels = ifelse(mid$CHR %in% c(15, 17, 19, 21), "", mid$CHR), expand = c(.01, 0)) +
    scale_y_continuous(expand = expansion(c(0, .06))) + labs(x = "Chromosome", y = expression(-log[10](p)), title = title)
}

# QQ plot: observed against expected p-values, with a 95% band
qq <- function(p, title = NULL, colour = blue) {
  p <- sort(p[!is.na(p)]); n <- length(p); i <- unique(round(10^seq(0, log10(n), length.out = 600)))
  d <- data.table(e = -log10((i - .5) / n), o = -log10(p[i]), lo = -log10(qbeta(.975, i, n - i + 1)), hi = -log10(qbeta(.025, i, n - i + 1)))
  ggplot(d, aes(e, o)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey85") + geom_abline(linetype = 2, linewidth = .4) +
    geom_point(size = .7, colour = colour) + labs(x = expression("Expected " * -log[10](p)), y = expression("Observed " * -log[10](p)), title = title)
}
