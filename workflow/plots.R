# Manhattan plot, QQ plot, table of top hits and sample flow for the Snakemake workflow
out <- commandArgs(TRUE)[1]
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
for (e in parse("scripts/setup.R"))            # take only the plotting functions and colours from the book
  if (length(e) == 3 && as.character(e[[2]])[1] %in% c("lambda", "manhattan", "qq", "blue", "red")) eval(e)
theme_set(theme_classic(base_size = 9))
g <- fread(file.path(out, "gwas.tsv"))[!is.na(P)]
d <- g[, .(CHR = `#CHROM`, POS, SNP = ID, A1, A2 = OMITTED, FREQ = A1_FREQ, N = OBS_CT, BETA, SE, P)]
save <- function(p, f, w, h) ggsave(file.path(out, f), p, width = w, height = h, dpi = 300, bg = "white", device = ragg::agg_png)
save(manhattan(d), "manhattan.png", 7, 2.8)
save(qq(d$P, sprintf("lambda = %.3f", lambda(d$P))), "qq.png", 3.2, 3)
fwrite(d[order(P)][1:20], file.path(out, "top_hits.tsv"), sep = "\t")
n <- function(f) length(readLines(file.path(out, f)))
fwrite(data.table(step = c("after missingness", "after sex check", "unrelated founders", "after SNP filters"), people = sapply(paste0("qc", 1:4, ".fam"), n), SNPs = sapply(paste0("qc", 1:4, ".bim"), n)), file.path(out, "flow.tsv"), sep = "\t")
