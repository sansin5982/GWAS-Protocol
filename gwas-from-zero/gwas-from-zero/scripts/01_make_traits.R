# Optional. Rebuilds data/traits_hapmap3.tsv from the public raw files (about 850 MB).
# The finished file is already in data/, so you can skip this script.
#
#   Download by hand into data/raw_expression/:
#     https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-198   raw_array_data.txt  (save as CEU.raw_data.txt)
#     https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-264   CHB, GIH, JPT, LWK, MEX, MKK and YRI .raw_data.txt
#   Rscript scripts/01_make_traits.R
library(data.table)
dir_raw <- "data/raw_expression"
pops <- c("CEU", "GIH", "CHB", "JPT", "MEX", "LWK", "MKK", "YRI")

# Probe chosen for each gene (annotation: GEO platform GPL6102). USMG5 is now called ATP5MK.
probes <- c(ORMDL3 = "ILMN_1662174", GSDMB = "ILMN_1666206", ERAP2 = "ILMN_1743145", USP48 = "ILMN_1738572",
            ATP5MK = "ILMN_1773313", SH3TC1 = "ILMN_1756595", SPG7 = "ILMN_1754529", NDUFB10 = "ILMN_1811754")

read_pop <- function(p) {
  d <- fread(file.path(dir_raw, paste0(p, ".raw_data.txt")))
  setnames(d, 1, "probe")
  d <- unique(d, by = "probe")
  signal <- grep("AVG_Signal", names(d), value = TRUE)
  m <- as.matrix(d[, ..signal])
  beads <- as.matrix(d[, sub("AVG_Signal", "Avg_NBEADS", signal), with = FALSE])
  dimnames(m) <- dimnames(beads) <- list(d$probe, sub("_.*", "", signal))   # NA11829_1_1.AVG_Signal -> NA11829
  list(signal = m, beads = beads)
}
arrays <- lapply(setNames(pops, pops), read_pop)
shared <- Reduce(intersect, lapply(arrays, function(a) rownames(a$signal)))
x <- do.call(cbind, lapply(arrays, function(a) a$signal[shared, ]))
beads <- do.call(cbind, lapply(arrays, function(a) a$beads[shared, ]))
x <- log2(pmax(x, 1))                             # log2 scale: +1 means twice as much RNA

# Quantile normalisation: give every array the same distribution of values
target <- rowMeans(apply(x, 2, sort))
x <- apply(x, 2, function(v) target[rank(v, ties.method = "first")])
rownames(x) <- shared

# Average the replicate arrays of each person
person <- colnames(x)
ids <- unique(person)
naive <- sapply(ids, function(i) rowMeans(x[, person == i, drop = FALSE]))
x[beads == 0] <- NA                               # zero beads = nothing was measured, so the "signal" is not a value
avg <- sapply(ids, function(i) rowMeans(x[, person == i, drop = FALSE], na.rm = TRUE))
pop <- setNames(rep(pops, sapply(arrays, function(m) length(unique(colnames(m$signal))))), unlist(lapply(arrays, function(m) unique(colnames(m$signal)))))

# Quality of the array: agreement with the typical profile of the same population
expressed <- which(rowMeans(avg) > 7.5)
typical <- sapply(pops, function(p) apply(avg[expressed, pop[ids] == p], 1, median, na.rm = TRUE))
quality <- sapply(ids, function(i) cor(avg[expressed, i], typical[, pop[i]], use = "complete.obs"))

out <- data.table(IID = ids, POP = pop[ids], ARRAY_R = round(quality, 4), round(t(avg[probes, ]), 4))
setnames(out, 4:ncol(out), names(probes))
out[, NDUFB10_NAIVE := round(naive["ILMN_1811754", ], 4)]   # with the zero-bead value left in: a lesson for Chapter 4
fwrite(out, "data/traits_hapmap3.tsv", sep = "\t")
print(out[, .N, by = POP])
