#!/usr/bin/env bash
# Makes the small example files used in Chapters 1 to 5, so that beginners can start in R without PLINK.
# The finished files are already in data/.
set -euo pipefail
cd "$(dirname "$0")/../work"
# Same people as the main GWAS: Chapters 7 to 13 must have been run
plink2 --bfile qc4 --snp rs7216389 --export A --export-allele <(echo "rs7216389 T") --out ex > /dev/null
plink2 --bfile qc4 --chr 17 --from-mb 35.2 --to-mb 35.5 --export A --out ld > /dev/null
Rscript -e '
library(data.table)
tr <- fread("../data/traits_hapmap3.tsv"); x <- fread("ex.raw")[, .(IID, dosage = rs7216389_T)]
d <- merge(x[!is.na(dosage)], tr[, .(IID, ORMDL3)], by = "IID"); d[, genotype := c("CC", "CT", "TT")[dosage + 1]]
fwrite(d[, .(IID, genotype, dosage, ORMDL3)], "../data/example_rs7216389.tsv", sep = "\t")
l <- fread("ld.raw")[, -c(1, 3:6)]; setnames(l, sub("_[ACGT]+$", "", names(l))); fwrite(l, "../data/example_17q21_dosage.tsv", sep = "\t")'
Rscript -e '
library(data.table)
g <- fread("../results/gwas_ORMDL3.tsv"); fwrite(g[P < 0.01 | seq_len(.N) %% 12 == 0, .(CHR, POS, P = signif(P, 3))], "../data/example_manhattan.tsv", sep = "\t")'
rm -f ex.* ld.raw ld.log
