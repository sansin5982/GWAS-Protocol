---
title: "Chapter 13. Your first GWAS: a trait measured as a number"
---

[← Chapter 12. Imputation in practice, and how good it is](12_imputation_in_practice_and_how_good_it_is.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 14. Case–control GWAS: yes/no traits →](14_case_control_gwas.md)

# Chapter 13. Your first GWAS: a trait measured as a number

> **In one minute.** We now test every SNP for association with *ORMDL3* activity. It is the calculation of Chapter 5, repeated a million times. PLINK needs a few seconds.

## Prepare the trait file

PLINK wants one row per person: the ID, then the trait. A second file holds the covariates. We use sex and the first two ancestry components.


``` r
tr <- fread("../data/traits_hapmap3.tsv")[POP == "CEU"]
fam <- fread("qc4.fam", col.names = c("FID", "IID", "PID", "MID", "SEX", "PHE"))
pc <- fread("ceu_pca.eigenvec"); setnames(pc, 1, "FID")
d <- merge(fam[, .(FID, IID, SEX)], tr[, .(IID, ORMDL3, ERAP2)], by = "IID")
d <- merge(d, pc[, .(IID, PC1, PC2)], by = "IID")
fwrite(d[, .(`#FID` = FID, IID, ORMDL3, ERAP2)], "trait.txt", sep = "\t")
fwrite(d[, .(`#FID` = FID, IID, SEX, PC1, PC2)], "covar.txt", sep = "\t")
nrow(d)
```

```
[1] 107
```

111 people passed QC, and 107 of them have a gene-activity measurement.

**Is the trait suitable?** Linear regression works best when the leftover differences between people look roughly bell-shaped, without extreme values.


``` r
d[, .(mean = round(mean(ORMDL3), 2), sd = round(sd(ORMDL3), 2), lowest = min(ORMDL3), highest = max(ORMDL3))]
```

```
   mean   sd lowest highest
1: 9.38 0.32 8.6732 10.2425
```

There is nothing extreme. If your trait has a long tail (many blood markers do), use its logarithm or a rank-based transformation, and decide this *before* you see the results.

## Run it


``` bash
plink2 --bfile qc4 --pheno trait.txt --pheno-name ORMDL3 \
       --covar covar.txt --covar-variance-standardize \
       --glm hide-covar cols=+a1freq --out gwas | grep -E "samples|cases|quantitative|variants loaded|remaining"
```

```
111 samples (54 females, 57 males; 111 founders) loaded from qc4.fam.
1071204 variants loaded from qc4.bim.
1 quantitative phenotype loaded (107 values).
```

In words: *take the clean genotypes, use this trait and these covariates, fit a linear model at every SNP, and show me the line for the SNP only.*


``` bash
head -1 gwas.ORMDL3.glm.linear | tr '\t' '\n' | head -20 | paste -sd' '
awk 'NR > 1 && $NF == "."' gwas.ORMDL3.glm.linear | sort -g -k15 | head -3 | cut -f1-3,7,9,11-13,15
```

```
#CHROM POS ID REF ALT PROVISIONAL_REF? A1 OMITTED A1_FREQ TEST OBS_CT BETA SE T_STAT P ERRCODE
17	35327572	rs9303281	A	0.485849	106	0.27797	0.0392011	1.85765e-10
17	35321569	rs869402	C	0.490654	107	0.271288	0.0389046	3.15948e-10
17	35323475	rs7216389	T	0.490654	107	0.271288	0.0389046	3.15948e-10
```

The columns you need:

| Column | Meaning |
|---|---|
| `ID`, `#CHROM`, `POS` | The SNP and its place |
| `A1` | The **effect allele**: the letter that was counted |
| `A1_FREQ` | How common this letter is in your sample |
| `OBS_CT` | People used for this SNP |
| `BETA`, `SE` | The effect per copy of A1, and its uncertainty |
| `P` | The p-value |

## Look at the result


``` r
g <- fread("gwas.ORMDL3.glm.linear")[!is.na(P)]
out <- g[, .(CHR = `#CHROM`, POS, SNP = ID, A1, A2 = OMITTED, FREQ = A1_FREQ, N = OBS_CT, BETA, SE, P)]
fwrite(out, "../results/gwas_ORMDL3.tsv", sep = "\t")
top <- out[order(P)][1]
out[P < 5e-8, .(SNPs = .N, chromosomes = paste(unique(CHR), collapse = ","), from = min(POS), to = max(POS))]
```

```
   SNPs chromosomes     from       to
1:   14          17 35175268 35334391
```

``` r
top
```

```
   CHR      POS       SNP A1 A2     FREQ   N    BETA        SE           P
1:  17 35327572 rs9303281  A  G 0.485849 106 0.27797 0.0392011 1.85765e-10
```

14 SNPs pass the limit, and all lie in one small region of chromosome 17. The best SNP is **rs9303281**. Each copy of A changes *ORMDL3* by 0.28 units.

And where is the gene *ORMDL3*? In build 36 it lies at about 35.33 Mb on chromosome 17, inside this region. We searched the whole genome without telling the computer where the gene is, and the search led back to it.

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
sn <- top$SNP; system(paste("plink2 --bfile qc4 --snp", sn, "--export A --out lead > /dev/null")); L <- fread("lead.raw"); names(L)[7] <- "x"
e <- merge(L[!is.na(x), .(IID, x)], d, by = "IID"); al <- sub(".*_", "", names(fread("lead.raw", nrows = 0))[7]); if (al != top$A1) { e[, x := 2 - x]; al <- top$A1 }
a <- manhattan(out) + labs(tag = "a")
b <- ggplot(e, aes(factor(x), ORMDL3)) + geom_boxplot(outlier.shape = NA, width = .5, colour = grey) + geom_jitter(width = .12, height = 0, size = .9, colour = blue, alpha = .8) + labs(x = paste("Copies of", al, "at", sn), y = "ORMDL3 activity (log2)", tag = "b")
save_fig(a + b + plot_layout(widths = c(2.4, 1)), "fig13_first_gwas", 7.2, 2.8)
```


</details>

![Manhattan plot and the best SNP](../figures/fig13_first_gwas.png)

**Figure 1.** (a) GWAS of *ORMDL3* activity in 107 people. (b) The best SNP. Always draw this second picture: it shows at once if a result depends on two or three people.

## How much does this one SNP explain?

$$R^2=\frac{t^2}{t^2+n-2}$$

Here t = 0.28 / 0.0392 = 7.09, and n = 106:

$$R^2\approx\frac{50.3}{50.3+106-2}=0.33$$

About 33% of the differences in *ORMDL3* activity go together with this one SNP. For a disease, a single SNP usually explains far less than 1%.

## Is the result robust?

In Chapter 7 we kept two people with low heterozygosity. Without them:


``` bash
printf "1330 NA12342\n1459 NA12874\n" > low_het.txt
plink2 --bfile qc4 --remove low_het.txt --chr 17 --pheno trait.txt --pheno-name ORMDL3 --covar covar.txt --covar-variance-standardize --glm hide-covar --out check > /dev/null
awk 'NR > 1 && $NF == "."' check.ORMDL3.glm.linear | sort -g -k15 | head -1 | cut -f3,12-15
```

```
rs9303281	0.276945	0.0388881	7.12159	1.73011e-10
```

The same region and nearly the same strength. Good.

## Mistakes to avoid

**Reading BETA without A1.** The sign has no meaning without the letter.

**Forgetting the `ERRCODE` column.** PLINK writes there when a SNP could not be analysed.

**Celebrating too early.** First come the Manhattan plot, the QQ plot (Chapter 15) and the plot of the best SNP.

## Check yourself

1. BETA = −0.28 for A1 = G. What is BETA for the other allele, A?
2. `OBS_CT` is much smaller for one SNP than for the others. What does it mean?

<details markdown="1">
<summary>Answers</summary>

1. +0.28.
2. Many genotypes are missing there. Treat the SNP with suspicion.

</details>

---

[← Chapter 12. Imputation in practice, and how good it is](12_imputation_in_practice_and_how_good_it_is.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 14. Case–control GWAS: yes/no traits →](14_case_control_gwas.md)
