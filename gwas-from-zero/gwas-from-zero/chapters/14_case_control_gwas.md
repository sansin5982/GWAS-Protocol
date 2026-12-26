---
title: "Chapter 14. Case–control GWAS: yes/no traits"
---

[← Chapter 13. Your first GWAS: a trait measured as a number](13_your_first_gwas.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 15. Reading the pictures: Manhattan, QQ and λ →](15_reading_the_pictures.md)

# Chapter 14. Case–control GWAS: yes/no traits

> **In one minute.** For diseases, people are cases or controls. We use **logistic regression** and report an **odds ratio**. Two traps wait here: a yes/no trait carries less information than a number, and logistic regression can *fail completely* when an effect is very strong.

## A real yes/no trait

We need a trait that is truly yes or no. The gene *ERAP2* helps the immune system to show pieces of proteins on the cell surface. In some people it hardly works at all. The reason is known: one common form of the gene produces RNA that the cell destroys ([Andrés et al. 2010](https://doi.org/10.1371/journal.pgen.1001157)).


``` r
d <- fread("trait.txt")
hist_table <- d[, .N, keyby = .(ERAP2 = cut(ERAP2, seq(7, 13, 1)))]
hist_table
```

```
     ERAP2  N
1:   (7,8]  6
2:   (8,9] 26
3: (10,11]  9
4: (11,12] 57
5: (12,13]  9
```

There are two clearly separate groups. We call the people with low activity **cases** ("ERAP2 off") and the others **controls**. This is a real biological difference, not a disease.


``` r
d[, OFF := fifelse(ERAP2 < 9.75, 2, 1)]                                   # PLINK: 1 = control, 2 = case
d[, HIGH := fifelse(ORMDL3 > median(ORMDL3), 2, 1)]                       # used later in this chapter
fwrite(d[, .(`#FID`, IID, OFF, HIGH)], "binary.txt", sep = "\t")
d[, .(cases = sum(OFF == 2), controls = sum(OFF == 1))]
```

```
   cases controls
1:    32       75
```

## The odds ratio by hand

First a SNP with a moderate effect. For practice we split the people into the half with higher and the half with lower *ORMDL3* activity. Count alleles in the two groups:


``` r
ex <- fread("../data/example_rs7216389.tsv")
x <- merge(ex, d[, .(IID, HIGH)], by = "IID")
tab <- x[, .(T = sum(dosage), C = sum(2 - dosage)), keyby = .(group = fifelse(HIGH == 2, "high (case)", "low (control)"))]
tab
```

```
           group  T  C
1:   high (case) 69 37
2: low (control) 36 72
```

$$\text{odds of T in cases}=\frac{69}{37}=1.86\qquad\text{odds of T in controls}=\frac{36}{72}=0.50$$

$$OR=\frac{1.86}{0.50}=3.7$$

T is about 4 times as common, in odds, among people with high activity.

How certain is this? We work with the logarithm of the OR:

$$SE=\sqrt{\frac{1}{69}+\frac{1}{37}+\frac{1}{36}+\frac{1}{72}}=0.29$$

The 95% confidence interval runs from e^(1.32 − 1.96 × 0.29) = **2.1** to e^(1.32 + 1.96 × 0.29) = **6.6**. It does not contain 1.

**OR is not risk.** OR = 3 does not mean "three times as likely", unless the condition is rare.

## Never turn a number into yes/no without need

Now compare the two analyses of the *same* people and the *same* gene:


``` bash
plink2 --bfile qc4 --chr 17 --pheno binary.txt --pheno-name HIGH --covar covar.txt --covar-variance-standardize --glm hide-covar --out high > /dev/null
awk 'NR > 1 && $NF == "."' high.HIGH.glm.logistic.hybrid | sort -g -k16 | head -1 | cut -f3,7,13-16
```

```
rs9303281	A	7.26225	0.449544	4.41044	1.0316e-05
```

With the full numbers the best p-value was 2e-10. After cutting into high and low it is only 1e-05, and the signal is no longer genome-wide significant. People just above and just below the cut are now treated as opposites, and the difference between "a little high" and "very high" is lost. **If you have a number, keep the number.**

## When logistic regression breaks

Now the strong one, *ERAP2* on or off. This should be easy. First ordinary logistic regression:


``` bash
plink2 --bfile qc4 --pheno binary.txt --pheno-name OFF --covar covar.txt --covar-variance-standardize --glm no-firth hide-covar --out plain > /dev/null
echo "SNPs with p < 5e-8, ordinary logistic regression: $(awk 'NR > 1 && $NF == "." && $15 < 5e-8' plain.OFF.glm.logistic | wc -l)"
```

```
Warning: --glm remaining case count is less than 10x predictor count for
phenotype 'OFF'.
SNPs with p < 5e-8, ordinary logistic regression: 2
```

Only two SNPs in the whole genome, both near the gene. That looks weak. Now look at the raw counts for another SNP in the same region, rs2549782, which this analysis reports as *not significant at all*:


``` bash
plink2 --bfile qc4 --snp rs2549782 --export A --out er > /dev/null
```


``` r
L <- fread("er.raw"); names(L)[7] <- "dosage"
z <- merge(L[!is.na(dosage), .(IID, dosage)], d[, .(IID, OFF)], by = "IID")
z[, table(dosage, ERAP2 = fifelse(OFF == 2, "off", "on"))]
```

```
      ERAP2
dosage off on
     0   0 26
     1   4 48
     2  28  0
```

People with 0 copies are **always** on. People with 2 copies are **always** off. Only the middle group is mixed, with four exceptions. No finite odds ratio describes "always" and "never": the best-fitting one would be infinite. The program climbs higher and higher, the standard error explodes, and the p-value becomes close to 1. This is called **separation**. So the SNPs with the *strongest* effects look like nothing, and only somewhat weaker neighbours are reported.

The remedy is **Firth regression**. It adds a gentle penalty that keeps the estimate finite ([Heinze & Schemper 2002](https://doi.org/10.1002/sim.1047)). PLINK 2 uses it automatically when ordinary regression fails, and so does REGENIE ([Mbatchou et al. 2021](https://doi.org/10.1038/s41588-021-00870-7)).


``` bash
plink2 --bfile qc4 --pheno binary.txt --pheno-name OFF --glm firth allow-no-covars --out firth > /dev/null
awk 'NR > 1' firth.OFF.glm.firth | sort -g -k15 | head -3 | cut -f1-3,7,12-15
```

```
5	96278559	rs1363907	A	0.00818249	0.785108	-6.12114	9.29083e-10
5	96247776	rs13167902	A	0.00642404	0.853827	-5.91186	3.38261e-09
5	96251008	rs2278019	G	0.00449396	0.919024	-5.88126	4.07147e-09
```


``` r
m <- z[, table(dosage, OFF)]
fisher.test(m)$p.value          # an exact test of the same table
```

```
[1] 3.195835e-22
```

``` r
summary(lm(OFF ~ dosage, z))$coef[2, 4]   # even a plain linear model sees it
```

```
[1] 9.682182e-24
```

Firth regression now finds the region on chromosome 5 (best p = 9e-10). It is cautious in small samples: the exact test gives a far smaller p-value for the same table. The lesson is not which number is the "right" one. It is this: **always look at the counts behind a surprising result, and behind a surprising *absence* of a result.**

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
a <- ggplot(d, aes(ERAP2, fill = OFF == 2)) + geom_histogram(binwidth = .15) + scale_fill_manual(values = c(blue, red), labels = c("on", "off"), name = "ERAP2") + labs(x = "ERAP2 activity (log2)", y = "People", title = "A natural yes/no trait", tag = "a") + theme(legend.position = c(.85, .85))
b <- ggplot(z[, .N, by = .(dosage, s = fifelse(OFF == 2, "off", "on"))], aes(factor(dosage), N, fill = s)) + geom_col(width = .6) + scale_fill_manual(values = c(off = red, on = blue), guide = "none") + labs(x = "Copies of one allele, rs2549782", y = "People", title = "Always on, always off", tag = "b")
pl <- fread("plain.OFF.glm.logistic")[`#CHROM` == 5 & POS > 95.7e6 & POS < 96.9e6, .(POS, P, m = "ordinary logistic")]; fr <- fi[`#CHROM` == 5 & POS > 95.7e6 & POS < 96.9e6, .(POS, P, m = "Firth")]
c <- ggplot(rbind(pl, fr)[!is.na(P)], aes(POS / 1e6, -log10(P), colour = m)) + geom_point(aes(shape = m), size = 1) + scale_colour_manual(values = c(Firth = red, `ordinary logistic` = "black"), name = NULL) + scale_shape_manual(values = c(Firth = 16, `ordinary logistic` = 1), name = NULL) + labs(x = "Chromosome 5 (Mb)", y = expression(-log[10](p)), title = "Failure and repair", tag = "c") + theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
save_fig(a + b + c, "fig14_case_control", 7.2, 2.7)
```


</details>

![A yes/no trait and separation](../figures/fig14_case_control.png)

**Figure 1.** (a) *ERAP2* activity has two separate groups. (b) Genotype and group at one SNP. (c) P-values near *ERAP2*. Ordinary logistic regression puts many of the most important SNPs at the very bottom of the plot. Firth regression lifts them up.

## Unequal groups

Biobanks often have 1,000 cases and 400,000 controls. Ordinary p-values become unreliable then, above all for rare SNPs. **SAIGE** and **REGENIE** were made for this situation ([Zhou et al. 2018](https://doi.org/10.1038/s41588-018-0184-y); [Mbatchou et al. 2021](https://doi.org/10.1038/s41588-021-00870-7)). More than about four controls per case adds little power, but it does no harm with the right method.

## Check yourself

1. In cases, 60 alleles are T and 40 are C. In controls, 50 and 50. What is the OR for T?
2. A paper reports OR = 0.80 for allele G. What is the OR for the other allele?

<details markdown="1">
<summary>Answers</summary>

1. (60/40) / (50/50) = 1.5.
2. 1 / 0.80 = 1.25.

</details>

## References

- Andrés AM, Dennis MY, Kretzschmar WW, Cannons JL, Lee-Lin SQ, Hurle B, et al. Balancing selection maintains a form of ERAP2 that undergoes nonsense-mediated decay and affects antigen presentation. *PLoS Genet*. 2010;6(10):e1001157. [doi:10.1371/journal.pgen.1001157](https://doi.org/10.1371/journal.pgen.1001157). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC2954825/).
- Heinze G, Schemper M. A solution to the problem of separation in logistic regression. *Stat Med*. 2002;21(16):2409-19. [doi:10.1002/sim.1047](https://doi.org/10.1002/sim.1047).
- Mbatchou J, Barnard L, Backman J, Marcketta A, Kosmicki JA, Ziyatdinov A, et al. Computationally efficient whole-genome regression for quantitative and binary traits. *Nat Genet*. 2021;53(7):1097-1103. [doi:10.1038/s41588-021-00870-7](https://doi.org/10.1038/s41588-021-00870-7).
- Zhou W, Nielsen JB, Fritsche LG, Dey R, Gabrielsen ME, Wolford BN, et al. Efficiently controlling for case-control imbalance and sample relatedness in large-scale genetic association studies. *Nat Genet*. 2018;50(9):1335-1341. [doi:10.1038/s41588-018-0184-y](https://doi.org/10.1038/s41588-018-0184-y). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC6119127/).

---

[← Chapter 13. Your first GWAS: a trait measured as a number](13_your_first_gwas.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 15. Reading the pictures: Manhattan, QQ and λ →](15_reading_the_pictures.md)
