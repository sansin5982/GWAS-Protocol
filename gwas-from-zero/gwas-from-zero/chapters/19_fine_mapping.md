---
title: "Chapter 19. Fine-mapping: which SNP does the work?"
---

[← Chapter 18. From many SNPs to one locus](18_from_many_snps_to_one_locus.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 20. From variant to gene to disease: colocalisation →](20_from_variant_to_gene_to_disease.md)

# Chapter 19. Fine-mapping: which SNP does the work?

> **In one minute.** The lead SNP is only the best *suspect*. **Fine-mapping** gives each SNP in the region a probability of being the causal one. The result is a short list, the **credible set**, that contains the culprit with, for example, 95% probability.

## A police line-up

A witness saw the thief from far away. Ten men look like him. The honest answer is not "it was number 3" but "it was one of these ten, with these chances". The more alike the men are (LD), the longer the list. The better the light (more people in the study), the shorter the list.

## From p-value to probability

We assume that exactly **one** SNP in the region is causal, and that before looking at the data all SNPs are equally likely. For each SNP we ask: *how much better do the data fit "this SNP has an effect" than "it has no effect"?* This ratio is the **Bayes factor**. With z = BETA/SE and V = SE², a good approximation is ([Wakefield 2009](https://doi.org/10.1002/gepi.20359)):

$$ABF=\sqrt{\frac{V}{V+W}}\times\exp\left(\frac{z^2}{2}\times\frac{W}{V+W}\right)$$

**W** describes how large we expect effects to be. Following common practice for a quantitative trait, we use W = (0.15 × SD of the trait)² ([Giambartolomei et al. 2014](https://doi.org/10.1371/journal.pgen.1004383)).

Then the probability for each SNP is its share of the total:

$$PP_i=\frac{ABF_i}{\sum ABF}$$


``` r
g <- fread("../results/gwas_ORMDL3.tsv")[CHR == 17 & POS > 34.9e6 & POS < 35.75e6]
sdy <- fread("trait.txt")[, sd(ORMDL3)]
W <- (0.15 * sdy)^2
g[, `:=`(z = BETA / SE, V = SE^2)]
g[, logABF := 0.5 * log(V / (V + W)) + z^2 / 2 * W / (V + W)]
g[, PP := exp(logABF - max(logABF)) / sum(exp(logABF - max(logABF)))]
g[order(-PP)][1:5, .(SNP, z = round(z, 2), logABF = round(logABF, 2), PP = round(PP, 3))]
```

```
         SNP    z logABF    PP
1: rs9303281 7.09  14.50 0.195
2:  rs869402 6.97  14.09 0.129
3: rs7216389 6.97  14.09 0.129
4: rs7219923 6.97  14.09 0.129
5: rs7224129 6.97  14.09 0.129
```

**By hand for rs9303281.** z = 7.09, V = 0.0392² = 0.001537, W = (0.15 × 0.316)² = 0.002253.

$$\log ABF=\frac{1}{2}\log\frac{0.001537}{0.001537+0.002253}+\frac{7.09^2}{2}\times\frac{0.002253}{0.001537+0.002253}=14.50$$

The best SNP has a probability of only **19%**. We are far from knowing the culprit.

## The credible set

Sort the SNPs by probability and add them up until you reach 95%:


``` r
g <- g[order(-PP)][, total := cumsum(PP)]
cs <- g[seq_len(which(total >= 0.95)[1])]
nrow(cs)
```

```
[1] 10
```

10 SNPs are needed. That is a long list, because the sample is small and the LD is strong.

## SuSiE: more than one causal SNP

The simple method allows one causal SNP. **SuSiE** allows several. It describes the region as a sum of single effects and gives a separate credible set for each ([Wang et al. 2020](https://doi.org/10.1111/rssb.12388)). The probability of each SNP is called **PIP** (posterior inclusion probability).


``` bash
plink2 --bfile qc4 --chr 17 --from-mb 34.9 --to-mb 35.75 --export A --out region > /dev/null
```


``` r
suppressPackageStartupMessages(library(susieR))
raw <- fread("region.raw"); X <- as.matrix(raw[, -(1:6)]); colnames(X) <- sub("_[ACGT]+$", "", colnames(X))
d <- merge(raw[, .(IID)], merge(fread("trait.txt")[, .(IID, ORMDL3)], fread("covar.txt")[, .(IID, SEX, PC1, PC2)], by = "IID"), by = "IID", sort = FALSE)
X <- X[match(d$IID, raw$IID), ]
X <- apply(X, 2, function(v) { v[is.na(v)] <- mean(v, na.rm = TRUE); v })          # few missing genotypes: use the mean
y <- resid(lm(ORMDL3 ~ SEX + PC1 + PC2, d))                                       # take out the covariates first
fit <- susie(X, y, L = 5, coverage = 0.95)
sets <- fit$sets$cs
length(sets)
```

```
[1] 1
```

``` r
s <- data.table(SNP = colnames(X), PIP = fit$pip)[sets[[1]]][order(-PIP)][, PIP := round(PIP, 2)]
s
```

SuSiE finds 1 signal, as conditional analysis did, and a credible set of **10 SNPs**. The two methods agree well here, because there is only one signal. SuSiE shows its strength when a region has two or more.

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
g[, `:=`(PIP = fit$pip[match(SNP, colnames(X))], set = SNP %in% s$SNP)]
gz <- g[POS > 35.1e6 & POS < 35.5e6]
a <- ggplot(gz, aes(POS / 1e6, -log10(P), colour = set)) + geom_point(size = 1.5) + scale_colour_manual(values = c("grey70", red), labels = c("other SNPs", "SuSiE credible set"), name = NULL) + labs(x = NULL, y = expression(-log[10](p)), title = "The tower: many SNPs look alike", tag = "a") + theme(legend.position = c(.82, .85))
b <- ggplot(gz, aes(POS / 1e6, PIP, colour = set)) + geom_segment(aes(xend = POS / 1e6, yend = 0), linewidth = .4) + geom_point(size = 1.5) + scale_colour_manual(values = c("grey70", red), guide = "none") + ggrepel::geom_text_repel(data = gz[SNP %in% c("rs12936231", s$SNP[1])], aes(label = SNP), size = 2.7, min.segment.length = 0, nudge_y = .05, seed = 1) + labs(x = "Position on chromosome 17 (Mb, build 36)", y = "PIP", title = "Fine-mapping: the probability of each SNP", tag = "b")
save_fig(a / b, "fig19_finemapping", 6.4, 4)
```


</details>

![Fine-mapping of 17q21](../figures/fig19_finemapping.png)

**Figure 1.** (a) P-values at 17q21. (b) SuSiE probability of each SNP. Red: members of the 95% credible set.

## Does the list make sense?


``` r
s[SNP == "rs12936231"]
```

```
          SNP  PIP
1: rs12936231 0.05
```

This SNP is on our list. Laboratory work has shown that its letter changes how proteins sit on the DNA here: the insulator protein CTCF binds differently, and this alters the regulation of several genes in the neighbourhood ([Verlaan et al. 2009](https://doi.org/10.1016/j.ajhg.2009.08.007)). So a plausible functional variant is among our suspects. It does **not** have the highest probability in our data. This is a fine reminder: a credible set is a list for the laboratory, and position 1 is no trophy.

## Conditions for a fair result

**The causal SNP must be in the data.** Impute first. Fine-mapping can only accuse the suspects in the room.

**The LD must come from the same people.** With summary statistics from one study and LD from another panel, small mismatches create false signals. If your LD does not fit, use a small region and a single-signal method.

**All SNPs need the same sample size.** In meta-analyses, a SNP measured in half of the studies can look artificially weak.

**Combining ancestries helps.** LD blocks differ, so the lists overlap only in a few SNPs. The true variant should be in all of them.

## Check yourself

1. Two SNPs have r² = 1. What is the highest PIP each can reach?
2. A credible set contains 1 SNP with PIP 0.99. Is the case closed?

<details markdown="1">
<summary>Answers</summary>

1. About 0.5 each. The data cannot separate them.
2. Statistically strong, but only if the assumptions hold and the causal variant was in the data. Laboratory experiments must confirm it.

</details>

## References

- Giambartolomei C, Vukcevic D, Schadt EE, Franke L, Hingorani AD, Wallace C, et al. Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. *PLoS Genet*. 2014;10(5):e1004383. [doi:10.1371/journal.pgen.1004383](https://doi.org/10.1371/journal.pgen.1004383). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC4022491/).
- Verlaan DJ, Berlivet S, Hunninghake GM, Madore AM, Larivière M, Moussette S, et al. Allele-specific chromatin remodeling in the ZPBP2/GSDMB/ORMDL3 locus associated with the risk of asthma and autoimmune disease. *Am J Hum Genet*. 2009;85(3):377-93. [doi:10.1016/j.ajhg.2009.08.007](https://doi.org/10.1016/j.ajhg.2009.08.007). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC2771592/).
- Wakefield J. Bayes factors for genome-wide association studies: comparison with P-values. *Genet Epidemiol*. 2009;33(1):79-86. [doi:10.1002/gepi.20359](https://doi.org/10.1002/gepi.20359).
- Wang G, Sarkar A, Carbonetto P, Stephens M. A simple new approach to variable selection in regression, with application to genetic fine mapping. *J R Stat Soc Series B Stat Methodol*. 2020;82(5):1273-1300. [doi:10.1111/rssb.12388](https://doi.org/10.1111/rssb.12388). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10201948/).

---

[← Chapter 18. From many SNPs to one locus](18_from_many_snps_to_one_locus.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 20. From variant to gene to disease: colocalisation →](20_from_variant_to_gene_to_disease.md)
