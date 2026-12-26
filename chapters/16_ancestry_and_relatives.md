---
title: "Chapter 16. Ancestry and relatives: PCs and mixed models"
---

[← Chapter 15. Reading the pictures: Manhattan, QQ and λ](15_reading_the_pictures.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 17. Replication and meta-analysis →](17_replication_and_meta_analysis.md)

# Chapter 16. Ancestry and relatives: PCs and mixed models

> **In one minute.** We repair the sick analysis of Chapter 15 in two ways. **PCs as covariates** remove broad ancestry differences. A **mixed model** uses the relationship of every pair of people and also handles relatives. From hundreds of false signals, one true signal remains.

## The disease and the diagnosis

The gene *ATP5MK* is less active in the African samples than in the others:


``` r
tr <- fread("../data/traits_hapmap3.tsv")
tr[, .(people = .N, ATP5MK = round(mean(ATP5MK), 2), SPG7 = round(mean(SPG7), 2)), by = POP]
```

```
   POP people ATP5MK  SPG7
1: CEU    112  10.34 10.64
2: GIH     82  10.71 10.99
3: CHB     80  10.48 10.94
4: JPT     82  10.64 10.86
5: MEX     45  10.40 10.63
6: LWK     83   9.47 10.77
7: MKK    138   9.18 10.87
8: YRI    108   9.22 10.86
```

Why? Partly genes, partly the environment, partly the cell lines or the laboratory. We cannot tell, and it does not matter here. What matters: **every SNP that differs in frequency between Africa and the rest of the world is now associated with *ATP5MK*.** There are thousands of them.

## Cure 1: ancestry components as covariates


``` bash
plink2 --bfile w --keep <(cat ../data/traits_hapmap3.tsv | cut -f1) --autosome --maf 0.01 --make-bed --out world_t > /dev/null
plink2 --bfile world_t --pca 10 --out world_t > /dev/null
cat ../data/traits_hapmap3.tsv | awk 'BEGIN{OFS="\t"} NR==1{print "FID","IID","ATP5MK","SPG7"; next} {print 0,$1,$8,$10}' > world.txt
plink2 --bfile world_t --pheno world.txt --glm allow-no-covars --out none > /dev/null
plink2 --bfile world_t --pheno world.txt --covar world_t.eigenvec --glm hide-covar --out pcs > /dev/null
wc -l < world_t.fam
```

```
707
```

The model now asks a better question: *among people with similar ancestry, does this letter go with more activity?*

## Cure 2: the mixed model

PCs describe broad patterns. They miss close relatives and fine structure. A **linear mixed model** goes further:

$$\text{trait}=a+b\times\text{dosage}+\text{covariates}+\underbrace{u}_{\text{shared background}}+\text{noise}$$

The new term **u** says: *people who share more of their genome are expected to have more similar traits.* The similarity comes from the **genetic relationship matrix (GRM)**, the table G of Chapter 10. It is the same as telling a teacher which pupils are brothers and sisters before he compares their marks.


``` bash
gcta64 --bfile world_t --make-grm --out grm > /dev/null
awk 'NR > 1' world.txt > world_noheader.txt
for k in 1 2; do gcta64 --mlma --bfile world_t --grm grm --pheno world_noheader.txt --mpheno $k --out mlm$k > /dev/null; done
```

We use GCTA here ([Yang et al. 2011](https://doi.org/10.1016/j.ajhg.2010.11.011)). In very large studies it becomes slow. Then use **REGENIE**, which works in two steps: first it learns the background from a few hundred thousand SNPs, then it tests each SNP quickly ([Mbatchou et al. 2021](https://doi.org/10.1038/s41588-021-00870-7)).


``` bash
regenie --step 1 --bed world_t --phenoFile world.txt --covarFile <(sed '1s/#//' world_t.eigenvec) --qt --bsize 1000 --out step1 > /dev/null
regenie --step 2 --bed world_t --phenoFile world.txt --covarFile <(sed '1s/#//' world_t.eigenvec) --qt --bsize 1000 --pred step1_pred.list --out step2 > /dev/null
head -2 step2_ATP5MK.regenie | cut -d' ' -f1-6,10-13
```

```
CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ SE CHISQ LOG10P EXTRA
1 828418 rs4970383 C A 0.333805 0.0547084 0.725904 0.404268 NA
```

REGENIE gives −log₁₀(p) in the column `LOG10P`.

## The result


``` r
R <- list()
for (k in 1:2) { t <- c("ATP5MK", "SPG7")[k]
  R[[paste(t, 1)]] <- fread(sprintf("none.%s.glm.linear", t))[, .(gene = t, model = "1 no correction", SNP = ID, P)]
  R[[paste(t, 2)]] <- fread(sprintf("pcs.%s.glm.linear", t))[, .(gene = t, model = "2 with 10 PCs", SNP = ID, P)]
  R[[paste(t, 3)]] <- fread(sprintf("mlm%d.mlma", k))[, .(gene = t, model = "3 mixed model (GCTA)", SNP, P = p)]
  R[[paste(t, 4)]] <- fread(sprintf("step2_%s.regenie", t))[, .(gene = t, model = "4 PCs + REGENIE", SNP = ID, P = 10^-LOG10P)] }
R <- rbindlist(R)[!is.na(P)]
res <- R[, .(lambda = round(lambda(P), 2), significant = sum(P < 5e-8), best_SNP = SNP[which.min(P)], best_P = signif(min(P), 2)), by = .(gene, model)]
res
```

```
     gene                model lambda significant   best_SNP  best_P
1: ATP5MK      1 no correction   6.32         448  rs1891292 7.0e-29
2: ATP5MK        2 with 10 PCs   1.02           1  rs1891292 1.7e-34
3: ATP5MK 3 mixed model (GCTA)   0.99           1  rs1891292 9.1e-29
4: ATP5MK      4 PCs + REGENIE   1.01           1  rs1891292 1.2e-28
5:   SPG7      1 no correction   1.64           1 rs34810367 1.8e-08
6:   SPG7        2 with 10 PCs   1.02           1  rs4785686 1.7e-08
7:   SPG7 3 mixed model (GCTA)   1.00           0  rs4785686 2.6e-07
8:   SPG7      4 PCs + REGENIE   1.02           0  rs4785686 5.7e-07
```

**ATP5MK.** Without correction, 448 SNPs are "significant". With correction, 1 remains, and it lies about 150,000 letters from the gene, on the same chromosome.

**SPG7.** This one is even more instructive. Without correction the best SNP is a *wrong* one (rs34810367). The SNP near the gene itself, rs4785686, comes first only after correction, and it does so in all three corrected models (its p-value is close to the limit, just below it with PCs and just above it in the mixed models). Confounding does not only create false signals. **It also hides true ones.**

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
R[, model := sub("^\\d ", "", model)]; R[, model := factor(model, unique(model))]
q <- R[gene == "ATP5MK", { p <- sort(P); n <- length(p); .(e = -log10((seq_len(n) - .5) / n), o = -log10(p)) }, by = model]
a <- ggplot(q, aes(e, pmin(o, 36), colour = model)) + geom_abline(linetype = 2, linewidth = .4) + geom_point(size = .7) + scale_colour_manual(values = c(red, blue, teal, purple), name = NULL) + labs(x = expression("Expected " * -log[10](p)), y = expression("Observed " * -log[10](p)), title = "ATP5MK in eight populations", tag = "a") + theme(legend.position = c(.32, .82), legend.background = element_blank())
b <- ggplot(R[, .(l = lambda(P)), by = .(gene, model)], aes(l, model, fill = model)) + geom_col(width = .65) + geom_vline(xintercept = 1, linetype = 2) + geom_text(aes(label = sprintf("%.2f", l)), hjust = -.15, size = 2.8) + facet_wrap(~gene) + scale_y_discrete(limits = rev) + scale_x_continuous(expand = expansion(c(0, .38))) + scale_fill_manual(values = c(red, blue, teal, purple), guide = "none") + labs(x = "λ (1 = well calibrated)", y = NULL, title = "Inflation", tag = "b")
save_fig(a + b + plot_layout(widths = c(1, 1.15)), "fig16_correction", 7.2, 3)
```


</details>

![Correction for ancestry](../figures/fig16_correction.png)

**Figure 1.** (a) QQ plots for *ATP5MK* with four models. (b) λ for both genes. Values far above 1 mean that the model is wrong.

## Which model should I use?

| Your study | Good choice |
|---|---|
| Unrelated people, one ancestry | Linear or logistic regression with PCs |
| Relatives or mixed ancestry, up to some ten thousand people | Mixed model (GCTA), or REGENIE |
| Biobank | REGENIE, or SAIGE for binary traits |
| Very unequal cases and controls | SAIGE or REGENIE with Firth |
| Very different ancestries | Analyse each group separately, then combine (Chapter 17) |

## Two warnings about mixed models

**Do not test a SNP against itself.** If the tested SNP is also inside the GRM, the model explains part of the effect twice and loses power. The remedy is to leave out the chromosome that is being tested ("LOCO"). REGENIE does this by design; in GCTA use `--mlma-loco` ([Yang et al. 2014](https://doi.org/10.1038/ng.2876)).

**In case–control studies with many extra cases** a linear mixed model can lose power ([Yang et al. 2014](https://doi.org/10.1038/ng.2876)). Use methods made for binary traits.

## Check yourself

1. PCs bring λ from 2.0 to 1.3, not to 1.0. What do you try next?
2. Why can correction *lower* a p-value?

<details markdown="1">
<summary>Answers</summary>

1. Look for relatives and batch effects, use a mixed model, and check with LD Score regression whether the rest is honest polygenic signal.
2. Ancestry differences add noise to the trait. When the model removes this noise, a true effect stands out more clearly.

</details>

## References

- Mbatchou J, Barnard L, Backman J, Marcketta A, Kosmicki JA, Ziyatdinov A, et al. Computationally efficient whole-genome regression for quantitative and binary traits. *Nat Genet*. 2021;53(7):1097-1103. [doi:10.1038/s41588-021-00870-7](https://doi.org/10.1038/s41588-021-00870-7).
- Yang J, Lee SH, Goddard ME, Visscher PM. GCTA: a tool for genome-wide complex trait analysis. *Am J Hum Genet*. 2011;88(1):76-82. [doi:10.1016/j.ajhg.2010.11.011](https://doi.org/10.1016/j.ajhg.2010.11.011). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC3014363/).
- Yang J, Zaitlen NA, Goddard ME, Visscher PM, Price AL. Advantages and pitfalls in the application of mixed-model association methods. *Nat Genet*. 2014;46(2):100-6. [doi:10.1038/ng.2876](https://doi.org/10.1038/ng.2876). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC3989144/).

---

[← Chapter 15. Reading the pictures: Manhattan, QQ and λ](15_reading_the_pictures.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 17. Replication and meta-analysis →](17_replication_and_meta_analysis.md)
