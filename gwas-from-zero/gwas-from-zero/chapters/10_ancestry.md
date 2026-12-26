---
title: "Chapter 10. Ancestry: finding structure with PCA"
---

[← Chapter 9. Quality control 3: can I trust each SNP?](09_quality_control_3.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 11. Imputation: the idea →](11_imputation.md)

# Chapter 10. Ancestry: finding structure with PCA

> **In one minute.** People from different regions differ slightly at thousands of SNPs. **Principal component analysis (PCA)** summarises these differences in a few numbers per person. We use the numbers to find people who do not fit the group, and later as covariates.

## Why it is necessary

Chapter 4 named ancestry as the most important confounder. We cannot rely on what people write in a form. The DNA itself tells us who shares ancestors with whom.

## What PCA does

Imagine a crowd in a photograph. You must describe the crowd with one line only. You would choose the direction in which people are *most spread out*. That is the first principal component, **PC1**. The next most important direction is PC2, and so on.

With DNA, each person is a point in a space with thousands of dimensions, one for each SNP. PCA finds the few directions in which people differ most. In a mixed sample these directions follow ancestry ([Price et al. 2006](https://doi.org/10.1038/ng1847); [Patterson et al. 2006](https://doi.org/10.1371/journal.pgen.0020190)).

PCA works with the **relationship** between each pair of people. For each SNP, subtract the average dosage and divide by the usual spread. Then multiply the values of two people and take the average over all SNPs:

$$G_{ij}=\frac{1}{M}\sum_{s=1}^{M}\frac{(x_{is}-2p_s)(x_{js}-2p_s)}{2p_s(1-p_s)}$$

If two people carry the same *rare* letters, the products are positive and large, and G is high. The principal components are the main patterns in this table.

## A world map from 14,000 SNPs

We use 957 people from 11 populations. Someone else has already pruned these SNPs, which is essential: without pruning, one long LD block could become a "component" ([Abraham & Inouye 2014](https://doi.org/10.1371/journal.pone.0093766)).


``` bash
plink2 --bfile world --autosome --maf 0.01 --pca 10 --out world_pca > /dev/null
head -2 world_pca.eigenvec | cut -f1-5
```

```
#FID	IID	PC1	PC2	PC3
2431	NA19916	-0.0360205	-0.0136603	0.000476424
```


``` r
pc <- fread("world_pca.eigenvec"); setnames(pc, 1, "FID")
pop <- fread("world_populations.txt")
pc <- merge(pc, pop, by = "IID"); setnames(pc, "population", "POP")
ev <- fread("world_pca.eigenval")$V1
round(ev, 1)
```

```
 [1] 26.3 23.5  6.9  6.1  4.4  2.7  2.5  2.3  2.3  2.2
```

The first two values are much larger than the rest. They carry the big patterns.

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
pc[, POP := factor(POP, names(pop_colors))]
lab <- pc[, .(PC1 = median(PC1), PC2 = median(PC2)), by = POP]
a <- ggplot(pc, aes(PC1, PC2, colour = POP)) + geom_point(size = .9, alpha = .75) + scale_colour_manual(values = pop_colors, name = NULL) + guides(colour = guide_legend(override.aes = list(size = 2.2, alpha = 1))) + labs(title = "957 people, 11 populations", tag = "a")
b <- ggplot(pc, aes(PC1, PC3, colour = POP)) + geom_point(size = .9, alpha = .75) + scale_colour_manual(values = pop_colors, guide = "none") + labs(title = "PC3 separates Gujarati Indians", tag = "b")
save_fig(a + b + plot_layout(guides = "collect"), "fig10_pca_world", 7.2, 3.1)
```


</details>

![PCA of eleven populations](../figures/fig10_pca_world.png)

**Figure 1.** Each point is one person. (a) PC1 runs from people with African ancestry (left) to East Asians (right). PC2 lifts people with European ancestry to the top. Gujarati Indians and Mexican Americans lie in between. (b) PC3 against PC1. CEU: Utah, European ancestry. TSI: Tuscans in Italy. GIH: Gujarati Indians in Houston. CHB and CHD: Chinese. JPT: Japanese. MEX: Mexican ancestry in Los Angeles. ASW: African ancestry in the southwestern USA. LWK and MKK: Kenya. YRI: Nigeria.

**How to read it.** Groups with recent mixed ancestry (ASW, MEX) form *stripes* between other groups, because each person has a different mixture. The borders are not sharp. PCA shows similarity, not boxes. Use words such as "genetically similar to", and do not turn clusters into races.

## Structure inside one population

Now only our own CEU people, with a fresh set of pruned SNPs:


``` bash
plink2 --bfile qc4 --indep-pairwise 200kb 0.2 --out qc4_pruned > /dev/null
plink2 --bfile qc4 --extract qc4_pruned.prune.in --pca 10 --out ceu_pca > /dev/null
paste -sd' ' ceu_pca.eigenval
```

```
1.1027 1.0941 1.09155 1.0817 1.07305 1.07019 1.06897 1.06593 1.06005 1.05928
```

Here all values are similar. There is no strong structure. That is what we want before a GWAS.


``` r
c1 <- fread("ceu_pca.eigenvec"); setnames(c1, 1, "FID")
c1[, .(IID, z1 = round(scale(PC1)[, 1], 1), z2 = round(scale(PC2)[, 1], 1))][abs(z1) > 6 | abs(z2) > 6]
```

```
Empty data.table (0 rows and 3 cols): IID,z1,z2
```

An empty table: nobody lies more than 6 standard deviations from the centre, a common rule for ancestry outliers.

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
a <- ggplot(c1, aes(PC1, PC2)) + geom_point(size = 1.2, colour = blue) + labs(title = paste(nrow(c1), "CEU people"), tag = "a")
e <- rbind(data.table(k = 1:10, v = ev, set = "11 populations"), data.table(k = 1:10, v = fread("ceu_pca.eigenval")$V1, set = "CEU only"))
b <- ggplot(e, aes(factor(k), v, fill = set)) + geom_col(width = .7) + facet_wrap(~set, scales = "free_y") + scale_fill_manual(values = c(orange, blue), guide = "none") + labs(x = "Component", y = "Eigenvalue", title = "How much each component carries", tag = "b")
save_fig(a + b + plot_layout(widths = c(1, 1.9)), "fig10_pca_ceu", 7.2, 2.5)
```


</details>

![PCA inside CEU](../figures/fig10_pca_ceu.png)

**Figure 2.** (a) The first two components inside CEU. (b) A scree plot: tall first bars mean strong structure.

## The two uses of PCs

**Remove outliers.** Combine your data with reference populations. People who fall far outside your group are analysed separately. That is not a judgement about them. Better still, plan a multi-ancestry study from the start ([Wojcik et al. 2019](https://doi.org/10.1038/s41586-019-1310-4)).

**Adjust.** Put the PCs into the regression as covariates. How many? Look at the scree plot. Studies of one ancestry often use 5 to 10, larger mixed studies 10 to 20. In Chapter 16 you will see how dramatic the effect can be.

## Mistakes to avoid

**No pruning.** Then PC3 or PC4 may show one inversion on chromosome 8 and not ancestry. Regions with long-range LD are known and can be excluded ([Price et al. 2008](https://doi.org/10.1016/j.ajhg.2008.06.005)).

**Relatives in the PCA.** A family can create its own component.

**Different chips or builds merged without care.** Then PC1 shows the chip.

## Check yourself

1. You add 20 PCs in a study with 100 people. What is the problem?
2. In a PCA of your study, cases form one cloud and controls another. What now?

<details markdown="1">
<summary>Answers</summary>

1. Each covariate uses up information. With 100 people, 20 covariates cost a lot of power.
2. Stop. Ancestry or batch is mixed with disease status. Find comparable controls. Adjustment can only help if the two groups overlap.

</details>

## References

- Abraham G, Inouye M. Fast principal component analysis of large-scale genome-wide data. *PLoS One*. 2014;9(4):e93766. [doi:10.1371/journal.pone.0093766](https://doi.org/10.1371/journal.pone.0093766). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC3981753/).
- Patterson N, Price AL, Reich D. Population structure and eigenanalysis. *PLoS Genet*. 2006;2(12):e190. [doi:10.1371/journal.pgen.0020190](https://doi.org/10.1371/journal.pgen.0020190). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC1713260/).
- Price AL, Patterson NJ, Plenge RM, Weinblatt ME, Shadick NA, Reich D. Principal components analysis corrects for stratification in genome-wide association studies. *Nat Genet*. 2006;38(8):904-9. [doi:10.1038/ng1847](https://doi.org/10.1038/ng1847).
- Price AL, Weale ME, Patterson N, Myers SR, Need AC, Shianna KV, et al. Long-range LD can confound genome scans in admixed populations. *Am J Hum Genet*. 2008;83(1):132-5; author reply 135-9. [doi:10.1016/j.ajhg.2008.06.005](https://doi.org/10.1016/j.ajhg.2008.06.005). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC2443852/).
- Wojcik GL, Graff M, Nishimura KK, Tao R, Haessler J, Gignoux CR, et al. Genetic analyses of diverse populations improves discovery for complex traits. *Nature*. 2019;570(7762):514-518. [doi:10.1038/s41586-019-1310-4](https://doi.org/10.1038/s41586-019-1310-4). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC6785182/).

---

[← Chapter 9. Quality control 3: can I trust each SNP?](09_quality_control_3.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 11. Imputation: the idea →](11_imputation.md)
