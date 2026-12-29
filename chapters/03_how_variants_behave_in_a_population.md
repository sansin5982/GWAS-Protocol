---
title: "Chapter 3. How variants behave in a population"
---

[← Chapter 2. DNA, genes and genotypes](02_dna_genes_and_genotypes.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 4. The trait, the design and the confounders →](04_the_trait_the_design_and_the_confounders.md)

# Chapter 3. How variants behave in a population

> **In one minute.** Three ideas from population genetics carry the whole book. **Allele frequency**: how common a letter is. **Hardy–Weinberg equilibrium**: which genotype counts to expect. **Linkage disequilibrium**: neighbouring SNPs travel together, so one can stand in for another.

## Allele frequency

Count the letters in our 107 people:


``` r
n <- d[, table(factor(genotype, c("CC", "CT", "TT")))]
n
```

```

CC CT TT 
25 59 23 
```

$$\text{frequency of T}=\frac{2\times 23+59}{2\times 107}=0.491$$

Every TT person gives two T letters and every CT person gives one. The rarer of the two alleles is the **minor allele**, and its frequency is the **MAF**. A SNP with MAF above 5% is called common.

Why does it matter? A letter carried by only two people gives you almost no information. Two people can differ from the rest for a thousand reasons.

## Hardy–Weinberg equilibrium (HWE)

If people choose partners without looking at this SNP, the genotypes follow a simple rule. Call the two allele frequencies p and q. Then:

$$CC=p^2\qquad CT=2pq\qquad TT=q^2$$

It is like tossing two coins. Two heads: p × p. One of each: p × q, in two possible orders, so 2pq.

**Do our data fit?**

| Genotype | Observed | Expected | (Observed − Expected)² / Expected |
|---|---|---|---|
| CC | 25 | 107 × 0.509² = 27.8 | 0.27 |
| CT | 59 | 107 × 2 × 0.509 × 0.491 = 53.5 | 0.57 |
| TT | 23 | 107 × 0.491² = 25.8 | 0.30 |

The last column adds up to 1.14. This is a chi-square value with one degree of freedom, and it gives p = 0.29. The observed counts are close to the expected ones.

### Can heterozygosity be more than 50%?

Look at the CT row again. More than half of our people are CT. Is that allowed? Yes, because there are two different numbers.

**Expected heterozygosity** is calculated from the allele frequencies. For a SNP with two alleles it is 2pq, and it can never be more than 0.50:

| p | q | 2pq |
|---|---|---|
| 0.1 | 0.9 | 0.18 |
| 0.3 | 0.7 | 0.42 |
| **0.5** | **0.5** | **0.50, the maximum** |
| 0.7 | 0.3 | 0.42 |
| 0.9 | 0.1 | 0.18 |

**Observed heterozygosity** is a count of people. It has no such limit. If every person were CT, it would be 100%.

$$\text{observed}=\frac{59}{107}=0.551\qquad\text{expected}=2\times0.509\times0.491=0.500$$

Toss a fair coin 107 times. You expect 53.5 heads, but 59 heads would surprise nobody. The same is true here. The test above gave a p-value of 0.29, so chance explains the small excess easily.

**When should you worry?** When the excess is large and its p-value is very small. The usual reason is technical: the probe reads two similar places in the genome, and people who are CC or TT are wrongly called CT.

**Why do we care?** A large departure often means that the *laboratory* misread the SNP. For example, if the machine calls many CT people CC, there will be too few heterozygotes. So HWE is a smoke alarm for bad SNPs (Chapter 9). An exact version of this test is preferred, because the simple chi-square test is unreliable when an allele is rare ([Wigginton et al. 2005](https://doi.org/10.1086/429864)).

## Linkage disequilibrium (LD)

You inherit DNA in long pieces, not letter by letter. Letters that sit close together stay together for many generations. Knowing one then tells you the other. This is **linkage disequilibrium**.

Think of two friends who always travel together. If you see one at the station, you know that the other is near.

We measure LD with **r²**, the squared correlation between the dosages of two SNPs. It runs from 0 (no relation) to 1 (one predicts the other perfectly).


``` r
ld <- fread("../data/example_17q21_dosage.tsv")
g <- as.matrix(ld[, -1]); r2 <- cor(g, use = "pairwise")^2
round(r2["rs7216389", c("rs7216389", "rs9303281", "rs12936231", "rs2305480", "rs3744246")], 2)
```

```
 rs7216389  rs9303281 rs12936231  rs2305480  rs3744246 
      1.00       1.00       0.94       0.83       0.37 
```

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
th <- data.table(q = seq(0, 1, .01)); th <- melt(th[, .(q, CC = (1 - q)^2, CT = 2 * q * (1 - q), TT = q^2)], id = "q")
ob <- data.table(q = as.numeric(q), variable = names(n), value = as.numeric(n) / N)
a <- ggplot(th, aes(q, value, colour = variable)) + geom_line(linewidth = .8) + geom_point(data = ob, size = 2.6) + scale_colour_manual(values = c(blue, purple, red), name = NULL) +
  labs(x = "Frequency of T", y = "Share of people", title = "Hardy–Weinberg", tag = "a") + theme(legend.position = c(.5, .88), legend.direction = "horizontal")
m <- as.data.table(as.table(r2)); m[, `:=`(i = match(V1, colnames(r2)), j = match(V2, colnames(r2)))]
b <- ggplot(m[i <= j], aes(j, i, fill = N)) + geom_raster() + scale_fill_gradient(low = "#F4F6F8", high = red, name = "r²", limits = 0:1) + scale_y_reverse(expand = c(0, 0)) + scale_x_continuous(expand = c(0, 0)) +
  coord_equal() + labs(x = paste(ncol(g), "neighbouring SNPs on 17q21"), y = NULL, title = "LD: red blocks travel together", tag = "b") + theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank())
save_fig(a + b, "fig03_population", 7.2, 3.1)
```


</details>

![Hardy-Weinberg curves and an LD map](../figures/fig03_population.png)

**Figure 1.** (a) Expected genotype shares for every allele frequency. The three points are our real counts at rs7216389. (b) LD between neighbouring SNPs around *ORMDL3*. Each small square is a pair of SNPs. The red block means that these SNPs are inherited almost as one piece.

## LD is a gift and a problem

**The gift.** We do not need to measure all SNPs. A chip with a well-chosen selection covers the rest through LD. LD also makes *imputation* possible: filling in SNPs that were not measured (Chapter 11).

**The problem.** In the red block, all SNPs show the same association. Statistics alone can hardly tell which one does the work (Chapter 19).

LD differs between populations. African populations are older and have shorter blocks. This is why a European study counts as about one million independent tests, and an African study as about two million ([Pe'er et al. 2008](https://doi.org/10.1002/gepi.20303)).

## Check yourself

1. In 100 people, 49 are AA, 42 AG and 9 GG. What is the frequency of G? Does this fit HWE?
2. Two SNPs have r² = 1. You measured only the first. What do you lose?
3. In 100 people, 25 are AA, 50 AG and 25 GG. In another 100 people, all 100 are AG. What is the expected heterozygosity in each group? Which group worries you?

<details markdown="1">
<summary>Answers</summary>

1. (2 × 9 + 42) / 200 = 0.30. Expected: 0.7² × 100 = 49, 2 × 0.7 × 0.3 × 100 = 42, 0.3² × 100 = 9. A perfect fit.
2. Nothing for finding the signal. But you cannot say which of the two SNPs causes it.
3. G has a frequency of 0.5 in both groups, so 50% is expected in both. The first group fits perfectly. In the second, 100% are heterozygous: suspect a laboratory error.

</details>

## References

- Pe'er I, Yelensky R, Altshuler D, Daly MJ. Estimation of the multiple testing burden for genomewide association studies of nearly all common variants. *Genet Epidemiol*. 2008;32(4):381-5. [doi:10.1002/gepi.20303](https://doi.org/10.1002/gepi.20303).
- Wigginton JE, Cutler DJ, Abecasis GR. A note on exact tests of Hardy-Weinberg equilibrium. *Am J Hum Genet*. 2005;76(5):887-93. [doi:10.1086/429864](https://doi.org/10.1086/429864). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC1199378/).

---

[← Chapter 2. DNA, genes and genotypes](02_dna_genes_and_genotypes.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 4. The trait, the design and the confounders →](04_the_trait_the_design_and_the_confounders.md)
