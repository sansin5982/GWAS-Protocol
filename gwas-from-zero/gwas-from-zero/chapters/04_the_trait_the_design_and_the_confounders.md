---
title: "Chapter 4. The trait, the design and the confounders"
---

[← Chapter 3. How variants behave in a population](03_how_variants_behave_in_a_population.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 5. The statistics you need, by hand →](05_the_statistics_you_need_by_hand.md)

# Chapter 4. The trait, the design and the confounders

> **In one minute.** Most failed GWAS fail before any statistics: the trait was measured badly, the groups were not comparable, or the study was too small. This chapter shows how to avoid all three.

## Know your trait before you touch the DNA

There are two main kinds of trait. A **quantitative** trait is a number, such as height or gene activity. We analyse it with *linear* regression. A **binary** trait is yes or no, such as asthma. We analyse it with *logistic* regression, and the people are called **cases** and **controls**.

Our trait table has one row per person:


``` r
tr <- fread("../data/traits_hapmap3.tsv")
tr[1:3, 1:8]
```

```
       IID POP ARRAY_R ORMDL3  GSDMB  ERAP2   USP48  ATP5MK
1: NA11829 CEU  0.9668 9.3467 8.2590  8.175 10.9661 11.3739
2: NA11830 CEU  0.9801 9.8239 7.9617 10.624 11.0634 11.5007
3: NA11831 CEU  0.9584 9.3868 8.1371 10.618 10.3827  9.1848
```

``` r
tr[, .N, by = POP]
```

```
   POP   N
1: CEU 112
2: GIH  82
3: CHB  80
4: JPT  82
5: MEX  45
6: LWK  83
7: MKK 138
8: YRI 108
```

The people come from the HapMap 3 project ([HapMap 3 Consortium 2010](https://doi.org/10.1038/nature09298)). CEU are people from Utah, USA, with northern and western European ancestry. GIH are Gujarati Indians in Houston. CHB and JPT are people from Beijing and Tokyo. MEX are people of Mexican ancestry in Los Angeles. LWK, MKK and YRI come from Kenya (two groups) and Nigeria.

Values are on a **log2 scale**. One unit more means twice as much RNA.

## Always plot the trait first

Here is a true story from these data. The gene *NDUFB10* was measured twice in each person, and we averaged the two values. One person, NA11881, looks very strange:


``` r
ceu <- tr[POP == "CEU"]
ceu[order(NDUFB10_NAIVE)][1:3, .(IID, NDUFB10_NAIVE, NDUFB10)]
```

```
       IID NDUFB10_NAIVE NDUFB10
1: NA11881        9.2911 12.5878
2: NA07045       12.4293 12.4293
3: NA12891       12.4873 12.4873
```

The raw file explains it. In the second measurement, **zero beads** were read for this gene. Nothing was measured, but the file still contained a number, and our first average used it as if it were real. The column `NDUFB10` repeats the average without the empty reading, and the person becomes normal.

One bad value sounds harmless. In Chapter 17 you will see that it creates a "discovery" with p ≈ 10⁻³⁵. Remember this picture:

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
a <- ggplot(melt(ceu[, .(IID, `with the empty reading` = NDUFB10_NAIVE, corrected = NDUFB10)], id = "IID"), aes(value)) + geom_histogram(binwidth = .12, fill = blue) + facet_wrap(~variable, ncol = 1) + scale_x_continuous(limits = c(8.6, 13.6)) +
  geom_text(data = data.table(variable = factor("with the empty reading", c("with the empty reading", "corrected")), value = 9.3, y = 9), aes(y = y), label = "NA11881", hjust = .2, size = 2.8, colour = red) +
  labs(x = "NDUFB10 activity (log2)", y = "People", title = "One value that was never measured", tag = "a")
power <- function(r2, n, alpha = 5e-8) pchisq(qchisq(alpha, 1, lower.tail = FALSE), 1, ncp = n * r2 / (1 - r2), lower.tail = FALSE)
pw <- CJ(n = round(10^seq(1.7, 5.5, .02)), r2 = c(.3, .05, .01, .001, .0002)); pw[, power := power(r2, n)]
pw[, lab := factor(paste0(r2 * 100, "%"), paste0(c(30, 5, 1, .1, .02), "%"))]
b <- ggplot(pw, aes(n, power, colour = lab)) + geom_line(linewidth = .8) + scale_x_log10(breaks = 10^(2:5), labels = c("100", "1,000", "10,000", "100,000")) + geom_hline(yintercept = .8, linetype = 3) +
  scale_colour_manual(values = c(red, orange, teal, blue, purple), name = "Trait variation\nexplained") + labs(x = "People in the study", y = "Power", title = "Small effects need many people", tag = "b")
save_fig(a + b, "fig04_trait_power", 7.2, 3)
```


</details>

![A measurement error, and power curves](../figures/fig04_trait_power.png)

**Figure 1.** (a) *NDUFB10* in 112 CEU people, before and after the empty reading was removed. (b) Power: the chance to find a true effect at genome-wide significance. Calculated from theory, not from data.

## Confounding: the wrong conclusion with correct numbers

Cities with more ice-cream sales have more drowning. Ice cream does not drown people. **Summer** causes both. Summer is a **confounder**: it is linked to both things and creates a false connection.

In a GWAS the most important confounder is **ancestry**. Suppose your cases come mostly from one region and your controls from another. Thousands of SNPs differ in frequency between regions for historical reasons. All of them will look like disease genes.

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
nd <- data.table(x = c(0, 2, 1), y = c(0, 0, 1), l = c("SNP", "Trait", "Ancestry\n(confounder)"), c = c(blue, blue, red))
p <- ggplot(nd) + geom_segment(data = data.table(x = c(.85, 1.15), y = .82, xend = c(.2, 1.8), yend = .16), aes(x, y, xend = xend, yend = yend), arrow = arrow(length = unit(2.5, "mm")), colour = red, linewidth = .7) +
  geom_segment(aes(x = .3, y = 0, xend = 1.7, yend = 0), linetype = 2, arrow = arrow(length = unit(2.5, "mm")), colour = grey) + geom_label(aes(x, y, label = l, colour = c), size = 3.2, fontface = "bold", label.padding = unit(2, "mm")) +
  annotate("text", x = 1, y = -.16, label = "false association", size = 2.9, colour = grey) + scale_colour_identity() + coord_cartesian(xlim = c(-.4, 2.4), ylim = c(-.28, 1.2)) + theme_void()
save_fig(p, "fig04_confounding", 3.8, 1.9)
```


</details>

![Ancestry as a confounder](../figures/fig04_confounding.png)

**Figure 2.** Ancestry influences both the SNP and the trait (through diet, environment, clinic or laboratory). The dashed link is not real.

We fight this in three ways: choose comparable groups, measure ancestry from the DNA (Chapter 10), and add it to the model as a **covariate** (Chapter 16). A covariate is an extra column that the model keeps constant while it looks at the SNP. Typical covariates are age, sex, ancestry components and laboratory batch.

**Laboratory batch deserves special care.** If cases were processed in one laboratory and controls in another, small technical differences become false hits. This has happened in a real study ([Clayton et al. 2005](https://doi.org/10.1038/ng1653)). Mix cases and controls on every plate.

**One warning.** Do not add everything you have. A variable that is a *consequence* of the trait, or a step on the way from SNP to trait, should stay out. It can hide a true effect or create a false one.

## How many people?

**Power** is the chance of finding an effect that is really there. It depends on the sample size, the share of trait variation that the SNP explains, and the significance limit.


``` r
power(r2 = 0.30, n = 107)      # a strong gene-expression variant, our sample size
```

```
[1] 0.9066626
```

``` r
power(r2 = 0.001, n = 107)     # a typical disease-sized effect, our sample size
```

```
[1] 1.532968e-07
```

``` r
power(r2 = 0.001, n = 50000)   # the same effect in a large study
```

```
[1] 0.9477369
```

This is why our small dataset works for gene activity, and why it would be hopeless for a disease.

## A checklist for your protocol

| Question | Write down before you start |
|---|---|
| What is the trait, and who measured it how? | Definition, unit, instrument |
| Who can take part? | Inclusion and exclusion rules |
| Are cases and controls comparable? | Same source, ancestry, age range, laboratory |
| How many people? | Power calculation |
| Which model and covariates? | Named in advance |
| Where will we replicate? | An independent group of people |

## Check yourself

1. In a study, all cases were genotyped in 2024 and all controls in 2019. What is the danger?
2. Why not use body weight as a covariate in a GWAS of diabetes without thinking twice?

<details markdown="1">
<summary>Answers</summary>

1. Batch and disease status are the same thing. No statistical method can separate them afterwards.
2. Weight may lie on the path from gene to diabetes. Adjusting for it changes the question to "genes that act *without* changing weight", and it can also create bias.

</details>

## References

- Clayton DG, Walker NM, Smyth DJ, Pask R, Cooper JD, Maier LM, et al. Population structure, differential bias and genomic control in a large-scale, case-control association study. *Nat Genet*. 2005;37(11):1243-6. [doi:10.1038/ng1653](https://doi.org/10.1038/ng1653).
- International HapMap 3 Consortium, Altshuler DM, Gibbs RA, Peltonen L, Altshuler DM, Gibbs RA, et al. Integrating common and rare genetic variation in diverse human populations. *Nature*. 2010;467(7311):52-8. [doi:10.1038/nature09298](https://doi.org/10.1038/nature09298). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC3173859/).

---

[← Chapter 3. How variants behave in a population](03_how_variants_behave_in_a_population.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 5. The statistics you need, by hand →](05_the_statistics_you_need_by_hand.md)
