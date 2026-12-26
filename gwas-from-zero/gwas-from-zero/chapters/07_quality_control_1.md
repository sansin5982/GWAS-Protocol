---
title: "Chapter 7. Quality control 1: can I trust each person's data?"
---

[← Chapter 6. Your tools and your files](06_your_tools_and_your_files.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 8. Quality control 2: who is related to whom? →](08_quality_control_2.md)

# Chapter 7. Quality control 1: can I trust each person's data?

> **In one minute.** Before any test we remove people whose DNA data are unreliable. Three questions: **Is too much missing? Does the DNA sex match the record? Is the amount of heterozygosity normal?**

## Why it is necessary

A chef checks the vegetables before cooking. One rotten tomato can spoil the soup, and no spice repairs it later. Bad samples create false signals or hide true ones, and no later statistic can fix them. The order of the checks and the usual limits come from published protocols ([Anderson et al. 2010](https://doi.org/10.1038/nprot.2010.116); [Marees et al. 2018](https://doi.org/10.1002/mpr.1608)).

We check **people first, then SNPs**, but we begin with one mild step on the SNPs. A SNP that failed in everybody would otherwise make good people look bad.

## Check 1. Missing genotypes

If the DNA was poor, the machine cannot read many positions. The share of unread positions is the **missingness** of the person.


``` bash
plink2 --bfile ceu --geno 0.2 --mind 0.02 --make-bed --out qc1 | grep -E "removed|remaining"
cat qc1.mindrem.id
```

```
1 sample removed due to missing genotype data (--mind).
164 samples (85 females, 79 males; 112 founders) remaining after main filters.
--geno: 0 variants removed due to missing genotype data.
1457897 variants remaining after main filters.
#FID	IID
1444	NA12739
```

`--geno 0.2` removes SNPs that are missing in more than 20% of people. `--mind 0.02` then removes people with more than 2% missing. One person fails.

**Which limit?** 2% is common for good chips. Some studies use 3% or 5%. Look at the histogram first: you want to cut in the empty space between good and bad samples.

## Check 2. Does the sex match?

Men have one X chromosome. So on X, a man cannot be heterozygous. PLINK calculates a number F from the X chromosome. F is close to 1 for men and close to 0 for women.


``` bash
plink --bfile qc1 --check-sex --out sex > /dev/null
grep -E "FID|PROBLEM" sex.sexcheck
```

```
Warning: 225 het. haploid genotypes present (see sex.hh ); many commands treat
these as missing.
    FID       IID       PEDSEX       SNPSEX       STATUS            F
   1349   NA10854            2            1      PROBLEM       0.9903
```

`PEDSEX` is the recorded sex, `SNPSEX` the sex seen in the DNA (1 male, 2 female). This person is recorded as a woman, but the DNA looks male, with F = 0.99.

**What could have happened?** Most often somebody swapped two tubes. Then not only the sex is wrong but the *whole person*, including the trait. This is why we remove the sample if the error cannot be traced. There are also honest biological reasons, for example a person with a different number of sex chromosomes. Never treat this check as a statement about somebody's identity. It is a check of the *sample*.


``` bash
awk '$5 == "PROBLEM" {print $1, $2}' sex.sexcheck > remove_sex.txt
plink2 --bfile qc1 --remove remove_sex.txt --make-bed --out qc2 | grep remaining
```

```
--remove: 163 samples remaining.
163 samples (84 females, 79 males; 112 founders) remaining after main filters.
```

## Check 3. Heterozygosity

Count how many of a person's genotypes are heterozygous. The share should be similar for everybody.

**Too high** suggests that DNA of two people was mixed in one tube. **Too low** suggests that the parents were related, or that the machine missed one of the two letters.

SNPs in LD repeat each other, so we first choose SNPs that are nearly independent. This is **LD pruning**:


``` bash
plink --bfile qc2 --autosome --maf 0.05 --geno 0.02 --indep-pairwise 200 50 0.2 --out pruned > /dev/null
wc -l < pruned.prune.in
plink --bfile qc2 --extract pruned.prune.in --het --out het > /dev/null
```

```
95907
```

`200 50 0.2` means: look at 200 SNPs at a time, move forward by 50, and drop one SNP of every pair with r² above 0.2.


``` r
h <- fread("het.het")
h[, rate := (`N(NM)` - `O(HOM)`) / `N(NM)`]          # share of heterozygous genotypes
h[, z := (rate - mean(rate)) / sd(rate)]             # distance from the average, in standard deviations
h[abs(z) > 3, .(FID, IID, rate = round(rate, 3), z = round(z, 1), F = round(F, 3))]
```

```
    FID     IID  rate    z     F
1: 1330 NA12342 0.345 -3.7 0.022
2: 1459 NA12874 0.342 -4.9 0.033
```

Two people lie more than 3 standard deviations **below** the average of 0.356. What should we do?

Many protocols remove them automatically. We think first. Too *high* would suggest a mixed tube, and we would remove it. These two are slightly *low*, with F around 0.02 to 0.03. That is what you expect if the parents share distant ancestors. The DNA is fine. We keep them, and in Chapter 13 we check that the main result does not depend on them.

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
m <- fread("first.smiss"); names(m)[1] <- "FID"; sx <- fread("sex.sexcheck")
a <- ggplot(m, aes(F_MISS * 100)) + geom_histogram(binwidth = .1, fill = blue, boundary = 0) + geom_vline(xintercept = 2, linetype = 2, colour = red) + labs(x = "Missing genotypes (%)", y = "People", title = "1. Missingness", tag = "a")
b <- ggplot(sx, aes(F, factor(PEDSEX, 1:2, c("male", "female")), colour = STATUS)) + geom_jitter(height = .18, size = 1.1, alpha = .8) + scale_colour_manual(values = c(OK = blue, PROBLEM = red), name = NULL, labels = c("agrees", "does not agree")) +
  labs(x = "F on chromosome X", y = "Recorded sex", title = "2. Sex check", tag = "b") + theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
c <- ggplot(merge(h, m[, .(IID, F_MISS)], by = "IID"), aes(F_MISS * 100, rate, colour = abs(z) > 3)) + geom_point(size = 1.1) + geom_hline(yintercept = mean(h$rate) + c(-3, 3) * sd(h$rate), linetype = 2, colour = red) + scale_colour_manual(values = c(blue, red), guide = "none") +
  labs(x = "Missing genotypes (%)", y = "Heterozygous share", title = "3. Heterozygosity", tag = "c")
save_fig(a + b + c, "fig07_sample_qc", 7.2, 2.7)
```


</details>

![Three checks for samples](../figures/fig07_sample_qc.png)

**Figure 1.** (a) Missing genotypes per person, all 165 people. Dashed line: the 2% limit. (b) Sex check. The red point is recorded as female, but the DNA looks male. (c) Heterozygosity. Dashed lines: 3 standard deviations around the mean.

## Where we are

| Step | People |
|---|---|
| Start | 165 |
| Missingness above 2% | −1 |
| Sex does not match | −1 |
| **Remaining (`qc2`)** | **163** |

## Mistakes to avoid

**Removing people because of their trait.** Quality rules must not look at the trait.

**Copying limits blindly.** A limit is a decision. Write down the value and the reason.

**Using all SNPs for heterozygosity.** Without pruning, one long LD block can dominate the number.

## Check yourself

1. A sample has normal missingness but very high heterozygosity. What do you suspect?
2. Ten samples on one plate fail the sex check. What do you suspect?

<details markdown="1">
<summary>Answers</summary>

1. Contamination: DNA of two people in one tube.
2. The plate was turned or shifted. Check the positions before you delete anything, because the swap may be repairable.

</details>

## References

- Anderson CA, Pettersson FH, Clarke GM, Cardon LR, Morris AP, Zondervan KT. Data quality control in genetic case-control association studies. *Nat Protoc*. 2010;5(9):1564-73. [doi:10.1038/nprot.2010.116](https://doi.org/10.1038/nprot.2010.116). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC3025522/).
- Marees AT, de Kluiver H, Stringer S, Vorspan F, Curis E, Marie-Claire C, et al. A tutorial on conducting genome-wide association studies: Quality control and statistical analysis. *Int J Methods Psychiatr Res*. 2018;27(2):e1608. [doi:10.1002/mpr.1608](https://doi.org/10.1002/mpr.1608). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC6001694/).

---

[← Chapter 6. Your tools and your files](06_your_tools_and_your_files.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 8. Quality control 2: who is related to whom? →](08_quality_control_2.md)
