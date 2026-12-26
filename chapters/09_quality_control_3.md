---
title: "Chapter 9. Quality control 3: can I trust each SNP?"
---

[← Chapter 8. Quality control 2: who is related to whom?](08_quality_control_2.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 10. Ancestry: finding structure with PCA →](10_ancestry.md)

# Chapter 9. Quality control 3: can I trust each SNP?

> **In one minute.** We remove SNPs that the machine could not read well (**call rate**), SNPs that are too rare for our sample size (**MAF**) and SNPs whose genotype counts are impossible to believe (**HWE**).

## Three filters, three reasons

**1. Missing in too many people (`--geno`).** If a SNP is unreadable in many people, the remaining readings are doubtful too. The danger is greatest when the missing ones are not random, for example if they are mostly CT people. The usual limit is 2% to 5%.

**2. Too rare (`--maf`).** With few carriers, one unusual person can create a signal alone. The limit depends on the sample size.

We have 111 people, so 222 chromosomes. At MAF 5% there are about 11 copies of the minor allele, carried by about 11 people. Below that, estimates become unstable. A study with 100,000 people can go down to 0.1% and still have 200 copies. So think in **copies**, not in percent.

**3. Departure from Hardy–Weinberg (`--hwe`).** Chapter 3 explained why this is a smoke alarm. We use a very small limit, 10⁻⁶, because with a million SNPs small p-values appear by chance.

**A special rule for diseases:** test HWE in **controls** only, or use a much more relaxed limit in cases. A true disease SNP can depart from HWE among cases, and you would delete your own discovery.

## See each filter alone


``` bash
for f in "--geno 0.02" "--hwe 1e-6" "--maf 0.05"; do
  printf "%-14s" "$f"
  plink2 --bfile qc3 --autosome $f --write-snplist --out tmp | grep "variants remaining\|variant remaining"
done
rm -f tmp.*
```

```
--geno 0.02   1395787 variants remaining after main filters.
--hwe 1e-6    1423832 variants remaining after main filters.
--maf 0.05    1092802 variants remaining after main filters.
```

MAF removes the most. Many SNPs on the chip vary mainly in other parts of the world and are rare or absent in our group. HWE removes almost nothing, because the HapMap project had already cleaned its public files. In a fresh dataset from a laboratory you will lose more.

## All filters together


``` bash
plink2 --bfile qc3 --autosome --snps-only just-acgt --geno 0.02 --hwe 1e-6 --maf 0.05 --make-bed --out qc4 | grep -E "removed|remaining"
```

```
1423493 remaining.
--geno: 28046 variants removed due to missing genotype data.
--hwe: 1 variant removed due to Hardy-Weinberg exact test (founders only).
324242 variants removed due to allele frequency threshold(s)
1071204 variants remaining after main filters.
```

This is our **clean dataset**, `qc4`. The association tests start from here.

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
system("plink2 --bfile qc3 --autosome --missing variant-only --freq --hardy --out snp > /dev/null")
v <- fread("snp.vmiss"); f <- fread("snp.afreq"); w <- fread("snp.hardy")
a <- ggplot(v, aes(F_MISS * 100)) + geom_histogram(binwidth = .5, fill = blue, boundary = 0) + geom_vline(xintercept = 2, linetype = 2, colour = red) + scale_y_continuous(labels = function(x) x / 1000) + coord_cartesian(xlim = c(0, 8)) + labs(x = "Missing (%)", y = "SNPs (thousands)", title = "1. Call rate", tag = "a")
b <- ggplot(f, aes(pmin(ALT_FREQS, 1 - ALT_FREQS) * 100)) + geom_histogram(binwidth = 1, fill = blue, boundary = 0) + geom_vline(xintercept = 5, linetype = 2, colour = red) + scale_y_continuous(labels = function(x) x / 1000) + labs(x = "Minor allele frequency (%)", y = "SNPs (thousands)", title = "2. Frequency", tag = "b")
w <- merge(w, f[, .(ID, q = ALT_FREQS)], by = "ID"); set.seed(1); ws <- w[P < 1e-3 | runif(.N) < .015]
c <- ggplot(ws, aes(q, `O(HET_A1)`, colour = P < 1e-6)) + geom_point(size = .5) + stat_function(fun = function(x) 2 * x * (1 - x), colour = "black", linewidth = .5) + scale_colour_manual(values = c("#9DC3E3", red), guide = "none") + labs(x = "Allele frequency", y = "Heterozygous share", title = "3. Hardy–Weinberg", tag = "c")
save_fig(a + b + c, "fig09_snp_qc", 7.2, 2.6)
```


</details>

![Three filters for SNPs](../figures/fig09_snp_qc.png)

**Figure 1.** (a) Missing genotypes per SNP. (b) Minor allele frequency. (c) Share of heterozygous people against allele frequency. The curve is the Hardy–Weinberg expectation, 2pq. Red: p < 10⁻⁶. A random 1.5% of the other SNPs is shown.

## One more check for case–control studies

Compare missingness between cases and controls (`plink --test-missing`). If a SNP fails more often in one group, its association is suspicious.

## The whole clean-up in one table

| Dataset | What was done | People | SNPs |
|---|---|---|---|
| `ceu` | Original | 165 | 1,457,897 |
| `qc1` | Missingness | 164 | 1,457,897 |
| `qc2` | Sex check | 163 | 1,457,897 |
| `qc3` | Unrelated founders | 111 | 1,457,897 |
| `qc4` | SNP filters, chromosomes 1–22 | 111 | 1,071,204 |

Put a table like this into every paper. Readers want to see how many people and SNPs you lost, and why.

## Mistakes to avoid

**Filtering SNPs before removing bad people.** A few bad samples can push thousands of good SNPs over the limit.

**Deleting suspicious SNPs after looking at the results.** Fix the limits first. For top hits, look at the raw intensity plot if you have it.

## Check yourself

1. Your study has 50 people. Is MAF 1% a sensible limit?
2. A SNP has 0 heterozygotes in 500 people, with 250 AA and 250 GG. What happened?

<details markdown="1">
<summary>Answers</summary>

1. No. 1% of 100 chromosomes is one single copy.
2. HWE expects 250 heterozygotes. Either the machine never recognised them, or you mixed two populations that have different letters.

</details>

---

[← Chapter 8. Quality control 2: who is related to whom?](08_quality_control_2.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 10. Ancestry: finding structure with PCA →](10_ancestry.md)
