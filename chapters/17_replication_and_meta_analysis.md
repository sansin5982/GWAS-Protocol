---
title: "Chapter 17. Replication and meta-analysis"
---

[← Chapter 16. Ancestry and relatives: PCs and mixed models](16_ancestry_and_relatives.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 18. From many SNPs to one locus →](18_from_many_snps_to_one_locus.md)

# Chapter 17. Replication and meta-analysis

> **In one minute.** One study can be wrong. **Replication** tests the same SNP, the same letter and the same direction in new people. **Meta-analysis** combines several studies into one stronger answer. We test our signals in Gujarati Indians and six other populations.

## A tale of two hits

Go back to our CEU people and test two genes at 14,000 SNPs. One is *USP48*. The other is *NDUFB10*, with the reading that was never made (Chapter 4).


``` bash
cat ../data/traits_hapmap3.tsv | awk 'BEGIN{OFS="\t"} NR==1{print "#IID","USP48","NAIVE","FIXED"; next} $2=="CEU"{print $1,$7,$12,$11}' > two.txt
plink2 --bfile w --autosome --pheno two.txt --require-pheno --mac 1 --glm allow-no-covars --out two > /dev/null
for t in USP48 NAIVE FIXED; do echo "$t: $(awk 'NR > 1 && $NF == "."' two.$t.glm.linear | sort -g -k15 | head -1 | cut -f1-3,9,15)"; done
```

```
USP48: 1	21935736	rs10753517	0.298077	3.4129e-12
NAIVE: 1	175340668	rs16850728	0.0047619	9.63974e-36
FIXED: 3	2932114	rs6766259	0.342857	0.000106171
```

The columns are chromosome, position, SNP, allele frequency and p-value. Both *USP48* and the naive *NDUFB10* have wonderful p-values. The *NDUFB10* hit is even the better one!

Look at the allele frequency of the *NDUFB10* hit. It is below 0.5%: **one single person** carries the letter. It is NA11881, the person with the empty reading. When the reading is corrected, the signal is gone.

Three simple habits would have caught it: a histogram of the trait, a filter on MAF, and a plot of the best SNP. And one more habit catches nearly everything: **replication**.

## Test the same SNPs in other people


``` r
tr <- fread("../data/traits_hapmap3.tsv")
system("plink2 --bfile w --snps rs10753517 rs1891292 rs16850728 --export A --out three > /dev/null")
G <- fread("three.raw"); setnames(G, 7:9, sub("_.*", "", names(G)[7:9]))
x <- merge(tr, G[, c(2, 7:9)], by = "IID")
pairs <- list(c("USP48", "rs10753517"), c("ATP5MK", "rs1891292"), c("NDUFB10_NAIVE", "rs16850728"))
est <- rbindlist(lapply(pairs, function(p) x[, {
  y <- get(p[1]); s <- get(p[2]); ok <- !is.na(s)
  if (sum(s[ok]) < 1) .(b = NA_real_, se = NA_real_, n = sum(ok), freq = 0) else { f <- summary(lm(y ~ s))$coef; .(b = f[2, 1], se = f[2, 2], n = sum(ok), freq = mean(s[ok]) / 2) }
}, by = POP][, `:=`(gene = p[1], SNP = p[2])]))
est[gene == "USP48", .(POP, n, freq = round(freq, 2), effect = round(b, 2), se = round(se, 2), p = signif(2 * pt(-abs(b / se), n - 2), 1))]
```

```
   POP   n freq effect   se     p
1: CEU 104 0.70   0.31 0.04 3e-12
2: YRI 105 0.33   0.17 0.04 2e-05
3: CHB  78 0.66   0.21 0.03 9e-09
4: JPT  81 0.60   0.23 0.03 2e-10
5: LWK  83 0.36   0.15 0.04 2e-04
6: MEX  40 0.79   0.24 0.04 2e-07
7: GIH  82 0.52   0.29 0.04 1e-11
8: MKK 133 0.20   0.21 0.05 1e-04
```

*USP48* behaves like a true effect: **the same direction in all eight populations**, including the Gujarati Indians (GIH). The size is somewhat smaller in the three African groups. The next pages show one possible reason.

## Meta-analysis by hand

How do we combine eight answers? A precise study should count more than a vague one. The weight of a study is one divided by its squared standard error:

$$w_i=\frac{1}{SE_i^2}\qquad b=\frac{\sum w_i b_i}{\sum w_i}\qquad SE=\frac{1}{\sqrt{\sum w_i}}$$

First only two groups, CEU and GIH:

| Group | Effect b | SE | Weight 1/SE² |
|---|---|---|---|
| CEU | 0.311 | 0.039 | 657 |
| GIH | 0.290 | 0.036 | 772 |

$$b=\frac{657\times(0.311)+772\times(0.290)}{657+772}=0.300\qquad SE=\frac{1}{\sqrt{1429}}=0.026$$

The combined effect lies between the two, closer to the more precise study, and its SE is smaller than both.

Now all eight. We also calculate **I²**, the share of the differences between studies that is *more* than chance. 0% means that the studies agree; above about 50% you should ask why they do not.


``` r
meta <- est[!is.na(b), { w <- 1 / se^2; m <- sum(w * b) / sum(w); Q <- sum(w * (b - m)^2); k <- .N
  .(studies = k, effect = round(m, 2), se = round(1 / sqrt(sum(w)), 3), p = signif(2 * pnorm(-abs(m) * sqrt(sum(w))), 1), I2 = paste0(round(100 * max(0, (Q - k + 1) / Q)), "%")) }, by = .(gene, SNP)]
meta
```

```
            gene        SNP studies effect    se     p  I2
1:         USP48 rs10753517       8   0.23 0.013 1e-66 50%
2:        ATP5MK  rs1891292       8  -0.47 0.040 7e-33 96%
3: NDUFB10_NAIVE rs16850728       8   0.09 0.027 6e-04 98%
```

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
est[, POP := factor(POP, rev(c("CEU", "GIH", "CHB", "JPT", "MEX", "LWK", "MKK", "YRI")))]
est[, title := factor(paste0(sub("_NAIVE", "", gene), ", ", SNP), unique(paste0(sub("_NAIVE", "", gene), ", ", SNP)))]
M <- merge(meta, unique(est[, .(SNP, title)]), by = "SNP")
p <- ggplot(est[!is.na(b)], aes(b, POP)) + geom_vline(xintercept = 0, linewidth = .4) + geom_vline(data = M[gene != "NDUFB10_NAIVE"], aes(xintercept = effect), colour = red, linetype = 2) + geom_errorbar(aes(xmin = b - 1.96 * se, xmax = b + 1.96 * se), width = 0, colour = grey, orientation = "y") +
  geom_point(aes(colour = POP), size = 2.2) + scale_colour_manual(values = pop_colors, guide = "none") + facet_wrap(~title, scales = "free_x") + labs(x = "Effect per copy (log2 units), with 95% confidence interval", y = NULL)
save_fig(p, "fig17_replication", 7.2, 2.6)
```


</details>

![Effects in eight populations](../figures/fig17_replication.png)

**Figure 1.** Forest plots. Each row is one population. Dashed red line: the combined effect. Left: a true effect, seen everywhere. Middle: an effect seen outside Africa only. Right: a false signal that exists in CEU only. A missing row means that nobody there carries the letter.

## The middle picture: when LD differs

The SNP near *ATP5MK* works in Europeans, Gujarati Indians, East Asians and Mexican Americans, but not in the three African groups. Is the biology different? Probably not. The more likely explanation is **LD**. The SNP on our list is only a *neighbour* of the causal variant. Outside Africa, the two travel together. In African populations, recombination has had more time to separate them, so the neighbour no longer tells us anything.

This is important for medicine. A list of SNPs discovered in Europeans may work less well for other people, even if the biology is the same ([Martin et al. 2019](https://doi.org/10.1038/s41588-019-0379-x)). Studies in diverse populations find more, and find it more precisely ([Wojcik et al. 2019](https://doi.org/10.1038/s41586-019-1310-4)).

We cannot *prove* this explanation with 14,000 SNPs. It is a hypothesis that dense data could test.

## Before you combine studies: harmonise

1. The **same effect allele** in all studies. If one study counted the other letter, change the sign of its effect.
2. The same build and the same strand.
3. The same scale of the trait.
4. λ close to 1 in each study.
5. No person in two studies.

Programs such as METAL do the calculation for all SNPs ([Willer et al. 2010](https://doi.org/10.1093/bioinformatics/btq340)).

## Replication rules

Write down before you start: the SNP, the effect allele and the direction. If you test 10 SNPs, use the limit 0.05/10. Expect a smaller effect than in the discovery (winner's curse). A replication that is "not significant" but goes in the same direction in a small sample is not a contradiction. It is weak evidence.

## Check yourself

1. Study 1: b = 0.20, SE = 0.05. Study 2: b = 0.10, SE = 0.10. What is the combined effect?
2. A SNP is significant in study 1 with b = +0.3 and in study 2 with b = −0.3. Is it replicated?

<details markdown="1">
<summary>Answers</summary>

1. Weights 400 and 100. b = (400 × 0.20 + 100 × 0.10) / 500 = 0.18.
2. No. First check whether both studies counted the same letter. If yes, the results contradict each other.

</details>

## References

- Martin AR, Kanai M, Kamatani Y, Okada Y, Neale BM, Daly MJ. Clinical use of current polygenic risk scores may exacerbate health disparities. *Nat Genet*. 2019;51(4):584-591. [doi:10.1038/s41588-019-0379-x](https://doi.org/10.1038/s41588-019-0379-x). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC6563838/). *A correction has been published.*
- Willer CJ, Li Y, Abecasis GR. METAL: fast and efficient meta-analysis of genomewide association scans. *Bioinformatics*. 2010;26(17):2190-1. [doi:10.1093/bioinformatics/btq340](https://doi.org/10.1093/bioinformatics/btq340). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC2922887/).
- Wojcik GL, Graff M, Nishimura KK, Tao R, Haessler J, Gignoux CR, et al. Genetic analyses of diverse populations improves discovery for complex traits. *Nature*. 2019;570(7762):514-518. [doi:10.1038/s41586-019-1310-4](https://doi.org/10.1038/s41586-019-1310-4). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC6785182/).

---

[← Chapter 16. Ancestry and relatives: PCs and mixed models](16_ancestry_and_relatives.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 18. From many SNPs to one locus →](18_from_many_snps_to_one_locus.md)
