---
title: "Chapter 15. Reading the pictures: Manhattan, QQ and λ"
---

[← Chapter 14. Case–control GWAS: yes/no traits](14_case_control_gwas.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 16. Ancestry and relatives: PCs and mixed models →](16_ancestry_and_relatives.md)

# Chapter 15. Reading the pictures: Manhattan, QQ and λ

> **In one minute.** The **Manhattan plot** shows *where* the signals are. The **QQ plot** shows *whether the whole analysis can be trusted*. The number **λ** (lambda) summarises the QQ plot: close to 1 is good.

## The Manhattan plot

The vertical axis is −log₁₀(p). It turns tiny numbers into heights:

| p-value | 0.1 | 0.01 | 0.001 | 5 × 10⁻⁸ |
|---|---|---|---|---|
| −log₁₀(p) | 1 | 2 | 3 | 7.3 |

**What a good plot looks like.** Most points stay below 5 or so. Real signals are towers with many points.

**What a bad plot looks like.** Single points float high above empty space: probably badly read SNPs. Or the whole plot is lifted: probably confounding.

## The QQ plot

If no SNP has any effect, p-values are spread evenly between 0 and 1. Then we know what the smallest of a million p-values should be: about one in a million. The second smallest should be about two in a million, and so on.

The QQ plot compares, from the largest to the smallest, **what we expect by chance** with **what we observe**.

| Shape | Meaning |
|---|---|
| Points on the diagonal | Nothing but chance |
| On the diagonal, then a lift at the right end | **Healthy**: a few real signals |
| The points leave the diagonal early | Confounding, relatives, or a trait with thousands of small effects |
| Points below the diagonal | Something is too cautious: few people, rare SNPs or a wrong model |

## λ, by hand

Turn each p-value into a chi-square value. By chance, half of these values lie above 0.455. λ compares our middle value with this number ([Devlin & Roeder 1999](https://doi.org/10.1111/j.0006-341x.1999.00997.x)):

$$\lambda=\frac{\text{median of our chi-square values}}{0.455}$$


``` r
g <- fread("../results/gwas_ORMDL3.tsv")
chi <- qchisq(g$P, df = 1, lower.tail = FALSE)
median(chi)
```

```
[1] 0.4539555
```

``` r
round(median(chi) / qchisq(0.5, 1), 3)
```

```
[1] 0.998
```

$$\lambda=\frac{0.4540}{0.4549}=0.998$$

This is practically 1. The typical SNP behaves exactly as chance predicts, and only the tower on chromosome 17 stands out.

## A sick example for comparison

Here is what happens if we analyse a different gene, *ATP5MK*, in people from **eight populations together** and *forget* about ancestry. The next chapter explains it.


``` bash
cat ../data/traits_hapmap3.tsv | cut -f1,8 | sed '1s/IID/#IID/' > atp.txt
awk '{print 0, $2, $3, $4, $5, $6}' world.fam > w.fam; cp world.bed w.bed; cp world.bim w.bim
plink2 --bfile w --autosome --maf 0.01 --pheno atp.txt --require-pheno --glm allow-no-covars --out sick | grep -E "quantitative|remaining after"
```

```
1 quantitative phenotype loaded (707 values).
707 samples (350 females, 357 males; 707 founders) remaining after main
707 quantitative phenotype values remaining after main filters.
14244 variants remaining after main filters.
```


``` r
s <- fread("sick.ATP5MK.glm.linear")[!is.na(P)]
c(lambda = round(lambda(s$P), 2), significant = sum(s$P < 5e-8), tested = nrow(s))
```

```
     lambda significant      tested 
       6.32      448.00    14244.00 
```

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
a <- qq(g$P, sprintf("Healthy: ORMDL3, λ = %.2f", l1)) + labs(tag = "a")
b <- qq(s$P, sprintf("Sick: ATP5MK, λ = %.1f", lambda(s$P)), red) + labs(tag = "b")
m <- manhattan(s[, .(CHR = `#CHROM`, POS, P)], "Sick: \"discoveries\" on every chromosome") + labs(tag = "c")
save_fig((a + b) / m + plot_layout(heights = c(1.15, 1)), "fig15_qq", 6.6, 5)
```


</details>

![Healthy and sick QQ plots](../figures/fig15_qq.png)

**Figure 1.** (a) QQ plot of our *ORMDL3* GWAS. Grey: the range expected by chance. (b) The same plot for *ATP5MK* in eight populations without correction for ancestry. (c) Its Manhattan plot.

448 of 14,244 SNPs look "genome-wide significant". It would be a fantastic paper, and completely wrong.

## λ is not always bad news

A trait such as height is influenced by thousands of variants. In a study of 500,000 people, nearly all SNPs are close to one of them, so λ is far above 1 for an *honest* reason. How can you tell the two cases apart?

**LD Score regression** separates them ([Bulik-Sullivan et al. 2015](https://doi.org/10.1038/ng.3211)). True signals are stronger for SNPs with many LD neighbours, because such SNPs "hear" more causal variants. Confounding does not care about LD. The method draws a line through test statistic and number of neighbours. The **intercept** shows the confounding: close to 1 is good. The **slope** shows the heritability. It needs a large study, so we cannot run it here.

**Do not divide all results by a large λ and move on.** That is an old habit. Find the cause and fix the model.

## Check yourself

1. λ = 1.00, but no SNP is significant. Is the study bad?
2. λ = 1.25 in a study of 2,000 people. What do you check first?

<details markdown="1">
<summary>Answers</summary>

1. No. The analysis is well calibrated. Probably the study is too small for the effects.
2. Ancestry, relatives, and laboratory batches. With 2,000 people, many small effects hardly raise λ.

</details>

## References

- Bulik-Sullivan BK, Loh PR, Finucane HK, Ripke S, Yang J, Schizophrenia Working Group of the Psychiatric Genomics Consortium, et al. LD Score regression distinguishes confounding from polygenicity in genome-wide association studies. *Nat Genet*. 2015;47(3):291-5. [doi:10.1038/ng.3211](https://doi.org/10.1038/ng.3211). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC4495769/).
- Devlin B, Roeder K. Genomic control for association studies. *Biometrics*. 1999;55(4):997-1004. [doi:10.1111/j.0006-341x.1999.00997.x](https://doi.org/10.1111/j.0006-341x.1999.00997.x).

---

[← Chapter 14. Case–control GWAS: yes/no traits](14_case_control_gwas.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 16. Ancestry and relatives: PCs and mixed models →](16_ancestry_and_relatives.md)
