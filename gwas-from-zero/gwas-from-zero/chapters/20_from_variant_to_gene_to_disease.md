---
title: "Chapter 20. From variant to gene to disease: colocalisation"
---

[← Chapter 19. Fine-mapping: which SNP does the work?](19_fine_mapping.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 21. Report it, repeat it, and go further →](21_report_it_repeat_it_and_go_further.md)

# Chapter 20. From variant to gene to disease: colocalisation

> **In one minute.** Our region changes the activity of *ORMDL3*. The same region is linked to **childhood asthma**. Is it the *same variant* that does both? **Colocalisation** answers this question with probabilities. Our answer will be honest, and not as simple as one might hope.

## Two fires in one street

Two houses in a street burn on the same night. One arsonist, or two? Being close together is not proof. You must compare the traces.

In a GWAS, two traits often have signals in the same region. There are two explanations. **One shared variant** changes the gene activity *and* the disease risk. That is what we hope for. Or **two different variants**, which are neighbours, act separately. Then the gene may have nothing to do with the disease.

## The asthma data

We use a published GWAS of childhood-onset asthma from UK Biobank: 13,962 people with asthma and 300,671 without ([Ferreira et al. 2019](https://doi.org/10.1016/j.ajhg.2019.02.022)). The region around *ORMDL3* is in the `data` folder.


``` r
as <- fread("../data/asthma_17q21.tsv")
as[order(P)][1:3]
```

```
          SNP  POS_b36  POS_b37 EA OA      EAF      OR        SE        P
1: rs11078926 35316502 38062976  G  A 0.530868 1.30274 0.0115828 2.1e-115
2:  rs2305480 35315722 38062196  G  A 0.530852 1.30271 0.0115828 2.3e-115
3: rs11078927 35317931 38064405  C  T 0.531154 1.30216 0.0115837 5.4e-115
```

The signal is enormous. Compare the numbers: over 300,000 people for asthma, about 100 for the gene activity.

## Step 1: harmonise

The two studies may have counted different letters. We flip the asthma effect where necessary, so that both refer to the same allele. For the odds ratio we work with its logarithm, because then flipping only changes the sign.


``` r
g <- fread("../results/gwas_ORMDL3.tsv")
m <- merge(g[CHR == 17], as[, .(SNP, EA, OA, OR, P_asthma = P)], by = "SNP")
m[, logOR := fcase(A1 == EA & A2 == OA, log(OR), A1 == OA & A2 == EA, -log(OR))]
sum(is.na(m$logOR))                                                  # SNPs whose letters do not fit: none may remain unexplained
```

```
[1] 0
```

``` r
ambiguous <- m[, paste0(A1, A2) %in% c("AT", "TA", "CG", "GC")]
sum(ambiguous)                                                       # A/T and C/G SNPs: strand cannot be checked, so we drop them
```

```
[1] 9
```

``` r
m <- m[!ambiguous & !is.na(logOR)]
m[, SE_asthma := abs(logOR) / qnorm(P_asthma / 2, lower.tail = FALSE)]
nrow(m)
```

```
[1] 189
```

(The file gives a standard error too. We recalculate it from the odds ratio and the p-value, so that all three agree.)

## Step 2: do the effects point the same way?


``` r
lead <- m[which.min(P)]
lead[, .(SNP, A1, effect_on_ORMDL3 = round(BETA, 2), asthma_OR = round(exp(logOR), 2), P_asthma)]
```

```
         SNP A1 effect_on_ORMDL3 asthma_OR P_asthma
1: rs9303281  A             0.28      1.29 2.2e-109
```

``` r
round(cor(m$BETA, m$logOR), 2)
```

```
[1] 0.91
```

Across the region, the letters that go with **more** *ORMDL3* also go with **more** asthma, and the two effects correlate strongly. This agrees with the original discovery ([Moffatt et al. 2007](https://doi.org/10.1038/nature06014)).

It is tempting to stop here and write "ORMDL3 causes asthma". But SNPs in strong LD repeat each other. So even two different variants in one block would give a correlation. This is why simple overlap is not enough, and methods must take LD into account ([Nica et al. 2010](https://doi.org/10.1371/journal.pgen.1000895)).

## Step 3: the formal test

The method *coloc* compares five stories ([Giambartolomei et al. 2014](https://doi.org/10.1371/journal.pgen.1004383)):

| Hypothesis | Meaning |
|---|---|
| H0 | No signal for either trait |
| H1 | A signal for gene activity only |
| H2 | A signal for asthma only |
| H3 | Both have a signal, but **different** variants |
| H4 | Both share **one** variant |


``` r
suppressPackageStartupMessages(library(coloc))
sdy <- fread("trait.txt")[, sd(ORMDL3)]
D1 <- m[, list(beta = BETA, varbeta = SE^2, snp = SNP, type = "quant", N = max(N), sdY = sdy)] |> as.list()
D2 <- m[, list(beta = logOR, varbeta = SE_asthma^2, snp = SNP, type = "cc", N = 314633, s = 13962 / 314633)] |> as.list()
for (k in c("type", "N", "sdY")) D1[[k]] <- D1[[k]][1]; for (k in c("type", "N", "s")) D2[[k]] <- D2[[k]][1]
capture.output(co <- coloc.abf(D1, D2)) |> invisible()
round(co$summary[-1], 3)
```

```
PP.H0.abf PP.H1.abf PP.H2.abf PP.H3.abf PP.H4.abf 
    0.000     0.000     0.001     0.639     0.360 
```

The result: **H3 = 64%, H4 = 36%**. The test is **undecided, and leans towards two different variants**. A usual limit to claim colocalisation is H4 above 80%, and we are far from it.

## Why? Look at the data


``` r
m[order(P_asthma)][1:3, .(SNP, P_ORMDL3 = signif(P, 2), P_asthma)]
```

```
          SNP P_ORMDL3 P_asthma
1: rs11078926  2.6e-07 2.1e-115
2:  rs2305480  2.6e-07 2.3e-115
3: rs11078927  2.6e-07 5.4e-115
```

``` r
m[order(P)][1:3, .(SNP, P_ORMDL3 = signif(P, 2), P_asthma)]
```

```
         SNP P_ORMDL3 P_asthma
1: rs9303281  1.9e-10 2.2e-109
2: rs7216389  3.2e-10 7.3e-111
3: rs7219923  3.2e-10 1.1e-109
```

The best asthma SNPs are not the best *ORMDL3* SNPs. For asthma the study is so large that small differences between SNPs become very clear. The best *ORMDL3* SNPs are strongly linked to asthma as well, but not at the very top.

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
z <- m[POS > 35.0e6 & POS < 35.6e6]; ta <- m[which.min(P_asthma)]; mk <- rbind(lead[, .(SNP, POS, P, P_asthma, k = "best for ORMDL3")], ta[, .(SNP, POS, P, P_asthma, k = "best for asthma")])
sc <- scale_fill_manual(values = c("best for ORMDL3" = purple, "best for asthma" = orange), name = NULL)
a <- ggplot(z, aes(POS / 1e6, -log10(P))) + geom_point(size = 1.1, colour = blue, alpha = .7) + geom_point(data = mk, aes(fill = k), shape = 23, size = 3.2) + sc + labs(x = NULL, y = expression(-log[10](p)), title = "ORMDL3 activity (about 100 people)", tag = "a") + theme(legend.position = "none")
b <- ggplot(z, aes(POS / 1e6, -log10(P_asthma))) + geom_point(size = 1.1, colour = red, alpha = .7) + geom_point(data = mk, aes(fill = k), shape = 23, size = 3.2) + sc + labs(x = "Chromosome 17 (Mb, build 36)", y = expression(-log[10](p)), title = "Childhood asthma (314,633 people)", tag = "b") + theme(legend.position = "none")
c <- ggplot(m, aes(-log10(P), -log10(P_asthma))) + geom_point(size = 1.1, colour = grey, alpha = .7) + geom_point(data = mk, aes(fill = k), shape = 23, size = 3.4) + sc + labs(x = expression("ORMDL3: " * -log[10](p)), y = expression("Asthma: " * -log[10](p)), title = "SNP against SNP", tag = "c") + theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
save_fig((a / b) | c, "fig20_colocalisation", 7.2, 3.9)
```


</details>

![Two traits in one region](../figures/fig20_colocalisation.png)

**Figure 1.** (a) Association with *ORMDL3* activity. (b) Association with childhood asthma in the same region. (c) Both p-values for each SNP. With one shared variant, the best SNP of both traits would sit together in the upper right corner.

## What can we conclude?

**We may say:** at 17q21, alleles associated with higher *ORMDL3* activity in these blood-derived cells are also associated with childhood asthma, and the two association patterns overlap strongly.

**We may not say:** a single shared variant is proven. The formal test does not support that claim.

**Possible reasons:** the region may contain several causal variants, which breaks the assumption of the method. The gene study has only about 100 people. The cells are not lung or airway cells. Other genes, such as *GSDMB*, are regulated by the same block ([Verlaan et al. 2009](https://doi.org/10.1016/j.ajhg.2009.08.007)). Each reason suggests a next experiment.

A result like this is normal in research. A student who reports it honestly is doing better science than one who hides it.

## Other ways to find the gene

| Method | Idea |
|---|---|
| **Nearest gene** | Simple, and right more often than one might expect; never proof |
| **Coding variant** | Does a SNP in the credible set change the protein? |
| **eQTL and colocalisation** | This chapter |
| **TWAS** | Tests predicted gene activity against the disease |
| **MAGMA / pathway analysis** | Do signals gather in genes with a common job? |
| **Mendelian randomisation** | Does changing the gene's activity change the disease? |
| **Experiments** | The only final answer |

Useful places to look up a SNP: the GWAS Catalog lists published associations ([Sollis et al. 2023](https://doi.org/10.1093/nar/gkac1010)).

## Check yourself

1. H3 = 5%, H4 = 93%. What do you conclude?
2. H0, H1 and H2 together have 90%. What does this mean?

<details markdown="1">
<summary>Answers</summary>

1. Strong support for one shared variant. The gene is a good candidate, still not proven.
2. At least one trait has too weak a signal. The test cannot decide. It is a question of power, not evidence against a shared variant.

</details>

## References

- Ferreira MAR, Mathur R, Vonk JM, Szwajda A, Brumpton B, Granell R, et al. Genetic Architectures of Childhood- and Adult-Onset Asthma Are Partly Distinct. *Am J Hum Genet*. 2019;104(4):665-684. [doi:10.1016/j.ajhg.2019.02.022](https://doi.org/10.1016/j.ajhg.2019.02.022). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC6451732/).
- Giambartolomei C, Vukcevic D, Schadt EE, Franke L, Hingorani AD, Wallace C, et al. Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. *PLoS Genet*. 2014;10(5):e1004383. [doi:10.1371/journal.pgen.1004383](https://doi.org/10.1371/journal.pgen.1004383). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC4022491/).
- Moffatt MF, Kabesch M, Liang L, Dixon AL, Strachan D, Heath S, et al. Genetic variants regulating ORMDL3 expression contribute to the risk of childhood asthma. *Nature*. 2007;448(7152):470-3. [doi:10.1038/nature06014](https://doi.org/10.1038/nature06014).
- Nica AC, Montgomery SB, Dimas AS, Stranger BE, Beazley C, Barroso I, et al. Candidate causal regulatory effects by integration of expression QTLs with complex trait genetic associations. *PLoS Genet*. 2010;6(4):e1000895. [doi:10.1371/journal.pgen.1000895](https://doi.org/10.1371/journal.pgen.1000895). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC2848550/).
- Sollis E, Mosaku A, Abid A, Buniello A, Cerezo M, Gil L, et al. The NHGRI-EBI GWAS Catalog: knowledgebase and deposition resource. *Nucleic Acids Res*. 2023;51(D1):D977-D985. [doi:10.1093/nar/gkac1010](https://doi.org/10.1093/nar/gkac1010). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC9825413/).
- Verlaan DJ, Berlivet S, Hunninghake GM, Madore AM, Larivière M, Moussette S, et al. Allele-specific chromatin remodeling in the ZPBP2/GSDMB/ORMDL3 locus associated with the risk of asthma and autoimmune disease. *Am J Hum Genet*. 2009;85(3):377-93. [doi:10.1016/j.ajhg.2009.08.007](https://doi.org/10.1016/j.ajhg.2009.08.007). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC2771592/).

---

[← Chapter 19. Fine-mapping: which SNP does the work?](19_fine_mapping.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 21. Report it, repeat it, and go further →](21_report_it_repeat_it_and_go_further.md)
