---
title: "Chapter 11. Imputation: the idea"
---

[← Chapter 10. Ancestry: finding structure with PCA](10_ancestry.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 12. Imputation in practice, and how good it is →](12_imputation_in_practice_and_how_good_it_is.md)

# Chapter 11. Imputation: the idea

> **In one minute.** A chip reads only a part of the common variants. Because neighbouring letters travel together, we can **fill in the unread ones** by comparing each person with fully read chromosomes of other people. This is imputation. It gives more SNPs, a clearer picture, and a common language between studies that used different chips.

## A game you already know

Read this sentence: *"The c_t sat on the m_t."* You filled the gaps without effort, because you know many English sentences. Imputation fills gaps in DNA in the same way. The "known sentences" are chromosomes of people who were read completely. They form the **reference panel**.

## Why it is necessary

**More SNPs.** A chip reads some hundred thousand SNPs. After imputation, a study has millions ([Marchini & Howie 2010](https://doi.org/10.1038/nrg2796); [Das et al. 2016](https://doi.org/10.1038/ng.3656)).

**Different chips become comparable.** Study A measured one set of SNPs, study B another. After imputation both have the same list, and they can be combined in a meta-analysis (Chapter 17).

**A sharper signal.** The true causal SNP may not be on the chip. Imputation brings it into the analysis.

## Step 1: phasing

Your genotype tells us "C and T here" and "A and G there". It does not say which letters sit on the *same* chromosome:

```text
either   mother: C ... A     father: T ... G
or       mother: C ... G     father: T ... A
```

One continuous copy is called a **haplotype**. Working out the two haplotypes is **phasing**. The computer does it by preferring combinations that are often seen in other people ([Browning et al. 2021](https://doi.org/10.1016/j.ajhg.2021.08.005)).

## Step 2: copying from the reference

Now compare one phased chromosome with the reference panel. Our chromosomes are **mosaics**: pieces from different ancestors, joined by recombination. The program walks along the chromosome and asks at each point: *which reference chromosomes does this one look like here?* Then it copies the missing letters from them.

This is done with a **hidden Markov model**. The name sounds hard, but the idea is simple. "Hidden" means that we do not see which reference chromosome is being copied. "Markov" means that the next step depends only on where we are now. Staying with the same reference is likely; switching is possible but costs something.

## Step 3: a dosage with doubt

The program does not say "TT". It gives probabilities. For example, 0% CC, 10% CT and 90% TT. We turn this into an **expected dosage**:

$$\text{dosage}=0\times0.00+1\times0.10+2\times0.90=1.90$$

A dosage of 1.90 means "almost surely TT". In the GWAS we use this number directly. So the uncertainty stays in the analysis, which is better than rounding to 2.

## See it with real chromosomes

We prepare a test that we can check. We take chromosome 17 of our people and split them into two groups. Each group will serve once as the reference for the other.


``` bash
export _JAVA_OPTIONS=""
plink2 --bfile qc4 --chr 17 --make-bed --out chr17 > /dev/null
# Put every second person into group A, the others into group B
awk 'NR % 2 == 1 {print $1, $2}' chr17.fam > groupA.txt
awk 'NR % 2 == 0 {print $1, $2}' chr17.fam > groupB.txt
wc -l groupA.txt groupB.txt | head -2
for g in A B; do
  plink2 --bfile chr17 --keep group$g.txt --export vcf bgz id-paste=iid --out full$g > /dev/null   # all SNPs: the truth
  beagle gt=full$g.vcf.gz out=phased$g seed=1 nthreads=2 > /dev/null 2>&1                          # phase it: the reference panel
done
ls -1 phased*.vcf.gz
```

```
  56 groupA.txt
  55 groupB.txt
phasedA.vcf.gz
phasedB.vcf.gz
```

**Beagle** does the phasing and the imputation ([Browning et al. 2018](https://doi.org/10.1016/j.ajhg.2018.07.015)). A `.vcf.gz` file is the standard text format for variants, compressed. In a phased file, `0|1` means: first chromosome letter 0, second chromosome letter 1.

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
v <- fread(cmd = "zcat phasedA.vcf.gz | grep -v '^##'"); w <- v[POS > 35.28e6 & POS < 35.36e6]
hap <- function(x) unlist(tstrsplit(x, "|", fixed = TRUE, type.convert = TRUE)); ids <- names(w)[-(1:9)]
H <- do.call(rbind, lapply(ids, function(i) do.call(rbind, strsplit(w[[i]], "|", fixed = TRUE)) |> t() |> apply(2, as.integer)))
set.seed(4); tgt <- 21; ref <- H[-c(tgt, tgt + (tgt %% 2) * 2 - 1), ]; near <- order(rowSums(abs(sweep(ref, 2, H[tgt, ])))); ref <- ref[c(near[1:2], sample(near[-(1:10)], 6)), ]
keep <- seq(1, ncol(H), 5); part <- H[tgt, ]; part[-keep] <- NA
M <- rbind(ref[sample(8), ], NA, part, H[tgt, ]); lab <- c(paste("Reference", 1:8), "", "Person: chip only", "Person: filled in")
m <- data.table(y = rep(seq_len(nrow(M)), ncol(M)), x = rep(seq_len(ncol(M)), each = nrow(M)), v = c(M)); m <- m[y != 9]
m[, k := fifelse(is.na(v), "not read", fifelse(v == 1, "letter 1", "letter 0"))]
p <- ggplot(m, aes(x, y, fill = k)) + geom_tile(colour = "white", linewidth = .25) + scale_fill_manual(values = c("letter 0" = "#9DC3E3", "letter 1" = red, "not read" = "grey93"), name = NULL) + scale_y_reverse(breaks = c(1:8, 10, 11), labels = lab[-9]) +
  labs(x = paste(ncol(H), "neighbouring SNPs near ORMDL3"), y = NULL) + theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_blank(), legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
save_fig(p, "fig11_haplotypes", 6.6, 2.7)
```


</details>

![Real haplotypes near ORMDL3](../figures/fig11_haplotypes.png)

**Figure 1.** Real chromosomes near *ORMDL3*. Each row is one chromosome, each column one SNP. Top: eight chromosomes from the reference group. Bottom: one chromosome of another person, first as a sparse chip would read it, then complete. Can you find the reference rows that match the few coloured squares? They show what the grey squares should be.

## Which reference panel?

The panel should be **large** and contain people who are **genetically similar** to yours. A letter that nobody in the panel carries can never be imputed.

| Panel | People | Good for |
|---|---|---|
| HapMap 3 ([HapMap 3 Consortium 2010](https://doi.org/10.1038/nature09298)) | 1,184 from 11 populations | Learning, history |
| 1000 Genomes ([1000 Genomes Project Consortium 2015](https://doi.org/10.1038/nature15393)) | 2,504 from 26 populations | Diverse samples; small enough for a laptop, one chromosome at a time |
| TOPMed ([Taliun et al. 2021](https://doi.org/10.1038/s41586-021-03205-y)) | Tens of thousands, diverse | Rare variants; used through a web server |

For Indian participants, check how many South Asian genomes a panel contains before you choose. The 1000 Genomes panel includes several South Asian groups.

## Check yourself

1. Probabilities are 0.25 for CC, 0.5 for CT and 0.25 for TT. What is the dosage of T? What does it tell you?
2. Why is it difficult to impute a variant that 1 person in 5,000 carries?

<details markdown="1">
<summary>Answers</summary>

1. 1.0. But here the program is only guessing: these are the Hardy–Weinberg shares for a frequency of 50%.
2. The reference panel contains very few chromosomes that carry it, perhaps none.

</details>

## References

- 1000 Genomes Project Consortium, Auton A, Brooks LD, Durbin RM, Garrison EP, Kang HM, et al. A global reference for human genetic variation. *Nature*. 2015;526(7571):68-74. [doi:10.1038/nature15393](https://doi.org/10.1038/nature15393). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC4750478/).
- Browning BL, Zhou Y, Browning SR. A One-Penny Imputed Genome from Next-Generation Reference Panels. *Am J Hum Genet*. 2018;103(3):338-348. [doi:10.1016/j.ajhg.2018.07.015](https://doi.org/10.1016/j.ajhg.2018.07.015). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC6128308/).
- Browning BL, Tian X, Zhou Y, Browning SR. Fast two-stage phasing of large-scale sequence data. *Am J Hum Genet*. 2021;108(10):1880-1890. [doi:10.1016/j.ajhg.2021.08.005](https://doi.org/10.1016/j.ajhg.2021.08.005). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC8551421/).
- Das S, Forer L, Schönherr S, Sidore C, Locke AE, Kwong A, et al. Next-generation genotype imputation service and methods. *Nat Genet*. 2016;48(10):1284-1287. [doi:10.1038/ng.3656](https://doi.org/10.1038/ng.3656). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC5157836/).
- International HapMap 3 Consortium, Altshuler DM, Gibbs RA, Peltonen L, Altshuler DM, Gibbs RA, et al. Integrating common and rare genetic variation in diverse human populations. *Nature*. 2010;467(7311):52-8. [doi:10.1038/nature09298](https://doi.org/10.1038/nature09298). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC3173859/).
- Marchini J, Howie B. Genotype imputation for genome-wide association studies. *Nat Rev Genet*. 2010;11(7):499-511. [doi:10.1038/nrg2796](https://doi.org/10.1038/nrg2796).
- Taliun D, Harris DN, Kessler MD, Carlson J, Szpiech ZA, Torres R, et al. Sequencing of 53,831 diverse genomes from the NHLBI TOPMed Program. *Nature*. 2021;590(7845):290-299. [doi:10.1038/s41586-021-03205-y](https://doi.org/10.1038/s41586-021-03205-y). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC7875770/).

---

[← Chapter 10. Ancestry: finding structure with PCA](10_ancestry.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 12. Imputation in practice, and how good it is →](12_imputation_in_practice_and_how_good_it_is.md)
