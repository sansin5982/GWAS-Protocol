---
title: "Chapter 1. The question a GWAS asks"
---

[Contents](../index.md) &nbsp;·&nbsp; [Chapter 2. DNA, genes and genotypes →](02_dna_genes_and_genotypes.md)

# Chapter 1. The question a GWAS asks

> **In one minute.** A genome-wide association study (GWAS) compares the DNA of many people at hundreds of thousands of positions and asks, at each one: *do people who carry this letter have more of the trait?* It is a search. It tells you **where** in the genome to look, not yet **why**.

## Think of a city with a water problem

Some houses in a city have brown water. You do not know which pipe is broken. So you check every street and ask whether houses connected to it have more brown water. Most streets show nothing. One street stands out. You have not seen the broken pipe, but you know where to dig.

A GWAS works the same way. The houses are people, the brown water is the trait, and the streets are positions in the DNA.

## Four words you need now

**Trait** (or *phenotype*): anything you can measure in a person, such as height, blood sugar or having asthma.

**SNP** (say "snip"): a single position in the DNA where people differ. Some people have the letter C there, others have T.

**Association**: people with one letter have, on average, more or less of the trait than people with the other letter.

**Genome-wide**: we test positions across all chromosomes, without guessing first which gene matters. That is the great strength of the method. Older studies picked a favourite gene, and most of those claims did not survive.

## A real example, start to finish

This book follows one real story. *ORMDL3* is a gene on chromosome 17. In 2007 researchers found that variants near it are linked to **childhood asthma**, and that the same variants change how active the gene is ([Moffatt et al. 2007](https://doi.org/10.1038/nature06014)).

Our trait is the **activity of ORMDL3**: how much RNA the gene produces in blood-derived cells. It was measured in the same people whose DNA we use ([Montgomery et al. 2010](https://doi.org/10.1038/nature08903); [Stranger et al. 2012](https://doi.org/10.1371/journal.pgen.1002639)). Gene activity is a very good trait for learning, because one variant can have a large effect. So a small study of about 100 people can find a true signal. For diseases, effects are far smaller and studies need tens of thousands of people.

Here is one SNP, rs7216389, in our data. Everyone has two letters, one from each parent:


``` r
d <- fread("../data/example_rs7216389.tsv")
d[, .(people = .N, mean_ORMDL3 = round(mean(ORMDL3), 2)), keyby = genotype]
```

```
   genotype people mean_ORMDL3
1:       CC     25        9.11
2:       CT     59        9.38
3:       TT     23        9.65
```

Each T goes together with more *ORMDL3*. A GWAS does this for every SNP and draws all results in one picture.

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
a <- ggplot(d, aes(genotype, ORMDL3)) + geom_boxplot(outlier.shape = NA, width = .5, colour = grey) +
  geom_jitter(width = .12, height = 0, size = 1.1, colour = blue, alpha = .8) +
  labs(x = "Genotype at rs7216389", y = "ORMDL3 activity (log2)", title = "One SNP", tag = "a")
g <- fread("../data/example_manhattan.tsv")
b <- manhattan(g, "All SNPs: the tall tower on chromosome 17 is ORMDL3", thin = 1) + labs(tag = "b")
save_fig(a + b + plot_layout(widths = c(1, 2.4)), "fig01_question", 7.2, 2.9)
```


</details>

![Genotype and trait at one SNP, and a Manhattan plot](../figures/fig01_question.png)

**Figure 1.** (a) *ORMDL3* activity in 107 people, grouped by genotype. One point is one person. (b) A **Manhattan plot**. One point is one SNP. The horizontal axis is the position in the genome. The higher the point, the harder it is to explain by chance. The dashed line is the accepted limit for a genome-wide discovery.

**How to read panel b.** Look for *towers*, not single points. Neighbouring SNPs travel together through the generations (Chapter 3), so a true signal usually lifts a whole group of points. In this book you will build this picture yourself.

## The path from DNA to discovery

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
s <- data.table(step = 1:6, y = 0, title = c("Learn the\nbasics", "Set up", "Clean the\ndata (QC)", "Fill the gaps\n(imputation)", "Test", "Explain"),
                ch = c("Ch. 1–5", "Ch. 6", "Ch. 7–10", "Ch. 11–12", "Ch. 13–17", "Ch. 18–21"),
                q = c("What is a SNP?\nA p-value?", "Files, PLINK,\ncommand line", "Which people and\nSNPs can I trust?", "What about SNPs we\ndid not measure?", "Which SNPs go\nwith the trait?", "Which variant?\nWhich gene?"))
p <- ggplot(s, aes(step, y)) + geom_tile(aes(fill = factor(step)), width = .86, height = .8, alpha = .14) +
  geom_text(aes(label = title, colour = factor(step)), fontface = "bold", size = 3, y = .12, lineheight = .95) + geom_text(aes(label = ch), size = 2.6, y = -.24, colour = grey) +
  geom_text(aes(label = q), size = 2.5, y = -.72, lineheight = .95) + geom_segment(data = s[step < 6], aes(x = step + .44, xend = step + .56, yend = y), arrow = arrow(length = unit(1.6, "mm")), linewidth = .4) +
  scale_colour_manual(values = c(blue, teal, orange, purple, red, "#333333")) + scale_fill_manual(values = c(blue, teal, orange, purple, red, "#333333")) +
  coord_cartesian(ylim = c(-1, .45)) + theme_void() + theme(legend.position = "none")
save_fig(p, "fig01_roadmap", 7.2, 1.7)
```


</details>

![Road map of the book](../figures/fig01_roadmap.png)

**Figure 2.** The six steps of a GWAS and the chapters that cover them.

## What a GWAS cannot tell you

**It does not prove cause.** The SNP with the best p-value is often only a neighbour of the true one. **It does not predict one person's future.** Effects are averages. **It does not cover everybody by default.** Most large studies come from people of European ancestry, and results do not always transfer ([Martin et al. 2019](https://doi.org/10.1038/s41588-019-0379-x)). This book therefore also uses data from Gujarati Indian, East Asian, Mexican-American and African people.

## Check yourself

1. In Figure 1a, does every person with TT have more *ORMDL3* than every person with CC?
2. Why do we look for a tower and not for one high point?

<details markdown="1">
<summary>Answers</summary>

1. No. The groups overlap. An association is about averages.
2. Neighbouring SNPs are inherited together, so a true signal lifts several of them. A single high point is often a measurement error.

</details>

## References

- Martin AR, Kanai M, Kamatani Y, Okada Y, Neale BM, Daly MJ. Clinical use of current polygenic risk scores may exacerbate health disparities. *Nat Genet*. 2019;51(4):584-591. [doi:10.1038/s41588-019-0379-x](https://doi.org/10.1038/s41588-019-0379-x). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC6563838/). *A correction has been published.*
- Moffatt MF, Kabesch M, Liang L, Dixon AL, Strachan D, Heath S, et al. Genetic variants regulating ORMDL3 expression contribute to the risk of childhood asthma. *Nature*. 2007;448(7152):470-3. [doi:10.1038/nature06014](https://doi.org/10.1038/nature06014).
- Montgomery SB, Sammeth M, Gutierrez-Arcelus M, Lach RP, Ingle C, Nisbett J, et al. Transcriptome genetics using second generation sequencing in a Caucasian population. *Nature*. 2010;464(7289):773-7. [doi:10.1038/nature08903](https://doi.org/10.1038/nature08903). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC3836232/).
- Stranger BE, Montgomery SB, Dimas AS, Parts L, Stegle O, Ingle CE, et al. Patterns of cis regulatory variation in diverse human populations. *PLoS Genet*. 2012;8(4):e1002639. [doi:10.1371/journal.pgen.1002639](https://doi.org/10.1371/journal.pgen.1002639). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC3330104/).

---

[Contents](../index.md) &nbsp;·&nbsp; [Chapter 2. DNA, genes and genotypes →](02_dna_genes_and_genotypes.md)
