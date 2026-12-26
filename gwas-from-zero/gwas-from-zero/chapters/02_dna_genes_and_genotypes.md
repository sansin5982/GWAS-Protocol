---
title: "Chapter 2. DNA, genes and genotypes"
---

[← Chapter 1. The question a GWAS asks](01_the_question_a_gwas_asks.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 3. How variants behave in a population →](03_how_variants_behave_in_a_population.md)

# Chapter 2. DNA, genes and genotypes

> **In one minute.** You have two copies of each chromosome. At a SNP you therefore carry two letters. If we count how many copies of one chosen letter you have, we get **0, 1 or 2**. That number is all a GWAS needs.

## DNA is a very long recipe book

DNA is a text written with four letters: A, C, G and T. The human text has about 3 billion letters. It is divided into volumes, the **chromosomes**. You have 23 pairs: 22 ordinary pairs, called **autosomes**, and one pair of sex chromosomes (XX or XY).

You received one volume of each pair from your mother and one from your father. So you own **two copies** of nearly every recipe.

## Genes and gene activity

A **gene** is one recipe, usually for a protein. A cell does not cook all recipes all the time. It first makes working copies of the ones it needs. These copies are **RNA**. The number of copies is the **expression** or activity of the gene. Our trait in this book is the expression of *ORMDL3*.

Most of the DNA lies **between** genes. Some of that text works like a dimmer switch: it decides how strongly a nearby gene is used. Most GWAS signals fall in this kind of region and not inside the protein recipe.

## SNP, allele, genotype

A **SNP** is a position where people differ by one letter. The possible letters are the **alleles**. Your two alleles together are your **genotype**.

If the alleles are C and T, three genotypes are possible: CC, CT and TT. A person with two equal letters is **homozygous**. A person with two different letters is **heterozygous**.

SNPs have names such as rs7216389. The name is only a catalogue number.

## Dosage: turning letters into a number

Computers cannot average "CT". So we choose one allele, called the **effect allele**, and count it.

| Genotype | Copies of T (dosage) |
|---|---|
| CC | 0 |
| CT | 1 |
| TT | 2 |


``` r
d <- fread("../data/example_rs7216389.tsv")
head(d, 5)
```

```
       IID genotype dosage ORMDL3
1: NA06984       TT      2 9.3248
2: NA06985       CT      1 9.5875
3: NA06986       CT      1 9.5577
4: NA06989       TT      2 9.4888
5: NA06993       CC      0 8.8654
```

We now ask a simple question: *how much does the trait change for each extra copy of T?* This is the **additive model**. It assumes that the step from 0 to 1 is as large as the step from 1 to 2. It is the standard, because it works well even when it is not perfectly true.

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
seg <- data.table(x = c(0, 3.2, 6.4), g = c("C / C", "C / T", "T / T"), m = c("C", "C", "T"), f = c("C", "T", "T"), n = 0:2)
p <- ggplot(seg) +
  geom_segment(aes(x = x, xend = x + 2, y = 3), linewidth = 3.2, colour = "#8FB8DA", lineend = "round") + geom_segment(aes(x = x, xend = x + 2, y = 2.3), linewidth = 3.2, colour = "#E9A6A0", lineend = "round") +
  geom_label(aes(x + 1, 3, label = m, fill = m), size = 3.2, colour = "white", fontface = "bold") + geom_label(aes(x + 1, 2.3, label = f, fill = f), size = 3.2, colour = "white", fontface = "bold") +
  geom_text(aes(x + 1, 3.65, label = g), size = 3.4) + geom_text(aes(x + 1, 1.55, label = paste("dosage of T =", n)), size = 3.2) +
  geom_text(data = data.table(x = -.25, y = c(3, 2.3), l = c("from mother", "from father")), aes(x, y, label = l), hjust = 1, size = 2.8, colour = grey) +
  scale_fill_manual(values = c(C = blue, T = red), guide = "none") + coord_cartesian(xlim = c(-1.6, 8.6), ylim = c(1.3, 3.9)) + theme_void()
save_fig(p, "fig02_dosage", 6.2, 1.8)
```


</details>

![From two chromosomes to a dosage](../figures/fig02_dosage.png)

**Figure 1.** Each person has two copies of the chromosome. Counting one chosen allele gives the dosage.

## Two traps with letters

**Which allele was counted?** "The effect is 0.27" means nothing without "per copy of **T**". If you count C instead, the effect becomes −0.27. Always report the effect allele.

**Which strand was read?** DNA has two strands. Where one has A, the other has T, and C pairs with G. One laboratory may write a SNP as A/G and another as T/C, and both are right. SNPs with alleles A/T or C/G are the dangerous ones, because they look the same from both sides. We return to this in Chapter 12.

Another word you will meet is **build**. It is the edition of the genome map, like an edition of a book. Page numbers change between editions. Our files use build 36 (also called hg18). Newer studies use build 37 or 38. Never mix positions from two builds.

## Check yourself

1. A person has genotype CT. What is the dosage of C? Of T?
2. A paper says "effect 0.5 per copy of A". Your file counts G. Which effect should you expect?

<details markdown="1">
<summary>Answers</summary>

1. One and one.
2. −0.5 per copy of G.

</details>

---

[← Chapter 1. The question a GWAS asks](01_the_question_a_gwas_asks.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 3. How variants behave in a population →](03_how_variants_behave_in_a_population.md)
