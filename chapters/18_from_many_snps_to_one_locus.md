---
title: "Chapter 18. From many SNPs to one locus"
---

[← Chapter 17. Replication and meta-analysis](17_replication_and_meta_analysis.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 19. Fine-mapping: which SNP does the work? →](19_fine_mapping.md)

# Chapter 18. From many SNPs to one locus

> **In one minute.** A GWAS gives a list of significant SNPs, but most are copies of the same signal. We group them into **loci**, choose a **lead SNP** for each, draw the neighbourhood, and test whether a **second, independent signal** is hiding there.

## Clumping: one leader per group

**Clumping** takes the SNP with the smallest p-value and puts all SNPs in LD with it into its group. Then it takes the best SNP that is left, and so on.


``` bash
cp ../results/gwas_ORMDL3.tsv g.tsv
plink --bfile qc4 --clump g.tsv --clump-snp-field SNP --clump-field P --clump-p1 5e-8 --clump-p2 1e-4 --clump-r2 0.1 --clump-kb 1000 --out clump > /dev/null
awk 'NF {print $1, $3, $4, $5, $6}' clump.clumped
```

```
CHR SNP BP P TOTAL
17 rs9303281 35327572 1.86e-10 130
```

`--clump-p1` is the limit for a leader, `--clump-r2 0.1` the LD that makes a SNP a member of the group, and `--clump-kb` the maximum distance. All significant SNPs form **one group**: one locus, one lead SNP.

## The regional plot

This is the most useful figure of any GWAS paper. It zooms into the locus. The colour shows the LD with the lead SNP.


``` r
g <- fread("../results/gwas_ORMDL3.tsv"); lead <- g[which.min(P)]
system(paste("plink --bfile qc4 --ld-snp", lead$SNP, "--r2 --ld-window-kb 1000 --ld-window 99999 --ld-window-r2 0 --out lead > /dev/null"))
ld <- fread("lead.ld")[, .(SNP = SNP_B, r2 = R2)]
reg <- merge(g[CHR == 17 & POS > 34.9e6 & POS < 35.75e6], ld, by = "SNP")
reg[order(P)][1:6, .(SNP, POS, A1, BETA = round(BETA, 3), P = signif(P, 2), r2 = round(r2, 2))]
```

```
         SNP      POS A1   BETA       P   r2
1: rs9303281 35327572  A  0.278 1.9e-10 1.00
2: rs7216389 35323475  T  0.271 3.2e-10 1.00
3: rs7219923 35328044  T  0.271 3.2e-10 1.00
4: rs7224129 35328952  A  0.271 3.2e-10 1.00
5:  rs869402 35321569  C  0.271 3.2e-10 1.00
6: rs4378650 35334391  A -0.275 3.5e-10 0.85
```

## Is there a second signal?

Imagine two singers in one room. While the loud one sings, you cannot hear the quiet one. **Conditional analysis** asks the loud one to be silent: we put the lead SNP into the model as a covariate and test all other SNPs again.


``` bash
LEAD=$(awk 'NF && $1 == 17 {print $3}' clump.clumped)
plink2 --bfile qc4 --chr 17 --from-mb 34.9 --to-mb 35.75 --pheno trait.txt --pheno-name ORMDL3 --covar covar.txt --covar-variance-standardize --condition $LEAD --glm hide-covar --out cond > /dev/null
awk 'NR > 1 && $NF == "."' cond.ORMDL3.glm.linear | sort -g -k15 | head -2 | cut -f2,3,12,13,15
```

```
34913995	rs6503518	-0.0816959	0.0417788	0.0533221
34917969	rs7225096	-0.0816959	0.0417788	0.0533221
```

The best remaining p-value is 0.053. We tested 197 SNPs here, so a second signal would need about p < 3e-04. **No second signal is visible** in our small sample. That does not prove that there is none: with 106 people we can only see strong effects.

If you have only summary statistics and not the genotypes, the COJO method in GCTA does the same with a reference panel for LD ([Yang et al. 2012](https://doi.org/10.1038/ng.2213)).

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
genes <- fread("../data/genes_17q21_b36.tsv")[, .(g = gene, s = start / 1e6, e = end / 1e6, y = rep(4:1, length.out = .N))]
base <- list(scale_fill_stepsn(colours = c("#1F3B73", "#6BAED6", "#4DAF4A", orange, red), breaks = c(.2, .4, .6, .8), limits = 0:1, name = "r² with\nthe lead"), coord_cartesian(xlim = c(34.9, 35.75)))
a <- ggplot(reg, aes(POS / 1e6, -log10(P), fill = r2)) + geom_hline(yintercept = -log10(5e-8), linetype = 2, colour = red, linewidth = .4) + geom_point(shape = 21, size = 1.7, stroke = .2) + geom_point(data = reg[SNP == lead$SNP], shape = 23, size = 3.4, fill = purple) + annotate("text", x = lead$POS / 1e6 + .02, y = -log10(lead$P) + .1, label = lead$SNP, hjust = 0, size = 2.9) + base + labs(x = NULL, y = expression(-log[10](p)), title = "All SNPs at 17q21", tag = "a")
co2 <- merge(co[, .(SNP = ID, POS, P)], ld, by = "SNP"); b <- ggplot(co2, aes(POS / 1e6, -log10(P), fill = r2)) + geom_point(shape = 21, size = 1.7, stroke = .2) + base + ylim(0, 11) + labs(x = NULL, y = expression(-log[10](p)), title = "After taking out the lead SNP", tag = "b") + theme(legend.position = "none")
c <- ggplot(genes) + geom_segment(aes(x = s, xend = e, y = y, yend = y, colour = g == "ORMDL3"), linewidth = 2.6) + geom_text(aes((s + e) / 2, y + .5, label = g), size = 2.3, fontface = "italic") + scale_colour_manual(values = c("grey55", red), guide = "none") + coord_cartesian(xlim = c(34.9, 35.75), ylim = c(.7, 4.8)) + labs(x = "Position on chromosome 17 (Mb, build 36)", y = NULL) + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank())
save_fig(a / b / c + plot_layout(heights = c(2.2, 1.4, 1.4), guides = "collect"), "fig18_locus", 6.6, 5.4)
```


</details>

![Regional plot and conditional analysis](../figures/fig18_locus.png)

**Figure 1.** (a) Association with *ORMDL3* activity at 17q21. Purple diamond: the lead SNP. Colour: LD with it. (b) The same region after conditioning on the lead SNP. The tower is gone. (c) Genes in the region (positions from MyGene.info, converted to build 36).

**Read panel a.** The red points form a plateau. They are almost the same SNP in terms of information. The lead SNP is the best by a hair, and with other people another red SNP would win. **The lead SNP is an address, not the culprit.**

## Describe a locus in one line

A good results table has: chromosome and position **with build**, lead SNP, effect allele and other allele, frequency, effect with SE, p-value, and the nearest gene, marked as "nearest" and not as "causal".

## A special case: the HLA region

On chromosome 6, between about 25 and 34 Mb, LD stretches over millions of letters, and the genes are extremely variable. Ordinary clumping does not work well there. Most studies report the region as one locus and analyse it with special methods, such as the imputation of HLA alleles.

## Check yourself

1. Two SNPs are 5 kb apart, both with p = 10⁻¹², r² = 0.02. One signal or two?
2. After conditioning, the second SNP goes from p = 10⁻¹⁰ to p = 0.4. What does it mean?

<details markdown="1">
<summary>Answers</summary>

1. Probably two. They are close but almost independent. Confirm with conditional analysis.
2. It was only a shadow of the lead SNP.

</details>

## References

- Yang J, Ferreira T, Morris AP, Medland SE, Genetic Investigation of ANthropometric Traits (GIANT) Consortium, DIAbetes Genetics Replication And Meta-analysis (DIAGRAM) Consortium, et al. Conditional and joint multiple-SNP analysis of GWAS summary statistics identifies additional variants influencing complex traits. *Nat Genet*. 2012;44(4):369-75, S1-3. [doi:10.1038/ng.2213](https://doi.org/10.1038/ng.2213). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC3593158/).

---

[← Chapter 17. Replication and meta-analysis](17_replication_and_meta_analysis.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 19. Fine-mapping: which SNP does the work? →](19_fine_mapping.md)
