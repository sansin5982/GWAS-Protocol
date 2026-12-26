---
title: "Chapter 12. Imputation in practice, and how good it is"
---

[← Chapter 11. Imputation: the idea](11_imputation.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 13. Your first GWAS: a trait measured as a number →](13_your_first_gwas.md)

# Chapter 12. Imputation in practice, and how good it is

> **In one minute.** Clean the data, match letters and positions to the reference, phase, impute, and throw away what was imputed badly. We hide 80% of the real SNPs, impute them, and compare with the truth. So you will *see* what the quality score means.

## Before you impute: a checklist

Most failed imputations fail here.

| Check | Why | How |
|---|---|---|
| QC finished | Bad samples spoil the phasing | Chapters 7 to 9 |
| Same **build** as the panel | Otherwise position 1,000 in your file is another place in the panel | Convert with `liftOver` |
| Same **strand** | A/G in your file may be T/C in the panel | `bcftools +fixref`, or the server's checking tool |
| A/T and C/G SNPs | They look the same from both strands | Remove those with frequency near 50% |
| Allele frequency similar to the panel | Large differences reveal swapped letters | Plot one against the other |
| One file per chromosome, sorted | The programs expect it | `plink2 --export vcf bgz` |

## The experiment

We pretend that our people were read with a cheap chip that has only every fifth SNP. Then we impute the hidden ones. Group B is the reference for group A, and group A for group B.


``` bash
export _JAVA_OPTIONS=""
awk 'NR % 5 == 0 {print $2}' chr17.bim > chip.txt
echo "SNPs on our cheap chip: $(wc -l < chip.txt) of $(wc -l < chr17.bim)"

impute () {   # $1 = group to impute, $2 = group used as reference
  plink2 --bfile chr17 --keep group$1.txt --extract chip.txt --export vcf bgz id-paste=iid --out chip$1 > /dev/null
  beagle gt=chip$1.vcf.gz ref=phased$2.vcf.gz out=imputed$1 seed=1 nthreads=2 > /dev/null 2>&1
}
impute A B
impute B A
zcat imputedA.vcf.gz | grep -v "^##" | sed -n '3p' | cut -f1-11
```

```
SNPs on our cheap chip: 5816 of 29084
17	6689	rs6565733	A	G	.	PASS	DR2=0.85;AF=0.1505;IMP	GT:DS	1|0:0.92	0|0:0.01
```

Look at the last line. `IMP` marks an imputed SNP. **DR2** is Beagle's quality score. Each person has a pair such as `0|1` and a dosage `DS`.

## How good is it? Compare with the truth


``` r
read_vcf <- function(f, field = NULL) {               # returns a SNP x person matrix of dosages
  v <- fread(cmd = paste("zcat", f, "| grep -v '^##'"))
  g <- as.matrix(v[, -(1:9)])
  if (is.null(field)) x <- matrix(c("0/0" = 0, "0/1" = 1, "1/0" = 1, "1/1" = 2)[g], nrow(g))
  else x <- matrix(as.numeric(tstrsplit(g, ":", fixed = TRUE)[[2]]), nrow(g))
  dimnames(x) <- list(v$ID, colnames(g))
  list(x = x, dr2 = suppressWarnings(as.numeric(sub(".*DR2=([0-9.]+).*", "\\1", v$INFO))))
}
quality <- rbindlist(lapply(c("A", "B"), function(g) {
  im <- read_vcf(paste0("imputed", g, ".vcf.gz"), "DS"); tr <- read_vcf(paste0("full", g, ".vcf.gz"))$x[rownames(im$x), ]
  data.table(SNP = rownames(tr), group = g, DR2 = im$dr2, maf = { q <- rowMeans(tr, na.rm = TRUE) / 2; pmin(q, 1 - q) },
             r2 = sapply(seq_len(nrow(tr)), function(i) suppressWarnings(cor(tr[i, ], im$x[i, ], use = "complete.obs")^2)),
             same = rowMeans(round(im$x) == tr, na.rm = TRUE))
}))
quality <- quality[!SNP %in% readLines("chip.txt") & maf > 0]
quality[is.na(r2), r2 := 0]
quality[, .(imputed = .N, mean_r2 = round(mean(r2), 2), correct_genotypes = round(mean(same), 2))]
```

```
   imputed mean_r2 correct_genotypes
1:   46536    0.78               0.9
```

(Each hidden SNP is counted twice, once in group A and once in group B.)

**r²** is the squared correlation between the imputed dosage and the truth. It tells you how much of the information survived. With r² = 0.8, a study of 1,000 people has about the power of 800 people with real genotypes at that SNP.

## Why "percent correct" fools you


``` r
quality[, .(SNPs = .N, correct_genotypes = round(mean(same), 3), r2 = round(mean(r2), 2)),
        keyby = .(maf = cut(maf, c(0, .05, .1, .2, .5)))]
```

```
          maf  SNPs correct_genotypes   r2
1:   (0,0.05]   667             0.963 0.65
2: (0.05,0.1]  5662             0.941 0.70
3:  (0.1,0.2] 10959             0.912 0.74
4:  (0.2,0.5] 29248             0.892 0.81
```

Compare the first and the last row. For the rarest SNPs the *percent correct* is the highest, and the *r²* is the lowest. How can that be?

Suppose 96% of people have no copy of a letter. A lazy program that always answers "no copy" is 96% correct, and it has learned nothing about the carriers. **r² is not fooled by this. Always use it.**

## In real life you do not know the truth

Then you rely on the program's own estimate: **DR2** in Beagle, **R²** or **INFO** in other programs. Does it tell the truth?


``` r
quality[, .(SNPs = .N, true_r2 = round(mean(r2), 2)), keyby = .(DR2 = cut(DR2, c(-.01, .3, .5, .8, 1)))]
```

```
           DR2  SNPs true_r2
1: (-0.01,0.3]  5459    0.31
2:   (0.3,0.5]  5633    0.55
3:   (0.5,0.8] 12700    0.76
4:     (0.8,1] 22744    0.95
```

It does, on average. A common rule is to keep SNPs with a score above 0.3 for a first look, and above 0.8 when each SNP matters.

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
b <- quality[, .(r2 = mean(r2), same = mean(same), n = .N), keyby = .(m = cut(maf, c(0, .05, .1, .15, .2, .25, .3, .35, .4, .45, .5), labels = c(2.5, seq(7.5, 47.5, 5))))]; b[, m := as.numeric(as.character(m))]
a <- ggplot(melt(b[, .(m, `percent correct` = same, `r² with the truth` = r2)], id = "m"), aes(m, value, colour = variable)) + geom_line(linewidth = .7) + geom_point(aes(shape = variable), size = 1.8) + scale_colour_manual(values = c(grey, red), name = NULL) + scale_shape(name = NULL) + ylim(.5, 1) +
  labs(x = "Minor allele frequency (%)", y = "Accuracy", title = "Rare SNPs are harder", tag = "a") + theme(legend.position = c(.68, .2))
c2 <- ggplot(quality, aes(DR2, r2)) + geom_bin2d(bins = 45) + geom_abline(linetype = 2) + scale_fill_gradient(low = "#DCE9F5", high = "#0B3C68", trans = "log10", name = "SNPs") + labs(x = "Score given by the program (DR2)", y = "True r²", title = "The score is honest on average", tag = "b")
save_fig(a + c2, "fig12_accuracy", 7.2, 2.9)
```


</details>

![Imputation accuracy](../figures/fig12_accuracy.png)

**Figure 1.** (a) Two measures of accuracy for the hidden SNPs of chromosome 17. (b) The program's own score against the truth. Colour: number of SNPs.

Remember that our reference has only about 55 people. That is tiny. Accuracy grows with the size of the panel ([Browning et al. 2018](https://doi.org/10.1016/j.ajhg.2018.07.015)). Real panels have thousands of people, and results are much better, above all for rare variants.

## Does imputation help the GWAS?

We test *ORMDL3* near its gene three times: with the chip alone, with the imputed SNPs, and with the true genotypes.


``` bash
export _JAVA_OPTIONS=""
for g in A B; do bcftools index -f imputed$g.vcf.gz; done
bcftools merge imputedA.vcf.gz imputedB.vcf.gz -Oz -o imputed.vcf.gz 2> /dev/null
plink2 --vcf imputed.vcf.gz dosage=DS --make-pgen --out imputed > /dev/null
cat ../data/traits_hapmap3.tsv | cut -f1,4 | sed '1s/IID/#IID/' > ormdl3.txt
for x in "--pfile imputed --extract chip.txt --out t_chip" "--pfile imputed --out t_imputed"; do
  plink2 $x --pheno ormdl3.txt --glm allow-no-covars > /dev/null
done
plink2 --bfile chr17 --export vcf bgz id-paste=iid --out truth > /dev/null
plink2 --vcf truth.vcf.gz --pheno ormdl3.txt --glm allow-no-covars --out t_truth > /dev/null
```


``` r
rd <- function(f, l) fread(paste0(f, ".ORMDL3.glm.linear"))[POS > 34.9e6 & POS < 35.7e6, .(ID, POS, P, data = l)]
t3 <- rbind(rd("t_chip", "1. chip only"), rd("t_imputed", "2. imputed"), rd("t_truth", "3. truth"))
t3[, .(SNPs = .N, best_p = signif(min(P, na.rm = TRUE), 2), genome_wide = sum(P < 5e-8, na.rm = TRUE)), keyby = data]
```

```
           data SNPs  best_p genome_wide
1: 1. chip only   38 8.8e-11           4
2:   2. imputed  192 7.8e-11          26
3:     3. truth  192 5.1e-11          16
```

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
p <- ggplot(t3, aes(POS / 1e6, -log10(P))) + geom_point(size = .9, colour = blue) + geom_hline(yintercept = -log10(5e-8), linetype = 2, colour = red, linewidth = .4) + facet_wrap(~data) + scale_x_continuous(breaks = c(35, 35.3, 35.6)) + labs(x = "Position on chromosome 17 (Mb, build 36)", y = expression(-log[10](p)))
save_fig(p, "fig12_gwas", 7.2, 2.3)
```


</details>

![The signal before and after imputation](../figures/fig12_gwas.png)

**Figure 2.** Association with *ORMDL3* near the gene: with the chip, after imputation, and with the real genotypes.

Here the cheap chip alone already found the place, with four SNPs. Imputation gives back the full tower, so we can see its width and compare all candidates. In other regions the chip may have no good neighbour, and then imputation finds what the chip missed. (More imputed SNPs than real ones pass the line, because imputed neighbours resemble each other even more than real ones do.)

Imputation does not create new information about people. It *uses* the LD information that was already there.

## After imputation: clean again

1. Remove SNPs with a low score (DR2 or INFO).
2. Remove rare SNPs that your sample size cannot support.
3. Use **dosages** in the GWAS, not rounded genotypes.
4. In a case–control study, impute cases and controls **together**. If you impute them separately, small differences in quality become false hits.

## Doing it for a real study

**Option 1: a web server.** The Michigan and TOPMed imputation servers accept your files, do phasing and imputation, and return the result ([Das et al. 2016](https://doi.org/10.1038/ng.3656)). Check first that your consent forms and your ethics approval allow you to upload genetic data. For Indian data, check the national rules as well.

**Option 2: on your own computer** with the 1000 Genomes panel. The commands are the same as here, with one change:

```text
beagle gt=my_chr17.vcf.gz ref=1000G_chr17.vcf.gz map=plink.chr17.map out=my_chr17_imputed
```

The `map` file tells the program where recombination is frequent. We left it out for simplicity; use it in real work.

## Check yourself

1. A SNP has MAF 1%, 98% correct genotypes and r² = 0.2. Would you keep it?
2. Cases were read with chip X and controls with chip Y. Can imputation solve the problem?

<details markdown="1">
<summary>Answers</summary>

1. No. The 98% comes from the many people without the letter.
2. Only partly. Use only SNPs present on both chips as input, impute everyone together, and still be careful. A design with one chip is far better.

</details>

## References

- Browning BL, Zhou Y, Browning SR. A One-Penny Imputed Genome from Next-Generation Reference Panels. *Am J Hum Genet*. 2018;103(3):338-348. [doi:10.1016/j.ajhg.2018.07.015](https://doi.org/10.1016/j.ajhg.2018.07.015). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC6128308/).
- Das S, Forer L, Schönherr S, Sidore C, Locke AE, Kwong A, et al. Next-generation genotype imputation service and methods. *Nat Genet*. 2016;48(10):1284-1287. [doi:10.1038/ng.3656](https://doi.org/10.1038/ng.3656). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC5157836/).

---

[← Chapter 11. Imputation: the idea](11_imputation.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 13. Your first GWAS: a trait measured as a number →](13_your_first_gwas.md)
