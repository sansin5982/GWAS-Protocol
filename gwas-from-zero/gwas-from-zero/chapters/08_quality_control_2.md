---
title: "Chapter 8. Quality control 2: who is related to whom?"
---

[← Chapter 7. Quality control 1: can I trust each person's data?](07_quality_control_1.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 9. Quality control 3: can I trust each SNP? →](09_quality_control_3.md)

# Chapter 8. Quality control 2: who is related to whom?

> **In one minute.** Ordinary regression assumes that every person brings independent information. Close relatives do not. We measure relatedness from the DNA and keep one person of each close pair, or we use a mixed model (Chapter 16).

## Why it is necessary

You ask ten people about a film. Then you learn that five of them are one family who watched it together. You do not really have ten opinions. If a GWAS counts relatives as independent, it becomes too confident, and its p-values become too small.

## Identical by descent

You and your sister share long pieces of DNA because both pieces came from the same parent. This is **identity by descent (IBD)**. At every position two people can share 0, 1 or 2 copies by descent. PLINK estimates the three shares **Z0, Z1 and Z2**. The summary is **PI_HAT**, the share of the genome in common:

$$\hat{\pi}=\frac{Z1}{2}+Z2$$

| Pair | Z0 | Z1 | Z2 | PI_HAT |
|---|---|---|---|---|
| Same person or identical twins | 0 | 0 | 1 | 1 |
| Parent and child | 0 | 1 | 0 | 0.5 |
| Full siblings | 0.25 | 0.5 | 0.25 | 0.5 |
| Grandparent, aunt, half-sibling | 0.5 | 0.5 | 0 | 0.25 |
| First cousins | 0.75 | 0.25 | 0 | 0.125 |
| Not related | 1 | 0 | 0 | 0 |

Parent–child and siblings have the same PI_HAT, but different Z values. That is why we look at all of them.

## Find the pairs


``` bash
plink --bfile qc2 --extract pruned.prune.in --genome --min 0.1 --out ibd > /dev/null
head -3 ibd.genome | awk '{print $2, $4, $5, $7, $8, $9, $10}'
awk 'NR > 1' ibd.genome | wc -l
```

```
IID1 IID2 RT Z0 Z1 Z2 PI_HAT
NA11891 NA10865 PO 0.0000 1.0000 0.0000 0.5000
NA11843 NA10853 PO 0.0020 0.9895 0.0085 0.5032
96
```


``` r
ibd <- fread("ibd.genome")
ibd[, .N, by = .(recorded = fifelse(RT == "PO", "parent and child", "nothing recorded"))]
```

```
           recorded  N
1: parent and child 92
2: nothing recorded  4
```

``` r
ibd[RT != "PO", .(IID1, IID2, Z0, Z1, Z2, PI_HAT)]
```

```
      IID1    IID2     Z0     Z1     Z2 PI_HAT
1: NA06997 NA12813 0.4960 0.5040 0.0000 0.2520
2: NA06997 NA12801 0.7221 0.2779 0.0000 0.1390
3: NA07045 NA12813 0.2558 0.5053 0.2389 0.4915
4: NA07045 NA12801 0.4611 0.5389 0.0000 0.2694
```

Most pairs are the families that HapMap recruited on purpose: two parents and a child. But some pairs were **not recorded**. This is called **cryptic relatedness**, and it exists in nearly every large study.

Look at NA07045 and NA12813. Both are listed as unrelated founders of *different* families. Their Z values are close to 0.25, 0.5 and 0.25.

$$\hat{\pi}=\frac{0.5053}{2}+0.2389=0.491$$

Compare with the table: this is the pattern of **full siblings**.

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
ibd[, kind := fcase(RT == "PO", "recorded parent–child", IID1 == "NA07045" & IID2 == "NA12813", "NA07045 and NA12813", default = "other, not recorded")]
ex <- data.table(Z0 = c(0, .25, .5, .75), Z1 = c(1, .5, .5, .25), l = c("parent–child", "full siblings", "2nd degree", "cousins"))
p <- ggplot(ibd, aes(Z0, Z1)) + geom_point(data = ex, shape = 4, size = 3.5, colour = grey) + geom_text(data = ex, aes(label = l), nudge_x = c(.035, -.06, .035, .035), nudge_y = c(0, -.08, .07, .06), hjust = 0, size = 2.8, colour = grey) +
  geom_point(aes(colour = kind), size = 1.7, alpha = .8) + scale_colour_manual(values = c("NA07045 and NA12813" = red, "other, not recorded" = orange, "recorded parent–child" = blue), name = NULL) + coord_cartesian(xlim = c(0, 1), ylim = c(0, 1.05)) +
  labs(x = "Z0: share of the genome with no common copy", y = "Z1: share with one common copy")
save_fig(p, "fig08_relatedness", 5.4, 2.9)
```


</details>

![Relatedness plot](../figures/fig08_relatedness.png)

**Figure 1.** Each point is a pair of people with PI_HAT above 0.1. Crosses: what theory expects for each kind of relative.

## Keep one person of each pair

Our plan needs unrelated people, so we do two things. We keep only **founders** (the parents), and we remove one of the two siblings. Which one? The one with more missing data.


``` bash
grep -E "NA07045|NA12813" first.smiss | awk '{print $2, $NF}'
echo "13291 NA07045" > remove_relative.txt
plink2 --bfile qc2 --keep-founders --remove remove_relative.txt --make-bed --out qc3 | grep -E "remaining"
```

```
NA07045 0.0025914
NA12813 0.00242267
--remove: 162 samples remaining.
111 samples (54 females, 57 males; 111 founders) remaining after main filters.
```

If you have cases and controls, keep the case, since cases are usually harder to find.

**The usual limit** is PI_HAT above 0.1875, halfway between second- and third-degree relatives. Use pruned SNPs from people of *one* ancestry. In a mixed sample, two people from the same population look like relatives. The KING method was designed to be robust to this ([Manichaikul et al. 2010](https://doi.org/10.1093/bioinformatics/btq559)).

**In large studies** throwing away relatives wastes data. Mixed models keep everyone (Chapter 16).

## Check yourself

1. A pair has Z0 = 0, Z1 = 0, Z2 = 1. They have different names. What are the two possible explanations?
2. Compute PI_HAT for Z0 = 0.5, Z1 = 0.5, Z2 = 0.

<details markdown="1">
<summary>Answers</summary>

1. Identical twins, or the same person entered twice (or a tube used twice).
2. 0.25.

</details>

## References

- Manichaikul A, Mychaleckyj JC, Rich SS, Daly K, Sale M, Chen WM. Robust relationship inference in genome-wide association studies. *Bioinformatics*. 2010;26(22):2867-73. [doi:10.1093/bioinformatics/btq559](https://doi.org/10.1093/bioinformatics/btq559). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC3025716/).

---

[← Chapter 7. Quality control 1: can I trust each person's data?](07_quality_control_1.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 9. Quality control 3: can I trust each SNP? →](09_quality_control_3.md)
