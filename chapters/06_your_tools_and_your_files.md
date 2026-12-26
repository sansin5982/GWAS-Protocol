---
title: "Chapter 6. Your tools and your files"
---

[← Chapter 5. The statistics you need, by hand](05_the_statistics_you_need_by_hand.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 7. Quality control 1: can I trust each person's data? →](07_quality_control_1.md)

# Chapter 6. Your tools and your files

> **In one minute.** Almost everything runs with two programs: **PLINK** does the heavy work on genotypes, and **R** makes tables and plots. The genotypes live in three files that belong together: `.bed`, `.bim` and `.fam`.

## Why the command line?

A genotype file has hundreds of millions of values, so a spreadsheet cannot open it. In the command line you type an instruction and the program runs it. The big advantage: your work is written down. You, or anybody else, can repeat it exactly.

A PLINK command always has the same grammar:

```text
plink2  --bfile INPUT  --what-to-do VALUE  --out OUTPUT
```

Read it like a sentence: *take this input, do this, and save it under this name.*

## Install once

```text
conda env create -f environment.yml             # R, PLINK, Beagle, bcftools, GCTA, Snakemake
conda env create -f environment-regenie.yml     # REGENIE (it needs its own environment)
conda activate gwas-book
export PATH="$PATH:$(conda info --base)/envs/regenie/bin"     # lets the shell find REGENIE
bash scripts/00_download.sh                     # downloads the genotypes
```

`conda` is a program that installs other programs, in a separate box called an *environment*. Type the `activate` and `export` lines again whenever you open a new terminal.

On Windows, use WSL (the Linux inside Windows). If you do not have `conda`, install Miniforge first.

We use two versions of PLINK. **PLINK 1.9** (`plink`) and **PLINK 2** (`plink2`) are both current; some tasks exist only in one of them ([Purcell et al. 2007](https://doi.org/10.1086/519795); [Chang et al. 2015](https://doi.org/10.1186/s13742-015-0047-8)).

## Ten commands that are enough to begin

| Command | What it does |
|---|---|
| `pwd` | Where am I? |
| `ls -lh` | Which files are here, and how big are they? |
| `cd work` | Go into the folder `work` |
| `head -3 file` | Show the first three lines |
| `wc -l file` | Count the lines |
| `grep rs7216389 file` | Show the lines that contain this text |
| `awk '{print $2}' file` | Show the second column |
| `sort` and `uniq -c` | Sort; count equal lines |
| `command > file` | Save the result in a file |
| `a \| b` | Give the result of a to b |

## The three genotype files

**`.fam`: one line per person.**


``` bash
head -3 ceu.fam
wc -l < ceu.fam
```

```
1328 NA06989 0 0 2 -9
1377 NA11891 0 0 1 -9
1349 NA11843 0 0 1 -9
165
```

The six columns are family ID, person ID, father, mother, sex (1 male, 2 female) and trait. A 0 for the father means "not in this file". A −9 means "missing". We keep our traits in a separate table, which is safer. (The original tutorial file contains a *simulated* disease status. We removed it and use real traits only.)

**`.bim`: one line per SNP.**


``` bash
head -3 ceu.bim
wc -l < ceu.bim
```

```
1	rs2185539	0	556738	T	C
1	rs11510103	0	557616	G	A
1	rs11240767	0	718814	T	C
1457897
```

The columns are chromosome, SNP name, genetic distance (not used here), position, and the two alleles.

**`.bed`: the genotypes themselves.** This file is packed: each genotype needs only two bits. It is not readable text, so never open or edit it.

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
cells <- CJ(snp = 1:9, who = 1:5); set.seed(2); cells[, g := sample(c("0", "1", "2"), .N, TRUE, c(.45, .35, .2))]
p <- ggplot(cells) + geom_tile(aes(snp, -who, fill = g), colour = "white", linewidth = .8) + geom_text(aes(snp, -who, label = g), size = 2.6) + scale_fill_manual(values = c("#EAF1F8", "#9DC3E3", blue), guide = "none") +
  annotate("rect", xmin = -2.2, xmax = .3, ymin = -5.5, ymax = -.5, fill = "#FCEBD5") + annotate("text", x = -.95, y = -3, label = ".fam\none line\nper person", size = 3, fontface = "bold", colour = orange, lineheight = .95) +
  annotate("rect", xmin = .5, xmax = 9.5, ymin = -.35, ymax = .75, fill = "#DDF1EC") + annotate("text", x = 5, y = .2, label = ".bim: one line per SNP", size = 3, fontface = "bold", colour = teal) +
  annotate("text", x = 5, y = -6, label = ".bed: the genotypes, packed", size = 3, fontface = "bold", colour = blue) + coord_equal() + theme_void()
save_fig(p, "fig06_files", 4.6, 2.9)
```


</details>

![How the three PLINK files fit together](../figures/fig06_files.png)

**Figure 1.** The three files describe one big table: people in rows, SNPs in columns. The numbers in this drawing are examples.

**Golden rule:** the three files have the same name and must stay together. If you sort one of them by hand, all genotypes silently belong to the wrong person or the wrong SNP.

## Your first command

How much of the data is missing?


``` bash
plink2 --bfile ceu --missing --out first | grep -E "samples|variants|founders"
head -3 first.smiss
```

```
165 samples (85 females, 80 males; 112 founders) loaded from ceu.fam.
1457897 variants loaded from ceu.bim.
#FID	IID	MISSING_CT	OBS_CT	F_MISS
1328	NA06989	4203	1457897	0.00288292
1377	NA11891	20787	1457897	0.0142582
```

PLINK wrote the files `first.smiss` (per person, "s" for sample) and `first.vmiss` (per SNP, "v" for variant). It also wrote `first.log`. **Always read the log.** It says how many people and SNPs remained. If a number surprises you, stop and find out why.

## Good habits

Never overwrite the original data. Give every step a new name: `qc1`, `qc2`, `qc3`. Keep your commands in a text file, with one line that says *why*. Note the build of your data (ours is 36).

## Check yourself

1. How many genotypes does our CEU file contain?
2. What does `awk '$1 == 17' ceu.bim | wc -l` count?

<details markdown="1">
<summary>Answers</summary>

1. 165 people × 1,457,897 SNPs, about 240 million.
2. The SNPs on chromosome 17.

</details>

## References

- Chang CC, Chow CC, Tellier LC, Vattikuti S, Purcell SM, Lee JJ. Second-generation PLINK: rising to the challenge of larger and richer datasets. *Gigascience*. 2015;4:7. [doi:10.1186/s13742-015-0047-8](https://doi.org/10.1186/s13742-015-0047-8). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC4342193/).
- Purcell S, Neale B, Todd-Brown K, Thomas L, Ferreira MA, Bender D, et al. PLINK: a tool set for whole-genome association and population-based linkage analyses. *Am J Hum Genet*. 2007;81(3):559-75. [doi:10.1086/519795](https://doi.org/10.1086/519795). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC1950838/).

---

[← Chapter 5. The statistics you need, by hand](05_the_statistics_you_need_by_hand.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 7. Quality control 1: can I trust each person's data? →](07_quality_control_1.md)
