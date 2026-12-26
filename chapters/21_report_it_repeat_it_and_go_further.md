---
title: "Chapter 21. Report it, repeat it, and go further"
---

[← Chapter 20. From variant to gene to disease: colocalisation](20_from_variant_to_gene_to_disease.md) &nbsp;·&nbsp; [Contents](../index.md)

# Chapter 21. Report it, repeat it, and go further

> **In one minute.** A result that nobody can repeat is not yet a result. This chapter gives you a methods template, a checklist, and the way to polygenic scores and Mendelian randomisation.

## The whole project on one page

| Stage | Result | Chapter |
|---|---|---|
| Start | 165 people, 1,457,897 SNPs | 6 |
| Sample quality | 163 people after missingness and sex check | 7 |
| Relatives | 111 unrelated founders; one hidden sibling pair found | 8 |
| SNP quality | 1,071,204 SNPs | 9 |
| Ancestry | No outliers in CEU | 10 |
| With trait | 107 people | 13 |
| GWAS | 14 SNPs below 5 × 10⁻⁸, one locus (17q21), λ = 1.00 | 13, 15 |
| Lead SNP | rs9303281, effect 0.28 per copy of A, p = 2e-10 | 13 |
| Fine-mapping | One signal | 18, 19 |
| Link to asthma | Same direction; one shared variant **not** proven | 20 |

## A methods paragraph you can copy

> We analysed genotypes of 165 CEU participants of HapMap 3 (build 36). We removed samples with more than 2% missing genotypes or a mismatch between recorded and genetic sex, kept unrelated founders (PI_HAT below 0.1875), and removed autosomal SNPs with more than 2% missing genotypes, a minor allele frequency below 5%, or a Hardy–Weinberg p-value below 10⁻⁶. This left 1,071,204 SNPs. We tested the association of *ORMDL3* expression (log2 scale, quantile normalised) in 107 participants with an additive linear model in PLINK 2, adjusted for sex and two principal components. The significance limit was p < 5 × 10⁻⁸. The genomic inflation factor was 1.00.

Notice what it contains: numbers, limits, software, model, covariates and the significance rule. Nothing is left for guessing.

## Checklist before you submit

The STREGA guideline lists what a genetic association report needs ([Little et al. 2009](https://doi.org/10.1371/journal.pmed.1000022)). In short:

| Item | Done? |
|---|---|
| Trait definition, and how it was measured | ☐ |
| Origin of participants, inclusion rules, ethics approval | ☐ |
| Genotyping chip, build, laboratory batches | ☐ |
| Every QC limit, with people and SNPs lost | ☐ |
| Imputation panel, program, quality limit | ☐ |
| How ancestry and relatedness were handled | ☐ |
| Model and covariates | ☐ |
| Manhattan plot, QQ plot, λ (or LD Score intercept) | ☐ |
| Lead SNPs with build, both alleles, frequency, effect, SE, p | ☐ |
| Replication, or a clear statement that there is none | ☐ |
| Full summary statistics deposited, for example in the GWAS Catalog ([Sollis et al. 2023](https://doi.org/10.1093/nar/gkac1010)) | ☐ |
| Code shared | ☐ |

## Run everything again

```text
bash scripts/00_download.sh
Rscript scripts/render.R
```

The second command runs all chapters in order and rebuilds every number and figure of this book. For your own project, the folder `workflow/` contains a **Snakemake** file. Snakemake knows which step needs which file, so it repeats only what has changed:

```text
snakemake -s workflow/Snakefile --cores 2
```

## Privacy and fairness

**DNA is personal.** It cannot be made fully anonymous. Never upload genotypes to GitHub or to a public server without permission. Share summary statistics and code instead.

**Say who was studied.** "People genetically similar to the CEU reference group" is more precise than a racial label.

**Our data come mostly from people of European ancestry, and that is a limit.** Results may not transfer to others ([Martin et al. 2019](https://doi.org/10.1038/s41588-019-0379-x)). A GWAS of Indian participants is not a copy of a European one. It can find variants that others miss.

## What this book did not do

We did not analyse a disease in a large sample. Our trait is gene activity in about 100 people, chosen because it gives a true signal on a laptop. We did not cover the X chromosome, rare variants, copy-number variants or family-based designs. Our imputation used a tiny reference on purpose. LD Score regression was explained but not run.

## Where to go next

| You want to… | Learn |
|---|---|
| Predict a person's genetic risk | Polygenic risk scores |
| Ask whether a risk factor *causes* a disease | Mendelian randomisation |
| Estimate heritability and genetic correlation | LD Score regression |
| Find the cell type in which a gene acts | Single-cell sequencing |
| Read a broad review | Ten years of GWAS discovery ([Visscher et al. 2017](https://doi.org/10.1016/j.ajhg.2017.06.005)) |

## Five sentences to remember

1. Plot the trait before you test it.
2. Bad data cannot be repaired by good statistics.
3. Ancestry creates false signals and hides true ones.
4. The lead SNP is an address, not the culprit.
5. Believe a result when new people confirm it.

## References

- Little J, Higgins JP, Ioannidis JP, Moher D, Gagnon F, von Elm E, et al. STrengthening the REporting of Genetic Association Studies (STREGA): an extension of the STROBE statement. *PLoS Med*. 2009;6(2):e22. [doi:10.1371/journal.pmed.1000022](https://doi.org/10.1371/journal.pmed.1000022). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC2634792/).
- Martin AR, Kanai M, Kamatani Y, Okada Y, Neale BM, Daly MJ. Clinical use of current polygenic risk scores may exacerbate health disparities. *Nat Genet*. 2019;51(4):584-591. [doi:10.1038/s41588-019-0379-x](https://doi.org/10.1038/s41588-019-0379-x). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC6563838/). *A correction has been published.*
- Sollis E, Mosaku A, Abid A, Buniello A, Cerezo M, Gil L, et al. The NHGRI-EBI GWAS Catalog: knowledgebase and deposition resource. *Nucleic Acids Res*. 2023;51(D1):D977-D985. [doi:10.1093/nar/gkac1010](https://doi.org/10.1093/nar/gkac1010). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC9825413/).
- Visscher PM, Wray NR, Zhang Q, Sklar P, McCarthy MI, Brown MA, et al. 10 Years of GWAS Discovery: Biology, Function, and Translation. *Am J Hum Genet*. 2017;101(1):5-22. [doi:10.1016/j.ajhg.2017.06.005](https://doi.org/10.1016/j.ajhg.2017.06.005). [Free full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC5501872/).

---

[← Chapter 20. From variant to gene to disease: colocalisation](20_from_variant_to_gene_to_disease.md) &nbsp;·&nbsp; [Contents](../index.md)
