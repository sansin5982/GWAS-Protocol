---
title: GWAS from Zero
---
# GWAS from Zero: a step-by-step book with real data

Learn genome-wide association studies (GWAS) from the first question to the final figure. The book is written for students who start from zero. Every idea comes with a picture from daily life, every formula is worked out with real numbers, and every chapter ends with questions and answers.

**One story runs through the book.** *ORMDL3* is a gene linked to childhood asthma. We measure how active it is in real people, search the whole genome for the reason, and find it.

**All results come from real public data.** The genotypes come from the HapMap 3 project. The trait is gene activity measured in the same people. The well-known HapMap tutorial uses a simulated disease; this book does not.

![Road map](figures/fig01_roadmap.png)

## How to use this book

**You are in a hurry:** read Chapters 1, 2, 5 and 15. **You want to run a GWAS:** read Chapters 1 to 6, then work through 7 to 16 with the computer. **You already know GWAS:** start at Chapter 11.

## Contents

### Part 1. The basics

No computer needed. Read these first.

| Chapter | You will learn |
|---|---|
| [Chapter 1. The question a GWAS asks](chapters/01_the_question_a_gwas_asks.md) | What a GWAS is, with one real SNP and one real picture |
| [Chapter 2. DNA, genes and genotypes](chapters/02_dna_genes_and_genotypes.md) | SNP, allele, genotype, dosage |
| [Chapter 3. How variants behave in a population](chapters/03_how_variants_behave_in_a_population.md) | Allele frequency, Hardy–Weinberg, LD, all by hand |
| [Chapter 4. The trait, the design and the confounders](chapters/04_the_trait_the_design_and_the_confounders.md) | Trait, confounding, power, study design |
| [Chapter 5. The statistics you need, by hand](chapters/05_the_statistics_you_need_by_hand.md) | Slope, standard error, p-value and the 5 × 10⁻⁸ limit, by hand |

### Part 2. Set up

Files, programs and the command line.

| Chapter | You will learn |
|---|---|
| [Chapter 6. Your tools and your files](chapters/06_your_tools_and_your_files.md) | PLINK, R, and the .bed/.bim/.fam files |

### Part 3. Clean the data

Which people and which SNPs can you trust?

| Chapter | You will learn |
|---|---|
| [Chapter 7. Quality control 1: can I trust each person's data?](chapters/07_quality_control_1.md) | Missingness, sex check, heterozygosity |
| [Chapter 8. Quality control 2: who is related to whom?](chapters/08_quality_control_2.md) | IBD, hidden relatives; a real sibling pair |
| [Chapter 9. Quality control 3: can I trust each SNP?](chapters/09_quality_control_3.md) | Call rate, MAF, Hardy–Weinberg filters |
| [Chapter 10. Ancestry: finding structure with PCA](chapters/10_ancestry.md) | PCA of 957 people from 11 populations |

### Part 4. Imputation

Filling in the SNPs that were not measured.

| Chapter | You will learn |
|---|---|
| [Chapter 11. Imputation: the idea](chapters/11_imputation.md) | Phasing, reference panels, dosages |
| [Chapter 12. Imputation in practice, and how good it is](chapters/12_imputation_in_practice_and_how_good_it_is.md) | Hide 80% of the SNPs, impute them, compare with the truth |

### Part 5. Test

The GWAS itself, and how to know if it is right.

| Chapter | You will learn |
|---|---|
| [Chapter 13. Your first GWAS: a trait measured as a number](chapters/13_your_first_gwas.md) | Linear regression with PLINK, reading the output |
| [Chapter 14. Case–control GWAS: yes/no traits](chapters/14_case_control_gwas.md) | Odds ratios by hand, separation, Firth regression |
| [Chapter 15. Reading the pictures: Manhattan, QQ and λ](chapters/15_reading_the_pictures.md) | Manhattan plot, QQ plot, λ; a healthy and a sick GWAS |
| [Chapter 16. Ancestry and relatives: PCs and mixed models](chapters/16_ancestry_and_relatives.md) | PCs, GCTA and REGENIE: 448 false signals become 1 true one |
| [Chapter 17. Replication and meta-analysis](chapters/17_replication_and_meta_analysis.md) | Forest plots in eight populations, meta-analysis by hand |

### Part 6. Explain and report

From a signal to a variant, a gene and a paper.

| Chapter | You will learn |
|---|---|
| [Chapter 18. From many SNPs to one locus](chapters/18_from_many_snps_to_one_locus.md) | Clumping, regional plot, conditional analysis |
| [Chapter 19. Fine-mapping: which SNP does the work?](chapters/19_fine_mapping.md) | Bayes factors by hand, credible sets, SuSiE |
| [Chapter 20. From variant to gene to disease: colocalisation](chapters/20_from_variant_to_gene_to_disease.md) | Does the same variant act on ORMDL3 and asthma? |
| [Chapter 21. Report it, repeat it, and go further](chapters/21_report_it_repeat_it_and_go_further.md) | Methods text, checklist, privacy, next steps |

### Companion pages

[**Protocol**](PROTOCOL.md): all steps, commands and limits on one page. [**Glossary**](GLOSSARY.md): every term in plain language. [**References**](REFERENCES.md): all papers cited.

## What you will see with your own eyes

| What we did | What happened | Chapter |
|---|---|---|
| GWAS of *ORMDL3* activity in 107 people | One tower, on chromosome 17, exactly where the gene is (p = 2 × 10⁻¹⁰, λ = 1.00) | 13, 15 |
| Checked relatedness among "unrelated" people | A hidden pair of full siblings | 8 |
| Hid 80% of the SNPs of chromosome 17 and imputed them | Mean r² with the truth 0.78, from a reference of only 55 people | 12 |
| Compared "percent correct" with r² for rare SNPs | 96% correct, but r² only 0.65. Percent correct is misleading | 12 |
| Mixed eight populations without correction | 448 of 14,244 SNPs "significant", λ = 6.3. With ancestry components: 1 SNP, λ = 1.02 | 15, 16 |
| Left one unmeasured value in the data | A false hit with p = 10⁻³⁵, carried by one person | 4, 17 |
| Repeated a European signal in Gujarati Indians and six other groups | *USP48*: same direction in all eight. *ATP5MK*: no clear effect in the three African groups | 17 |
| Asked if one variant explains *ORMDL3* and childhood asthma | Undecided (H3 64%, H4 36%). We report it as it is | 20 |

These are teaching analyses of public data. They are not medical advice.

## Author

**Dr. Sandeep Kumar Singh**, MPH, PhD in Public Health (USA), Postdoc (USA and Denmark)
