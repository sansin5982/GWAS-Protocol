---
title: Protocol
---
# GWAS protocol on one page

Each step has an **action**, a **usual limit** and a **check**. The limits are starting points. Write down your own values and the reason. Commands use PLINK 1.9 (`plink`) and PLINK 2 (`plink2`).

## A. Plan

| Step | Action | Check | Chapter |
|---|---|---|---|
| A1 | Define the trait, the unit and who measures it | Two people would record the same value | 4 |
| A2 | Choose participants; cases and controls from the same source | Same ancestry, laboratory and time | 4 |
| A3 | Calculate power | At least 80% for a realistic effect | 4 |
| A4 | Write the analysis plan: model, covariates, limits, replication | Dated before the data are opened | 4, 21 |
| A5 | Obtain ethics approval and consent, including data sharing and uploads | Documents filed | 21 |

## B. Clean

| Step | Command | Usual limit | Check | Chapter |
|---|---|---|---|---|
| B1 | `plink2 --geno 0.2 --mind 0.02` | 2–5% missing per person | Look at the histogram | 7 |
| B2 | `plink --check-sex` | F near 1 for men, near 0 for women | Many errors on one plate = swapped plate | 7 |
| B3 | `plink --indep-pairwise 200 50 0.2`, then `--het` | 3 standard deviations | High = contamination; low = think first | 7 |
| B4 | `plink --genome --min 0.1` | PI_HAT 0.1875 | Unexpected duplicates and siblings found | 8 |
| B5 | `plink2 --geno 0.02 --hwe 1e-6 --maf 0.05` | MAF by number of copies, not only percent | HWE in controls only | 9 |
| B6 | `plink --test-missing` (case–control) | p < 10⁻⁵ | Missingness equal in both groups | 9 |
| B7 | `plink2 --pca 10` with pruned SNPs | 6 standard deviations | No laboratory batch among the components | 10 |

## C. Impute

| Step | Action | Usual limit | Chapter |
|---|---|---|---|
| C1 | Match build, strand and allele frequency to the panel | Remove A/T and C/G SNPs near 50% | 12 |
| C2 | Phase and impute (Beagle, or an imputation server) | Panel that is large and genetically similar | 11, 12 |
| C3 | Filter | DR2 or INFO above 0.3; above 0.8 where each SNP matters | 12 |
| C4 | Keep dosages; impute cases and controls together | – | 12 |

## D. Test

| Step | Action | Check | Chapter |
|---|---|---|---|
| D1 | Plot the trait | No impossible values | 4, 13 |
| D2 | Number: `plink2 --glm` (linear). Yes/no: logistic with Firth fallback | Effect allele written down | 13, 14 |
| D3 | Relatives, mixed ancestry or biobank: REGENIE, GCTA or SAIGE | Tested chromosome left out of the background | 16 |
| D4 | Manhattan plot, QQ plot, λ | λ near 1, or LD Score intercept near 1 | 15 |
| D5 | Plot genotype against trait for each top SNP | Not carried by one or two people | 13, 17 |
| D6 | Significance: p < 5 × 10⁻⁸ | – | 5 |

## E. Explain

| Step | Action | Check | Chapter |
|---|---|---|---|
| E1 | Clump: `plink --clump` | One lead SNP per signal | 18 |
| E2 | Condition on the lead SNP | Second signals reported | 18 |
| E3 | Fine-map (SuSiE) | LD from the same people | 19 |
| E4 | Colocalise with gene activity | H4 above 80% before you say "shared" | 20 |
| E5 | Replicate; combine with meta-analysis | Same allele, same direction | 17 |

## F. Report

Methods with every limit; people and SNPs lost at each step; table of lead SNPs with build, both alleles, frequency, effect, SE and p; full summary statistics; code (Chapter 21).

## When something looks wrong

| What you see | Likely cause | What to do |
|---|---|---|
| Whole QQ plot lifted | Ancestry, relatives or batch | Add PCs, use a mixed model, check plates |
| One very high point with nothing around it | Bad SNP or an extreme trait value | Look at the raw data and the carriers |
| No signal at a known strong locus | Separation, wrong allele coding, or too few people | Look at the counts; use Firth |
| Effect has the opposite sign of another study | Different effect allele | Compare alleles and frequencies |
| Thousands of SNPs lost after merging | Different build or strand | Check positions of ten SNPs by hand |
| Program finds no people in common | Family ID or person ID written differently | Compare the first lines of both files |
