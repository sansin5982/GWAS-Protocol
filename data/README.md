# Data

No genotypes are stored in this repository. `scripts/00_download.sh` fetches them.

| Source | What we use | Where | Reference |
|---|---|---|---|
| HapMap 3, CEU | 165 people, 1,457,897 SNPs, build 36 | [GWA_tutorial](https://github.com/MareesAT/GWA_tutorial) | [HapMap 3 Consortium 2010](https://doi.org/10.1038/nature09298); files by [Marees et al. 2018](https://doi.org/10.1002/mpr.1608) |
| HapMap 3, 11 populations | 957 people, 14,389 thinned SNPs, build 36 | [flashpca](https://github.com/gabraham/flashpca) | files by [Abraham & Inouye 2014](https://doi.org/10.1371/journal.pone.0093766) |
| Gene activity, CEU | 112 people | ArrayExpress [E-MTAB-198](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-198) | [Montgomery et al. 2010](https://doi.org/10.1038/nature08903) |
| Gene activity, 7 more populations | 618 people | ArrayExpress [E-MTAB-264](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-264) | [Stranger et al. 2012](https://doi.org/10.1371/journal.pgen.1002639) |
| Childhood-onset asthma GWAS | 253 SNPs around *ORMDL3* | GWAS Catalog GCST007800 | [Ferreira et al. 2019](https://doi.org/10.1016/j.ajhg.2019.02.022) |

The tutorial file contains a **simulated** disease status. The download script removes it.

## Files in this folder

| File | Content | Made by |
|---|---|---|
| `traits_hapmap3.tsv` | Activity of 8 genes in 730 people, log2 scale, quantile normalised | `scripts/01_make_traits.R` |
| `example_*.tsv` | Small examples for Chapters 1 to 5 | `scripts/02_make_examples.sh` |
| `asthma_17q21.tsv` | Asthma results at 17q21; EA = effect allele, OA = other allele | `scripts/03_get_asthma_region.sh` |
| `genes_17q21_b36.tsv` | Gene positions: MyGene.info (build 37), moved to build 36 by the constant shift of 2,746,474 letters that 247 shared SNPs show in this region | – |

Columns of `traits_hapmap3.tsv`: `IID` person, `POP` population, `ARRAY_R` agreement of the array with the typical profile of the population, then the genes. `NDUFB10_NAIVE` contains a deliberate error for teaching (Chapter 4).

Please cite the original studies when you use these data, and check their terms before you redistribute anything.
