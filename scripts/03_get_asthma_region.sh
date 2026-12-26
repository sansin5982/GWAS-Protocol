#!/usr/bin/env bash
# Optional. Cuts the 17q21 region out of the childhood-onset asthma GWAS of Ferreira et al. 2019 (about 200 MB).
# The finished file is already in data/.
set -euo pipefail
cd "$(dirname "$0")/.."
url=https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST007001-GCST008000/GCST007800/harmonised/30929738-GCST007800-EFO_0004591-build37.f.tsv.gz
[ -s data/download/asthma.gz ] || curl --http1.1 -fsSL -o data/download/asthma.gz "$url"
awk '$1 == 17 && $4 > 34900000 && $4 < 35750000 {print $2 "\t" $4}' work/ceu.bim > work/region.txt
{ printf "SNP\tPOS_b36\tPOS_b37\tEA\tOA\tEAF\tOR\tSE\tP\n"
  zcat data/download/asthma.gz | awk -F'\t' 'NR == FNR {p[$1] = $2; next} ($1 in p) {print $1, p[$1], $3, $4, $5, $6, $7, $8, $9}' OFS='\t' work/region.txt - ; } > data/asthma_17q21.tsv
wc -l data/asthma_17q21.tsv
