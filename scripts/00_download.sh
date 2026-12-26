#!/usr/bin/env bash
# Downloads the public genotype data (about 60 MB) and puts it into work/.
#   bash scripts/00_download.sh
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p work results data/download

# 1. HapMap phase 3, CEU: 165 people, 1.46 million SNPs (files prepared by Marees et al. 2018)
[ -d data/download/GWA_tutorial ] || git clone --depth 1 https://github.com/MareesAT/GWA_tutorial data/download/GWA_tutorial
unzip -qo data/download/GWA_tutorial/1_QC_GWAS.zip -d data/download
for e in bed bim fam; do cp data/download/1_QC_GWAS/HapMap_3_r3_1.$e work/ceu.$e; done

# 2. HapMap phase 3, 11 populations: 957 people, 14,389 independent SNPs (files prepared by Abraham & Inouye 2014)
[ -d data/download/flashpca ] || git clone --depth 1 https://github.com/gabraham/flashpca data/download/flashpca
for e in bed bim fam; do cp data/download/flashpca/HapMap3/data.$e work/world.$e; done
cut -f2,7 data/download/flashpca/HapMap3/relationships_w_pops_121708.txt > work/world_populations.txt

# The tutorial's disease status is simulated. We never use it, so we set it to "missing" here.
for f in work/ceu work/world; do awk '{$6 = -9; print}' $f.fam > $f.tmp && mv $f.tmp $f.fam; done
wc -l work/ceu.fam work/ceu.bim work/world.fam work/world.bim
