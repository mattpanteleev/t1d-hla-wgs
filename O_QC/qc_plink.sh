#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 1 || $# -gt 2 ]]; then
    printf 'Usage: bash %s OUTPUT_DIR [INPUT_DIR]\n' "${0##*/}" >&2
    exit 2
fi

here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
out_dir="$1"
input_dir="${2:-$here/../data/plink}"

command -v plink2 >/dev/null || { printf 'Error: plink2 not found in PATH.\n' >&2; exit 1; }

mkdir -p -- "$out_dir"
cd -- "$out_dir"

if [[ -n $(find . -mindepth 1 -maxdepth 1 -print -quit) ]]; then
    printf 'Error: Please specify an empty output directory.\n' >&2
    exit 2
fi

# 1. Subset target cohort and exclude high-LD regions

plink2 --pfile "$input_dir/cohort_raw" \
    --exclude "$input_dir/high_ld.txt" \
    --make-pgen --out cohort_step1

# 2. Sex check 

plink2 --pfile cohort_step1 --check-sex max-female-xf=0.30 min-male-xf=0.80 \
    --out cohort_sex_check

# 3. Relatedness filtering via KING kinship cutoff

plink2 --pfile cohort_step1 --king-cutoff 0.0884 --out cohort_king
plink2 --pfile cohort_step1 --make-king square --out cohort_king_matrix
plink2 --pfile cohort_step1 --make-king-table --king-table-filter 0.0884 \
    --out cohort_king_pairs
plink2 --pfile cohort_step1 --keep cohort_king.king.cutoff.in.id \
    --make-pgen --out cohort_related_filtered

# 4. Variant call rate, sample missingness and MAF filtering
plink2 --pfile cohort_related_filtered --geno 0.02 \
    --make-pgen --out cohort_geno
plink2 --pfile cohort_geno --autosome --mind 0.05 --write-samples \
    --out cohort_mind
plink2 --pfile cohort_geno --keep cohort_mind.id --maf 0.05 \
    --make-pgen --out cohort_maf_geno_mind
    
# 5. HWE

mkdir -p tmp

awk 'NR>1 && $3 == 1 {print $1}' "cohort_maf_geno_mind.psam" > tmp/controls.txt
awk 'NR>1 && $3 == 2 {print $1}' "cohort_maf_geno_mind.psam" > tmp/cases.txt


### Control

plink2 --pfile cohort_maf_geno_mind \
    --keep tmp/controls.txt \
    --hwe 1e-6 \
    --write-snplist allow-dups \
    --out tmp/controls_passed_snps

### Case

plink2 --pfile cohort_maf_geno_mind \
    --keep tmp/cases.txt \
    --hwe 1e-10 \
    --write-snplist allow-dups \
    --out tmp/cases_passed_snps


comm -12 <(sort tmp/controls_passed_snps.snplist) <(sort tmp/cases_passed_snps.snplist) > tmp/final_snps.txt


plink2 --pfile cohort_maf_geno_mind \
    --extract tmp/final_snps.txt \
    --write-samples \
    --make-pgen \
    --out cohort_maf_geno_mind_hwe
    
# 6. LD pruning for PCA

plink2 --pfile cohort_maf_geno_mind_hwe --snps-only just-acgt \
    --indep-pairwise 50 5 0.2 --out cohort_pruned
plink2 --pfile cohort_maf_geno_mind_hwe --extract cohort_pruned.prune.in \
    --make-pgen --out cohort_for_pca

# 7. Principal Component Analysis
plink2 --pfile cohort_for_pca --pca 10 approx --out cohort_pca
