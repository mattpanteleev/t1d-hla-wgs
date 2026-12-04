# HLA-HD and Kourami concordance

`merging.py` cleans ambiguous HLA-HD calls and calculates allele-level concordance between HLA-HD and Kourami at 1-, 2- and 3-field resolution.

## Requirements

- Python 3.9.25
- pandas 2.2.3
- openpyxl 3.1.5

```bash
python3.9 -m pip install pandas==2.2.3
```

For Excel input, also install `openpyxl` (.xlsx) or `xlrd` (.xls).

## Input

- HLA-HD and Kourami genotype tables (TSV or Excel). The first column contains sample IDs, followed by allele columns (`A_1`, `A_2`, `B_1`, `B_2`, etc.). Sample IDs are truncated at the first underscore and must be unique after truncation.
- `hla_nom_g.txt` from IPD-IMGT/HLA for G-group expansion.

## Usage

```bash
python3 merging.py \
    --hlahd hlahd.tsv \
    --kourami kourami.tsv \
    --nom-g hla_nom_g.txt \
    --out-clean cleaned.tsv \
    --out-conc summary.tsv
```

## Output

- `cleaned.tsv`: HLA-HD calls reduced to 3 or 2 fields; unresolved calls are set to NA.
- `summary.tsv`: concordance and missingness counts per locus and overall.

Concordance is calculated from the original calls, including ambiguous allele candidates, for samples with both alleles typed by both tools. Allele order is ignored. Zero comparable alleles are reported as 0% concordance.
