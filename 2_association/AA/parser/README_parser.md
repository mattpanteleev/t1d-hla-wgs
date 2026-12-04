# HLA amino acid dosage encoder

Converts HLA genotypes into amino acid dosages (0, 1, 2, or NA).

## Installation

Python 3.9.25.

```bash
pip install -r requirements.txt
```

## Input

- `--input` — TSV file with sample IDs and HLA genotypes (DQA1, DQB1, DRB1, DPB1).
- `--significant` — XLSX file with target amino acid positions and residues (`Locus`, `Position`, `Residue`). If `P_fdr_bh` is present, only rows with 0 ≤ P_fdr_bh < 0.05 are selected.
- `--alignments` — directory with IPD-IMGT/HLA protein alignments (`<locus>_prot.txt`, version 3.61.0 used in the study).
- `--output` — output TSV file.

## Usage

Run from the repository root:

```bash
python -m AA_parser.hla_aa_encoder \
    --input data/cohort.tsv \
    --significant data/residue_targets.xlsx \
    --alignments data/imgt_alignments \
    --output results/aa_dosages.tsv
```

## Output

A TSV file containing sample IDs and amino acid dosages:

- `0` — no copies of the residue.
- `1` — one copy.
- `2` — two copies.
- `NA` — unresolved genotype or residue.

The output is used as input for conditional association analysis.
