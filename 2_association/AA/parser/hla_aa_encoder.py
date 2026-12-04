#!/usr/bin/env python3

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd


LOCI = ("DQA1", "DQB1", "DRB1", "DPB1")
ALPHA = 0.05
MISSING = {"", "NA", "N/A", "NaN", "."}
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"


def require_columns(df, columns, path):
    missing = set(columns) - set(df.columns)
    if missing:
        raise ValueError(f"{path.name}: missing columns {', '.join(sorted(missing))}")


def read_genotypes(path):
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, encoding="utf-8-sig")
    if not isinstance(df.index, pd.RangeIndex):
        raise ValueError(f"{path.name}: inconsistent number of fields")
    if "Sample_ID" not in df:
        df = df.rename(columns={"ID": "Sample_ID"})
    columns = [f"{gene}_{i}" for gene in LOCI for i in (1, 2)]
    require_columns(df, ["Sample_ID", *columns], path)
    df["Sample_ID"] = df["Sample_ID"].str.strip()
    if df.empty or df["Sample_ID"].eq("").any():
        raise ValueError(f"{path.name}: empty sample IDs or no samples")
    df = df.set_index("Sample_ID", verify_integrity=True)
    df = df[columns].apply(lambda col: col.str.strip())
    for gene in LOCI:
        for i in (1, 2):
            col = f"{gene}_{i}"
            values = df[col]
            valid = values.str.fullmatch(rf"{gene}\*\d+(?::\d+)+[A-Z]?")
            if (~valid & ~values.isin(MISSING)).any():
                raise ValueError(f"{path.name}: invalid HLA alleles in {col}")
    return df


def read_targets(path):
    df = pd.read_excel(path, dtype=str, keep_default_na=False, engine="openpyxl")
    columns = ["Locus", "Position", "Residue"]
    require_columns(df, columns, path)
    df["Locus"] = df["Locus"].str.strip()
    df = df.loc[df["Locus"].isin(LOCI)].copy()
    if "P_fdr_bh" in df:
        q = pd.to_numeric(df["P_fdr_bh"])
        df = df.loc[q.ge(0) & q.lt(ALPHA)]
    df = df[columns].copy()
    positions = df["Position"].str.strip().str.replace(r"^Pos\.", "", regex=True)
    if not positions.str.fullmatch(r"-?[1-9]\d*").all():
        raise ValueError(f"{path.name}: invalid amino acid positions")
    df["Position"] = positions.astype(int)
    df["Residue"] = df["Residue"].str.strip()
    if not df["Residue"].str.fullmatch(f"[{AMINO_ACIDS}]").all():
        raise ValueError(f"{path.name}: invalid amino acid residues")
    if df.empty or df.duplicated().any():
        raise ValueError(f"{path.name}: no targets or duplicate targets")
    df["Marker"] = df["Locus"] + "_" + df["Position"].astype(str) + "_" + df["Residue"]
    return df


def read_blocks(path, gene):
    header, ruler, rows = None, "", {}
    with path.open(encoding="utf-8-sig") as f:
        for line_number, line in enumerate(f, 1):
            line = line.rstrip("\r\n")
            if re.match(r"^\s*Prot(?=\s|$)", line):
                if header is not None:
                    yield header, ruler, rows
                header, ruler, rows = line, "", {}
                continue
            if header is None:
                continue
            if line.lstrip().startswith("|"):
                ruler = line
                continue
            match = re.match(r"^\s*([A-Z0-9]+\*[0-9]+(?::[0-9]+)+[A-Z]?)(?=\s|$)", line)
            if match is None:
                continue
            allele = match.group(1)
            protein = line[match.end():]
            if not allele.startswith(f"{gene}*") or allele in rows:
                raise ValueError(f"{path.name}:{line_number}: wrong locus or duplicate allele {allele}")
            if not re.fullmatch(r"[A-Z.*\s-]*", protein):
                raise ValueError(f"{path.name}:{line_number}: invalid alignment characters")
            rows[allele] = " " * match.end() + protein
    if header is not None:
        yield header, ruler, rows


def parse_alignment(path, gene):
    positions, sequences = [], {}
    for header, ruler, rows in read_blocks(path, gene):
        if not rows:
            raise ValueError(f"{path.name}: empty Prot block")
        reference = next(iter(rows.values()))
        if "-" in reference:
            raise ValueError(f"{path.name}: gaps marked '-' in reference sequence")
        columns = [i for i, aa in enumerate(reference) if not aa.isspace() and aa != "."]

        if not positions:
            anchor = re.search(r"(?<!\S)1(?!\S)", header)
            if anchor is None or ruler[anchor.start():anchor.start() + 1] != "|":
                raise ValueError(f"{path.name}: missing position 1 anchor")
            if anchor.start() not in columns:
                raise ValueError(f"{path.name}: position 1 does not match the reference")
            n = columns.index(anchor.start())
            block_positions = list(range(-n, 0)) + list(range(1, len(columns) - n + 1))
        else:
            start = positions[-1] + 1
            block_positions = list(range(start, start + len(columns)))

        fragments = {}
        for allele, row in rows.items():
            row = row.ljust(len(reference))
            residues = [reference[i] if row[i] == "-" else row[i] for i in columns]
            fragments[allele] = "".join("*" if aa.isspace() else aa for aa in residues)

        for allele in sequences:
            sequences[allele].append(fragments.pop(allele, "*" * len(columns)))
        for allele, fragment in fragments.items():
            sequences[allele] = ["*" * len(positions), fragment]
        positions.extend(block_positions)

    if not positions:
        raise ValueError(f"{path.name}: no protein alignment positions")
    special = {".": "del", "*": np.nan}
    return pd.DataFrame(
        [[special.get(aa, aa) for aa in "".join(parts)] for parts in sequences.values()],
        index=pd.Index(sequences, name="Allele"),
        columns=pd.Index(positions, name="Position"),
        dtype=object,
    )


def match_alleles(queries, available):
    prefixes = {}
    for allele in available:
        suffix = allele[-1] if allele[-1].isalpha() else ""
        fields = allele.split(":")
        for n in range(2, len(fields)):
            prefixes.setdefault(":".join(fields[:n]) + suffix, allele)
    return {a: a if a in available else prefixes[a]
            for a in queries if a in available or a in prefixes}


def encode_genotypes(genotypes, alignments, targets):
    dosage, unmatched = {}, {}
    for gene, markers in targets.groupby("Locus", sort=False):
        pair = genotypes[[f"{gene}_1", f"{gene}_2"]]
        alignment = alignments[gene]
        positions = markers["Position"].unique()
        missing = set(positions) - set(alignment.columns)
        if missing:
            raise ValueError(f"HLA-{gene}: missing positions {sorted(missing)}")
        alignment = alignment.loc[:, positions]

        queries = set(pair.to_numpy().ravel()) - MISSING
        matched = match_alleles(queries, alignment.index)
        unmatched[gene] = sorted(queries - matched.keys())
        left, right = [alignment.reindex(pair[col].map(matched)).set_axis(pair.index)
                       for col in pair]
        for marker in markers.itertuples(index=False):
            a = left[marker.Position]
            b = right[marker.Position]
            count = a.eq(marker.Residue).astype("UInt8") + b.eq(marker.Residue).astype("UInt8")
            dosage[marker.Marker] = count.where(a.notna() & b.notna())

    return pd.DataFrame(dosage, index=genotypes.index).loc[:, targets["Marker"]], unmatched


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="TSV with diploid HLA genotypes")
    parser.add_argument("--significant", type=Path, required=True, help="XLSX with target residues")
    parser.add_argument("--alignments", type=Path, required=True, help="Directory with IMGT *_prot.txt files")
    parser.add_argument("--output", type=Path, required=True, help="Output dosage TSV")
    args = parser.parse_args()

    genotypes = read_genotypes(args.input)
    targets = read_targets(args.significant)
    paths = {gene: args.alignments / f"{gene}_prot.txt" for gene in targets["Locus"].unique()}
    if args.output.resolve() in {p.resolve() for p in (args.input, args.significant, *paths.values())}:
        parser.error("--output must be different from the input files")
    alignments = {gene: parse_alignment(path, gene) for gene, path in paths.items()}
    matrix, unmatched = encode_genotypes(genotypes, alignments, targets)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    matrix.to_csv(args.output, sep="\t", na_rep="NA")
    print(f"Samples: {len(matrix)}, amino acid markers: {matrix.shape[1]}")
    for gene, markers in targets.groupby("Locus", sort=False):
        print(f"{gene}: {len(markers)} markers; unmatched alleles: {', '.join(unmatched[gene]) or 'none'}")


if __name__ == "__main__":
    main()
