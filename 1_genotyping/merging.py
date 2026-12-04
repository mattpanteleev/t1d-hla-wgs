#!/usr/bin/env python3

import argparse
from pathlib import Path

import pandas as pd


LOCI = [
    "A", "B", "C", "DQA1", "DQB1", "DRB1",
    "DOA", "DMA", "DMB", "DPA1", "DPB1",
    "DRA", "DRB3", "DRB5"
]


def load_g_groups(path):
    groups = {}

    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue

            locus, alleles, group = line.strip().split(";")[:3]

            if group:
                groups[locus + group] = [
                    locus + a for a in alleles.split("/")
                ]

    return groups


def parse_alleles(value):
    if pd.isna(value) or str(value).strip() in ["NA", "Not typed", "", "nan"]:
        return []

    return [
        a.strip().removeprefix("HLA-")
        for a in str(value).split(",")
        if a.strip()
    ]


def truncate(allele, n):
    return ":".join(allele.split(":")[:n])


def expand_g_groups(alleles, groups):
    result = []

    for a in alleles:
        result.extend(groups.get(a, [a]))

    return result


def clean_call(alleles):
    for n in [3, 2]:
        variants = {truncate(a, n) for a in alleles}

        if len(variants) == 1:
            return variants.pop()

    return "NA"


def count_matches(h1, h2, k1, k2, n):
    h1, h2, k1, k2 = [
        {truncate(a, n) for a in alleles}
        for alleles in (h1, h2, k1, k2)
    ]

    direct = bool(h1 & k1) + bool(h2 & k2)
    swapped = bool(h1 & k2) + bool(h2 & k1)

    return max(direct, swapped)


def read_table(path):
    if path.suffix.lower() in [".xlsx", ".xls"]:
        df = pd.read_excel(path)
    else:
        df = pd.read_csv(path, sep="\t")

    df["sample_id"] = df.iloc[:, 0].astype(str).str.split("_").str[0]

    return df.set_index("sample_id")


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("--hlahd", type=Path,
                        default=Path("data/hlahd_calls.tsv"))
    parser.add_argument("--kourami", type=Path,
                        default=Path("data/kourami_calls.tsv"))
    parser.add_argument("--nom-g", type=Path,
                        default=Path("resources/hla_nom_g.txt"))
    parser.add_argument("--out-clean", type=Path,
                        default=Path("results/hlahd_cleaned.tsv"))
    parser.add_argument("--out-conc", type=Path,
                        default=Path("results/concordance_summary.tsv"))

    args = parser.parse_args()

    groups = load_g_groups(args.nom_g)
    hlahd = read_table(args.hlahd)
    kourami = read_table(args.kourami)

    samples = hlahd.index.intersection(kourami.index)
    print(f"Common samples: {len(samples)}")

    cleaned = pd.DataFrame(index=samples)
    results = []

    for locus in LOCI:
        c1, c2 = f"{locus}_1", f"{locus}_2"

        if not all(c in hlahd.columns and c in kourami.columns
                   for c in [c1, c2]):
            continue

        counts = {
            "both_typed_alleles": 0,
            "only_hlahd_alleles": 0,
            "only_kourami_alleles": 0,
            "both_na_alleles": 0,
            "match_1field": 0,
            "match_2field": 0,
            "match_3field": 0,
        }

        clean1, clean2 = [], []

        for sample in samples:
            h1 = parse_alleles(hlahd.loc[sample, c1])
            h2 = parse_alleles(hlahd.loc[sample, c2])

            k1 = expand_g_groups(
                parse_alleles(kourami.loc[sample, c1]), groups
            )
            k2 = expand_g_groups(
                parse_alleles(kourami.loc[sample, c2]), groups
            )

            clean1.append(clean_call(h1))
            clean2.append(clean_call(h2))

            h_typed = bool(h1 and h2)
            k_typed = bool(k1 and k2)

            if h_typed and k_typed:
                counts["both_typed_alleles"] += 2

                for n in [1, 2, 3]:
                    counts[f"match_{n}field"] += count_matches(
                        h1, h2, k1, k2, n
                    )

            elif h_typed:
                counts["only_hlahd_alleles"] += 2

            elif k_typed:
                counts["only_kourami_alleles"] += 2

            else:
                counts["both_na_alleles"] += 2

        cleaned[c1] = clean1
        cleaned[c2] = clean2

        results.append({"locus": locus, **counts})

    summary = pd.DataFrame(results).set_index("locus")

    # Overall concordance across loci
    summary.loc["OVERALL"] = summary.sum()

    for n in [1, 2, 3]:
        summary[f"conc_{n}field_pct"] = (
            100 * summary[f"match_{n}field"]
            / summary["both_typed_alleles"]
        ).fillna(0).round(2)

    args.out_clean.parent.mkdir(parents=True, exist_ok=True)
    args.out_conc.parent.mkdir(parents=True, exist_ok=True)

    cleaned.to_csv(args.out_clean, sep="\t")
    summary.to_csv(args.out_conc, sep="\t")

    print(summary[[
        "both_typed_alleles",
        "conc_1field_pct",
        "conc_2field_pct",
        "conc_3field_pct"
    ]])


if __name__ == "__main__":
    main()
