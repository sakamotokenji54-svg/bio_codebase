#!/usr/bin/env python3
"""
Clonotype diversity metrics for TCR/BCR repertoire data.

Reads an AIRR-format rearrangement table (TSV), groups reads into clonotypes
(V gene + J gene + CDR3 amino acid), and reports per-sample diversity:

  - number of unique clonotypes (richness)
  - Shannon entropy and normalized clonality (1 - Pielou evenness)
  - Simpson index and inverse Simpson
  - share of the repertoire held by the top 10 clones

Usage:
    python clonotype_diversity.py rearrangements.tsv -o diversity.tsv
    python clonotype_diversity.py rearrangements.tsv --top-clones top.tsv
"""

import argparse
import sys

import numpy as np
import pandas as pd

REQUIRED = ["sample_id", "v_call", "j_call", "junction_aa"]


def load_airr(path):
    df = pd.read_csv(path, sep="\t", dtype=str)
    missing = [c for c in REQUIRED if c not in df.columns]
    if missing:
        sys.exit(f"Missing required AIRR columns: {', '.join(missing)}")

    # keep productive rearrangements only, if the column exists
    if "productive" in df.columns:
        df = df[df["productive"].str.upper().isin(["T", "TRUE"])]

    df = df.dropna(subset=["junction_aa"])
    df = df[df["junction_aa"].str.len() > 0]

    # strip allele info: TRBV5-1*01 -> TRBV5-1
    for col in ("v_call", "j_call"):
        df[col] = df[col].str.split(",").str[0].str.split("*").str[0]

    if "duplicate_count" in df.columns:
        df["count"] = pd.to_numeric(df["duplicate_count"], errors="coerce").fillna(1)
    else:
        df["count"] = 1
    return df


def call_clonotypes(df):
    return (
        df.groupby(["sample_id", "v_call", "j_call", "junction_aa"], as_index=False)["count"]
        .sum()
        .sort_values(["sample_id", "count"], ascending=[True, False])
    )


def diversity(counts):
    counts = np.asarray(counts, dtype=float)
    total = counts.sum()
    p = counts / total
    richness = len(counts)
    shannon = -np.sum(p * np.log(p))
    evenness = shannon / np.log(richness) if richness > 1 else 0.0
    simpson = np.sum(p ** 2)
    top10 = np.sort(p)[::-1][:10].sum()
    return {
        "total_reads": int(total),
        "richness": richness,
        "shannon": round(shannon, 4),
        "clonality": round(1 - evenness, 4),
        "simpson": round(simpson, 4),
        "inverse_simpson": round(1 / simpson, 2),
        "top10_fraction": round(top10, 4),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("airr_tsv", help="AIRR rearrangement TSV")
    ap.add_argument("-o", "--out", default="-", help="output TSV (default: stdout)")
    ap.add_argument("--top-clones", help="also write the top 20 clonotypes per sample here")
    args = ap.parse_args()

    clones = call_clonotypes(load_airr(args.airr_tsv))
    rows = [{"sample_id": s, **diversity(g["count"])} for s, g in clones.groupby("sample_id")]
    result = pd.DataFrame(rows)

    result.to_csv(sys.stdout if args.out == "-" else args.out, sep="\t", index=False)

    if args.top_clones:
        clones.groupby("sample_id").head(20).to_csv(args.top_clones, sep="\t", index=False)


if __name__ == "__main__":
    main()
