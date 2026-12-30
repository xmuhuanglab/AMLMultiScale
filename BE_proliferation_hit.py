#!/usr/bin/env python3
"""Reproduce AMLmut and GWAS proliferation hits from SNV.xlsx.

Run python BE_proliferation_hit.py [SNV.xlsx] [--output hits.csv]
Requires Python 3.9+ and openpyxl. Input is the sgRNA_scores sheet of
the accompanying workbook, or sgRNA_all of the four-screen source workbook.
LFC and MAGeCK score must pass together for the same guide in one screen.
The two cell lines are pooled only after thresholding. Conflicting signs
exclude the entire locus. P values and FDR are descriptive.
"""
import argparse
import csv
import math
from collections import Counter, defaultdict
from pathlib import Path

from openpyxl import load_workbook

BOOK = Path(__file__).resolve().parents[1] / "SNV.xlsx"
MIN_LFC = 4.0
MIN_SCORE = 2.4
CELLS = ("MOLM13", "AML5")
SYSTEM = {"ABE": "SpCas9-ABE", "CBE": "SpRY-CBE"}


def records(sheet):
    rows = sheet.values
    header = next(rows)
    for row in rows:
        if any(x is not None for x in row):
            yield dict(zip(header, row))


def calculate_hits(guides):
    loci = defaultdict(list)
    seen = set()
    for row in guides:
        locus, guide = row["locus"], row["sgRNA_name"]
        if not locus or not guide or guide in seen:
            raise ValueError(f"Missing or duplicated guide: {guide}")
        seen.add(guide)
        loci[locus].append(row)

    results = {}
    for locus, rows in loci.items():
        editor, group = rows[0]["editor"], rows[0]["group"]
        passing = []
        for row in rows:
            if (row["editor"], row["group"]) != (editor, group):
                raise ValueError(f"Inconsistent annotation: {locus}")
            for cell in CELLS:
                lfc = float(row[f"LFC_{cell}"])
                score = float(row[f"score_{cell}"])
                if not math.isfinite(lfc) or not math.isfinite(score):
                    raise ValueError(f"Nonfinite measurement: {locus}, {cell}")
                if abs(lfc) >= MIN_LFC and score >= MIN_SCORE:
                    passing.append((cell, row["sgRNA_name"], lfc))
        signs = {"pos" if v > 0 else "neg" for _, _, v in passing}
        cells = [c for c in CELLS if any(t[0] == c for t in passing)]
        hit = len(signs) == 1
        conflict = len(signs) > 1
        reason = None
        if conflict:
            reason = ("locus_direction_conflict_across_cells" if len(cells) > 1
                      else "locus_direction_conflict_within_one_screen")
        results[locus] = dict(
            locus=locus, editor=editor, group=group, system=SYSTEM[editor],
            hit="hit" if hit else "non-hit",
            hit_direction=next(iter(signs)) if hit else "non-hit",
            locus_LFC=max((v for _, _, v in passing), key=abs) if hit else None,
            hit_in_cells=";".join(cells) if hit else None,
            discordant_excluded="Y" if conflict else "N", removal_reason=reason,
            hit_sgrna_names=";".join(sorted({g for _, g, _ in passing})) if hit else None,
        )
    return results


def verify(results, annotations):
    seen = set()
    for row in annotations:
        key = row["locus"]
        if key in seen or key not in results:
            raise ValueError(f"Duplicate or unknown locus: {key}")
        seen.add(key)
        for field, expected in results[key].items():
            observed = row[field]
            if field == "hit_sgrna_names":
                same = set((expected or "").split(";")) == set((observed or "").split(";"))
            elif field == "locus_LFC" and expected is not None:
                same = observed is not None and math.isclose(expected, observed, rel_tol=1e-10)
            else:
                same = observed == expected
            if not same:
                raise ValueError(f"{key} {field}: calculated {expected!r}, stored {observed!r}")
    if seen != set(results):
        raise ValueError("Locus sets differ between sheets")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path, nargs="?", default=BOOK)
    parser.add_argument("--output", type=Path, help="Optional locus-level CSV")
    args = parser.parse_args()
    book = load_workbook(args.workbook, read_only=True, data_only=True)
    try:
        sheet = "sgRNA_scores" if "sgRNA_scores" in book.sheetnames else "sgRNA_all"
        if sheet not in book.sheetnames:
            raise ValueError("Use the accompanying SNV.xlsx with guide-level scores.")
        results = calculate_hits(records(book[sheet]))
        if "proliferation_screen" in book.sheetnames:
            verify(results, records(book["proliferation_screen"]))
            print(f"Verified {len(results):,} loci against proliferation_screen.")
    finally:
        book.close()
    counts = Counter(r["hit_direction"] for r in results.values())
    print(f"Hits: {counts['pos'] + counts['neg']:,}  Positive: {counts['pos']:,}  "
          f"Negative: {counts['neg']:,}  Non-hits: {counts['non-hit']:,}")
    print("Exclusions:", dict(Counter(r["removal_reason"] for r in results.values()
                                       if r["removal_reason"])))
    if args.output:
        with args.output.open("x", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(next(iter(results.values()))))
            writer.writeheader()
            writer.writerows(results.values())


if __name__ == "__main__":
    main()

