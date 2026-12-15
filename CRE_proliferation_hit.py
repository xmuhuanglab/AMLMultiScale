#!/usr/bin/env python3
"""Calculate and verify CRE proliferation hit calls in CRE.xlsx.

Input: proliferation_screen contains MAGeCK test LFCs and tail-specific
-log10(RRA P values); drug_screen identifies the 7,945 library CREs.
The 148 extra proliferation_screen rows are screening controls and retain
their calculated annotations, but are excluded from the CRE library counts.

Run: python CRE_proliferation_hit.py
The results are calculated in memory and compared row by row with the existing
K562_dir, MOLM13_dir and hit columns. No files are written or modified.
This starts from MAGeCK summary values in the workbook, not raw sgRNA counts.
"""

from pathlib import Path

import numpy as np
import pandas as pd


CRE_BOOK = Path(__file__).resolve().parent / "CRE.xlsx"
LFC_CUTOFF = 1.5
RRA_CUTOFF = 2.0


def cell_direction(table, prefix):
    """Call direction using LFC and the matching negative or positive tail."""
    lfc = pd.to_numeric(table[f"{prefix}_lfc"], errors="raise")
    neg_score = pd.to_numeric(table[f"{prefix}_neg_score_log10"], errors="raise")
    pos_score = pd.to_numeric(table[f"{prefix}_pos_score_log10"], errors="raise")
    if lfc.isna().any() or neg_score.isna().any() or pos_score.isna().any():
        raise ValueError(f"Missing MAGeCK summary value for {prefix}")
    return pd.Series(
        np.select(
            [(lfc < -LFC_CUTOFF) & (neg_score > RRA_CUTOFF),
             (lfc > LFC_CUTOFF) & (pos_score > RRA_CUTOFF)],
            ["neg", "pos"],
            default="non-hit",
        ),
        index=table.index,
    )


def calculate_hits(table):
    """Return each cell-line call and the combined call for every row."""
    k562 = cell_direction(table, "i-b4-k-d")
    molm13 = cell_direction(table, "i-b4-m-d")
    opposite = ((k562 == "neg") & (molm13 == "pos")) | (
        (k562 == "pos") & (molm13 == "neg")
    )
    hit = np.select(
        [~opposite & ((k562 == "neg") | (molm13 == "neg")),
         ~opposite & ((k562 == "pos") | (molm13 == "pos"))],
        ["neg hit", "pos hit"],
        default="non-hit",
    )
    return pd.DataFrame({"id": table["id"], "K562_dir": k562,
                         "MOLM13_dir": molm13, "hit": hit}, index=table.index)


def main():
    table = pd.read_excel(CRE_BOOK, sheet_name="proliferation_screen")
    library = pd.read_excel(CRE_BOOK, sheet_name="drug_screen", usecols=["id"])
    if table["id"].isna().any() or table["id"].duplicated().any():
        raise ValueError("proliferation_screen IDs must be nonempty and unique")
    if library["id"].isna().any() or library["id"].duplicated().any():
        raise ValueError("drug_screen IDs must be nonempty and unique")
    library_ids = set(library["id"])
    missing = library_ids - set(table["id"])
    if missing:
        raise ValueError(f"{len(missing)} library IDs absent from proliferation_screen")

    result = calculate_hits(table)
    disagreements = 0
    print(f"Input: {CRE_BOOK}")
    print(f"Proliferation rows: {len(table)}; library CREs: {len(library_ids)}; "
          f"controls: {len(table) - len(library_ids)}")
    for column in ("K562_dir", "MOLM13_dir", "hit"):
        unequal = result[column].ne(table[column].fillna(""))
        n = int(unequal.sum())
        disagreements += n
        print(f"{column}: {n} mismatches in {len(table)} rows")
        if n:
            example = result.loc[unequal, ["id", column]].copy()
            example["workbook_value"] = table.loc[unequal, column]
            print(example.head(20).to_string(index=False))

    for label, mask in (("Library CREs", result.id.isin(library_ids)),
                        ("Controls", ~result.id.isin(library_ids))):
        counts = result.loc[mask, "hit"].value_counts()
        print(f"{label}: neg hit={counts.get('neg hit', 0)}, "
              f"pos hit={counts.get('pos hit', 0)}, "
              f"non-hit={counts.get('non-hit', 0)}")
    opposite = ((result.K562_dir == "neg") & (result.MOLM13_dir == "pos")) | (
        (result.K562_dir == "pos") & (result.MOLM13_dir == "neg")
    )
    print(f"Opposite-direction calls excluded: {int(opposite.sum())}")
    if disagreements:
        raise SystemExit("Calculated annotations differ from the workbook")
    print("All calculated annotations match the workbook; no files written.")


if __name__ == "__main__":
    main()
