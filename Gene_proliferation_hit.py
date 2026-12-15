#!/usr/bin/env python3
"""Calculate and verify proliferation gene hits in Gene.xlsx.

Input: the proliferation sheet contains MAGeCK test LFCs and tail-specific
-log10(RRA P values). The 81 essential control genes are listed explicitly
because the current sheet does not contain an essential-control annotation.

Run: python Gene_proliferation_hit.py
The results are calculated in memory and compared row by row with the existing
K562_dir, MOLM13_dir and hit columns. No files are written or modified.
This starts from MAGeCK summary values in the workbook, not raw sgRNA counts.
"""

from pathlib import Path

import numpy as np
import pandas as pd


GENE_BOOK = Path(__file__).resolve().parent / "Gene.xlsx"
LFC_CUTOFF = 1.0
RRA_CUTOFF = 2.0

# The same control set used by the Fig. 2 proliferation plotting scripts.
ESSENTIAL_GENES = {
    "KARS", "CSE1L", "TUBA1B", "ATP6AP1", "POLR1B", "NUP85", "USP5",
    "ECT2", "PRPF6", "YARS", "NARS", "NRF1", "NOL9", "SPATA5", "PSMC6",
    "TMEM199", "RUVBL2", "RPL4", "COPS6", "RAN", "UPF1", "RPL18",
    "FNTB", "IGBP1", "WDR75", "RPS11", "PSMD1", "CCT2", "PPWD1",
    "HCFC1", "RPL3", "TBCD", "PTPMT1", "MRPL34", "POLR3H", "YARS2",
    "VARS", "RPL18A", "RPS9", "SHQ1", "THOC5", "POLR3K", "FARSA",
    "GPN3", "CSNK2B", "POLR2C", "EIF5", "PSMD3", "UTP20", "SPATA5L1",
    "PMPCA", "RFC4", "CSTF1", "RPS8", "PDRG1", "GPN2", "GNB2L1",
    "WDR74", "POLR2L", "ALG2", "TUBG1", "DHDDS", "NDC80", "AARS",
    "RFC3", "RPL35", "SOD1", "RPL27A", "RUVBL1", "ATP6V0C", "HEATR1",
    "MRPL45", "KIF11", "POLR3A", "CIAO1", "RPL37A", "VPS25", "PSMB7",
    "SUPV3L1", "SPC24", "KPNB1",
}


def cell_direction(table, prefix):
    """Use direction-matched RRA and exclude the essential control genes."""
    lfc = pd.to_numeric(table[f"{prefix}_lfc"], errors="raise")
    negative = pd.to_numeric(table[f"{prefix}_neg_score_log10"], errors="raise")
    positive = pd.to_numeric(table[f"{prefix}_pos_score_log10"], errors="raise")
    if lfc.isna().any() or negative.isna().any() or positive.isna().any():
        raise ValueError(f"Missing MAGeCK summary value for {prefix}")
    eligible = ~table["Gene_id"].isin(ESSENTIAL_GENES)
    return pd.Series(
        np.select(
            [eligible & (lfc < -LFC_CUTOFF) & (negative > RRA_CUTOFF),
             eligible & (lfc > LFC_CUTOFF) & (positive > RRA_CUTOFF)],
            ["neg", "pos"], default="non-hit",
        ), index=table.index,
    )


def calculate_hits(table):
    """Combine the cell-line calls; conflicting directions are non-hits."""
    k562 = cell_direction(table, "K562")
    molm13 = cell_direction(table, "MOLM13")
    opposite = ((k562 == "neg") & (molm13 == "pos")) | (
        (k562 == "pos") & (molm13 == "neg")
    )
    hit = np.select(
        [~opposite & ((k562 == "neg") | (molm13 == "neg")),
         ~opposite & ((k562 == "pos") | (molm13 == "pos"))],
        ["neg hit", "pos hit"], default="non-hit",
    )
    return pd.DataFrame({"Gene_id": table["Gene_id"], "K562_dir": k562,
                         "MOLM13_dir": molm13, "hit": hit}, index=table.index)


def main():
    table = pd.read_excel(GENE_BOOK, sheet_name="proliferation")
    if table["Gene_id"].isna().any() or table["Gene_id"].duplicated().any():
        raise ValueError("proliferation Gene_id values must be nonempty and unique")
    missing_controls = ESSENTIAL_GENES - set(table["Gene_id"])
    if missing_controls:
        raise ValueError(f"Essential controls missing from the workbook: {sorted(missing_controls)}")

    result = calculate_hits(table)
    disagreements = 0
    print(f"Input: {GENE_BOOK}")
    print(f"Genes: {len(table)}; essential controls excluded: {len(ESSENTIAL_GENES)}")
    for column in ("K562_dir", "MOLM13_dir", "hit"):
        unequal = result[column].ne(table[column].fillna(""))
        n = int(unequal.sum())
        disagreements += n
        print(f"{column}: {n} mismatches in {len(table)} rows")
        if n:
            example = result.loc[unequal, ["Gene_id", column]].copy()
            example["workbook_value"] = table.loc[unequal, column]
            print(example.head(20).to_string(index=False))
    counts = result.hit.value_counts()
    print(f"Gene hits: neg={counts.get('neg hit', 0)}, pos={counts.get('pos hit', 0)}, "
          f"non-hit={counts.get('non-hit', 0)}")
    opposite = ((result.K562_dir == "neg") & (result.MOLM13_dir == "pos")) | (
        (result.K562_dir == "pos") & (result.MOLM13_dir == "neg")
    )
    print(f"Opposite-direction genes excluded: {int(opposite.sum())}")
    if disagreements:
        raise SystemExit("Calculated annotations differ from the workbook")
    print("All calculated annotations match the workbook; no files written.")


if __name__ == "__main__":
    main()
