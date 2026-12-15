#!/usr/bin/env python3
"""Calculate and verify drug-response gene hits in Gene.xlsx.

Input: the drug sheet contains MAGeCK MLE drug and DMSO beta scores for the
K562 Ara-C and VP-16 screens. This script computes delta beta, calls hits in
each drug, and combines them for comparison with the workbook annotations.

Run: python Gene_drug_hit.py
Results and comparisons are kept in memory and printed to the terminal. No
files are written or modified. This starts from MAGeCK MLE beta scores, not
raw sgRNA counts. The workbook's older AraC_dir/VP16_dir columns use different
annotations; the plotted calls are AraC_plot_hit and VP16_plot_hit.
"""

from pathlib import Path

import numpy as np
import pandas as pd


GENE_BOOK = Path(__file__).resolve().parent / "Gene.xlsx"
DELTA_CUTOFF = 2.0
DRUG_BETA_CUTOFF = 1.5
DRUGS = ("AraC", "VP16")


def calculate_hits(table):
    """Return drug-specific calls and the union for each gene."""
    result = pd.DataFrame({"Gene": table["Gene"]}, index=table.index)
    for drug in DRUGS:
        dmso = pd.to_numeric(table[f"{drug}_DMSO_beta"], errors="raise")
        treated = pd.to_numeric(table[f"{drug}_drug_beta"], errors="raise")
        stored_delta = pd.to_numeric(table[f"{drug}_delta"], errors="raise")
        if dmso.isna().any() or treated.isna().any() or stored_delta.isna().any():
            raise ValueError(f"Missing beta or delta beta in {drug}")
        result[f"{drug}_delta"] = treated - dmso
        # Use the supplied workbook delta for thresholding after verifying
        # that it is the drug-minus-DMSO value; this preserves exact boundaries.
        if not np.isclose(result[f"{drug}_delta"], stored_delta,
                          rtol=1e-10, atol=1e-10).all():
            raise ValueError(f"{drug} delta beta does not match drug minus DMSO")
        result[f"{drug}_plot_hit"] = np.select(
            [(stored_delta >= DELTA_CUTOFF) & (treated >= DRUG_BETA_CUTOFF),
             (stored_delta <= -DELTA_CUTOFF) & (treated <= -DRUG_BETA_CUTOFF)],
            ["res hit", "sens hit"], default="non-hit",
        )

    has_res = ((result.AraC_plot_hit == "res hit") |
               (result.VP16_plot_hit == "res hit"))
    has_sens = ((result.AraC_plot_hit == "sens hit") |
                (result.VP16_plot_hit == "sens hit"))
    if (has_res & has_sens).any():
        raise ValueError("Opposite drug-response directions require a defined union rule")
    result["hit"] = np.select([has_res, has_sens], ["res hit", "sens hit"],
                              default="non-hit")
    return result


def main():
    table = pd.read_excel(GENE_BOOK, sheet_name="drug")
    if table.Gene.isna().any() or table.Gene.duplicated().any():
        raise ValueError("drug-sheet Gene values must be nonempty and unique")
    result = calculate_hits(table)
    print(f"Input: {GENE_BOOK}")
    print(f"Genes / rows: {len(table)}")
    disagreements = 0
    for column in ("AraC_plot_hit", "VP16_plot_hit", "hit"):
        unequal = result[column].ne(table[column].fillna(""))
        n = int(unequal.sum())
        disagreements += n
        print(f"{column}: {n} mismatches in {len(table)} rows")
        if n:
            example = result.loc[unequal, ["Gene", column]].copy()
            example["workbook_value"] = table.loc[unequal, column]
            print(example.head(20).to_string(index=False))
        counts = result[column].value_counts()
        print(f"  res hit={counts.get('res hit', 0)}, "
              f"sens hit={counts.get('sens hit', 0)}, "
              f"non-hit={counts.get('non-hit', 0)}")
    if disagreements:
        raise SystemExit("Calculated annotations differ from the workbook")
    print("All calculated annotations match the workbook; no files written.")


if __name__ == "__main__":
    main()
