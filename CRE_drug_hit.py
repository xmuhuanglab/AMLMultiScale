#!/usr/bin/env python3
"""Calculate and verify CRE drug-response hits from CRE.xlsx.

Run: python CRE_drug_hit.py
The input is the drug_screen sheet of CRE.xlsx beside this script. Results
are calculated in memory and printed; no result file is written. The input
beta scores are MAGeCK MLE results, not raw sgRNA counts. The workbook's
older *_dir annotations are distinct from the plotted *_plot_dir calls.
"""

from pathlib import Path

import numpy as np
import pandas as pd


CRE_BOOK = Path(__file__).resolve().parent / "CRE.xlsx"
CELLS = ("K562", "MOLM13")
DRUGS = {"Arac": "AraC", "VP16": "VP16"}
TAIL_FRACTION = 0.025
DRUG_BETA_CUTOFF = 0.6


def calculate_hits(table):
    """Calculate four screen calls and each drug's cross-cell union."""
    result = pd.DataFrame({"id": table["id"]}, index=table.index)
    details = {}
    for drug, union_name in DRUGS.items():
        for cell in CELLS:
            prefix = f"{cell}_{drug}"
            dmso = pd.to_numeric(table[f"{prefix}_DMSO_beta"], errors="raise")
            treated = pd.to_numeric(table[f"{prefix}_drug_beta"], errors="raise")
            delta = pd.to_numeric(table[f"{prefix}_delta"], errors="raise")
            if dmso.isna().any() or treated.isna().any() or delta.isna().any():
                raise ValueError(f"Missing beta or delta beta in {prefix}")
            if not np.isclose(treated - dmso, delta, rtol=1e-10, atol=1e-10).all():
                raise ValueError(f"{prefix} delta beta does not match drug minus DMSO")

            # Match the original plotting code: use the boundary value at the
            # floor(2.5% * N)th position, including ties at that boundary.
            n_tail = int(len(delta) * TAIL_FRACTION)
            if n_tail < 1:
                raise ValueError(f"Too few CREs to define tails for {prefix}")
            ordered = delta.sort_values()
            low, high = ordered.iloc[n_tail - 1], ordered.iloc[-n_tail]
            result[f"{prefix}_plot_dir"] = np.select(
                [(delta <= low) & (treated <= -DRUG_BETA_CUTOFF),
                 (delta >= high) & (treated >= DRUG_BETA_CUTOFF)],
                ["sens", "res"], default="non-hit",
            )
            details[prefix] = (n_tail, low, high)

        first = result[f"{CELLS[0]}_{drug}_plot_dir"]
        second = result[f"{CELLS[1]}_{drug}_plot_dir"]
        sens = (first == "sens") | (second == "sens")
        res = (first == "res") | (second == "res")
        # Opposite calls across cell lines are excluded from the union.
        result[f"{union_name}_union_hit"] = np.select(
            [sens & ~res, res & ~sens], ["sens", "res"], default="non-hit"
        )
        details[f"{union_name}_conflicts"] = int((sens & res).sum())
    return result, details


def main():
    table = pd.read_excel(CRE_BOOK, sheet_name="drug_screen")
    if table.id.isna().any() or table.id.duplicated().any():
        raise ValueError("drug_screen id values must be nonempty and unique")
    result, details = calculate_hits(table)
    print(f"Input: {CRE_BOOK}")
    print(f"CREs / rows: {len(table)}")
    disagreements = 0
    for drug, union_name in DRUGS.items():
        for cell in CELLS:
            prefix = f"{cell}_{drug}"
            n_tail, low, high = details[prefix]
            print(f"{prefix}: tail rank={n_tail}, delta cutoffs <= {low:g} and >= {high:g}")
        print(f"{union_name}: opposite-direction CREs excluded = {details[f'{union_name}_conflicts']}")
    columns = [f"{cell}_{drug}_plot_dir" for drug in DRUGS for cell in CELLS]
    columns += [f"{name}_union_hit" for name in DRUGS.values()]
    for column in columns:
        unequal = result[column].ne(table[column].fillna(""))
        n = int(unequal.sum())
        disagreements += n
        counts = result[column].value_counts()
        print(f"{column}: {n} mismatches; res={counts.get('res', 0)}, "
              f"sens={counts.get('sens', 0)}, non-hit={counts.get('non-hit', 0)}")
        if n:
            example = result.loc[unequal, ["id", column]].copy()
            example["workbook_value"] = table.loc[unequal, column]
            print(example.head(20).to_string(index=False))
    if disagreements:
        raise SystemExit("Calculated annotations differ from the workbook")
    print("All calculated annotations match the workbook; no files written.")


if __name__ == "__main__":
    main()
