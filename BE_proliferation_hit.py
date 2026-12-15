#!/usr/bin/env python3
"""Calculate and verify MOLM13 BE proliferation hit membership.

Run: python BE_proliferation_hit.py
SNV.xlsx supplies signed, maximum-absolute guide LFC for each nuclease and
editor/locus. The script checks hit membership and discordance against the
proliferation_screen sheet. Results are kept in memory and printed only.

This starts with summarized guide LFC values, not raw reads. A single signed
maximum per nuclease does not retain all guide directions. The workbook's
proliferation_screen also supplies the original guide LFCs and final direction.
"""

from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parent
SNV_BOOK = ROOT / "SNV.xlsx"
CUTOFF = 4.0
KEY = ["editor", "CHR_ID", "CHR_POS"]


def calculate_hits(table):
    """Return locus membership and discordance based on signed absmax LFCs."""
    cas9 = pd.to_numeric(table["LFC_absmax_MOLM13_SpCas9"], errors="raise")
    spry = pd.to_numeric(table["LFC_absmax_MOLM13_SpRY"], errors="raise")
    # A missing score cannot support a hit for that nuclease.
    any_hit = cas9.abs().gt(CUTOFF) | spry.abs().gt(CUTOFF)
    discordant = ((cas9.gt(CUTOFF) & spry.lt(-CUTOFF)) |
                  (cas9.lt(-CUTOFF) & spry.gt(CUTOFF)))
    result = table[KEY].copy()
    result["hit"] = np.where(any_hit & ~discordant, "hit", "non-hit")
    result["discordant_excluded"] = np.where(discordant, "Y", "N")
    return result


def verify_directions(table, result):
    """Check that final LFC signs and stored hit directions are consistent."""
    if "hit_direction" not in table:
        raise ValueError("Missing hit_direction column in SNV.xlsx")
    if not table.loc[result.hit.eq("non-hit"), "hit_direction"].eq("non-hit").all():
        raise ValueError("Unexpected direction for non-hit loci")
    hit = table.loc[result.hit.eq("hit"), KEY + ["LFC_overall", "hit_direction"]].copy()
    overall = pd.to_numeric(hit.LFC_overall, errors="raise")
    if overall.isna().any() or overall.eq(0).any():
        raise ValueError("Missing or zero overall LFC for a hit")
    hit["LFC_direction"] = np.where(overall.gt(0), "pos", "neg")
    differs = hit.LFC_direction.ne(hit.hit_direction)
    print(f"Overall LFC sign: {int(differs.sum())} differences versus workbook hit_direction")
    if differs.any():
        print(hit.loc[differs, KEY + ["LFC_overall", "LFC_direction", "hit_direction"]].to_string(index=False))
        raise ValueError("Overall LFC sign disagrees with workbook direction")


def main():
    table = pd.read_excel(SNV_BOOK, sheet_name="proliferation_screen",
                          dtype={"CHR_ID": str})
    if table[KEY].isna().any().any() or table.duplicated(KEY).any():
        raise ValueError("Expected unique, complete editor/chromosome/position keys")
    result = calculate_hits(table)
    print(f"Input: {SNV_BOOK}")
    print(f"Editor-locus rows: {len(table)}; strict |LFC| > {CUTOFF:g}")
    differences = 0
    for column in ("hit", "discordant_excluded"):
        unequal = result[column].ne(table[column])
        n = int(unequal.sum())
        differences += n
        print(f"{column}: {n} mismatches; counts={result[column].value_counts().to_dict()}")
        if n:
            examples = result.loc[unequal, KEY + [column]].copy()
            examples["workbook_value"] = table.loc[unequal, column]
            print(examples.head(20).to_string(index=False))
    if differences:
        raise SystemExit("Calculated annotations differ from the workbook")
    print("Hit membership and exclusions match the workbook in every row.")
    verify_directions(table, result)
    print("No files written.")


if __name__ == "__main__":
    main()
