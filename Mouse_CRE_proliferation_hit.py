#!/usr/bin/env python3
"""Recalculate the K562 NoAdm mouse CRE hits and check CRE.xlsx.

Run: python Mouse_CRE_proliferation_hit.py
All input sheets are in CRE.xlsx beside this script. The normalized counts
sheet already has positive and negative control guides removed.
The mapping is taken from the sgRNA summary sheet, not its LFC or RRA values.
No files are written. Two IV-M2 organs have only one available replicate.
"""

from collections import Counter, defaultdict
from pathlib import Path
import re

import pandas as pd


ROOT = Path(__file__).resolve().parent
BOOK = ROOT / "CRE.xlsx"
COUNTS_SHEET = "mouse_normalized_counts"
META_SHEET = "mouse_organ_hit_meta"
MICE = ("IV-M2", "IV-M3", "IV-M7", "SC-M2", "SC-M3", "SC-M8")


def target_to_cre_ids(cre_ids, raw_targets):
    """Reverse the workbook's CRE-to-guide-target name conversion."""
    targets = set(raw_targets)
    by_e = defaultdict(list)
    for target in targets:
        match = re.search(r"(E\d+)$", target)
        if match:
            by_e[match.group(1)].append(target)
    mapping = {}
    for cre in cre_ids:
        cre = str(cre).strip()
        if cre in targets:
            target = cre
        elif re.fullmatch(r"(E\d+)_(batch\d+(?:_bed\d+)?|bacth\d+)", cre):
            match = re.fullmatch(r"(E\d+)_(batch\d+(?:_bed\d+)?|bacth\d+)", cre)
            target = f"{match.group(2)}_{match.group(1)}"
        elif cre.startswith(("Enh", "Vista")):
            name = cre.lower()
            target = "batch4_" + name if "batch4_" + name in targets else name
        elif cre.startswith("Candi"):
            names = ("table6_" + cre.lower(), cre.lower(), "batch4_" + cre.lower())
            target = next((name for name in names if name in targets), None)
        elif re.fullmatch(r"E\d+", cre) and len(by_e[cre]) == 1:
            target = by_e[cre][0]
        else:
            target = None
        if target not in targets or target in mapping:
            raise ValueError(f"Cannot uniquely map CRE {cre} to target {target}")
        mapping[target] = cre
    return mapping


def calculate_hits():
    counts = pd.read_excel(BOOK, sheet_name=COUNTS_SHEET).set_index("sgRNA")
    if counts.index.has_duplicates or counts.isna().any().any():
        raise ValueError("Duplicate guides or missing normalized counts")
    guides = pd.read_excel(BOOK, sheet_name="sgRNA", usecols=["sgRNA", "Gene"])
    if guides.sgRNA.duplicated().any() or guides.Gene.isna().any():
        raise ValueError("Duplicate guides or missing guide targets")
    guides["Gene"] = guides.Gene.str.replace(r"_part\d+$", "", regex=True)
    guide_to_target = guides.set_index("sgRNA").Gene
    if not counts.index.isin(guide_to_target.index).all():
        raise ValueError("Some count-matrix sgRNAs have no target mapping")
    cre = pd.read_excel(BOOK, sheet_name="proliferation_screen", usecols=["id"])
    mapping = target_to_cre_ids(cre.id, guide_to_target)
    meta = pd.read_excel(BOOK, sheet_name=META_SHEET)
    meta = meta[meta.sample_name.str.startswith("M_CRISPRi_K562_NoAdm_")]
    if meta.sample_name.duplicated().any():
        raise ValueError("Duplicate organ samples in metadata")
    n_top = int(len(counts) * 0.01)
    if n_top < 1:
        raise ValueError("Too few guides for top 1%")

    mouse_hits = defaultdict(set)
    organ_hits = {}
    for row in meta.itertuples(index=False):
        name = row.sample_name
        cols = [c for c in counts if c == name or re.fullmatch(re.escape(name) + r"_rep\d+", c)]
        if len(cols) != row.rep:
            raise ValueError(f"Unexpected replicate count for {name}: {cols}")
        top = [set(counts[col].nlargest(n_top).index) for col in cols]
        common = set.intersection(*top)
        target_counts = Counter(guide_to_target.loc[list(common)])
        target_hits = {target for target, n in target_counts.items() if n >= 2}
        if any(target not in mapping for target in target_hits):
            raise ValueError(f"Unmapped organ hits in {name}: {target_hits - mapping.keys()}")
        hits = {mapping[target] for target in target_hits}
        if (n_top != row.top_1pct_sgRNA_count or
            len(common) != row.intersect_rep_sgRNA_count or
            len(target_counts) != row.enh_count or
            len(hits) != row.enh_count_with_gte_2_sgRNA):
            raise ValueError(f"Calculated counts disagree with organ metadata for {name}")
        organ_hits[name] = hits
        parts = name.split("_")
        mouse_hits[parts[5] + "-" + parts[6]].update(hits)
    if set(mouse_hits) != set(MICE):
        raise ValueError(f"Unexpected mouse IDs: {set(mouse_hits)}")
    all_ids = sorted(set().union(*mouse_hits.values()))
    result = pd.DataFrame(index=pd.Index(all_ids, name="id"))
    for mouse in MICE:
        result[f"hit_{mouse}"] = result.index.isin(mouse_hits[mouse])
    result["n_independent_mice"] = result[[f"hit_{m}" for m in MICE]].sum(axis=1)
    result["robust_hit"] = result.n_independent_mice.ge(2)
    result["n_organ_samples"] = [sum(cid in hits for hits in organ_hits.values()) for cid in result.index]
    result["organ_samples"] = [";".join(sorted(name for name, hits in organ_hits.items() if cid in hits)) for cid in result.index]
    return result, organ_hits, n_top


def main():
    result, organs, n_top = calculate_hits()
    expected = pd.read_excel(BOOK, sheet_name="mouse_screen").set_index("id")
    if expected.index.has_duplicates:
        raise ValueError("Duplicate CRE IDs in mouse_screen")
    missing = expected.index.difference(result.index)
    extra = result.index.difference(expected.index)
    print(f"Input: {BOOK}\nNormalized counts sheet: {COUNTS_SHEET}; organ metadata sheet: {META_SHEET}")
    print(f"Organ samples: {len(organs)}; guides per replicate top 1%: {n_top}")
    print(f"Candidate CREs: calculated={len(result)}, workbook={len(expected)}; "
          f"missing={len(missing)}, extra={len(extra)}")
    if len(missing) or len(extra):
        print(f"Missing IDs: {missing.tolist()[:20]}; extra IDs: {extra.tolist()[:20]}")
        raise SystemExit("Candidate CRE IDs differ from the workbook")
    expected = expected.loc[result.index]
    columns = [f"hit_{m}" for m in MICE] + ["n_independent_mice", "robust_hit", "n_organ_samples", "organ_samples"]
    total_diff = 0
    for col in columns:
        unequal = result[col].ne(expected[col])
        n = int(unequal.sum())
        total_diff += n
        print(f"{col}: {n} mismatches" + (f"; hits={int(result[col].sum())}" if col.startswith('hit_') else ""))
        if n:
            print(pd.DataFrame({"calculated": result.loc[unequal, col], "workbook": expected.loc[unequal, col]}).head(20).to_string())
    print(f"Robust hits (at least 2 mice): {int(result.robust_hit.sum())}")
    if total_diff:
        raise SystemExit("Calculated annotations differ from the workbook")
    print("All calculated annotations match the workbook; no files written.")


if __name__ == "__main__":
    main()
