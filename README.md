# AMLMultiScale

## Overview

This repository contains analysis code and data accompanying the study:

**Multi-scale CRISPR screens identify functional non-coding regulatory variants in acute myeloid leukemia**

The Python scripts are used to identify functional hits from CRE-targeting, gene-targeting, base editing, drug response, and in vivo CRISPR screens.

## Repository contents

### Analysis scripts

| Script | Description | Input data |
|---|---|---|
| `CRE_proliferation_hit.py` | Hit identification in CRE proliferation screens | `Supplementary Table: CRE.xlsx` |
| `CRE_drug_hit.py` | Hit identification in CRE drug response screens | `Supplementary Table: CRE.xlsx` |
| `Gene_proliferation_hit.py` | Hit identification in gene proliferation screens | `Supplementary Table: Gene.xlsx` |
| `Gene_drug_hit.py` | Hit identification in gene drug response screens | `Supplementary Table: Gene.xlsx` |
| `BE_proliferation_hit.py` | Hit identification in base editing proliferation screens | `Supplementary Table: SNV.xlsx` |
| `Mouse_CRE_proliferation_hit.py` | Hit identification in in vivo CRE screens | `Supplementary Table: CRE.xlsx` |


## Usage

Keep all Python scripts and Excel files in the same directory.

Run the corresponding Python script to identify hits for each screening experiment.

For example:

```bash
python CRE_proliferation_hit.py
```

## Citation

Publication information will be added upon publication.
