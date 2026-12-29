# Predicting Meropenem Resistance in *Klebsiella pneumoniae*: DNA Language Models vs. XGBoost

*Genome-to-phenotype AMR prediction comparing fine-tuned DNA language models (`DNABERT`, `DNABERT-2`, `Nucleotide Transformer`) against gene-feature gradient boosting (`AMRFinderPlus` + `XGBoost`), with lineage-aware splits, a rule-based baseline and clinical error rates (VME / ME).*

---

## Overview

Carbapenem-resistant *K. pneumoniae* is a WHO critical-priority pathogen. Meropenem resistance is mostly explained by acquired carbapenemases (*bla*KPC, *bla*NDM, *bla*OXA-48-like, *bla*VIM, *bla*IMP), sometimes combined with ESBL/AmpC genes and loss of the outer-membrane porins OmpK35/OmpK36. The question this project asks is whether DNA language models add anything beyond curated AMR-gene detection, and whether results hold up once population structure is controlled. *K. pneumoniae* is highly clonal (e.g. ST258/ST11 dominate KPC carriage), so a random train/test split mostly measures how well a model memorises lineages.

1. **Dataset (the baseline everything is measured on):** a manually curated, assembled export from the EMBL-EBI AMR data portal in `data/amr_records.csv` — ~8.0k *K. pneumoniae* meropenem AST records with CLSI- and EUCAST-reinterpreted phenotypes, assembly/BioSample accessions, AST method, year, country and isolation source. The portal aggregates PATRIC/BV-BRC and CABBAGE literature-curated records, so provenance is tracked per row.

2. **Typing & Population Structure:** `Kleborate` STs and `Mash` distance clusters to define lineage-aware splits.

3. **Annotation:** `AMRFinderPlus --organism Klebsiella_pneumoniae --plus` on every assembly. It is the single source of both model inputs: the gene/mutation calls become tabular features, and its nucleotide output gives the sequences.

4. **Baselines:**
   * **Rule-based:** AMRFinderPlus carbapenemase present → resistant.
   * **XGBoost on genomic features:** gene/mutation presence–absence matrix (+ optional k-mer counts), with SHAP explanations.

5. **DNA Language Model on sequences:** fine-tune `DNABERT-2 on the AMRFinderPlus nucleotide hits (carbapenemase, β-lactamase and OmpK35/36 porin loci). Whole genomes are far beyond their context windows, so the input design is part of the experiment.

6. **Evaluation:** balanced accuracy, AUROC, F1, plus **very major error (VME)** and **major error (ME)** rates, reported on random vs. ST-held-out vs. Mash-cluster-held-out splits.

---

## Pipeline Architecture

```text
data/amr_records.csv  —  curated EMBL-EBI AMR portal export (meropenem AST: BioSample, assembly, phenotype)
  │
  ▼
[ncbi-datasets download assemblies] ──► [mlst / Kleborate ST] + [Mash sketch ─► clusters]
  │                                                     │
  ▼                                                     ▼
[AMRFinderPlus --organism Klebsiella_pneumoniae --plus]   lineage-aware splits (random · ST · cluster)
  │
  ├──► [rule: carbapenemase ⇒ R] ─────────────────────────────┐
  ├──► [gene/mutation matrix (genomic features) ─► XGBoost ─► SHAP] ──┤
  └──► [AMRFinderPlus nucleotide hits ─► DNABERT-2 · NT] ───┤
                                                              ▼
                     [metrics per split: bal. acc · AUROC · VME · ME]
                                                              ▼
                                         [comparison report / figures]
```

---

## Results

*Will be populated as each phase is completed.*

| Model | Split | Balanced Acc. | AUROC | VME % | ME % |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **Rule-based (carbapenemase)** | random / ST-held-out | *TBD* | — | *TBD* | *TBD* |
| **XGBoost (AMRFinderPlus features)** | random / ST-held-out | *TBD* | *TBD* | *TBD* | *TBD* |
| **DNABERT-2** | random / ST-held-out | *TBD* | *TBD* | *TBD* | *TBD* |

> Reference points: FDA/CLSI acceptance criteria for AST devices are roughly VME < 1.5% and ME < 3%.

---

## Quick Start

```bash
git clone https://github.com/nnbio/kleb-amr-ml.git
cd kleb-amr-ml
pixi install --all
```

---

## Acknowledgements
`train.py`, `test.py` and the `src/run_*.sh` scripts are adapted from the [DNABERT-2](https://github.com/MAGICS-LAB/DNABERT_2) repository (Zhou et al., 2023) and are not redistributed here — clone them from upstream. The GUE benchmark is from the same work.

## Disclaimer
Built for portfolio demonstration and research benchmarking with public data. **Predictions are not a substitute for laboratory AST.**
