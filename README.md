# Quantitative Multi-Omics Discovery Pipeline for RIPTAC Target–Effector Pairs

End-to-end, reproducible Google Colab pipeline and manuscript for systematic **Regulated Induced Proximity Targeting Chimera (RIPTAC)** target–effector (`TP–EP`) pairing, validated across **five CPTAC cancer cohorts** (**BRCA**, **UCEC**, **CCRCC**, **PDAC**, and **LUAD**).

## Repository Structure

```text
riptac-discovery-pipeline/
├── README.md
├── LICENSE
├── RIPTAC_Manuscript.md                          # Complete manuscript draft (with Mermaid pipeline diagram, Tables 1–5, & verified refs)
├── notebooks/
│   └── RIPTAC_Discovery_Pipeline_Fixed.ipynb     # Bug-free, fully automated Colab notebook (5 CPTAC cohorts + Figures 2 & 3)
├── figures/
│   ├── Figure2_RIPTAC_Validation_BRCA.{png,pdf}
│   ├── Figure2_RIPTAC_Validation_UCEC.{png,pdf}
│   ├── Figure3_RIPTAC_PanCancer_Discovery.{png,pdf}
│   └── Figure4_RIPTAC_P1_Upgrades.{png,pdf}
└── results/
    ├── Top100_RIPTAC_{BRCA,UCEC,CCRCC,PDAC,LUAD}.csv
    ├── PanCancer_Consensus_Top15.csv
    ├── riptac_results_summary.json
    ├── P1_benchmark_audit.csv
    ├── P1_benchmark_comparison.csv
    ├── P1_RRA_Baseline_Top15.csv
    ├── P1_RRA_SafeTP_PaxDb_Top15.csv
    ├── P1_RRA_SafeTP_Hybrid_Top15.csv
    └── riptac_p1_summary.json
```

![Pan-Cancer Benchmark & Discovery](figures/Figure3_RIPTAC_PanCancer_Discovery.png)

## Key Results Summary (V2 — Includes P1 Peer-Review Upgrades)

All metrics were computed directly in Google Colab across harmonized UniProtKB/Swiss-Prot reviewed human proteins (`20,429` reviewed entries; `17,469` PaxDb 5.0 abundances; `13,218` HPA subcellular; `12,957` HPA normal-tissue IHC; `17,332` DepMap 22Q2 genes; `556/696` ChEMBL targets cached / `171` liganded).

| Cohort (*n*_pos) | CPTAC Ratio | PaxDb | **PaxDb + Safe-TP** | Hybrid (Pax+FC) | **Hybrid + Safe-TP** | `log₂FC` only | `S_ess` only | `S_lig` only | **BH-FDR (*q*, Hyb+Safe)** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **BRCA** (3) | 0.5846 | 0.7332 | **0.9203** | 0.7544 | **0.9287** | 0.6716 | 0.3694 | 0.7485 | **0.0116** |
| **UCEC** (3) | 0.4700 | 0.7059 | **0.9135** | 0.6755 | **0.9031** | 0.1022 | 0.3694 | 0.7458 | **0.0116** |
| **CCRCC** (3) | 0.6373 | 0.7166 | **0.9151** | 0.7142 | **0.9085** | 0.4044 | 0.3249 | 0.7491 | **0.0116** |
| **PDAC** (1) | 0.9160 | 0.9399 | **0.9825** | 0.9358 | **0.9729** | 0.6964 | 0.8221 | 0.3861 | **0.0478** |
| **LUAD** (1) | 0.7039 | 0.9717 | **0.9897** | 0.9493 | **0.9771** | 0.6184 | 0.8223 | 0.3808 | **0.0478** |

- **Stoichiometric Gating:** PaxDb 5.0 absolute protein abundance (`log2(ppm + 1)`) outperformed CPTAC relative TMT ratios in **5/5 cohorts** (ΔAUROC **+0.024 to +0.268**).
- **TP Non-Essentiality (`1 − S_ess(TP)`):** Boosted AUROC to **0.903–0.990**, achieving **BH-FDR < 0.05 in 5/5 cohorts** and outperforming all single-feature baselines.
- **Exact Filter Audit:** `ER–BRD4` failed solely on HPA subcellular reliability (`ER` not `Enhanced`/`Supported`); `AR–CBP` failed solely on `CREBBP` paralog buffering (`S_ess = 0.050–0.065`).
- **Safe-TP RRA Consensus (5/5 cohorts, `Chronos_pan > −0.5`):** Purged toxic `CDK1`/`TOP2A` scaffolds and elevated the non-essential **`SFN` (14-3-3σ)** axis (`Chronos_pan = −0.110`, `vital_ihc_max = 0.0`): **`SFN–PLK1`** (mean rank **0.28%**), **`SFN–CHEK1`** (`0.33%`), **`SFN–WEE1`** (`0.37%`), **`SFN–KIF11`** (`0.44%`), **`SFN–BRD4`** (`1.03%`).
- **Honest Joint Sensitivity (200× MC):** Weights-only full *ρ* = **0.9993** (Top-10% *ρ* = **0.922**); joint weights + 5 gate hyperparameters full *ρ* = **0.991–0.992** (**Top-10% *ρ* = 0.760–0.767**, AUROC **0.732 ± 0.018 / 0.702 ± 0.015**).

![P1 Peer-Review Upgrades: Safe-TP, Hybrid Stoichiometry, RRA & Joint Sensitivity](figures/Figure4_RIPTAC_P1_Upgrades.png)

## Quick Start (Google Colab)

1. Open [`notebooks/RIPTAC_Discovery_Pipeline_Fixed.ipynb`](notebooks/RIPTAC_Discovery_Pipeline_Fixed.ipynb) in Google Colab.
2. Click **Runtime → Run all** (no manual DepMap uploads required — all datasets download automatically and cache to `/MyDrive/RIPTAC_Data/`).
3. Outputs (CSVs, JSON summary, and 300 DPI PNG / vector PDF figures) are saved to `/MyDrive/RIPTAC_Data/`.

### Key Data-Engineering Fixes Included

1. **HPA v24+ migration:** `normal_tissue.tsv.zip` (404) → `normal_ihc_data.tsv.zip`.
2. **UniProt→HPA mapping:** Replaced broken `ENSG` regex on `xref_ensembl` (0 matches, stream returns `ENST` only) with primary HGNC `Gene name` mapping.
3. **Per-organ IHC max aggregation:** Fixed multi-cell-type over-counting in `vital_ihc_penalty` so `S_spec ∈ [0, 1]`.
4. **Automated CPTAC & DepMap retrieval:** Replaced Zenodo-blocked `cptac` package with direct **NCI PDC GraphQL (`PDC000120`)** + **LinkedOmics** (`LUAD`, `PDAC`, `CCRCC`, `UCEC`), and retrieved **DepMap 22Q2** via **Bioconductor ExperimentHub (`EH7554`/`EH7558`)**.
5. **Fast checkpointed ChEMBL retrieval:** Batched single-protein target lookup + unsorted `only=pchembl_value` tiered probes with persistent CSV caching.
6. **Abundance-filter fix:** Default `tp_abundance_pct=0.0` with explicit benchmark against the heuristic `0.6` cutoff (which dropped all positive controls in UCEC).
7. **Seaborn compatibility:** Fixed `sns.boxplot(..., linewidth=0.9)` (`lw` raises `TypeError` in newer matplotlib/seaborn).

## Citation

See full manuscript and verified references in [`RIPTAC_Manuscript.md`](RIPTAC_Manuscript.md).

## License

This repository is licensed under the [MIT License](LICENSE).
