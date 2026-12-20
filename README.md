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
├── figures/                                      # Placeholder for exported Figure2/Figure3 PNG & PDF from Google Drive
└── results/                                      # Placeholder for Top100 CSVs, PanCancer_Consensus_Top15.csv & summary JSON
```

> **Note:** Exported high-resolution figures (`Figure2_RIPTAC_Validation_{UCEC,BRCA}.{png,pdf}`, `Figure3_RIPTAC_PanCancer_Discovery.{png,pdf}`) and tabular outputs (`Top100_RIPTAC_*.csv`, `PanCancer_Consensus_Top15.csv`, `riptac_results_summary.json`) generated during execution are stored in `/MyDrive/RIPTAC_Data/` and can be dropped directly into `figures/` and `results/`.

## Key Results Summary

All metrics were computed directly in Google Colab across harmonized UniProtKB/Swiss-Prot reviewed human proteins (`20,429` reviewed entries; `17,469` PaxDb 5.0 abundances; `13,218` HPA subcellular; `12,957` HPA normal-tissue IHC; `17,332` DepMap 22Q2 genes; `556` ChEMBL targets screened / `171` liganded).

| Cohort (T / N) | Harmonized Proteins | Evaluated Pairs (`TP × EP`) | `n_pos` | **AUROC (PaxDb)** | AUROC (CPTAC Ratio) | ΔAUROC | EF₅% (PaxDb) | EF₁₀% (PaxDb) | Mann–Whitney *p* |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **BRCA** (118 / 18) | 8,598 | 5,165 (`87 × 60`) | 3 | **0.7332** | 0.5846 | +0.149 | **6.65×** | 3.33× | 0.0774 |
| **UCEC** (95 / 49) | 10,609 | 5,343 (`90 × 60`) | 3 | **0.7059** | 0.4700 | +0.236 | 0.00× | 3.33× | 0.1045 |
| **CCRCC** (110 / 84) | 10,797 | 5,401 (`91 × 60`) | 3 | **0.7166** | 0.6373 | +0.079 | 0.00× | 3.33× | 0.0933 |
| **PDAC** (140 / 75) | 11,243 | 5,311 (`91 × 59`) | 1 | **0.9399** | 0.9160 | +0.024 | 0.00× | **9.98×** | 0.0605 |
| **LUAD** (110 / 101) | 9,953 | 4,673 (`80 × 59`) | 1 | **0.9717** | 0.7039 | +0.268 | **19.97×** | **9.99×** | **0.0476** |

- **Stoichiometric Gating:** PaxDb 5.0 absolute protein abundance (`log2(ppm + 1)`) outperformed CPTAC relative TMT ratios in **5/5 cohorts**.
- **Gate Ablation (UCEC):** Full Model (`0.706`) → No `G_loc` (`0.580`) → No `G_stoich` (`0.524`) → No Gates (`0.394`).
- **Weight Sensitivity (100× ±0.15 Monte Carlo):** Mean Spearman *ρ* = **0.9992** across both BRCA and UCEC (`TP53–PLK1` Top-5% retention in BRCA = **97.0%**).
- **Pan-Cancer Consensus Novel Pairs (5/5 cohorts):** Led by `SFN–PLK1` (mean `0.746`), `SFN–CHEK1` (`0.745`), `SFN–WEE1` (`0.743`), `SFN–KIF11` (`0.740`), `CDK1–PLK1` (`0.730`), and `TOP2A–WEE1` (`0.721`).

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
