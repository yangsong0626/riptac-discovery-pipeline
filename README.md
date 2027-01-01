# Quantitative Multi-Omics Discovery Pipeline for RIPTAC Target–Effector Pairs

End-to-end Google Colab pipeline and manuscript for systematic **Regulated Induced Proximity Targeting Chimera (RIPTAC)** target–effector (`TP–EP`) pairing, screened across **five CPTAC cancer cohorts** (**BRCA**, **UCEC**, **CCRCC**, **PDAC**, and **LUAD**).

> ### ⚠️ Status: V4 validation claims are under correction
>
> A self-contained audit (`python3 audit/audit_claims.py`, standard library only,
> runs in CI) re-derived every headline validation number from the committed
> results. Three of them do not hold up:
>
> 1. **The "AUROC 0.899–1.000 vs. curated negative controls" figure is an
>    artifact.** Negatives were defined as `TP in secreted-set OR G_loc == 0`,
>    and the score is `G_loc × …`, so >98% of negatives were *pairs the model's
>    own gate had already zeroed*. The audit reproduces all five published
>    values to within **0.0008** using a formula that reads no data at all.
>    The clause is fixed in `scripts/run_p2_upgrades.py`; **do not cite the old
>    number.**
> 2. **PDAC and LUAD AUROCs rest on a single positive pair** (`TP53–PLK1`),
>    where AUROC is algebraically `1 − rank percentile`. The manuscript
>    discloses this (§4.2); earlier versions of this README did not.
> 3. **One pair carries the benchmark.** `TP53–PLK1` ranks in the top ~1%;
>    `AR–p300`, `AR–CBP`, `AR–BRD4` and `ER–BRD4` land at the 11th–97th
>    percentile. `AR–BRD4` — the pair closest to published RIPTAC work — is a
>    miss.
>
> **The decisive control has now been run, and the model survives it.** V4
> contained no ablation of the degenerate model `score = G_loc` alone, even
> though that gate zeroes 49–53% of the pair universe.
> `audit/run_gate_only_control.py` re-derived all 15 published AUROCs from the
> raw data before reporting, then tested it: a bare compartment filter scores
> **0.573–0.799**, the full model beats it by **+0.163 to +0.209 in 5/5
> cohorts**. The headline result is **not** a compartment-filter artifact.
>
> **But the credit belongs elsewhere than the paper puts it.** The two
> multiplicative gates supply **85–92%** of the above-chance discrimination; the
> three weighted multi-omics terms supply **8–15%**. The workhorse is
> `G_stoich`, the absolute-abundance-ratio gate (**+0.135 to +0.177** over
> `G_loc` alone), while tumour specificity (`w = 0.40`), essentiality (`0.30`)
> and ligandability (`0.30`) together add **+0.025 to +0.053** — and near chance
> on their own in UCEC (0.493) and CCRCC (0.456). This strengthens the
> manuscript's "absolute stoichiometry is non-negotiable" finding and undercuts
> the framing of a weighted three-term multi-omics score. See
> [`audit/README.md`](audit/README.md).
>
> **Gate-definition robustness (175 variants/cohort) shows the nominations are
> not stable — and that AUROC cannot see it.** Sweeping `G_stoich`'s slope and
> midpoint moves AUROC by ≤ `0.020` and keeps Spearman ρ ≥ `0.984` while
> replacing up to **92% of the top-100 pairs**. Conversely, dropping the `0.6`
> cytosol→nucleus allowance halves BRCA AUROC (`0.744` → `0.547`) and changes
> **none** of the top 100. The cause is structural: all 100/100 top discovery
> pairs sit at `G_loc = 1.0`, while `AR–BRD4` and `AR–CBP` ride the `0.6`
> bridge — **the benchmark and the discovery output use disjoint branches of the
> same gate, so the benchmark cannot validate the nominations.**
>
> Discovery output (the `NNMT`/`SFN`/`CBFB` nominations) is therefore a
> **hypothesis list conditioned on one gate parameterization**, not a validated
> ranking: nothing in the benchmark tests a *novel* pair, and in UCEC over half
> the gate variants drop most of the published top 15 out of the top 0.1%.
>
> The Markdown manuscripts, `latex/main.tex` and the Overleaf zip carry these
> corrections. **The PDFs do not** — see
> [`submission/STALE_ARTIFACTS.md`](submission/STALE_ARTIFACTS.md).

## Repository Structure

```text
riptac-discovery-pipeline/
├── README.md
├── LICENSE
├── RIPTAC_Manuscript.md                          # Complete V4 English manuscript (Figures 1–6, Tables 1–10, & 19 verified refs)
├── RIPTAC_Manuscript_ZH.md                       # Complete V4 Chinese manuscript (中文版全文，图表与数据完全一致)
├── notebooks/
│   └── RIPTAC_Discovery_Pipeline_Fixed.ipynb     # Bug-free, fully automated Colab notebook (5 CPTAC cohorts + Figures 2 & 3)
├── requirements.txt                              # Pinned package versions for the V4 results
├── audit/
│   ├── audit_claims.py                           # Stdlib-only re-derivation of every headline claim (runs in CI)
│   ├── run_gate_only_control.py                  # Degenerate gate-only control; reproduces all 15 published AUROCs first
│   ├── run_gate_perturbation.py                  # 175 gate variants/cohort: compartment rules, G_stoich k/θ, annotation source
│   └── README.md                                 # What the audit found and which numbers are withdrawn
├── scripts/
│   ├── run_p2_upgrades.py                        # P2 unbiased Pharos (1.47M pairs), neg controls, permutation null & PDB/OT
│   └── run_p3_therapeutic_window.py              # P3 13-organ DLT audit, 51-tissue RNA, Douglass (2013) model & Clean-Window RRA
├── figures/
│   ├── Figure1_RIPTAC_Pipeline.{png,pdf}
│   ├── Figure2_RIPTAC_Validation_BRCA.{png,pdf}
│   ├── Figure2_RIPTAC_Validation_UCEC.{png,pdf}
│   ├── Figure3_RIPTAC_PanCancer_Discovery.{png,pdf}
│   ├── Figure4_RIPTAC_P1_Upgrades.{png,pdf}
│   ├── Figure5_RIPTAC_P2_Unbiased_PRAD_Struct.{png,pdf}
│   └── Figure6_RIPTAC_P3_Therapeutic_Window.{png,pdf}
├── submission/
│   ├── STALE_ARTIFACTS.md                        # Which submission files carry V4 text and still need rebuilding
│   ├── RIPTAC_LaTeX_Overleaf_Submission.zip      # Ready-to-upload Overleaf package (main.tex + references.bib + cover_letter.tex + 7 vector PDFs)
│   ├── latex/                                    # Unpacked pure-ASCII LaTeX source & BibTeX (19 verified refs)
│   ├── pdf/
│   │   ├── RIPTAC_Manuscript_V4.pdf              # Publication-grade English PDF manuscript (7 embedded figs + Tables 1–10)
│   │   └── RIPTAC_Manuscript_V4_ZH.pdf           # Publication-grade Chinese PDF manuscript (中文版 18 页高清排版)
│   └── word/
│       ├── RIPTAC_Manuscript_V5.docx             # Current (V5 corrections); regenerated from Markdown, unstyled
│       ├── RIPTAC_Manuscript_V5_ZH.docx          # Current Chinese version
│       ├── RIPTAC_Manuscript_V4.docx             # Styled but STALE — carries the withdrawn claim
│       └── Cover_Letter.docx                     # Editable Word cover letter template
└── results/
    ├── Top100_RIPTAC_{BRCA,UCEC,CCRCC,PDAC,LUAD}.csv
    ├── PanCancer_Consensus_Top15.csv
    ├── riptac_results_summary.json
    ├── P1_*.csv / riptac_p1_summary.json
    ├── P2_Unbiased_RRA_SafeTP_Top15.csv
    ├── P2_structural_readiness.csv
    ├── riptac_p2_summary.json
    ├── P3_DLT13_toxicity_audit.csv
    ├── P3_therapeutic_window_model.csv
    ├── P3_CleanWindow_RRA_Top15.csv
    ├── riptac_p3_summary.json
    ├── P2_gate_only_control.json                 # Gate-only / gates-only / no-gates controls (V5)
    ├── P2_gate_perturbation.json                 # Gate-definition robustness summary (V5)
    └── P2_gate_perturbation_grid.csv             # Full 875-row perturbation grid (V5)
```

![Pan-Cancer Benchmark & Discovery](figures/Figure3_RIPTAC_PanCancer_Discovery.png)

## Key Results Summary (V4 — Includes P1, P2 Unbiased Screen & P3 Therapeutic Window)

- **V1/P1 Targeted Benchmark (556/696 ChEMBL targets, 25,893 pairs):** PaxDb absolute stoichiometry outperformed CPTAC relative TMT ratios in **5/5 cohorts** (ΔAUROC **+0.024 to +0.268**); adding **`Safe-TP (1 − S_ess(TP))`** achieved **`BH-FDR < 0.05` in 5/5 cohorts** (`Hybrid + Safe-TP` AUROC: BRCA `0.929`, UCEC `0.903`, CCRCC `0.909`, PDAC `0.973`, LUAD `0.977`).
- **P2 Unbiased Proteome-Wide Discovery (2,691 Pharos `Tclin`/`Tchem` targets, 1,470,630 pairs):** **5/5 cohorts** passed **1,000× empirical permutation testing (`p < 0.05`)** (`Safe-TP` AUROC: BRCA `0.744`, *p*=0.027; UCEC `0.751`, *p*=0.048; CCRCC `0.879`, *p*=0.026; PDAC `0.993`, *p*=0.007; LUAD `0.999`, *p*=0.004) — but on only **`n_pos` = 5, 5, 4, 1, 1** hand-listed pairs, with `TP53–PLK1` supplying essentially all of the separation (see Status above). ~~0.899–1.000 vs. curated negative controls~~ **— withdrawn, artifact of the negative-set definition.**
- **Top Unbiased Safe-TP RRA Pairs (5/5 CPTAC):** Uncovered **`NNMT`** (**`NNMT–KIF11`**, mean rank **0.012%**; **`NNMT–POLD1`**, 0.025%; **`NNMT–AURKA`**, 0.030%; **`NNMT–CDK9`**, 0.041%) alongside **`SFN`** (**`SFN–PLK1`**, 0.034%; **`SFN–CHEK1`**, 0.035%; **`SFN–WEE1`**, 0.038%; **`SFN–KIF11`**, 0.042%) and **`CASP3–KIF11`** (0.036%).
- **Stage-2 Structural Readiness:** **18/18** audited benchmark and top consensus proteins have **experimental ligand-bound PDB co-crystal structures** (`BRD4`: 611/645; `SFN`: 561/575; `ER`: 496/500; `AURKA`: 199/202; `CHEK1`: 168/168; `NNMT`: 29/33) — this half is informative. The companion "18/18 have AlphaFold DB models" is **not**: AlphaFold DB covers the entire reviewed human proteome, so any set of 18 human proteins scores 18/18 by construction.

- **P3 Quantitative Therapeutic Window & 13-Organ DLT Audit:** Integrated **51-tissue GTEx/HPA consensus RNA-seq** + **13 DLT organs** (exposing `S100A9` `30,401 nTPM` bone marrow, `SFN` `2,405 nTPM` esophagus / High IHC skin, `NNMT` `297 nTPM` liver) and solved the exact **Douglass et al. (2013) *JACS* three-body equilibrium model** (TI = `162×` ideal vs. `16.2×` unoptimized `Kd 1×/α=1`, `14.4×` `NNMT`-like, `4.3×` `SFN`-like). Re-ranking under **`DLT-13 IHC ≤ Low` + RNA safety** elevated **`PGR–CDC7`/`PGR–PLK4`** in BRCA/UCEC and nominated **`CBFB–WEE1`** (`0.011%`, `dlt13_max = 0.0`, max RNA `14.2 nTPM`), **`CBFB–PLK1`**, and **`CBFB–CHEK1`**.

![P3 Therapeutic Window, 13-Organ DLT Audit & Clean-Window Discovery](figures/Figure6_RIPTAC_P3_Therapeutic_Window.png)

![P2 Unbiased Proteome-Wide Discovery, Permutation Significance & Structural Readiness](figures/Figure5_RIPTAC_P2_Unbiased_PRAD_Struct.png)

## Reproducing the validation audit (no setup, no data download)

```bash
python3 audit/audit_claims.py
```

Standard library only — it re-derives each headline number from the committed
files in `results/` and exits non-zero if a re-derivation disagrees. It runs in
CI on every push. See [`audit/README.md`](audit/README.md) for what it found.

The degenerate gate-only control needs the raw inputs and is run separately:

```bash
RIPTAC_WORK_DIR=/path/to/RIPTAC_Data python3 audit/run_gate_only_control.py
```

It re-derives all 15 published `base`/`safe`/`hybrid_safe` AUROCs before
emitting any control, and refuses to report if they disagree. The gate-definition
robustness sweep runs the same way:

```bash
RIPTAC_WORK_DIR=/path/to/RIPTAC_Data python3 audit/run_gate_perturbation.py
```

## Quick Start (Google Colab)

1. Open [`notebooks/RIPTAC_Discovery_Pipeline_Fixed.ipynb`](notebooks/RIPTAC_Discovery_Pipeline_Fixed.ipynb) in Google Colab.
2. Click **Runtime → Run all** (no manual DepMap uploads required — all datasets download automatically and cache to `/MyDrive/RIPTAC_Data/`).
3. Outputs (CSVs, JSON summary, and 300 DPI PNG / vector PDF figures) are saved to `/MyDrive/RIPTAC_Data/`.

### Running the P2/P3 scripts outside Colab

```bash
pip install -r requirements.txt
RIPTAC_WORK_DIR=/path/to/RIPTAC_Data python3 scripts/run_p2_upgrades.py
```

`RIPTAC_WORK_DIR` defaults to the Colab Drive path. The scripts expect the
cached intermediates the notebook produces (`uniprot_human_reviewed.tsv.gz`,
`paxdb_uniprot_ppm.csv`, `depmap_5cohorts.csv`, `cptac_*_harmonized.csv`,
`chembl_pchembl_cache.csv`, HPA TSVs); these are gitignored because of their
size, so a cold run must execute the notebook first.

**Known reproducibility gaps:** raw database snapshots are not version-pinned
(HPA v24+, PaxDb 5.0, DepMap 22Q2 and ChEMBL are fetched live, so re-running
later may not reproduce the committed numbers), and the ChEMBL cache is an
opaque input to the committed results.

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
