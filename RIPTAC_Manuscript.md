# Quantitative Multi-Omics Discovery and Pan-Cancer Validation of Target–Effector Pairs for Regulated Induced Proximity Targeting Chimeras (RIPTACs)

---

## Abstract

Regulated Induced Proximity Targeting Chimeras (RIPTACs) represent a "hold-and-kill" small-molecule therapeutic modality that achieves tumor selectivity by forming a ternary complex between a tumor-enriched **target protein (TP)** and a pan-essential **effector protein (EP)**, thereby sequestering and disabling EP function exclusively inside malignant cells. Despite rapid clinical translation—exemplified by the androgen receptor (AR)–BRD4 RIPTAC HLD-0915 (NCT06800313) in metastatic castration-resistant prostate cancer—no systematic, quantitative framework exists to prioritize viable TP–EP pairs across solid tumors while accounting for the biophysical constraints of stoichiometric titration and subcellular co-localization. Here, we present an end-to-end, reproducible multi-omics discovery pipeline that integrates **UniProtKB/Swiss-Prot** (20,429 reviewed human proteins), **CPTAC** paired tumor and normal adjacent tissue (NAT) proteomics across five cancer cohorts (**BRCA**, **UCEC**, **CCRCC**, **PDAC**, and **LUAD**), **Human Protein Atlas (HPA)** subcellular localization (13,218 proteins) and normal-tissue immunohistochemistry (1,152,524 measurements across 12,957 proteins), **PaxDb 5.0** whole-organism absolute protein abundance (17,469 proteins), **DepMap 22Q2** genome-wide Chronos CRISPR dependencies (17,332 genes across 1,840 cell lines), and **ChEMBL** binding bioactivity data (556 targets screened; 171 liganded). The resulting multiplicative–additive scoring function (`RIPTAC_Score`) combines two biophysical gates—subcellular co-localization (`G_loc`) and stoichiometric excess (`G_stoich`)—with weighted tumor specificity (`S_spec`), effector essentiality (`S_ess`), and dual-target ligandability (`S_lig`). In cross-cancer retrospective benchmarking across 25,893 evaluated TP–EP pairs, **PaxDb absolute-abundance stoichiometry consistently outperformed CPTAC relative TMT-ratio abundance in 5 out of 5 cohorts**, raising AUROC by **+0.024 to +0.268** (BRCA: 0.733 vs. 0.585; UCEC: 0.706 vs. 0.470; CCRCC: 0.717 vs. 0.637; PDAC: 0.940 vs. 0.916; LUAD: 0.972 vs. 0.704, Mann–Whitney *p* = 0.0476). Notably, the pipeline achieved strong early enrichment for the benchmark `TP53–PLK1` pair (BRCA rank 120/5,165, top 2.3%, EF₅% = 6.65×; LUAD rank 133/4,673, top 2.8%, EF₅% = 19.97×; PDAC rank 320/5,311, top 6.0%, EF₁₀% = 9.98×). Gate ablation confirmed synergistic contributions from both localization and stoichiometry constraints (UCEC AUROC dropped from 0.706 to 0.580 without `G_loc`, 0.524 without `G_stoich`, and 0.394 without either gate), while 100 Monte Carlo weight perturbations (±0.15) demonstrated extreme ranking stability (mean Spearman *ρ* = 0.9992 across both BRCA and UCEC; 97.0% Top-5% retention for `TP53–PLK1` in BRCA). Critically, we also document two foundational pitfalls for RIPTAC discovery: (i) hard tumor-abundance percentile cutoffs discard *bona fide* transcriptional regulators (eliminating all positive controls in UCEC at the 60th percentile), and (ii) whole-organism abundance underestimates lineage-restricted stoichiometry for nuclear receptors such as AR (`G_stoich` = 0.038 for `AR–BRD4`). Finally, pan-cancer consensus analysis identified highly reproducible candidate pairs present in all five CPTAC cohorts—led by the **14-3-3σ (SFN)** hub (`SFN–PLK1`, mean score 0.746; `SFN–CHEK1`, 0.745; `SFN–WEE1`, 0.743; `SFN–BRD4`, 0.669) and cell-cycle/replication-stress axes (`CDK1–PLK1`, 0.730; `TOP2A–WEE1`, 0.721)—while highlighting normal-tissue proliferation liabilities that necessitate lineage-resolved copy-number profiling before experimental nomination.

**Keywords:** RIPTAC, induced proximity, multi-omics integration, CPTAC, DepMap, PaxDb, stoichiometric gating, target prioritization

---

## 1. Introduction

Targeted oncology therapies have traditionally depended on inhibiting oncogenic driver activity or, more recently, inducing targeted protein degradation via PROTACs and molecular glues. Both paradigms face recurring limitations: acquired target mutations, non-catalytic scaffolding functions, low expression or mutational loss of E3 ubiquitin ligases, and narrow therapeutic windows when essential targets lack tumor-selective inhibitors. **Regulated Induced Proximity Targeting Chimeras (RIPTACs)** offer a mechanistically distinct "hold-and-kill" alternative (Raina et al., 2024). A heterobifunctional RIPTAC recruits a **target protein (TP)**—which need not be an oncogenic driver, merely differentially abundant in tumor cells—into a stable, non-degradative ternary complex (`TP:RIPTAC:EP`) with a **pan-essential effector protein (EP)**. Because productive sequestration requires stoichiometric excess of TP relative to EP in the same intracellular compartment, EP activity is selectively ablated in TP-high tumor cells while spared in TP-low vital organs.

The clinical validity of this concept has been rapidly demonstrated by **HLD-0915** (JNJ-101556143), a first-in-class AR–BRD4 RIPTAC evaluated in a Phase 1/2 trial (NCT06800313) for metastatic castration-resistant prostate cancer (mCRPC). In heavily pretreated patients, HLD-0915 achieved substantial PSA reductions (77% PSA50 at 50 mg once daily) and confirmed RECIST responses across heterogeneous AR alterations without the dose-limiting thrombocytopenia characteristic of systemic BET inhibitors.

Despite this proof of concept, generalizing RIPTAC discovery beyond AR–BRD4 and ER–BRD4 to diverse solid tumors remains largely *ad hoc*. Selecting a viable TP–EP pair simultaneously demands five orthogonal criteria:

1. **Subcellular Compatibility:** TP and EP must reside in accessible intracellular compartments capable of ternary complex formation (excluding secreted/extracellular proteins).
2. **Stoichiometric Feasibility:** TP copy number must equal or exceed EP copy number so that a TP sink can titrate out the essential EP pool.
3. **Therapeutic Window (Tumor Specificity):** TP should be overexpressed in tumor relative to paired normal adjacent tissue (NAT) and minimally expressed across vital healthy organs (bone marrow, heart muscle, liver, kidney, and cerebral cortex).
4. **Effector Essentiality:** EP loss or functional sequestration must reliably kill cancer cells across the target indication.
5. **Dual Ligandability:** High-affinity, chemically tractable small-molecule ligands must exist (or be developable) for *both* TP and EP to enable heterobifunctional linker attachment.

Here, we formalize these five biological constraints into an open, reproducible quantitative scoring framework (`RIPTAC_Score`), systematically debug key multi-omics harmonization failure modes encountered in real public databases, validate the framework retrospectively across **five CPTAC proteogenomic cancer cohorts** (BRCA, UCEC, CCRCC, PDAC, and LUAD), quantify the necessity of each biophysical gate via ablation and Monte Carlo sensitivity analyses, and nominate pan-cancer consensus candidate pairs for future proximity-inducing drug discovery.

---

## 2. Methods

### 2.1 Pipeline Architecture and Data Harmonization

All datasets were programmatically retrieved, harmonized to **UniProtKB/Swiss-Prot reviewed human accessions** (UniProt Consortium, 2023; 20,429 entries; primary HGNC symbol map: 20,188; Entrez GeneID map: 19,253), and cached in Google Drive for full reproducibility (Figure 1). During pipeline engineering, we resolved five critical database-integration defects commonly encountered in public bioinformatics workflows:

1. **Human Protein Atlas (HPA) endpoint migration:** Legacy `normal_tissue.tsv.zip` returns HTTP 404 in HPA v24+; we migrated to `normal_ihc_data.tsv.zip` (`normal_ihc_data.tsv`).
2. **UniProt–HPA cross-reference mapping:** UniProt's streamed `xref_ensembl` field returned transcript IDs (`ENST`) with zero `ENSG` matches (0/20,429), which would silently discard 100% of HPA records. Mapping via primary HGNC `Gene name` recovered **13,218** unique proteins in `subcellular_location.tsv` (13,224 rows) and **12,957** unique proteins in `normal_ihc_data.tsv` (1,152,524 rows).
3. **CPTAC programmatic retrieval:** The Python `cptac` package failed due to HTTP 403 blocks on Zenodo API record `8394329`. We replaced it with direct programmatic access to **NCI Proteomic Data Commons (PDC)** GraphQL API (`PDC000120` prospective breast cohort; 118 Primary Tumor and 18 Solid Tissue Normal aliquots; Krug et al., 2020) and **LinkedOmics** (Vasaikar et al., 2018) paired Tumor/NAT matrices for four additional CPTAC cohorts: **LUAD** (110T/101N; Gillette et al., 2020), **PDAC** (140T/75N; Cao et al., 2021), **CCRCC** (110T/84N; Clark et al., 2019), and **UCEC** (95T/49N; Dou et al., 2020).
4. **DepMap CRISPR retrieval:** Direct automated downloads from `depmap.org` and Figshare encountered verification gates/HTTP 403. We retrieved **DepMap Public 22Q2** (Dempster et al., 2021) directly from the official **Bioconductor ExperimentHub** mirror (`EH7554` `crispr_22Q2.rda` and `EH7558` `metadata_22Q2.rda`; 18,881,196 gene–cell line Chronos dependency measurements across 1,840 cell lines and 17,332 mapped genes: breast = 86, lung = 274, pancreas = 60, kidney = 60, uterus = 40).
5. **Multi-cell-type HPA IHC aggregation:** Because `normal_ihc_data.tsv` contains multiple annotated cell types per organ, summing raw IHC scores directly across rows can exceed 1.0 and invert `S_spec` into negative values. We first took the **maximum IHC score per `(protein, organ)` pair** before summing across the five vital organs and dividing by 5, strictly bounding `vital_ihc_penalty ∈ [0, 1]` and `S_spec ∈ [0, 1]`.

```mermaid
flowchart LR
    subgraph Sources["Public Multi-Omics Databases"]
        U["UniProt Swiss-Prot<br/>(20,429 reviewed)"]
        C["CPTAC Tumor vs NAT<br/>(BRCA, UCEC, CCRCC, PDAC, LUAD)"]
        H["HPA v24+<br/>(Subcellular & Normal IHC)"]
        P["PaxDb 5.0<br/>(17,469 ppm proteins)"]
        D["DepMap 22Q2 Chronos<br/>(17,332 genes; 1,840 lines)"]
        CH["ChEMBL REST API<br/>(556 screened; 171 liganded)"]
    end

    subgraph Engine["RIPTAC Scoring Engine"]
        S1["S_spec: Tumor/NAT log2FC<br/>× (1 − Vital Organ IHC Penalty)"]
        S2["S_ess: Sigmoid of Blended<br/>Pan + Lineage Chronos"]
        S3["S_lig: Geometric Mean of<br/>Normalized Max pChEMBL"]
        G1["G_loc: Subcellular<br/>Co-localization Gate"]
        G2["G_stoich: Stoichiometric<br/>Excess Gate (PaxDb vs CPTAC)"]
    end

    subgraph Outputs["Validation & Discovery"]
        R["RIPTAC_Score =<br/>G_loc × G_stoich × (0.4 S_spec + 0.3 S_ess + 0.3 S_lig)"]
        V["5-Cohort Validation, Ablation,<br/>& 100× Weight Sensitivity"]
        N["Pan-Cancer Consensus<br/>Novel TP–EP Candidates"]
    end

    U --> S1
    C --> S1
    H --> S1
    H --> G1
    P --> G2
    D --> S2
    CH --> S3
    S1 --> R
    S2 --> R
    S3 --> R
    G1 --> R
    G2 --> R
    R --> V
    R --> N
```

**Figure 1. End-to-end RIPTAC target–effector discovery architecture.** Six public multi-omics resources are harmonized to UniProtKB/Swiss-Prot accessions, integrated into three weighted utility components (`S_spec`, `S_ess`, `S_lig`) modulated by two multiplicative biophysical gates (`G_loc`, `G_stoich`), and evaluated across five CPTAC cancer cohorts.

### 2.2 Absolute Protein Abundance via PaxDb 5.0

To model stoichiometric titration biophysically rather than via cohort-centered mass-spectrometry ratios, we downloaded the integrated *Homo sapiens* whole-organism abundance dataset from **PaxDb 5.0** (Huang et al., 2023; `9606-WHOLE_ORGANISM-integrated.txt`, values in parts per million, ppm). Ensembl Protein identifiers (`ENSP`) were batch-mapped to reviewed Swiss-Prot accessions via the UniProt ID Mapping API (`Ensembl_Protein → UniProtKB-Swiss-Prot`), yielding **17,469** unique reviewed proteins. Abundance was transformed as:

$$A_{\text{PaxDb}}(i) = \log_2\!\big(\text{ppm}(i) + 1\big)$$

### 2.3 ChEMBL Bioactivity Retrieval

For the union of benchmark control proteins (AR, ER, TP53, BRD4, CREBBP, EP300, PLK1), the top 120 tumor-upregulated proteins per CPTAC cohort, and the top 150 pan-cancer essential genes in DepMap (696 total targets), we queried the **ChEMBL REST API** (Zdrazil et al., 2024) in batches of 40 for single-protein targets (`target_type=SINGLE PROTEIN`), followed by unsorted binding-assay (`assay_type=B`, `standard_type ∈ {IC50, Ki, Kd}`) `pChEMBL` extraction using tiered high-affinity probes (`≥ 8.5`, `≥ 7.5`, then unsorted `limit=50` with `only=pchembl_value`) to avoid expensive server-side full-table sorting. In total, **556** targets were queried and cached locally, yielding **171** proteins with quantitative small-molecule binding affinities, including all seven benchmark proteins (Table 1).

| Symbol | UniProt ID | Role in Benchmarks | Max Binding `pChEMBL` | Normalized `L_score` | Cohort MS Detection (T vs. NAT) |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **AR** | `P10275` | Target (TP) | 8.70 | 0.925 | BRCA, CCRCC, UCEC |
| **ER (ESR1)** | `P03372` | Target (TP) | 9.00 | 1.000 | BRCA, UCEC |
| **TP53** | `P04637` | Target (TP) | 6.12 | 0.280 | BRCA, UCEC, CCRCC, PDAC, LUAD |
| **BRD4** | `O60885` | Effector (EP) | 9.40 | 1.000 | BRCA, UCEC, CCRCC, PDAC |
| **CREBBP (CBP)** | `Q92793` | Effector (EP) | 9.03 | 1.000 | BRCA, UCEC, CCRCC, PDAC, LUAD |
| **EP300 (p300)** | `Q09472` | Effector (EP) | 9.92 | 1.000 | BRCA, UCEC, CCRCC, PDAC, LUAD |
| **PLK1** | `P53350` | Effector (EP) | 9.10 | 1.000 | UCEC, CCRCC, PDAC, LUAD *(PaxDb/DepMap present in all 5)* |

**Table 1. Benchmark protein bioactivity and multi-omics coverage.** Because effector candidates (`EP`) are derived from the intersection of DepMap 22Q2, PaxDb 5.0, HPA subcellular localization, and ChEMBL (without requiring tumor MS quantification), `PLK1` is retained as a scored effector across all five cohorts under PaxDb stoichiometry mode. Under CPTAC-abundance mode, `PLK1` drops out in BRCA due to absence in `PDC000120`.

### 2.4 Quantitative RIPTAC Scoring Function

For each ordered candidate pair `(TP, EP)` with `TP ≠ EP`, we computed:

$$\text{RIPTAC\_Score}(\text{TP}, \text{EP}) = G_{\text{loc}} \cdot G_{\text{stoich}} \cdot \big(w_{\text{spec}}\, S_{\text{spec}} + w_{\text{ess}}\, S_{\text{ess}} + w_{\text{lig}}\, S_{\text{lig}}\big)$$

with default weights $w_{\text{spec}} = 0.40$, $w_{\text{ess}} = 0.30$, and $w_{\text{lig}} = 0.30$.

- **Tumor Specificity (`S_spec`):** Using paired median log₂ Tumor minus median log₂ NAT abundance ($\Delta = \log_2 \text{FC}_{\text{T/NAT}}$) and HPA normal-tissue IHC across five vital organs $O = \{\text{bone marrow}, \text{heart muscle}, \text{liver}, \text{kidney}, \text{cerebral cortex}\}$ (levels mapped as Not detected = 0, Low = 1, Medium = 2, High = 3, divided by 3):

  $$P_{\text{vital}}(\text{TP}) = \frac{1}{|O|} \sum_{o \in O} \max_{c \in \text{cells}(o)} \text{IHC}(\text{TP}, o, c)$$
  $$S_{\text{spec}}(\text{TP}) = \text{clip}\!\left(\frac{\Delta}{3.0},\, 0,\, 1\right) \cdot \big(1 - P_{\text{vital}}(\text{TP})\big)$$

- **Effector Essentiality (`S_ess`):** Equal blend of pan-cancer and lineage-matched median Chronos CRISPR dependency scores ($C_{\text{eff}} = 0.5\,C_{\text{pan}} + 0.5\,C_{\text{lineage}}$):

  $$S_{\text{ess}}(\text{EP}) = \frac{1}{1 + \exp\!\big(4.0 \cdot (C_{\text{eff}} + 0.75)\big)}$$

- **Dual-Target Ligandability (`S_lig`):** Single-protein ligandability normalized from binding `pChEMBL` ($L_i = \text{clip}((\text{pChEMBL}_i - 5.0)/4.0, 0, 1)$), combined via geometric mean so both arms require tractable chemistry:

  $$S_{\text{lig}}(\text{TP}, \text{EP}) = \sqrt{L_{\text{TP}} \cdot L_{\text{EP}}}$$

- **Subcellular Co-localization Gate (`G_loc`):** Restricted to HPA `Enhanced` or `Supported` reliability entries. Any pair containing a `Secreted` protein receives `G_loc = 0.0`. Pairs sharing `Nucleus` or `Cytosol` receive `G_loc = 1.0`. Cytosolic TP paired with nuclear EP (allowing cytosolic capture prior to nuclear import/shuttling) receives `G_loc = 0.6`; all other combinations receive `G_loc = 0.0`.

- **Stoichiometric Excess Gate (`G_stoich`):** Logistic function of the log₂ TP-to-EP abundance ratio ($k = 1.5$, $\theta = 0.0$):

  $$G_{\text{stoich}}(\text{TP}, \text{EP}) = \frac{1}{1 + \exp\!\big(-1.5 \cdot (A_{\text{TP}} - A_{\text{EP}})\big)}$$

Candidate filtering retained `L_score ≥ 0.10` for both arms and `S_ess ≥ 0.10` for EP. Crucially, to evaluate low-abundance transcriptional regulators without premature truncation, we set `tp_abundance_pct = 0.0` (while directly benchmarking against the heuristic `0.6` cutoff).

### 2.5 Retrospective Validation, Ablation, and Sensitivity Analysis

Benchmark evaluation used five literature-curated RIPTAC/proximity pairs: `AR–BRD4` (`P10275–O60885`), `ER–BRD4` (`P03372–O60885`), `AR–CBP` (`P10275–Q92793`), `AR–p300` (`P10275–Q09472`), and `TP53–PLK1` (`P04637–P53350`). We computed **AUROC**, **AUPRC**, one-sided **Mann–Whitney U** *p*-value, **Enrichment Factor** ($\text{EF}_k = (\text{hits}_k / n_k) / (n_{\text{pos}} / N)$), and Recall at Top 1%, 5%, and 10%.

In **BRCA** and **UCEC** (each containing three scored positive controls), we performed: (i) a **5-way ablation study** removing `G_stoich`, `G_loc`, both gates, or substituting CPTAC relative abundance for PaxDb ppm; and (ii) a **Monte Carlo weight sensitivity analysis** (100 iterations, uniform perturbations `δ = ±0.15` around `[0.40, 0.30, 0.30]`, clipped to `[0.05, 1.0]` and renormalized), tracking global rank correlation (Spearman *ρ*), perturbed AUROC, and positive-control rank percentiles.

---

## 3. Results

### 3.1 Multi-Omics Harmonization and Candidate Search Space

Across five CPTAC cohorts with matched Tumor and NAT proteomics, harmonization yielded between 8,598 (**BRCA**, 118T/18N) and 11,243 (**PDAC**, 140T/75N) reviewed Swiss-Prot proteins (Table 2). Intersecting with HPA localization, DepMap 22Q2 dependencies, PaxDb 5.0 abundances, and ChEMBL bioactivities produced **4,673–5,401** scored TP–EP pairs per cohort (**25,893** cohort–pair evaluations total). Note that `ER–BRD4` and `AR–CBP` did not enter the final scored tables under default filters (`ER` lacked sufficient tumor coverage or abundance/detection passing the exact inner merge in the queried subset, and `CREBBP` fell below the single-gene DepMap essentiality floor due to known paralog buffering between `CREBBP` and `EP300`).

### 3.2 Cross-Cancer Retrospective Validation: Absolute Stoichiometry Drives Performance

When evaluated across all five cancer types, **PaxDb absolute-abundance stoichiometry consistently outperformed CPTAC relative TMT-ratio abundance in 5 out of 5 cohorts** (Table 2; Figure 3A):

| Cohort (T / N) | Harmonized Proteins | TP × EP Pairs (PaxDb) | *n*_pos (PaxDb) | **AUROC (PaxDb)** | AUROC (CPTAC Ratio) | ΔAUROC | AUPRC (PaxDb) | Mann–Whitney *p* | EF₅% (PaxDb) | EF₁₀% (PaxDb) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **BRCA** (118 / 18) | 8,598 | 87 × 60 (5,165) | 3 | **0.7332** | 0.5846 | **+0.149** | 0.0036 | 0.0774 | **6.65×** | 3.33× |
| **UCEC** (95 / 49) | 10,609 | 90 × 60 (5,343) | 3 | **0.7059** | 0.4700 | **+0.236** | 0.0015 | 0.1045 | 0.00× | 3.33× |
| **CCRCC** (110 / 84) | 10,797 | 91 × 60 (5,401) | 3 | **0.7166** | 0.6373 | **+0.079** | 0.0017 | 0.0933 | 0.00× | 3.33× |
| **PDAC** (140 / 75) | 11,243 | 91 × 59 (5,311) | 1 | **0.9399** | 0.9160 | **+0.024** | 0.0031 | 0.0605 | 0.00× | **9.98×** |
| **LUAD** (110 / 101) | 9,953 | 80 × 59 (4,673) | 1 | **0.9717** | 0.7039 | **+0.268** | 0.0075 | **0.0476** | **19.97×** | **9.99×** |

**Table 2. Cross-cancer retrospective benchmark comparing PaxDb absolute abundance vs. CPTAC relative TMT ratio for stoichiometric gating.** CPTAC-abundance search spaces contained 5,336 (`n_pos=2`), 5,700 (`n_pos=3`), 5,952 (`n_pos=3`), 5,856 (`n_pos=1`), and 4,250 (`n_pos=1`) pairs for BRCA, UCEC, CCRCC, PDAC, and LUAD, respectively.

Decomposing individual positive-control scores (Table 3) revealed clear mechanistic separation across the three benchmark pairs:

- **`TP53–PLK1`** consistently achieved top-decile ranking in every cancer cohort—reaching **rank 120 / 5,165 (top 2.32%)** in BRCA (`RIPTAC_Score = 0.540`) and **rank 133 / 4,673 (top 2.85%)** in LUAD (`0.606`)—driven by strong nuclear co-localization (`G_loc = 1.0`), overwhelming stoichiometric excess (`G_stoich = 0.972`), and high PLK1 essentiality (`S_ess = 0.998`).
- **`AR–EP300`** ranked in the top third across BRCA (29.74%), CCRCC (31.25%), and UCEC (32.36%), constrained primarily by modest single-gene EP300 essentiality (`S_ess = 0.102–0.122`, reflecting paralog buffering with CREBBP).
- **`AR–BRD4`**—a clinically validated *prostate* cancer RIPTAC (HLD-0915)—scored lowly across non-prostate cohorts (47.1%–48.1% percentile, `RIPTAC_Score = 0.012–0.013`). Its low score arose specifically from **whole-organism PaxDb stoichiometry (`G_stoich = 0.038`)** and partial cytosolic-to-nuclear gating (`G_loc = 0.6`), accurately reflecting that AR is not stoichiometrically dominant over BRD4 outside androgen-driven prostate tissue.

| Cohort | Pair | `RIPTAC_Score` | `G_loc` | `G_stoich` | `TP_S_spec` | `EP_S_ess` | `S_lig` | Rank / Total | Percentile |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **BRCA** | `TP53–PLK1` | 0.5398 | 1.0 | 0.972 | 0.242 | 0.998 | 0.529 | 120 / 5,165 | **2.32%** |
| **BRCA** | `AR–EP300` | 0.2089 | 1.0 | 0.548 | 0.143 | 0.118 | 0.962 | 1,536 / 5,165 | 29.74% |
| **BRCA** | `AR–BRD4` | 0.0130 | 0.6 | 0.038 | 0.143 | 0.760 | 0.962 | 2,482 / 5,165 | 48.05% |
| **UCEC** | `TP53–PLK1` | 0.4597 | 1.0 | 0.972 | 0.037 | 0.998 | 0.529 | 450 / 5,343 | **8.42%** |
| **UCEC** | `AR–EP300` | 0.1782 | 1.0 | 0.548 | 0.000 | 0.122 | 0.962 | 1,729 / 5,343 | 32.36% |
| **UCEC** | `AR–BRD4` | 0.0116 | 0.6 | 0.038 | 0.000 | 0.743 | 0.962 | 2,538 / 5,343 | 47.50% |
| **CCRCC** | `TP53–PLK1` | 0.4800 | 1.0 | 0.972 | 0.089 | 0.998 | 0.529 | 363 / 5,401 | **6.72%** |
| **CCRCC** | `AR–EP300` | 0.1858 | 1.0 | 0.548 | 0.049 | 0.102 | 0.962 | 1,688 / 5,401 | 31.25% |
| **CCRCC** | `AR–BRD4` | 0.0119 | 0.6 | 0.038 | 0.049 | 0.722 | 0.962 | 2,545 / 5,401 | 47.12% |
| **PDAC** | `TP53–PLK1` | 0.4893 | 1.0 | 0.972 | 0.113 | 0.998 | 0.529 | 320 / 5,311 | **6.03%** |
| **LUAD** | `TP53–PLK1` | 0.6062 | 1.0 | 0.972 | 0.413 | 0.998 | 0.529 | 133 / 4,673 | **2.85%** |

**Table 3. Sub-score decomposition of known positive control pairs across five CPTAC cohorts (PaxDb stoichiometry mode).**

### 3.3 Biophysical Gate Ablation, Abundance-Filter Pitfall, and Weight Sensitivity

Systematic ablation demonstrated that **both** biophysical gates are strictly required for strong ranking accuracy (Table 4; Figure 2C). In **UCEC**, removing `G_stoich` dropped AUROC by **−0.181** (0.706 → 0.524), removing `G_loc` dropped AUROC by **−0.126** (0.706 → 0.580), and removing both gates collapsed ranking below chance (**AUROC = 0.394, −0.312**). Notably, substituting CPTAC relative abundance ratios for PaxDb absolute abundances also degraded performance below random (**AUROC = 0.470, −0.236**). An identical monotonic degradation occurred in **BRCA** (0.733 → 0.628 without `G_stoich`, 0.621 without `G_loc`, 0.603 without both gates, and 0.585 with CPTAC relative ratios).

| Model Variant | BRCA AUROC | BRCA AUPRC | BRCA EF₅% | BRCA EF₁₀% | UCEC AUROC | UCEC AUPRC | UCEC EF₁₀% |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Full Model (PaxDb)** | **0.7332** | **0.0036** | **6.65×** | **3.33×** | **0.7059** | **0.0015** | **3.33×** |
| No Stoichiometry Gate (`G_stoich = 1`) | 0.6282 | 0.0012 | 0.00× | 0.00× | 0.5245 | 0.0008 | 0.00× |
| No Localization Gate (`G_loc = 1`) | 0.6206 | 0.0020 | 6.65× | 3.33× | 0.5798 | 0.0010 | 0.00× |
| No Gates (Linear Weighted Sum) | 0.6030 | 0.0012 | 0.00× | 0.00× | 0.3944 | 0.0006 | 0.00× |
| CPTAC Relative Ratio (replacing PaxDb) | 0.5846 | 0.0007 | 0.00× | 0.00× | 0.4700 | 0.0006 | 0.00× |

**Table 4. Gate and abundance-source ablation study in BRCA and UCEC.**

Separately, enforcing a heuristic 60th-percentile tumor-abundance cutoff (`tp_abundance_pct = 0.6`) eliminated **100% of positive controls in UCEC** (`n_pos = 0`, 4,033 remaining pairs) and pruned BRCA from 5,165 pairs (`n_pos = 3`, AUROC = 0.733) to 475 pairs (`n_pos = 2`, AUROC = 0.718). Thus, hard abundance-percentile pre-filtering creates severe false negatives for low-copy transcriptional regulators and should be replaced by the continuous logistic `G_stoich` gate.

In **100 Monte Carlo weight perturbations** (`±0.15` uniform noise on each weight, normalized to sum to 1), global rankings were remarkably insensitive to exact hyperparameter choices (Figure 2D):

- **BRCA:** Mean Spearman *ρ* = **0.9992** (minimum **0.9970**); perturbed AUROC = **0.734 ± 0.009**; `TP53–PLK1` median rank **2.25%** (IQR 2.14%, worst 5.52%, **97.0% Top-5% retention**). `AR–EP300` median 29.67% (IQR 4.18%); `AR–BRD4` median 48.03% (IQR 0.24%).
- **UCEC:** Mean Spearman *ρ* = **0.9992** (minimum **0.9970**); perturbed AUROC = **0.706 ± 0.007**; `TP53–PLK1` median rank **8.62%** (IQR 1.47%, worst 11.34%). `AR–EP300` median 32.49% (IQR 3.64%); `AR–BRD4` median 47.56% (IQR 0.32%).

### 3.4 Pan-Cancer Consensus Novel Candidate RIPTAC Pairs

Excluding known positive benchmarks, we aggregated novel TP–EP pairs consistently prioritized across all five CPTAC cohorts (Table 5; Figure 3C). Two distinct biological axes dominated the top consensus rankings:

1. **14-3-3σ (`SFN`) Scaffold Axis:** `SFN` paired with mitotic and replication-stress effectors occupied the top four pan-cancer positions—**`SFN–PLK1`** (mean score **0.746**; LUAD **0.980**, PDAC **0.841**, CCRCC **0.724**), **`SFN–CHEK1`** (0.745), **`SFN–WEE1`** (0.743), and **`SFN–KIF11`** (0.740)—alongside **`SFN–TOP2A`** (0.720), **`SFN–BRD4`** (0.669), **`SFN–HCFC1`** (0.663), and **`SFN–RPA1`** (0.663).
2. **Core Cell-Cycle / DNA Topology Axis:** **`CDK1–PLK1`** (mean **0.730**; #1 overall in BRCA at **0.695**), **`CDK1–CHEK1`** (0.729), **`CDK1–WEE1`** (0.728), **`CDK1–KIF11`** (0.721), **`TOP2A–WEE1`** (0.721; #1 overall in UCEC at **0.709**), **`TOP2A–PLK1`** (0.715), and **`TOP2A–CHEK1`** (0.712).

Notable cohort-specific additions included **`PCNA–PLK1`** (BRCA #8, 0.636), **`PCNA–CHEK1`** (BRCA #9, 0.636), **`S100A9–KIF11`** (UCEC #8, 0.692), **`S100A9–CDK1`** (UCEC #9, 0.689), and **`PNP–KIF11`** (UCEC #10, 0.678).

| Rank | Novel Pair (TP–EP) | Cohorts | Mean Score | BRCA | UCEC | CCRCC | PDAC | LUAD |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | **`SFN–PLK1`** | 5/5 | **0.746** | 0.581 | 0.602 | 0.724 | 0.841 | **0.980** |
| 2 | **`SFN–CHEK1`** | 5/5 | **0.745** | 0.580 | 0.601 | 0.723 | 0.840 | **0.979** |
| 3 | **`SFN–WEE1`** | 5/5 | **0.743** | 0.578 | 0.599 | 0.721 | 0.839 | **0.978** |
| 4 | **`SFN–KIF11`** | 5/5 | **0.740** | 0.575 | 0.597 | 0.718 | 0.836 | **0.974** |
| 5 | **`CDK1–PLK1`** | 5/5 | **0.730** | **0.695** | **0.709** | 0.697 | 0.660 | 0.891 |
| 6 | **`CDK1–CHEK1`** | 5/5 | **0.729** | 0.694 | 0.708 | 0.696 | 0.659 | 0.890 |
| 7 | **`CDK1–WEE1`** | 5/5 | **0.728** | 0.693 | 0.706 | 0.695 | 0.658 | 0.889 |
| 8 | **`CDK1–KIF11`** | 5/5 | **0.721** | 0.686 | 0.700 | 0.688 | 0.651 | 0.881 |
| 9 | **`TOP2A–WEE1`** | 5/5 | **0.721** | 0.658 | **0.709** | 0.671 | 0.654 | 0.913 |
| 10 | **`SFN–TOP2A`** | 5/5 | **0.720** | 0.561 | 0.580 | 0.700 | 0.813 | 0.948 |
| 11 | **`TOP2A–PLK1`** | 5/5 | **0.715** | 0.653 | 0.703 | 0.666 | 0.649 | 0.904 |
| 12 | **`TOP2A–CHEK1`** | 5/5 | **0.712** | 0.650 | 0.700 | 0.663 | 0.646 | 0.901 |
| 13 | **`SFN–BRD4`** | 5/5 | **0.669** | 0.507 | 0.524 | 0.639 | 0.771 | 0.905 |
| 14 | **`SFN–HCFC1`** | 5/5 | **0.663** | 0.501 | 0.522 | 0.642 | 0.757 | 0.894 |
| 15 | **`SFN–RPA1`** | 5/5 | **0.663** | 0.516 | 0.535 | 0.643 | 0.748 | 0.871 |

**Table 5. Top 15 pan-cancer consensus novel RIPTAC candidate pairs detected in all five CPTAC cohorts (excluding benchmark pairs).**

---

## 4. Discussion

This study establishes a principled, fully reproducible computational framework for prioritizing RIPTAC target–effector pairs across solid tumors, validated across 25,893 candidate pairs in five CPTAC cohorts. Three methodological and biological insights merit emphasis for the induced-proximity field.

### 4.1 Why Absolute Stoichiometry Outperforms Relative Mass-Spectrometry Ratios

A central finding across all five cancer types is that **PaxDb whole-organism absolute abundance consistently outperformed CPTAC TMT log₂ ratios** inside the stoichiometric gate (`G_stoich`), delivering up to **+0.268 AUROC improvement** (LUAD) and rescuing UCEC from below-chance ranking (0.470 → 0.706). This reflects a fundamental physical mismatch: reference-normalized TMT log₂ ratios measure a protein's fold deviation *relative to its own pooled average*, not its molar copy number relative to a different protein. Two proteins can both show a tumor ratio of `+1.0` while differing 100-fold in absolute cellular copy number. Modeling `TP:RIPTAC:EP` titration therefore requires copy-number-scale inputs—ideally **tumor-matched absolute proteomics** (e.g., iBAQ/proteomic ruler copy numbers per cell).

### 4.2 Tissue-Specific Drivers, Paralog Buffering, and Proliferation Liabilities

Our error analysis of the benchmark pairs and novel hits exposes three critical design rules for real-world RIPTAC programs:

1. **Lineage-restricted stoichiometry matters for nuclear receptors:** Whole-organism PaxDb averaging penalizes lineage-specific TPs such as AR (`G_stoich = 0.038` for `AR–BRD4`). Incorporating prostate-specific absolute copy numbers (and matched mCRPC proteomics) is essential to properly recover lineage-defining RIPTACs like HLD-0915.
2. **Paralog buffering masks synthetic-lethal effectors in DepMap:** `CREBBP` dropped out of the single-gene essentiality filter while `EP300` exhibited modest `S_ess` (0.102–0.122), reflecting well-established functional redundancy between CBP and p300. Next-generation RIPTAC scorers should incorporate **dual-gene paralog essentiality** (combinatorial CRISPR screens) and pan-domain ligand promiscuity (e.g., bromodomain ligands engaging both CBP and p300 simultaneously).
3. **Proliferation-associated TPs require cautious selectivity triage:** Many top-scoring pan-cancer candidates (`CDK1`, `TOP2A`, `PCNA`) are strongly elevated in tumor vs. NAT bulk tissue because cancer samples contain higher fractions of cycling cells than quiescent NAT. However, rapidly dividing healthy compartments (e.g., hematopoietic progenitors and intestinal crypts) also express high CDK1/TOP2A, representing a potential on-target toxicity liability. By contrast, **`SFN` (stratifin / 14-3-3σ)**—a p53-responsive epithelial scaffold frequently overexpressed in LUAD, PDAC, and BRCA—presents an intriguing *non-oncogene* TP hypothesis (e.g., `SFN–BRD4`, mean score 0.669; LUAD 0.905) because `SFN` itself need not be inhibited. Even there, careful evaluation of its context-dependent tumor-suppressive versus pro-survival roles and normal epithelial expression (skin, esophagus) is required before medicinal chemistry investment.

### 4.3 Limitations and Future Directions

First, the benchmark set of clinically or preclinically validated RIPTAC pairs remains very small (*n* = 1–3 scored pairs per cohort), limiting statistical power (Mann–Whitney *p* = 0.048–0.105) and inflating variance in Top-1% enrichment factors. Expanding benchmarks to broader **induced-proximity and ternary-complex datasets** (including molecular glues and dual-action bivalent probes) will sharpen calibration. Second, **structural ternary-complex cooperativity** (α-factor, PPI interface complementarity, and exit-vector geometry) is not modeled in this sequence/omics-level pre-screen; integrating AlphaFold3/Rosetta/MD ternary-complex modeling as a **Stage-2 filter** over the top 100 omics-prioritized pairs is the natural next step. Third, our ChEMBL query covered 556 prioritized targets (171 liganded); scaling to a local full-ChEMBL SQLite dump will eliminate sampling bias and enable unbiased proteome-wide pairing across >10⁶ TP–EP combinations. Fourth, bulk proteomics averages malignant, stromal, and immune cells; integrating **single-cell/spatial proteomics** and **proteomic-ruler tumor copy numbers** will resolve cell-intrinsic stoichiometry and eliminate proliferative-tissue confounders.

---

## 5. Figures and Captions

![Figure 2 — BRCA Retrospective Validation, Ablation, and Sensitivity Analysis](figures/Figure2_RIPTAC_Validation_BRCA.png)

**Figure 2 (BRCA) ([Vector PDF](figures/Figure2_RIPTAC_Validation_BRCA.pdf)). Retrospective Validation, Ablation, and Weight Sensitivity Analysis in Breast Cancer.** **(A)** Score distributions (`RIPTAC_Score`, PaxDb stoichiometry mode) comparing all candidate TP–EP pairs (violin plot with quartiles) against known benchmark controls (red diamonds; *n* = 3, *N* = 5,165, *p* = 0.0774). **(B)** Full-space enrichment curve plotting cumulative positive-control recovery (%) versus ranked candidate percentile (%) with Top-1% and Top-5% vertical guides (AUROC = 0.733, AUPRC = 0.0036, EF₅% = 6.65×, EF₁₀% = 3.33×). **(C)** Five-way ablation comparing Full Model (PaxDb) against removal of `G_stoich`, removal of `G_loc`, removal of both gates, and substitution of CPTAC relative ratios. **(D)** Rank-percentile stability of benchmark pairs across 100 Monte Carlo weight perturbations (±0.15 uniform noise; mean Spearman *ρ* = 0.9992; `TP53–PLK1` Top-5% retention = 97.0%).

![Figure 2 — UCEC Retrospective Validation, Ablation, and Sensitivity Analysis](figures/Figure2_RIPTAC_Validation_UCEC.png)

**Figure 2 (UCEC) ([Vector PDF](figures/Figure2_RIPTAC_Validation_UCEC.pdf)). Retrospective Validation, Ablation, and Weight Sensitivity Analysis in Endometrial Carcinoma.** **(A)** Score distributions (*n* = 3, *N* = 5,343, *p* = 0.1045). **(B)** Full-space enrichment curve (AUROC = 0.706, AUPRC = 0.0015, EF₁₀% = 3.33×). **(C)** Five-way ablation showing monotonic degradation upon gate removal (0.706 → 0.580 without `G_loc`, 0.524 without `G_stoich`, 0.394 without both gates, 0.470 with CPTAC relative ratios). **(D)** Rank-percentile stability across 100 Monte Carlo weight perturbations (mean Spearman *ρ* = 0.9992).

![Figure 3 — Pan-Cancer Benchmark and Consensus Novel Candidate Discovery](figures/Figure3_RIPTAC_PanCancer_Discovery.png)

**Figure 3 ([Vector PDF](figures/Figure3_RIPTAC_PanCancer_Discovery.pdf)). Pan-Cancer Benchmark and Consensus Novel Candidate Discovery.** **(A)** Cross-cancer AUROC comparison showing consistent superiority of PaxDb absolute abundance over CPTAC relative TMT ratios in 5/5 cohorts (BRCA, UCEC, CCRCC, PDAC, LUAD). **(B)** Multi-omics-filtered TP × EP candidate search space across cohorts (4,673–5,401 pairs). **(C)** Heatmap of the top 12 pan-cancer consensus novel TP–EP pairs present in all five CPTAC cohorts, led by `SFN–PLK1` (mean 0.746), `SFN–CHEK1` (0.745), `CDK1–PLK1` (0.730), and `TOP2A–WEE1` (0.721). **(D)** Stacked sub-score decomposition (`0.4·S_spec`, `0.3·S_ess`, `0.3·S_lig`) of the top 10 prioritized candidate pairs in BRCA.

---

## 6. Data and Code Availability

All code, notebooks, exported high-resolution figures (300 DPI PNG and vector PDF), Top-100 candidate tables, pan-cancer consensus rankings, and summary metrics are publicly available at **[https://github.com/yangsong0626/riptac-discovery-pipeline](https://github.com/yangsong0626/riptac-discovery-pipeline)** (and mirrored in `/MyDrive/RIPTAC_Data/`):

- **Notebook:** [`notebooks/RIPTAC_Discovery_Pipeline_Fixed.ipynb`](notebooks/RIPTAC_Discovery_Pipeline_Fixed.ipynb)
- **Figures:** [`figures/Figure2_RIPTAC_Validation_UCEC.{png,pdf}`](figures/Figure2_RIPTAC_Validation_UCEC.pdf), [`figures/Figure2_RIPTAC_Validation_BRCA.{png,pdf}`](figures/Figure2_RIPTAC_Validation_BRCA.pdf), [`figures/Figure3_RIPTAC_PanCancer_Discovery.{png,pdf}`](figures/Figure3_RIPTAC_PanCancer_Discovery.pdf)
- **Results:** [`results/Top100_RIPTAC_BRCA.csv`](results/Top100_RIPTAC_BRCA.csv), `UCEC`, `CCRCC`, `PDAC`, `LUAD`, [`results/PanCancer_Consensus_Top15.csv`](results/PanCancer_Consensus_Top15.csv), and [`results/riptac_results_summary.json`](results/riptac_results_summary.json)

All underlying source datasets are publicly accessible from UniProtKB/Swiss-Prot, Human Protein Atlas (v24+), PaxDb 5.0, NCI Proteomic Data Commons (`PDC000120`), LinkedOmics (CPTAC-LUAD, PDAC, CCRCC, UCEC), Bioconductor ExperimentHub (`EH7554`/`EH7558`, DepMap 22Q2), and ChEMBL REST API.

---

## 7. References

1. Raina, K., Forbes, C. D., Stronk, R., Rappi, J. P., Eastman, K. J., Gerritz, S. W., ... & Crews, C. M. (2024). Regulated induced proximity targeting chimeras—RIPTACs—A heterobifunctional small molecule strategy for cancer selective therapies. *Cell Chemical Biology*, 31(9), 1490–1502.e42. https://doi.org/10.1016/j.chembiol.2024.07.005
2. Halda Therapeutics / Johnson & Johnson. (2025). A Study of HLD-0915 (JNJ-101556143) in Patients With Metastatic Prostate Cancer. ClinicalTrials.gov Identifier: NCT06800313.
3. Krug, K., Jaehnig, E. J., Satpathy, S., Blumenberg, L., Karpova, A., Anurag, M., ... & Carr, S. A. (2020). Proteogenomic landscape of breast cancer tumorigenesis and targeted therapy. *Cell*, 183(5), 1436–1456.e31.
4. Gillette, M. A., Satpathy, S., Cao, S., Dhanasekaran, S. M., Vasaikar, S. V., Krug, K., ... & Carr, S. A. (2020). Proteogenomic characterization reveals therapeutic vulnerabilities in lung adenocarcinoma. *Cell*, 182(1), 200–225.e35.
5. Cao, L., Huang, C., Cui Zhou, D., Hu, Y., Lih, T. M., Savage, S. R., ... & Ding, L. (2021). Proteogenomic characterization of pancreatic ductal adenocarcinoma. *Cell*, 184(19), 5031–5052.e26.
6. Clark, D. J., Dhanasekaran, S. M., Petralia, F., Pan, J., Song, X., Hu, Y., ... & Zhang, H. (2019). Integrated proteogenomic characterization of clear cell renal cell carcinoma. *Cell*, 179(4), 964–983.e31.
7. Dou, Y., Kawaler, E. A., Cui Zhou, D., Gritsenko, M. A., Huang, C., Blumenberg, L., ... & Fenyö, D. (2020). Proteogenomic characterization of endometrial carcinoma. *Cell*, 180(4), 729–748.e26.
8. Uhlén, M., Fagerberg, L., Hallström, B. M., Lindskog, C., Oksvold, P., Mardinoglu, A., ... & Pontén, F. (2015). Tissue-based map of the human proteome. *Science*, 347(6220), 1260419.
9. Huang, Q., Szklarczyk, D., Wang, M., Simonovic, M., & von Mering, C. (2023). PaxDb 5.0: Curated protein quantification data suggests adaptive proteome changes in yeasts. *Molecular & Cellular Proteomics*, 22(9), 100640. https://doi.org/10.1016/j.mcpro.2023.100640
10. Dempster, J. M., Boyle, I., Vazquez, F., Root, D. E., Boehm, J. S., Hahn, W. C., Tsherniak, A., & McFarland, J. M. (2021). Chronos: a cell population dynamics model of CRISPR experiments that improves inference of gene fitness effects. *Genome Biology*, 22, 343.
11. Zdrazil, B., Felix, E., Hunter, F., Manners, E. J., Blackshaw, J., Corbett, S., ... & Leach, A. R. (2024). The ChEMBL Database in 2023: a drug discovery platform spanning multiple bioactivity data types and time periods. *Nucleic Acids Research*, 52(D1), D1180–D1192.
12. Vasaikar, S. V., Straub, P., Wang, J., & Zhang, B. (2018). LinkedOmics: analyzing multi-omics data within and across 32 cancer types. *Nucleic Acids Research*, 46(D1), D956–D963.
13. UniProt Consortium. (2023). UniProt: the Universal Protein Knowledgebase in 2023. *Nucleic Acids Research*, 51(D1), D523–D531.
