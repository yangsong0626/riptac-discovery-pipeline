# Quantitative Multi-Omics Discovery and Pan-Cancer Validation of Target–Effector Pairs for Regulated Induced Proximity Targeting Chimeras (RIPTACs)

---

## Abstract

Regulated Induced Proximity Targeting Chimeras (RIPTACs) represent a "hold-and-kill" small-molecule therapeutic modality that achieves tumor selectivity by forming a ternary complex between a tumor-enriched, ideally non-essential **target protein (TP)** and a pan-essential **effector protein (EP)**, thereby sequestering and disabling EP function exclusively inside malignant cells. Despite rapid clinical translation—exemplified by the androgen receptor (AR)–BRD4 RIPTAC HLD-0915 (NCT06800313) in metastatic castration-resistant prostate cancer—no systematic, quantitative framework exists to prioritize viable TP–EP pairs across solid tumors while accounting for stoichiometric titration, subcellular co-localization, and TP safety. Here, we present a reproducible multi-omics discovery pipeline integrating **UniProtKB/Swiss-Prot** (20,429 reviewed human proteins), **CPTAC** paired tumor and normal adjacent tissue (NAT) proteomics across five cohorts (**BRCA**, **UCEC**, **CCRCC**, **PDAC**, and **LUAD**), **Human Protein Atlas (HPA v24+)** subcellular localization (13,218 proteins) and normal-tissue immunohistochemistry (1,152,524 measurements; 12,957 proteins), **PaxDb 5.0** whole-organism absolute protein abundance (17,469 proteins), **DepMap 22Q2** Chronos CRISPR dependencies (17,332 genes across 1,840 cell lines), **ChEMBL** binding bioactivities (556/696 prioritized targets cached; 171 liganded), and—to eliminate pre-selection bias—all **Pharos `Tclin`/`Tchem` druggable human targets (2,691 reviewed proteins)** paired with **UniProt subcellular localization rescue (17,520 proteins)**, **OpenTargets tractability**, **RCSB PDB co-crystal structures**, and **AlphaFold DB**. The multiplicative–additive scoring function (`RIPTAC_Score`) combines biophysical co-localization (`G_loc`) and stoichiometric excess (`G_stoich`) gates with weighted tumor specificity (`S_spec`), effector essentiality (`S_ess`), and dual-target ligandability (`S_lig`), extended by a **TP non-essentiality safety factor (`1 − S_ess(TP)`)** and **tumor-corrected hybrid stoichiometry (`A_PaxDb + log₂FC_T/NAT`)**. Across the 556-target ChEMBL benchmark (25,893 pairs), PaxDb absolute stoichiometry outperformed CPTAC relative TMT ratios in **5/5 cohorts** (ΔAUROC **+0.024 to +0.268**), and adding `Safe-TP` achieved **Benjamini–Hochberg FDR < 0.05 in 5/5 cohorts** (`Hybrid + Safe-TP` AUROC: BRCA **0.929**, *q* = 0.012; UCEC **0.903**, *q* = 0.012; CCRCC **0.909**, *q* = 0.012; PDAC **0.973**, *q* = 0.048; LUAD **0.977**, *q* = 0.048), outperforming all single-feature baselines. Scaling to the **unbiased 2,691-target Pharos proteome (1,470,630 cohort–pair evaluations)** achieved **1,000× permutation-test significance (*p* < 0.05) in 5/5 cohorts** (`Safe-TP` AUROC: BRCA **0.744**, *p* = 0.027; UCEC **0.751**, *p* = 0.048; CCRCC **0.879**, *p* = 0.026; PDAC **0.993**, *p* = 0.007; LUAD **0.999**, *p* = 0.004), placing `TP53–PLK1` within the **top 0.12%–1.20%** of 258,000–333,000 pairs per cohort. These benchmarks rest on `n_pos` = 5, 5, 4, 1, 1 literature-curated pairs and are carried predominantly by `TP53–PLK1`; a degenerate gate-only control confirms the signal is not an artifact of compartment filtering (bare `G_loc` reaches only **0.573–0.799**, a deficit of **0.163–0.209** versus the full model in 5/5 cohorts) but attributes **85–92%** of the above-chance discrimination to the two multiplicative gates and only **8–15%** to the weighted `S_spec`/`S_ess`/`S_lig` terms, identifying absolute stoichiometric excess rather than the feature weighting as the operative principle. Critically, removing pre-selection bias uncovered **nicotinamide *N*-methyltransferase (`NNMT`)** as a previously invisible top pan-cancer RIPTAC target alongside **14-3-3σ (`SFN`)**—led by **`NNMT–KIF11`** (mean rank **0.012%**), **`NNMT–POLD1`** (0.025%), **`NNMT–AURKA`** (0.030%), **`SFN–PLK1`** (0.034%), **`SFN–CHEK1`** (0.035%), and **`CASP3–KIF11`** (0.036%). With **18/18** shortlisted proteins confirmed to possess ligand-bound experimental PDB co-crystal structures, we finally added a **P3 quantitative therapeutic-window and normal-organ toxicity module** integrating **HPA/GTEx consensus RNA-seq (51 normal tissues)**, **13 expanded dose-limiting-toxicity (DLT) organs** (adding skin, esophagus, stomach, duodenum, small intestine, colon, lung, and pancreas), and the exact **Douglass et al. (2013) three-body equilibrium model**. This expanded safety audit exposed critical normal-tissue liabilities missed by the 5-organ screen—`S100A9` (`30,401 nTPM`, bone marrow), `SFN` (`2,405 nTPM`, esophagus; High IHC in skin), and `NNMT` (`297 nTPM`, liver)—and showed via mass-action modeling that both weak binary EP affinity and positive cooperativity (`α ≥ 10`) are essential to preserve a >100× therapeutic index (TI = `162×` ideal vs. `16.2×` unoptimized `Kd 1×/α=1`, `14.4×` `NNMT`-like, and `4.3×` `SFN`-like). Re-ranking unbiased Safe-TP pairs under strict **`DLT-13 IHC ≤ Low` + RNA safety** (with the UniProt `Note=` bug fixed for `ER`) elevated **`PGR–CDC7`/`PGR–PLK4`** to #1–#2 in BRCA and UCEC and nominated **`CBFB–WEE1`** (`0.011%`, `dlt13_max = 0.0`, max RNA `14.2 nTPM` in stomach), **`CBFB–PLK1`** (`0.014%`), and **`CBFB–CHEK1`** (`0.017%`) as pan-cancer clean-window candidates.

**Keywords:** RIPTAC, induced proximity, multi-omics integration, CPTAC, DepMap, PaxDb, stoichiometric gating, Robust Rank Aggregation, TP safety

---

## 1. Introduction

Targeted oncology therapies have traditionally depended on inhibiting oncogenic driver activity or inducing targeted protein degradation via PROTACs and molecular glues. Both paradigms face recurring limitations: acquired target mutations, non-catalytic scaffolding functions, low expression or mutational loss of E3 ubiquitin ligases, and narrow therapeutic windows when essential targets lack tumor-selective inhibitors. **Regulated Induced Proximity Targeting Chimeras (RIPTACs)** offer a mechanistically distinct "hold-and-kill" alternative (Raina et al., 2024). A heterobifunctional RIPTAC recruits a **target protein (TP)**—ideally tumor-enriched and non-essential in normal tissues—into a stable, non-degradative ternary complex (`TP:RIPTAC:EP`) with a **pan-essential effector protein (EP)**. Because productive sequestration requires stoichiometric excess of TP relative to EP in the same intracellular compartment, EP activity is selectively ablated in TP-high tumor cells while spared in TP-low vital organs.

The clinical feasibility of this concept is demonstrated by **HLD-0915** (JNJ-101556143), a first-in-class AR–BRD4 RIPTAC currently evaluated in a Phase 1/2 open-label clinical trial (NCT06800313) for metastatic castration-resistant prostate cancer (mCRPC), designed to selectively eliminate AR-positive tumor cells via ternary AR:HLD-0915:BRD4 complex formation across diverse AR genomic alterations.

Generalizing RIPTAC discovery beyond AR–BRD4 and ER–BRD4 to diverse solid tumors requires satisfying six coupled criteria simultaneously:

1. **Subcellular Compatibility:** TP and EP must occupy accessible intracellular compartments capable of ternary complex formation (excluding secreted/extracellular proteins).
2. **Stoichiometric Feasibility:** TP molar abundance must equal or exceed EP abundance so the TP sink can titrate out the essential EP pool.
3. **Therapeutic Window (Tumor Specificity):** TP should be overexpressed in tumor relative to paired normal adjacent tissue (NAT) and minimally expressed across vital healthy organs (bone marrow, heart muscle, liver, kidney, and cerebral cortex).
4. **TP Non-Essentiality (Safety):** Unlike traditional oncology targets, a RIPTAC TP should *not* itself be broadly pan-essential, preventing on-target toxicity in proliferating normal tissues.
5. **Effector Essentiality:** EP loss or functional sequestration must reliably kill cancer cells across the target indication.
6. **Dual Ligandability:** Tractable small-molecule ligands with solvent-exposed exit vectors must exist (or be developable) for *both* arms.

Here, we formalize these constraints into an open, reproducible scoring framework (`RIPTAC_Score` and its safety-aware extension `RIPTAC_Score_Safe`), resolve five real-world database-integration defects, benchmark **three stoichiometry representations**, **single-feature baselines**, and **multiple-testing-corrected (BH-FDR)** significance across five CPTAC cancer cohorts, diagnose benchmark dropouts via an exact **protein- and pair-level filter audit**, evaluate **joint gate-hyperparameter sensitivity** (separating full-space vs. non-zero Top-10% rank stability), and replace raw-score averaging with **Robust Rank Aggregation (RRA)** to nominate safe, pan-cancer consensus RIPTAC pairs.

---

## 2. Methods

### 2.1 Pipeline Architecture and Data Harmonization

All datasets were programmatically retrieved, harmonized to **UniProtKB/Swiss-Prot reviewed human accessions** (UniProt Consortium, 2023; 20,429 entries; primary HGNC symbol map: 20,188; Entrez GeneID map: 19,253), and cached in Google Drive for full reproducibility (Figure 1). Five critical public-database pitfalls were identified and resolved:

1. **HPA endpoint migration:** Legacy `normal_tissue.tsv.zip` returns HTTP 404 in HPA v24+; migrated to `normal_ihc_data.tsv.zip` (`normal_ihc_data.tsv`).
2. **UniProt–HPA mapping:** UniProt's streamed `xref_ensembl` field returned transcript IDs (`ENST`) with zero `ENSG` matches (`0/20,429`), which would silently discard all HPA records. Mapping via primary HGNC `Gene name` recovered **13,218** unique proteins in `subcellular_location.tsv` (13,224 rows) and **12,957** unique proteins in `normal_ihc_data.tsv` (1,152,524 rows).
3. **CPTAC programmatic retrieval:** The Python `cptac` package failed due to HTTP 403 blocks on Zenodo API record `8394329`. Replaced with direct **NCI Proteomic Data Commons (PDC)** GraphQL access (`PDC000120` prospective breast cohort; 118 Primary Tumor and 18 Solid Tissue Normal aliquots; Krug et al., 2020) and **LinkedOmics** (Vasaikar et al., 2018) paired Tumor/NAT matrices for **LUAD** (110T/101N; Gillette et al., 2020), **PDAC** (140T/75N; Cao et al., 2021), **CCRCC** (110T/84N; Clark et al., 2019), and **UCEC** (95T/49N; Dou et al., 2020).
4. **DepMap CRISPR retrieval:** Automated downloads from `depmap.org` and Figshare encountered verification gates/HTTP 403. We retrieved **DepMap Public 22Q2** (Dempster et al., 2021) directly from the official **Bioconductor ExperimentHub** mirror (`EH7554` `crispr_22Q2.rda` and `EH7558` `metadata_22Q2.rda`; 18,881,196 measurements across 1,840 cell lines and 17,332 mapped genes: breast = 86, lung = 274, pancreas = 60, kidney = 60, uterus = 40).
5. **Multi-cell-type HPA IHC aggregation:** Because `normal_ihc_data.tsv` contains multiple annotated cell types per organ, raw summation across rows can exceed 1.0 and turn `S_spec` negative. Taking the **maximum IHC score per `(protein, organ)`** before summing across the five vital organs and dividing by 5 strictly bounds `vital_ihc_penalty ∈ [0, 1]` and `S_spec ∈ [0, 1]`. We additionally recorded `vital_ihc_max` (highest IHC score in *any* vital organ) for translational triage.

```mermaid
flowchart LR
    subgraph Sources["Public Multi-Omics Databases"]
        U["UniProt Swiss-Prot<br/>(20,429 reviewed)"]
        C["CPTAC Tumor vs NAT<br/>(BRCA, UCEC, CCRCC, PDAC, LUAD)"]
        H["HPA v24+<br/>(Subcellular & Normal IHC)"]
        P["PaxDb 5.0<br/>(17,469 ppm proteins)"]
        D["DepMap 22Q2 Chronos<br/>(17,332 genes; 1,840 lines)"]
        CH["ChEMBL REST API<br/>(556/696 cached; 171 liganded)"]
    end

    subgraph Engine["RIPTAC Scoring Engine (V2)"]
        S1["S_spec: Tumor/NAT log2FC<br/>× (1 − Vital Organ IHC Penalty)"]
        S2["S_ess: Sigmoid of Blended<br/>Pan + Lineage Chronos"]
        S3["S_lig: Geometric Mean of<br/>Normalized Max pChEMBL"]
        G1["G_loc: Subcellular<br/>Co-localization Gate"]
        G2["G_stoich: Stoichiometric Gate<br/>(CPTAC vs PaxDb vs Hybrid)"]
        G3["Safe-TP Factor:<br/>1 − S_ess(TP)"]
    end

    subgraph Outputs["Validation & Discovery"]
        R["RIPTAC_Score_Safe =<br/>G_loc × G_stoich × (1 − S_ess(TP))<br/>× (0.4 S_spec + 0.3 S_ess + 0.3 S_lig)"]
        V["5-Cohort Benchmark, BH-FDR,<br/>Audit & 200× Joint Sensitivity"]
        N["RRA Pan-Cancer Consensus<br/>Safe-TP Candidates (SFN Axis)"]
    end

    U --> S1
    C --> S1
    C --> G2
    H --> S1
    H --> G1
    P --> G2
    D --> S2
    D --> G3
    CH --> S3
    S1 --> R
    S2 --> R
    S3 --> R
    G1 --> R
    G2 --> R
    G3 --> R
    R --> V
    R --> N
```

**Figure 1. RIPTAC target–effector discovery architecture (V2 core scoring engine; extended in V3/V4 with P2 unbiased Pharos screening and P3 therapeutic-window auditing).** Six public multi-omics resources are harmonized to UniProtKB/Swiss-Prot accessions, integrated into weighted utility components (`S_spec`, `S_ess`, `S_lig`), modulated by localization (`G_loc`), stoichiometry (`G_stoich`, tested across CPTAC, PaxDb, and Hybrid tumor-corrected modes), and TP non-essentiality (`1 − S_ess(TP)`), and aggregated across five cohorts via Robust Rank Aggregation (RRA).

### 2.2 Stoichiometry Modes: CPTAC, PaxDb 5.0, and Hybrid Tumor-Corrected

The integrated *Homo sapiens* whole-organism abundance dataset from **PaxDb 5.0** (Huang et al., 2023; `9606-WHOLE_ORGANISM-integrated.txt`, ppm) was mapped from Ensembl Protein IDs (`ENSP`) to reviewed Swiss-Prot accessions via the UniProt ID Mapping API, yielding **17,469** proteins ($A_{\text{PaxDb}}(i) = \log_2(\text{ppm}(i)+1)$). To address the limitation that static whole-body averages miss tumor-specific upregulation, we evaluated **three stoichiometry representations** inside `G_stoich`:

1. **CPTAC Relative Ratio:** Cohort tumor median abundance from mass spectrometry (`tumor_abundance`).
2. **PaxDb Whole-Organism:** $A_{\text{PaxDb}}(i)$ for both TP and EP.
3. **Hybrid Tumor-Corrected:** $A_{\text{tumor}}(i) = A_{\text{PaxDb}}(i) + \log_2\text{FC}_{\text{T/NAT}}(i)$ (using $A_{\text{PaxDb}}$ alone if an EP lacks cohort MS quantification).

### 2.3 ChEMBL Bioactivity Retrieval and Coverage Audit

For the union of seven benchmark proteins (`AR`, `ER`, `TP53`, `BRD4`, `CREBBP`, `EP300`, `PLK1`), the top 120 tumor-upregulated proteins per cohort, and the top 150 pan-cancer essential genes in DepMap (**696 unique targets**), we queried the **ChEMBL REST API** (Zdrazil et al., 2024) in batches of 40 for single-protein targets (`target_type=SINGLE PROTEIN`), followed by binding-assay (`assay_type=B`, `standard_type ∈ {IC50, Ki, Kd}`) `pChEMBL` extraction using tiered high-affinity probes (`≥ 8.5`, `≥ 7.5`, then unsorted `limit=50` with `only=pchembl_value`) to bypass slow server-side full-table sorting. **556/696 targets (79.9%)** completed and were cached locally (140 targets timed out under the 210 s Colab budget; exact omission noted as a selection limitation), yielding **171 liganded proteins** including all seven benchmark controls (Table 1).

| Symbol | UniProt ID | Role | Max Binding `pChEMBL` | `L_score` | In PaxDb | HPA `Enh/Supp` | `Chronos_pan` | `S_ess` (BRCA) | CPTAC MS Detection |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **AR** | `P10275` | TP | 8.70 | 0.925 | Yes | Yes | +0.027 | 0.044 | BRCA, UCEC, CCRCC |
| **ER (ESR1)** | `P03372` | TP | 9.00 | 1.000 | Yes | **No** | −0.029 | 0.057 | BRCA, UCEC |
| **TP53** | `P04637` | TP | 6.12 | 0.280 | Yes | Yes | +0.146 | 0.030 | All 5 cohorts |
| **BRD4** | `O60885` | EP | 9.40 | 1.000 | Yes | Yes | −1.047 | 0.760 | BRCA, UCEC, CCRCC, PDAC |
| **CREBBP (CBP)** | `Q92793` | EP | 9.03 | 1.000 | Yes | Yes | −0.043 | **0.065** | All 5 cohorts |
| **EP300 (p300)** | `Q09472` | EP | 9.92 | 1.000 | Yes | Yes | −0.229 | 0.118 | All 5 cohorts |
| **PLK1** | `P53350` | EP | 9.10 | 1.000 | Yes | Yes | −2.323 | 0.998 | UCEC, CCRCC, PDAC, LUAD |

**Table 1. Benchmark protein bioactivity, essentiality, and multi-omics audit.** Bold entries indicate the exact filter failure causing benchmark dropouts (`ER`: lacks `Enhanced`/`Supported` HPA subcellular reliability; `CREBBP`: single-gene `S_ess < 0.10` due to paralog buffering with `EP300`).

### 2.4 Quantitative Scoring Function and Safe-TP Extension

For each ordered candidate pair `(TP, EP)` with `TP ≠ EP`:

$$\text{RIPTAC\_Score}(\text{TP}, \text{EP}) = G_{\text{loc}} \cdot G_{\text{stoich}} \cdot \big(w_{\text{spec}}\, S_{\text{spec}} + w_{\text{ess}}\, S_{\text{ess}} + w_{\text{lig}}\, S_{\text{lig}}\big)$$

with default weights $w_{\text{spec}}=0.40$, $w_{\text{ess}}=0.30$, $w_{\text{lig}}=0.30$, and components:

- **Tumor Specificity (`S_spec`):** $S_{\text{spec}}(\text{TP}) = \text{clip}(\Delta / 3.0,\, 0,\, 1) \cdot (1 - P_{\text{vital}}(\text{TP}))$, where $\Delta = \log_2\text{FC}_{\text{T/NAT}}$ and $P_{\text{vital}} = \frac{1}{5}\sum_{o\in O}\max_{c\in\text{cells}(o)} \text{IHC}(\text{TP}, o, c)$ across bone marrow, heart muscle, liver, kidney, and cerebral cortex (`Not detected=0, Low=1, Medium=2, High=3`, scaled by `/3`).
- **Effector Essentiality (`S_ess`):** $S_{\text{ess}}(\text{EP}) = 1 / [1 + \exp(4.0 \cdot (C_{\text{eff}} + 0.75))]$, where $C_{\text{eff}} = 0.5\,C_{\text{pan}} + 0.5\,C_{\text{lineage}}$.
- **Dual-Target Ligandability (`S_lig`):** $S_{\text{lig}} = \sqrt{L_{\text{TP}} \cdot L_{\text{EP}}}$, where $L_i = \text{clip}((\text{pChEMBL}_i - 5.0)/4.0, 0, 1)$.
- **Subcellular Co-localization Gate (`G_loc`):** Restricted to HPA `Enhanced`/`Supported` annotations. `0.0` if either protein is `Secreted`; `1.0` if sharing `Nucleus` or `Cytosol`; `0.6` for cytosolic TP paired with nuclear EP; `0.0` otherwise.
- **Stoichiometric Excess Gate (`G_stoich`):** $G_{\text{stoich}} = 1 / [1 + \exp(-k \cdot (A_{\text{TP}} - A_{\text{EP}} - \theta))]$, default $k = 1.5$, $\theta = 0.0$.
- **Safe-TP Extension (`RIPTAC_Score_Safe`):** To prevent pan-essential enzymes from acting as toxic TPs, we multiply by $(1 - S_{\text{ess}}(\text{TP}))$ evaluated from `Chronos_pan(TP)` (and additionally apply a hard filter `Chronos_pan(TP) > −0.5` for Safe-TP consensus discovery).

Candidate filtering retained `L_score ≥ 0.10` for both arms, `S_ess(EP) ≥ 0.10`, and `tp_abundance_pct = 0.0` (while directly benchmarking the heuristic `0.6` cutoff).

### 2.5 Validation, Multiple-Testing Correction, RRA, and Sensitivity Testing

Benchmark evaluation used five literature-curated RIPTAC/proximity pairs (`AR–BRD4`, `ER–BRD4`, `AR–CBP`, `AR–p300`, `TP53–PLK1`). We compared **five scoring variants** (`CPTAC`, `PaxDb`, `PaxDb + Safe-TP`, `Hybrid`, `Hybrid + Safe-TP`) against **three single-feature baselines** (`TP log₂FC`-only, `EP S_ess`-only, `S_lig`-only), computing AUROC, AUPRC, one-sided Mann–Whitney *U* *p*-values, **Benjamini–Hochberg FDR (*q*)** across the five cohorts, and enrichment factors ($\text{EF}_5\%$, $\text{EF}_{10}\%$).

To avoid scale distortion between MD-intensity (`PDAC`) and TMT-ratio cohorts (`BRCA/UCEC/CCRCC/LUAD`), pan-cancer consensus pairs (present in 5/5 cohorts, excluding benchmarks) were aggregated via **exact Robust Rank Aggregation (RRA)** (Kolde et al., 2012) on per-cohort percentile ranks.

Sensitivity analysis (**200 Monte Carlo iterations**, `seed=42`) compared: (i) **linear weights only** (`±0.15`, renormalized), versus (ii) **joint perturbation of linear weights AND all five gate hyperparameters** (`k ~ U[0.5, 3.0]`, `θ ~ U[-1.5, +1.5]`, `g_cross ~ U[0.2, 0.8]`, `fc_denom ~ U[1.5, 5.0]`, `ess_mid ~ U[-1.0, -0.5]`), reporting **both full-space Spearman *ρ*** and **non-zero Top-10% subset Spearman *ρ***.

### 2.6 Unbiased Proteome-Wide Extension (P2): Pharos, UniProt Rescue, Negative Controls & Structural Readiness

To eliminate the 696-target ChEMBL pre-selection bias and assess translational readiness, we implemented four P2 extensions (`scripts/run_p2_upgrades.py`):

1. **Unbiased Pharos Druggable Proteome:** All human `Tclin` (704) and `Tchem` (1,902) targets were queried via the **Pharos GraphQL API** (Kelleher et al., 2023) and merged with our ChEMBL `pChEMBL` cache (**2,691** reviewed proteins total; `L_score` uses exact ChEMBL `pChEMBL` when available, otherwise `Tclin ∈ [0.85, 1.00]` scaled by `log₁₀(drug_count + 1)` and `Tchem ∈ [0.45, 0.85]` scaled by `log₁₀(ligand_count + 1)`). Candidate scoring evaluated all `Tclin`/`Tchem` TPs (`L_score ≥ 0.45`, plus curated benchmark and negative-control proteins) against all `Tclin`/`Tchem` EPs (`L_score ≥ 0.45`, `S_ess ≥ 0.25`, plus benchmark effectors), producing **257,661–333,070 pairs per cohort (1,470,630 total)**.
2. **UniProt Subcellular Localization Rescue & Negative Controls:** Reviewed human `cc_subcellular_location` annotations from UniProt (17,363 entries) were merged as fallback behind HPA `Enhanced`/`Supported` (5,734 entries) to yield **17,520** localized proteins—bringing **`ER (P03372)`** back into benchmarking. Curated negative controls comprise 12 secreted/extracellular proteins (`ALB`, `TF`, `FN1`, `APOB`, `HP`, `FGG`, `SERPINA1`, `CXCL12`, `C3`, `AHSG`, `HPX`, `A2M`). **Correction to V4:** the V4 negative set also absorbed *all compartment-incompatible pairs* (`G_loc = 0.0`). Because `RIPTAC_Score = G_loc × G_stoich × …`, every such pair scores exactly `0.0`, so that clause defined the negatives as the pairs the scoring function had already zeroed and then credited the model for ranking them last. It supplied >98% of the nominal negative set (126,722 of 129,000 in BRCA) and rendered the resulting AUROC an arithmetic identity in the number of benchmark pairs surviving the gate, reproducible to within 0.0008 without reading any omics data (`audit/audit_claims.py`). That clause is removed and the derived statistic withdrawn. Because the localization gate also zeroes genuinely secreted proteins by construction, the *gated* score cannot in principle discriminate against this control; we therefore evaluate the negative-control contrast on the ungated weighted sum (`0.4·S_spec + 0.3·S_ess + 0.3·S_lig`), where the feature terms must do the work unaided.
3. **1,000× Permutation Null Test:** For each cohort, empirical *p*-values were calculated from 1,000 random draws of `n_pos` pairs comparing random mean `RIPTAC_Score_Safe` against the observed benchmark mean.
4. **Prostate Tissue Depth Probe & Stage-2 Structural Triage:** We queried DepMap 22Q2 for **14 prostate cell lines** (`LNCaP`, `VCaP`, `22Rv1`, `PC-3`, `DU 145`, `MDA PCa 2b`, etc.), **PaxDb 5.0** prostate gland (`9606-PROSTATE_GLAND-integrated.txt`), and **LinkedOmics TCGA-PRAD**. For the 18 unique benchmark and top unbiased consensus proteins, we retrieved experimental structure counts and ligand-bound co-crystal counts from **RCSB PDB** (Burley et al., 2023), small-molecule tractability flags (`Approved Drug`, `Phase 1+`, `Structure with Ligand`, `HQ Ligand`, `HQ Pocket`) from **Open Targets Platform** (Ochoa et al., 2023), and model availability from **AlphaFold DB** (Varadi et al., 2024).

### 2.7 Quantitative Therapeutic Window and 13-Organ Normal-Tissue Toxicity Module (P3)

To directly quantify normal-cell toxicity and the mechanistic therapeutic window (`scripts/run_p3_therapeutic_window.py`), we integrated two complementary layers:

1. **Expanded 13-Organ DLT Safety Atlas & 51-Tissue Consensus RNA:** We combined the original 5 vital organs (`bone marrow`, `heart muscle`, `liver`, `kidney`, `cerebral cortex`) with **8 additional dose-limiting-toxicity (DLT) organs** (`skin`, `esophagus`, `stomach`, `duodenum`, `small intestine`, `colon`, `lung`, `pancreas`) using both `normal_ihc_data.tsv` (per-organ max; `skin 1`/`2` and `stomach 1`/`2` grouped) and HPA's **Consensus RNA-seq atlas** (`rna_tissue_consensus.tsv`, integrating GTEx and HPA across **51 normal human tissues**, `nTPM`). We also fixed the UniProt free-text subcellular parser by truncating text before `Note=`, cleanly recovering `ER (P03372)` as `{'Nucleus', 'Cytosol'}`.
2. **Exact Three-Body Mass-Action Therapeutic Window Model:** Following **Douglass et al. (2013)**, free-ligand equilibrium fractions for tumor ternary complex ($f_{\text{tern,tum}}$), normal-organ ternary complex ($f_{\text{tern,nrm}}$), and off-complex **binary EP inhibitor occupancy** ($f_{\text{bin,EP}}$) were solved exactly via quadratic mass conservation:

   $$[TP\cdot L\cdot EP] = \frac{\alpha\,[L]_f}{K_{d,TP}\,K_{d,EP}}\,[TP]_f\,[EP]_f, \qquad f_{\text{tox,normal}} = f_{\text{tern,nrm}} + f_{\text{bin,EP}}$$

   defining $\text{EC}_{50,\text{tum}}$ at $f_{\text{tern,tum}} = 0.50$, $\text{TC}_{50,\text{nrm}}$ at $f_{\text{tox,nrm}} = 0.50$, and **Therapeutic Index** $\text{TI} = \text{TC}_{50,\text{nrm}} / \text{EC}_{50,\text{tum}}$ across dose sweeps $[L]_f \in [10^{-11}, 10^{-4}]\text{ M}$ and a `7 × 7` medicinal-chemistry phase diagram (`Kd,EP/Kd,TP ∈ [0.1, 100]`, `α ∈ [0.5, 100]`).
3. **Clean-Window Pan-Cancer Re-Ranking:** Unbiased Pharos `Tclin`/`Tchem` TPs were filtered for **`Chronos_pan > −0.5`** and **`dlt13_ihc_max ≤ 0.34`** (at most `Low` IHC staining across *all* 13 DLT organs) and weighted by a smooth RNA safety factor $1 / [1 + \log(1 + \max\text{nTPM}_{\text{DLT13}} / 25)]$, followed by exact RRA across all 5 CPTAC cohorts.

---

## 3. Results

### 3.1 Exact Benchmark Filter Audit Explains `ER–BRD4` and `AR–CBP` Dropouts

Across five CPTAC cohorts, multi-omics intersection produced **4,673–5,401** evaluated TP–EP pairs per cohort (**25,893** cohort–pair evaluations total). Our systematic filter audit (Table 2) pinned every single benchmark dropout to a concrete database property:

- **`TP53–PLK1`** was scored in **5/5 cohorts** (under PaxDb/Hybrid modes; `PLK1` lacked MS quantification in `PDC000120` under CPTAC-abundance mode).
- **`AR–BRD4`** and **`AR–p300`** were scored in **BRCA, UCEC, and CCRCC**, and omitted in LUAD and PDAC because `AR` was absent from those CPTAC proteomics matrices.
- **`ER–BRD4`** was dropped in **ALL cohorts** solely because `ER (P03372)` lacks an `Enhanced` or `Supported` HPA subcellular reliability flag (present in PaxDb, DepMap, ChEMBL `pChEMBL=9.0`, and CPTAC BRCA/UCEC!).
- **`AR–CBP`** was dropped in **ALL cohorts** solely because `CREBBP (Q92793)` had single-gene DepMap `S_ess = 0.050–0.065` (`< 0.10`), reflecting functional redundancy/paralog buffering with `EP300`.

| Benchmark Pair | BRCA | UCEC | CCRCC | PDAC | LUAD |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`TP53–PLK1`** | **SCORED** | **SCORED** | **SCORED** | **SCORED** | **SCORED** |
| **`AR–BRD4`** | **SCORED** | **SCORED** | **SCORED** | `TP_missing_CPTAC` | `TP_missing_CPTAC` |
| **`AR–p300`** | **SCORED** | **SCORED** | **SCORED** | `TP_missing_CPTAC; EP_low_S_ess(0.069)` | `TP_missing_CPTAC; EP_low_S_ess(0.095)` |
| **`AR–CBP`** | `EP_low_S_ess(0.065)` | `EP_low_S_ess(0.052)` | `EP_low_S_ess(0.051)` | `TP_missing_CPTAC; EP_low_S_ess(0.050)` | `TP_missing_CPTAC; EP_low_S_ess(0.056)` |
| **`ER–BRD4`** | `TP_missing_HPA_EnhSupp` | `TP_missing_HPA_EnhSupp` | `TP_missing_CPTAC; TP_missing_HPA_EnhSupp` | `TP_missing_CPTAC; TP_missing_HPA_EnhSupp` | `TP_missing_CPTAC; TP_missing_HPA_EnhSupp` |

**Table 2. Exact step-by-step filter audit of all five benchmark pairs across five CPTAC cohorts.**

### 3.2 Cross-Cancer Benchmarking: Stoichiometry, Safe-TP, Baselines, and BH-FDR

Two clear quantitative patterns emerged across all five cohorts (Table 3; Figures 3A & 4A):

1. **Absolute stoichiometry consistently beats relative MS ratios:** PaxDb outperformed CPTAC TMT ratios in **5/5 cohorts** (ΔAUROC **+0.024 to +0.268**: BRCA `0.733 vs. 0.585`, UCEC `0.706 vs. 0.470`, CCRCC `0.717 vs. 0.637`, PDAC `0.940 vs. 0.916`, LUAD `0.972 vs. 0.704`). However, baseline PaxDb alone did not pass BH-FDR at 0.05 (`q = 0.1045` in all five cohorts), underscoring limited power with *n* = 1–3 positive controls.
2. **Adding the Safe-TP factor (`1 − S_ess(TP)`) unlocks BH-FDR significance in 5/5 cohorts and beats all single-feature baselines:** `PaxDb + Safe-TP` lifted AUROC to **0.914–0.990**, and `Hybrid + Safe-TP` achieved **0.903–0.977** with **`BH-FDR q = 0.0116` (BRCA, UCEC, CCRCC) and `q = 0.0478` (PDAC, LUAD)**—surpassing `log₂FC`-only (0.102–0.696), `S_ess`-only (0.325–0.822), and `S_lig`-only (0.381–0.749) in every single cohort. *(Note: As discussed in Section 4.2, PDAC and LUAD have `n_pos = 1`, where AUROC equals `1 − rank percentile`; rank percentiles are therefore emphasized alongside AUROC.)*

| Cohort (*n*_pos) | CPTAC Ratio | PaxDb | **PaxDb + Safe-TP** | Hybrid (Pax+FC) | **Hybrid + Safe-TP** | `log₂FC` only | `S_ess` only | `S_lig` only | *p* (PaxDb) | *q* (BH-FDR PaxDb) | *p* (Hyb+Safe) | ***q* (BH-FDR Hyb+Safe)** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **BRCA** (3) | 0.5846 | 0.7332 | **0.9203** | 0.7544 | **0.9287** | 0.6716 | 0.3694 | 0.7485 | 0.0774 | 0.1045 | 0.0044 | **0.0116** |
| **UCEC** (3) | 0.4700 | 0.7059 | **0.9135** | 0.6755 | **0.9031** | 0.1022 | 0.3694 | 0.7458 | 0.1045 | 0.1045 | 0.0069 | **0.0116** |
| **CCRCC** (3) | 0.6373 | 0.7166 | **0.9151** | 0.7142 | **0.9085** | 0.4044 | 0.3249 | 0.7491 | 0.0933 | 0.1045 | 0.0064 | **0.0116** |
| **PDAC** (1) | 0.9160 | 0.9399 | **0.9825** | 0.9358 | **0.9729** | 0.6964 | 0.8221 | 0.3861 | 0.0605 | 0.1045 | 0.0478 | **0.0478** |
| **LUAD** (1) | 0.7039 | 0.9717 | **0.9897** | 0.9493 | **0.9771** | 0.6184 | 0.8223 | 0.3808 | 0.0476 | 0.1045 | 0.0458 | **0.0478** |

**Table 3. Cross-cancer AUROC benchmark comparing stoichiometry modes, Safe-TP extension, single-feature baselines, and Benjamini–Hochberg FDR.**

In **BRCA**, the **Hybrid tumor-corrected abundance** (`A_PaxDb + log₂FC_T/NAT`) shifted stoichiometry in the biophysically expected direction for all three benchmarks (Table 4): nearly doubling `G_stoich` for **`AR–BRD4`** (`0.038 → 0.071`), boosting **`AR–p300`** (`0.548 → 0.697`, rank `1,536 → 1,279`), and lifting **`TP53–PLK1`** (`0.972 → 0.991`). In **UCEC**, where `AR` is not tumor-upregulated relative to NAT, Hybrid stoichiometry appropriately lowered `AR` pair scores (`AR–p300`: `0.548 → 0.278`).

| Cohort | Pair | PaxDb `G_stoich` | PaxDb Rank / Total | **Hybrid `G_stoich`** | Hybrid Rank / Total | TP `S_ess` |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **BRCA** | `TP53–PLK1` | 0.972 | 120 / 5,165 (2.32%) | **0.991** | 124 / 5,165 | 0.027 |
| **BRCA** | `AR–p300` | 0.548 | 1,536 / 5,165 (29.74%) | **0.697** | **1,279 / 5,165** | 0.043 |
| **BRCA** | `AR–BRD4` | 0.038 | 2,482 / 5,165 (48.05%) | **0.071** | **2,406 / 5,165** | 0.043 |
| **UCEC** | `TP53–PLK1` | 0.972 | 450 / 5,343 (8.42%) | 0.929 | 563 / 5,343 | 0.027 |
| **UCEC** | `AR–p300` | 0.548 | 1,729 / 5,343 (32.36%) | 0.278 | 2,004 / 5,343 | 0.043 |
| **UCEC** | `AR–BRD4` | 0.038 | 2,538 / 5,343 (47.50%) | 0.017 | 2,637 / 5,343 | 0.043 |
| **CCRCC** | `TP53–PLK1` | 0.972 | 363 / 5,401 (6.72%) | **0.991** | 370 / 5,401 | 0.027 |
| **CCRCC** | `AR–p300` | 0.548 | 1,688 / 5,401 (31.25%) | 0.546 | 1,712 / 5,401 | 0.043 |
| **CCRCC** | `AR–BRD4` | 0.038 | 2,545 / 5,401 (47.12%) | 0.038 | 2,552 / 5,401 | 0.043 |

**Table 4. Comparison of whole-organism PaxDb versus Hybrid tumor-corrected stoichiometry (`A_PaxDb + log₂FC_T/NAT`) on benchmark pairs.** In `PDAC` and `LUAD`, `TP53–PLK1` achieved baseline PaxDb ranks of 320 / 5,311 (6.03%) and 133 / 4,673 (2.85%), respectively.

### 3.3 Extended Gate Ablation, Abundance-Filter Pitfall, and Honest Sensitivity Analysis

Extended ablation (Figure 2C; Table 5) confirmed that **both** biophysical gates are strictly required: removing `G_stoich` dropped AUROC by **−0.105** (BRCA) and **−0.181** (UCEC); removing `G_loc` dropped AUROC by **−0.113** (BRCA) and **−0.126** (UCEC); removing both collapsed UCEC below chance (**0.394, −0.312**). Conversely, adding `Safe-TP (1 − S_ess(TP))` boosted **UCEC EF₅% from 0.0× to 6.6×** while raising AUROC to **0.914** (BRCA: **0.920**).

| Model Variant | BRCA AUROC | BRCA EF₅% | UCEC AUROC | UCEC EF₅% | UCEC EF₁₀% |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Safe-TP (`PaxDb × (1−S_ess(TP))`)** | **0.9203** | **6.65×** | **0.9135** | **6.65×** | — |
| **Hybrid (`A_PaxDb + log₂FC`)** | 0.7544 | **6.65×** | 0.6755 | 0.00× | — |
| **Full Model (`PaxDb`)** | 0.7332 | **6.65×** | 0.7059 | 0.00× | 3.33× |
| No Stoichiometry Gate (`G_stoich = 1`) | 0.6282 | 0.00× | 0.5245 | 0.00× | 0.00× |
| No Localization Gate (`G_loc = 1`) | 0.6206 | 6.65× | 0.5798 | 0.00× | 0.00× |
| No Gates (Linear Weighted Sum) | 0.6030 | 0.00× | 0.3944 | 0.00× | 0.00× |
| CPTAC Relative Ratio (replacing PaxDb) | 0.5846 | 0.00× | 0.4700 | 0.00× | 0.00× |

**Table 5. Extended ablation across gates, stoichiometry sources, and the Safe-TP extension in BRCA and UCEC.** Separately, enforcing a hard 60th-percentile tumor-abundance cutoff (`tp_abundance_pct = 0.6`) discarded all positive controls in UCEC (`n_pos = 0`) and pruned BRCA to 475 pairs (`n_pos = 2`, AUROC = 0.718).

To address potential gate-dominance tautology in weight-only sensitivity testing, we evaluated **200 Monte Carlo perturbations** under both weights-only and **joint linear-weight + 5-gate-hyperparameter** regimes, reporting both full-space and **non-zero Top-10% subset** Spearman *ρ* (Figure 4D):

- **BRCA:**
  - *Weights only (±0.15):* Full *ρ* = **0.9993** (min 0.9968); **Top-10% *ρ* = 0.9217** (min 0.7711); AUROC = **0.7329 ± 0.0086**.
  - *Joint weights + gates (`k, θ, g_cross, fc_denom, ess_mid`):* Full *ρ* = **0.9913** (min 0.9660); **Top-10% *ρ* = 0.7597** (min 0.3866); AUROC = **0.7319 ± 0.0176**.
- **UCEC:**
  - *Weights only (±0.15):* Full *ρ* = **0.9993** (min 0.9966); **Top-10% *ρ* = 0.9219** (min 0.7587); AUROC = **0.7055 ± 0.0070**.
  - *Joint weights + gates:* Full *ρ* = **0.9919** (min 0.9685); **Top-10% *ρ* = 0.7668** (min 0.3675); AUROC = **0.7019 ± 0.0151**.

Thus, while full-space *ρ* (>0.99) largely reflects stable zero-vs-nonzero gating, **intra-Top-10% ordering shows realistic sensitivity to stoichiometric slope/threshold parameters** (`ρ ≈ 0.76`), whereas overall discrimination AUROC remains remarkably invariant (`±0.015–0.018`).

### 3.4 Safe-TP Robust Rank Aggregation Eliminates Toxic Scaffolds and Highlights the `SFN` Axis

Under **Baseline RRA** (without TP safety), 7 of the top 10 pan-cancer consensus pairs relied on **pan-essential, vital-organ-expressed enzymes** (`CDK1`: `Chronos_pan = −2.042`, `vital_ihc_max = 0.667`; `TOP2A`: `Chronos_pan = −1.911`, `vital_ihc_max = 1.000`). Applying **Safe-TP RRA** (`Chronos_pan(TP) > −0.5`, Figure 4B–C; Table 6) completely purged those cytotoxic scaffolds and elevated **`SFN` (stratifin / 14-3-3σ)**—which is **non-essential (`Chronos_pan = −0.110`)** and exhibits **zero detected IHC staining across the five vital organs (`vital_ihc_max = 0.000`)**—to **ranks #1–#6, #8–#10, and #12** across all five cohorts! The same `SFN` hierarchy reproduced identically under **Hybrid + Safe-TP RRA** (`SFN–PLK1`: mean rank **0.54%**; `SFN–CHEK1`: **0.58%**; `SFN–WEE1`: **0.64%**; `SFN–KIF11`: **0.71%**; `SFN–BRD4`: **1.45%**). By contrast, `SLC16A3–WEE1` and `PNP–KIF11` carry `vital_ihc_max = 1.000` (high expression in at least one vital organ), flagging them as lower-priority safety risks despite strong rank percentiles.

| Safe-TP Rank | Pair (TP–EP) | Mean Pct (%) | `TP Chronos_pan` | `TP vital_ihc_max` | BRCA (%) | UCEC (%) | CCRCC (%) | PDAC (%) | LUAD (%) |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | **`SFN–PLK1`** | **0.28%** | −0.110 | **0.000** | 0.48% | 0.77% | **0.04%** | **0.04%** | **0.04%** |
| 2 | **`SFN–CHEK1`** | **0.33%** | −0.110 | **0.000** | 0.53% | 0.86% | 0.09% | 0.09% | 0.09% |
| 3 | **`SFN–WEE1`** | **0.37%** | −0.110 | **0.000** | 0.57% | 0.90% | 0.13% | 0.13% | 0.13% |
| 4 | **`SFN–KIF11`** | **0.44%** | −0.110 | **0.000** | 0.66% | 1.03% | 0.17% | 0.17% | 0.17% |
| 5 | **`SFN–TOP2A`** | **0.55%** | −0.110 | **0.000** | 0.88% | 1.20% | 0.21% | 0.22% | 0.22% |
| 6 | **`SFN–RPA1`** | **1.01%** | −0.110 | **0.000** | 1.76% | 1.72% | 0.39% | 0.44% | 0.74% |
| 7 | `SLC16A3–WEE1` | 1.04% | −0.127 | 1.000 | **0.04%** | 0.73% | 0.34% | 2.05% | 2.05% |
| 8 | **`SFN–BRD4`** | **1.03%** | −0.110 | **0.000** | 2.11% | 1.93% | 0.56% | 0.26% | 0.31% |
| 9 | **`SFN–SNRNP200`** | **1.17%** | −0.110 | **0.000** | 2.16% | 1.97% | 0.60% | 0.52% | 0.61% |
| 10 | **`SFN–HCFC1`** | **1.11%** | −0.110 | **0.000** | 2.20% | 2.02% | 0.47% | 0.35% | 0.52% |
| 11 | `PNP–KIF11` | 0.95% | +0.039 | 1.000 | 0.13% | 0.13% | 0.94% | 1.26% | 2.27% |
| 12 | **`SFN–CCNA2`** | **1.21%** | −0.110 | **0.000** | 2.33% | 2.32% | 0.52% | 0.39% | 0.48% |

**Table 6. Top 12 Safe-TP (`Chronos_pan > −0.5`, PaxDb) pan-cancer consensus novel RIPTAC pairs ranked by exact Robust Rank Aggregation (all RRA *p* < 10⁻¹⁰, present in 5/5 cohorts; benchmarks excluded).** Baseline RRA Top 10 (for comparison) was led by `CDK1–PLK1` (0.21%, `Chronos_pan = −2.042`), `TOP2A–WEE1` (0.21%, `−1.911`), `CDK1–CHEK1` (0.23%), `CDK1–WEE1` (0.25%), and `TOP2A–PLK1` (0.25%) — all carrying substantial essentiality and vital-organ IHC liabilities. *(Note: `vital_ihc_max` covers the five scored vital organs; non-vital epithelial tissues such as skin and esophagus require independent safety review for `SFN`.)*

### 3.5 Unbiased Proteome-Wide Discovery (1.47M Pairs): Permutation Significance, `NNMT`, and Structural Readiness

Removing the 696-target pre-selection bias via **Pharos `Tclin`/`Tchem` (2,691 reviewed proteins)** and **UniProt localization fallback (17,520 proteins)** expanded the search space **57-fold** to **1,470,630 cohort–pair evaluations** (257,661–333,070 per cohort; Table 7; Figure 5A–B). Remarkably, **all 5/5 CPTAC cohorts achieved empirical 1,000× permutation significance (`p < 0.05`)** even with all rescued benchmark pairs included:

| Cohort | Unbiased Pairs (`TP × EP`) | `n_pos` | Base AUROC | **Safe-TP AUROC** | **1,000× Perm *p*** | Hybrid+Safe AUROC | Gate-only (`G_loc` / `G_loc·G_stoich`) | **Gain over bare gate** | `TP53–PLK1` Rank (%) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **BRCA** | 257,661 (1,222 × 211) | **5** | 0.720 | **0.744** | **0.027** | **0.763** | 0.573 / 0.708 | **+0.172** | **325 / 257,661 (0.13%)** |
| **UCEC** | 288,077 (1,420 × 203) | **5** | 0.727 | **0.751** | **0.048** | 0.743 | 0.588 / 0.726 | **+0.163** | **3,463 / 288,077 (1.20%)** |
| **CCRCC** | 309,437 (1,503 × 206) | **4** | 0.852 | **0.879** | **0.026** | **0.880** | 0.670 / 0.847 | **+0.209** | **2,894 / 309,437 (0.94%)** |
| **PDAC** | 333,070 (1,572 × 212) | 1 | 0.985 | **0.993** | **0.007** | **0.993** | 0.797 / 0.947 | **+0.197** | **2,226 / 333,070 (0.67%)** |
| **LUAD** | 282,385 (1,385 × 204) | 1 | 0.997 | **0.999** | **0.004** | **0.998** | 0.799 / 0.946 | **+0.200** | **328 / 282,385 (0.12%)** |

**Table 7. Unbiased Pharos `Tclin`/`Tchem` proteome-wide benchmark across five CPTAC cohorts (1,470,630 pairs total), with degenerate gate-only controls.** The V4 column reporting `0.899–1.000` against secreted/compartment-incompatible negative controls is **withdrawn** (§2.6): it was an arithmetic identity, not a measurement. In its place we report the control V4 omitted — the AUROC of the bare multiplicative gates with no weighted features at all. A bare compartment filter reaches only `0.573–0.799`, and the full Safe-TP model exceeds it by **+0.163 to +0.209 in 5/5 cohorts**, so the headline result is not an artifact of `G_loc` zeroing 49–53% of the pair universe. The decomposition does, however, relocate the credit: see §4.1. Note that `AR–p300` ranked top `11.3%–12.1%` and `AR–CBP` ranked top `13.9%–15.3%` in BRCA/UCEC/CCRCC, while `ER–BRD4` received `G_loc = 0.0` due to a UniProt free-text comment keyword false match (`{'Secreted', 'Cytosol', 'Nucleus'}`), highlighting the need for structured location-term parsing rather than regex over comment notes.

**Unbiased screening uncovered a major new pan-cancer target axis invisible in V1:** **nicotinamide *N*-methyltransferase (`NNMT`)**, absent from the original 556-target ChEMBL subset, emerged as the **#1 unbiased Safe-TP scaffold** across all five CPTAC cohorts (Figure 5C; Table 8), while **`SFN` (14-3-3σ)** held strong right behind at ranks #5, #6, #9, and #11—and **`CASP3–KIF11`** entered the top 10 (#8, mean 0.036%).

| Rank | Pair (TP–EP) | Mean Pct (%) | BRCA (%) | UCEC (%) | CCRCC (%) | PDAC (%) | LUAD (%) | PDB (Lig/Tot) TP + EP |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| 1 | **`NNMT–KIF11`** | **0.0121%** | 0.00% | 0.01% | 0.00% | 0.02% | 0.02% | 29/33 + 62/62 |
| 2 | **`NNMT–POLD1`** | **0.0251%** | 0.02% | 0.05% | 0.00% | 0.03% | 0.03% | 29/33 + 6/6 *(Approved)* |
| 3 | **`NNMT–AURKA`** | **0.0301%** | 0.02% | 0.06% | 0.00% | 0.03% | 0.03% | 29/33 + 199/202 |
| 4 | **`NNMT–CDK9`** | **0.0408%** | 0.05% | 0.08% | 0.00% | 0.04% | 0.04% | 29/33 + 25/28 |
| 5 | **`SFN–PLK1`** | **0.0339%** | 0.09% | 0.08% | 0.01% | 0.00% | 0.00% | 561/575 + 59/85 |
| 6 | **`SFN–CHEK1`** | **0.0347%** | 0.09% | 0.08% | 0.01% | 0.00% | 0.00% | 561/575 + 168/168 |
| 7 | **`NNMT–CDK7`** | **0.0458%** | 0.06% | 0.09% | 0.00% | 0.04% | 0.04% | 29/33 + 54/56 |
| 8 | **`CASP3–KIF11`** | **0.0361%** | 0.00% | 0.01% | 0.09% | 0.04% | 0.04% | 64/135 + 62/62 |
| 9 | **`SFN–WEE1`** | **0.0380%** | 0.10% | 0.08% | 0.01% | 0.00% | 0.00% | 561/575 + 28/29 |
| 10 | **`NNMT–MTOR`** | **0.0505%** | 0.06% | 0.11% | 0.00% | 0.05% | 0.04% | 29/33 + 62/79 *(Approved)* |
| 11 | **`SFN–KIF11`** | **0.0421%** | 0.11% | 0.09% | 0.01% | 0.00% | 0.00% | 561/575 + 62/62 |
| 12 | **`DCK–WEE1`** | **0.0572%** | 0.01% | 0.04% | 0.03% | 0.10% | 0.11% | *Stage-2 PDB queued* |

**Table 8. Top 12 unbiased proteome-wide Safe-TP pan-cancer RRA consensus pairs across 1,470,630 evaluated pairs (5/5 CPTAC cohorts; all RRA *p* < 10⁻¹⁰).** Stage-2 structural querying confirmed **18/18** audited benchmark and top consensus proteins possess both **AlphaFold DB** models and **experimental ligand-bound PDB co-crystal structures** (Figure 5D; full table in `results/P2_structural_readiness.csv`), including `BRD4` (611/645), `SFN` (561/575), `ER` (496/500, Approved), `TP53` (265/323), `AURKA` (199/202, HQ Pocket), `CHEK1` (168/168, HQ Pocket), `CREBBP` (124/144), `AR` (94/95, Approved), `CASP3` (64/135, HQ Pocket), `KIF11` (62/62, HQ Pocket), `MTOR` (62/79, Approved), `PLK1` (59/85, HQ Pocket), `CDK7` (54/56, HQ Pocket), `EP300` (49/60, HQ Pocket), `NNMT` (29/33, HQ Ligand), `WEE1` (28/29, HQ Pocket), `CDK9` (25/28, HQ Pocket), and `POLD1` (6/6, Approved).

**Prostate-cancer (`PRAD`) data-depth finding:** While DepMap 22Q2 contains 14 prostate cell lines (17,332 genes), public `PaxDb 5.0` `9606-PROSTATE_GLAND-integrated.txt` covered only **2,036 proteins**—missing both `AR` and `BRD4` by mass-spectrometry depth—and LinkedOmics `TCGA-PRAD` exposes Firehose RSEM RNA-seq as `.cct.gz` (excluded from our `.cct` proteomics loader). Dedicated deep mCRPC absolute proteomics (e.g., iBAQ/proteomic ruler) therefore remains required to benchmark `AR–BRD4` in its native prostate indication.

### 3.6 Quantitative Therapeutic Window and 13-Organ Normal-Tissue Toxicity Audit (P3)

Expanding safety evaluation from 5 vital organs to **13 DLT-critical organs** plus **51-tissue GTEx/HPA consensus RNA-seq** immediately exposed major blind spots in our earlier rankings (Figure 6A; Table 9):

- **`S100A9`** (`UCEC` #8 in V1) reached **`30,401.1 nTPM` in bone marrow** (and High IHC), indicating severe myelosuppression liability.
- **`SFN` (14-3-3σ)**, which appeared completely clean under the original 5-organ filter (`vital5_ihc_max = 0.000`), exhibited **High IHC in `skin` (`dlt13_ihc_max = 1.000`)** and **`2,404.7 nTPM` in `esophagus`**, flagging substantial mucocutaneous toxicity risk.
- **`NNMT`** (`P2` #1 unbiased TP) exhibited **High IHC in `liver` (`1.000`)** and **`297.1 nTPM` in `liver`**.
- By contrast, benchmark nuclear receptors showed substantially lower DLT-13 RNA ceilings (**`ER`**: `dlt13_ihc_max = 0.000`, `15.8 nTPM` liver; **`AR`**: `35.8 nTPM` liver; **`TP53`**: `35.4 nTPM` skin).

| Symbol | Role | `vital5_ihc_max` | **`dlt13_ihc_max`** (Worst Organ) | **`DLT-13 Max RNA nTPM`** (Worst Organ) | All-51 Max RNA (Worst) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`S100A9`** | TP (V1) | 1.000 | **1.000** (`bone marrow`) | **30,401.1** (`bone marrow`) | 30,401.1 (`bone marrow`) |
| **`SFN`** | TP (P1/P2) | 0.000 | **1.000** (`skin`) | **2,404.7** (`esophagus`) | 2,404.7 (`esophagus`) |
| **`PCNA`** | TP (V1) | 1.000 | 1.000 (`bone marrow`) | 361.5 (`bone marrow`) | 361.5 (`bone marrow`) |
| **`PNP`** | TP (P1) | 1.000 | 1.000 (`bone marrow`) | 299.3 (`bone marrow`) | 551.4 (`epididymis`) |
| **`NNMT`** | TP (P2) | 1.000 | **1.000** (`liver`) | **297.1** (`liver`) | 297.1 (`liver`) |
| **`CDK1`** | TP (V1) | 0.667 | 0.667 (`bone marrow`) | 50.2 (`bone marrow`) | 68.9 (`thymus`) |
| **`CASP3`** | TP (P2) | 0.667 | 0.667 (`bone marrow`) | 47.5 (`duodenum`) | 47.5 (`duodenum`) |
| **`DCK`** | TP (P2) | 0.667 | 0.667 (`bone marrow`) | 41.4 (`bone marrow`) | 98.5 (`thymus`) |
| **`AR`** | TP (BM) | 0.667 | 0.667 (`kidney`) | 35.8 (`liver`) | 35.8 (`liver`) |
| **`TP53`** | TP (BM) | 0.000 | 0.667 (`esophagus`) | 35.4 (`skin`) | 44.0 (`thymus`) |
| **`ER`** | TP (BM) | **0.000** | **0.000** (`bone marrow`) | **15.8** (`liver`) | 103.7 (`endometrium`) |
| **`BRD4`** / **`PLK1`** / **`KIF11`** | EP | 0.667–1.0 | 0.667–1.0 (`b.marrow`/`heart`) | 18.2–31.9 (`skin`/`b.marrow`) | 35.3–59.1 |

**Table 9. Expanded 13-organ DLT IHC and 51-tissue GTEx/HPA consensus RNA safety audit.** Complete table including `CHEK1`, `WEE1`, `AURKA`, `CDK9`, `MTOR`, `SLC16A3`, and `TOP2A` is provided in `results/P3_DLT13_toxicity_audit.csv`.

**Mechanistic Mass-Action Therapeutic Window (`Douglass et al., 2013`):** Solving the exact three-body binding equilibrium (`[TP]_tum = 200 nM`, `[EP] = 20 nM`, `[L]_f ∈ [10⁻², 10⁴] nM`) revealed two quantitative design laws (Table 10; Figure 6B–C):

1. **Binary EP inhibitor toxicity dominates if chemistry is unoptimized:** Even at 100× TP selectivity (`TP_norm = 0.01×`), failing to weaken the EP warhead and build cooperativity (`Kd,EP = Kd,TP`, `α = 1`) collapsed **TI 10-fold** from **`162.4×` → `16.2×`**, whereas strong cooperativity and weakened EP binding (`Kd,EP/Kd,TP = 100`, `α = 30`) expanded **TI to `445.8×`** (and up to `>1,600×` at `α = 100`).
2. **Normal-organ TP expression directly erodes the window:** At fixed `Kd,EP/Kd,TP = 10`, `α = 10`, increasing `TP_norm / TP_tum` compressed **TI** from **`162.4×`** (ideal lineage `0.01×`) → **`96.0×`** (`CBFB`-like `0.05×`) → **`14.4×`** (`NNMT`-like `0.15×`) → **`4.3×`** (`SFN`-like `0.30×`), cutting the max selectivity gap from `0.771` down to `0.298`.

| Scenario | `TP_norm / TP_tum` | `Kd,EP / Kd,TP` | `α` | Peak Tumor Ternary | Hook Peak (nM) | `EC₅₀` Tumor (nM) | `TC₅₀` Normal (nM) | **TI (Fold)** | Max Selectivity Gap |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Strong Cooperativity** | 0.01× | 100 | 30 | 82.0% | 100.0 | 2.15 | 960.41 | **445.8×** | 0.743 |
| **Ideal Lineage (`AR–BRD4` model)** | 0.01× | 10 | 10 | 91.3% | 31.0 | 0.57 | 92.24 | **162.4×** | **0.771** |
| **Clean-Window (`CBFB–WEE1` model)** | 0.05× | 10 | 10 | 91.3% | 31.0 | 0.57 | 54.56 | **96.0×** | 0.644 |
| **Unoptimized (`Kd 1×, α=1`)** | 0.01× | 1 | 1 | 82.1% | 10.0 | 0.59 | 9.60 | **16.2×** | 0.537 |
| **`NNMT–KIF11` (liver/CAF proxy)** | 0.15× | 10 | 10 | 91.3% | 31.0 | 0.57 | 8.17 | **14.4×** | 0.453 |
| **`SFN–PLK1` (skin/esoph. proxy)** | 0.30× | 10 | 10 | 91.3% | 31.0 | 0.57 | 2.43 | **4.3×** | 0.298 |

**Table 10. Exact Douglass et al. (2013) mass-action Therapeutic Window metrics across six scenarios.**

**Clean-Window Re-Ranking (`DLT-13 IHC ≤ Low` + RNA Safety + `Safe-TP` + Fixed `ER` Localization):** Requiring at most `Low` IHC across *all* 13 DLT organs yielded `144–226` ultra-clean TPs and `25,776–40,680` pairs per cohort. Strikingly, **progesterone receptor (`PGR`)**—the canonical sister nuclear receptor to `ER` and `AR`—swept **#1 and #2 in both BRCA and UCEC** (`PGR–CDC7`, `PGR–PLK4`, plus `PGR–KIF18A` #3 in BRCA!), while pan-cancer RRA across all 5 CPTAC cohorts nominated **`CBFB` (core-binding factor subunit β)** and **`HPSE` (heparanase)** (Figure 6D; all `dlt13_max = 0.000`, max RNA `10.4–14.2 nTPM`—**170–231× lower** than `SFN` and **21–29× lower** than `NNMT`):

- **Top Clean-Window Pan-Cancer Consensus Pairs (5/5 CPTAC):** **`CBFB–WEE1`** (mean rank **0.011%**, max RNA `14.2 nTPM` stomach), **`CBFB–PLK1`** (`0.014%`), **`CBFB–CHEK1`** (`0.017%`), **`HPSE–WEE1`** (`0.016%`, max RNA **`10.4 nTPM`** esophagus), **`CBFB–POLE`** (`0.023%`), **`HPSE–POLE`** (`0.022%`), **`CBFB–AURKB`** (`0.031%`), **`HPSE–CDC7`** (`0.029%`), **`CBFB–CDC7`** (`0.035%`), **`CBFB–AURKA`** (`0.052%`), **`CBFB–POLD1`** (`0.049%`), and **`CBFB–CDK9`** (`0.060%`).
- *(Transparency note: `CBFB` is a bona fide non-essential nuclear transcriptional cofactor in solid tumors; by contrast, `HPSE` has dual lysosomal/extracellular/nuclear localization and requires intracellular accessibility verification prior to chemistry investment.)*

---

## 4. Discussion

This V4 study establishes a rigorous, reproducible multi-omics framework for RIPTAC target–effector pairing across five CPTAC cancer cohorts.

### 4.1 Biophysical Design Principles Validated Across Five Cohorts

Three core findings directly guide translational induced-proximity campaigns:

1. **Absolute stoichiometry is non-negotiable — and is, in fact, what carries the entire result:** Whole-organism PaxDb abundance beat CPTAC relative TMT ratios in **5/5 cohorts** because relative fold-change ratios lose molar scale information across distinct proteins. The degenerate gate-only controls added in V5 (Table 7) quantify how far this goes. Decomposing the above-chance discrimination of the unbiased Safe-TP model: the bare localization gate `G_loc` supplies `0.573–0.799`; adding the stoichiometric gate `G_stoich` adds a further **+0.135 to +0.177**; and the three weighted multi-omics terms — tumor specificity (`w_spec = 0.40`), effector essentiality (`0.30`) and dual ligandability (`0.30`) — together add only **+0.025 to +0.053** on top of both gates. The two multiplicative gates thus account for **85–92%** of the above-chance AUROC and the weighted feature sum for **8–15%**; stripped of the gates, the weighted sum alone falls to near chance in UCEC (`0.493`) and CCRCC (`0.456`). **`RIPTAC_Score` is therefore best described not as a weighted three-term multi-omics score but as a two-gate co-localization × stoichiometric-excess filter with a modest weighted re-ranking on top.** This is a stronger statement of the stoichiometry thesis than V4 made, and a weaker one about the feature weights, whose precise values matter far less than the gate definitions (see §4.2). Tumor-corrected Hybrid abundance (`A_PaxDb + log₂FC_T/NAT`) further improved biological consistency in BRCA (nearly doubling `AR–BRD4` `G_stoich` from `0.038` to `0.071`) while appropriately penalizing non-upregulated AR in UCEC.
2. **TP non-essentiality (`1 − S_ess(TP)`) resolves the "essential–essential" safety contradiction:** Without TP safety filtering, high-scoring pairs default to proliferating cell-cycle hubs (`CDK1`, `TOP2A`, `PCNA`). Adding `Safe-TP` elevated discrimination to **AUROC = 0.903–0.977 (`BH-FDR q = 0.012–0.048`)** — on `n_pos` = 3, 3, 3, 1, 1 benchmark pairs, with the caveats in §4.2, and contributing `+0.024` to `+0.027` of unbiased AUROC over Base in the proteome-wide screen and cleanly nominated non-essential **`SFN` (14-3-3σ)** paired with clinically validated effectors (`PLK1`, `CHEK1`, `WEE1`, `KIF11`, `BRD4`). Because `SFN` operates as a non-catalytic phosphoprotein scaffold, RIPTAC-mediated hijacking does not require enzymatic inhibition of `SFN` itself—though its context-dependent tumor-suppressive versus pro-survival biology and expression in normal squamous epithelia (skin, esophagus) warrant careful follow-up.
3. **Database reliability annotations and paralog buffering shape recall:** Our audit proved that **`ER–BRD4`** failed solely due to HPA subcellular reliability stringency (`ER` lacked `Enhanced`/`Supported` tagging) and **`AR–CBP`** failed solely due to single-gene DepMap buffering (`CREBBP` `S_ess = 0.050–0.065`). Next-generation pipelines should therefore combine HPA with UniProt/experimental localization fallback and incorporate **combinatorial paralog CRISPR essentiality**.

### 4.2 Limitations, Potential Confounders, and Future Directions

**V5 corrections.** Three reported quantities did not survive a systematic re-derivation of every headline validation number from the committed results (`audit/audit_claims.py`, standard-library only, executed in CI):

(i) **The `0.899–1.000` negative-control AUROC is withdrawn.** Defining negatives to include all `G_loc = 0` pairs, in a model whose score is `G_loc × G_stoich × …`, made that set identical to "pairs the scoring function already zeroed." With every negative tied at exactly `0.0`, AUROC reduces to `(n_pos scoring > 0 + 0.5 · n_pos scoring 0) / n_pos` — a head count of surviving benchmark pairs that reproduces all five published values to within `0.0008` while reading no data whatsoever. The statistic was uninformative by construction, not merely optimistic. Because the localization gate also zeroes genuinely secreted proteins, no *gated* score can discriminate against this control; the ungated feature-sum contrast replaces it (§2.6).

(ii) **The benchmark is carried by a single pair.** Across the unbiased screen `TP53–PLK1` ranks in the top `0.12–1.20%`, whereas `AR–p300` (11.3–12.1%), `AR–CBP` (13.9–15.3%), `AR–BRD4` (22.3–24.8%) and `ER–BRD4` (73.2–97.4%) never reach the top 5%. Aggregate AUROC therefore describes the recovery of one pair rather than a general pair-ranking capability — and `AR–BRD4`, the pair corresponding to the only RIPTAC in clinical trials (HLD-0915), is among the misses. With `n_pos = 1` in PDAC and LUAD, AUROC there is algebraically `1 − rank percentile` of that single pair and should be read as such.

(iii) **Ligandability alone outperforms the un-augmented model in 3/5 cohorts** (`S_lig`-only AUROC 0.748/0.746/0.749 vs. PaxDb full-model 0.733/0.706/0.717 in BRCA/UCEC/CCRCC). Since the five benchmark pairs were selected as the best-characterized induced-proximity pairs in the literature, and such proteins are by definition the most heavily liganded, ligandability is partly circular with the label. Conversely `log₂FC`-only is *below chance* in UCEC (`0.102`) and CCRCC (`0.404`) even though `S_spec` carries the heaviest weight (`0.40`) — the most heavily weighted feature anti-predicts the benchmark in some cohorts. Both observations argue that the published weights were not earned on this benchmark.

A fourth claim is true but vacuous: **AlphaFold DB covers the entire reviewed human proteome**, so "18/18 shortlisted proteins possess AlphaFold DB models" holds for any set of 18 human proteins and is not a readiness result. The companion PDB co-crystal counts are informative and are retained.

**What the V5 gate-only control does and does not rescue.** The decisive missing control — `score = G_loc` with no weighted features — has now been run (Table 7, §4.1) and the central claim survives it clearly: a bare compartment filter reaches only `0.573–0.799` while the full model reaches `0.744–0.999`, a gain of `+0.163` to `+0.209` in 5/5 cohorts. The result is *not* an artifact of `G_loc` zeroing 49–53% of the pair universe. But the same decomposition shows the gates supply 85–92% of the above-chance discrimination, which means the **published weight-sensitivity analysis cannot speak to the model's actual determinants**: `run_sens()` perturbs only `w_spec`/`w_ess`/`w_lig` by ±0.15 while holding `G_loc × G_stoich` fixed, so its near-unity Spearman `ρ` is guaranteed a priori and reflects the robustness of a 10% contribution. A genuine robustness analysis must perturb the gate definitions themselves, and we have now done so across **175 gate variants per cohort** (7 compartment-compatibility rules × 5 slopes `k` × 5 midpoints `θ`; `audit/run_gate_perturbation.py`). The result is that **AUROC and the ranking are decoupled, in both directions.** Sweeping `k` and `θ` under the published compartment rule moves AUROC by at most `0.020` (BRCA `0.730–0.750`) and never drops global Spearman `ρ` below `0.984`, yet replaces up to **92% of the top-100 pairs** — at `k = 3.0, θ = −2.0` the top-100 Jaccard overlap is `0.08` while AUROC differs from the published gate by `0.003`. Conversely, dropping the `0.6` cytosol→nucleus allowance collapses BRCA AUROC from `0.744` to `0.547` while leaving the top 100 **completely unchanged**.

The reason is structural: direct inspection shows that all **100/100** top-scoring discovery pairs in BRCA sit at `G_loc = 1.0` (exact compartment match), whereas two of the five benchmark positives — `AR–BRD4` and `AR–CBP` — sit at `G_loc = 0.6`, and `ER–BRD4` at `0.0`. **The benchmark and the discovery output therefore depend on disjoint branches of the same gate, so the benchmark cannot validate the nominations**, and the reported AUROCs are in part a measurement of how generous an arbitrary constant is. Consistent with this, the published nominations are not stable: across the grid the fraction of the RRA top 15 held within the top 0.1% falls to as little as 1/15, and in UCEC more than half of all gate variants drop the majority of them, with worst-case rank percentiles of `3.76–4.93%` against `0.005–0.07%` at the published gate.

Two incidental findings follow from the same sweep. First, **the secreted veto is costing a true positive**: removing it *raises* BRCA AUROC from `0.744` to `0.837` by rescuing `ER–BRD4`, whose spurious `Secreted` tag is the UniProt free-text false match noted above — the veto and the annotation defect compound. Second, **the V4 localization rescue lowers benchmark AUROC**: HPA `Enhanced`/`Supported` annotations alone yield BRCA `0.827` and UCEC `0.824` on a 2.5×-smaller pair universe, versus `0.744`/`0.751` for the merged source, because merging returns `ER` to the benchmark only for it to fail on that tag.

We therefore report the nominations as **hypotheses conditioned on a particular gate parameterization**, not as a stable ranking. Fixing this requires either structured subcellular-location parsing with calibrated compartment-compatibility weights learned from ternary-complex data rather than hand-set constants, or an explicitly rank-based objective evaluated on more than five positives. Both are prerequisites for V5; neither is satisfied here.

First, **benchmark sample size and lineage mismatch** remain major constraints: `PDAC` and `LUAD` contain only a single scored benchmark pair (`TP53–PLK1`), where AUROC collapses to `1 − percentile rank`; additionally, `Safe-TP` naturally favors our benchmark TPs (`AR` `+0.027`, `TP53` `+0.146`) because they are non-essential relative to proliferating background TPs like `CDK1`/`TOP2A`, so prospective experimental validation on *novel* pairs is essential. Adding a **deep prostate cancer (PRAD/mCRPC) absolute-proteomics** cohort remains a top priority because public `PaxDb 5.0` prostate gland data only covered 2,036 proteins without `AR`/`BRD4`. Second, **tumor-stroma deconvolution is critical for `NNMT`**: because NNMT is strongly elevated in *both* cancer-associated fibroblasts (CAFs) and malignant epithelial cells across solid tumors, bulk CPTAC enrichment cannot by itself separate tumor-intrinsic versus stromal stoichiometry—making single-cell/spatial proteomics mandatory before prioritizing `NNMT–KIF11` / `NNMT–AURKA` / `NNMT–CDK9`. Third, **UniProt free-text subcellular parsing** produced a false-positive `Secreted` tag on `ER (P03372)`, demonstrating that production pipelines should parse structured `subcellularLocations[].location.value` JSON fields rather than free-text comments. Fourth, **`TP53` mutation-state stratification** and **silent-binder vs. inhibitory exit-vector validation** remain necessary medicinal-chemistry gates. Finally, while **18/18** shortlisted proteins already possess AlphaFold DB models and experimental ligand-bound PDB structures, true ternary-complex cooperativity (`α`-factor) and exit-vector geometry require **Stage-3 AlphaFold3 / Rosetta / MD ternary-complex modeling** and biochemical TR-FRET/SPR validation.

---

## 5. Figures and Captions

![Figure 2 — BRCA Retrospective Validation, Extended Ablation, and Sensitivity Analysis](figures/Figure2_RIPTAC_Validation_BRCA.png)

**Figure 2 (BRCA) ([Vector PDF](figures/Figure2_RIPTAC_Validation_BRCA.pdf)). Retrospective Validation, Extended Ablation, and Weight Sensitivity in Breast Cancer.** **(A)** Score distributions (`RIPTAC_Score`, PaxDb mode) comparing all candidate pairs (*N* = 5,165) against benchmark controls (*n* = 3, *p* = 0.0774). **(B)** Full-space enrichment curve (AUROC = 0.733, AUPRC = 0.0036, EF₅% = 6.65×, EF₁₀% = 3.33×). **(C)** Seven-way ablation including `Safe-TP (1−S_ess)` (AUROC **0.920**), `Hybrid (Pax+FC)` (0.754), gate removals, and CPTAC ratio (0.585). **(D)** Benchmark rank-percentile stability across Monte Carlo weight perturbations (±0.15; reported full *ρ* = 0.9993, Top-10% *ρ* = 0.9217, AUROC = 0.733 ± 0.009 from the 200-iteration P1 sensitivity run).

![Figure 2 — UCEC Retrospective Validation, Extended Ablation, and Sensitivity Analysis](figures/Figure2_RIPTAC_Validation_UCEC.png)

**Figure 2 (UCEC) ([Vector PDF](figures/Figure2_RIPTAC_Validation_UCEC.pdf)). Retrospective Validation, Extended Ablation, and Weight Sensitivity in Endometrial Carcinoma.** **(A)** Score distributions (*N* = 5,343, *n* = 3, *p* = 0.1045). **(B)** Full-space enrichment curve (AUROC = 0.706, AUPRC = 0.0015, EF₁₀% = 3.33×). **(C)** Seven-way ablation highlighting `Safe-TP` jumping AUROC to **0.914** and EF₅% from 0.0× to **6.65×**, while removing both gates drops AUROC to **0.394**. **(D)** Weight-perturbation percentile stability (full *ρ* = 0.9993, Top-10% *ρ* = 0.9219, AUROC = 0.706 ± 0.007).

![Figure 3 — Pan-Cancer Benchmark and Consensus Novel Candidate Discovery](figures/Figure3_RIPTAC_PanCancer_Discovery.png)

**Figure 3 ([Vector PDF](figures/Figure3_RIPTAC_PanCancer_Discovery.pdf)). Baseline Pan-Cancer Benchmark and Pre-Safety Candidate Discovery.** **(A)** Cross-cancer AUROC showing PaxDb absolute abundance consistently outperforming CPTAC relative TMT ratios in 5/5 cohorts. **(B)** Multi-omics-filtered TP × EP search space (4,673–5,401 pairs). **(C)** Top 12 baseline consensus pairs (raw scores across 5/5 cohorts), illustrating high scores for `SFN` and cell-cycle hubs (`CDK1`, `TOP2A`) prior to TP safety filtering. **(D)** Stacked pre-gate sub-score decomposition of the top 10 baseline BRCA pairs.

![Figure 4 — P1 Peer-Review Upgrades: Safe-TP, Hybrid Stoichiometry, RRA Consensus, and Joint Sensitivity](figures/Figure4_RIPTAC_P1_Upgrades.png)

**Figure 4 ([Vector PDF](figures/Figure4_RIPTAC_P1_Upgrades.pdf)). P1 Methodological Upgrades: Baselines, TP Safety, RRA Consensus, and Joint Gate Sensitivity.** **(A)** Five-cohort AUROC comparing `PaxDb`, `Hybrid (Pax+FC)`, `Hybrid + Safe-TP` (all **BH-FDR < 0.05**), `CPTAC Ratio`, and single-feature baselines (`log₂FC`-only, `S_ess`-only). **(B)** BRCA baseline `RIPTAC_Score` versus TP pan-cancer Chronos dependency separating pan-essential TPs (`CDK1`, `TOP2A`, `PCNA`, orange, `≤ −0.5`) from non-essential Safe-TPs (`SFN`, teal, `> −0.5`). **(C)** Top 12 Safe-TP pan-cancer consensus pairs ranked by exact RRA across 5/5 cohorts (heatmap of per-cohort rank percentiles; lower = better; `0.0` denotes `< 0.05%`, e.g., `0.04%` for `SFN–PLK1` in CCRCC/PDAC/LUAD). **(D)** 200-iteration sensitivity comparison of weights-only versus joint 5-parameter gate perturbations across both full-space and non-zero Top-10% subsets (full *ρ* > 0.99 vs. joint Top-10% *ρ* = 0.760–0.767).

![Figure 5 — P2 Unbiased Proteome-Wide Discovery, Permutation Significance, and Stage-2 Structural Readiness](figures/Figure5_RIPTAC_P2_Unbiased_PRAD_Struct.png)

**Figure 5 ([Vector PDF](figures/Figure5_RIPTAC_P2_Unbiased_PRAD_Struct.pdf)). P2 Unbiased Proteome-Wide Discovery (1.47M Pairs), Negative-Control Separation, and Stage-2 Structural Readiness.** **(A)** Unbiased Pharos `Tclin`/`Tchem` AUROC across all five CPTAC cohorts (`257,661–333,070` pairs per cohort; `n_pos = 5` in BRCA/UCEC, `4` in CCRCC, `1` in PDAC/LUAD) showing Base, Safe-TP, Hybrid+Safe-TP, and the V5 degenerate gate-only controls (bare `G_loc` `0.573–0.799`; `G_loc·G_stoich` `0.708–0.947`) — the V4 negative-control series (`0.899–1.000`) is withdrawn as an arithmetic identity (§2.6, §4.2) — annotated with 1,000× empirical permutation *p*-values (*p* < 0.05 in **5/5 cohorts**: `*p < 0.05`, `**p < 0.01`). **(B)** Log-scale unbiased rank percentiles of benchmark pairs out of 258k–333k pairs under Safe-TP (`TP53–PLK1`: **0.12%** LUAD, **0.13%** BRCA, **0.67%** PDAC, **0.94%** CCRCC, **1.20%** UCEC; `AR–p300`: 11.3%–12.1%; `AR–CBP`: 13.9%–15.3%). **(C)** Top 12 unbiased Safe-TP pan-cancer RRA consensus pairs (`0.00%–0.12%` heatmap scale), revealing **`NNMT`** (`NNMT–KIF11`, mean **0.012%**) alongside **`SFN`** and **`CASP3–KIF11`**. **(D)** Stage-2 RCSB PDB ligand-bound/total structure counts (log₁₀) and Open Targets small-molecule tractability flags (`★` Approved Drug, `●` High-Quality Ligand) across the top 12 structurally characterized proteins.

![Figure 6 — P3 Therapeutic Window, 13-Organ DLT Toxicity Audit, and Clean-Window Consensus](figures/Figure6_RIPTAC_P3_Therapeutic_Window.png)

**Figure 6 ([Vector PDF](figures/Figure6_RIPTAC_P3_Therapeutic_Window.pdf)). P3 Quantitative Therapeutic Window, 13-Organ DLT Toxicity Audit, and Clean-Window Discovery.** **(A)** Maximum GTEx/HPA consensus RNA exposure (`log₁₀(nTPM + 1)`) across the 13 DLT-critical normal organs, exposing severe liabilities in `S100A9` (`30,401 nTPM`, bone marrow), `SFN` (`2,405 nTPM`, esophagus; High IHC in skin), and `NNMT` (`297 nTPM`, liver) versus cleaner nuclear receptors (`AR`, `ER`). **(B)** Exact Douglass et al. (2013) three-body mass-action dose–response curves showing Hook Effect, binary EP occupancy toxicity, and Therapeutic Index (`TI = TC₅₀/EC₅₀`) collapse from `162×` (ideal `0.01×`) → `96×` (`CBFB`-like `0.05×`) → `16.2×` (unoptimized `Kd 1×/α=1`) → `14.4×` (`NNMT`-like `0.15×`) → `4.3×` (`SFN`-like `0.30×`). **(C)** Medicinal-chemistry phase diagram of `log₁₀(TI)` across binary affinity ratio (`Kd,EP/Kd,TP`) and ternary cooperativity (`α`) at 100× TP selectivity (`0.00` denotes regimes failing to achieve 50% tumor ternary occupancy). **(D)** Top 12 Clean-Window pan-cancer RRA consensus pairs (`DLT-13 IHC ≤ Low` + RNA safety + `Safe-TP`), dominated by **`CBFB`** (`CBFB–WEE1`, `CBFB–PLK1`, `CBFB–CHEK1`) and **`HPSE`**.

---

## 6. Data and Code Availability

All code, notebooks, scripts, high-resolution figures (300 DPI PNG and vector PDF), V1/P1/P2/P3 result CSVs and JSONs, and submission packages (PDF, Word, and Overleaf LaTeX) are publicly available at **[https://github.com/yangsong0626/riptac-discovery-pipeline](https://github.com/yangsong0626/riptac-discovery-pipeline)**:

- **Notebook & Scripts:** [`notebooks/RIPTAC_Discovery_Pipeline_Fixed.ipynb`](notebooks/RIPTAC_Discovery_Pipeline_Fixed.ipynb), [`scripts/run_p2_upgrades.py`](scripts/run_p2_upgrades.py), [`scripts/run_p3_therapeutic_window.py`](scripts/run_p3_therapeutic_window.py)
- **Figures:** `figures/Figure1_RIPTAC_Pipeline.{png,pdf}`, `figures/Figure2_RIPTAC_Validation_{BRCA,UCEC}.{png,pdf}`, `figures/Figure3_RIPTAC_PanCancer_Discovery.{png,pdf}`, `figures/Figure4_RIPTAC_P1_Upgrades.{png,pdf}`, `figures/Figure5_RIPTAC_P2_Unbiased_PRAD_Struct.{png,pdf}`, `figures/Figure6_RIPTAC_P3_Therapeutic_Window.{png,pdf}`
- **Results:** `results/Top100_RIPTAC_*.csv`, `results/PanCancer_Consensus_Top15.csv`, `results/P1_*.csv`, `results/P2_Unbiased_RRA_SafeTP_Top15.csv`, `results/P2_structural_readiness.csv`, `results/P3_DLT13_toxicity_audit.csv`, `results/P3_therapeutic_window_model.csv`, `results/P3_CleanWindow_RRA_Top15.csv`, `results/riptac_results_summary.json`, `results/riptac_p1_summary.json`, `results/riptac_p2_summary.json`, and `results/riptac_p3_summary.json`
- **Manuscript & Submission Packages:** `submission/pdf/RIPTAC_Manuscript_V4.pdf`, `submission/word/RIPTAC_Manuscript_V4.docx`, `submission/word/Cover_Letter.docx`, and `submission/RIPTAC_LaTeX_Overleaf_Submission.zip`

All underlying source datasets are publicly accessible from UniProtKB/Swiss-Prot, Human Protein Atlas (v24+), PaxDb 5.0, NCI Proteomic Data Commons (`PDC000120`), LinkedOmics (`CPTAC-LUAD`, `PDAC`, `CCRCC`, `UCEC`), Bioconductor ExperimentHub (`EH7554`/`EH7558`, DepMap 22Q2), ChEMBL REST API, Pharos GraphQL, Open Targets Platform, RCSB PDB, and AlphaFold DB.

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
10. Dempster, J. M., Boyle, I., Vazquez, F., Root, D. E., Boehm, J. S., Hahn, W. C., Tsherniak, A., & McFarland, J. M. (2021). Chronos: a cell population dynamics model of CRISPR experiments that improves inference of gene fitness effects. *Genome Biology*, 22, 343. https://doi.org/10.1186/s13059-021-02540-7
11. Zdrazil, B., Felix, E., Hunter, F., Manners, E. J., Blackshaw, J., Corbett, S., ... & Leach, A. R. (2024). The ChEMBL Database in 2023: a drug discovery platform spanning multiple bioactivity data types and time periods. *Nucleic Acids Research*, 52(D1), D1180–D1192. https://doi.org/10.1093/nar/gkad1004
12. Vasaikar, S. V., Straub, P., Wang, J., & Zhang, B. (2018). LinkedOmics: analyzing multi-omics data within and across 32 cancer types. *Nucleic Acids Research*, 46(D1), D956–D963.
13. UniProt Consortium. (2023). UniProt: the Universal Protein Knowledgebase in 2023. *Nucleic Acids Research*, 51(D1), D523–D531.
14. Kolde, R., Laur, S., Adler, P., & Vilo, J. (2012). Robust rank aggregation for gene list integration and meta-analysis. *Bioinformatics*, 28(4), 573–580. https://doi.org/10.1093/bioinformatics/btr709
15. Kelleher, K. J., Sheils, T. K., Mathias, S. L., Yang, J. J., Metzger, V. T., Siramshetty, V. B., ... & Oprea, T. I. (2023). Pharos 2023: an integrated resource for the understudied human proteome. *Nucleic Acids Research*, 51(D1), D1405–D1416.
16. Ochoa, D., Hercules, A., Carmona, M., Suveges, D., Baker, J., Malangone, C., ... & McDonagh, E. M. (2023). The next-generation Open Targets Platform: reimagined, redesigned, rebuilt. *Nucleic Acids Research*, 51(D1), D1353–D1359.
17. Burley, S. K., Bhikadiya, C., Bi, C., Bittrich, S., Chao, H., Chen, L., ... & Zardecki, C. (2023). RCSB Protein Data Bank (RCSB.org): delivery of experimentally-determined PDB structures alongside one million computed structure models of proteins from artificial intelligence/machine learning. *Nucleic Acids Research*, 51(D1), D488–D508.
18. Varadi, M., Bertoni, D., Magana, P., Paramval, U., Pidruchna, I., Radhakrishnan, M., ... & Velankar, S. (2024). AlphaFold Protein Structure Database in 2024: providing structure coverage for over 214 million protein sequences. *Nucleic Acids Research*, 52(D1), D368–D375. https://doi.org/10.1093/nar/gkad1011
19. Douglass, E. F., Jr., Miller, C. J., Sparer, G., Shapiro, H., & Spiegel, D. A. (2013). A comprehensive mathematical model for three-body binding equilibria. *Journal of the American Chemical Society*, 135(16), 6092–6099. https://doi.org/10.1021/ja311795d
