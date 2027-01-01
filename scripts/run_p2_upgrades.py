import os, re, gc, json, time, zipfile, requests
import numpy as np
import pandas as pd
import pyreadr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import mannwhitneyu, beta as beta_dist
from sklearn.metrics import roc_auc_score

# Override with RIPTAC_WORK_DIR so this runs outside one specific Colab account.
WORK_DIR = os.environ.get("RIPTAC_WORK_DIR", "/content/drive/MyDrive/RIPTAC_Data")
t0 = time.time()
ua = {"User-Agent": "Mozilla/5.0"}
log_lines = []

def log(msg):
    print(msg, flush=True)
    log_lines.append(str(msg))

# 1. Load cached harmonized data
up_df = pd.read_csv(os.path.join(WORK_DIR, "uniprot_human_reviewed.tsv.gz"), sep="\t", dtype=str).fillna("")
sym_to_up, entrez_to_up, up_to_sym = {}, {}, {}
for _, r in up_df.iterrows():
    uid = r["Entry"].strip()
    sym = r["Gene Names (primary)"].strip().upper()
    if sym:
        sym_to_up.setdefault(sym, uid)
        up_to_sym[uid] = sym
    for g in r.get("GeneID", "").split(";"):
        if g.strip():
            entrez_to_up.setdefault(g.strip(), uid)

df_hpa_sub = pd.read_csv(os.path.join(WORK_DIR, "subcellular_location.tsv"), sep="\t")
df_hpa_sub["uniprot_id"] = df_hpa_sub["Gene name"].astype(str).str.upper().str.strip().map(sym_to_up)
df_hpa_sub = df_hpa_sub.dropna(subset=["uniprot_id"]).copy()
up_to_ensg = dict(zip(df_hpa_sub["uniprot_id"], df_hpa_sub["Gene"].astype(str)))

df_hpa_norm = pd.read_csv(os.path.join(WORK_DIR, "normal_ihc_data.tsv"), sep="\t")
df_hpa_norm["uniprot_id"] = df_hpa_norm["Gene name"].astype(str).str.upper().str.strip().map(sym_to_up)
df_hpa_norm = df_hpa_norm.dropna(subset=["uniprot_id"]).copy()

df_pax = pd.read_csv(os.path.join(WORK_DIR, "paxdb_uniprot_ppm.csv"))
dep_tbl = pd.read_csv(os.path.join(WORK_DIR, "depmap_5cohorts.csv"))
chembl_cache = pd.read_csv(os.path.join(WORK_DIR, "chembl_pchembl_cache.csv")).dropna(subset=["pchembl_value"])
chembl_p_map = dict(zip(chembl_cache["uniprot_id"], chembl_cache["pchembl_value"]))

# 2. P2.3a Fetch UniProt reviewed subcellular location fallback (rescues ER P03372!)
up_sub_path = os.path.join(WORK_DIR, "uniprot_subcellular.tsv.gz")
if not os.path.exists(up_sub_path):
    r = requests.get(
        "https://rest.uniprot.org/uniprotkb/stream?compressed=true&fields=accession,cc_subcellular_location"
        "&format=tsv&query=(organism_id:9606)+AND+(reviewed:true)", timeout=90
    )
    r.raise_for_status()
    with open(up_sub_path, "wb") as f:
        f.write(r.content)
up_sub_df = pd.read_csv(up_sub_path, sep="\t", dtype=str).fillna("")

def cls_text(txt):
    t = str(txt).lower()
    cs = set()
    if any(k in t for k in ["nucleoplasm", "nucleus", "nucleoli", "nuclear", "chromatin"]):
        cs.add("Nucleus")
    if any(k in t for k in ["cytosol", "cytoplasm"]):
        cs.add("Cytosol")
    if any(k in t for k in ["secreted", "extracellular"]):
        cs.add("Secreted")
    if not cs:
        cs.add("Membrane_Other")
    return cs

hpa_enh = df_hpa_sub[df_hpa_sub["Reliability"].isin({"Enhanced", "Supported"})].copy()
hpa_enh["comp"] = [cls_text(f"{m};{a}") for m, a in zip(hpa_enh["Main location"], hpa_enh["Additional location"])]
loc_hpa = dict(zip(hpa_enh["uniprot_id"], hpa_enh["comp"]))

loc_uni = {}
for _, r in up_sub_df.iterrows():
    txt = r.iloc[1] if len(r) > 1 else ""
    if txt.strip():
        loc_uni[r["Entry"].strip()] = cls_text(txt)

loc_rescued = dict(loc_uni)
loc_rescued.update(loc_hpa)
log(f"[{time.time()-t0:.1f}s] Subcellular loc: HPA_EnhSupp={len(loc_hpa)}, UniProt={len(loc_uni)}, Merged={len(loc_rescued)} | ER(P03372)={loc_rescued.get('P03372')}")

# 3. P2.2 Unbiased Proteome-Wide Ligandability via Pharos GraphQL (ALL Tclin & Tchem!)
pharos_cache = os.path.join(WORK_DIR, "pharos_tclin_tchem.csv")
if not os.path.exists(pharos_cache):
    ph_rows = []
    for tdl_val in ["Tclin", "Tchem"]:
        skip = 0
        while True:
            q = (
                '{ targets(filter: { facets: [{ facet: "Target Development Level", values: ["' + tdl_val + '"] }] }) {'
                f' count targets(top: 100, skip: {skip}) {{ uniprot sym tdl ligandCounts {{ name value }} }} }} }}'
            )
            r = requests.post("https://pharos-api.ncats.io/graphql", json={"query": q}, timeout=45)
            data = r.json().get("data", {}).get("targets", {})
            batch = data.get("targets", [])
            if not batch:
                break
            for t in batch:
                lc = {x["name"]: x["value"] for x in (t.get("ligandCounts") or [])}
                ph_rows.append({
                    "uniprot_id": t["uniprot"], "sym": t["sym"], "tdl": t["tdl"],
                    "ligand_count": int(lc.get("ligand", 0)), "drug_count": int(lc.get("drug", 0)),
                })
            skip += len(batch)
            if skip >= int(data.get("count", 0)) or skip >= 4000:
                break
        log(f"  Pharos {tdl_val}: cumulative rows = {len(ph_rows)}")
    df_pharos = pd.DataFrame(ph_rows).drop_duplicates("uniprot_id")
    df_pharos.to_csv(pharos_cache, index=False)
else:
    df_pharos = pd.read_csv(pharos_cache)

def calc_l_pharos(row):
    if row["tdl"] == "Tclin":
        return float(np.clip(0.85 + 0.15 * np.log10(row["drug_count"] + 1) / 1.5, 0.85, 1.0))
    return float(np.clip(0.45 + 0.40 * np.log10(row["ligand_count"] + 1) / 3.0, 0.45, 0.85))

df_pharos["L_pharos"] = df_pharos.apply(calc_l_pharos, axis=1)
df_pharos["L_ch"] = df_pharos["uniprot_id"].map(
    lambda u: float(np.clip((chembl_p_map[u] - 5.0) / 4.0, 0.0, 1.0)) if u in chembl_p_map else np.nan
)
df_pharos["L_score"] = df_pharos["L_ch"].fillna(df_pharos["L_pharos"])
extra_ch = [
    {
        "uniprot_id": u, "sym": up_to_sym.get(u, ""), "tdl": "ChEMBL",
        "ligand_count": 1, "drug_count": 0, "L_pharos": np.nan,
        "L_ch": float(np.clip((v - 5.0) / 4.0, 0, 1)), "L_score": float(np.clip((v - 5.0) / 4.0, 0, 1)),
    }
    for u, v in chembl_p_map.items() if u not in set(df_pharos["uniprot_id"])
]
if extra_ch:
    df_pharos = pd.concat([df_pharos, pd.DataFrame(extra_ch)], ignore_index=True)
df_pharos = df_pharos[df_pharos["uniprot_id"].isin(set(up_to_sym.keys()))].copy()
log(f"[{time.time()-t0:.1f}s] Unbiased ligandable proteome: {len(df_pharos)} reviewed (Tclin={int((df_pharos['tdl']=='Tclin').sum())}, Tchem={int((df_pharos['tdl']=='Tchem').sum())})")

# 4. P2.1 Prostate Cancer (PRAD): DepMap 14 prostate lines + PaxDb tissue-specific + TCGA-PRAD
depmap_prad_cache = os.path.join(WORK_DIR, "depmap_prad.csv")
if not os.path.exists(depmap_prad_cache):
    m_df = list(pyreadr.read_r(os.path.join(WORK_DIR, "metadata_22Q2.rda")).values())[0]
    c_df = list(pyreadr.read_r(os.path.join(WORK_DIR, "crispr_22Q2.rda")).values())[0]
    c_df["entrez_str"] = c_df["entrez_id"].dropna().astype(int).astype(str)
    c_df["uniprot_id"] = c_df["entrez_str"].map(entrez_to_up).fillna(c_df["gene_name"].astype(str).str.upper().map(sym_to_up))
    prad_ids = set(m_df[m_df["lineage"].astype(str).str.lower().str.contains("prostat")]["depmap_id"])
    pdep = (
        c_df[c_df["depmap_id"].isin(prad_ids)]
        .dropna(subset=["uniprot_id", "dependency"])
        .groupby("uniprot_id")["dependency"].median()
        .rename("chronos_PRAD").reset_index()
    )
    pdep.to_csv(depmap_prad_cache, index=False)
    del c_df, m_df
    gc.collect()
else:
    pdep = pd.read_csv(depmap_prad_cache)
dep_tbl = dep_tbl.merge(pdep, on="uniprot_id", how="left")
dep_tbl["chronos_PRAD"] = dep_tbl["chronos_PRAD"].fillna(dep_tbl["chronos_pan"])
log(f"[{time.time()-t0:.1f}s] DepMap PRAD added: non-null={int(pdep['chronos_PRAD'].notna().sum())}")

# PaxDb 5.0 prostate tissue dataset
pax_dir_html = requests.get("https://pax-db.org/downloads/5.0/datasets/9606/", headers=ua, timeout=20).text
prostate_files = sorted(set(re.findall(r'href="(9606-PROSTATE[^"]*\.txt)"', pax_dir_html, flags=re.I)))
log(f"PaxDb 5.0 prostate files: {prostate_files}")
pax_prostate_df = None
if prostate_files:
    pf_pick = [f for f in prostate_files if "integrated" in f.lower()] or prostate_files
    pf_dest = os.path.join(WORK_DIR, pf_pick[0])
    if not os.path.exists(pf_dest):
        rr = requests.get(f"https://pax-db.org/downloads/5.0/datasets/9606/{pf_pick[0]}", headers=ua, timeout=30)
        rr.raise_for_status()
        open(pf_dest, "wb").write(rr.content)
    pr_cache = os.path.join(WORK_DIR, "paxdb_prostate_uniprot.csv")
    if not os.path.exists(pr_cache):
        pr_raw = pd.read_csv(pf_dest, sep="\t", comment="#", names=["string_id", "ppm"])
        pr_raw["ensp"] = pr_raw["string_id"].str.replace("9606.", "", regex=False).str.strip()
        en_list = sorted(pr_raw["ensp"].dropna().unique())
        ensp_to_up = {}
        for i in range(0, len(en_list), 5000):
            batch = en_list[i:i+5000]
            rr = requests.post("https://rest.uniprot.org/idmapping/run", data={"from": "Ensembl_Protein", "to": "UniProtKB-Swiss-Prot", "ids": ",".join(batch)}, timeout=60)
            job = rr.json()["jobId"]
            for _ in range(30):
                st = requests.get(f"https://rest.uniprot.org/idmapping/status/{job}", timeout=30).json()
                if "results" in st or "failedIds" in st:
                    break
                time.sleep(2)
            res = requests.get(f"https://rest.uniprot.org/idmapping/stream/{job}?format=json&size=5000", timeout=60).json()
            for item in res.get("results", []):
                frm = item["from"].split(".")[0]
                to = item["to"]["primaryAccession"] if isinstance(item["to"], dict) else item["to"]
                if to in up_to_sym:
                    ensp_to_up.setdefault(frm, to)
        pr_raw["uniprot_id"] = pr_raw["ensp"].map(ensp_to_up)
        pax_prostate_df = pr_raw.dropna(subset=["uniprot_id"]).groupby("uniprot_id", as_index=False)["ppm"].median()
        pax_prostate_df["log2_paxdb_ppm"] = np.log2(pax_prostate_df["ppm"] + 1.0)
        pax_prostate_df.to_csv(pr_cache, index=False)
    else:
        pax_prostate_df = pd.read_csv(pr_cache)
    ar_ppm = pax_prostate_df.loc[pax_prostate_df["uniprot_id"] == "P10275", "ppm"].values
    br_ppm = pax_prostate_df.loc[pax_prostate_df["uniprot_id"] == "O60885", "ppm"].values
    log(f"PaxDb PROSTATE mapped: {len(pax_prostate_df)} | AR_ppm={ar_ppm} | BRD4_ppm={br_ppm}")

# LinkedOmics TCGA-PRAD RNA-seq (explicitly labeled transcriptome-calibrated)
prad_html = requests.get("https://www.linkedomics.org/data_download/TCGA-PRAD/", headers=ua, timeout=20).text
prad_links = re.findall(r'href="([^"]+)"', prad_html)
log(f"TCGA-PRAD links: {[l for l in prad_links if any(k in l.lower() for k in ['rnaseq', 'rppa', 'proteom'])][:8]}")

prad_csv = os.path.join(WORK_DIR, "tcga_PRAD_harmonized.csv")
prad_df = None
if os.path.exists(prad_csv):
    prad_df = pd.read_csv(prad_csv)
else:
    rseq_links = [l for l in prad_links if "rnaseq_hiseq" in l.lower() and "gene" in l.lower() and ".cct" in l.lower()]
    if rseq_links:
        rl = rseq_links[0]
        rurl = rl if rl.startswith("http") else f"https://www.linkedomics.org/data_download/TCGA-PRAD/{rl.lstrip('./')}"
        rdest = os.path.join(WORK_DIR, "TCGA_PRAD_RNAseq.cct")
        if not os.path.exists(rdest):
            rr = requests.get(rurl, headers=ua, timeout=120)
            rr.raise_for_status()
            open(rdest, "wb").write(rr.content)
        rdf = pd.read_csv(rdest, sep="\t", index_col=0).apply(pd.to_numeric, errors="coerce")
        t_cols = [c for c in rdf.columns if re.search(r"[-.]01($|[-.])", str(c))]
        n_cols = [c for c in rdf.columns if re.search(r"[-.]11($|[-.])", str(c))]
        log(f"TCGA-PRAD RNAseq shape={rdf.shape}, T_cols={len(t_cols)}, N_cols={len(n_cols)}")
        if len(t_cols) >= 5 and len(n_cols) >= 5:
            if rdf.max().max() < 30:
                tm, nm = rdf[t_cols].median(axis=1), rdf[n_cols].median(axis=1)
            else:
                tm = np.log2(rdf[t_cols].median(axis=1).clip(lower=0) + 1.0)
                nm = np.log2(rdf[n_cols].median(axis=1).clip(lower=0) + 1.0)
            prad_df = pd.DataFrame({
                "symbol": rdf.index.astype(str),
                "tumor_abundance": tm.values, "normal_abundance": nm.values,
                "log2fc_tumor_vs_nat": (tm - nm).values,
            }).dropna()
            prad_df["uniprot_id"] = prad_df["symbol"].str.upper().str.strip().map(sym_to_up)
            prad_df = prad_df.dropna(subset=["uniprot_id"]).groupby("uniprot_id", as_index=False)[["tumor_abundance", "normal_abundance", "log2fc_tumor_vs_nat"]].median()
            prad_df.to_csv(prad_csv, index=False)
            log(f"PRAD harmonized: {len(prad_df)} | AR log2FC={prad_df.loc[prad_df['uniprot_id']=='P10275','log2fc_tumor_vs_nat'].values}")

# 5. Load all 5 CPTAC cohorts + PRAD & HPA vital penalty
cptac_names = ["BRCA", "UCEC", "CCRCC", "PDAC", "LUAD"]
cohort_dfs = {c: pd.read_csv(os.path.join(WORK_DIR, f"cptac_{c}_harmonized.csv")) for c in cptac_names}
if prad_df is not None:
    cohort_dfs["PRAD"] = prad_df
all_cnames = list(cohort_dfs.keys())

vital_organs = ["bone marrow", "heart muscle", "liver", "kidney", "cerebral cortex"]
ihc_map = {"Not detected": 0.0, "Low": 1.0, "Medium": 2.0, "High": 3.0}
hpa_v = df_hpa_norm[df_hpa_norm["Tissue"].astype(str).str.lower().str.strip().isin(vital_organs)].copy()
hpa_v["Tissue_lower"] = hpa_v["Tissue"].astype(str).str.lower().str.strip()
hpa_v["ihc_score"] = hpa_v["Level"].map(ihc_map).fillna(0.0) / 3.0
per_organ = hpa_v.groupby(["uniprot_id", "Tissue_lower"])["ihc_score"].max()
vital_pen = per_organ.groupby("uniprot_id").sum().div(len(vital_organs)).rename("vital_ihc_penalty").reset_index()
vital_max = per_organ.groupby("uniprot_id").max().rename("vital_ihc_max").reset_index()

KNOWN_POSITIVE_PAIRS = [("P10275", "O60885"), ("P03372", "O60885"), ("P10275", "Q92793"), ("P10275", "Q09472"), ("P04637", "P53350")]
PAIR_LABELS = {("P10275", "O60885"): "AR–BRD4", ("P03372", "O60885"): "ER–BRD4", ("P10275", "Q92793"): "AR–CBP", ("P10275", "Q09472"): "AR–p300", ("P04637", "P53350"): "p53–PLK1"}
NEG_SECRETED_TPS = {"P02768", "P02787", "P02751", "P04114", "P00738", "P02679", "P01009", "P48061", "P01024", "P02765", "P02790", "P01023"}

def score_unbiased(cname, abund_df, loc_map, use_hybrid=False):
    dfc = cohort_dfs[cname].copy()
    tp = dfc.merge(vital_pen, on="uniprot_id", how="left").merge(vital_max, on="uniprot_id", how="left")
    tp["vital_ihc_penalty"] = tp["vital_ihc_penalty"].fillna(0.0)
    tp["vital_ihc_max"] = tp["vital_ihc_max"].fillna(0.0)
    tp["S_spec"] = np.clip(tp["log2fc_tumor_vs_nat"] / 3.0, 0.0, 1.0) * (1.0 - tp["vital_ihc_penalty"])
    tp = tp.merge(dep_tbl[["uniprot_id", "chronos_pan"]].rename(columns={"chronos_pan": "TP_chronos_pan"}), on="uniprot_id", how="left")
    tp["TP_chronos_pan"] = tp["TP_chronos_pan"].fillna(0.0)
    tp["TP_S_ess"] = 1.0 / (1.0 + np.exp(4.0 * (tp["TP_chronos_pan"] + 0.75)))
    tp = tp.merge(abund_df[["uniprot_id", "log2_paxdb_ppm"]], on="uniprot_id")
    tp["ab"] = tp["log2_paxdb_ppm"] + (tp["log2fc_tumor_vs_nat"] if use_hybrid else 0.0)
    tp = tp.merge(df_pharos[["uniprot_id", "L_score", "tdl"]], on="uniprot_id")
    tp = tp[tp["uniprot_id"].isin(loc_map)].copy()
    bm_tps = {"P10275", "P03372", "P04637"} | NEG_SECRETED_TPS
    bm_eps = {"O60885", "Q92793", "Q09472", "P53350"}
    tp = tp[(tp["L_score"] >= 0.45) | (tp["uniprot_id"].isin(bm_tps))].copy()

    ep = dep_tbl[["uniprot_id", "chronos_pan", f"chronos_{cname}"]].copy()
    ep["chronos_eff"] = 0.5 * ep["chronos_pan"] + 0.5 * ep[f"chronos_{cname}"]
    ep["S_ess"] = 1.0 / (1.0 + np.exp(4.0 * (ep["chronos_eff"] + 0.75)))
    ep = ep.merge(abund_df[["uniprot_id", "log2_paxdb_ppm"]], on="uniprot_id")
    ep = ep.merge(dfc[["uniprot_id", "log2fc_tumor_vs_nat"]].rename(columns={"log2fc_tumor_vs_nat": "ep_fc"}), on="uniprot_id", how="left")
    ep["ab"] = ep["log2_paxdb_ppm"] + (ep["ep_fc"].fillna(0.0) if use_hybrid else 0.0)
    ep = ep.merge(df_pharos[["uniprot_id", "L_score"]], on="uniprot_id")
    ep = ep[ep["uniprot_id"].isin(loc_map)].copy()
    ep = ep[((ep["L_score"] >= 0.45) & (ep["S_ess"] >= 0.25)) | (ep["uniprot_id"].isin(bm_eps))].copy()

    tp = tp.reset_index(drop=True)
    ep = ep.reset_index(drop=True)
    n_tp, n_ep = len(tp), len(ep)
    tp_idx = np.repeat(np.arange(n_tp), n_ep)
    ep_idx = np.tile(np.arange(n_ep), n_tp)
    keep = tp["uniprot_id"].values[tp_idx] != ep["uniprot_id"].values[ep_idx]
    tp_idx, ep_idx = tp_idx[keep], ep_idx[keep]

    tp_locs = [loc_map[u] for u in tp["uniprot_id"].values]
    ep_locs = [loc_map[u] for u in ep["uniprot_id"].values]
    M = np.zeros((n_tp, n_ep), dtype=np.float32)
    for i, tl in enumerate(tp_locs):
        if "Secreted" in tl:
            continue
        t_nuc = "Nucleus" in tl
        t_cyt = "Cytosol" in tl
        for j, el in enumerate(ep_locs):
            if "Secreted" in el:
                continue
            if (t_nuc and ("Nucleus" in el)) or (t_cyt and ("Cytosol" in el)):
                M[i, j] = 1.0
            elif t_cyt and ("Nucleus" in el):
                M[i, j] = 0.6

    G_loc = M[tp_idx, ep_idx]
    log2_r = tp["ab"].values[tp_idx] - ep["ab"].values[ep_idx]
    G_st = 1.0 / (1.0 + np.exp(-1.5 * log2_r))
    S_lig = np.sqrt(tp["L_score"].values[tp_idx] * ep["L_score"].values[ep_idx])
    wsum = 0.40 * tp["S_spec"].values[tp_idx] + 0.30 * ep["S_ess"].values[ep_idx] + 0.30 * S_lig
    score_base = G_loc * G_st * wsum
    score_safe = score_base * (1.0 - tp["TP_S_ess"].values[tp_idx])
    return pd.DataFrame({
        "TP_uniprot_id": tp["uniprot_id"].values[tp_idx],
        "EP_uniprot_id": ep["uniprot_id"].values[ep_idx],
        "TP_symbol": [up_to_sym.get(u, u) for u in tp["uniprot_id"].values[tp_idx]],
        "EP_symbol": [up_to_sym.get(u, u) for u in ep["uniprot_id"].values[ep_idx]],
        "G_loc": G_loc, "G_stoich": G_st, "log2_stoich_ratio": log2_r,
        # Ungated weighted sum, kept so that gate-free controls can be evaluated.
        "wsum_ungated": wsum,
        "TP_chronos_pan": tp["TP_chronos_pan"].values[tp_idx],
        "TP_vital_ihc_max": tp["vital_ihc_max"].values[tp_idx],
        "TP_S_spec": tp["S_spec"].values[tp_idx],
        "EP_S_ess": ep["S_ess"].values[ep_idx],
        "S_lig": S_lig,
        "RIPTAC_Score": score_base,
        "RIPTAC_Score_Safe": score_safe,
    })

# 6. Run Unbiased Proteome-Wide Benchmark Across ALL Cohorts + 1000x Permutation Null + Negatives
p2_summary = {"pharos_total": int(len(df_pharos)), "cohorts": {}, "prad_tissue_stoich": [], "neg_control_auroc": {}}
rra_inputs = []
rng = np.random.default_rng(42)
pset = set(KNOWN_POSITIVE_PAIRS)

def eval_with_perm(scores, y_arr):
    auc = float(roc_auc_score(y_arr, scores))
    pos_mean = float(scores[y_arr == 1].mean())
    _, mwp = mannwhitneyu(scores[y_arr == 1], scores[y_arr == 0], alternative="greater")
    n_tot = len(scores)
    np_ = int(y_arr.sum())
    ge = 0
    for _ in range(1000):
        ri = rng.choice(n_tot, size=np_, replace=False)
        if scores[ri].mean() >= pos_mean:
            ge += 1
    return {"N_total": n_tot, "N_pos": np_, "AUROC": auc, "MannWhitney_p": float(mwp), "perm_p_1000": float((ge + 1) / 1001)}

for cname in all_cnames:
    df_b = score_unbiased(cname, df_pax, loc_rescued, use_hybrid=False)
    df_h = score_unbiased(cname, df_pax, loc_rescued, use_hybrid=True)
    y = np.array([1 if (t, e) in pset else 0 for t, e in zip(df_b["TP_uniprot_id"], df_b["EP_uniprot_id"])])
    m_base = eval_with_perm(df_b["RIPTAC_Score"].values, y)
    m_safe = eval_with_perm(df_b["RIPTAC_Score_Safe"].values, y)
    m_hybsafe = eval_with_perm(df_h["RIPTAC_Score_Safe"].values, y)

    # --- Negative controls -------------------------------------------------
    # V4 BUG (corrected here): the negative set was
    #     is_neg = TP in NEG_SECRETED_TPS | (G_loc == 0.0)
    # Because score = G_loc * ... , every G_loc == 0 pair scores exactly 0.0, so
    # that second clause defined negatives as "pairs my own gate already zeroed"
    # and then credited the model for ranking them last. It made the reported
    # AUROC an arithmetic identity -- see audit/audit_claims.py CHECK 1, which
    # reproduces the published 0.899-1.000 to within 0.0008 using no data at all.
    #
    # Negatives are now the curated secreted plasma proteins only. Note that the
    # localization gate zeroes those too (the scoring loop skips any "Secreted"
    # TP), so the GATED score still cannot be informative against them. The
    # honest test is whether the weighted feature terms separate secreted
    # negatives BEFORE the gate is applied; that is reported as
    # AUROC_vs_NegCtrl_ungated and is the number to cite.
    is_neg = df_b["TP_uniprot_id"].isin(NEG_SECRETED_TPS).values
    mask_bn = (y == 1) | is_neg
    neg_auc = 0.0
    if mask_bn.sum() > int(y.sum()) and is_neg.sum() > 0:
        gated = df_b["RIPTAC_Score_Safe"].values
        ungated = df_b["wsum_ungated"].values
        neg_auc = float(roc_auc_score(y[mask_bn], ungated[mask_bn]))
        p2_summary["neg_control_auroc"][cname] = {
            # Informative: gate removed, so the features must do the work.
            "AUROC_vs_NegCtrl_ungated": neg_auc,
            # Retained only for comparison with V4; degenerate by construction.
            "AUROC_vs_NegCtrl_gated_DEGENERATE": float(roc_auc_score(y[mask_bn], gated[mask_bn])),
            "N_neg": int(is_neg.sum()), "N_pos": int(y.sum()),
            "n_neg_zeroed_by_gate": int((gated[is_neg] == 0.0).sum()),
            "FPR_at_top5pct_ungated": float(
                (ungated[is_neg] >= np.percentile(ungated, 95)).mean()
            ),
        }

    # --- Degenerate gate-only baselines ------------------------------------
    # The decisive control that V4 lacked. Every published ablation removes a
    # term from  G_loc * G_stoich * (0.4*S_spec + 0.3*S_ess + 0.3*S_lig);  none
    # asked what the multiplicative gates achieve on their own. G_loc is 1.0 or
    # 0.6 on every scored positive and 0.0 on most pairs, so the gate alone may
    # already reproduce the headline AUROC -- in which case the multi-omics
    # model adds nothing over a compartment filter. If gate_only is close to
    # safe/hybrid_safe, the central claim of the paper does not survive.
    m_gate_only = eval_with_perm(df_b["G_loc"].values, y)
    m_gates_only = eval_with_perm((df_b["G_loc"] * df_b["G_stoich"]).values, y)
    m_ungated = eval_with_perm(df_b["wsum_ungated"].values, y)

    df_hs = df_b.sort_values("RIPTAC_Score_Safe", ascending=False).reset_index(drop=True)
    pos_detail = []
    for pair_t in KNOWN_POSITIVE_PAIRS:
        hit = df_hs[(df_hs["TP_uniprot_id"] == pair_t[0]) & (df_hs["EP_uniprot_id"] == pair_t[1])]
        if len(hit):
            rk = int(hit.index[0]) + 1
            pos_detail.append({
                "pair": PAIR_LABELS[pair_t], "rank": rk, "pct": rk / len(df_hs) * 100.0,
                "G_loc": float(hit["G_loc"].iloc[0]), "G_stoich": float(hit["G_stoich"].iloc[0]),
                "score_safe": float(hit["RIPTAC_Score_Safe"].iloc[0]),
            })

    p2_summary["cohorts"][cname] = {
        "n_tp": int(df_b["TP_uniprot_id"].nunique()), "n_ep": int(df_b["EP_uniprot_id"].nunique()),
        "base": m_base, "safe": m_safe, "hybrid_safe": m_hybsafe, "pos_detail_safe": pos_detail,
        # Degenerate controls: any headline AUROC must be read against these.
        "gate_only_G_loc": m_gate_only,
        "gates_only_G_loc_x_G_stoich": m_gates_only,
        "ungated_weighted_sum": m_ungated,
        "gain_over_gate_only": float(m_safe["AUROC"] - m_gate_only["AUROC"]),
    }
    log(f"\n[{cname}] UNBIASED pairs={len(df_b):,} ({df_b['TP_uniprot_id'].nunique()}x{df_b['EP_uniprot_id'].nunique()}) | n_pos={int(y.sum())} | Base={m_base['AUROC']:.3f} | Safe={m_safe['AUROC']:.3f} (perm_p={m_safe['perm_p_1000']:.4f}) | Hyb+Safe={m_hybsafe['AUROC']:.3f} | vsNeg(ungated)={neg_auc:.3f}")
    log(f"    CONTROLS: G_loc only={m_gate_only['AUROC']:.3f} | G_loc*G_stoich={m_gates_only['AUROC']:.3f} | ungated wsum={m_ungated['AUROC']:.3f} | Safe gain over gate-only={m_safe['AUROC'] - m_gate_only['AUROC']:+.3f}")
    if m_safe["AUROC"] - m_gate_only["AUROC"] < 0.05:
        log(f"    *** WARNING [{cname}]: the full model adds <0.05 AUROC over the bare")
        log(f"        localization gate. The multi-omics scoring is not carrying the")
        log(f"        result; report this rather than the headline AUROC. ***")
    for pd_ in pos_detail:
        log(f"    {pd_['pair']:8s}: rank {pd_['rank']:6,}/{len(df_hs):,} ({pd_['pct']:5.2f}%) | G_loc={pd_['G_loc']} G_st={pd_['G_stoich']:.3f} score_safe={pd_['score_safe']:.3f}")

    if cname in cptac_names:
        ds = df_hs[df_hs["TP_chronos_pan"] > -0.5].copy()
        ds["pair_key"] = ds["TP_symbol"] + "–" + ds["EP_symbol"]
        ds = ds[[((t, e) not in pset) for t, e in zip(ds["TP_uniprot_id"], ds["EP_uniprot_id"])]].reset_index(drop=True)
        ds[f"pct_{cname}"] = np.arange(1, len(ds) + 1) / len(ds)
        rra_inputs.append(ds.set_index("pair_key")[[f"pct_{cname}"]])
        ds.head(50).to_csv(os.path.join(WORK_DIR, f"P2_Unbiased_SafeTP_Top50_{cname}.csv"), index=False)

    if cname == "PRAD" and pax_prostate_df is not None:
        df_pr_tis = score_unbiased("PRAD", pax_prostate_df, loc_rescued, use_hybrid=False).sort_values("RIPTAC_Score_Safe", ascending=False).reset_index(drop=True)
        yp = np.array([1 if (t, e) in pset else 0 for t, e in zip(df_pr_tis["TP_uniprot_id"], df_pr_tis["EP_uniprot_id"])])
        m_pr_tis = eval_with_perm(df_pr_tis["RIPTAC_Score_Safe"].values, yp)
        p2_summary["prad_prostate_paxdb"] = m_pr_tis
        log(f"\n[PRAD PROSTATE-PaxDb] pairs={len(df_pr_tis):,} | Safe={m_pr_tis['AUROC']:.3f} (perm_p={m_pr_tis['perm_p_1000']:.4f})")
        for pair_t in KNOWN_POSITIVE_PAIRS:
            h_w = df_hs[(df_hs["TP_uniprot_id"] == pair_t[0]) & (df_hs["EP_uniprot_id"] == pair_t[1])]
            h_p = df_pr_tis[(df_pr_tis["TP_uniprot_id"] == pair_t[0]) & (df_pr_tis["EP_uniprot_id"] == pair_t[1])]
            if len(h_w) and len(h_p):
                rec = {
                    "pair": PAIR_LABELS[pair_t],
                    "whole_G_stoich": float(h_w["G_stoich"].iloc[0]), "whole_pct": float((h_w.index[0] + 1) / len(df_hs) * 100),
                    "prostate_G_stoich": float(h_p["G_stoich"].iloc[0]), "prostate_pct": float((h_p.index[0] + 1) / len(df_pr_tis) * 100),
                }
                p2_summary["prad_tissue_stoich"].append(rec)
                log(f"    {rec['pair']:8s}: Whole G_st={rec['whole_G_stoich']:.3f} ({rec['whole_pct']:5.2f}%) -> Prostate G_st={rec['prostate_G_stoich']:.3f} ({rec['prostate_pct']:5.2f}%)")

# 7. Unbiased Safe-TP Pan-Cancer RRA Top 15
def rra_score(u_vals):
    u = np.sort(np.clip(np.asarray(u_vals, dtype=float), 1e-12, 1.0))
    n = len(u)
    return float(min(1.0, n * min(beta_dist.cdf(u[k], k + 1, n - k) for k in range(n))))

comb = pd.concat(rra_inputs, axis=1, join="outer")
pcols = [f"pct_{c}" for c in cptac_names]
comb = comb[comb[pcols].notna().sum(axis=1) >= 5].copy()
comb["mean_pct"] = comb[pcols].mean(axis=1) * 100.0
comb["RRA_p"] = [rra_score(row.values) for _, row in comb[pcols].iterrows()]
comb = comb.sort_values(["RRA_p", "mean_pct"]).reset_index()
comb.head(15).to_csv(os.path.join(WORK_DIR, "P2_Unbiased_RRA_SafeTP_Top15.csv"), index=False)
p2_summary["unbiased_rra_top15"] = comb.head(15).to_dict("records")
log("\n=== P2.2 Unbiased Proteome-Wide Safe-TP RRA Top 15 (5/5 CPTAC) ===")
log(comb.head(15)[["pair_key", "mean_pct", "RRA_p"] + pcols].round(4).to_string(index=False))

# 8. P2.4 Stage-2 Structural & Clinical Tractability Matrix
top_syms = {"AR", "ER", "TP53", "BRD4", "CREBBP", "EP300", "PLK1", "SFN", "CHEK1", "WEE1", "KIF11"}
for pk in comb.head(10)["pair_key"]:
    for s in pk.split("–"):
        top_syms.add(s)

struct_targets = []
seen_uids = set()
for sym in sorted(top_syms):
    uid = sym_to_up.get("ESR1" if sym == "ER" else sym)
    if not uid or uid in seen_uids:
        continue
    seen_uids.add(uid)
    row = {"symbol": sym, "uniprot_id": uid, "pdb_total": 0, "pdb_with_ligand": 0, "af_available": False, "ot_approved": False, "ot_phase1_plus": False, "ot_struct_lig": False, "ot_hq_lig": False, "ot_hq_pocket": False}
    try:
        pq1 = {"query": {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession", "operator": "exact_match", "value": uid}}, "return_type": "entry", "request_options": {"paginate": {"start": 0, "rows": 1}}}
        row["pdb_total"] = int(requests.post("https://search.rcsb.org/rcsbsearch/v2/query", json=pq1, timeout=10).json().get("total_count", 0))
        pq2 = {"query": {"type": "group", "logical_operator": "and", "nodes": [pq1["query"], {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.nonpolymer_entity_count", "operator": "greater", "value": 0}}]}, "return_type": "entry", "request_options": {"paginate": {"start": 0, "rows": 1}}}
        row["pdb_with_ligand"] = int(requests.post("https://search.rcsb.org/rcsbsearch/v2/query", json=pq2, timeout=10).json().get("total_count", 0))
    except Exception:
        pass
    try:
        af = requests.get(f"https://alphafold.ebi.ac.uk/api/prediction/{uid}", timeout=10)
        row["af_available"] = (af.status_code == 200 and len(af.json()) > 0)
    except Exception:
        pass
    ensg = up_to_ensg.get(uid)
    if ensg:
        try:
            otq = '{ target(ensemblId: "' + ensg + '") { tractability { label modality value } } }'
            ot = requests.post("https://api.platform.opentargets.org/api/v4/graphql", json={"query": otq}, timeout=10).json()
            tr = {x["label"]: bool(x["value"]) for x in ((ot.get("data", {}).get("target") or {}).get("tractability") or []) if x["modality"] == "SM"}
            row["ot_approved"] = tr.get("Approved Drug", False)
            row["ot_phase1_plus"] = tr.get("Phase 1 Clinical", False) or tr.get("Advanced Clinical", False) or tr.get("Approved Drug", False)
            row["ot_struct_lig"] = tr.get("Structure with Ligand", False)
            row["ot_hq_lig"] = tr.get("High-Quality Ligand", False)
            row["ot_hq_pocket"] = tr.get("High-Quality Pocket", False)
        except Exception:
            pass
    struct_targets.append(row)

struct_df = pd.DataFrame(struct_targets).sort_values("pdb_with_ligand", ascending=False)
struct_df.to_csv(os.path.join(WORK_DIR, "P2_structural_readiness.csv"), index=False)
p2_summary["structural_readiness"] = struct_df.to_dict("records")
log("\n=== P2.4 Stage-2 Structural & Clinical Tractability Matrix ===")
log(struct_df.to_string(index=False))

with open(os.path.join(WORK_DIR, "riptac_p2_summary.json"), "w") as f:
    json.dump(p2_summary, f, indent=2)

# 9. Render SPOTLESS Figure 5
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans", "Arial"], "font.size": 8, "axes.titlesize": 9.3, "axes.titleweight": "bold", "axes.labelsize": 8.3, "xtick.labelsize": 7.2, "ytick.labelsize": 7.2, "legend.fontsize": 6.6, "axes.linewidth": 0.8, "pdf.fonttype": 42, "ps.fonttype": 42})
PAL = {"bg_blue": "#A6CEE3", "deep_blue": "#1F78B4", "pos_red": "#D95F02", "teal": "#1B9E77", "purple": "#7570B3", "gray": "#666666"}

fig, axes = plt.subplots(2, 2, figsize=(12.2, 9.2), dpi=300)
plt.subplots_adjust(wspace=0.40, hspace=0.48)

ax = axes[0, 0]
xi = np.arange(len(all_cnames))
bw = 0.20
for j, (key, lbl, colr) in enumerate([("base", "Base (PaxDb)", PAL["bg_blue"]), ("safe", "Safe-TP", PAL["deep_blue"]), ("hybrid_safe", "Hybrid+Safe-TP", PAL["teal"])]):
    ax.bar(xi + (j - 1.5) * bw, [p2_summary["cohorts"][c][key]["AUROC"] for c in all_cnames], bw, color=colr, ec="black", lw=0.4, label=lbl)
if p2_summary.get("neg_control_auroc"):
    ax.bar(xi + 1.5 * bw, [p2_summary["neg_control_auroc"].get(c, {}).get("AUROC_vs_NegCtrl", 0) for c in all_cnames], bw, color=PAL["purple"], ec="black", lw=0.4, label="vs Secreted/Inacc. Neg")
ax.axhline(0.5, color="black", ls="--", lw=0.8)
ax.set_xticks(xi)
ax.set_xticklabels([f"{c}\n(n={p2_summary['cohorts'][c]['base']['N_pos']})" for c in all_cnames], fontsize=6.9)
ax.set_ylim(0, 1.12); ax.set_ylabel("AUROC")
ax.set_title("Unbiased Pharos Proteome-Wide AUROC", pad=24)
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.005), ncol=2, frameon=False, fontsize=6.4)

ax = axes[0, 1]
pr_recs = p2_summary.get("prad_tissue_stoich", [])
if pr_recs:
    pr_df = pd.DataFrame(pr_recs)
    xp = np.arange(len(pr_df)); bwp = 0.34
    ax.bar(xp - bwp / 2, pr_df["whole_G_stoich"], bwp, color=PAL["bg_blue"], ec="black", lw=0.45, label="Whole-Organism PaxDb")
    ax.bar(xp + bwp / 2, pr_df["prostate_G_stoich"], bwp, color=PAL["pos_red"], ec="black", lw=0.45, label="Prostate-Tissue PaxDb")
    for i, r in pr_df.iterrows():
        ax.text(i - bwp / 2, r["whole_G_stoich"] + 0.02, f"{r['whole_G_stoich']:.2f}", ha="center", fontsize=6.2)
        ax.text(i + bwp / 2, r["prostate_G_stoich"] + 0.02, f"{r['prostate_G_stoich']:.2f}", ha="center", fontsize=6.2, fontweight="bold", color=PAL["pos_red"])
    ax.set_xticks(xp); ax.set_xticklabels(pr_df["pair"], rotation=15, ha="right", fontsize=7.0)
    ax.set_ylim(0, 1.15); ax.set_ylabel("Stoichiometric Gate (G_stoich)")
    ax.set_title("PRAD: Whole-Body vs Prostate-Specific Stoichiometry", pad=24)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.005), ncol=2, frameon=False, fontsize=6.6)
else:
    ax.text(0.5, 0.5, "Prostate PaxDb unavailable", ha="center", va="center", transform=ax.transAxes)

ax = axes[1, 0]
hm_u = comb.head(12).set_index("pair_key")[pcols] * 100.0
hm_u.columns = cptac_names
sns.heatmap(hm_u, ax=ax, cmap="YlGnBu_r", annot=True, fmt=".1f", linewidths=0.4, cbar_kws={"label": "Rank Percentile (%, lower=better)"}, vmin=0, vmax=max(10.0, float(hm_u.max().max())))
ax.set_title("Top 12 Unbiased Safe-TP RRA Consensus (5/5 CPTAC)", pad=12)
ax.set_ylabel(""); ax.tick_params(axis="y", labelsize=6.6)

ax = axes[1, 1]
st_plot = struct_df.head(12).iloc[::-1].reset_index(drop=True)
ys = np.arange(len(st_plot))
ax.barh(ys, np.log10(st_plot["pdb_total"] + 1), color=PAL["bg_blue"], ec="white", lw=0.4, label="Total PDB (log10)")
ax.barh(ys, np.log10(st_plot["pdb_with_ligand"] + 1), color=PAL["deep_blue"], ec="white", lw=0.4, label="Ligand-bound PDB (log10)")
for i, r in st_plot.iterrows():
    badge = "★" if r["ot_approved"] else ("●" if r["ot_hq_lig"] else "")
    ax.text(np.log10(r["pdb_total"] + 1) + 0.05, i, f"{int(r['pdb_with_ligand'])}/{int(r['pdb_total'])} {badge}", va="center", fontsize=6.0)
ax.set_yticks(ys); ax.set_yticklabels(st_plot["symbol"], fontsize=6.9)
ax.set_xlim(0, np.log10(st_plot["pdb_total"].max() + 1) + 1.0)
ax.set_xlabel("log10(Experimental PDB Entry Count + 1)")
ax.set_title("Stage-2 Structural Readiness (★=Approved, ●=HQ Lig)", pad=12)
ax.legend(loc="lower right", frameon=True, fontsize=6.3)

for a, lab in zip(axes.flat, ["A", "B", "C", "D"]):
    a.spines["top"].set_visible(False)
    if a is not axes[1, 0]:
        a.spines["right"].set_visible(False)
    a.text(-0.17, 1.13, lab, transform=a.transAxes, fontsize=12, fontweight="bold", va="top")

pref5 = os.path.join(WORK_DIR, "Figure5_RIPTAC_P2_Unbiased_PRAD_Struct")
fig.savefig(f"{pref5}.pdf", bbox_inches="tight")
fig.savefig(f"{pref5}.png", dpi=300, bbox_inches="tight")
plt.close(fig)

zpath = "/content/RIPTAC_P2_exports.zip"
want = ["Figure5_RIPTAC_P2_Unbiased_PRAD_Struct.png", "Figure5_RIPTAC_P2_Unbiased_PRAD_Struct.pdf", "P2_Unbiased_RRA_SafeTP_Top15.csv", "P2_structural_readiness.csv", "riptac_p2_summary.json"]
with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as zf:
    for fn in want:
        zf.write(os.path.join(WORK_DIR, fn), arcname=fn)
log(f"\nALL P2 DONE in {time.time()-t0:.1f}s! Zipped {len(want)} files -> {os.path.getsize(zpath):,} B")
with open(os.path.join(WORK_DIR, "p2_output.txt"), "w") as f:
    f.write("\n".join(log_lines))
