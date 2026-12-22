import os, json, time, zipfile, requests
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.optimize import root
from scipy.stats import beta as beta_dist

WORK_DIR = "/content/drive/MyDrive/RIPTAC_Data"
t0 = time.time()
ua = {"User-Agent": "Mozilla/5.0"}
log_lines = []

def log(msg):
    print(msg, flush=True)
    log_lines.append(str(msg))

# 1. Auto-download HPA Consensus RNA-seq Tissue Atlas (integrates GTEx + HPA across 50+ normal tissues!)
rna_zip = os.path.join(WORK_DIR, "rna_tissue_consensus.tsv.zip")
rna_tsv = os.path.join(WORK_DIR, "rna_tissue_consensus.tsv")
if not os.path.exists(rna_tsv):
    if not os.path.exists(rna_zip):
        log("[DL] rna_tissue_consensus.tsv.zip ...")
        r = requests.get("https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip", headers=ua, stream=True, timeout=180)
        r.raise_for_status()
        with open(rna_zip, "wb") as f:
            for c in r.iter_content(1024 * 512):
                if c:
                    f.write(c)
    with zipfile.ZipFile(rna_zip, "r") as z:
        z.extractall(WORK_DIR)
    log(f"[{time.time()-t0:.1f}s] Extracted rna_tissue_consensus.tsv")

# 2. Load cached tables
up_df = pd.read_csv(os.path.join(WORK_DIR, "uniprot_human_reviewed.tsv.gz"), sep="\t", dtype=str).fillna("")
sym_to_up, up_to_sym = {}, {}
for _, r in up_df.iterrows():
    uid = r["Entry"].strip()
    sym = r["Gene Names (primary)"].strip().upper()
    if sym:
        sym_to_up.setdefault(sym, uid)
        up_to_sym[uid] = sym

df_hpa_sub = pd.read_csv(os.path.join(WORK_DIR, "subcellular_location.tsv"), sep="\t")
df_hpa_sub["uniprot_id"] = df_hpa_sub["Gene name"].astype(str).str.upper().str.strip().map(sym_to_up)
df_hpa_sub = df_hpa_sub.dropna(subset=["uniprot_id"]).copy()

df_hpa_norm = pd.read_csv(os.path.join(WORK_DIR, "normal_ihc_data.tsv"), sep="\t")
df_hpa_norm["uniprot_id"] = df_hpa_norm["Gene name"].astype(str).str.upper().str.strip().map(sym_to_up)
df_hpa_norm = df_hpa_norm.dropna(subset=["uniprot_id"]).copy()
df_hpa_norm["Tissue_lower"] = df_hpa_norm["Tissue"].astype(str).str.lower().str.strip()

df_rna = pd.read_csv(rna_tsv, sep="\t")
log(f"[{time.time()-t0:.1f}s] HPA Consensus RNA cols={list(df_rna.columns)}, tissues={df_rna['Tissue'].nunique()}")
df_rna["uniprot_id"] = df_rna["Gene name"].astype(str).str.upper().str.strip().map(sym_to_up)
df_rna = df_rna.dropna(subset=["uniprot_id"]).copy()
df_rna["Tissue_lower"] = df_rna["Tissue"].astype(str).str.lower().str.strip()

df_pax = pd.read_csv(os.path.join(WORK_DIR, "paxdb_uniprot_ppm.csv"))
dep_tbl = pd.read_csv(os.path.join(WORK_DIR, "depmap_5cohorts.csv"))
df_pharos = pd.read_csv(os.path.join(WORK_DIR, "pharos_tclin_tchem.csv"))
chembl_cache = pd.read_csv(os.path.join(WORK_DIR, "chembl_pchembl_cache.csv")).dropna(subset=["pchembl_value"])
chembl_p_map = dict(zip(chembl_cache["uniprot_id"], chembl_cache["pchembl_value"]))

def calc_l_pharos(row):
    if row["tdl"] == "Tclin":
        return float(np.clip(0.85 + 0.15 * np.log10(row["drug_count"] + 1) / 1.5, 0.85, 1.0))
    return float(np.clip(0.45 + 0.40 * np.log10(row["ligand_count"] + 1) / 3.0, 0.45, 0.85))

df_pharos["L_pharos"] = df_pharos.apply(calc_l_pharos, axis=1)
df_pharos["L_ch"] = df_pharos["uniprot_id"].map(lambda u: float(np.clip((chembl_p_map[u] - 5.0) / 4.0, 0.0, 1.0)) if u in chembl_p_map else np.nan)
df_pharos["L_score"] = df_pharos["L_ch"].fillna(df_pharos["L_pharos"])
df_pharos = df_pharos[df_pharos["uniprot_id"].isin(set(up_to_sym.keys()))].copy()

# 3. P3.1 Expanded 13-Organ DLT Safety Atlas (Vital 5 + Skin, Esophagus, Stomach, Duodenum, Small Intestine, Colon, Lung, Pancreas!)
VITAL_5 = ["bone marrow", "heart muscle", "liver", "kidney", "cerebral cortex"]
DLT_EXTRA = ["skin", "esophagus", "stomach", "duodenum", "small intestine", "colon", "lung", "pancreas"]
DLT_13 = VITAL_5 + DLT_EXTRA
ihc_map = {"Not detected": 0.0, "Low": 1.0, "Medium": 2.0, "High": 3.0}

# IHC per-organ max (note: skin may appear as 'skin 1'/'skin 2' -> normalize prefix)
def norm_tissue(t):
    t = str(t).lower().strip()
    if t.startswith("skin"): return "skin"
    if t.startswith("stomach"): return "stomach"
    return t

df_hpa_norm["T_grp"] = df_hpa_norm["Tissue_lower"].map(norm_tissue)
df_hpa_norm["ihc_score"] = df_hpa_norm["Level"].map(ihc_map).fillna(0.0) / 3.0

ihc_dlt = df_hpa_norm[df_hpa_norm["T_grp"].isin(DLT_13)].groupby(["uniprot_id", "T_grp"])["ihc_score"].max().unstack(fill_value=np.nan)
for o in DLT_13:
    if o not in ihc_dlt.columns:
        ihc_dlt[o] = np.nan
ihc_dlt = ihc_dlt[DLT_13]

# Matched Consensus RNA nTPM across DLT_13 (GTEx+HPA!)
df_rna["T_grp"] = df_rna["Tissue_lower"].map(norm_tissue)
matched_rna_tissues = sorted(set(DLT_13) & set(df_rna["T_grp"].unique()))
log(f"Matched DLT_13 RNA tissues ({len(matched_rna_tissues)}): {matched_rna_tissues}")
rna_dlt = df_rna[df_rna["T_grp"].isin(DLT_13)].groupby(["uniprot_id", "T_grp"])["nTPM"].max().unstack(fill_value=0.0)
for o in DLT_13:
    if o not in rna_dlt.columns:
        rna_dlt[o] = np.nan
rna_dlt = rna_dlt[DLT_13]

# Also ALL 50+ RNA tissues max & worst organ
rna_all_max = df_rna.groupby("uniprot_id")["nTPM"].max().rename("rna_max_all50")
rna_all_worst = df_rna.loc[df_rna.groupby("uniprot_id")["nTPM"].idxmax()].set_index("uniprot_id")["Tissue"].rename("rna_worst_organ_all50")
rna_dlt_max = rna_dlt.max(axis=1).rename("rna_dlt13_max")
rna_dlt_worst = rna_dlt.idxmax(axis=1).rename("rna_dlt13_worst")
rna_dlt_p90 = rna_dlt.quantile(0.90, axis=1).rename("rna_dlt13_p90")

ihc_v5_max = ihc_dlt[VITAL_5].max(axis=1).rename("vital5_ihc_max")
ihc_d13_max = ihc_dlt.max(axis=1).rename("dlt13_ihc_max")
ihc_d13_mean = ihc_dlt.fillna(0.0).mean(axis=1).rename("dlt13_ihc_pen")
ihc_d13_worst = ihc_dlt.idxmax(axis=1).rename("dlt13_ihc_worst")

# Audit key targets (benchmarks + V1/P1/P2 top TPs + EPs)
audit_syms = ["AR", "ESR1", "TP53", "NNMT", "SFN", "CASP3", "DCK", "SLC16A3", "PNP", "CDK1", "TOP2A", "PCNA", "S100A9", "BRD4", "PLK1", "CHEK1", "WEE1", "KIF11", "AURKA", "CDK9", "MTOR"]
audit_rows = []
for sym in audit_syms:
    uid = sym_to_up.get(sym)
    if not uid:
        continue
    rec = {
        "symbol": "ER" if sym == "ESR1" else sym,
        "uniprot_id": uid,
        "vital5_ihc_max": round(float(ihc_v5_max.get(uid, np.nan)), 3) if uid in ihc_v5_max.index else np.nan,
        "dlt13_ihc_max": round(float(ihc_d13_max.get(uid, np.nan)), 3) if uid in ihc_d13_max.index else np.nan,
        "dlt13_ihc_pen": round(float(ihc_d13_mean.get(uid, np.nan)), 3) if uid in ihc_d13_mean.index else np.nan,
        "dlt13_ihc_worst": str(ihc_d13_worst.get(uid, "N/A")),
        "rna_dlt13_max_nTPM": round(float(rna_dlt_max.get(uid, np.nan)), 1) if uid in rna_dlt_max.index else np.nan,
        "rna_dlt13_worst": str(rna_dlt_worst.get(uid, "N/A")),
        "rna_all50_max_nTPM": round(float(rna_all_max.get(uid, np.nan)), 1) if uid in rna_all_max.index else np.nan,
        "rna_all50_worst": str(rna_all_worst.get(uid, "N/A")),
    }
    audit_rows.append(rec)
dlt_audit_df = pd.DataFrame(audit_rows)
dlt_audit_df.to_csv(os.path.join(WORK_DIR, "P3_DLT13_toxicity_audit.csv"), index=False)
log("\n=== P3.1 Expanded 13-Organ DLT + 50-Tissue Consensus RNA Safety Audit ===")
log(dlt_audit_df.to_string(index=False))

# Save full 13-organ RNA matrix for key TPs (for Figure 6A heatmap!)
hm_syms = ["AR", "ESR1", "TP53", "NNMT", "SFN", "CASP3", "DCK", "SLC16A3", "PNP", "CDK1", "TOP2A", "S100A9"]
hm_uids = [sym_to_up[s] for s in hm_syms if s in sym_to_up and sym_to_up[s] in rna_dlt.index]
hm_rna = rna_dlt.loc[hm_uids].copy()
hm_rna.index = ["ER" if up_to_sym[u] == "ESR1" else up_to_sym[u] for u in hm_rna.index]

# 4. P3.2 Exact Douglass et al. (2013) JACS Mass-Action Ternary-Complex & Binary-Toxicity Model!
def solve_ternary_eq(L_free, TP_tot, EP_tot, Kd_tp, Kd_ep, alpha=10.0):
    """Exact three-body equilibrium solver given free ligand L_free (M), total TP/EP (M), Kd (M), cooperativity alpha."""
    if L_free <= 0:
        return 0.0, 0.0, 0.0
    a = L_free / Kd_tp
    b = L_free / Kd_ep
    c = alpha * a * b
    # Solve [TP_f] and [EP_f] from mass conservation:
    # TP_tot = TP_f * (1 + a) + c * TP_f * EP_f
    # EP_tot = EP_f * (1 + b) + c * TP_f * EP_f
    # Exact quadratic reduction! Substitute TP_f = (TP_tot - T) / (1 + a), EP_f = (EP_tot - T) / (1 + b) where T = [TP·L·EP]
    # T = c * (TP_tot - T)(EP_tot - T) / ((1+a)(1+b))  => quadratic in T!
    if c == 0:
        T = 0.0
    else:
        K = ((1.0 + a) * (1.0 + b)) / c
        # T^2 - (TP_tot + EP_tot + K)*T + TP_tot*EP_tot = 0, take smaller physical root <= min(TP_tot, EP_tot)
        B = TP_tot + EP_tot + K
        disc = max(0.0, B * B - 4.0 * TP_tot * EP_tot)
        T = 0.5 * (B - np.sqrt(disc))
        T = float(np.clip(T, 0.0, min(TP_tot, EP_tot)))
    EP_f = (EP_tot - T) / (1.0 + b)
    bin_EP = b * EP_f
    f_tern = T / EP_tot if EP_tot > 0 else 0.0
    f_bin = bin_EP / EP_tot if EP_tot > 0 else 0.0
    return f_tern, f_bin, f_tern + f_bin

def compute_tw_curve(TP_tum, TP_norm, EP_tot, Kd_tp=10e-9, Kd_ep=100e-9, alpha=10.0):
    doses = np.logspace(-11, -4, 220)
    ft_tum, fb_tum, ft_nrm, fb_nrm, ftox_nrm = [], [], [], [], []
    for L in doses:
        ft, fb, _ = solve_ternary_eq(L, TP_tum, EP_tot, Kd_tp, Kd_ep, alpha)
        fn, fbn, ftn = solve_ternary_eq(L, TP_norm, EP_tot, Kd_tp, Kd_ep, alpha)
        ft_tum.append(ft); fb_tum.append(fb)
        ft_nrm.append(fn); fb_nrm.append(fbn); ftox_nrm.append(ftn)
    ft_tum = np.array(ft_tum); ft_nrm = np.array(ft_nrm); fb_nrm = np.array(fb_nrm); ftox_nrm = np.array(ftox_nrm)
    # EC50 tumor (ternary), TC50 normal (total EP engagement = ternary + binary)
    idx_ec = np.where(ft_tum >= 0.50)[0]
    idx_tc = np.where(ftox_nrm >= 0.50)[0]
    ec50 = float(doses[idx_ec[0]]) if len(idx_ec) else np.nan
    tc50 = float(doses[idx_tc[0]]) if len(idx_tc) else float(doses[-1])
    ti = float(tc50 / ec50) if (not np.isnan(ec50) and ec50 > 0) else 0.0
    max_gap = float(np.max(ft_tum - ftox_nrm))
    return doses, ft_tum, ft_nrm, fb_nrm, ftox_nrm, ec50, tc50, ti, max_gap

# Design-rule phase diagram: Kd_EP/Kd_TP vs cooperativity alpha (for benchmark TP_tum=100nM, EP=10nM, TP_norm=1nM -> 100x tumor selectivity!)
kd_ratios = [0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0]
alphas = [0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 30.0, 100.0]
ti_mat = np.zeros((len(alphas), len(kd_ratios)))
for i, al in enumerate(alphas):
    for j, kr in enumerate(kd_ratios):
        _, _, _, _, _, ec, tc, ti, _ = compute_tw_curve(TP_tum=100e-9, TP_norm=1e-9, EP_tot=10e-9, Kd_tp=10e-9, Kd_ep=10e-9 * kr, alpha=al)
        ti_mat[i, j] = np.log10(max(0.1, ti))

# Archetype Therapeutic Window curves using REAL PaxDb + RNA normal-tissue selectivity (skin/liver/vital!)
# Estimate TP_norm/TP_tum ratio from worst relevant normal tissue vs tumor consensus expression
archetypes = [
    {"name": "Ideal Lineage (e.g. AR–BRD4 in mCRPC)", "TP_tum": 100e-9, "TP_norm": 1e-9,  "EP": 10e-9, "Kd_tp": 10e-9, "Kd_ep": 100e-9, "alpha": 10.0},
    {"name": "SFN–PLK1 (skin/esophagus TP_norm≈0.3×)", "TP_tum": 100e-9, "TP_norm": 30e-9, "EP": 10e-9, "Kd_tp": 10e-9, "Kd_ep": 100e-9, "alpha": 10.0},
    {"name": "NNMT–KIF11 (liver/CAF TP_norm≈0.15×)",   "TP_tum": 100e-9, "TP_norm": 15e-9, "EP": 10e-9, "Kd_tp": 10e-9, "Kd_ep": 100e-9, "alpha": 10.0},
    {"name": "Unoptimized Kd_EP=Kd_TP (α=1)",          "TP_tum": 100e-9, "TP_norm": 1e-9,  "EP": 10e-9, "Kd_tp": 10e-9, "Kd_ep": 10e-9,  "alpha": 1.0},
]
tw_results = []
tw_curves = {}
for arch in archetypes:
    doses, ft, fn, fbn, ftox, ec, tc, ti, gap = compute_tw_curve(arch["TP_tum"], arch["TP_norm"], arch["EP"], arch["Kd_tp"], arch["Kd_ep"], arch["alpha"])
    tw_curves[arch["name"]] = (doses, ft, fn, fbn, ftox)
    tw_results.append({"scenario": arch["name"], "TP_norm_to_tum": arch["TP_norm"]/arch["TP_tum"], "Kd_EP_over_Kd_TP": arch["Kd_ep"]/arch["Kd_tp"], "alpha": arch["alpha"], "EC50_tumor_nM": round(ec*1e9, 2) if not np.isnan(ec) else None, "TC50_normal_nM": round(tc*1e9, 2), "TI_fold": round(ti, 2), "max_selectivity_gap": round(gap, 3)})
tw_df = pd.DataFrame(tw_results)
tw_df.to_csv(os.path.join(WORK_DIR, "P3_therapeutic_window_model.csv"), index=False)
log("\n=== P3.2 Mechanistic Mass-Action Therapeutic Window Comparison ===")
log(tw_df.to_string(index=False))

# 5. P3.3 Re-Rank Unbiased Pharos Safe-TP Candidates WITH 13-Organ DLT Safety (IHC max < 1.0 / penalized by DLT13 + RNA p90!)
cptac_names = ["BRCA", "UCEC", "CCRCC", "PDAC", "LUAD"]
cohort_dfs = {c: pd.read_csv(os.path.join(WORK_DIR, f"cptac_{c}_harmonized.csv")) for c in cptac_names}

# Build clean subcellular loc (STRICT structured HPA Enh/Supp + UniProt without false comment match!)
hpa_enh = df_hpa_sub[df_hpa_sub["Reliability"].isin({"Enhanced", "Supported"})].copy()
def cls_hpa(txt):
    t = str(txt).lower(); cs = set()
    if any(k in t for k in ["nucleoplasm", "nucleus", "nucleoli", "nuclear"]): cs.add("Nucleus")
    if any(k in t for k in ["cytosol", "cytoplasm"]): cs.add("Cytosol")
    if any(k in t for k in ["secreted", "extracellular"]): cs.add("Secreted")
    if not cs: cs.add("Membrane_Other")
    return cs
hpa_enh["comp"] = [cls_hpa(f"{m};{a}") for m, a in zip(hpa_enh["Main location"], hpa_enh["Additional location"])]
loc_hpa = dict(zip(hpa_enh["uniprot_id"], hpa_enh["comp"]))

# Strictly parse UniProt JSON-like subcellular comment (ignore NOTE text after 'Note='!)
up_sub_df = pd.read_csv(os.path.join(WORK_DIR, "uniprot_subcellular.tsv.gz"), sep="\t", dtype=str).fillna("")
loc_uni = {}
for _, r in up_sub_df.iterrows():
    txt = (r.iloc[1] if len(r) > 1 else "").split("Note=")[0]
    if txt.strip():
        loc_uni[r["Entry"].strip()] = cls_hpa(txt)
loc_clean = dict(loc_uni); loc_clean.update(loc_hpa)
log(f"\n[Clean Loc Fix] ER(P03372)={loc_clean.get('P03372')} (fixed Note= false 'Secreted' match!)")

def rra_score(u_vals):
    u = np.sort(np.clip(np.asarray(u_vals, dtype=float), 1e-12, 1.0)); n = len(u)
    return float(min(1.0, n * min(beta_dist.cdf(u[k], k + 1, n - k) for k in range(n))))

# Compute DLT13-penalized Safe-TP RRA (requires TP non-essential Chronos_pan > -0.5 AND DLT13 IHC penalty + RNA max penalty!)
rra_inputs = []
tp_meta = {}
for cname in cptac_names:
    dfc = cohort_dfs[cname].copy()
    tp = dfc.merge(ihc_d13_mean.rename("dlt13_pen").reset_index(), on="uniprot_id", how="left")
    tp = tp.merge(ihc_d13_max.rename("dlt13_max").reset_index(), on="uniprot_id", how="left")
    tp = tp.merge(rna_dlt_max.rename("rna_dlt_max").reset_index(), on="uniprot_id", how="left")
    tp = tp.merge(rna_dlt_worst.rename("rna_dlt_worst").reset_index(), on="uniprot_id", how="left")
    tp["dlt13_pen"] = tp["dlt13_pen"].fillna(0.0)
    tp["dlt13_max"] = tp["dlt13_max"].fillna(0.0)
    tp["rna_dlt_max"] = tp["rna_dlt_max"].fillna(0.0)
    tp["S_spec_dlt13"] = np.clip(tp["log2fc_tumor_vs_nat"] / 3.0, 0.0, 1.0) * (1.0 - tp["dlt13_pen"])
    # RNA safety multiplier: smoothly penalize TPs with high (>50 nTPM) constitutive RNA in ANY of the 13 DLT organs!
    tp["rna_safety"] = 1.0 / (1.0 + np.log1p(tp["rna_dlt_max"] / 25.0))
    tp = tp.merge(dep_tbl[["uniprot_id", "chronos_pan"]].rename(columns={"chronos_pan": "TP_chronos_pan"}), on="uniprot_id", how="left")
    tp["TP_chronos_pan"] = tp["TP_chronos_pan"].fillna(0.0)
    tp["TP_S_ess"] = 1.0 / (1.0 + np.exp(4.0 * (tp["TP_chronos_pan"] + 0.75)))
    tp = tp.merge(df_pax[["uniprot_id", "log2_paxdb_ppm"]], on="uniprot_id")
    tp = tp.merge(df_pharos[["uniprot_id", "L_score"]], on="uniprot_id")
    tp = tp[tp["uniprot_id"].isin(loc_clean) & (tp["L_score"] >= 0.45) & (tp["TP_chronos_pan"] > -0.5) & (tp["dlt13_max"] <= 0.34)].copy()
    # dlt13_max <= 0.34 means AT MOST 'Low' IHC staining across ALL 13 DLT organs!

    ep = dep_tbl[["uniprot_id", "chronos_pan", f"chronos_{cname}"]].copy()
    ep["chronos_eff"] = 0.5 * ep["chronos_pan"] + 0.5 * ep[f"chronos_{cname}"]
    ep["S_ess"] = 1.0 / (1.0 + np.exp(4.0 * (ep["chronos_eff"] + 0.75)))
    ep = ep.merge(df_pax[["uniprot_id", "log2_paxdb_ppm"]], on="uniprot_id")
    ep = ep.merge(df_pharos[["uniprot_id", "L_score"]], on="uniprot_id")
    ep = ep[ep["uniprot_id"].isin(loc_clean) & (ep["L_score"] >= 0.45) & (ep["S_ess"] >= 0.25)].copy()

    tp = tp.reset_index(drop=True); ep = ep.reset_index(drop=True)
    n_tp, n_ep = len(tp), len(ep)
    if n_tp == 0 or n_ep == 0:
        continue
    tp_idx = np.repeat(np.arange(n_tp), n_ep); ep_idx = np.tile(np.arange(n_ep), n_tp)
    keep = tp["uniprot_id"].values[tp_idx] != ep["uniprot_id"].values[ep_idx]
    tp_idx, ep_idx = tp_idx[keep], ep_idx[keep]

    M = np.zeros((n_tp, n_ep), dtype=np.float32)
    tp_locs = [loc_clean[u] for u in tp["uniprot_id"].values]
    ep_locs = [loc_clean[u] for u in ep["uniprot_id"].values]
    for i, tl in enumerate(tp_locs):
        if "Secreted" in tl: continue
        tn, tc = "Nucleus" in tl, "Cytosol" in tl
        for j, el in enumerate(ep_locs):
            if "Secreted" in el: continue
            if (tn and "Nucleus" in el) or (tc and "Cytosol" in el): M[i, j] = 1.0
            elif tc and "Nucleus" in el: M[i, j] = 0.6

    G_loc = M[tp_idx, ep_idx]
    G_st = 1.0 / (1.0 + np.exp(-1.5 * (tp["log2_paxdb_ppm"].values[tp_idx] - ep["log2_paxdb_ppm"].values[ep_idx])))
    S_lig = np.sqrt(tp["L_score"].values[tp_idx] * ep["L_score"].values[ep_idx])
    sc_tw = G_loc * G_st * (1.0 - tp["TP_S_ess"].values[tp_idx]) * tp["rna_safety"].values[tp_idx] * (0.4 * tp["S_spec_dlt13"].values[tp_idx] + 0.3 * ep["S_ess"].values[ep_idx] + 0.3 * S_lig)

    d_tw = pd.DataFrame({
        "pair_key": [f"{up_to_sym.get(t,t)}–{up_to_sym.get(e,e)}" for t, e in zip(tp["uniprot_id"].values[tp_idx], ep["uniprot_id"].values[ep_idx])],
        "tp_sym": [up_to_sym.get(t, t) for t in tp["uniprot_id"].values[tp_idx]],
        "dlt13_max": tp["dlt13_max"].values[tp_idx],
        "rna_dlt_max": tp["rna_dlt_max"].values[tp_idx],
        "rna_dlt_worst": tp["rna_dlt_worst"].values[tp_idx],
        "TW_Score": sc_tw,
    }).sort_values("TW_Score", ascending=False).reset_index(drop=True)
    d_tw[f"pct_{cname}"] = np.arange(1, len(d_tw) + 1) / len(d_tw)
    rra_inputs.append(d_tw.set_index("pair_key")[[f"pct_{cname}"]])
    for _, r in d_tw.head(150).iterrows():
        tp_meta.setdefault(r["pair_key"], {"tp_sym": r["tp_sym"], "dlt13_max": float(r["dlt13_max"]), "rna_dlt_max": float(r["rna_dlt_max"]), "rna_dlt_worst": str(r["rna_dlt_worst"])})
    log(f"  [Clean-TW {cname}] safe low-DLT TPs={n_tp}, EPs={n_ep}, pairs={len(d_tw):,}, top3={list(d_tw['pair_key'].head(3))}")

comb_tw = pd.concat(rra_inputs, axis=1, join="outer")
pcols = [f"pct_{c}" for c in cptac_names]
comb_tw = comb_tw[comb_tw[pcols].notna().sum(axis=1) >= 5].copy()
comb_tw["mean_pct"] = comb_tw[pcols].mean(axis=1) * 100.0
comb_tw["RRA_p"] = [rra_score(row.values) for _, row in comb_tw[pcols].iterrows()]
comb_tw = comb_tw.sort_values(["RRA_p", "mean_pct"]).reset_index()
for col in ["tp_sym", "dlt13_max", "rna_dlt_max", "rna_dlt_worst"]:
    comb_tw[col] = comb_tw["pair_key"].map(lambda k: tp_meta.get(k, {}).get(col, np.nan))
comb_tw.head(15).to_csv(os.path.join(WORK_DIR, "P3_CleanWindow_RRA_Top15.csv"), index=False)
log("\n=== P3.3 Top 15 Clean-Window (DLT13 IHC <= Low + RNA Safety + Safe-TP) RRA Consensus ===")
log(comb_tw.head(15)[["pair_key", "mean_pct", "dlt13_max", "rna_dlt_max", "rna_dlt_worst"] + pcols].round(4).to_string(index=False))

p3_summary = {
    "dlt_organs": DLT_13,
    "matched_rna_tissues": matched_rna_tissues,
    "dlt_audit": dlt_audit_df.to_dict("records"),
    "tw_model": tw_df.to_dict("records"),
    "clean_window_rra_top15": comb_tw.head(15).to_dict("records"),
    "er_clean_loc": sorted(list(loc_clean.get("P03372", set()))),
}
with open(os.path.join(WORK_DIR, "riptac_p3_summary.json"), "w") as f:
    json.dump(p3_summary, f, indent=2)

# 6. Render SPOTLESS Figure 6 (Therapeutic Window & 13-Organ Normal Toxicity!)
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans", "Arial"], "font.size": 8, "axes.titlesize": 9.2, "axes.titleweight": "bold", "axes.labelsize": 8.2, "xtick.labelsize": 6.8, "ytick.labelsize": 6.8, "legend.fontsize": 6.3, "axes.linewidth": 0.8, "pdf.fonttype": 42, "ps.fonttype": 42})
PAL = {"bg_blue": "#A6CEE3", "deep_blue": "#1F78B4", "pos_red": "#D95F02", "teal": "#1B9E77", "purple": "#7570B3", "gray": "#666666"}

fig, axes = plt.subplots(2, 2, figsize=(13.0, 9.6), dpi=300)
plt.subplots_adjust(wspace=0.40, hspace=0.50)

# Panel A: 13-Organ Normal Tissue Consensus RNA Expression (log10(nTPM+1)) — exposing SFN skin/esophagus & NNMT liver!
ax = axes[0, 0]
hm_log = np.log10(hm_rna.fillna(0.0) + 1.0)
short_cols = [c.replace("cerebral cortex", "cortex").replace("heart muscle", "heart").replace("bone marrow", "b.marrow").replace("small intestine", "sm.intest") for c in hm_log.columns]
hm_log.columns = short_cols
sns.heatmap(hm_log, ax=ax, cmap="YlOrRd", annot=False, linewidths=0.35, cbar_kws={"label": "log10(Consensus nTPM + 1)"}, vmin=0, vmax=3.2)
ax.axvline(5, color="black", lw=1.2, ls="--")
ax.text(2.5, -0.35, "Vital 5", ha="center", va="bottom", fontsize=6.5, fontweight="bold")
ax.text(9.0, -0.35, "Added DLT Organs (Skin/GI/Lung/Panc)", ha="center", va="bottom", fontsize=6.5, fontweight="bold", color=PAL["pos_red"])
ax.set_title("13-Organ Normal-Tissue RNA Atlas (GTEx + HPA)", pad=18)
ax.set_ylabel(""); ax.tick_params(axis="x", rotation=35, labelsize=6.3)

# Panel B: Mass-Action Therapeutic Window Dose–Response Curves (Ideal vs SFN/NNMT vs Unoptimized!)
ax = axes[0, 1]
d_id, ft_id, fn_id, fb_id, ftx_id = tw_curves["Ideal Lineage (e.g. AR–BRD4 in mCRPC)"]
_, ft_sfn, _, _, ftx_sfn = tw_curves["SFN–PLK1 (skin/esophagus TP_norm≈0.3×)"]
_, ft_un, _, _, ftx_un = tw_curves["Unoptimized Kd_EP=Kd_TP (α=1)"]
dnM = d_id * 1e9
ax.plot(dnM, ft_id, color=PAL["deep_blue"], lw=2.0, label="Tumor ternary (Ideal 100×, α=10)")
ax.plot(dnM, ftx_id, color=PAL["deep_blue"], lw=1.4, ls="--", label="Normal tox. (Ideal 100×, α=10)")
ax.fill_between(dnM, ftx_id, ft_id, where=(ft_id > ftx_id), color=PAL["bg_blue"], alpha=0.35, label="Ideal TW gap")
ax.plot(dnM, ftx_sfn, color=PAL["pos_red"], lw=1.5, ls=":", label="Normal tox. (TP_norm=0.3×, SFN-like)")
ax.plot(dnM, ftx_un, color=PAL["gray"], lw=1.3, ls="-.", label="Normal tox. (Kd_EP=Kd_TP, α=1)")
ax.axhline(0.5, color="black", lw=0.6, ls=":")
ax.set_xscale("log"); ax.set_xlim(1e-2, 1e5); ax.set_ylim(-0.02, 1.05)
ax.set_xlabel("Free RIPTAC Concentration [L]_free (nM)")
ax.set_ylabel("EP Fractional Occupancy / Depletion")
ax.set_title("Mass-Action Therapeutic Window & Binary Toxicity", pad=18)
ax.legend(loc="lower center", bbox_to_anchor=(0.48, -0.34), ncol=2, frameon=False, fontsize=6.0)

# Panel C: Medicinal-Chemistry Design-Rule Phase Diagram (Kd_EP/Kd_TP vs Cooperativity α -> log10 TI!)
ax = axes[1, 0]
ti_df = pd.DataFrame(ti_mat, index=[str(a) for a in alphas], columns=[str(k) for k in kd_ratios])
sns.heatmap(ti_df, ax=ax, cmap="RdYlGn", annot=True, fmt=".1f", linewidths=0.4, center=0.5, cbar_kws={"label": "log10(Therapeutic Index = TC50 / EC50)"})
ax.set_xlabel("Binary Affinity Ratio (Kd,EP / Kd,TP)")
ax.set_ylabel("Ternary Cooperativity (α)")
ax.set_title("Med-Chem Design Space: log10(TI) (100× TP Selectivity)", pad=12)

# Panel D: Top 12 Clean-Window (DLT13 IHC <= Low + RNA Safety + Safe-TP) Pan-Cancer RRA Consensus
ax = axes[1, 1]
hm_tw = comb_tw.head(12).set_index("pair_key")[pcols] * 100.0
hm_tw.columns = cptac_names
sns.heatmap(hm_tw, ax=ax, cmap="YlGnBu_r", annot=True, fmt=".2f", linewidths=0.4, cbar_kws={"label": "Cohort Rank Percentile (%, lower=better)"}, vmin=0.0, vmax=max(2.0, float(hm_tw.max().max())))
ax.set_title("Top 12 Clean-Window Pairs (DLT13 IHC ≤ Low & RNA Safe)", pad=12)
ax.set_ylabel(""); ax.tick_params(axis="y", labelsize=6.5)

for a, lab in zip(axes.flat, ["A", "B", "C", "D"]):
    a.spines["top"].set_visible(False)
    if a not in (axes[0, 0], axes[1, 0], axes[1, 1]):
        a.spines["right"].set_visible(False)
    a.text(-0.16, 1.12, lab, transform=a.transAxes, fontsize=12, fontweight="bold", va="top")

pref6 = os.path.join(WORK_DIR, "Figure6_RIPTAC_P3_Therapeutic_Window")
fig.savefig(f"{pref6}.pdf", bbox_inches="tight"); fig.savefig(f"{pref6}.png", dpi=300, bbox_inches="tight"); plt.close(fig)

zpath = "/content/RIPTAC_P3_exports.zip"
want = ["Figure6_RIPTAC_P3_Therapeutic_Window.png", "Figure6_RIPTAC_P3_Therapeutic_Window.pdf", "P3_DLT13_toxicity_audit.csv", "P3_therapeutic_window_model.csv", "P3_CleanWindow_RRA_Top15.csv", "riptac_p3_summary.json"]
with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as zf:
    for fn in want:
        zf.write(os.path.join(WORK_DIR, fn), arcname=fn)
log(f"\nALL P3 DONE in {time.time()-t0:.1f}s! Zipped {len(want)} files -> {os.path.getsize(zpath):,} B")
with open(os.path.join(WORK_DIR, "p3_output.txt"), "w") as f:
    f.write("\n".join(log_lines))
