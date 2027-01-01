#!/usr/bin/env python3
"""
The degenerate gate-only control that V4 lacked.

Reproduces scripts/run_p2_upgrades.py's score_unbiased() exactly (same inputs,
same filters, same constants) for the five CPTAC cohorts, then asks the question
no published ablation asked:

    What does the localization gate achieve on its own?

Published model:   score = G_loc * G_stoich * (0.4*S_spec + 0.3*S_ess + 0.3*S_lig)
Controls added:    score = G_loc                      (bare compartment filter)
                   score = G_loc * G_stoich           (both gates, no features)
                   score = 0.4*S_spec + .3*S_ess + .3*S_lig   (features, no gates)

G_loc is a multiplicative {0, 0.6, 1} indicator that zeroes most pairs. If the
bare gate already reproduces the headline AUROC, the multi-omics scoring adds
nothing over a compartment filter and the paper's central claim does not stand.

It first re-derives the published base/safe/hybrid_safe AUROCs and refuses to
report controls unless they match, so the controls cannot be blamed on a
divergent reimplementation.

Usage:
    RIPTAC_WORK_DIR=/path/to/RIPTAC_Data python3 audit/run_gate_only_control.py

Requires: numpy, pandas, scipy, scikit-learn (see requirements.txt). No network.
"""

from __future__ import annotations

import json
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from sklearn.metrics import roc_auc_score

WORK_DIR = os.environ.get("RIPTAC_WORK_DIR", "/content/drive/MyDrive/RIPTAC_Data")
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(REPO, "results", "P2_gate_only_control.json")

T0 = time.time()


def log(msg: str = "") -> None:
    print(msg, flush=True)


# --------------------------------------------------------------------------
# Inputs -- identical to run_p2_upgrades.py sections 1-5
# --------------------------------------------------------------------------
def load() -> dict:
    up_df = pd.read_csv(os.path.join(WORK_DIR, "uniprot_human_reviewed.tsv.gz"),
                        sep="\t", dtype=str).fillna("")
    sym_to_up, up_to_sym = {}, {}
    for entry, sym in zip(up_df["Entry"], up_df["Gene Names (primary)"]):
        uid, s = entry.strip(), sym.strip().upper()
        if s:
            sym_to_up.setdefault(s, uid)
            up_to_sym[uid] = s

    def cls_text(txt) -> set:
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

    df_hpa_sub = pd.read_csv(os.path.join(WORK_DIR, "subcellular_location.tsv"), sep="\t")
    df_hpa_sub["uniprot_id"] = df_hpa_sub["Gene name"].astype(str).str.upper().str.strip().map(sym_to_up)
    df_hpa_sub = df_hpa_sub.dropna(subset=["uniprot_id"]).copy()
    hpa_enh = df_hpa_sub[df_hpa_sub["Reliability"].isin({"Enhanced", "Supported"})].copy()
    loc_hpa = dict(zip(
        hpa_enh["uniprot_id"],
        [cls_text(f"{m};{a}") for m, a in zip(hpa_enh["Main location"], hpa_enh["Additional location"])],
    ))

    up_sub_df = pd.read_csv(os.path.join(WORK_DIR, "uniprot_subcellular.tsv.gz"),
                            sep="\t", dtype=str).fillna("")
    loc_uni = {}
    for _, r in up_sub_df.iterrows():
        txt = r.iloc[1] if len(r) > 1 else ""
        if str(txt).strip():
            loc_uni[r["Entry"].strip()] = cls_text(txt)
    loc_rescued = dict(loc_uni)
    loc_rescued.update(loc_hpa)

    df_hpa_norm = pd.read_csv(os.path.join(WORK_DIR, "normal_ihc_data.tsv"), sep="\t")
    df_hpa_norm["uniprot_id"] = df_hpa_norm["Gene name"].astype(str).str.upper().str.strip().map(sym_to_up)
    df_hpa_norm = df_hpa_norm.dropna(subset=["uniprot_id"]).copy()

    vital_organs = ["bone marrow", "heart muscle", "liver", "kidney", "cerebral cortex"]
    ihc_map = {"Not detected": 0.0, "Low": 1.0, "Medium": 2.0, "High": 3.0}
    hpa_v = df_hpa_norm[df_hpa_norm["Tissue"].astype(str).str.lower().str.strip().isin(vital_organs)].copy()
    hpa_v["Tissue_lower"] = hpa_v["Tissue"].astype(str).str.lower().str.strip()
    hpa_v["ihc_score"] = hpa_v["Level"].map(ihc_map).fillna(0.0) / 3.0
    per_organ = hpa_v.groupby(["uniprot_id", "Tissue_lower"])["ihc_score"].max()
    vital_pen = per_organ.groupby("uniprot_id").sum().div(len(vital_organs)).rename("vital_ihc_penalty").reset_index()
    vital_max = per_organ.groupby("uniprot_id").max().rename("vital_ihc_max").reset_index()

    df_pax = pd.read_csv(os.path.join(WORK_DIR, "paxdb_uniprot_ppm.csv"))
    dep_tbl = pd.read_csv(os.path.join(WORK_DIR, "depmap_5cohorts.csv"))
    chembl_cache = pd.read_csv(os.path.join(WORK_DIR, "chembl_pchembl_cache.csv")).dropna(subset=["pchembl_value"])
    chembl_p_map = dict(zip(chembl_cache["uniprot_id"], chembl_cache["pchembl_value"]))

    df_pharos = pd.read_csv(os.path.join(WORK_DIR, "pharos_tclin_tchem.csv"))

    def calc_l_pharos(row):
        if row["tdl"] == "Tclin":
            return float(np.clip(0.85 + 0.15 * np.log10(row["drug_count"] + 1) / 1.5, 0.85, 1.0))
        return float(np.clip(0.45 + 0.40 * np.log10(row["ligand_count"] + 1) / 3.0, 0.45, 0.85))

    df_pharos["L_pharos"] = df_pharos.apply(calc_l_pharos, axis=1)
    df_pharos["L_ch"] = df_pharos["uniprot_id"].map(
        lambda u: float(np.clip((chembl_p_map[u] - 5.0) / 4.0, 0.0, 1.0)) if u in chembl_p_map else np.nan
    )
    df_pharos["L_score"] = df_pharos["L_ch"].fillna(df_pharos["L_pharos"])
    extra = [
        {"uniprot_id": u, "sym": up_to_sym.get(u, ""), "tdl": "ChEMBL", "ligand_count": 1,
         "drug_count": 0, "L_pharos": np.nan,
         "L_ch": float(np.clip((v - 5.0) / 4.0, 0, 1)),
         "L_score": float(np.clip((v - 5.0) / 4.0, 0, 1))}
        for u, v in chembl_p_map.items() if u not in set(df_pharos["uniprot_id"])
    ]
    if extra:
        df_pharos = pd.concat([df_pharos, pd.DataFrame(extra)], ignore_index=True)
    df_pharos = df_pharos[df_pharos["uniprot_id"].isin(set(up_to_sym.keys()))].copy()

    cptac_names = ["BRCA", "UCEC", "CCRCC", "PDAC", "LUAD"]
    cohort_dfs = {c: pd.read_csv(os.path.join(WORK_DIR, f"cptac_{c}_harmonized.csv"))
                  for c in cptac_names}

    log(f"[{time.time()-T0:.1f}s] loaded | loc={len(loc_rescued)} "
        f"pharos={len(df_pharos)} pax={len(df_pax)} dep={len(dep_tbl)} "
        f"| ER(P03372)={sorted(loc_rescued.get('P03372', set()))}")
    return dict(up_to_sym=up_to_sym, loc=loc_rescued, loc_hpa=loc_hpa, loc_uni=loc_uni,
                vital_pen=vital_pen, vital_max=vital_max, df_pax=df_pax, dep_tbl=dep_tbl,
                df_pharos=df_pharos, cohort_dfs=cohort_dfs, cptac_names=cptac_names)


KNOWN_POSITIVE_PAIRS = [("P10275", "O60885"), ("P03372", "O60885"), ("P10275", "Q92793"),
                        ("P10275", "Q09472"), ("P04637", "P53350")]
PAIR_LABELS = {("P10275", "O60885"): "AR-BRD4", ("P03372", "O60885"): "ER-BRD4",
               ("P10275", "Q92793"): "AR-CBP", ("P10275", "Q09472"): "AR-p300",
               ("P04637", "P53350"): "p53-PLK1"}
NEG_SECRETED_TPS = {"P02768", "P02787", "P02751", "P04114", "P00738", "P02679",
                    "P01009", "P48061", "P01024", "P02765", "P02790", "P01023"}


def score_unbiased(D, cname, use_hybrid=False):
    """Verbatim port of run_p2_upgrades.py::score_unbiased (PaxDb abundance)."""
    dfc = D["cohort_dfs"][cname].copy()
    loc_map, abund_df = D["loc"], D["df_pax"]
    dep_tbl, df_pharos = D["dep_tbl"], D["df_pharos"]

    tp = dfc.merge(D["vital_pen"], on="uniprot_id", how="left").merge(D["vital_max"], on="uniprot_id", how="left")
    tp["vital_ihc_penalty"] = tp["vital_ihc_penalty"].fillna(0.0)
    tp["vital_ihc_max"] = tp["vital_ihc_max"].fillna(0.0)
    tp["S_spec"] = np.clip(tp["log2fc_tumor_vs_nat"] / 3.0, 0.0, 1.0) * (1.0 - tp["vital_ihc_penalty"])
    tp = tp.merge(dep_tbl[["uniprot_id", "chronos_pan"]].rename(columns={"chronos_pan": "TP_chronos_pan"}),
                  on="uniprot_id", how="left")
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
    ep = ep.merge(dfc[["uniprot_id", "log2fc_tumor_vs_nat"]].rename(columns={"log2fc_tumor_vs_nat": "ep_fc"}),
                  on="uniprot_id", how="left")
    ep["ab"] = ep["log2_paxdb_ppm"] + (ep["ep_fc"].fillna(0.0) if use_hybrid else 0.0)
    ep = ep.merge(df_pharos[["uniprot_id", "L_score"]], on="uniprot_id")
    ep = ep[ep["uniprot_id"].isin(loc_map)].copy()
    ep = ep[((ep["L_score"] >= 0.45) & (ep["S_ess"] >= 0.25)) | (ep["uniprot_id"].isin(bm_eps))].copy()

    tp, ep = tp.reset_index(drop=True), ep.reset_index(drop=True)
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
        t_nuc, t_cyt = "Nucleus" in tl, "Cytosol" in tl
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
    wsum = (0.40 * tp["S_spec"].values[tp_idx]
            + 0.30 * ep["S_ess"].values[ep_idx]
            + 0.30 * S_lig)
    score_base = G_loc * G_st * wsum
    safe_mult = 1.0 - tp["TP_S_ess"].values[tp_idx]
    return pd.DataFrame({
        "TP_uniprot_id": tp["uniprot_id"].values[tp_idx],
        "EP_uniprot_id": ep["uniprot_id"].values[ep_idx],
        "G_loc": G_loc, "G_stoich": G_st, "wsum_ungated": wsum,
        "safe_mult": safe_mult,
        "RIPTAC_Score": score_base,
        "RIPTAC_Score_Safe": score_base * safe_mult,
    })


def metrics(scores, y):
    auc = float(roc_auc_score(y, scores))
    _, mwp = mannwhitneyu(scores[y == 1], scores[y == 0], alternative="greater")
    return {"AUROC": auc, "MannWhitney_p": float(mwp), "N_pos": int(y.sum()),
            "N_total": int(len(y))}


def main() -> int:
    if not os.path.isdir(WORK_DIR):
        log(f"ERROR: RIPTAC_WORK_DIR not found: {WORK_DIR}")
        return 2
    D = load()
    published = json.load(open(os.path.join(REPO, "results", "riptac_p2_summary.json")))
    pset = set(KNOWN_POSITIVE_PAIRS)

    out = {"work_dir_fingerprint": {}, "cohorts": {}}
    mismatches = []

    log("\n" + "=" * 92)
    log("STEP 1  Reproduce the published P2 numbers (correctness gate)")
    log("=" * 92)
    log(f"{'Cohort':<7} {'pairs':>9} {'n_pos':>5} | {'base':>17} | {'safe':>17} | {'hyb+safe':>17}")
    log(f"{'':<7} {'':>9} {'':>5} | {'repro   pub':>17} | {'repro   pub':>17} | {'repro   pub':>17}")
    log("-" * 92)

    scored = {}
    for c in D["cptac_names"]:
        df_b = score_unbiased(D, c, use_hybrid=False)
        df_h = score_unbiased(D, c, use_hybrid=True)
        y = np.array([1 if (t, e) in pset else 0
                      for t, e in zip(df_b["TP_uniprot_id"], df_b["EP_uniprot_id"])])
        scored[c] = (df_b, df_h, y)

        m_base = metrics(df_b["RIPTAC_Score"].values, y)
        m_safe = metrics(df_b["RIPTAC_Score_Safe"].values, y)
        m_hyb = metrics(df_h["RIPTAC_Score_Safe"].values, y)
        pub = published["cohorts"][c]

        row = f"{c:<7} {len(df_b):>9,} {int(y.sum()):>5} |"
        for key, m in (("base", m_base), ("safe", m_safe), ("hybrid_safe", m_hyb)):
            p = pub[key]["AUROC"]
            row += f" {m['AUROC']:>6.3f} {p:>6.3f} |"
            if abs(m["AUROC"] - p) > 0.01:
                mismatches.append(f"{c}/{key}: repro {m['AUROC']:.4f} vs published {p:.4f}")
        log(row)
        out["cohorts"][c] = {"reproduced": {"base": m_base, "safe": m_safe, "hybrid_safe": m_hyb},
                             "published": {k: pub[k]["AUROC"] for k in ("base", "safe", "hybrid_safe")}}

    log("-" * 92)
    if mismatches:
        log("REPRODUCTION FAILED -- not reporting controls:")
        for m in mismatches:
            log(f"  {m}")
        return 1
    log("All 15 published AUROCs reproduced within 0.01. Controls below are trustworthy.")

    log("\n" + "=" * 92)
    log("STEP 2  THE CONTROL: what does the bare localization gate achieve alone?")
    log("=" * 92)
    log(f"{'Cohort':<7} {'n_pos':>5} {'G_loc only':>11} {'G_loc*G_st':>11} "
        f"{'no gates':>10} {'published safe':>15} {'gain over gate':>15}")
    log("-" * 92)

    gains = []
    for c in D["cptac_names"]:
        df_b, _, y = scored[c]
        m_gate = metrics(df_b["G_loc"].values, y)
        m_gates = metrics((df_b["G_loc"] * df_b["G_stoich"]).values, y)
        m_nog = metrics(df_b["wsum_ungated"].values, y)
        safe_auc = out["cohorts"][c]["reproduced"]["safe"]["AUROC"]
        gain = safe_auc - m_gate["AUROC"]
        gains.append(gain)
        log(f"{c:<7} {int(y.sum()):>5} {m_gate['AUROC']:>11.3f} {m_gates['AUROC']:>11.3f} "
            f"{m_nog['AUROC']:>10.3f} {safe_auc:>15.3f} {gain:>+15.3f}")
        out["cohorts"][c]["controls"] = {
            "gate_only_G_loc": m_gate,
            "gates_only_G_loc_x_G_stoich": m_gates,
            "ungated_weighted_sum": m_nog,
            "gain_of_safe_over_gate_only": float(gain),
        }
        frac = {v: float((df_b["G_loc"].values == v).mean()) for v in (0.0, 0.6, 1.0)}
        out["cohorts"][c]["G_loc_distribution"] = frac

    log("-" * 92)
    log(f"Mean gain of the full Safe-TP model over the bare gate: {np.mean(gains):+.3f}")
    log(f"Range: {min(gains):+.3f} to {max(gains):+.3f}")

    log("\n" + "=" * 92)
    log("STEP 3  G_loc distribution over the pair universe")
    log("=" * 92)
    log(f"{'Cohort':<7} {'G_loc=0':>10} {'G_loc=0.6':>11} {'G_loc=1.0':>11}   "
        f"(a positive at G_loc=1 beats every 0 and 0.6 pair by construction)")
    log("-" * 92)
    for c in D["cptac_names"]:
        f = out["cohorts"][c]["G_loc_distribution"]
        log(f"{c:<7} {f[0.0]:>9.1%} {f[0.6]:>11.1%} {f[1.0]:>11.1%}")

    out["verdict_inputs"] = {"mean_gain_over_gate_only": float(np.mean(gains)),
                             "min_gain": float(min(gains)), "max_gain": float(max(gains))}
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=2)
    log(f"\nWrote {os.path.relpath(OUT, REPO)}  [{time.time()-T0:.1f}s]")
    return 0


if __name__ == "__main__":
    sys.exit(main())
