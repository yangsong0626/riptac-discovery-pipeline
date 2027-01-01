#!/usr/bin/env python3
"""
Gate-definition robustness analysis.

The published joint sensitivity analysis (run_sens) perturbs only the three soft
weights w_spec/w_ess/w_lig by +/-0.15 while holding gate = G_loc * G_stoich
fixed. The gate-only control (audit/run_gate_only_control.py) showed the gates
supply 85-92% of the above-chance discrimination, so that analysis reports the
robustness of a ~10% contribution and its near-unity Spearman rho is guaranteed
a priori.

This script perturbs what actually matters:

  1. The hard-coded subcellular compartment compatibility rules behind G_loc
     -- the cytosol->nucleus allowance (published value 0.6), its direction,
     whether Membrane_Other counts as cytosol-accessible, and the secreted veto.

  2. The logistic slope k (published 1.5) and midpoint theta (published 0.0)
     of G_stoich = sigmoid(k * (log2_TP/EP - theta)).

  3. The subcellular annotation SOURCE (merged HPA+UniProt vs. either alone).
     Reported separately: changing the source changes which proteins are
     localized at all, hence the pair universe, so cross-universe rank
     correlations are not meaningful.

and measures two things the published analysis never asked about:

  * whether the RANKING is stable (Spearman rho over the full pair list,
    Jaccard overlap of the top 100) -- the discovery output is a ranking, so
    this is what the nominations actually rest on;
  * whether the published discovery pairs (NNMT-KIF11, SFN-PLK1, CASP3-KIF11
    and the rest of the RRA top 15) stay where the manuscript puts them.

AUROC is reported too, but it rests on <=5 benchmark positives (1 in PDAC/LUAD)
and is the weaker readout; do not let it drive the conclusion.

Usage:
    RIPTAC_WORK_DIR=/path/to/RIPTAC_Data python3 audit/run_gate_perturbation.py

Requires: numpy, pandas, scipy, scikit-learn. No network.
"""

from __future__ import annotations

import csv
import itertools
import json
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run_gate_only_control import (  # noqa: E402
    KNOWN_POSITIVE_PAIRS, NEG_SECRETED_TPS, WORK_DIR, load,
)

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_JSON = os.path.join(REPO, "results", "P2_gate_perturbation.json")
OUT_CSV = os.path.join(REPO, "results", "P2_gate_perturbation_grid.csv")

T0 = time.time()

# Published gate parameters.
BASE_RULE = "v4_published"
BASE_K, BASE_THETA = 1.5, 0.0

K_GRID = [0.5, 1.0, 1.5, 2.0, 3.0]
THETA_GRID = [-2.0, -1.0, 0.0, 1.0, 2.0]

# Compartment-rule variants. Each is (bridge value cytosol->nucleus,
# symmetric bridge?, Membrane_Other counts as cytosol?, secreted veto?).
LOC_RULES = {
    "v4_published":        dict(bridge=0.6, symmetric=False, memb_as_cyt=False, secreted_veto=True),
    "strict_match_only":   dict(bridge=0.0, symmetric=False, memb_as_cyt=False, secreted_veto=True),
    "bridge_0.3":          dict(bridge=0.3, symmetric=False, memb_as_cyt=False, secreted_veto=True),
    "bridge_1.0":          dict(bridge=1.0, symmetric=False, memb_as_cyt=False, secreted_veto=True),
    "symmetric_bridge":    dict(bridge=0.6, symmetric=True,  memb_as_cyt=False, secreted_veto=True),
    "membrane_permissive": dict(bridge=0.6, symmetric=False, memb_as_cyt=True,  secreted_veto=True),
    "no_secreted_veto":    dict(bridge=0.6, symmetric=False, memb_as_cyt=False, secreted_veto=False),
}


def log(msg: str = "") -> None:
    print(msg, flush=True)


# --------------------------------------------------------------------------
# Per-cohort TP/EP tables, built once; gates applied afterwards.
# --------------------------------------------------------------------------
def build_tables(D, cname, loc_map):
    dfc = D["cohort_dfs"][cname].copy()
    abund_df, dep_tbl, df_pharos = D["df_pax"], D["dep_tbl"], D["df_pharos"]

    tp = dfc.merge(D["vital_pen"], on="uniprot_id", how="left").merge(D["vital_max"], on="uniprot_id", how="left")
    tp["vital_ihc_penalty"] = tp["vital_ihc_penalty"].fillna(0.0)
    tp["S_spec"] = np.clip(tp["log2fc_tumor_vs_nat"] / 3.0, 0.0, 1.0) * (1.0 - tp["vital_ihc_penalty"])
    tp = tp.merge(dep_tbl[["uniprot_id", "chronos_pan"]].rename(columns={"chronos_pan": "TP_chronos_pan"}),
                  on="uniprot_id", how="left")
    tp["TP_chronos_pan"] = tp["TP_chronos_pan"].fillna(0.0)
    tp["TP_S_ess"] = 1.0 / (1.0 + np.exp(4.0 * (tp["TP_chronos_pan"] + 0.75)))
    tp = tp.merge(abund_df[["uniprot_id", "log2_paxdb_ppm"]], on="uniprot_id")
    tp["ab"] = tp["log2_paxdb_ppm"]
    tp = tp.merge(df_pharos[["uniprot_id", "L_score", "tdl"]], on="uniprot_id")
    tp = tp[tp["uniprot_id"].isin(loc_map)].copy()
    bm_tps = {"P10275", "P03372", "P04637"} | NEG_SECRETED_TPS
    bm_eps = {"O60885", "Q92793", "Q09472", "P53350"}
    tp = tp[(tp["L_score"] >= 0.45) | (tp["uniprot_id"].isin(bm_tps))].copy()

    ep = dep_tbl[["uniprot_id", "chronos_pan", f"chronos_{cname}"]].copy()
    ep["chronos_eff"] = 0.5 * ep["chronos_pan"] + 0.5 * ep[f"chronos_{cname}"]
    ep["S_ess"] = 1.0 / (1.0 + np.exp(4.0 * (ep["chronos_eff"] + 0.75)))
    ep = ep.merge(abund_df[["uniprot_id", "log2_paxdb_ppm"]], on="uniprot_id")
    ep["ab"] = ep["log2_paxdb_ppm"]
    ep = ep.merge(df_pharos[["uniprot_id", "L_score"]], on="uniprot_id")
    ep = ep[ep["uniprot_id"].isin(loc_map)].copy()
    ep = ep[((ep["L_score"] >= 0.45) & (ep["S_ess"] >= 0.25)) | (ep["uniprot_id"].isin(bm_eps))].copy()

    tp, ep = tp.reset_index(drop=True), ep.reset_index(drop=True)
    n_tp, n_ep = len(tp), len(ep)
    tp_idx = np.repeat(np.arange(n_tp), n_ep)
    ep_idx = np.tile(np.arange(n_ep), n_tp)
    keep = tp["uniprot_id"].values[tp_idx] != ep["uniprot_id"].values[ep_idx]
    tp_idx, ep_idx = tp_idx[keep], ep_idx[keep]

    def flags(df):
        comps = [loc_map[u] for u in df["uniprot_id"].values]
        return (np.array(["Nucleus" in c for c in comps]),
                np.array(["Cytosol" in c for c in comps]),
                np.array(["Secreted" in c for c in comps]),
                np.array(["Membrane_Other" in c for c in comps]))

    sym = D["up_to_sym"]
    return dict(
        tp=tp, ep=ep, tp_idx=tp_idx, ep_idx=ep_idx, n_tp=n_tp, n_ep=n_ep,
        tp_flags=flags(tp), ep_flags=flags(ep),
        log2_r=tp["ab"].values[tp_idx] - ep["ab"].values[ep_idx],
        wsum=(0.40 * tp["S_spec"].values[tp_idx]
              + 0.30 * ep["S_ess"].values[ep_idx]
              + 0.30 * np.sqrt(tp["L_score"].values[tp_idx] * ep["L_score"].values[ep_idx])),
        safe_mult=1.0 - tp["TP_S_ess"].values[tp_idx],
        tp_up=tp["uniprot_id"].values[tp_idx],
        ep_up=ep["uniprot_id"].values[ep_idx],
        pair_key=np.array([f"{sym.get(t, t)}-{sym.get(e, e)}"
                           for t, e in zip(tp["uniprot_id"].values[tp_idx],
                                           ep["uniprot_id"].values[ep_idx])]),
    )


def gloc_matrix(tbl, rule):
    """Vectorized G_loc under a compartment-rule variant."""
    t_nuc, t_cyt, t_sec, t_memb = tbl["tp_flags"]
    e_nuc, e_cyt, e_sec, e_memb = tbl["ep_flags"]

    if rule["memb_as_cyt"]:
        t_cyt = t_cyt | t_memb
        e_cyt = e_cyt | e_memb

    match = (t_nuc[:, None] & e_nuc[None, :]) | (t_cyt[:, None] & e_cyt[None, :])
    bridge = t_cyt[:, None] & e_nuc[None, :]
    if rule["symmetric"]:
        bridge = bridge | (t_nuc[:, None] & e_cyt[None, :])

    M = np.where(match, 1.0, np.where(bridge, rule["bridge"], 0.0)).astype(np.float32)
    if rule["secreted_veto"]:
        M *= (~(t_sec[:, None] | e_sec[None, :])).astype(np.float32)
    return M[tbl["tp_idx"], tbl["ep_idx"]]


def score(tbl, g_loc, k, theta):
    g_st = 1.0 / (1.0 + np.exp(-k * (tbl["log2_r"] - theta)))
    return g_loc * g_st * tbl["wsum"] * tbl["safe_mult"]


def published_discovery_pairs() -> list[str]:
    path = os.path.join(REPO, "results", "P2_Unbiased_RRA_SafeTP_Top15.csv")
    keys = []
    with open(path) as fh:
        for row in csv.DictReader(fh):
            keys.append(row["pair_key"].replace("\u2013", "-").replace("\u2014", "-"))
    return keys


def pct_of(keys_index, scores, wanted):
    """Rank percentile (0 = best) of each wanted pair_key under `scores`."""
    order = np.argsort(-scores, kind="stable")
    rank_of_row = np.empty(len(scores), dtype=np.int64)
    rank_of_row[order] = np.arange(len(scores))
    out = {}
    for key in wanted:
        rows = keys_index.get(key)
        if rows:
            out[key] = float(rank_of_row[rows[0]] + 1) / len(scores) * 100.0
    return out


def main() -> int:
    if not os.path.isdir(WORK_DIR):
        log(f"ERROR: RIPTAC_WORK_DIR not found: {WORK_DIR}")
        return 2

    D = load()
    cohorts = D["cptac_names"]
    pset = set(KNOWN_POSITIVE_PAIRS)
    disc = published_discovery_pairs()
    log(f"\nTracking {len(disc)} published RRA discovery pairs: {', '.join(disc[:5])}, ...")

    grid_rows = []
    out = {"published_gate": {"rule": BASE_RULE, "k": BASE_K, "theta": BASE_THETA},
           "k_grid": K_GRID, "theta_grid": THETA_GRID,
           "loc_rules": LOC_RULES, "cohorts": {}}

    for cname in cohorts:
        tbl = build_tables(D, cname, D["loc"])
        y = np.array([1 if (t, e) in pset else 0 for t, e in zip(tbl["tp_up"], tbl["ep_up"])])
        keys_index: dict[str, list[int]] = {}
        for i, key in enumerate(tbl["pair_key"]):
            keys_index.setdefault(key, []).append(i)

        gloc_cache = {name: gloc_matrix(tbl, r) for name, r in LOC_RULES.items()}
        base_scores = score(tbl, gloc_cache[BASE_RULE], BASE_K, BASE_THETA)
        base_top100 = set(np.argsort(-base_scores, kind="stable")[:100])
        base_auc = float(roc_auc_score(y, base_scores))
        base_disc = pct_of(keys_index, base_scores, disc)

        log(f"\n[{cname}] pairs={len(base_scores):,} n_pos={int(y.sum())} "
            f"baseline AUROC={base_auc:.3f} | {time.time()-T0:.0f}s")

        per_cohort = {"n_pairs": int(len(base_scores)), "n_pos": int(y.sum()),
                      "baseline_AUROC": base_auc,
                      "baseline_discovery_pct": base_disc, "variants": []}

        for rule_name, k, theta in itertools.product(LOC_RULES, K_GRID, THETA_GRID):
            s = score(tbl, gloc_cache[rule_name], k, theta)
            is_base = (rule_name == BASE_RULE and k == BASE_K and theta == BASE_THETA)
            auc = float(roc_auc_score(y, s))
            rho = 1.0 if is_base else float(spearmanr(base_scores, s).statistic)
            top100 = set(np.argsort(-s, kind="stable")[:100])
            jac = len(base_top100 & top100) / len(base_top100 | top100)
            dpct = pct_of(keys_index, s, disc)
            common = [k_ for k_ in dpct if k_ in base_disc]
            med = float(np.median([dpct[k_] for k_ in common])) if common else float("nan")
            worst = float(np.max([dpct[k_] for k_ in common])) if common else float("nan")
            in_top01 = sum(1 for k_ in common if dpct[k_] <= 0.1)

            rec = {"loc_rule": rule_name, "k": k, "theta": theta, "AUROC": auc,
                   "spearman_rho_vs_published": rho, "top100_jaccard": jac,
                   "discovery_median_pct": med, "discovery_worst_pct": worst,
                   "discovery_n_in_top_0.1pct": in_top01,
                   "n_discovery_tracked": len(common)}
            per_cohort["variants"].append(rec)
            grid_rows.append({"cohort": cname, **rec})

        out["cohorts"][cname] = per_cohort

    # ---------------------------------------------------------------- report
    df = pd.DataFrame(grid_rows)
    df.to_csv(OUT_CSV, index=False)

    log("\n" + "=" * 96)
    log("A. G_stoich slope/midpoint sweep, published compartment rule")
    log("=" * 96)
    sub = df[df["loc_rule"] == BASE_RULE]
    log(f"{'Cohort':<7} {'AUROC range':>16} {'rho min':>9} {'top100 Jaccard':>16} "
        f"{'discovery median pct':>22}")
    log("-" * 96)
    for c in cohorts:
        d = sub[sub["cohort"] == c]
        log(f"{c:<7} {d['AUROC'].min():>7.3f}-{d['AUROC'].max():<8.3f} "
            f"{d['spearman_rho_vs_published'].min():>9.3f} "
            f"{d['top100_jaccard'].min():>7.2f}-{d['top100_jaccard'].max():<8.2f} "
            f"{d['discovery_median_pct'].min():>10.3f}-{d['discovery_median_pct'].max():<10.3f}")

    log("\n" + "=" * 96)
    log("B. Compartment-rule variants at the published k=1.5, theta=0")
    log("=" * 96)
    sub2 = df[(df["k"] == BASE_K) & (df["theta"] == BASE_THETA)]
    log(f"{'Rule':<21} {'AUROC (min-max)':>17} {'rho min':>9} {'Jaccard min':>12} "
        f"{'disc. median pct':>18}")
    log("-" * 96)
    for rule in LOC_RULES:
        d = sub2[sub2["loc_rule"] == rule]
        log(f"{rule:<21} {d['AUROC'].min():>7.3f}-{d['AUROC'].max():<9.3f} "
            f"{d['spearman_rho_vs_published'].min():>9.3f} "
            f"{d['top100_jaccard'].min():>12.2f} "
            f"{d['discovery_median_pct'].min():>8.3f}-{d['discovery_median_pct'].max():<9.3f}")

    log("\n" + "=" * 96)
    log("C. Full grid, worst case per cohort (175 variants each)")
    log("=" * 96)
    log(f"{'Cohort':<7} {'AUROC min':>10} {'rho min':>9} {'Jaccard min':>12} "
        f"{'disc worst pct':>15}   worst-case variant")
    log("-" * 96)
    for c in cohorts:
        d = df[df["cohort"] == c]
        w = d.loc[d["top100_jaccard"].idxmin()]
        log(f"{c:<7} {d['AUROC'].min():>10.3f} {d['spearman_rho_vs_published'].min():>9.3f} "
            f"{d['top100_jaccard'].min():>12.2f} {d['discovery_worst_pct'].max():>15.2f}   "
            f"{w['loc_rule']}, k={w['k']}, theta={w['theta']}")

    log("\n" + "=" * 96)
    log("D. Does the published discovery list survive? (pairs held in top 0.1%)")
    log("=" * 96)
    log(f"{'Cohort':<7} {'tracked':>8} {'published gate':>15} {'grid min':>10} "
        f"{'grid median':>12}   fraction of variants keeping >=half")
    log("-" * 96)
    for c in cohorts:
        d = df[df["cohort"] == c]
        n_tracked = int(d["n_discovery_tracked"].max())
        at_base = int(d[(d["loc_rule"] == BASE_RULE) & (d["k"] == BASE_K)
                        & (d["theta"] == BASE_THETA)]["discovery_n_in_top_0.1pct"].iloc[0])
        keep_half = float((d["discovery_n_in_top_0.1pct"] >= max(1, n_tracked // 2)).mean())
        log(f"{c:<7} {n_tracked:>8} {at_base:>15} "
            f"{int(d['discovery_n_in_top_0.1pct'].min()):>10} "
            f"{d['discovery_n_in_top_0.1pct'].median():>12.1f}   {keep_half:>6.0%}")

    # ------------------------------------------------- annotation-source axis
    log("\n" + "=" * 96)
    log("E. Subcellular annotation source (changes the pair universe)")
    log("=" * 96)
    src = {}
    hpa_only = {u: c for u, c in D["loc"].items() if u in D["loc_hpa"]}
    uni_only = D["loc_uni"]
    for name, loc_map in (("merged (published)", D["loc"]), ("HPA Enh/Supp only", hpa_only),
                          ("UniProt only", uni_only)):
        row = {}
        for cname in cohorts:
            t = build_tables(D, cname, loc_map)
            if len(t["tp_idx"]) == 0:
                row[cname] = None
                continue
            yy = np.array([1 if (a, b) in pset else 0 for a, b in zip(t["tp_up"], t["ep_up"])])
            s = score(t, gloc_matrix(t, LOC_RULES[BASE_RULE]), BASE_K, BASE_THETA)
            row[cname] = {"n_pairs": int(len(s)), "n_pos": int(yy.sum()),
                          "AUROC": float(roc_auc_score(yy, s)) if yy.sum() else None}
        src[name] = row
        parts = []
        for c in cohorts:
            r = row[c]
            if r is None:
                parts.append(c + ":-")
                continue
            auc_s = "{:.3f}".format(r["AUROC"]) if r["AUROC"] is not None else "  -  "
            parts.append("{}:{}k/n{}/{}".format(c, r["n_pairs"] // 1000, r["n_pos"], auc_s))
        cells = " ".join(parts)
        log(f"{name:<20} {cells}")
    log("\n(cohort:pairs/n_pos/AUROC -- n_pos falls when a benchmark protein loses its annotation)")
    out["annotation_source"] = src

    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)
    with open(OUT_JSON, "w") as fh:
        json.dump(out, fh, indent=2)
    log(f"\nWrote {os.path.relpath(OUT_JSON, REPO)} and "
        f"{os.path.relpath(OUT_CSV, REPO)}  [{time.time()-T0:.0f}s]")
    return 0


if __name__ == "__main__":
    sys.exit(main())
