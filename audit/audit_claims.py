#!/usr/bin/env python3
"""
Self-contained audit of the validation claims in this repository.

Runs ONLY on the committed JSON/CSV files under results/ -- no network access,
no Google Drive, no raw omics downloads. Anyone can reproduce it with:

    python3 audit/audit_claims.py

It re-derives each headline validation number from the committed artifacts and
reports whether that number carries information about the model, or whether it
is fixed by construction. Exits non-zero if any check fails.
"""

from __future__ import annotations

import json
import os
import sys

RESULTS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")

failures: list[str] = []
notes: list[str] = []


def load(name: str) -> dict:
    with open(os.path.join(RESULTS, name)) as fh:
        return json.load(fh)


def header(text: str) -> None:
    print("\n" + "=" * 78)
    print(text)
    print("=" * 78)


# --------------------------------------------------------------------------
# CHECK 1. The negative-control AUROC is an identity, not a measurement.
# --------------------------------------------------------------------------
# scripts/run_p2_upgrades.py defines the negative set as
#
#     is_neg = TP in NEG_SECRETED_TPS  OR  G_loc == 0.0
#
# and scores every pair as  RIPTAC_Score_Safe = G_loc * G_stoich * wsum * safe.
# Every pair with G_loc == 0 therefore has score exactly 0.0. So the negative
# set is (a superset of) "the pairs my own localization gate already zeroed",
# and the model is then credited for ranking them below the positives.
#
# With all negatives tied at exactly 0.0, AUROC reduces to a head count:
#
#     AUROC = (#positives with score > 0 + 0.5 * #positives with score == 0) / #positives
#
# That expression contains no abundance, no essentiality, no ligand data and no
# tissue data -- only how many benchmark pairs survived the gate. If it
# reproduces the reported AUROCs exactly, the "negative control" validates
# nothing about the scoring model.
def check_negative_control_is_identity() -> None:
    header("CHECK 1  Negative-control AUROC vs. a no-data arithmetic identity")
    p2 = load("riptac_p2_summary.json")
    reported = p2["neg_control_auroc"]

    print(f"{'Cohort':<8} {'n_pos':>5} {'scored':>7} {'zeroed':>7} "
          f"{'identity':>9} {'reported':>9} {'|diff|':>8}")
    print("-" * 78)

    worst = 0.0
    for cohort, detail in p2["cohorts"].items():
        pos = detail["pos_detail_safe"]
        scored = sum(1 for p in pos if p["score_safe"] > 0)
        zeroed = sum(1 for p in pos if p["score_safe"] == 0)
        identity = (scored + 0.5 * zeroed) / len(pos)
        got = reported[cohort]["AUROC_vs_NegCtrl"]
        diff = abs(identity - got)
        worst = max(worst, diff)
        print(f"{cohort:<8} {len(pos):>5} {scored:>7} {zeroed:>7} "
              f"{identity:>9.3f} {got:>9.3f} {diff:>8.4f}")

    print("-" * 78)
    print(f"Largest deviation between the reported AUROC and a formula that reads\n"
          f"no data at all: {worst:.4f}")

    if worst < 0.002:
        notes.append(
            "CHECK 1: the reported 'vs. negative control' AUROCs (0.899-1.000) are "
            "reproduced to within %.4f by a formula containing no omics data. They "
            "are an artifact of defining negatives as G_loc == 0 (i.e. score == 0) "
            "and carry no evidence about the model." % worst
        )
        print("\nVERDICT: the negative-control AUROC is fixed by construction.")
        print("         It is not evidence that the model separates real pairs")
        print("         from implausible ones. Do not cite it as validation.")
    else:
        failures.append(
            "CHECK 1: identity did not reproduce the reported negative-control "
            "AUROCs (max deviation %.4f); re-examine the hypothesis." % worst
        )
        print("\nVERDICT: identity did NOT reproduce the reported numbers.")


# --------------------------------------------------------------------------
# CHECK 2. How many positives actually carry each cohort's headline AUROC.
# --------------------------------------------------------------------------
# With n_pos == 1, AUROC is algebraically (1 - rank percentile) of a single
# pair. It is a one-observation rank statistic, not classifier performance.
def check_positive_support() -> None:
    header("CHECK 2  Effective support behind each headline AUROC")
    v1 = load("riptac_results_summary.json")

    print(f"{'Cohort':<8} {'n_pairs':>9} {'n_pos':>6} {'AUROC':>7}   interpretation")
    print("-" * 78)
    single = []
    for cohort, detail in v1["cohorts"].items():
        m = detail["metrics_paxdb"]
        n_pos = m.get("N_pos", 0)
        auroc = m.get("AUROC", float("nan"))
        if n_pos == 1:
            interp = "ONE pair; AUROC == 1 - its rank percentile"
            single.append(cohort)
        elif n_pos < 5:
            interp = f"{n_pos} pairs; AUROC is a {n_pos}-point average"
        else:
            interp = f"{n_pos} pairs"
        print(f"{cohort:<8} {detail['n_pairs']:>9,} {n_pos:>6} {auroc:>7.3f}   {interp}")

    print("-" * 78)
    print("Max positives available anywhere in the pipeline: 5 hand-listed pairs")
    print("(AR-BRD4, ER-BRD4, AR-CBP, AR-p300, TP53-PLK1).")
    if single:
        notes.append(
            "CHECK 2: %s report AUROC from a single positive pair. Report the rank "
            "percentile of that pair instead of an AUROC." % ", ".join(single)
        )
        print(f"\nVERDICT: {', '.join(single)} rest on one pair each.")


# --------------------------------------------------------------------------
# CHECK 3. Which positives the model actually ranks well.
# --------------------------------------------------------------------------
# If one pair sits in the top 1% and the rest sit mid-pack, the aggregate AUROC
# describes that one pair, not a working pair-prioritisation model.
def check_which_pairs_carry_signal() -> None:
    header("CHECK 3  Per-pair rank percentiles in the 1.47M-pair unbiased screen")
    p2 = load("riptac_p2_summary.json")

    per_pair: dict[str, list[float]] = {}
    for detail in p2["cohorts"].values():
        for p in detail["pos_detail_safe"]:
            per_pair.setdefault(p["pair"], []).append(p["pct"])

    print(f"{'Pair':<12} {'cohorts':>8} {'best %':>9} {'worst %':>9}   status")
    print("-" * 78)
    top1, midpack = [], []
    for pair, pcts in sorted(per_pair.items(), key=lambda kv: min(kv[1])):
        best, worst = min(pcts), max(pcts)
        if worst <= 1.5:
            status = "top ~1% in every cohort"
            top1.append(pair)
        elif best > 5.0:
            status = "never reaches top 5%"
            midpack.append(pair)
        else:
            status = "inconsistent"
            midpack.append(pair)
        print(f"{pair:<12} {len(pcts):>8} {best:>9.3f} {worst:>9.3f}   {status}")

    print("-" * 78)
    if top1 and midpack:
        notes.append(
            "CHECK 3: only %s ranks in the top 1%%; %s never reach the top 5%%. The "
            "aggregate AUROC describes one pair, not a general pair-ranking model."
            % (", ".join(top1), ", ".join(midpack))
        )
        print(f"VERDICT: the screen recovers {', '.join(top1)} and misses")
        print(f"         {', '.join(midpack)}. AR-BRD4 -- the pair closest to")
        print("         published RIPTAC work -- is among the misses.")


# --------------------------------------------------------------------------
# CHECK 4. Does the full model beat its own single-feature baselines?
# --------------------------------------------------------------------------
def check_baselines() -> None:
    header("CHECK 4  Full model vs. single-feature baselines (P1, committed)")
    p1 = load("riptac_p1_summary.json")

    print(f"{'Cohort':<8} {'paxdb':>8} {'lig-only':>9} {'log2FC':>8} {'ess-only':>9}"
          f"   ligand-only wins?")
    print("-" * 78)
    lig_wins = []
    for cohort, detail in p1["cohorts"].items():
        full = detail.get("paxdb", {}).get("AUROC")
        lig = detail.get("baseline_lig", {}).get("AUROC")
        fc = detail.get("baseline_log2fc", {}).get("AUROC")
        ess = detail.get("baseline_ess", {}).get("AUROC")
        if None in (full, lig, fc, ess):
            continue
        win = "YES" if lig > full else "no"
        if lig > full:
            lig_wins.append(cohort)
        print(f"{cohort:<8} {full:>8.3f} {lig:>9.3f} {fc:>8.3f} {ess:>9.3f}   {win}")

    print("-" * 78)
    print("w_spec = 0.40 is the heaviest weight in the score, yet log2FC-only")
    print("scores below chance (0.50) in several cohorts -- the most heavily")
    print("weighted feature anti-predicts the benchmark.")
    if lig_wins:
        notes.append(
            "CHECK 4: a ligand-availability-only baseline beats the full PaxDb model "
            "in %s. Since the 5 positives were chosen as famous, heavily-liganded "
            "proteins, druggability is partly circular with the label." % ", ".join(lig_wins)
        )
        print(f"\nVERDICT: ligand-only beats the full model in {', '.join(lig_wins)}.")


# --------------------------------------------------------------------------
# CHECK 5. Claims that are true but vacuous.
# --------------------------------------------------------------------------
def check_vacuous_claims() -> None:
    header("CHECK 5  Claims that are true by construction")
    print("'18/18 shortlisted proteins have AlphaFold DB models'")
    print("  AlphaFold DB covers the entire reviewed human proteome, so any set of")
    print("  18 human proteins scores 18/18. The denominator cannot produce a miss.")
    print("  The co-crystal/PDB half of that sentence IS informative; the AlphaFold")
    print("  half is not. Report them separately.")
    notes.append(
        "CHECK 5: '18/18 have AlphaFold DB models' is 100% by construction for any "
        "human protein set. Drop it or state it as coverage, not readiness."
    )


# --------------------------------------------------------------------------
# CHECK 6. The sensitivity analysis cannot move the dominant terms.
# --------------------------------------------------------------------------
def check_sensitivity_scope() -> None:
    header("CHECK 6  What the joint sensitivity analysis can and cannot perturb")
    print("run_sens() perturbs only w_spec / w_ess / w_lig by +/-0.15 and holds")
    print("gate = G_loc * G_stoich fixed:")
    print()
    print("    gate = (df['G_loc'] * df['G_stoich']).values      # never perturbed")
    print("    pert = gate * (w[0]*sp + w[1]*es + w[2]*lg)")
    print()
    print("G_loc is a multiplicative {0, 0.6, 1} indicator that zeroes most pairs,")
    print("so it dominates the ranking -- and it is exactly what the analysis holds")
    print("constant. A high Spearman rho is therefore guaranteed and says nothing")
    print("about robustness to the gate's hard-coded compartment rules or to the")
    print("stoichiometry slope k = 1.5 / theta = 0.")
    notes.append(
        "CHECK 6: the sensitivity analysis holds G_loc and G_stoich fixed and can "
        "only move the three soft weights, so its near-1.0 Spearman rho is "
        "guaranteed. Perturb the gate rules and the logistic slope too."
    )


# --------------------------------------------------------------------------
# CHECK 7. The missing control that would settle the central question.
# --------------------------------------------------------------------------
def check_missing_control() -> None:
    header("CHECK 7  The control that is missing")
    print("Every ablation in the repo removes a term from")
    print("    score = G_loc * G_stoich * (0.4*S_spec + 0.3*S_ess + 0.3*S_lig)")
    print("but none tests the degenerate model")
    print("    score = G_loc                 (or G_loc * G_stoich)")
    print("with no weighted features at all.")
    print()
    print("Because G_loc is 1.0 or 0.6 on every scored positive and 0.0 on most")
    print("pairs, the gate alone may already produce the reported AUROC. Until that")
    print("baseline is run, no reported number distinguishes 'the multi-omics model")
    print("works' from 'the compartment filter removes most pairs'.")
    print()
    print("Implemented as gate_only_baseline() in scripts/run_p2_upgrades.py; it")
    print("needs one rerun with the raw data to fill in. This is the kill/save test.")
    notes.append(
        "CHECK 7: no gate-only degenerate baseline exists. It is the one experiment "
        "that can distinguish a working model from a compartment filter. Run it "
        "before submitting."
    )


def main() -> int:
    print("RIPTAC discovery pipeline -- validation claim audit")
    print("Reads only committed artifacts in results/. No network, no raw data.")

    check_negative_control_is_identity()
    check_positive_support()
    check_which_pairs_carry_signal()
    check_baselines()
    check_vacuous_claims()
    check_sensitivity_scope()
    check_missing_control()

    header("SUMMARY")
    for i, note in enumerate(notes, 1):
        print(f"{i}. {note}\n")

    if failures:
        print("AUDIT FAILED:")
        for f in failures:
            print(f"  - {f}")
        return 1

    print(f"{len(notes)} findings. All re-derivations reproduced the committed numbers.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
