# Validation claim audit

`audit_claims.py` re-derives every headline validation number in this repository
from the committed files in `results/`. It uses the Python standard library
only — no network, no Google Drive, no raw omics downloads — so any reader can
check the claims in one command:

```bash
python3 audit/audit_claims.py
```

It runs in CI on every push (`.github/workflows/audit.yml`).

## What it found (V4)

| # | Claim audited | Status |
|---|---|---|
| 1 | "AUROC 0.899–1.000 vs. curated negative controls" | **Artifact.** Reproduced to within 0.0008 by a formula that reads no data at all. |
| 2 | "AUROC 0.973 (PDAC), 0.977 (LUAD)" | **One positive pair each.** AUROC ≡ 1 − that pair's rank percentile. |
| 3 | "5/5 cohorts passed permutation testing" | **Carried by one pair.** `TP53–PLK1` ranks top ~1%; the other four sit at the 11th–97th percentile. |
| 4 | "Beats all single-feature baselines" | **Not before Safe-TP.** Ligand-only beats the full PaxDb model in BRCA, UCEC and CCRCC. |
| 5 | "18/18 have AlphaFold DB models" | **Vacuous.** AlphaFold DB covers the whole reviewed human proteome. |
| 6 | "Joint sensitivity analysis" | **Cannot fail.** It holds `G_loc` and `G_stoich` fixed and perturbs only the three soft weights. |
| 7 | Gate-only degenerate control | **Run. Claim survives** — but the gates, not the weighted features, carry it. |

### 1 is the load-bearing one

`scripts/run_p2_upgrades.py` defined its negative set as

```python
is_neg = TP in NEG_SECRETED_TPS | (G_loc == 0.0)
```

and scores every pair as `G_loc * G_stoich * wsum`. So every `G_loc == 0` pair
scores exactly `0.0`, and the negative set became *"the pairs my own gate
already zeroed"*. With all negatives tied at zero, AUROC collapses to a head
count of the positives:

```
AUROC = (#positives scoring > 0 + 0.5 × #positives scoring 0) / #positives
```

| Cohort | n_pos | scored | zeroed | identity | published |
|---|---|---|---|---|---|
| BRCA | 5 | 4 | 1 | 0.900 | 0.899 |
| UCEC | 5 | 4 | 1 | 0.900 | 0.899 |
| CCRCC | 4 | 4 | 0 | 1.000 | 0.999 |
| PDAC | 1 | 1 | 0 | 1.000 | 1.000 |
| LUAD | 1 | 1 | 0 | 1.000 | 1.000 |

In BRCA/UCEC, 126,722 and 149,050 of the "negatives" came from that clause
versus roughly 2,500 genuinely curated secreted pairs — over 98% of the
negative set was circular.

The clause is removed. Negatives are now the 12 curated secreted plasma
proteins alone. But the localization gate zeroes those too (the scoring loop
skips any `Secreted` TP), so the **gated** score can never be informative
against them. The test only becomes real when the gate is removed, which is
what `AUROC_vs_NegCtrl_ungated` now reports. Cite that number, not the gated one.

### 7 has now been run, and the central claim survives

`run_gate_only_control.py` re-implements `score_unbiased()` verbatim and refuses
to emit anything until it has re-derived all 15 published base/safe/hybrid_safe
AUROCs from the raw data. It reproduced every one of them exactly, so the
controls below cannot be blamed on a divergent reimplementation.

```bash
RIPTAC_WORK_DIR=/path/to/RIPTAC_Data python3 audit/run_gate_only_control.py
```

| Cohort | `G_loc` alone | `G_loc`×`G_stoich` | no gates | full Safe-TP | gain over bare gate |
|---|---|---|---|---|---|
| BRCA | 0.573 | 0.708 | 0.666 | 0.744 | **+0.172** |
| UCEC | 0.588 | 0.726 | 0.493 | 0.751 | **+0.163** |
| CCRCC | 0.670 | 0.847 | 0.456 | 0.879 | **+0.209** |
| PDAC | 0.797 | 0.947 | 0.751 | 0.993 | **+0.197** |
| LUAD | 0.799 | 0.946 | 0.962 | 0.999 | **+0.200** |

**The kill test does not fire.** A bare compartment filter scores 0.573–0.799;
the full model beats it by +0.163 to +0.209 in 5/5 cohorts. The headline result
is *not* an artifact of `G_loc` zeroing most of the pair universe, even though
that gate does zero 49–53% of it.

**But the credit is misattributed.** Decomposing the above-chance discrimination:

| Cohort | gates supply | three weighted features supply |
|---|---|---|
| BRCA | 85% | 15% |
| UCEC | 90% | 10% |
| CCRCC | 92% | 8% |
| PDAC | 91% | 9% |
| LUAD | 89% | 11% |

The single largest contributor is `G_stoich`, the absolute-abundance-ratio gate:
it adds **+0.135 to +0.177** on top of `G_loc` alone. The three weighted
multi-omics terms — tumour specificity (`w = 0.40`), effector essentiality
(`0.30`) and ligandability (`0.30`) — together add only **+0.025 to +0.053**,
and on their own (`no gates`) they sit near chance in UCEC (0.493) and CCRCC
(0.456).

This **supports** the manuscript's first stated finding ("absolute stoichiometry
is non-negotiable") more strongly than the manuscript itself argues it, and it
**undercuts** the framing in which a weighted three-term multi-omics score does
the discriminating. The honest description is a two-gate geometric/stoichiometric
filter with a small weighted re-ranking on top.

Raw output: [`results/P2_gate_only_control.json`](../results/P2_gate_only_control.json).
