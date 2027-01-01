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
| 8 | Gate-definition robustness | **Run. Gates are not robust** for the ranking — but AUROC cannot see it. |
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

---

## 8. Gate-definition robustness: the nominations are not stable

`run_gate_perturbation.py` perturbs what CHECK 6 showed the published analysis
could not: **175 gate variants per cohort** — 7 compartment-compatibility rules
× 5 slopes `k` × 5 midpoints `θ` of `G_stoich = σ(k·(log₂ TP/EP − θ))` — plus a
separate annotation-source axis.

```bash
RIPTAC_WORK_DIR=/path/to/RIPTAC_Data python3 audit/run_gate_perturbation.py
```

It measures AUROC, global Spearman ρ, **top-100 Jaccard overlap** and the rank
percentiles of the 15 published RRA discovery pairs.

### The two readouts are decoupled, in both directions

**Direction 1 — sweeping `k` and `θ` reshuffles the nominations while AUROC sits still.**
BRCA, published compartment rule:

| | `θ`=−2 | −1 | 0 | +1 | +2 |
|---|---|---|---|---|---|
| **top-100 Jaccard** | | | | | |
| `k`=0.5 | 0.55 | 0.43 | 0.24 | 0.17 | 0.10 |
| `k`=1.0 | 0.32 | 0.74 | 0.61 | 0.36 | 0.18 |
| `k`=1.5 | 0.15 | 0.40 | **1.00** | 0.50 | 0.27 |
| `k`=2.0 | 0.10 | 0.31 | 0.63 | 0.65 | 0.39 |
| `k`=3.0 | 0.08 | 0.18 | 0.46 | 0.80 | 0.46 |
| **AUROC** | | | | | |
| `k`=0.5 | 0.730 | 0.733 | 0.734 | 0.734 | 0.733 |
| `k`=1.0 | 0.741 | 0.744 | 0.742 | 0.740 | 0.736 |
| `k`=1.5 | 0.743 | 0.748 | **0.744** | 0.741 | 0.734 |
| `k`=2.0 | 0.743 | 0.749 | 0.745 | 0.739 | 0.733 |
| `k`=3.0 | 0.741 | 0.750 | 0.743 | 0.737 | 0.730 |

At `k = 3.0, θ = −2.0`, **92% of the top-100 pairs are different** — and AUROC is
`0.741` against `0.744` at the published gate, a difference of **0.003**. Across
the whole sweep AUROC spans `0.730–0.750` (spread 0.020) while Jaccard spans
`0.08–1.00`. Global Spearman ρ never drops below `0.984`, because it is dominated
by the ~250,000 low-scoring pairs and says nothing about the head of the ranking.

**Direction 2 — changing the compartment rule halves AUROC while leaving the nominations untouched.**
At the published `k`/`θ`, BRCA:

| Compartment rule | AUROC | top-100 Jaccard |
|---|---|---|
| `v4_published` (cyt→nuc bridge = 0.6) | 0.744 | 1.00 |
| `strict_match_only` (bridge = 0.0) | **0.547** | **1.00** |
| `bridge_0.3` | 0.737 | 1.00 |
| `bridge_1.0` | 0.750 | **0.37** |
| `symmetric_bridge` | 0.736 | 1.00 |
| `membrane_permissive` | 0.642 | 0.41 |
| `no_secreted_veto` | **0.837** | 0.92 |

Dropping the `0.6` allowance collapses AUROC from `0.744` to `0.547` and changes
**not one** of the top 100.

### Why: the benchmark and the discovery output use disjoint parts of the gate

Direct inspection of BRCA:

- All **100/100** top-scoring discovery pairs sit at `G_loc = 1.0` (exact
  compartment match). None uses the bridge.
- Of the five benchmark positives: `TP53–PLK1` and `AR–p300` are at `1.0`,
  **`AR–BRD4` and `AR–CBP` are at `0.6`**, and `ER–BRD4` is at `0.0`.

So two of five benchmark positives depend entirely on an arbitrary constant that
no nominated pair touches. **The benchmark cannot validate the nominations** —
they are functions of different branches of the same gate. This also explains the
otherwise puzzling `strict_match_only` result, and it means the reported AUROCs
are partly a measurement of how generous that constant is.

### Two incidental findings

- **The secreted veto is costing a true positive.** Removing it *raises* BRCA
  AUROC from `0.744` to `0.837`, because it rescues `ER–BRD4`, whose `Secreted`
  tag is the known UniProt free-text false match the manuscript already flags.
  The veto and the annotation bug compound.
- **The V4 HPA+UniProt "localization rescue" lowers benchmark AUROC.** HPA
  `Enhanced`/`Supported` alone gives BRCA `0.827` and UCEC `0.824` on a
  2.5×-smaller pair universe, versus `0.744`/`0.751` merged — the rescue brings
  `ER` back into the benchmark only for it to fail on the false `Secreted` tag.

| Annotation source | BRCA | UCEC | CCRCC | PDAC | LUAD |
|---|---|---|---|---|---|
| merged (published) | 257k / n=5 / 0.744 | 288k / n=5 / 0.751 | 309k / n=4 / 0.879 | 333k / n=1 / 0.993 | 282k / n=1 / 0.999 |
| HPA Enh/Supp only | 102k / n=4 / 0.827 | 110k / n=4 / 0.824 | 116k / n=4 / 0.831 | 121k / n=1 / 0.988 | 104k / n=1 / 0.998 |
| UniProt only | 252k / n=5 / 0.758 | 282k / n=5 / 0.761 | 303k / n=4 / 0.894 | 327k / n=1 / 0.993 | 277k / n=1 / 0.999 |

### Do the published nominations survive?

Pairs of the RRA top 15 held in the top 0.1%:

| Cohort | tracked | at published gate | grid minimum | variants keeping ≥ half |
|---|---|---|---|---|
| BRCA | 15 | 15 | 1 | 71% |
| UCEC | 15 | 15 | 1 | **47%** |
| CCRCC | 15 | 15 | 5 | 91% |
| PDAC | 15 | 14 | 4 | 77% |
| LUAD | 15 | 12 | 5 | 91% |

In UCEC **more than half the gate variants drop the majority of the published
nominations out of the top 0.1%**, and in the worst case only 1 of 15 survives.
Worst-case rank percentile across the grid is `3.76–4.93%`, against `0.005–0.07%`
at the published gate — roughly a **100× degradation**.

### Conclusion

Judged on AUROC, the gates look robust. Judged on the ranking — the only output
the paper actually delivers — they are not. The published sensitivity analysis
would have reported success under every variant tested here, including those that
replace almost the entire nomination list.

Raw output: [`results/P2_gate_perturbation.json`](../results/P2_gate_perturbation.json),
[`results/P2_gate_perturbation_grid.csv`](../results/P2_gate_perturbation_grid.csv).
