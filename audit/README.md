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
| 7 | Gate-only degenerate control | **Was missing.** Now implemented; needs one rerun to fill in. |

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

### 7 is the experiment still outstanding

Nothing in V4 asked what the multiplicative gates do on their own. `G_loc` is
1.0 or 0.6 on every scored positive and 0.0 on most pairs, so it may already
produce the headline AUROC by itself. `run_p2_upgrades.py` now computes
`gate_only_G_loc`, `gates_only_G_loc_x_G_stoich` and `ungated_weighted_sum`
alongside the reported models, and warns when the full model adds less than
0.05 AUROC over the bare gate.

**This is a kill/save test.** If the gate alone matches the full model, the
paper's central claim — that absolute stoichiometry plus tumour specificity
plus essentiality predicts RIPTAC pairs — does not survive, and the honest
result is a negative one: a compartment filter explains the benchmark.
Running it requires one pass over the raw data in `$RIPTAC_WORK_DIR`.
