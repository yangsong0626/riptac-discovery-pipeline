# Stale artifacts in this directory

`latex/main.tex`, `latex/cover_letter.tex` and
`RIPTAC_LaTeX_Overleaf_Submission.zip` carry the **V5 corrections** (withdrawn
negative-control statistic, gate-only control, reattributed discussion).

The following still carry **V4 text** and must be regenerated before submission:

| File | Status |
|---|---|
| `pdf/RIPTAC_Manuscript_V4.pdf` | **Stale** — contains the withdrawn `0.899–1.000` claim |
| `pdf/RIPTAC_Manuscript_V4_ZH.pdf` | **Stale** — same |
| `word/RIPTAC_Manuscript_V4.docx` | **Stale** — superseded by `RIPTAC_Manuscript_V5.docx` |
| `word/RIPTAC_Manuscript_V3.docx` | Superseded (V3) |
| `word/Cover_Letter.docx` | Check against `latex/cover_letter.tex` |

`word/RIPTAC_Manuscript_V5.docx` and `word/RIPTAC_Manuscript_V5_ZH.docx` were
regenerated from the corrected Markdown with pandoc and are current, though
unstyled relative to the hand-formatted V4 Word file.

No LaTeX engine was available in the environment where the corrections were
applied, so the **PDFs could not be rebuilt**. Compile `latex/main.tex` on
Overleaf (upload `RIPTAC_LaTeX_Overleaf_Submission.zip`, which is current) or
with `xelatex` locally.

Until the PDFs are rebuilt, cite `RIPTAC_Manuscript.md` /
`RIPTAC_Manuscript_ZH.md` or the V5 Word files — not the PDFs.
