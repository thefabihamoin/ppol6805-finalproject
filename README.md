# Did the COVID-19 vaccination rollout add bias to where sites were placed? (Kenya)

PPOL 6805 final project, Fabiha Moin.

Live report: https://thefabihamoin.github.io/ppol6805-finalproject/

## What is here

- `index.html`: the written report (GitHub Pages serves this).
- `figures/`: the figures used in the report.
- `analysis.R`: the full analysis (matching, first-order tests, pair correlation, inherited vs added bias).
- `data/README.md`: where each dataset comes from.

## Question

Are health facilities already skewed toward wealthier, better-connected people, and did the choice of vaccination sites make that skew better or worse? Sites are compared with 999 random draws from facilities of the same type (level x ownership).

## Re-running

Put the data files in `data/` (see `data/README.md`), open R in this folder and run `source("analysis.R")`. Results are written to `outputs/`.
