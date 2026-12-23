# On the Measurement of Person Perception

This project accompanies the manuscript:

Kellen, D. & Spektor, M. S. (2026). On the Measurement of Person Perception: A Comment on Klein and Sherman (2025). *PsyArXiv*. https://doi.org/10.31234/72fnm

## Structure

| Folder  | File                                      | Description                                                  |
|---------|-------------------------------------------|--------------------------------------------------------------|
| `./`    | `README.md`                               | This file                                                    |
| `code/` | `code_clean_final.R`                      | R code that implements all analyses. Run from within `code/` |
|         | `MCI_eqn.eqn`                             | Equations of the gender-first multiple-cue integration model |
| `data/` | `GendCat_rtmpt.csv`, `EmoCat_rtmpt.csv`   | Trial-level responses and response times from Klein and Sherman (2025) for the gender- and emotion-classification tasks |
|         | `FreqTable_Gend.csv`, `FreqTable_Emo.csv` | Response frequencies per participant for the gender- and emotion-classification tasks |

## Requirements
- R with the packages `TreeBUGS` (requires JAGS) and `rtmpt`

Correspondence should be sent to David Kellen (davekellen@gmail.com)
