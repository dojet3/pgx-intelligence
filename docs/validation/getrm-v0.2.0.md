# GeT-RM validation

5 of 5 samples from the GeT-RM Consolidated PGx and HLA Table (1-22-25-V4), compared gene by gene.

GeT-RM is a laboratory consensus across methods and sites, not absolute truth, and the
verdicts below are reported separately rather than summed into an accuracy figure.
`ABSTAIN` is this pipeline declining to call; `UNCERTAIN_TRUTH` is the consensus itself
being qualified; `NO_TRUTH` is a gene the table does not cover for that sample.

| Gene | AGREE | AMBIGUOUS | DISAGREE | ABSTAIN | UNCERTAIN_TRUTH | NO_TRUTH |
|---|---|---|---|---|---|---|
| CYP2C19 | 5 | 0 | 0 | 0 | 0 | 0 |
| CYP2C9 | 5 | 0 | 0 | 0 | 0 | 0 |
| VKORC1 | 0 | 0 | 0 | 0 | 0 | 5 |
| SLCO1B1 | 0 | 2 | 3 | 0 | 0 | 0 |
| TPMT | 5 | 0 | 0 | 0 | 0 | 0 |
| NUDT15 | 3 | 0 | 0 | 0 | 0 | 2 |
| CYP2B6 | 3 | 1 | 0 | 0 | 1 | 0 |
| CYP3A5 | 5 | 0 | 0 | 0 | 0 | 0 |
| CYP4F2 | 1 | 0 | 2 | 0 | 1 | 1 |

## Per sample

| Sample | CYP2C19 | CYP2C9 | VKORC1 | SLCO1B1 | TPMT | NUDT15 | CYP2B6 | CYP3A5 | CYP4F2 |
|---|---|---|---|---|---|---|---|---|---|
| NA18564 | agree | agree | no truth | disagree | agree | agree | agree | agree | disagree |
| NA18992 | agree | agree | no truth | disagree | agree | agree | ambiguous | agree | agree |
| NA07000 | agree | agree | no truth | ambiguous | agree | agree | agree | agree | no truth |
| HG00276 | agree | agree | no truth | ambiguous | agree | no truth | uncertain truth | agree | disagree |
| NA19819 | agree | agree | no truth | disagree | agree | no truth | agree | agree | uncertain truth |
