# Sample size calculator for muscle cell culture experiments

An R script that estimates how many biological replicates per group you need for amino acid feeding experiments in muscle cells. It also draws a power curve and writes a sentence for your Methods section.

It is Supplemental Material 2 of:

> Tinline-Goodfellow CT, Gomez N, Babits P, Moore DR, McKendry J. Exploring anabolic responses to amino acids in skeletal muscle in vitro – culturing good practices. *Manuscript in preparation.*

## Quick start

1. Download `Supplemental_Material_2_sample_size_calculator3_power_plot.R` and open it in R or RStudio.
2. Edit the settings at the top of the script.
3. Run the whole script. The result prints in the console and the power curve appears in the plot window.

The script needs the `pwr` and `mvtnorm` packages and installs them when it runs.

## Settings

| Setting | Used for | What to enter |
| --- | --- | --- |
| `design` | Both | `"one-way"` (groups vs a control) or `"two-way"` (two-way ANOVA) |
| `cv` | Both | Coefficient of variation (SD ÷ mean), from your own pilot data or Table 2 of the paper |
| `power` | Both | Desired power, usually `0.80` |
| `fold_change` | One-way | Smallest fold change vs control worth detecting |
| `groups` | One-way | Number of groups, including the control |
| `correction` | One-way | `"none"`, `"bonferroni"`, `"dunnett"` or `"tukey"` |
| `factor_A`, `factor_B` | Two-way | Names of the two factors |
| `expected` | Two-way | Table of expected fold changes, with the control group as 1.00 |
| `effect` | Two-way | Effect to power for: `"interaction"`, `"A"` or `"B"` |

## Examples

| Design | Settings | n per group |
| --- | --- | --- |
| One-way (script default) | 1.35-fold change, CV 0.16, 4 groups, Dunnett | 8 |
| One-way (example in the paper) | 1.35-fold change, CV 0.12, 4 groups, Dunnett | 5 |
| Two-way (script default) | Amino acids × inhibitor interaction, 1.35-fold, CV 0.16 | 9 |

## How it works

- **One-way:** converts the fold change (FC) and CV to Cohen's *d*, then runs a two-sided, two-sample t-test power calculation at the corrected alpha.

  *d* = (FC − 1) ÷ √[(CV² + (CV × FC)²) ÷ 2]

- **Two-way:** converts the table of expected fold changes to Cohen's *f*, then runs an F-test power calculation for the chosen effect at alpha = 0.05.

## Before you rely on the result

- It assumes that SD increases in proportion to the mean and that groups are independent and equal in size.
- *n* means biological replicates, not technical replicates such as wells pooled from one plate.
- Published CVs can underestimate the variability between independent experiments. Use your own pilot data where you can.

## Contact

Questions or problems: please open an issue in this repository.
