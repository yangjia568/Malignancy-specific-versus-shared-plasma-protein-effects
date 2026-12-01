# Supplementary Software: analysis scripts

Case–case and dual-outcome proteome-wide MR of thyroid cancer (ThC) versus benign nodular goitre (BNG).

The package contains only scripts. It includes no individual-level data and no deCODE files. Input data must be obtained from the original sources listed under Data availability in the manuscript. Genome-wide deCODE statistics require registration with deCODE genetics.

Paths are absolute paths from the analysis machine (`/home/user/...`, `/tmp/tmr/...`). Edit them to match your local copies.

## Order of analysis

| Step | Scripts | Output (Supplementary Table) |
|---|---|---|
| Instruments | 01 | T1 |
| Outcomes and harmonisation | 02, 03, 04, 04a–c | T2, P2 |
| Decomposition and Δ test | 05, 05a, 05b, 32 (own cross-trait LDSC), 43 and 43a (standard ldsc 1.0.1 check) | T3, P6, V |
| SMR/HEIDI | 06, 07, 07b | T5 |
| Colocalization | 08, 08b, 08c, 09, 17, 31, 32b, 33, 41 | T4, T7, P4, P9, P10 |
| TSH positive control | 10, 11, 26 | T6, T6b, P8 |
| Index-event check (exploratory) | 12, 13, 14 | (not reported as main analysis) |
| Cell-type enrichment | 19, 20, 21, 22 | S1 |
| MDE, attrition, benchmark | 23, 24, 25 | P1, P2 |
| FinnGen look-up and leave-lead-out | 27, 29 | P3, P5 |
| Tables | 16, 18, 28, 42, 43 | workbook |
| Figures (v4) | fig_style.py, 34–40 | Figures 1–6, S1–S4 |

Scripts 15 and 30 produced earlier figure versions and are kept for completeness.

## Software

R 4.6.1 (TwoSampleMR 0.7.11, MendelianRandomization 0.10.0, coloc 5.2.3, susieR 0.14.2, data.table 1.18, arrow 25.0); SMR 1.4.3; PLINK 1.90b7.2; GCTA 1.94.1; MAGMA 1.10; seismicGWAS 1.0.0; Python 3 (pandas, NumPy 2.5, SciPy, matplotlib, scanpy 1.12.4, scDRS 1.0.2); ldsc 1.0.1 under Python 2.7.
