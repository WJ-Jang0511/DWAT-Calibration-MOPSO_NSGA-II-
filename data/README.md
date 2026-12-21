# Geum data and selection method

[Return to the example](../README.md)

`geum_fronts.csv` contains derived results from 20 Geum searches. Each row is a distinct non-dominated objective vector retained within a run. There are 462 MOPSO rows and 713 NSGA-II rows. This is a subset of the search history. The full comparison evaluated 500 initial candidates and 50 updates of 500 candidates per run.

The source is `input/run_front_metrics.csv` from the study’s Geum calibration package (Code S1). This extract keeps identifiers, seven parameters and selected metrics. It omits the original selection flags so the example must reproduce the choices. Signed PBIAS uses the archived absolute bias and the sign of the simulated-to-observed mean ratio minus one.

## Columns

| Column | Meaning | Range or unit |
| --- | --- | --- |
| `algorithm` | Optimizer | MOPSO, NSGA-II |
| `run_index`, `seed` | Run number and random seed | 0–9, 41300–41309 |
| `evaluation` | Candidate number within a run | 1–25,500 |
| `P_riv_th` | Riverbed thickness | 0.1–2 m |
| `P_ku_riv` | Riverbed hydraulic conductivity | 0.000001–1 mm/s |
| `P_aqf_S` | Aquifer storage coefficient | 0.01–0.10, dimensionless |
| `P_soil_th` | Soil depth | 0.01–5 m |
| `P_theta_s` | Saturated soil water content | 0.30–0.65, dimensionless |
| `P_ks_per` | Vertical saturated soil hydraulic conductivity | 0.0001–0.08 mm/s |
| `P_ksi_per` | Lateral saturated soil hydraulic conductivity | 0.0001–0.8 mm/s |
| `*_KGE` | Kling–Gupta efficiency | Dimensionless |
| `*_PBIAS` | Percent bias, positive for overestimation | % |
| `*_RMSE` | Root mean square error of daily discharge | m³/s |
| `*_n` | Number of matched days | 1,787 or 1,547 |

The prefix `cal_` denotes calibration (2012–2017). The prefix `val_` denotes validation (2018–2022). Use `algorithm`, `seed` and `evaluation` together to identify a candidate.

## How the two choices are made

1. Group candidates by method and seed. For each group, form the three calibration losses `1 − KGE`, `abs(PBIAS)` and `RMSE`.
2. Scale each loss to `(value − minimum) / (maximum − minimum)` in that group. A constant loss contributes zero. Keep the candidate with the smallest Euclidean distance to the origin. For an exact tie, prefer the earlier evaluation.
3. Pool the 20 retained candidates across both methods. Recompute the three ranges on this pool and calculate each distance again. Within each method, keep the smallest new distance. Use the lower seed for an exact tie.
4. Read validation scores for the selected rows. The run summaries use sample standard deviations and absolute PBIAS. Individual rows retain signed PBIAS.

Do not compare within-run distances across seeds. The common distances use the same bounds for both methods. The [unit tests](../tests/test_example.py) repeat the selection with every validation field removed.
