# DWAT calibration example for the Geum watershed

[한국어 안내](README.ko.md) · [Data and selection method](data/README.md) · [Run DWAT on Windows](model/README.md)

Reproduce the choice of two parameter sets for the Geum watershed in South Korea. This example uses archived results from **multi-objective particle swarm optimization (MOPSO)** and the **Non-dominated Sorting Genetic Algorithm II (NSGA-II)**. Both methods calibrated seven DWAT parameters against daily streamflow at Ungok Bridge, Jangsu.

## Run the example

Download and extract the repository. Open a terminal in the directory containing this README and run the following command with Python 3.10 or later.

```sh
python geum.py
```

On macOS or Linux, use `python3` if needed. The example uses only the Python standard library. It works offline without a DWAT installation.

The script reads **1,175 non-dominated candidates**, selects one compromise per run and then selects one final set per method. It uses calibration scores for selection and reports validation scores afterward. It reads scores from the included CSV, so it does not need the original discharge records.

![Validation KGE for each Geum calibration run. Outlined points identify the two final selections.](docs/validation.svg)

## Expected results

Calibration covered 2012–2017 and validation covered 2018–2022. All values below describe the **validation** period. The mean KGE uses ten runs. The last three metrics describe a single selected parameter set per method.

| Method | Selected seed | Mean KGE | Final KGE | Final PBIAS (%) | Final RMSE (m³/s) |
| --- | ---: | ---: | ---: | ---: | ---: |
| MOPSO | 41307 | 0.80378 | 0.8346 | +1.8058 | 3.195 |
| NSGA-II | 41300 | 0.76099 | 0.7423 | +2.6497 | 3.990 |

For example, MOPSO seed 41306 had a higher validation KGE than seed 41307. The selection rule favored seed 41307 because it balanced all three calibration objectives. Choosing the highest validation score would use the evaluation period to select the parameters.

The script replaces four generated files in `results/` on each run. Use `python geum.py --output my_results` to choose a different directory.

| Output | Contents |
| --- | --- |
| `run_compromises.csv` | Twenty parameter sets with within-run and common-scale distances |
| `selected.csv` | Two final sets with calibration and validation scores |
| `run_summary.csv` | Mean, sample standard deviation, minimum and maximum by method and period |
| `validation.svg` | Validation KGE for each compromise, with the final choices marked |

## Run the hydrological model

The [Windows guide](model/README.md) covers four modes. Start with `check` to verify your local case. Use `replay` for the two final parameter sets, `smoke` for a small calibration, or `study` for the full search budget. The public example excludes the DWAT executable, libraries, original weather and wastewater inputs, and observed flow records.

## Check the example

```sh
python -m unittest discover -s tests -v
```

The standard-library tests verify the twenty selections, both final sets, summary statistics, and independence from validation values. Two optional integration tests use synthetic input and a model stub on POSIX systems with NumPy. These tests check the optimizer and file interfaces. They do not evaluate DWAT physics.

## Scope

The example covers watershed **300101** and DWAT output node **300101A**. It reproduces the Geum comparisons in Tables 4 and 5 and the MOPSO and NSGA-II validation rows in Table S1 of the accompanying study. The parameter sets were fitted locally. Applying them to a different catchment requires a separate evaluation.
