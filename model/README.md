# Run the Geum case with DWAT

[Offline example](../README.md) · [한국어 안내](../README.ko.md)

The launcher uses the bundled Geum template and seven-parameter bounds. It reads local model files and creates isolated copies for each run. Input checking works on any platform. Running the actual model requires a compatible Windows DWAT 2.0 command-line build.

## 1. Prepare the local case

Keep the following files outside the repository. In the commands below, `Geum` and the repository are sibling directories. An existing Geum project with this structure can be used directly. No edits to that project are required.

```text
Geum/
├── AutoCal/
│   ├── DWATCMD.exe
│   ├── DWATData.dll
│   ├── DWATModel.dll
│   ├── OBS_300101A.TXT
│   └── OBS_300101A_Val.TXT
├── DWAT_Climate/
│   └── 248_Jangsu.dat
└── Import/
    └── Run1_300101A_Sewage.dat
```

Use trusted local binaries and data you are authorized to use. The project uses daily weather from the Korea Meteorological Administration’s Jangsu ASOS station, wastewater input from the National Survey of Pollution Sources, and daily discharge at Ungok Bridge, Jangsu from Korea’s Water Resources Management Information System (WAMIS). The observation files have a header (`Date` and `Observed`), a tab between fields, ISO dates (`YYYY-MM-DD`) and daily discharge in m³/s. Leave missing values blank and retain measured zeros. Use one row per date for 2012–2017 and 2018–2022, respectively.

DWAT runs from 1991 through 2022. The designated warm-up year immediately before calibration is 2011. Scoring starts in 2012. The input writers convert both thickness parameters from metres to millimetres. Output 8 at node `300101A` is daily runoff in millimetres. The scorer multiplies it by `100842000 / 86400000` to obtain m³/s for this 100.842 km² catchment.

## 2. Verify the files

Run commands from the repository root. For short paths, place the two folders under a directory such as `C:\DWAT`.

```powershell
python model/run_geum.py ../Geum
```

This only compares the local files with [the study checksums](config/required_files.sha256). Seven `MATCH` lines indicate the same inputs. `MISSING` includes empty files. `DIFFERENT` can result from a new software build or a different data export. A fresh download may differ from the historical files. Only use `--allow-different` with compatible files you trust. Such results may differ from the example.

## 3. Choose the workload

The study environment used Python 3.12. Run the next commands in PowerShell, using an available Python 3.12 installation.

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r model/requirements.txt
```

**Replay the two archived selections** to check daily discharge scores. This makes two DWAT calls. The program checks KGE, signed PBIAS, RMSE and matched-day counts against the archive and writes the comparison to `../geum-replay/replay_scores.csv`. A mismatch produces a nonzero exit code. Metric tolerance is 0.00001 in the reported units.

```powershell
.\.venv\Scripts\python.exe model/run_geum.py ../Geum ../geum-replay --mode replay
```

**Test both optimizers** with 10 initial candidates, one update and one worker. This makes 20 calls per method. These short runs test the connection to DWAT. Their scores will differ from the published results.

```powershell
.\.venv\Scripts\python.exe model/run_geum.py ../Geum ../geum-smoke --mode smoke
```

**Repeat the study search** only when you want the full computation. The defaults are 500 candidates, 50 updates, ten seeds and six workers per run. Each method makes 255,000 calls. Both together make **510,000 calls**. To run only one optimizer, add `--algorithm mopso` or `--algorithm nsga2`. Use `--cores N` to change worker count.

```powershell
.\.venv\Scripts\python.exe model/run_geum.py ../Geum ../geum-study --mode study
```

## 4. Read the output

Each search creates `mopso/run_00/` or `nsga2/run_00/` and subsequent numbered run folders. See `run.json` for the settings and `AutoCal/evaluations.csv` for candidate parameters, evaluation status and the three calibration losses. Failed attempts count toward the budget. Use only valid rows for analysis.

The search modes write evaluation histories. They do not replace the archived Pareto fronts used by `geum.py`. Replay evaluates the archived selections, independently of any new search. Keep the generated project folders private because they contain local copies of executable files and source data. Choose a fresh output directory outside both the case folder and repository.

The model modules are adapted from the Geum implementation in Code S1. The example uses the same search operators and scoring conventions. Changes cover relative paths, isolated input copies, the run profiles, input checks and replay. The NSGA-II initializer samples parameter grids with replacement. The two optimizers use the same evaluation budget but do not start from identical populations in the primary experiment.
