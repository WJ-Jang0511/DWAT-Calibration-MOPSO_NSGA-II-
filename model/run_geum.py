"""Check local Geum inputs or run DWAT calibration on isolated Windows copies."""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import random
import re
import shutil
import time

ROOT = Path(__file__).resolve().parents[1]
CONFIG = Path(__file__).resolve().parent / "config" / "AutoCal"


def check_inputs(source):
    """Compare seven local files with their study fingerprints without running DWAT."""
    report = {}
    lines = (CONFIG.parent / "required_files.sha256").read_text().splitlines()
    for line in lines:
        digest, relpath = line.split(maxsplit=1)
        file = source / relpath
        if not file.is_file() or not file.stat().st_size:
            status = "MISSING"
        elif hashlib.sha256(file.read_bytes()).hexdigest() != digest:
            status = "DIFFERENT"
        else:
            status = "MATCH"
        report[relpath] = status
    return report


def prepare(source, trial, population, updates, seed):
    trial = trial.resolve()
    model = trial / "AutoCal"
    source_model = source / "AutoCal"
    model.mkdir(parents=True)
    for name in ("DWATCMD.exe", "DWATData.dll", "DWATModel.dll", "OBS_300101A.TXT", "OBS_300101A_Val.TXT"):
        shutil.copy2(source_model / name, model / name)
    for name in ("PSO_par.def", "nsga2_par.def"):
        shutil.copy2(CONFIG / name, model / name)
    template = (CONFIG / "300101A.tpl").read_text()
    for label, source_file in {
        "Rainfall": source / "DWAT_Climate" / "248_Jangsu.dat",
        "Series": source / "Import" / "Run1_300101A_Sewage.dat",
    }.items():
        target = trial / source_file.name
        shutil.copy2(source_file, target)
        template, count = re.subn(
            rf"(?m)^{label} = .+$", lambda _: f"{label} = {target}", template
        )
        if count != 1:
            raise ValueError(f"Expected one {label} in the Geum template, found {count}")
    (model / "300101A.tpl").write_text(template)

    settings = {
        "PSO.def": {"MaxIter": updates, "PopSize": population},
        "nsga2.def": {"GenNumber": updates, "PopSize": population,
                     "seed": random.Random(seed).uniform(0.01, 0.99)},
    }
    for filename, changes in settings.items():
        text = (CONFIG / filename).read_text()
        for key, value in changes.items():
            text, count = re.subn(rf"(?m)^{key}\b[ \t]+\S+",
                                  f"{key}\t{value}", text)
            if count != 1:
                raise ValueError(f"Expected one {key} in {filename}")
        match = re.search(r"(?m)^(?:FuncOpt|ObjFunc)[ \t]+(\S+)", text)
        if not match or match[1] != "4|5|6":
            raise ValueError(f"{filename} must use 1-KGE, |PBIAS|, and RMSE")
        (model / filename).write_text(text)
    return model


def observations(path):
    values = {}
    for line in path.read_text(encoding="utf-8-sig").splitlines()[1:]:
        fields = line.split()
        if len(fields) < 2:
            continue
        date = fields[0].replace("-", "/")
        if date in values:
            raise ValueError(f"Duplicate observation date in {path.name}: {date}")
        values[date] = float(fields[1])
    return values


def replay(source, output):
    """Rerun just the two selected parameter vectors and compare their daily scores."""
    import numpy as np
    from dwat_objectives import run_model, KGE
    import sys
    sys.path.insert(0, str(ROOT))
    from geum import PARAMETERS, read_fronts, save_csv, select

    _, winners = select(read_fronts())
    scores = []
    for row in winners:
        model = prepare(source, output / row["algorithm"], 10, 1, row["seed"])
        text = (model / "300101A.tpl").read_text()
        for name in PARAMETERS:
            scale = 1000 if name in ("P_riv_th", "P_soil_th") else 1
            text = text.replace(f"# {name} #", str(round(row[name] * scale, 7)))
        if "# P_" in text:
            raise ValueError("Unresolved template parameters")
        (model / "DWAT_in_temp.txt").write_text(text)
        simulated = run_model(model, "300101A")
        for period, suffix in [("cal", ""), ("val", "_Val")]:
            ref = observations(model / f"OBS_300101A{suffix}.TXT")
            obs = np.array(list(ref.values()))
            sim = np.array([simulated[day] for day in ref])
            if len(obs) < 2 or not np.isfinite(obs).all() or not np.isfinite(sim).all() or obs.sum() == 0:
                raise ValueError("Check observations and simulation output")
            result = dict(algorithm=row["algorithm"], period=period, n=len(obs),
                          KGE=KGE(obs, sim), PBIAS=float(100 * (sim.sum() / obs.sum() - 1)),
                          RMSE=float(np.sqrt(np.mean((sim - obs) ** 2))))
            result["matches_archive"] = (len(obs) == int(row[period + "_n"]) and
                all(abs(result[k] - row[f"{period}_{k}"]) <= 1e-5 for k in ("KGE", "PBIAS", "RMSE")))
            scores.append(result)
            print(f"{result['algorithm']} {period}: KGE={result['KGE']:.5f}  "
                  f"PBIAS={result['PBIAS']:+.5f}%  RMSE={result['RMSE']:.5f}  "
                  f"archive match={result['matches_archive']}")
    save_csv(output / "replay_scores.csv", scores)
    return all(r["matches_archive"] for r in scores)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("geum", type=Path, help="external Geum case folder")
    parser.add_argument("output", type=Path, nargs="?", help="new directory outside this repository")
    parser.add_argument("--mode", choices=["check", "replay", "smoke", "study"], default="check",
                        help="check local inputs (default), replay two selections or run a search")
    parser.add_argument("--algorithm", choices=["both", "mopso", "nsga2"], default="both",
                        help="applies to smoke and study")
    parser.add_argument("--cores", type=int, help="workers for smoke or study")
    parser.add_argument("--allow-different", action="store_true",
                        help="use your own trusted compatible inputs despite differing study hashes")
    args = parser.parse_args()
    source = args.geum.resolve()
    report = check_inputs(source)
    for filename, status in report.items():
        print(f"{status:10} {filename}")
    if "MISSING" in report.values():
        parser.error("Supply all seven files. See model/README.md.")
    different = "DIFFERENT" in report.values()
    if args.mode == "check":
        return int(different)
    if different and not args.allow_different:
        parser.error("Some files differ from the study inputs. See --allow-different.")
    if not args.output:
        parser.error("Supply a new output directory.")
    output = args.output.resolve()
    if output == ROOT or ROOT in output.parents or output == source or source in output.parents:
        parser.error("Keep private outputs outside this repository and the source case.")
    if output.exists():
        parser.error("Use a new directory for each run.")
    if os.name != "nt":
        parser.error("Running DWAT requires Windows. Use python geum.py for the offline example.")
    if args.mode == "replay" and (args.cores is not None or args.algorithm != "both"):
        parser.error("Replay uses both final sets sequentially.")
    args.population, args.updates, args.runs = (500, 50, 10) if args.mode == "study" else (10, 1, 1)
    if args.cores is None:
        args.cores = 6 if args.mode == "study" else 1
    if not 1 <= args.cores <= args.population:
        parser.error("Worker count must be positive and cannot exceed population size.")
    try:
        import numpy as np
    except ImportError:
        parser.error("Install NumPy using python -m pip install -r model/requirements.txt")
    from dwat_objectives import geum_discharge_conversion
    from runNSGAII import NSGAIIalgorithm
    from runPSO import PSOalgorithm

    output.mkdir(parents=True)
    if args.mode == "replay":
        matches = replay(source, output)
        if not matches:
            print("Replayed scores differ from the archive. Inspect replay_scores.csv.")
        return int(not matches)
    plan = [("mopso", PSOalgorithm), ("nsga2", NSGAIIalgorithm)]
    for name, algorithm in plan:
        if args.algorithm not in (name, "both"):
            continue
        for run in range(args.runs):
            trial = output / name / f"run_{run:02d}"
            seed = 41300 + run
            model = prepare(source, trial, args.population, args.updates, seed)
            obs = model / "OBS_300101A.TXT"
            area, timestep, factor = geum_discharge_conversion(model / "300101A.tpl")
            manifest = {
                "algorithm": name, "run": run, "seed": seed,
                "cores": args.cores, "updates": args.updates, "population": args.population,
                "attempts_expected": (args.updates + 1) * args.population,
                "observation_sha256": hashlib.sha256(obs.read_bytes()).hexdigest(),
                "validation_observation_sha256": hashlib.sha256(
                    (model / "OBS_300101A_Val.TXT").read_bytes()).hexdigest(),
                "dwat_watershed_output_units": "mm per timestep",
                "objective_discharge_units": "m3/s",
                "watershed_area_m2": area, "model_timestep_seconds": timestep,
                "depth_mm_to_discharge_m3_s": factor,
            }
            manifest_path = trial / "run.json"
            manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
            random.seed(seed)
            np.random.seed(seed)
            start = time.perf_counter()
            cwd = Path.cwd()
            try:
                if name == "mopso":
                    algorithm(str(model), args.cores, "300101A", "300101A")
                else:
                    algorithm(str(model), args.cores, "300101A")
            finally:
                os.chdir(cwd)
            manifest["seconds"] = round(time.perf_counter() - start, 3)
            manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")

            with (model / "evaluations.csv").open(newline="") as f:
                events = list(csv.DictReader(f))
            if len(events) != manifest["attempts_expected"]:
                raise RuntimeError("Incomplete evaluation log")
            valid = sum(r["status"] == "valid" for r in events)
            print(f"{name}, seed {seed}: {valid} valid / {len(events)} attempted")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
