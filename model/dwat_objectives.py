"""Shared scoring and evaluation records for the Geum DWAT experiments."""

import csv
from functools import lru_cache
from pathlib import Path
import re
import subprocess

import numpy as np


# Keep optimizer arithmetic finite. All legitimate objective values are smaller.
INVALID = 1e100


def valid_fitness(values):
    return all(np.isfinite(x) and abs(x) < INVALID for x in values)


def KGE(observed, predicted):
    """Original KGE (Gupta et al., 2009). Return NaN if undefined."""
    obs = np.asarray(observed, dtype=float)
    sim = np.asarray(predicted, dtype=float)
    if (obs.ndim != 1 or obs.shape != sim.shape or obs.size < 2
            or not np.isfinite(obs).all() or not np.isfinite(sim).all()):
        return float("nan")
    obs_std, sim_std = obs.std(), sim.std()
    obs_mean = obs.mean()
    if obs_std == 0 or sim_std == 0 or obs_mean == 0:
        return float("nan")
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        correlation = np.corrcoef(obs, sim)[0, 1]
        return float(1 - np.linalg.norm(
            (correlation - 1, sim_std / obs_std - 1, sim.mean() / obs_mean - 1)
        ))


def DataArrange(dates, observed, simulated):
    """Pair finite observations to this candidate's simulation on the same dates."""
    pairs = [
        (obs, simulated.get(date.replace("-", "/"), float("nan")))
        for date, obs in zip(dates, observed, strict=True) if np.isfinite(obs)
    ]
    obs, sim = np.asarray(pairs, dtype=float).reshape(-1, 2).T
    return obs, sim


@lru_cache(maxsize=32)
def geum_discharge_conversion(template):
    """Read Geum's watershed area (m²) and model step (s) from its template."""
    text = Path(template).read_text()
    steps = re.findall(r"(?m)^Parameter\s*=\s*(\d+)\s*,", text)
    node = re.search(r"(?ms)^Name\s*=\s*300101A[ \t]*\r?\n(.*?)^EndNode\b", text)
    area = re.search(r"(?m)^Topology\s*=\s*([0-9.eE+-]+)\s*,", node[1]) if node else None
    if len(steps) != 1 or not area:
        raise ValueError(f"Missing watershed area or timestep in {template}")
    area_m2, seconds = float(area[1]), int(steps[0])
    if not np.isfinite(area_m2) or area_m2 <= 0 or seconds != 86400:
        raise ValueError(f"Expected Geum daily runoff depth and a positive area in {template}")
    return area_m2, seconds, area_m2 / (1000 * seconds)


def run_model(directory, target):
    """Run one DWAT candidate and return daily mean discharge in m³/s."""
    directory = Path(directory)
    if target != "300101A":
        raise ValueError("This runoff-depth conversion is limited to the Geum 300101A watershed.")
    _, _, factor = geum_discharge_conversion(directory / "300101A.tpl")
    output = directory / "DWAT_out_temp.txt"
    output.unlink(missing_ok=True)
    with (directory / "dwat_process.log").open("wb") as log:
        subprocess.run(
            [str(directory / "DWATCMD.exe"), "DWAT_in_temp.txt", output.name, f"[{target}:8]"],
            cwd=directory, stdout=log, stderr=subprocess.STDOUT, check=True,
        )
    model = {}
    with output.open() as source:
        name = next(source, "").strip()
        heading = next(source, "").strip()
        if name != target or "Flow_Total(mm)" not in heading:
            raise ValueError(f"Expected {target} Flow_Total(mm) before conversion: {output}")
        for line in source:
            fields = line.split()
            if fields:
                model[fields[0]] = float(fields[2]) * factor
    return model


def evaluate(directory, target, obs_dates, observed, selections, metrics):
    try:
        model = run_model(directory, target)
    except (OSError, subprocess.CalledProcessError, IndexError, ValueError) as error:
        return [INVALID] * len(selections), f"model_output:{type(error).__name__}"
    obs, sim = DataArrange(obs_dates, observed, model)
    if obs.size < 2 or not np.isfinite(sim).all():
        return [INVALID] * len(selections), "insufficient_or_nonfinite_series"
    values = []
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        for selection in selections:
            metric, transform = metrics[selection]
            value = float(transform(metric(obs, sim)))
            if not valid_fitness([value]):
                return [INVALID] * len(selections), f"undefined_{metric.__name__}"
            values.append(value)
    return values, "valid"


def collect_evaluations(processes, directories, population, stage, root, param_key, param_names, objective_ids):
    """Assign exactly one evaluated result per candidate and log it for HV analysis."""
    for process in processes:
        process.join()
    failures = [(p.name, p.exitcode) for p in processes if p.exitcode != 0]
    if failures:
        raise RuntimeError(f"DWAT workers failed: {failures}")
    by_index = {}
    for directory in directories:
        path = Path(directory) / "model_result.txt"
        with path.open() as source:
            for line in source:
                index, values, status = line.rstrip("\n").split("\t")
                index = int(index)
                values = [float(item) for item in values.split(",")]
                if index in by_index or len(values) != len(objective_ids):
                    raise RuntimeError(f"Duplicate or malformed DWAT result {index} in {path}")
                if (status == "valid") != valid_fitness(values):
                    raise RuntimeError(f"DWAT result {index} has inconsistent validity status")
                by_index[index] = values, status
        path.unlink()
    if set(by_index) != set(range(len(population))):
        raise RuntimeError("DWAT result indices do not match the evaluation batch")

    metric_names = ["1-R2", "1-mR2", "1-NSE", "1-mNSE", "1-KGE",
                    "abs_PBIAS", "RMSE", "MAE", "SSQR", "chi_squared", "1-IOA"]
    trace = Path(root) / "evaluations.csv"
    write_header = not trace.exists()
    with trace.open("a", newline="", encoding="utf-8") as target:
        writer = csv.writer(target)
        if write_header:
            writer.writerow(["stage", "evaluations", "candidate", "status", *param_names,
                             *(metric_names[int(i)] for i in objective_ids)])
        for index, candidate in enumerate(population):
            values, status = by_index[index]
            candidate["fitness"] = values
            writer.writerow([stage, len(population) * stage + index + 1, index, status,
                             *candidate[param_key], *(values if status == "valid"
                                                       else [""] * len(objective_ids))])
    if stage == 0 and not any(status == "valid" for _, status in by_index.values()):
        reasons = sorted({status for _, status in by_index.values()})
        raise RuntimeError(f"No valid candidates in the initial population: {reasons}")
