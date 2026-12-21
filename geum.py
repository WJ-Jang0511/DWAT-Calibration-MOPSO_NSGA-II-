"""Select Geum compromises from archived Pareto fronts using only Python's standard library."""

import argparse
import csv
import math
import statistics
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FRONTS = ROOT / "data" / "geum_fronts.csv"
METHODS = ("MOPSO", "NSGA-II")
PARAMETERS = ("P_riv_th", "P_ku_riv", "P_aqf_S", "P_soil_th", "P_theta_s", "P_ks_per", "P_ksi_per")
METRICS = ("KGE", "PBIAS", "RMSE")
PERIODS = {"cal": 1787, "val": 1547}
IDS = ("algorithm", "run_index", "seed", "evaluation")


def read_fronts(path=FRONTS):
    """Read the public fixture and check its structure before selecting candidates."""
    with Path(path).open(newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    seen = set()
    for line, row in enumerate(rows, 2):
        try:
            for key in IDS[1:]:
                row[key] = int(row[key])
            name, run, seed, number = (row[k] for k in IDS)
            if name not in METHODS or run not in range(10) or seed != 41300 + run:
                raise ValueError("unexpected method or seed")
            if not 1 <= number <= 25500 or (name, seed, number) in seen:
                raise ValueError("invalid or duplicate evaluation")
            seen.add((name, seed, number))
            for key in PARAMETERS:
                row[key] = float(row[key])
                if not math.isfinite(row[key]):
                    raise ValueError(key)
            for prefix, count in PERIODS.items():
                if int(row[f"{prefix}_n"]) != count:
                    raise ValueError("unexpected day count")
                for metric in METRICS:
                    key = f"{prefix}_{metric}"
                    row[key] = float(row[key])
                    if not math.isfinite(row[key]):
                        raise ValueError(key)
                if row[f"{prefix}_RMSE"] < 0:
                    raise ValueError("negative RMSE")
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError(f"{path}, row {line}: {exc}") from exc
    if len(rows) != 1175 or len({(r['algorithm'], r['seed']) for r in rows}) != 20:
        raise ValueError("Expected 1,175 retained solutions across 20 runs")
    return rows


def losses(row):
    return 1 - row["cal_KGE"], abs(row["cal_PBIAS"]), row["cal_RMSE"]


def distances(rows):
    """Normalize on exactly this pool. A constant objective contributes zero."""
    vectors = [losses(r) for r in rows]
    bounds = [(min(c), max(c)) for c in zip(*vectors)]
    return [
        math.hypot(*((value - lo) / (hi - lo) if hi > lo else 0.0
                     for value, (lo, hi) in zip(v, bounds)))
        for v in vectors
    ]


def select(rows):
    """One compromise per run, then one per method using common bounds."""
    groups = defaultdict(list)
    for r in rows:
        groups[r["algorithm"], r["seed"]].append(r)
    pool = []
    for key in sorted(groups):
        group = groups[key]
        d, best = min(zip(distances(group), group), key=lambda p: (p[0], p[1]["evaluation"]))
        pool.append(dict(best, within_run_distance=d))
    for r, d in zip(pool, distances(pool)):
        r["common_distance"] = d
    selected = []
    for method in sorted({r["algorithm"] for r in pool}):
        candidates = [r for r in pool if r["algorithm"] == method]
        selected.append(min(candidates, key=lambda r: (r["common_distance"], r["seed"])))
    return pool, selected


def summarize(pool):
    """Describe the repeated runs separately from the two selected parameter sets."""
    result = []
    for method in METHODS:
        runs = [r for r in pool if r["algorithm"] == method]
        for period in PERIODS:
            for metric in METRICS:
                values = [r[f"{period}_{metric}"] for r in runs]
                if metric == "PBIAS":
                    values = list(map(abs, values))
                result.append(dict(algorithm=method, period=period,
                                   metric="abs_PBIAS" if metric == "PBIAS" else metric,
                                   runs=len(runs), mean=statistics.mean(values),
                                   sample_sd=statistics.stdev(values), minimum=min(values),
                                   maximum=max(values)))
    return result


def save_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results",
                        help="Directory for three derived CSV files and a plot (default: results/)")
    args = parser.parse_args()
    rows = read_fronts()
    pool, selected = select(rows)
    summary = summarize(pool)
    args.output.mkdir(parents=True, exist_ok=True)
    save_csv(args.output / "run_compromises.csv", pool)
    save_csv(args.output / "selected.csv", selected)
    save_csv(args.output / "run_summary.csv", summary)

    from validation_plot import plot
    plot(pool, selected, args.output / "validation.svg")

    print(f"Geum 300101A   {len(rows):,} candidates -> {len(pool)} runs -> {len(selected)} selections")
    print("Calibration 2012-2017   Validation 2018-2022   Archived scores")
    print("Method     Seed   Eval    Mean val KGE    Final KGE    PBIAS (%)    RMSE (m3/s)")
    for r in selected:
        method = r["algorithm"]
        avg = next(x["mean"] for x in summary if x["algorithm"] == method
                   and x["period"] == "val" and x["metric"] == "KGE")
        print(f"{method:9} {r['seed']:5}  {r['evaluation']:5}       {avg:.5f}"
              f"       {r['val_KGE']:.4f}       {r['val_PBIAS']:+.4f}        {r['val_RMSE']:.3f}")
    print(f"Output: {args.output}")


if __name__ == "__main__":
    main()
