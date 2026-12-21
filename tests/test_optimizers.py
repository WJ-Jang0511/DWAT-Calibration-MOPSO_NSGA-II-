"""Exercise both optimizers against a synthetic command-line model on POSIX."""

import csv
from datetime import date, timedelta
import importlib.util
import math
import os
from pathlib import Path
import random
import shlex
import sys
from tempfile import TemporaryDirectory
import unittest


MODEL = Path(__file__).resolve().parents[1] / "model"
BOUNDS = {
    "P_riv_th": (0.1, 2), "P_ku_riv": (1e-6, 1), "P_aqf_S": (0.01, 0.1),
    "P_soil_th": (0.01, 5), "P_theta_s": (0.3, 0.65),
    "P_ks_per": (0.0001, 0.08), "P_ksi_per": (0.0001, 0.8),
}

# Only the interface is simulated. The stub checks each generated model input.
STUB = r"""
from datetime import date, timedelta
from pathlib import Path
import sys

assert sys.argv[1:] == ["DWAT_in_temp.txt", "DWAT_out_temp.txt", "[300101A:8]"]
text = Path(sys.argv[1]).read_text()
assert "# P_" not in text
fields = dict(line.split(" = ", 1) for line in text.splitlines() if " = " in line)
for key in ("Rainfall", "Series"):
    assert Path(fields[key]).read_bytes() == b"synthetic"
soil = list(map(float, fields["Soil"].split(",")))
river = list(map(float, fields["River"].split(",")))
assert 10 <= soil[1] <= 5000 and 100 <= river[2] <= 2000
scale = 0.5 + soil[2] + river[3]
day = date(1991, 1, 1)
with Path(sys.argv[2]).open("w") as out:
    out.write("300101A\nDate Time Flow_Total(mm)\n")
    while day < date(2023, 1, 1):
        flow = scale * (1 + day.day % 7)
        out.write(f"{day.isoformat().replace('-', '/')} 00:00 {flow}\n")
        day += timedelta(days=1)
"""


def make_inputs(source):
    for name in ("AutoCal/DWATData.dll", "AutoCal/DWATModel.dll",
                 "DWAT_Climate/248_Jangsu.dat", "Import/Run1_300101A_Sewage.dat"):
        path = source / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"synthetic")
    model = source / "AutoCal"
    exe = model / "DWATCMD.exe"
    # Use this interpreter even if its installation path contains spaces.
    exe.write_text(f'#!/bin/sh\nexec {shlex.quote(sys.executable)} -I -S - "$@" <<\'PY\'\n{STUB}\nPY\n')
    exe.chmod(0o700)
    for suffix, first, last in [("", 2012, 2017), ("_Val", 2018, 2022)]:
        with (model / f"OBS_300101A{suffix}.TXT").open("w") as obs:
            obs.write("Date\tObserved\n")
            day = date(first, 1, 1)
            while day.year <= last:
                value = "" if day.day == 13 else 2 + day.day % 5
                obs.write(f"{day}\t{value}\n")
                day += timedelta(days=1)


@unittest.skipUnless(os.name == "posix", "The model stub uses a POSIX launcher")
@unittest.skipUnless(importlib.util.find_spec("numpy"), "Optimizer tests require NumPy")
class OptimizerTests(unittest.TestCase):
    def test_replay_with_synthetic_inputs(self):
        sys.path.insert(0, str(MODEL))
        self.addCleanup(sys.path.remove, str(MODEL))
        import run_geum
        with TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            make_inputs(root / "case")
            # Synthetic flows exercise the scoring pipeline and must differ from the study.
            self.assertFalse(run_geum.replay(root / "case", root / "out"))
            with (root / "out" / "replay_scores.csv").open(newline="") as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual([r["period"] for r in rows], ["cal", "val", "cal", "val"])
            self.assertEqual([int(r["n"]) for r in rows], [2120, 1766, 2120, 1766])
            for row in rows:
                self.assertTrue(all(math.isfinite(float(row[k])) for k in ("KGE", "PBIAS", "RMSE")))

    def test_geum_optimizers(self):
        sys.path.insert(0, str(MODEL))
        self.addCleanup(sys.path.remove, str(MODEL))
        import numpy as np
        import run_geum
        from runPSO import PSOalgorithm
        from runNSGAII import NSGAIIalgorithm

        self.addCleanup(random.setstate, random.getstate())
        self.addCleanup(np.random.set_state, np.random.get_state())
        with TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            source = root / "source"
            make_inputs(source)
            for name, optimize, args in [
                ("mopso", PSOalgorithm, ("300101A", "300101A")),
                ("nsga2", NSGAIIalgorithm, ("300101A",)),
            ]:
                with self.subTest(algorithm=name):
                    model = run_geum.prepare(source, root / name, 10, 1, 41300)
                    random.seed(41300)
                    np.random.seed(41300)
                    cwd = Path.cwd()
                    try:
                        optimize(str(model), 1, *args)
                    finally:
                        os.chdir(cwd)
                    with (model / "evaluations.csv").open(newline="") as stream:
                        rows = list(csv.DictReader(stream))
                    self.assertEqual([int(r["stage"]) for r in rows], [0] * 10 + [1] * 10)
                    self.assertEqual([int(r["evaluations"]) for r in rows], list(range(1, 21)))
                    for row in rows:
                        self.assertEqual(row["status"], "valid")
                        for key in ("1-KGE", "abs_PBIAS", "RMSE"):
                            self.assertTrue(math.isfinite(float(row[key])))
                        for key, (lo, hi) in BOUNDS.items():
                            self.assertTrue(lo - 1e-12 <= float(row[key]) <= hi + 1e-12, key)


if __name__ == "__main__":
    unittest.main()
