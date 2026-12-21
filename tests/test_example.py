"""Check all archived choices and prevent validation leakage."""
import csv
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import geum
from validation_plot import plot
from model.run_geum import check_inputs


class SelectionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = geum.read_fronts()
        cls.pool, cls.selected = geum.select(cls.rows)

    def test_geum_case(self):
        self.assertEqual(Counter(r["algorithm"] for r in self.rows),
                         {"MOPSO": 462, "NSGA-II": 713})
        with (ROOT / "model/config/AutoCal/PSO_par.def").open() as f:
            entries = [s.split() for s in f if s.startswith("P_")]
        self.assertEqual([c[0] for c in entries], list(geum.PARAMETERS))
        for name, lo, hi in entries:
            self.assertTrue(all(float(lo) - 1e-12 <= r[name] <= float(hi) + 1e-12
                                for r in self.rows), name)

    def test_all_twenty_compromises(self):
        # Reference evaluation numbers from the archived Geum run log, in seed order.
        self.assertEqual([r["evaluation"] for r in self.pool], [
            24101, 20528, 24284, 19914, 24671, 24271, 23332, 21701, 23867, 25206,
            25032, 17716, 23585, 24295, 17885, 24214, 17880, 24669, 18068, 25072,
        ])

    def test_table_5(self):
        expected = [
            ("MOPSO", 41307, 21701, 0.8346, 1.8058, 3.195),
            ("NSGA-II", 41300, 25032, 0.7423, 2.6497, 3.990),
        ]
        for r, (method, seed, number, kge, bias, rmse) in zip(self.selected, expected, strict=True):
            self.assertEqual((r["algorithm"], r["seed"], r["evaluation"]), (method, seed, number))
            self.assertEqual(round(r["val_KGE"], 4), kge)
            self.assertEqual(round(r["val_PBIAS"], 4), bias)
            self.assertEqual(round(r["val_RMSE"], 3), rmse)

    def test_no_validation_leakage(self):
        calibration_only = [{k: v for k, v in r.items() if not k.startswith("val_")}
                            for r in reversed(self.rows)]
        pool, selected = geum.select(calibration_only)
        for old, new in ((self.pool, pool), (self.selected, selected)):
            self.assertEqual([(r["algorithm"], r["seed"], r["evaluation"]) for r in old],
                             [(r["algorithm"], r["seed"], r["evaluation"]) for r in new])

    def test_constant_objectives(self):
        x = dict(cal_KGE=0.8, cal_PBIAS=2, cal_RMSE=3)
        y = dict(cal_KGE=0.7, cal_PBIAS=-2, cal_RMSE=3)
        self.assertEqual(geum.distances([x, y]), [0, 1])

    def test_run_means(self):
        values = geum.summarize(self.pool)
        means = [round(r["mean"], 5) for r in values if r["metric"] == "KGE"]
        self.assertEqual(means, [0.94154, 0.80378, 0.93735, 0.76099])

    def test_export_and_plot(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "selected.csv"
            geum.save_csv(path, self.selected)
            with path.open(newline="") as f:
                self.assertEqual(len(list(csv.DictReader(f))), 2)
            svg = path.with_suffix(".svg")
            plot(self.pool, self.selected, svg)
            ElementTree.parse(svg)
            self.assertEqual(svg.read_text(encoding="utf8"),
                             (ROOT / "docs/validation.svg").read_text(encoding="utf8"))

    def test_missing_inputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            status = check_inputs(Path(tmp))
            self.assertEqual(len(status), 7)
            self.assertEqual(set(status.values()), {"MISSING"})


if __name__ == "__main__":
    unittest.main()
