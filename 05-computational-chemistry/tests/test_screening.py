"""Screening tests on invented examples / 只测试虚构的排名和数据表。"""
import csv
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import screening as vs


class Screening(unittest.TestCase):
    def test_boundary_ties(self):
        scores = {"a": 4, "b": 3, "c": 3, "d": 1}
        ans = vs.evaluate(scores, {"a", "c"}, 2)
        self.assertEqual(ans["hits_expected"], 1.5)
        self.assertEqual(ans["AUROC"], .875)
        self.assertEqual(ans["EF_fold"], 1.5)
        self.assertEqual(ans["REF_pct"], 75)
        self.assertEqual(vs.evaluate(dict(reversed(list(scores.items()))), {"a", "c"}, 2), ans)

    def test_null_ranking(self):
        ans = vs.evaluate(dict.fromkeys("abcd", 1), {"a"}, 1)
        self.assertEqual(ans["AUROC"], .5)
        self.assertEqual(ans["EF_fold"], 1)
        self.assertEqual(ans["REF_pct"], 25)

    def test_bad_rows(self):
        for args in [(100, 0, 1, 0), (20, 10, 5, 6), (10, 9, 8, 2)]:
            with self.assertRaises(ValueError):
                vs.metrics(*args)
        with self.assertRaises(ValueError):
            vs.evaluate({"a": 1, "b": 2}, {"x"}, 1)
        with self.assertRaises(ValueError):
            vs.midranks({"a": float("nan")})

    def test_classroom(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            result = vs.classroom(Path(__file__).resolve().parents[1] / "inputs/molecules.csv", out)
            self.assertEqual(result["molecules"], 11)
            with (out / "metrics.csv").open(encoding="utf-8") as f:
                rows = list(csv.DictReader(f))
            self.assertEqual(len(rows), 9)
            self.assertTrue(all(0 <= float(r["AUROC"]) <= 1 for r in rows))

    def test_comparators(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            row = dict(N="200", n="4", Ns="2", ns="1", REF="50")
            result = vs.dockm8({"toy": {"x": row, "y": row}}, out)
            self.assertEqual(result["matched_groups"], 2)
            with (out / "groups.csv").open(encoding="utf-8") as f:
                first = next(csv.DictReader(f))
            self.assertEqual(float(first["delta_pp"]), 0)
            self.assertEqual(float(first["EF_fold"]), 25)

    def test_contrasts(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            data = {(s, method): (.5, 2, 3, 4) for s in ("DUD-E", "LIT-PCBA", "MUV")
                    for method in ("GS-SP", "Flexi-LS-align", "AutoDock Vina")}
            data["MUV", "GS-SP"] = (.75, 1, 2, 3)
            self.assertEqual(vs.gscreen(data, out)["n_rows"], 6)
            with (out / "contrasts.csv").open(encoding="utf-8") as f:
                row = next(r for r in csv.DictReader(f) if r["dataset"] == "MUV")
            self.assertEqual(float(row["delta_AUROC"]), .25)
            self.assertEqual(float(row["delta_EF1"]), -1)


if __name__ == "__main__":
    unittest.main()
