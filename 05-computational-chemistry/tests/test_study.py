"""Check raw measurements, sensitivity analyses and failure handling. / 复算原始数据与失败情形。"""
import csv
from itertools import combinations
import json
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"


def run(out, *args):
    return subprocess.run([sys.executable, SCRIPTS / "study.py", *args, "--out", out],
                          capture_output=True, text=True, timeout=180)


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


class Study(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        cls.out = Path(temp.name)
        cls.home = cls.out / "study"
        result = run(cls.out, "all")
        if result.returncode:
            raise RuntimeError(result.stdout + result.stderr)

    def test_environment(self):
        cmd = [sys.executable, SCRIPTS / "check_env.py"]
        valid = subprocess.run(cmd, cwd=ROOT.parent, text=True, capture_output=True)
        self.assertEqual(valid.returncode, 0, valid.stderr)
        self.assertIn("READY", valid.stdout)
        bad = subprocess.run(cmd, cwd=self.out, text=True, capture_output=True)
        self.assertNotEqual(bad.returncode, 0)
        self.assertIn("ROOT", bad.stderr)

    def test_paired(self):
        folder = self.home / "md"
        results = read(folder / "plot.csv")
        self.assertEqual([r["seed"] for r in results], ["101", "211", "307", "401", "503"])
        differences = []
        for row in results:
            first = []
            for step in ("1", "2", "4"):
                values = read(folder / row["seed"] / f"dt{step}.csv")
                self.assertEqual(len(values), 51)
                e = [float(v["total_kJ_mol"]) for v in values]
                t = [float(v["temperature_K"]) for v in values]
                first.append(e[0])
                for thin, key in ((1, "R"+step), (2, "R"+step+"_thin")):
                    peak = max(abs(x - e[0]) for x in e[::thin])
                    computed = peak / float(values[0]["kinetic_kJ_mol"])
                    self.assertAlmostEqual(computed, float(row[key]), delta=1e-12)
                self.assertAlmostEqual(statistics.correlation(t[:-1], t[1:]),
                                       float(row["lag"+step]), delta=1e-12)
            self.assertLess(max(first)-min(first), 1e-4)
            for suffix in ("", "_thin"):
                d = float(row["R4"+suffix]) - float(row["R1"+suffix])
                self.assertAlmostEqual(d, float(row["D"+suffix]), delta=1e-12)
            differences.append(float(row["D"]))
        stats = json.loads((folder / "summary.json").read_text())["parameters"]
        self.assertEqual(stats["positive"], sum(d > 0 for d in differences))
        self.assertAlmostEqual(stats["median_D"], statistics.median(differences), delta=1e-12)

    def test_rank_changes(self):
        folder = self.home / "similarity"
        summary = read(folder / "plot.csv")
        ranks = read(folder / "ranks.csv")
        self.assertEqual((len(summary), len(ranks)), (4, 44))
        expected = {("2", "2048"): (1, 2, 0, 0), ("2", "128"): (2, 1, 3, 4),
                    ("1", "2048"): (1, 4, 1, 2), ("1", "128"): (1, 4, 1, 2)}
        for r in summary:
            key = r["radius"], r["bits"]
            values = [q for q in ranks if (q["radius"], q["bits"]) == key]
            scores = {q["id"]: float(q["score"]) for q in values}
            self.assertEqual(len(scores), 11)
            self.assertNotIn("propanol", scores)
            if key == ("2", "2048"):
                baseline = scores
            ties, flips = 0, 0
            for a, b in combinations(scores, 2):
                ties += scores[a] == scores[b]
                flips += (scores[a] > scores[b] and baseline[a] < baseline[b]
                          or scores[a] < scores[b] and baseline[a] > baseline[b])
            moved = sum(v["rank"] != v["reference_rank"] for v in values)
            counts = tuple(int(r[k]) for k in ("lost", "tied_pairs", "strict_flips", "moved"))
            self.assertEqual(counts, expected[key])
            self.assertEqual(counts[1:], (ties, flips, moved))
            self.assertEqual(counts[0], int(r["distinct_ids"]) - int(r["occupied_bits"]))

    def test_grid_minima(self):
        folder = self.home / "h2"
        points = read(folder / "points.csv")
        self.assertEqual(len(points), 242)
        self.assertTrue(all(p["converged"] == "True" for p in points))
        table = read(folder / "plot.csv")
        self.assertEqual(len(table), 6)
        for row in table:
            basis = row["basis"]
            step = int(row["step_pm"])
            full = [p for p in points if p["basis"] == basis]
            self.assertEqual([int(p["pm"]) for p in full], list(range(45, 166)))
            energy = lambda p: float(p["total_Eh"])
            best = min(full[::step], key=energy)
            self.assertEqual(row["min_pm"], best["pm"])
            self.assertEqual(int(best["pm"]), 75 if step == 10 else
                             {"sto-3g": 71, "6-31g": 73}[basis])
            excess = (energy(best) - min(map(energy, full))) * 2625.49964
            self.assertAlmostEqual(float(row["excess_kJ_mol"]), excess, delta=0.001)

    def test_scf_failure(self):
        out = self.out / "failed"
        bad = run(out, "h2", "--max-cycle", "1")
        self.assertNotEqual(bad.returncode, 0)
        self.assertIn("SCF failed", bad.stderr)
        path = out / "study/h2"
        self.assertIn("False", [r["converged"] for r in read(path / "points.csv")])
        self.assertFalse((path / "figure.png").exists())
        self.assertEqual(json.loads((path / "summary.json").read_text())["status"], "failed")
        self.assertIn("incomplete run", run(out, "h2", "--redraw").stderr)

    def test_redraw(self):
        for name in ("md", "similarity", "h2"):
            folder = self.home / name
            (folder / "figure.png").unlink()
        success = run(self.out, "all", "--redraw")
        self.assertEqual(success.returncode, 0, success.stderr)
        for name in ("md", "similarity", "h2"):
            folder = self.home / name
            self.assertGreater((folder / "figure.png").stat().st_size, 10000)
            source = folder / "plot.csv"
            original = source.read_bytes()
            try:
                source.write_bytes(original + b"changed")
                result = run(self.out, name, "--redraw")
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("checksum mismatch", result.stderr)
            finally:
                source.write_bytes(original)


if __name__ == "__main__":
    unittest.main(verbosity=2)
