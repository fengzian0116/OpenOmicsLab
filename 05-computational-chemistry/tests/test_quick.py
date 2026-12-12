"""End-to-end checks / 运行真实命令，再从磁盘独立核对输出。"""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
sys.path.insert(0, str(SCRIPTS))

import md
import numpy as np
from h2 import minimum


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def invoke(out, name, *args):
    return subprocess.run([sys.executable, SCRIPTS / (name + ".py"), "--out", out, *args],
                          capture_output=True, text=True, timeout=120)


class Quick(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        cls.out = Path(temp.name)
        run = invoke(cls.out, "run_all")
        if run.returncode:
            raise RuntimeError(run.stdout + run.stderr)

    def test_files(self):
        for lab in ("md", "similarity", "h2"):
            folder = self.out / lab
            self.assertTrue(json.loads((folder / "summary.json").read_text()))
            png = (folder / (lab + ".png")).read_bytes()
            self.assertTrue(png.startswith(b"\x89PNG\r\n\x1a\n") and len(png) > 10000)

    def test_md(self):
        folder = self.out / "md"
        with np.load(folder / "start.npz") as start:
            x = start["x_nm"]
            v = start["v_nm_ps"]
        energies = []
        for dt in (1, 4):
            rows = read(folder / f"dt{dt}.csv")
            self.assertEqual(len(rows), 51)
            xyz = np.load(folder / f"dt{dt}_nm.npy")
            self.assertEqual(xyz.shape, (51, 64, 3))
            self.assertTrue(np.isfinite(xyz).all())
            np.testing.assert_allclose(xyz[0], x % 1.8, atol=1e-6, rtol=0)
            for i, row in enumerate(rows):
                self.assertEqual(row["platform"], "CPU")
                self.assertEqual(int(row["stride_steps"]) * int(row["dt_fs"]), 20)
                self.assertAlmostEqual(float(row["time_ps"]), i * 0.02, delta=1e-10)
                self.assertTrue(27.5 < float(row["temperature_K"]) < 330)
            e = np.array([float(r["total_kJ_mol"]) for r in rows])
            k0 = float(rows[0]["kinetic_kJ_mol"])
            self.assertAlmostEqual(k0, 0.5 * 39.95 * np.sum(v**2), delta=1e-4)
            self.assertLess(np.max(np.abs(e - e[0])) / k0, 0.01)
            energies.append(e[0])
        self.assertAlmostEqual(*energies, delta=1e-4)

    def test_similarity(self):
        folder = self.out / "similarity"
        rows = read(folder / "all.csv")
        self.assertEqual(len(rows), 14)
        by_id = {r["id"]: r for r in rows}
        self.assertEqual(by_id["ethanol_copy"]["first_id"], "ethanol")
        self.assertEqual(by_id["ethanol_copy"]["status"], "duplicate")
        self.assertEqual([r["id"] for r in read(folder / "rejected.csv")], ["broken"])
        self.assertEqual(float(by_id["propanol"]["score"]), 1)
        ranking = read(folder / "ranking.csv")
        names = [r["id"] for r in ranking]
        self.assertEqual(len(names), 11)
        self.assertTrue(set(names).isdisjoint({"propanol", "ethanol_copy", "broken"}))
        self.assertEqual(names[:5], ["butanol", "ethanol", "pentanol", "butane",
                                     "ethylene_glycol"])
        self.assertAlmostEqual(float(ranking[0]["score"]), 7 / 12, delta=1e-12)
        self.assertEqual([int(r["alt_rank"]) for r in ranking[:3]], [1, 3, 2])
        self.assertEqual(ranking[0]["alt_score"], ranking[2]["alt_score"])

    def test_h2(self):
        folder = self.out / "h2"
        single = read(folder / "single.csv")[0]
        self.assertEqual(single["converged"], "True")
        self.assertAlmostEqual(float(single["total_Eh"]), -1.1167593074, delta=1e-7)
        for grid, count, distance in (("coarse", 13, 0.75), ("fine", 61, 0.71)):
            rows = read(folder / f"{grid}.csv")
            self.assertEqual(len(rows), count)
            best = min(rows, key=lambda r: float(r["total_Eh"]))
            self.assertEqual(float(best["r_A"]), distance)
            for r in rows:
                self.assertEqual(r["converged"], "True")
                total = float(r["total_Eh"])
                self.assertAlmostEqual(total, float(r["nuclear_Eh"]) + float(r["electronic_Eh"]),
                                       delta=1e-10)
                self.assertAlmostEqual(float(r["relative_kJ_mol"]),
                                       (total + 1.11750077561) * 2625.49964, delta=0.001)

    def test_invalid_commands(self):
        # A rejected molecule is recoverable, a broken schema is not.
        # 单条坏结构可记录后跳过，表头错误则整次失败。
        bad = self.out / "bad.csv"
        bad.write_text("id,formula\nwater,H2O\n", encoding="utf-8")
        for name, flag, value, message in (
            ("md", "--cutoff-nm", "0.9", "cutoff < box/2"),
            ("md", "--box-nm", "nan", "box must"),
            ("md", "--dt-fs", "0", "invalid choice"),
            ("similarity", "--query", "ethanol_copy", "kept query"),
            ("similarity", "--input", bad, "expected header"),
            ("similarity", "--bits", "0", "invalid choice"),
            ("h2", "--unit", "nm", "invalid choice"),
            ("h2", "--single", "-1", "distance must"),
        ):
            with self.subTest(name=name, flag=flag):
                result = invoke(self.out / "bad", name, flag, value)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, result.stderr)

    def test_guards(self):
        with self.assertRaisesRegex(ValueError, "overlap"):
            md.check_spacing(np.array([[0.01, 0, 0], [1.79, 0, 0]]), 1.8)
        with self.assertRaisesRegex(ValueError, "excursion"):
            md.assess([dict(temperature_K=110, kinetic_kJ_mol=80, total_kJ_mol=e)
                       for e in (1, 2)])
        points = [dict(converged=True, r_A=r, total_Eh=-r) for r in (0.5, 0.6, 0.7)]
        with self.assertRaisesRegex(ValueError, "boundary"):
            minimum(points)
        points[1]["converged"] = False
        with self.assertRaisesRegex(ValueError, "SCF failed"):
            minimum(points)


if __name__ == "__main__":
    unittest.main(verbosity=2)
