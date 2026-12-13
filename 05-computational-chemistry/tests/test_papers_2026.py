"""Synthetic checks only. No paper downloads or paper calculations.
仅使用自造数据，不下载论文文件，不计算论文结果。
"""
import csv
import io
import math
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
import zipfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import paper_inputs as inputs
import papers_2026 as lab
import numpy as np


class Exercises(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.out = Path(folder.name)

    def read_rows(self, filename):
        with (self.out / filename).open(encoding="utf-8") as f:
            return list(csv.DictReader(f))

    def test_offline_and_checksum(self):
        with patch("urllib.request.urlopen", side_effect=AssertionError("network")):
            with self.assertRaisesRegex(ValueError, "Missing"):
                inputs.verified_files("liquid", cache=self.out)
            (self.out / inputs.ZIP).write_bytes(b"wrong file")
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                inputs.verified_files("liquid", cache=self.out)

        # An empty name must not switch from calculation to check-only mode.
        # 空名字不得让计算悄悄变成输入检查。非法名字一律在读取数据前拒绝。
        for name in ("", "nul", "con", "lpt1", "aux", "../out"):
            with self.subTest(name=name), patch.object(sys, "argv", ["lab", "classroom", "--run", name]):
                with patch.object(lab, "verified_files", side_effect=AssertionError("input read")):
                    with self.assertRaisesRegex(ValueError, "run name"):
                        lab.main()

    def test_missing_and_fit(self):
        # Artificial line, intentionally misleading fitted column. / 人工直线和误导性的拟合列。
        text = "# toy\npanel,h_label,T,N_over_TSconf,D_A,ln_D_fit,A,h\n"
        for h, (label, count) in enumerate(zip(("classical", "h_a", "h_b", "h_c"), (10, 14, 12, 7))):
            for i in range(1, count+1):
                text += f"main,{label},{i},{i},{math.exp(2-0.25*i)},99,,\n"
            text += f"inset,{label},,,,,0.25,{h}\n"
        text += "main,h_c,0.498869,9,nan,99,,\n"
        stream = io.BytesIO()
        with zipfile.ZipFile(stream, "w") as z:
            z.writestr("SourceData_Fig6.csv", text)
        data = inputs.liquid_input({inputs.ZIP: stream.getvalue()})
        result = lab.liquid(data, self.out)
        self.assertEqual(result["n_used"], 43)
        self.assertEqual(result["excluded_missing_D_A"], [("h_c", "0.498869")])
        for row in self.read_rows("fits.csv"):
            self.assertAlmostEqual(float(row["delta_A"]), 0)
            self.assertAlmostEqual(float(row["intercept"]), 2)
        self.assertTrue((self.out / "figure.png").is_file())
        for xs in [[(1, 2, 1)]*3, [(1, 1, 0), (2, 2, 1), (3, 3, 1)]]:
            with self.assertRaises(ValueError):
                lab.log_fit(xs)

    def test_equal_size_different_indices(self):
        actual = lab.occupied(["CCO"], 1, 128)
        self.assertEqual(actual, lab.occupied(["CCO", "OCC"], 1, 128))
        wrong = actual - {min(actual)} | {min(set(range(128))-actual)}
        result = lab.bits((["CCO"], {1: (128, wrong)}), self.out)
        row = self.read_rows("vocabulary.csv")[0]
        self.assertFalse(result["same_sets"])
        self.assertEqual((row["missing"], row["extra"]), ("1", "1"))

    def test_noninteracting_levels(self):
        # Two fictitious levels, no two-electron interaction. / 两个虚构能级，无电子间作用。
        e = lab.sector_energies(np.diag([-1., 0.5]), np.zeros((2,)*4), 0.4, 2)
        np.testing.assert_allclose(list(e.values()), [0.4, -0.6, -1.6, -1.1, -0.6])
        # Five orbitals, packed integrals. / 五个虚构轨道和压缩格式积分。
        h1 = np.diag([-3., -1., .25, .75, 10.])
        e = lab.sector_energies(h1, np.zeros((15, 15)), 1., 5)
        self.assertEqual(len(e), 11)
        self.assertEqual(min(e, key=e.get), 4)
        self.assertAlmostEqual(e[4], -7.)

    def test_energy_accounting(self):
        with patch.object(lab, "lih_point", return_value={3: -2.0, 4: -1.0}):
            lab.lih([(1., -2., -1.9, .1), (2., -2., -1.8, .2)], self.out)
        row = self.read_rows("energy.csv")[0]
        self.assertEqual(row["lowest_N"], "3")
        self.assertAlmostEqual(float(row["error_check_Eh"]), 0)
        self.assertAlmostEqual(float(row["delta_lowest_Eh"]), 0)
        self.assertAlmostEqual(float(row["delta_neutral_Eh"]), 1)


if __name__ == "__main__":
    unittest.main()
