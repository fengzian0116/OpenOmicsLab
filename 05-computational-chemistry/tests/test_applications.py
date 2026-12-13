"""Offline tests with invented numbers only / 只用自造数据测试。"""
import contextlib
import io
import json
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
import zipfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from application_inputs import (ENERGY_KEYS, FILES, MOLECULES, TEMPERATURES, geometries,
                                parse_levels, thermal_input, trace_input, verified, worksheets)
from application_models import (advance, comparison, energy_rows, lifetime, normalized,
                                teaching_screen, toy_levels, toy_thermal, toy_trace, windows, xvg_rows)
from applications import main, prepare
from check_labels import atom_counts


class Applied(unittest.TestCase):
    def test_integrity(self):
        with TemporaryDirectory() as folder:
            for c, (_, name, _) in FILES.items():
                path = Path(folder)
                with self.assertRaisesRegex(ValueError, "Missing"):
                    verified(c, cache=path)
                (path/name).write_bytes(b"not the publication")
                with self.assertRaisesRegex(ValueError, "SHA-256"):
                    verified(c, cache=path)

    def test_workbook_names_and_values(self):
        # Relationships determine sheet names. / 工作表名通过关系表映射。
        b = io.BytesIO()
        tag = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
        rel = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
        with zipfile.ZipFile(b, "w") as z:
            z.writestr("xl/workbook.xml", f'<workbook xmlns="{tag}" xmlns:r="{rel}">'
                       '<sheets><sheet name="Test" r:id="rId3"/></sheets></workbook>')
            z.writestr("xl/_rels/workbook.xml.rels", '<Relationships><Relationship Id="rId3" '
                       'Target="worksheets/sheet9.xml"/></Relationships>')
            z.writestr("xl/sharedStrings.xml", f'<sst xmlns="{tag}"><si><t>Card</t></si></sst>')
            z.writestr("xl/worksheets/sheet9.xml", f'<worksheet xmlns="{tag}"><sheetData>'
                       '<row><c r="A1" t="s"><v>0</v></c><c r="B1"><v>4.5</v></c></row>'
                       '</sheetData></worksheet>')
        self.assertEqual(worksheets(b.getvalue(), ["Test"]), {"Test": {"A1": "Card", "B1": "4.5"}})
        with self.assertRaises(ValueError):
            worksheets(b.getvalue(), ["Wrong sheet"])

    def test_atom_names_and_masses(self):
        text = ("[ atoms ]\n; comments\n1 CA 1 EX C1 1 0 12.011\n2 HA 1 EX H1 1 0 1.008\n"
                "3 OH 1 EX O1 1 0 15.999\n[ bonds ]\n1 3 1")
        self.assertEqual(atom_counts(text), ("EX", {"C": 1, "H": 1, "O": 1}))
        with self.assertRaises(ValueError):
            atom_counts(text.replace("12.011", "16.0"))
        with self.assertRaises(ValueError):
            atom_counts(text.replace("H1", "Cl1"))

    def test_survivors(self):
        stages = teaching_screen()
        self.assertEqual(list(map(len, stages)), [12, 8, 5, 3, 2])
        self.assertEqual({r["card"] for r in stages[-1]}, {"C04", "C01"})
        with self.assertRaises(ValueError):
            advance([dict(rank=1), dict(rank=1)], "rank", 1)

    def test_signals(self):
        toy = toy_thermal()
        # Scaling a whole replicate must not affect normalized values.
        # 同一列的信号都乘以相同系数，归一化结果应保持不变。
        for obs in toy["Control"]:
            obs["raw"][1] *= 3
        values = normalized(toy)
        self.assertEqual(values[3]["mean_pct"], 20)
        self.assertEqual(values[3]["sd_n_minus_1"], 2)
        self.assertAlmostEqual(values[3]["sd_n"], math.sqrt(8/3))
        test = comparison(values)
        self.assertEqual(test["delta_pp"], 28)
        self.assertEqual(test, comparison(list(reversed(values))))
        margin = 2.7764451052 * math.sqrt(20/3)
        self.assertAlmostEqual(test["ci95_low_pp"], 28-margin)
        self.assertAlmostEqual(test["ci95_high_pp"], 28+margin)
        with self.assertRaises(ValueError):
            comparison(values[:6] * 2)
        self.assertEqual(test["df"], 4)
        self.assertAlmostEqual(test["t"], 28/math.sqrt(20/3))
        self.assertAlmostEqual(test["p_two_sided"], .00041030734)
        toy["Control"][0]["raw"][1] = 0
        with self.assertRaises(ValueError):
            normalized(toy)

    def test_thermal_cells(self):
        g = {}
        for label, row in (("Veh", 2), ("EN10", 10)):
            g["A"+str(row)], g["N"+str(row)], g["O"+str(row)] = label, "mean", "sd"
            g.update({k+str(row): "Raw" for k in "BFJ"})
            for i, temp in enumerate(TEMPERATURES, row+1):
                for col in "MS":
                    g[col+str(i)] = temp
                g.update({c+str(i): 100 for c in "BFJTUVN"})
                g["O"+str(i)] = 0
        self.assertEqual(len(normalized(thermal_input(g))), 12)
        g["S14"] = "54"
        with self.assertRaises(ValueError):
            thermal_input(g)

    def test_trace(self):
        g = {f"{k}1": f"Run{j} Calpha (Angs)" for j, k in enumerate("BCDE", 1)}
        g["A1"] = "time (ns)"
        for i in range(5001):
            g[f"A{i+2}"] = str(i/10)
            g.update({c+str(i+2): str(run) for run, c in enumerate("BCDE", 1)})
        w = windows(trace_input(g))
        self.assertEqual(len(w), 12)
        self.assertEqual([q["frames"] for q in w[:3]], [4901, 4801, 4501])
        self.assertEqual(w[-1]["median_A"], 4)
        g["A202"] = "19.9"
        with self.assertRaises(ValueError):
            trace_input(g)
        g["A202"], g["B3"] = "20", "NaN"
        with self.assertRaises(ValueError):
            trace_input(g)

    def test_xvg(self):
        ref = [[0, 1, 2, 3, 4], [.1, 2, 3, 4, 5]]
        x = xvg_rows(b"@ title\n# test\n0 .2\n0.1 .3\n", 2, ref)
        self.assertEqual([p["delta_A"] for p in x], [0., 0.])
        # Distinct printed times can still refer to the same frame.
        # 两个打印时间不同，仍可能落到同一帧。
        for raw in [b"0 0\n", b"0 0\n100 2\n", b"0 0\n0 1\n", b"0 0 1\n", b"0 -1\n",
                    b"0 .2\n.000001 .3\n"]:
            with self.assertRaises(ValueError):
                xvg_rows(raw, 2, ref)
        self.assertEqual(windows(toy_trace())[1]["frames"], 481)

    def test_level_directions(self):
        s = energy_rows(toy_levels())
        self.assertEqual([r["barrier_kJ_mol"] for r in s], [64, 60, 84, 80, 67, 76, 96, 95])
        self.assertAlmostEqual(s[0]["half_s"]/s[1]["half_s"], math.exp(4000/(8.314462618*298)), 7)
        self.assertAlmostEqual(s[0]["half_s"], .01843914, places=7)
        self.assertGreater(s[0]["plus_0_1_s"], s[0]["half_s"])
        for gap in (0, math.nan, -10, 64000):
            with self.assertRaises(ValueError):
                lifetime(gap)

    def test_transcription(self):
        csv = ",".join(ENERGY_KEYS)+"\n"+"".join(f"{n},0,3,64\n" for n in MOLECULES)
        self.assertEqual(len(parse_levels(csv.encode())), 4)
        for mut in (csv.replace("kJ", "kcal"), csv.replace(",3,", ",,"),
                    csv.replace(",3,", ",80,"), csv+"22-NB,0,2,64\n", csv.replace("0,3", "1,3")):
            with self.assertRaises(ValueError):
                parse_levels(mut.encode())

    def test_coordinate_blocks(self):
        tabs = {}
        for name, count in MOLECULES.items():
            g = {}
            for cols, state, label in zip(("ABCD","FGHI","KLMN","PQRS","UVWX"),
                                          ("S0","S0","S0","S1","S1"), ("syn","anti","TS","syn","anti")):
                g[cols[0]+"1"] = name+"-"+label
                g[cols[0]+"2"] = "Gas-"+state
                g.update({c+"4": x for c, x in zip(cols[1:], "XYZ")})
                for i in range(5, count+5):
                    g.update({c+str(i): x for c, x in zip(cols, ["C", i, 0, 0])})
            tabs[name] = g
        with TemporaryDirectory() as folder:
            dest = Path(folder)
            self.assertEqual(prepare(geometries(tabs), dest)["coordinate_blocks"], 20)
            self.assertEqual(len(list(dest.glob("*.xyz"))), 20)
            with self.assertRaises(ValueError):
                parse_levels((dest/"levels.csv").read_bytes())
        tabs["22-NB"]["K2"] = "Gas-S1"
        with self.assertRaises(ValueError):
            geometries(tabs)

    def test_demo_output_and_no_overwrite(self):
        with TemporaryDirectory() as folder, contextlib.redirect_stdout(io.StringIO()):
            root = Path(folder)
            for c in "ABC":
                main([c, "--demo", "first"], root=root)
                dest = root/"results"/"applications"/c/"demo"/"first"
                summary = json.loads((dest/"summary.json").read_text(encoding="utf-8"))
                self.assertEqual((summary["status"], summary["source"]), ("complete", "invented"))
                self.assertTrue((dest/"figure.png").read_bytes().startswith(b"\x89PNG"))
                with self.assertRaises(ValueError):
                    main([c, "--demo", "first"], root=root)
            with self.assertRaises(ValueError):
                main(["A", "--demo", "../outside"], root=root)


if __name__ == "__main__":
    unittest.main(verbosity=2)
