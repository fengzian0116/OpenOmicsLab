"""Pinned source workbooks for the three applied studies / 三篇应用论文的公开工作簿。"""
import csv
import hashlib
import io
import math
from pathlib import Path
import posixpath
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

from common import ROOT, require

CACHE = ROOT / ".local" / "applications"
# DOI suffix, supplementary file, SHA-256. Original bytes only / 只接受原始文件。
FILES = {
    "A": ("s41467-026-73252-4", "41467_2026_73252_MOESM4_ESM.xlsx",
          "cff9e00dc60b3c272fdd14732a1800251628a434d4e03c92a79f3b3403274dd1"),
    "B": ("s41467-026-70759-8", "41467_2026_70759_MOESM4_ESM.xlsx",
          "86070a6317d0bb031a7c2bbd9c06d60c8a1a0eddb2fb0cf206bc42b886df795d"),
    "C": ("s41467-026-69109-5", "41467_2026_69109_MOESM3_ESM.xlsx",
          "79b5de9dffd352a4304c37afaed32d48f81ae8815019985352489333c3453e06"),
}
TEMPERATURES = (43, 47, 50, 55, 58, 62)
MOLECULES = {"22-NB": 44, "11-NB": 44, "11-NB-8DMe": 50, "11-NB-2DMe": 50}
ENERGY_KEYS = ("compound", "syn_kJ_mol", "anti_kJ_mol", "ts_kJ_mol")
X = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"


def url(case):
    doi, filename, _ = FILES[case]
    return ("https://static-content.springer.com/esm/art%3A10.1038%2F"
            + doi + "/MediaObjects/" + filename)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def verified(case, fetch=False, cache=CACHE):
    _, name, expected = FILES[case]
    path = cache / name
    if not path.exists():
        require(fetch, f"Missing {name}. Use --fetch or save the original workbook in .local/applications/")
        req = urllib.request.Request(url(case), headers={"User-Agent": "OpenOmicsLab/5"})
        with urllib.request.urlopen(req, timeout=90) as response:
            raw = response.read(40 * 1024 * 1024)
        require(digest(raw) == expected, "Download SHA-256 mismatch. Check publisher version.")
        cache.mkdir(exist_ok=True, parents=True)
        with path.open("xb") as sink:
            sink.write(raw)
    raw = path.read_bytes()
    require(digest(raw) == expected, f"SHA-256 mismatch: {name}. Keep this copy and check its origin.")
    return raw


def worksheets(raw, wanted):
    """Read cached cell values. No Office, formulas or macros / 只读缓存值，不运行公式或宏。"""
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        rel = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        paths = {r.get("Id"): posixpath.normpath(posixpath.join("xl", r.get("Target"))).lstrip("/")
                 for r in rel if r.get("TargetMode") != "External"}
        book = ET.fromstring(z.read("xl/workbook.xml"))
        tabs = {s.get("name"): paths[s.get(REL)] for s in book.iter(X + "sheet")}
        require(set(wanted) <= tabs.keys(), "Missing sheet. Check the workbook edition.")
        strings = ["".join(x.text or "" for x in item.iter(X + "t"))
                   for item in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        result = {}
        for name in wanted:
            grid = {}
            for cell in ET.fromstring(z.read(tabs[name])).iter(X + "c"):
                v = cell.findtext(X + "v")
                if not v:
                    continue
                ref = cell.get("r")
                require(ref not in grid, "Repeated cell")
                grid[ref] = strings[int(v)] if cell.get("t") == "s" else v
            result[name] = grid
    return result


def number(grid, key):
    try:
        value = float(grid[key])
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"Missing or non-numeric cell: {key}") from exc
    require(math.isfinite(value), f"Non-finite value: {key}")
    return value


def thermal_input(grid):
    # Keep all three biological replicates / 保留三次生物学重复各自的读数。
    result = {}
    for label, header in (("Veh", 2), ("EN10", 10)):
        require(grid.get(f"A{header}") == label and grid.get(f"N{header}") == "mean"
                and grid.get(f"O{header}") == "sd", "Check Fig. 2d header")
        for c in "BFJ":
            require(grid.get(f"{c}{header}") == "Raw", "Expected raw intensities")
        result[label] = []
        for i, temp in enumerate(TEMPERATURES, header+1):
            require(number(grid, f"S{i}") == temp == number(grid, f"M{i}"), "Temperature key mismatch")
            raw = [number(grid, c+str(i)) for c in "BFJ"]
            require(min(raw) >= 0 and (i > header+1 or min(raw) > 0), "Invalid intensity or baseline")
            result[label].append(dict(temp=temp, raw=raw,
                                      norm=[number(grid, c+str(i)) for c in "TUV"],
                                      mean=number(grid, f"N{i}"), sd=number(grid, f"O{i}")))
    return result


def trace_input(grid):
    require(grid.get("A1") == "time (ns)", "Expected ns")
    for run, col in enumerate("BCDE", 1):
        require(grid.get(col+"1") == f"Run{run} Calpha (Angs)", "Check run and distance units")
    require("A5003" not in grid, "Unexpected extra frame")
    rows = []
    for i in range(5001):
        values = [number(grid, c+str(i+2)) for c in "ABCDE"]
        require(abs(values[0]-i/10) < 1e-7 and min(values[1:]) >= 0,
                "Expected a 0.1 ns grid and nonnegative RMSD")
        rows.append(values)
    return rows


def geometries(tabs):
    # Ground and excited structures stay separate / 分开 S0、过渡态及 S1。
    result = {}
    for name, count in MOLECULES.items():
        g = tabs[name]
        groups = {}
        for col, state, conformer in (("ABCD", "S0", "syn"), ("FGHI", "S0", "anti"),
                                      ("KLMN", "S0", "TS"), ("PQRS", "S1", "syn"),
                                      ("UVWX", "S1", "anti")):
            c = col[0]
            require(g.get(c+"1") == f"{name}-{conformer}" and g.get(c+"2") == "Gas-"+state,
                    f"Check state columns in {name}")
            require([g.get(v+"4") for v in col[1:]] == list("XYZ"), "Expected XYZ headers")
            atoms = []
            for i in range(5, 5+count):
                element = g.get(c+str(i))
                require(element in ("C", "H", "N", "O"), f"Unexpected atom at {name} {c}{i}")
                atoms.append((element, *(number(g, v+str(i)) for v in col[1:])))
            require(c+str(count+5) not in g, "Extra coordinate row")
            groups[state+"_"+conformer] = atoms
        require(len({tuple(sorted(x[0] for x in block)) for block in groups.values()}) == 1,
                "Compositions disagree between states")
        result[name] = groups
    return result


def source(case, fetch=False, cache=CACHE):
    raw = verified(case, fetch, cache)
    if case == "A":
        tab = "Fig. 2d"
        return thermal_input(worksheets(raw, [tab])[tab])
    if case == "B":
        tab = "Figure S9-panel e"
        return trace_input(worksheets(raw, [tab])[tab])
    return geometries(worksheets(raw, MOLECULES))


def parse_levels(raw):
    """Relative Gibbs energies transcribed by the reader / 由读者核对后录入相对自由能。"""
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig")))
    require(reader.fieldnames == list(ENERGY_KEYS), "Check headers and kJ/mol units")
    levels = {}
    for row in reader:
        name = row["compound"]
        require(name in MOLECULES and name not in levels and None not in row, "Unexpected compound or row")
        a, b, ts = [number(row, k) for k in ENERGY_KEYS[1:]]
        require(min(a, b) == 0 and max(a, b) < ts < 1000, "Check reference zero, units and TS ordering")
        levels[name] = (a, b, ts)
    require(levels.keys() == MOLECULES.keys(), "One row required per compound")
    return {name: levels[name] for name in MOLECULES}
