"""Pinned, read-only inputs for the paper exercises / 论文练习的固定版本输入。"""
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

from common import ROOT, require

CACHE = ROOT / ".local" / "papers-2026"
VOCAB = ("https://raw.githubusercontent.com/Shifa-Zhong/CF-MF-project/"
         "dea2dbb6c18fd3f3898fb80897b97245d3dc96d6/vocab/")
LIH = ("https://raw.githubusercontent.com/jervaal/cd-adapt-vqe/"
       "2ec51e49e0c430626b0e037dd4b5ea64346f6709/cd_adapt_vqe/data/LiH/")
ZIP = "41467_2026_71210_MOESM3_ESM.zip"
BOOK = "LiH_CD_ADAPT_Curva_Disociacion_l1.xlsx"
BENCH = "dekois_complete_metrics.csv"
ARTICLE = "PMC13821900.xml"
SOURCES = {
    "classroom": {},
    "dockm8": {BENCH: (
        "https://raw.githubusercontent.com/DrugBud-Suite/DockM8/"
        "3b765ea1122d01b6d3484ea25ec789f4456d8f8a/analysis/data/literature/"
        "lit_calc_data_rounded/" + BENCH,
        "ab8745f7cae000b139d51dd31e4decb3eb5fcd84d88cb695a9c9cf0d2bed707a")},
    "gscreen": {ARTICLE: (
        "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13821900/fullTextXML",
        "03b1a0d760683731bc1cdfaa52831f7ccd267c3567cb7798938f085ed7571546")},
    "liquid": {ZIP: (
        "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-71210-8/MediaObjects/" + ZIP,
        "6064acb0e3725a5822c44e7b6db7660695fc6a0d2f828793af0fc40ff54bf9e7")},
    "bits": {"freesolv.csv": (
        VOCAB + "freesolv.csv",
        "a4fbf3b28fe2e604d6bd7ea0e20b4494ff732400a80f58d1b393677cfbc1b06c")},
    "lih": {BOOK: (
        LIH + BOOK,
        "0414046dd63726696e26b667a757566a45cf0b673ddbe51c342a380f9ebf3bd4")},
}
for radius, sha in enumerate((
    "2c3448160f734e707ce78ab76934fb9d0a1d7301532a02b2696b848746edf23b",
    "6e2bffcae555a3c55d7e09af2d374e81afaeb069c9f2d6768fcde65d0a01dd86",
    "1f8bb043397f2f94659c22b0e379f5c705ec2c5a177f55c266021ee8fc21a93b",
), start=1):
    name = f"freesolv_CF-MF_r{radius}_vocab.json"
    SOURCES["bits"][name] = (VOCAB + "vocabularies/" + name, sha)


def verified_files(task, fetch=False, cache=CACHE):
    """Verify bytes before parsing. Never unpack to disk. / 先验摘要，不在磁盘解压。"""
    files = {}
    for name, (url, expected) in SOURCES[task].items():
        path = Path(cache) / name
        missing = not path.exists()
        if missing:
            require(fetch, f"Missing {path}. Use --fetch or save the original file from {url}")
            with urllib.request.urlopen(url, timeout=45) as response:
                data = response.read(2_000_000)
        else:
            data = path.read_bytes()
        actual = hashlib.sha256(data).hexdigest()
        require(actual == expected, f"SHA-256 mismatch for {name}. Check source and version. Got {actual}")
        if missing:
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("xb") as handle:
                handle.write(data)
        files[name] = data
    return files


def liquid_input(files):
    with zipfile.ZipFile(io.BytesIO(files[ZIP])) as archive:
        text = archive.read("SourceData_Fig6.csv").decode("utf-8-sig")
    groups = {"classical": [], "h_a": [], "h_b": [], "h_c": []}
    refs, missing = {}, []
    for row in csv.DictReader(line for line in text.splitlines() if not line.startswith("#")):
        label = row["h_label"]
        require(label in groups, "Unrecognized h_label")
        if row["panel"] == "main":
            if row["D_A"].lower() == "nan":
                missing.append((label, row["T"]))
                continue
            point = tuple(float(row[col]) for col in ("T", "N_over_TSconf", "D_A"))
            require(all(math.isfinite(v) and v > 0 for v in point), "Invalid T, x or D_A")
            groups[label].append(point)
        else:
            require(row["panel"] == "inset" and label not in refs, "Check inset rows")
            refs[label] = (float(row["h"]), float(row["A"]))
    require(missing == [("h_c", "0.498869")], "Recheck missing D_A")
    require(list(map(len, groups.values())) == [10, 14, 12, 7] and groups.keys() == refs.keys(),
            "Unexpected Fig. 6 groups")
    return groups, refs, missing


def bits_input(files):
    rows = csv.DictReader(io.StringIO(files["freesolv.csv"].decode("utf-8-sig")))
    smiles = [r["smiles"] for r in rows]
    require(len(smiles) == 642 and all(s.strip() for s in smiles), "Check FreeSolv rows")
    refs = {}
    for radius in (1, 2, 3):
        obj = json.loads(files[f"freesolv_CF-MF_r{radius}_vocab.json"])
        meta = obj["metadata"]
        indices = {int(key) for key in obj["fragments"]}
        length = meta["collision_free_length"]
        require(meta["radius"] == radius and meta["n_molecules"] == len(smiles)
                and len(indices) == meta["n_unique_fragments"] and min(indices) >= 0
                and max(indices) < length, "Unexpected vocabulary")
        refs[radius] = (length, indices)
    return smiles, refs


def lih_input(files):
    # Only the pinned workbook's first sheet, inline headers and numeric cells.
    # 只读此版本首张工作表的内联标题和数值，不调用 Excel。
    with zipfile.ZipFile(io.BytesIO(files[BOOK])) as archive:
        sheet = ET.fromstring(archive.read("xl/worksheets/sheet1.xml"))
    rows = sheet.find("{*}sheetData")
    headers = ["".join(c.itertext()) for c in rows[0][:5]]
    require(headers == ["Distancia (Å)", "Qubits", "Energía Exacta (Ha)",
                        "Energía CD-ADAPT (Ha)", "Error Absoluto (Ha)"], "Unexpected LiH columns")
    points = []
    for row in rows[1:]:
        fields = {c.attrib["r"][0]: float(c.findtext("{*}v")) for c in row
                  if c.attrib["r"][0] in "ABCDE"}
        require(fields["B"] == 10 and all(math.isfinite(v) for v in fields.values()),
                "Check units and qubit count")
        points.append(tuple(fields[key] for key in "ACDE"))
    require(len(points) == len({p[0] for p in points}) == 10, "Unexpected LiH grid")
    return sorted(points)


BASELINES = ("Autodock Vina", "GlideSP/GlideSP", "GenScore(ft_0.5)")


def dock_input(files):
    # The literature file has 81 groups. Paper Table 4 has 79.
    # 文献汇总表有 81 组，论文表 4 仅包含其中 79 组。
    source = csv.DictReader(io.StringIO(files[BENCH].decode("utf-8-sig")))
    matched = {model: {} for model in BASELINES}
    for row in source:
        model, target = row["Model"], row["Target"].strip().lower()
        if model not in matched or float(row["Percentile"]) != 1.0:
            continue
        if target in {"igf1r", "prkcq"}:
            continue
        require(target and target not in matched[model], "Repeated or empty benchmark group")
        matched[model][target] = row
    keys = matched[BASELINES[0]].keys()
    require(len(keys) == 79 and all(group.keys() == keys for group in matched.values()),
            "Expected the same 79 groups in all methods")
    return matched


def gscreen_input(files):
    article = ET.fromstring(files[ARTICLE])
    body = article.find(".//table-wrap[@id='Tab3']/table/tbody")
    require(body is not None, "Missing Table 3")
    data = {}
    current = None
    for row in body.findall("tr"):
        cells = ["".join(c.itertext()).strip() for c in row]
        # A dataset name spans six rows. / 数据集名跨六行。
        if row[0].get("rowspan") == "6":
            current = cells.pop(0)
        if cells[0] in {"AutoDock Vina", "GS-SP", "Flexi-LS-align"}:
            key = (current, cells[0])
            require(key not in data, "Duplicate method in Table 3")
            values = tuple(float(c) for c in cells[1:5])
            require(0 <= values[0] <= 1 and all(math.isfinite(v) and v >= 0 for v in values),
                    "Check Table 3 metric columns")
            data[key] = values
    require(len(data) == 9 and {k[0] for k in data} == {"DUD-E", "LIT-PCBA", "MUV"},
            "Expected three methods on each of three datasets")
    return data


READERS = {"liquid": liquid_input, "bits": bits_input, "lih": lih_input,
           "dockm8": dock_input, "gscreen": gscreen_input,
           "classroom": lambda files: ROOT / "inputs" / "molecules.csv"}
