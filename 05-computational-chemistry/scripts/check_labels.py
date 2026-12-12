"""Audit four small metadata files, never a trajectory / 只核对四份小文件中的标识。"""
import argparse
from collections import Counter
import hashlib
import re
import urllib.request

from common import ROOT, require

BASE = "https://zenodo.org/api/records/18472580/files/"
CACHE = ROOT/".local"/"applications"/"labels"
PINS = {
    "it9.itp": "c848ef9aa26b8c5cfdee0daaf21844e26267a9fe0d94f8c460e96c7d3e946a74",
    "men.itp": "0cb99d6009c01f326ff24c8496fcc69430924c9f7f7770a9683283ef2f86f265",
    "singleMenthol_IT9.itp": "912768b37b4864ac54ce05c4bd2e3e544fbee139b5a2a5a95334907372fa311e",
    "topol.top": "6a8158d39042f6f0d5e0a7d404a7eb4c24d3977d2112da92be95de9b60b2e13c",
}


def files(fetch=False, cache=CACHE):
    result = {}
    for name, expected in PINS.items():
        path = cache/name
        if not path.exists():
            require(fetch, "Missing "+name+". Run --fetch or supply the file from Zenodo.")
            with urllib.request.urlopen(BASE+name+"/content", timeout=60) as response:
                data = response.read(65536)
            require(hashlib.sha256(data).hexdigest() == expected, "Unexpected download: "+name)
            cache.mkdir(exist_ok=True, parents=True)
            with path.open("xb") as f:
                f.write(data)
        data = path.read_bytes()
        require(hashlib.sha256(data).hexdigest() == expected, "SHA-256 mismatch: "+name)
        result[name] = data.decode("utf-8")
    return result


def section(text, name):
    inside = False
    for raw in text.splitlines():
        line = raw.split(";", 1)[0].strip()
        if line.startswith("["):
            inside = line.strip("[] ").lower() == name
        elif inside and line and not line.startswith("#"):
            yield line.split()


def atom_counts(text):
    # Scope: three pinned, explicit-H, single-ligand ITP files. Not a general topology parser.
    # 仅适用于这三个含显式氢的单分子文件。按原子名和质量做交叉核对。
    counts, labels = Counter(), set()
    for i, row in enumerate(section(text, "atoms"), 1):
        require(len(row) >= 8 and int(row[0]) == i, "Unexpected atom numbering")
        symbol = row[4][0].upper()
        mass = {"C": 12, "H": 1, "O": 16}.get(symbol)
        require(mass is not None and abs(float(row[7])-mass) < .1, "Check atom label and mass")
        labels.add(row[3])
        counts[symbol] += 1
    require(len(labels) == 1 and set(counts) == set("CHO"), "Check atom block")
    return next(iter(labels)), dict(sorted(counts.items()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    pick = parser.add_mutually_exclusive_group(required=True)
    pick.add_argument("--fetch", action="store_true")
    pick.add_argument("--check", action="store_true")
    data = files(parser.parse_args().fetch)
    for name in PINS:
        if name.endswith(".itp"):
            print(name, *atom_counts(data[name]))
    top = data["topol.top"]
    includes = re.findall(r'^\s*#include\s+"([^"]+/it9\.itp)"', top, re.MULTILINE)
    entries = [row for row in section(top, "molecules") if row[0] == "IT9"]
    require(len(includes) == len(entries) == 1, "Check include statement and molecule list")
    print("topol.top", includes[0], entries[0])
    print("Check identifiers against the exact run files. / 需要结合实际运行文件确认身份。")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as exc:
        raise SystemExit(str(exc)) from exc
