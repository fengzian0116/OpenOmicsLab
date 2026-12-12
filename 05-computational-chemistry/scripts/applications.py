"""Three applied paper workshops / 三篇应用研究的局部复核。"""
import argparse
from importlib.metadata import version
from pathlib import Path
import re
import sys

from common import ROOT, report, require, table
from application_inputs import ENERGY_KEYS, FILES, digest, parse_levels, source, url
from application_models import CARDS, kinetics, thermal, trajectory, toy_levels, toy_thermal, toy_trace


def prepare(blocks, out):
    # No electronic structure calculation here / 这里只导出坐标，未启动量子化学计算。
    table(out/"levels.csv", [dict.fromkeys(ENERGY_KEYS, "") | {"compound": name} for name in blocks])
    count = 0
    for name, groups in blocks.items():
        for state, atoms in groups.items():
            title = f"{name} {state} gas | Source coordinates as published. Confirm length units."
            text = [str(len(atoms)), title]
            text.extend(f"{e} {x} {y} {z}" for e, x, y, z in atoms)
            (out/f"{name}_{state}.xyz").write_text("\n".join(text)+"\n", encoding="utf-8")
            count += 1
    return dict(coordinate_blocks=count, energy_table="blank template", calculation="none")


def parse(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case", choices=FILES)
    a = p.add_mutually_exclusive_group(required=True)
    a.add_argument("--demo", metavar="NAME", help="illustration with invented data only")
    a.add_argument("--fetch", action="store_true", help="download pinned workbook and check only")
    a.add_argument("--check", action="store_true", help="check a cached workbook, offline")
    a.add_argument("--prepare", metavar="NAME", help="C only: export coordinates and a blank table")
    a.add_argument("--run", metavar="NAME", help="calculate a published subset offline")
    p.add_argument("--levels", type=Path, help="C calculation: your transcription of Fig. S38")
    p.add_argument("--xvg-dir", type=Path, help="B calculation: compare four GROMACS exports")
    args = p.parse_args(argv)
    if "" in (args.prepare, args.run, args.demo):
        p.error("Run names cannot be empty")
    if args.prepare and args.case != "C":
        p.error("--prepare is for C only")
    if bool(args.levels) != bool(args.case == "C" and args.run):
        p.error("Use --levels exactly with C --run")
    if args.xvg_dir and not (args.case == "B" and args.run):
        p.error("--xvg-dir requires B --run")
    name = args.demo or args.run or args.prepare or ""
    if not (args.fetch or args.check):
        require(re.fullmatch(r"[a-z][a-z0-9_-]{0,30}", name) and
                not re.fullmatch(r"(con|aux|nul|prn|com[0-9]|lpt[0-9])", name),
                "Use a short lowercase run name, e.g. first")
    return args


def main(argv=None, root=ROOT):
    args = parse(argv)
    c = args.case
    cache = root/".local"/"applications"
    inputs = {}
    if args.demo:
        data = {"A": toy_thermal, "B": toy_trace, "C": toy_levels}[c]()
        if c == "A":
            inputs[CARDS.name] = digest(CARDS.read_bytes())
    else:
        data = source(c, args.fetch, cache)
        inputs[FILES[c][1]] = FILES[c][2]
        if args.fetch or args.check:
            print(c, "workbook OK / 仅核对输入", FILES[c][1], "SHA-256", FILES[c][2])
            print({"A": "Fig. 2d, two conditions, six temperatures, three repeats",
                   "B": "Figure S9-panel e, 5001 time points, four runs",
                   "C": "Four sheets, five coordinate blocks per sheet"}[c])
            return
    if args.levels:
        raw = args.levels.read_bytes()
        inputs["reader_levels.csv"] = digest(raw)
        data = parse_levels(raw)
    xvg = None
    if args.xvg_dir:
        xvg = {}
        for i in range(1, 5):
            fn = f"RMSD_run{i}.xvg"
            xvg[i] = (args.xvg_dir/fn).read_bytes()
            inputs[fn] = digest(xvg[i])
    mode = "demo" if args.demo else ("prepare" if args.prepare else "paper")
    folder = root/"results"/"applications"/c/mode/(args.demo or args.prepare or args.run)
    require(not folder.exists(), "Keep the previous output. Choose a new name.")
    folder.mkdir(exist_ok=False, parents=True)
    scripts = ("applications.py", "application_models.py", "application_inputs.py", "common.py")
    meta = dict(case=c, mode=mode, source="invented" if args.demo else url(c),
                python=sys.version.split()[0], input_sha256=inputs,
                versions={name: version(name) for name in ("numpy", "matplotlib", "scipy")},
                code_sha256={s: digest(Path(__file__).with_name(s).read_bytes()) for s in scripts})
    try:
        if args.prepare:
            result = prepare(data, folder)
        elif c == "B":
            result = trajectory(data, folder, bool(args.demo), xvg)
        else:
            result = (thermal if c == "A" else kinetics)(data, folder, bool(args.demo))
        artifacts = {p.name: digest(p.read_bytes()) for p in sorted(folder.iterdir()) if p.is_file()}
        report(folder, dict(status="complete", **meta, **result, artifacts_sha256=artifacts))
    except Exception as exc:
        report(folder, dict(status="failed", **meta, error=type(exc).__name__))
        raise


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as e:
        raise SystemExit(str(e)) from e
