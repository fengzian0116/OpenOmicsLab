"""Run one advanced study or redraw it from checked tables. / 运行进阶实验或校验后重绘。"""
import csv
import hashlib
from importlib import import_module
from importlib.metadata import version
import json
import platform
import sys
from time import perf_counter

from common import ROOT, parser, report, require

LABS = {"md": ("replicates", "md"), "similarity": ("representations", "similarity"),
        "h2": ("grids", "h2")}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fingerprints(folder, name):
    inputs = [ROOT / "requirements.txt"] + [
        ROOT / "scripts" / f"{s}.py" for s in ("study", "common", *LABS[name])]
    if name == "similarity":
        inputs.append(ROOT / "inputs/molecules.csv")
    if name == "md":
        inputs.append(ROOT / "docs/study-plan.md")
    # Hash local files from known directories, never paths supplied by a manifest.
    # 只从已知目录构建校验清单，不按外部清单读取任意路径。
    data = [p for p in folder.rglob("*") if p.suffix in {".csv", ".npy", ".npz"}]
    return {"inputs": {p.relative_to(ROOT).as_posix(): digest(p) for p in inputs},
            "data": {p.relative_to(folder).as_posix(): digest(p) for p in sorted(data)}}


def save_plot(folder, lab):
    with (folder / "plot.csv").open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    fig = lab.plot(rows)
    fig.savefig(folder / "figure.png", dpi=145)
    import matplotlib.pyplot as plt
    plt.close(fig)


def execute(args, name):
    folder = args.out / "study" / name
    summary = folder / "summary.json"
    lab = import_module(LABS[name][0])
    if args.redraw:
        values = json.loads(summary.read_text(encoding="utf-8"))
        require(values["status"] == "complete", "incomplete run")
        require(fingerprints(folder, name) == values["sha256"],
                "checksum mismatch: check inputs, scripts and tables")
        save_plot(folder, lab)
        print(name, "verified and redrawn")
        return

    folder.mkdir(parents=True, exist_ok=True)
    start = perf_counter()
    summary.write_text('{"status":"running"}\n', encoding="utf-8")
    try:
        params = lab.compute(folder, args.max_cycle) if name == "h2" else lab.compute(folder)
        save_plot(folder, lab)
        values = dict(status="complete", lab=name, parameters=params,
                      platform=platform.system(), python=platform.python_version(),
                      versions={p: version(p) for p in
                                ("openmm", "rdkit", "pyscf", "numpy", "matplotlib")},
                      seconds=round(perf_counter() - start, 3), sha256=fingerprints(folder, name))
        summary.write_text(json.dumps(values, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print(name, values["seconds"], "s", json.dumps(params, allow_nan=False), flush=True)
    except Exception as exc:
        report(folder, dict(status="failed", lab=name, error=type(exc).__name__,
                            max_cycle=args.max_cycle if name == "h2" else None))
        raise


def main():
    p = parser(__doc__)
    p.add_argument("lab", choices=(*LABS, "all"))
    p.add_argument("--redraw", action="store_true", help="verify files and regenerate figure")
    p.add_argument("--max-cycle", type=int, choices=(1, 50), default=50,
                   help="use 1 with h2 in a separate output directory to demonstrate failure")
    args = p.parse_args()
    if args.max_cycle == 1 and (args.lab != "h2" or args.redraw
                                or args.out.resolve() == ROOT / "results"):
        p.error("use h2 --max-cycle 1 --out FRESH_DIRECTORY")
    if args.max_cycle == 1 and (args.out / "study/h2").exists():
        p.error("choose a fresh --out for the failure exercise")
    for name in (LABS if args.lab == "all" else [args.lab]):
        execute(args, name)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, FileNotFoundError) as error:
        sys.exit(f"Study stopped: {error}")
