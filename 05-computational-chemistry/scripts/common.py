"""Shared output and plotting conventions / 统一输出与绘图约定。"""
import argparse
import csv
import json
import os
from pathlib import Path

# Limit worker pools before importing numerical libraries. / 在导入数值库前限制线程。
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

ROOT = Path(__file__).resolve().parents[1]
BLUE, ORANGE, INK = "#176482", "#bd4e15", "#183045"


def parser(description):
    p = argparse.ArgumentParser(description=description)
    p.add_argument("--out", type=Path, default=ROOT / "results", help="output parent")
    return p


def require(condition, message):
    if not condition:
        raise ValueError(message)


def table(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def report(folder, values):
    text = json.dumps(values, indent=2, allow_nan=False)
    (folder / "summary.json").write_text(text + "\n", encoding="utf-8")
    print(folder.name, text)


def panels(title, widths=(1, 1)):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({
        "axes.spines.right": False, "axes.spines.top": False,
        "axes.edgecolor": "#9aaeb8", "axes.labelcolor": INK,
        "text.color": INK, "xtick.color": INK, "ytick.color": INK,
        "font.size": 10, "axes.titleweight": "bold", "axes.titlepad": 10,
        "legend.frameon": False, "lines.linewidth": 1.7,
    })
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.2), width_ratios=widths,
                             layout="constrained")
    fig.suptitle(title, fontsize=15, fontweight="bold", x=0.01, ha="left")
    for ax in axes:
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#e1eaed")
    return fig, axes
