"""Nested H2 grids with a common zero per basis / 每个基组内部采用共同零点。"""
from common import BLUE, ORANGE, panels, table
from h2 import point, minimum, EH_TO_KJ_MOL
from pyscf import lib

BASES = ("sto-3g", "6-31g")
SPACING = (10, 2, 1)


def compute(folder, max_cycle=50):
    lib.num_threads(1)
    data, minima = [], []
    for basis in BASES:
        # Reuse calculated points so only the spacing changes.
        # 共享距离点复用能量，避免混入重复求解的差异。
        points = [dict(pm=pm, **point(pm/100, basis, "Angstrom", max_cycle))
                  for pm in range(45, 166)]
        data.extend(points)
        table(folder / "points.csv", data)  # Keep diagnostics even on failure. / 先留存诊断。
        ref = minimum(points)["total_Eh"]
        for step in SPACING:
            subset = [r for r in points if (r["pm"] - 45) % step == 0]
            best = minimum(subset)
            minima.append(dict(basis=basis, step_pm=step, n=len(subset), min_pm=best["pm"],
                               min_Eh=best["total_Eh"], reference_Eh=ref,
                               excess_kJ_mol=(best["total_Eh"] - ref) * EH_TO_KJ_MOL))
    table(folder / "plot.csv", minima)
    return dict(bases=BASES, spacing_pm=SPACING, endpoints_pm=[45, 165], method="RHF",
                scf_tol=1e-10, max_cycle=max_cycle, converged=len(data),
                kJ_mol_per_Eh=EH_TO_KJ_MOL)


def plot(rows):
    fig, (left, right) = panels("06    /    What does a finer grid resolve?")
    for basis, color, dx in zip(BASES, (BLUE, ORANGE), (-0.18, 0.18)):
        group = [r for r in rows if r["basis"] == basis]
        x = [i + dx for i in range(len(group))]
        y = [int(r["min_pm"]) for r in group]
        left.plot(x, y, "o", color=color, ms=7, label=basis.upper())
        for i, val in zip(x, y):
            left.annotate(str(val), (i, val), xytext=(0, 7), textcoords="offset points",
                          ha="center", color=color)
        bars = right.bar(x, [float(r["excess_kJ_mol"]) for r in group],
                         color=color, width=0.34, label=basis.upper())
        right.bar_label(bars, fmt="%.3f", padding=3, fontsize=9)
    for ax in (left, right):
        ax.set(xticks=range(3), xticklabels=["10", "2", "1"], xlabel="Grid spacing (pm)")
        ax.legend(ncols=2, loc="upper center", fontsize=9)
    left.set(ylabel="Sampled distance (pm)", title="Position of sampled minimum", ylim=(68, 78))
    right.set(ylabel="Energy above reference (kJ/mol)", title="Relative to each 1 pm minimum")
    right.margins(y=0.35)
    return fig
