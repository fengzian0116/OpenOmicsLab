"""H2 restricted Hartree–Fock / 氢分子限制性 Hartree–Fock。"""
import math
from common import BLUE, ORANGE, panels, parser, report, require, table
from pyscf import gto, lib, scf

# CODATA 2022, joules per molecule to kJ per mole / 单分子的焦耳换成每摩尔千焦。
EH_TO_KJ_MOL = 4.3597447222060e-18 * 6.02214076e23 / 1000


def point(distance, basis, unit, max_cycle=50):
    mol = gto.M(atom=[("H", (0, 0, 0)), ("H", (0, 0, distance))],
                unit=unit, charge=0, spin=0, basis=basis, verbose=0)
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-10
    mf.max_cycle = max_cycle
    total = float(mf.kernel())
    nuclear = float(mol.energy_nuc())
    return dict(r_A=distance, basis=basis, converged=bool(mf.converged),
                electronic_Eh=total - nuclear, nuclear_Eh=nuclear, total_Eh=total)


def validate(rows):
    require(all(r["converged"] and math.isfinite(r["total_Eh"]) for r in rows),
            "SCF failed, inspect the point table")


def minimum(rows):
    validate(rows)
    best = min(rows, key=lambda r: r["total_Eh"])
    require(rows[0]["r_A"] < best["r_A"] < rows[-1]["r_A"], "minimum at boundary")
    return best


def main():
    p = parser(__doc__)
    p.add_argument("--unit", choices=["Angstrom"], default="Angstrom")
    p.add_argument("--single", type=float, default=0.74)
    p.add_argument("--basis", choices=("sto-3g", "6-31g"), default="sto-3g")
    p.add_argument("--step-pm", type=int, choices=(5, 10, 15), default=10)
    args = p.parse_args()
    require(0.45 <= args.single <= 1.65, "distance must be 0.45 to 1.65 Angstrom")
    lib.num_threads(1)
    folder = args.out / "h2"
    folder.mkdir(parents=True, exist_ok=True)
    single = point(args.single, args.basis, args.unit)
    table(folder / "single.csv", [single])
    validate([single])
    grids, minima = {}, {}
    for label, step in (("coarse", args.step_pm), ("fine", args.step_pm // 5)):
        # Integer picometres avoid endpoint drift. / 用整数皮米生成网格，包含两端。
        rows = [point(pm / 100, args.basis, args.unit) for pm in range(45, 166, step)]
        table(folder / f"{label}.csv", rows)
        minima[label] = minimum(rows)
        grids[label] = rows

    # Use the very same energy zero in both plots and tables. / 两张图表共用一个零点。
    reference = minima["fine"]["total_Eh"]
    fig, axes = panels("03    /    Finding the bottom of the H₂ energy curve", (1.2, 1))
    for label, color in (("fine", BLUE), ("coarse", ORANGE)):
        rows = grids[label]
        for row in rows:
            row["relative_kJ_mol"] = (row["total_Eh"] - reference) * EH_TO_KJ_MOL
        table(folder / f"{label}.csv", rows)
        for ax in axes:
            ax.plot([r["r_A"] for r in rows], [r["relative_kJ_mol"] for r in rows],
                    "o-" if label == "fine" else "s", color=color, label=label,
                    markersize=3 if label == "fine" else 6, markerfacecolor="white")
            ax.set(xlabel="H–H distance (Å)", ylabel="Relative energy (kJ/mol)")
    axes[0].set_title(f"RHF   ·   {args.basis.upper()}")
    axes[0].legend()
    axes[1].set(title="Near the minimum", xlim=(0.59, 0.91), ylim=(-2, 42))
    fig.savefig(folder / "h2.png", dpi=145)
    report(folder, dict(single_Eh=single["total_Eh"], basis=args.basis,
                        reference_Eh=reference, kJ_mol_per_Eh=EH_TO_KJ_MOL,
                        coarse_A=minima["coarse"]["r_A"], fine_A=minima["fine"]["r_A"],
                        coarse_points=len(grids["coarse"]), fine_points=len(grids["fine"])))


if __name__ == "__main__":
    main()
