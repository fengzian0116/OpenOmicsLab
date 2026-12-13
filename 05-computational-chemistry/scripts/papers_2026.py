"""Chapter 5 - optional paper exercises / 第五章论文选做题。"""
import argparse
import hashlib
from importlib.metadata import version
import math
from pathlib import Path
import re
import sys

from common import ROOT, BLUE, ORANGE, panels, report, require, table
from paper_inputs import READERS, SOURCES, verified_files
from screening import classroom, dockm8, gscreen


def log_fit(points):
    """Unweighted least squares for ln(D) = b - A*x / 对数空间等权拟合。"""
    require(len(points) >= 3, "Need at least three points")
    require(all(math.isfinite(x) and math.isfinite(d) and d > 0 for _, x, d in points),
            "Nonpositive or invalid diffusion coefficient or invalid x")
    xs = [x for _, x, _ in points]
    ys = [math.log(d) for _, _, d in points]
    xm, ym = math.fsum(xs) / len(xs), math.fsum(ys) / len(ys)
    denom = math.fsum((x - xm)**2 for x in xs)
    require(denom > 0, "Cannot estimate slope for constant x")
    slope = math.fsum((x - xm)*(y - ym) for x, y in zip(xs, ys)) / denom
    return ym - slope*xm, -slope


def liquid(data, out):
    groups, refs, missing = data
    fig, (ax, res) = panels("Liquid mixture  /  Reading Figure 6")
    rows, fits = [], []
    for label, color in zip(groups, (BLUE, ORANGE, "#287e59", "#7848a3")):
        points = sorted(groups[label], key=lambda p: p[1])
        intercept, a = log_fit(points)
        h, ref = refs[label]
        xs, ys, fitted, errors = [], [], [], []
        for temp, x, d in points:
            y = math.log(d)
            pred = intercept - a*x
            rows.append(dict(group=label, T=temp, x=x, D_A=d, ln_D=y,
                             fitted_ln_D=pred, residual=y-pred))
            xs.append(x)
            ys.append(y)
            fitted.append(pred)
            errors.append(y-pred)
        fits.append(dict(group=label, h=h, n=len(points), intercept=intercept, A=a,
                         A_inset=ref, delta_A=a-ref, max_abs_residual=max(map(abs, errors))))
        ax.scatter(xs, ys, label=label, color=color, s=22)
        ax.plot(xs, fitted, color=color)
        res.scatter(xs, errors, color=color, s=22)
    ax.legend()
    ax.set(ylabel="ln(D_A)", title="Observed points and fits")
    res.axhline(0, color="#687985", lw=1)
    res.set(ylabel="Observed − fitted ln(D_A)", title="Residuals")
    for axis in (ax, res):
        axis.set_xlabel("N / (T S_conf)")
    table(out / "points.csv", rows)
    table(out / "fits.csv", fits)
    fig.savefig(out / "figure.png", dpi=160)
    return dict(excluded_missing_D_A=missing, n_used=len(rows), fit="OLS on ln(D_A) by h_label")


def occupied(smiles, radius, length):
    from rdkit import Chem
    from rdkit.Chem import rdFingerprintGenerator as gen

    generator = gen.GetMorganGenerator(radius=radius, fpSize=length, includeChirality=False)
    union = set()
    for line, string in enumerate(smiles, 2):
        mol = Chem.MolFromSmiles(string)
        require(mol is not None and mol.GetNumAtoms() > 0, f"Cannot parse FreeSolv row {line}")
        union.update(generator.GetFingerprint(mol).GetOnBits())
    return union


def bits(data, out):
    smiles, refs = data
    rows = []
    for radius, (length, expected) in refs.items():
        actual = occupied(smiles, radius, length)
        # Count equality alone can hide substitutions. / 数量相同也可能换了下标。
        rows.append(dict(radius=radius, length=length, molecules=len(smiles),
                         occupied=len(actual), reference=len(expected),
                         missing=len(expected-actual), extra=len(actual-expected),
                         utilization=len(actual)/length))
        (out / f"indices_r{radius}.txt").write_text(
            "".join(f"{v}\n" for v in sorted(actual)), encoding="ascii")
    table(out / "vocabulary.csv", rows)
    return dict(n_rows=len(smiles), same_sets=all(r["missing"] == r["extra"] == 0 for r in rows),
                comparison="zero-based folded bit indices across the entire file")


def sector_energies(h1, h2, constant, orbitals):
    """Scan minimum |Ms| for each electron number / 逐粒子数计算最小 |Ms| 子空间。"""
    from pyscf import fci

    values = {0: float(constant)}
    for n in range(1, 2*orbitals + 1):
        solver = fci.direct_spin1.FCI()
        solver.conv_tol = 1e-11
        energy, _ = solver.kernel(h1, h2, orbitals, ((n+1)//2, n//2), ecore=constant)
        require(solver.converged and math.isfinite(energy), f"FCI failed at N={n}")
        values[n] = float(energy)
    return values


def lih_point(distance):
    from pyscf import gto, scf, mcscf

    mol = gto.M(atom=[("Li", (0, 0, 0)), ("H", (0, 0, distance))],
                unit="Angstrom", basis="sto-3g", spin=0, charge=0, verbose=0)
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-10
    mf.kernel()
    require(mf.converged, f"SCF failed at {distance} Angstrom")
    # Keep the same five spatial orbitals in every sector. / 各粒子数固定同一组轨道。
    cas = mcscf.CASCI(mf, 5, 4)
    require(cas.ncore == 0, "Expected zero inactive occupied orbitals")
    h1, constant = cas.get_h1eff(mf.mo_coeff)
    h2 = cas.get_h2eff(mf.mo_coeff)
    return sector_energies(h1, h2, constant, 5)


def lih(data, out):
    rows = []
    for r, ref, approx, err in data:
        energies = lih_point(r)
        n = min(energies, key=energies.get)
        rows.append(dict(r_A=r, ref_Eh=ref, approx_Eh=approx, tabulated_error_Eh=err,
                         error_check_Eh=abs(approx-ref)-err, neutral_Eh=energies[4],
                         delta_neutral_Eh=energies[4]-ref, lowest_N=n, lowest_Eh=energies[n],
                         delta_lowest_Eh=energies[n]-ref))
    table(out / "energy.csv", rows)
    fig, (ax, diff) = panels("LiH  /  Comparing reference energies")
    xs = [p["r_A"] for p in rows]
    ax.plot(xs, [p["ref_Eh"] for p in rows], "o", mfc="none", color="#242424", ms=9, label="Table")
    for key, color, label in (("neutral", BLUE, "4 electrons"), ("lowest", ORANGE, "All sectors")):
        ax.plot(xs, [p[f"{key}_Eh"] for p in rows], color=color, label=label,
                ls="-" if key == "neutral" else "--")
        diff.plot(xs, [p[f"delta_{key}_Eh"] for p in rows], ".-", color=color, label=label)
    ax.set(title="Total energy", ylabel="Energy (Hartree)")
    diff.set(title="Recalculated minus table", ylabel="Difference (Hartree)")
    diff.axhline(0, color="#687985", lw=1)
    for axis in (ax, diff):
        axis.set_xlabel("Li–H distance (Å)")
        axis.legend()
    fig.savefig(out / "figure.png", dpi=160)
    return dict(n_points=len(rows), basis="STO-3G", spatial_orbitals=5, sectors="0..10",
                neutral_electrons=4, includes_nuclear_repulsion=True)


TASKS = {"liquid": liquid, "bits": bits, "lih": lih, "classroom": classroom,
         "dockm8": dockm8, "gscreen": gscreen}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task", choices=TASKS)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--fetch", action="store_true", help="get pinned data and check inputs only")
    action.add_argument("--check", action="store_true", help="offline input check only")
    action.add_argument("--run", metavar="NAME", help="offline analysis in a new result directory")
    args = parser.parse_args()
    if args.run is not None:
        require(re.fullmatch("[a-z][a-z0-9_-]{0,31}", args.run)
                and not re.fullmatch("(con|aux|nul|prn|com[0-9]|lpt[0-9])", args.run),
                "Use a short lowercase run name, e.g. first")
    files = verified_files(args.task, fetch=args.fetch)
    data = READERS[args.task](files)
    if args.run is None:
        print(args.task, "input OK / 输入检查通过", len(files), "file(s). No analysis / 未计算。")
        if args.task == "classroom":
            require(data.is_file(), "Missing chapter input")
            print(data.name)
        elif args.task == "dockm8":
            print("Matched groups per method / 各组数", {k: len(v) for k, v in data.items()})
        elif args.task == "gscreen":
            print("Table 3 method rows / 表 3 方法行", len(data))
        elif args.task == "liquid":
            groups, _, missing = data
            print("Usable rows / 有效行", {k: len(v) for k, v in groups.items()})
            print("Missing D_A / 缺失", missing)
        elif args.task == "bits":
            smiles, refs = data
            print("SMILES rows / 分子记录", len(smiles))
            print("Radius -> length / 半径对应位数", {k: v[0] for k, v in refs.items()})
        else:
            print("Distances / 距离点数", len(data), "Angstrom", data[0][0], "-", data[-1][0])
        return
    out = ROOT / "results" / "papers-2026" / args.task / args.run
    require(not out.exists(), "Choose a new --run name")
    out.mkdir(parents=True, exist_ok=False)
    result = TASKS[args.task](data, out)
    names = ["papers_2026.py", "paper_inputs.py", "common.py", "screening.py"]
    if args.task == "classroom":
        names.append("similarity.py")
    scripts = {file: hashlib.sha256(Path(__file__).with_name(file).read_bytes()).hexdigest()
               for file in names}
    versions = {k: version(k) for k in ("numpy", "matplotlib", "rdkit", "pyscf", "scipy")}
    report(out, dict(status="complete", task=args.task, python=sys.version.split()[0],
                     versions=versions, sources=SOURCES[args.task], scripts_sha256=scripts, **result))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as exc:
        raise SystemExit(str(exc)) from exc
