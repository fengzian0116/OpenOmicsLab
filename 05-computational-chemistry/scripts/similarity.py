"""Target-free fingerprint comparison / 无靶点的二维指纹对照。"""
import csv
import re
from pathlib import Path

from common import BLUE, ORANGE, ROOT, panels, parser, report, require, table
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import Descriptors, rdFingerprintGenerator


def read_examples(path):
    records, molecules, first, labels = [], {}, {}, set()
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        require(reader.fieldnames == ["id", "smiles"], "expected header id,smiles")
        for line, fields in enumerate(reader, 2):
            require(line <= 51 and None not in fields and fields["smiles"] is not None,
                    "use at most 50 rows with exactly two fields")
            name, text = fields["id"].strip(), fields["smiles"].strip()
            require(re.fullmatch(r"[a-z][a-z0-9_]{0,31}", name) and name not in labels,
                    f"invalid or repeated id at row {line}")
            labels.add(name)
            require(len(text) <= 80 and not any(c.isspace() for c in text)
                    and not text.startswith(("=", "+", "-", "@")),
                    f"expected one short SMILES at row {line}")
            row = dict(row=line, id=name, smiles=text, status="invalid", canonical="",
                       first_id="", mass_Da="", heavy_atoms="", score="", alt_score="")
            records.append(row)
            # Keep an explicit rejection log, including the original row.
            # 单独记录无效行，保留原始行号。
            with rdBase.BlockLogs():
                mol = Chem.MolFromSmiles(text) if text else None
            if mol is None:
                continue
            key = Chem.MolToSmiles(mol, isomericSmiles=True)
            row.update(canonical=key, first_id=first.setdefault(key, name),
                       mass_Da=round(Descriptors.MolWt(mol), 3),
                       heavy_atoms=mol.GetNumHeavyAtoms())
            if row["first_id"] != name:
                row["status"] = "duplicate"
                continue
            row["status"] = "kept"
            molecules[name] = mol
    return records, molecules


def rank(molecules, query, radius, bits):
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=bits)
    fp = {name: gen.GetFingerprint(mol) for name, mol in molecules.items()}
    scores = {name: DataStructs.TanimotoSimilarity(fp[query], v) for name, v in fp.items()}
    require(scores[query] == 1.0, "self-check failed")
    # Drop by identity, never by score. / 按身份排除，不能删掉所有满分项。
    order = sorted((k for k in scores if k != query), key=lambda k: (-scores[k], k))
    return scores, order


def main():
    p = parser(__doc__)
    p.add_argument("--input", type=Path, default=ROOT / "inputs/molecules.csv")
    p.add_argument("--query", default="propanol")
    p.add_argument("--radius", type=int, choices=(1, 2, 3), default=2)
    p.add_argument("--bits", type=int, choices=(128, 512, 2048), default=2048)
    args = p.parse_args()
    rows, mols = read_examples(args.input)
    require(args.query in mols and len(mols) >= 2, "need a kept query and another structure")
    alt = 1 if args.radius != 1 else 2
    scores, order = rank(mols, args.query, args.radius, args.bits)
    other, ranking = rank(mols, args.query, alt, args.bits)
    for row in rows:
        if row["status"] == "kept":
            row.update(score=scores[row["id"]], alt_score=other[row["id"]])
    ranked = [dict(rank=i, id=k, score=scores[k], alt_rank=ranking.index(k) + 1,
                   alt_score=other[k]) for i, k in enumerate(order, 1)]
    rejects = [row for row in rows if row["status"] == "invalid"]
    folder = args.out / "similarity"
    folder.mkdir(parents=True, exist_ok=True)
    table(folder / "all.csv", rows)
    table(folder / "ranking.csv", ranked)
    with (folder / "rejected.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["row", "id", "smiles", "reason"])
        for row in rejects:
            writer.writerow([row["row"], row["id"], row["smiles"], "invalid SMILES"])

    fig, (left, right) = panels("02    /    What changes when the radius changes?")
    left.hist([scores[k] for k in order], bins=[i / 10 for i in range(11)],
              color=BLUE, edgecolor="white")
    left.set(xlabel="Tanimoto similarity (unitless)", ylabel="Count (structures)",
             title=f"Without the query   ·   radius {args.radius}", xlim=(0, 1))
    left.yaxis.get_major_locator().set_params(integer=True)
    n = len(order)
    for item in ranked:
        a, b = item["rank"], item["alt_rank"]
        color = BLUE if a == b else ORANGE
        right.plot([0, 1], [a, b], "o-", ms=4, color=color)
        if n <= 14:
            right.text(-0.06, a, item["id"], ha="right", va="center", fontsize=8)
    right.set(xticks=[0, 1], xticklabels=[f"radius {args.radius}", f"radius {alt}"],
              ylabel="Rank (1 = highest)", ylim=(n + 0.55, 0.45),
              xlim=(-1.2 if n <= 14 else -0.1, 1.12), title="Order after tie-breaking")
    right.yaxis.get_major_locator().set_params(integer=True)
    fig.savefig(folder / "similarity.png", dpi=145)
    report(folder, dict(query=args.query, radius=args.radius, alt_radius=alt, bits=args.bits,
                        rows=len(rows), invalid=len(rejects), unique=len(mols),
                        duplicates=len(rows) - len(rejects) - len(mols),
                        self_score=scores[args.query], first=ranked[0],
                        changed=sum(a != b for a, b in zip(order, ranking))))


if __name__ == "__main__":
    main()
