"""Separate a bit collision from a score tie / 区分折叠冲突与同分。"""
from itertools import combinations
from common import BLUE, ORANGE, ROOT, panels, require, table
from rdkit.Chem import rdFingerprintGenerator
from similarity import rank, read_examples

QUERY = "propanol"
SETTINGS = ((2, 2048), (2, 128), (1, 2048), (1, 128))


def occupied(mols, radius, bits):
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=bits)
    identifiers = set()
    for mol in mols.values():
        raw = set(generator.GetSparseCountFingerprint(mol).GetNonzeroElements())
        folded = set(generator.GetFingerprint(mol).GetOnBits())
        # Check the modulo rule on each molecule. / 逐分子验证取余后的位集合。
        require({i % bits for i in raw} == folded, "unexpected folding rule")
        identifiers.update(raw)
    return len(identifiers), len({i % bits for i in identifiers})


def compare(scores, reference, order):
    require(set(scores) == set(reference), "different molecule sets")
    ties = flips = 0
    for a, b in combinations(order, 2):
        now, before = scores[a] - scores[b], reference[a] - reference[b]
        ties += now == 0
        # A tie has no strict order. / 任一侧并列都不算严格翻转。
        flips += now * before < 0
    return ties, flips


def compute(folder):
    _, mols = read_examples(ROOT / "inputs/molecules.csv")
    base, base_order = rank(mols, QUERY, *SETTINGS[0])
    data, ranks = [], []
    for radius, bits in SETTINGS:
        scores, order = rank(mols, QUERY, radius, bits)
        n, used = occupied(mols, radius, bits)
        ties, flips = compare(scores, base, order)
        data.append(dict(radius=radius, bits=bits, distinct_ids=n, occupied_bits=used,
                         lost=n-used, tied_pairs=ties, strict_flips=flips,
                         moved=sum(a != b for a, b in zip(base_order, order))))
        for i, name in enumerate(order, 1):
            ranks.append(dict(radius=radius, bits=bits, id=name, rank=i, score=scores[name],
                              reference_rank=base_order.index(name) + 1))
    table(folder / "ranks.csv", ranks)
    table(folder / "plot.csv", data)
    return dict(query=QUERY, settings=SETTINGS, reference=SETTINGS[0], unique=len(mols),
                ranked=len(base_order), pairs=len(list(combinations(base_order, 2))),
                loss_definition="distinct sparse IDs minus occupied bits over all unique rows")


def plot(rows):
    fig, (left, right) = panels("05    /    Do fewer bits always change the order?")
    for ax, metrics, title, ylabel in (
        (left, (("lost", "Lost IDs"), ("tied_pairs", "Tied pairs")),
         "Compression and equal scores", "Count (IDs or pairs)"),
        (right, (("moved", "Moved IDs"), ("strict_flips", "Strict reversals")),
         "Against radius 2, 2048 bits", "Count (molecules or pairs)"),
    ):
        for (key, label), dx, color in zip(metrics, (-0.19, 0.19), (BLUE, ORANGE)):
            bars = ax.bar([i + dx for i in range(len(rows))],
                          [int(r[key]) for r in rows], width=0.36, label=label, color=color)
            ax.bar_label(bars, padding=2, fontsize=9)
        ax.set(title=title, ylabel=ylabel, xlabel="Radius / bits",
               xticks=range(len(rows)), xticklabels=[f"{r['radius']} / {r['bits']}" for r in rows])
        ax.yaxis.get_major_locator().set_params(integer=True)
        ax.margins(y=0.35)
        ax.legend(loc="upper center", ncols=2, fontsize=9)
    return fig
