"""Virtual screening as a ranking audit / 从排名核查虚拟筛选。"""
import hashlib
import math

from common import BLUE, ORANGE, panels, require, table


def metrics(total, positives, k, hits):
    """Keep percentages distinct from fold changes. / 分开倍数与百分比。"""
    require(0 < positives < total and 0 < k <= total, "Invalid denominator")
    require(max(0, k+positives-total) <= hits <= min(k, positives), "Impossible hit count")
    return dict(precision_pct=100*hits/k, EF_fold=(hits/k)/(positives/total),
                REF_pct=100*hits/min(k, positives))


def midranks(scores):
    # Equal scores share the mean of their rank positions. / 并列者取平均名次。
    require(scores and all(math.isfinite(s) for s in scores.values()), "Invalid scores")
    values = list(scores.values())
    return {key: 1 + sum(x > score for x in values) + (values.count(score)-1)/2
            for key, score in scores.items()}


def evaluate(scores, positives, k):
    require(0 < len(positives) < len(scores) and positives <= scores.keys(),
            "Expected both labels, aligned by ID")
    require(1 <= k <= len(scores), "Invalid cutoff")
    ranks = midranks(scores)
    threshold = sorted(scores.values(), reverse=True)[k-1]
    above = {i for i, v in scores.items() if v > threshold}
    tied = {i for i, v in scores.items() if v == threshold}
    slots = k - len(above)
    # Expected hits for a random ordering of the tie. / 随机拆平局时的期望命中数。
    hits = len(above & positives) + slots*len(tied & positives)/len(tied)
    neg = scores.keys() - positives
    wins = sum((ranks[p] < ranks[n]) + .5*(ranks[p] == ranks[n])
               for p in positives for n in neg)
    return dict(k=k, hits_expected=hits, tied_at_cut=len(tied), slots_at_cut=slots,
                AUROC=wins/(len(neg)*len(positives)),
                **metrics(len(scores), len(positives), k, hits))


def classroom(path, out):
    """Fictitious labels, no measured activity. / 标签仅为教学卡片，无实测活性。"""
    from similarity import read_examples, rank

    log, mols = read_examples(path)
    query = "propanol"
    cards = {"ethanol", "pentanol", "acetone"}
    require(query in mols and len(mols) == 12, "Use the original teaching input")
    table(out / "input_log.csv", log)
    methods = {}
    for radius in (1, 2):
        scores, order = rank(mols, query, radius, 2048)
        methods[f"r{radius}"] = {i: scores[i] for i in order}
    a, b = (midranks(s) for s in methods.values())
    # Lower mean rank is better. Negate it for a higher-is-better score.
    # 平均名次越小越好，取负号统一成高分在前。
    methods["consensus"] = {i: -(a[i]+b[i])/2 for i in a}
    c = midranks(methods["consensus"])
    table(out / "ranking.csv", [
        dict(id=i, card=int(i in cards), score_r1=methods["r1"][i], score_r2=methods["r2"][i],
             rank_r1=a[i], rank_r2=b[i], consensus_rank=c[i])
        for i in sorted(a, key=lambda i: (c[i], i))])
    results = [dict(method=name, **evaluate(scores, cards, k))
               for name, scores in methods.items() for k in (1, 3, 5)]
    table(out / "metrics.csv", results)
    # All cutoffs share the same 11 cards. / 各截点都来自同一组 11 张卡片。
    fig, (hits, ef) = panels("Classroom cards  /  What changes with the reading budget?")
    ks = list(range(1, len(a)+1))
    for name, color, marker in (("r1", BLUE, "o"), ("r2", ORANGE, "s")):
        curve = [evaluate(methods[name], cards, k) for k in ks]
        for axis, field in ((hits, "hits_expected"), (ef, "EF_fold")):
            axis.plot(ks, [r[field] for r in curve], color=color, marker=marker,
                      label="Radius " + name[-1], markerfacecolor="white",
                      markersize=7 if name == "r1" else 3.5, lw=2 if name == "r1" else 1)
    hits.plot(ks, [k*len(cards)/len(a) for k in ks], "--", color="#586775", label="Random")
    ef.axhline(1, color="#586775", ls="--")
    hits.set(title="How many marked cards?", ylabel="Expected count", ylim=(-.15, 3.3))
    ef.set(title="Compared with a random draw", ylabel="Enrichment factor (fold)", ylim=(-.06, None))
    for axis in (hits, ef):
        axis.set(xticks=ks, xlabel="Number of cards read from the top")
    hits.legend(loc="lower right")
    fig.savefig(out / "figure.png", dpi=160)
    return dict(query=query, labels="invented cards", molecules=len(a), positives=len(cards),
                input_sha256=hashlib.sha256(path.read_bytes()).hexdigest(), bits=2048)


def dockm8(groups, out):
    """Reconstruct three literature comparators / 重算三个文献对照组。"""
    import numpy as np

    rows, summary = [], []
    fig, (ax, check) = panels("DEKOIS  /  Literature baselines at 1%")
    for i, (name, group) in enumerate(groups.items()):
        refs, errors = [], []
        for target, row in sorted(group.items()):
            total, positives, k, hits = (int(row[key]) for key in ("N", "n", "Ns", "ns"))
            require(k == math.ceil(total/100), "Check cutoff and input version")
            derived = metrics(total, positives, k, hits)
            ref = float(row["REF"])
            require(math.isfinite(ref) and 0 <= ref <= 100, "Expected REF in percent")
            delta = derived["REF_pct"] - ref
            rows.append(dict(model=name, group=target, N=total, n=positives, Ns=k, ns=hits,
                             **derived, REF_file=ref, delta_pp=delta))
            refs.append(derived["REF_pct"])
            errors.append(abs(delta))
        lo, q1, med, q3, hi = np.percentile(refs, [10, 25, 50, 75, 90], method="linear")
        summary.append(dict(model=name, groups=len(refs), p10=lo, p25=q1, median=med,
                            p75=q3, p90=hi, max_abs_delta_pp=max(errors)))
        ax.hlines(i, lo, hi, lw=1.5, color=BLUE)
        ax.hlines(i, q1, q3, lw=8, color=BLUE, alpha=.5)
        ax.scatter(med, i, color=BLUE, zorder=3)
        check.scatter(range(1, len(errors)+1), errors, label=name, alpha=.65, s=15)
    ax.set(yticks=range(len(groups)), yticklabels=list(groups), xlim=(-2, 102),
           xlabel="Relative enrichment (%)", title="Median, quartiles and P10–P90")
    check.set(xlabel="Group index", ylabel="Absolute difference (percentage points)",
              title="Reconstruction vs. file")
    check.legend(fontsize=8)
    fig.savefig(out / "figure.png", dpi=160)
    table(out / "groups.csv", rows)
    table(out / "summary_by_model.csv", summary)
    return dict(n_rows=len(rows), subset="Figure 2 literature comparators only",
                matched_groups=len(next(iter(groups.values()))), cutoff_percent=1)


def gscreen(data, out):
    """Contrast published aggregates without pooling tasks. / 在每个数据集内比较汇总值。"""
    fields = ("AUROC", "EF0.1", "EF1", "EF5")
    other = ("AutoDock Vina", "Flexi-LS-align")
    datasets = ("DUD-E", "LIT-PCBA", "MUV")
    rows = []
    fig, axes = panels("G-screen  /  Within-dataset contrasts from Table 3")
    for j, comparator in enumerate(other):
        differences = []
        for dataset in datasets:
            d = [a-b for a, b in zip(data[dataset, "GS-SP"], data[dataset, comparator])]
            differences.append(d)
            rows.append(dict(dataset=dataset, baseline=comparator,
                             **{"delta_"+k: v for k, v in zip(fields, d)}))
        for axis, idx in zip(axes, (0, 2)):
            axis.barh([i+j*.34 for i in range(len(datasets))],
                      [d[idx] for d in differences], height=.30, label=comparator,
                      color=(BLUE, ORANGE)[j])
    for axis, metric in zip(axes, ("AUROC", "EF at 1% (fold)")):
        axis.axvline(0, color="#687985", lw=1)
        axis.set(yticks=[i+.17 for i in range(len(datasets))], yticklabels=datasets,
                 title=metric, xlabel="GS-SP minus baseline")
    axes[0].legend(loc="upper center", bbox_to_anchor=(.5, -.18), ncol=2)
    fig.savefig(out / "figure.png", dpi=160)
    table(out / "contrasts.csv", rows)
    return dict(n_rows=len(rows), source="Table 3 aggregate metrics", unit="dataset x comparator")
