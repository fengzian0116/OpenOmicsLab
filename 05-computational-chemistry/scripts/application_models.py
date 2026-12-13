"""Analysis and synthetic exercises for the three manuscripts / 应用论文分析与虚构课堂例题。"""
import csv
import math
import statistics as stat

from common import BLUE, ORANGE, ROOT, panels, require, table
from application_inputs import TEMPERATURES

CARDS = ROOT / "inputs" / "teaching-screen.csv"


def advance(cards, field, keep):
    # Only survivors enter the next round / 下一轮只给入围记录重新排位。
    ranks = [int(r[field]) for r in cards]
    require(sorted(ranks) == list(range(1, len(cards)+1)), "Missing, duplicate or invalid rank")
    require(0 < keep <= len(cards), "Invalid cutoff")
    return sorted(cards, key=lambda r: int(r[field]))[:keep]


def teaching_screen(path=CARDS):
    with path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    require(len(rows) == len({r["card"] for r in rows}) == 12, "Expected twelve distinct cards")
    groups = [rows]
    for field, k in (("rank_1", 8), ("rank_2", 5), ("rank_3", 3)):
        require(all(not r[field] for r in rows if r not in groups[-1]), "Eliminated card re-entered")
        groups.append(advance(groups[-1], field, k))
    require(all(r["shortlist"] in ("0", "1") if r in groups[-1] else r["shortlist"] == ""
                for r in rows), "Check the decision column")
    groups.append([r for r in groups[-1] if r["shortlist"] == "1"])
    require(len(groups[-1]) == 2, "Check the shortlist")
    return groups


def toy_thermal():
    # Three columns are three invented readings per condition / 每组三列均为自造读数。
    return {label: [dict(temp=t, raw=list(values)) for t, values in zip(TEMPERATURES, series)]
            for label, series in {
                "Control": [(100, 100, 100), (85, 90, 86), (63, 60, 58),
                            (18, 22, 20), (8, 7, 6), (2, 3, 4)],
                "Card C04": [(100, 100, 100), (88, 94, 89), (78, 80, 79),
                             (44, 52, 48), (12, 10, 14), (5, 6, 7)]}.items()}


def normalized(data):
    records = []
    for label, series in data.items():
        require(tuple(r["temp"] for r in series) == TEMPERATURES, "Misaligned temperatures")
        zero = series[0]["raw"]
        require(len(zero) == 3 and min(zero) > 0, "Three positive baselines required")
        for row in series:
            raw = row["raw"]
            require(len(raw) == 3 and all(math.isfinite(x) and x >= 0 for x in raw), "Invalid signal")
            # Normalize within each replicate before averaging / 各重复先归一化，再合并。
            x = [100*v/b for v, b in zip(raw, zero)]
            avg, sample, population = stat.mean(x), stat.stdev(x), stat.pstdev(x)
            record = dict(condition=label, temp_C=row["temp"], r1=x[0], r2=x[1], r3=x[2],
                          mean_pct=avg, sd_n_minus_1=sample, sd_n=population)
            if "mean" in row:
                record.update(file_mean=row["mean"], file_sd=row["sd"], mean_minus_file=avg-row["mean"],
                              sample_minus_file=sample-row["sd"], population_minus_file=population-row["sd"],
                              largest_norm_difference=max(abs(a-b) for a, b in zip(x, row["norm"])))
            records.append(record)
    return records


def comparison(records):
    from scipy.stats import ttest_ind
    rows = [r for r in records if r["temp_C"] == 55]
    groups = {r["condition"]: tuple(r[k] for k in ("r1", "r2", "r3")) for r in rows}
    require(len(rows) == 2 and set(groups) in ({"Veh", "EN10"}, {"Control", "Card C04"}),
            "Expected one control and one treatment at 55 degrees")
    # The sign must not depend on row order / 行序不应改变差值的方向。
    a, b = ("Veh", "EN10") if "Veh" in groups else ("Control", "Card C04")
    control, treatment = groups[a], groups[b]
    require(stat.variance(control)+stat.variance(treatment) > 0, "Zero pooled variance")
    test = ttest_ind(treatment, control, equal_var=True, alternative="two-sided")
    bounds = test.confidence_interval(confidence_level=.95)
    return dict(contrast=f"{b} minus {a}", delta_pp=stat.mean(treatment)-stat.mean(control),
                ci95_low_pp=float(bounds.low), ci95_high_pp=float(bounds.high),
                t=float(test.statistic), df=int(test.df), p_two_sided=float(test.pvalue))


def thermal(data, out, demo=False):
    import matplotlib.pyplot as plt
    if demo:
        groups = teaching_screen()
        ns = list(map(len, groups))
        names = ("Cards", "Round 1", "Round 2", "Round 3", "Review")
        table(out/"cards.csv", [dict(stage=stage, card=r["card"])
                                for stage, group in zip(names, groups) for r in group])
    else:
        # Fig. 1 reports 230,000 screened. The Methods describe 230,240 library entries.
        # 按图 1 记录筛选数量。方法所述原始库有 230,240 条，不能推断差额的原因。
        ns = [230000, 10000, 1000, 60, 34]
        names = ("Library", "First pass", "SP", "XP", "To assay")
    flow = [dict(stage=name, retained=n, previous_pct=(100*n/ns[i-1] if i else 100),
                 initial_pct=100*n/ns[0]) for i, (name, n) in enumerate(zip(names, ns))]
    table(out/"flow.csv", flow)
    records = normalized(data)
    table(out/"thermal.csv", records)
    numbers = comparison(records)
    table(out/"contrast55.csv", [numbers])
    title = "Tracking the shortlist   /   Teaching data" if demo else "Yim et al. 2026, Figs. 1–2  /  Reader calculation"
    fig, (stages, curves) = panels(title, widths=(1, 1.25))
    stages.plot(range(5), ns, "o-", color=BLUE)
    stages.set(yscale="linear" if demo else "log", title="Records retained",
               ylabel="Card count" if demo else "Count (log scale)",
               ylim=(0, 14) if demo else (ns[-1]/1.6, ns[0]*1.9),
               xticks=list(range(5)), xticklabels=names)
    stages.tick_params(axis="x", labelsize=8)
    for i, v in enumerate(ns):
        stages.annotate(f"{v:,}", (i, v), xytext=(0, 6), textcoords="offset points", ha="center")
    for j, (label, c) in enumerate(zip(data, (BLUE, ORANGE))):
        g = [r for r in records if r["condition"] == label]
        temps = [r["temp_C"] for r in g]
        curves.errorbar(temps, [r["mean_pct"] for r in g], yerr=[r["sd_n_minus_1"] for r in g],
                        capsize=3, color=c, marker=("o", "s")[j], label=label)
        for rep in ("r1", "r2", "r3"):
            curves.scatter(temps, [r[rep] for r in g], s=12, color=c, alpha=.62)
    curves.set(xticks=TEMPERATURES, xlabel="Temperature (°C)", ylabel="Relative signal (%)",
               title="Individual readings and mean ± sample SD")
    curves.legend()
    fig.savefig(out/"figure.png", dpi=180)
    plt.close(fig)
    return dict(n_per_condition=3, error_bars="sample SD, ddof=1",
                counts_source="teaching-screen.csv" if demo else "Yim et al. Fig. 1",
                interval="95% two-sample Student t, independent, equal variances", **numbers)


def toy_trace():
    # A visible relaxation and four distinct levels / 前段变化快，后段四条曲线水平不同。
    return [[t, *[2+.35*j-.8*math.exp(-t/8)+.15*math.sin(t/8+j)+.06*math.cos(t/3+j)
                  for j in range(4)]] for t in range(501)]


def windows(rows, starts=(10, 20, 50)):
    require(len(rows) > 1 and all(len(r) == 5 and all(math.isfinite(x) for x in r)
                                and min(r) >= 0 for r in rows), "Expected time and four RMSDs")
    require(all(a[0] < b[0] for a, b in zip(rows, rows[1:])), "Time is not increasing")
    summary = []
    for j in range(1, 5):
        for start in starts:
            # Keep runs separate, include the starting frame / 分次汇总，计入起始帧。
            values = [r[j] for r in rows if r[0] >= start-1e-8]
            require(values, "Empty time window")
            summary.append(dict(run=j, start_ns=start, end_ns=rows[-1][0], frames=len(values),
                                mean_A=stat.mean(values), median_A=stat.median(values),
                                min_A=min(values), max_A=max(values)))
    return summary


def xvg_rows(raw, run, reference):
    """Align GROMACS time in ns and distance in nm / 按时间配对，nm 转 Å。"""
    require(1 <= run <= 4, "Bad run number")
    pairs = []
    for line in raw.decode("utf-8-sig").splitlines():
        line = line.strip()
        if not line or line.startswith(("@", "#")):
            continue
        require(len(line.split()) == 2, "Select only one GROMACS RMSD group")
        t, y = map(float, line.split())
        require(math.isfinite(t) and math.isfinite(y) and t >= 0 and y >= 0, "Invalid XVG values")
        idx = round(t*10)
        require(idx < len(reference) and abs(t-reference[idx][0]) < 1e-5, "Wrong ns grid. Check -tu ns.")
        # Require one measured point per reference frame, even within rounding tolerance.
        # 每个参考帧只允许配对一次，防止时间舍入误差掩盖重帧和缺帧。
        require(idx == len(pairs), "Missing or duplicate XVG grid index")
        require(not pairs or t > pairs[-1]["time_ns"], "Repeated or unsorted XVG time")
        ref = reference[idx][run]
        pairs.append(dict(run=run, time_ns=t, gmx_A=10*y, file_A=ref, delta_A=10*y-ref))
    require(len(pairs) == len(reference), "Incomplete XVG. Compare frame counts and stride.")
    return pairs


def trajectory(rows, out, demo=False, xvg=None):
    import matplotlib.pyplot as plt
    series = [dict(time_ns=r[0], run1_A=r[1], run2_A=r[2], run3_A=r[3], run4_A=r[4]) for r in rows]
    summary = windows(rows)
    table(out/"backbone.csv", series)
    table(out/"windows.csv", summary)
    if xvg is not None:
        table(out/"aligned.csv", [p for i in range(1, 5) for p in xvg_rows(xvg[i], i, rows)])
    title = "Four independent runs   /   Teaching data" if demo else "Méndez-Reséndiz et al. 2026, Fig. S9e  /  Reader calculation"
    fig, (ax, bx) = panels(title, widths=(1.5, 1))
    for j, color in enumerate((BLUE, ORANGE, "#278472", "#81529a"), 1):
        ax.plot([r[0] for r in rows], [r[j] for r in rows], lw=.88, color=color, label=f"Run {j}")
        g = [r for r in summary if r["run"] == j]
        bx.plot([r["start_ns"] for r in g], [r["median_A"] for r in g], marker=("o", "s", "^", "D")[j-1], color=color)
    ax.axvline(20, color="#596c79", ls="--", lw=1)
    ax.set(title="Motion of Cα atoms", xlabel="Time (ns)", ylabel="Cα RMSD (Å)")
    ax.legend(ncol=2)
    bx.set(title="Changing the start time", xlabel="First retained time (ns)", ylabel="Median RMSD (Å)",
           xticks=(10, 20, 50))
    fig.savefig(out/"figure.png", dpi=180)
    plt.close(fig)
    return dict(runs=4, frames_per_run=len(rows), windows_ns=[10, 20, 50],
                aligned_to_gromacs=xvg is not None)


def toy_levels():
    return {"M1": (0, 4, 64), "M2": (0, 4, 84), "M3": (9, 0, 76), "M4": (0, 1, 96)}


def lifetime(barrier, kelvin=298.0):
    # Exact SI constants. Energies enter in kJ/mol / 常数用 SI，输入能垒用 kJ/mol。
    kb, h, na = 1.380649e-23, 6.62607015e-34, 6.02214076e23
    require(math.isfinite(barrier) and 0 < barrier < 1000 and math.isfinite(kelvin)
            and kelvin > 0, "Check barrier and temperature")
    exponent = 1000*barrier/(kb*na*kelvin)
    require(exponent < 700, "Check temperature or energy units")
    return math.log(2)*h/(kb*kelvin)*math.exp(exponent)


def energy_rows(levels):
    rows = []
    for name, (syn, anti, ts) in levels.items():
        for label, start in (("syn", syn), ("anti", anti)):
            gap = ts-start
            seconds = lifetime(gap)
            # Rounding exercise, not confidence bounds / 舍入敏感性示例，不是置信区间。
            require(gap > .1, "Rounding envelope reaches zero")
            rows.append(dict(compound=name, start=label, start_kJ_mol=start, ts_kJ_mol=ts,
                             barrier_kJ_mol=gap, half_s=seconds, half_min=seconds/60,
                             half_ns=seconds*1e9, half_days=seconds/86400, half_years=seconds/31557600,
                             minus_0_1_s=lifetime(gap-.1), plus_0_1_s=lifetime(gap+.1)))
    return rows


def kinetics(levels, out, demo=False):
    import matplotlib.pyplot as plt
    rows = energy_rows(levels)
    table(out/"directions.csv", rows)
    title = "Rotation between two states   /   Teaching data" if demo else "Xu et al. 2026, Supplementary Fig. 38  /  Reader calculation"
    fig, (ax, bx) = panels(title)
    for label, color, dx, marker in (("syn", BLUE, -.08, "o"), ("anti", ORANGE, .08, "s")):
        sub = [r for r in rows if r["start"] == label]
        xs = [j+dx for j in range(len(sub))]
        ax.scatter(xs, [r["barrier_kJ_mol"] for r in sub], color=color, marker=marker,
                   label=f"Start from {label}", s=40)
        bx.scatter(xs, [r["half_s"] for r in sub], color=color, marker=marker, s=40)
    for axis in (ax, bx):
        axis.set(xticks=range(len(levels)), xticklabels=list(levels), xlim=(-.45, len(levels)-.55))
        axis.tick_params(axis="x", labelsize=8)
    ax.set(title="Subtract the starting minimum", ylabel="Free energy barrier (kJ/mol)")
    ax.legend()
    bx.set(title="One-way model at 298 K", yscale="log", ylabel="Half-life (s, log scale)")
    fig.savefig(out/"figure.png", dpi=180)
    plt.close(fig)
    return dict(model="one-way Eyring", kelvin=298, transmission=1,
                days_per_year=365.25, directions=len(rows))
