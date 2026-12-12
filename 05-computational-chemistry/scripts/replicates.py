"""Paired runs over new initial states / 用新初态运行配对实验。"""
from common import BLUE, ORANGE, panels, require, table
import md
import numpy as np

SEEDS = (101, 211, 307, 401, 503)
STEPS = (1, 2, 4)


def metrics(rows):
    require(len(rows) == 51, "incomplete time series")
    r20 = md.assess(rows)["max_dE_over_K0"]
    # Keep time zero when thinning. / 稀疏采样仍从零时刻开始。
    r40 = md.assess(rows[::2])["max_dE_over_K0"]
    t = np.array([r["temperature_K"] for r in rows])
    require(t[:-1].std() > 0 and t[1:].std() > 0, "constant segment")
    lag = np.corrcoef(t[:-1], t[1:])[0, 1]
    return r20, r40, float(lag)


def compute(folder):
    rows = []
    for seed in SEEDS:
        raw = folder / str(seed)
        raw.mkdir(exist_ok=True)
        system, xyz, _ = md.build(1.8, 0.84, seed)
        x, v = md.prepare(system, xyz, seed)
        np.savez(raw / "start.npz", x_nm=x, v_nm_ps=v)
        initial = []
        record = {"seed": seed}
        for step in STEPS:
            series = md.production(system, x, v, step, raw)
            initial.append(series[0]["total_kJ_mol"])
            r20, r40, lag = metrics(series)
            record[f"R{step}"] = r20
            record[f"R{step}_thin"] = r40
            record[f"lag{step}"] = lag
        require(np.ptp(initial) < 1e-4, "mismatched starting energies")
        record["D"] = record["R4"] - record["R1"]
        record["D_thin"] = record["R4_thin"] - record["R1_thin"]
        rows.append(record)
    table(folder / "plot.csv", rows)
    d = [r["D"] for r in rows]
    return dict(seeds=SEEDS, dt_fs=STEPS, stride_fs=20, duration_ps=1, box_nm=1.8,
                cutoff_nm=0.84, target_K=md.TEMP, platform="CPU", velocity_seed_offset=1,
                median_D=float(np.median(d)), min_D=min(d), max_D=max(d),
                positive=sum(x > 0 for x in d),
                positive_thin=sum(r["D_thin"] > 0 for r in rows),
                sign_changes=sum((r["D"] > 0) != (r["D_thin"] > 0) for r in rows),
                ordered=sum(r["R1"] < r["R2"] < r["R4"] for r in rows))


def plot(rows):
    fig, (left, right) = panels("04    /    Does the time-step effect survive a new start?")
    for row in rows:
        left.plot([1, 2, 4], [1e6 * float(row[f"R{s}"]) for s in STEPS],
                  "o-", alpha=0.85, label=row["seed"], ms=4)
    left.set(title="One line per starting state", xticks=STEPS,
             xlabel="Integration step (fs)", ylabel="Peak |ΔE| / K₀ (ppm)")
    left.legend(fontsize=8, ncols=2, loc="upper left", title="Seed", title_fontsize=9)
    for key, color, name, offset in (("D", BLUE, "20 fs", -0.18),
                                     ("D_thin", ORANGE, "40 fs", 0.18)):
        right.bar(np.arange(len(rows)) + offset, [float(r[key])*1e6 for r in rows],
                  width=0.34, label=name, color=color)
    right.set(xticks=np.arange(len(rows)), xticklabels=[r["seed"] for r in rows],
              title="Same trajectories, two sampling intervals",
              xlabel="Seed", ylabel="Paired difference D (ppm)")
    right.legend(ncols=2, loc="upper center")
    right.margins(y=0.24)
    return fig
