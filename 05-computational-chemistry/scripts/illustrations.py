"""Draw the illustrated Word lessons / 绘制图解版教材插图。

Run offline with the chapter environment. Default output is results/illustrations.
No paper workbooks, trajectories, third-party images or network calls are needed.
"""
import argparse
from pathlib import Path

from application_models import (comparison, normalized, teaching_screen, toy_levels,
                                toy_thermal, toy_trace, windows)
from common import ROOT

import matplotlib as mpl
mpl.use("Agg")
from matplotlib import font_manager, patches
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.path import Path as Curve
import numpy as np

INK, MUTED, RULE = "#132f43", "#405c70", "#bfd0d8"
TEAL, BLUE, RUST = "#00776f", "#185d90", "#b74819"
PALE, MINT, SAND = "#f1f6f9", "#e5f5f0", "#fff0de"
WHITE = "#ffffff"
WIDTH = 468  # points at a printed width of 6.5 inches / 版心宽度


def chinese_font():
    installed = {entry.name for entry in font_manager.fontManager.ttflist}
    for name in ("Microsoft YaHei", "Noto Sans CJK SC", "Noto Sans CJK JP",
                 "Source Han Sans SC", "PingFang SC", "WenQuanYi Zen Hei", "SimHei"):
        if name in installed:
            return name
    raise RuntimeError("Install a Chinese font such as Noto Sans CJK or use --lang en.")


class Plate:
    """Use typographic points for both plots and labels. Top left is (0, 0)."""

    def __init__(self, height, lang, bg=WHITE):
        self.zh = lang == "zh-CN"
        self.fig = Figure(figsize=(WIDTH / 72, height / 72), dpi=320, facecolor=bg)
        FigureCanvasAgg(self.fig)
        self.ax = self.fig.add_axes([0, 0, 1, 1], xlim=(0, WIDTH), ylim=(height, 0))
        self.ax.set_axis_off()
        self.font = ["DejaVu Sans"]
        if self.zh:
            self.font.append(chinese_font())

    def tr(self, zh, en):
        return zh if self.zh else en

    def label(self, x, y, text, size=10, color=INK, weight=False, side="center"):
        self.ax.text(x, y, text, color=color, fontsize=size, family=self.font,
                     ha=side, va="center", weight="bold" if weight else "normal", zorder=6)

    def line(self, x, y, end, bottom, color=RULE, width=1, style="-", z=2):
        self.ax.plot([x, end], [y, bottom], color=color, lw=width, ls=style,
                     solid_capstyle="round", zorder=z)

    def rect(self, x, y, w, h, color, z=0):
        self.ax.add_patch(patches.Rectangle((x, y), w, h, fc=color, ec="none", zorder=z))

    def dot(self, x, y, r, c, edge=WHITE, lw=0.8):
        self.ax.add_patch(patches.Circle((x, y), r, fc=c, ec=edge, lw=lw, zorder=4))

    def arrow(self, x, y, end, bottom, color=TEAL, both=False):
        self.ax.add_patch(patches.FancyArrowPatch((x, y), (end, bottom),
                          arrowstyle="<->" if both else "-|>", color=color, lw=1.25,
                          shrinkA=0, shrinkB=0, mutation_scale=8, zorder=3))

    def curve(self, points, c, lw=1.6, fill="none", z=2):
        curve = Curve(points, [Curve.MOVETO] + [Curve.CURVE4] * (len(points) - 1))
        self.ax.add_patch(patches.PathPatch(curve, fc=fill, ec=c, lw=lw, zorder=z))

    def write(self, path):
        self.fig.canvas.draw()
        # Fail on clipped labels / 导出前检查图中文字的边界。
        for text in self.ax.texts:
            bounds = text.get_window_extent(self.fig.canvas.get_renderer())
            if not self.fig.bbox.contains(*bounds.min) or not self.fig.bbox.contains(*bounds.max):
                raise ValueError(f"Label outside {path.name}: {text.get_text()}")
        self.fig.savefig(path, dpi=self.fig.dpi, metadata={"Software": "OpenOmicsLab"})
        self.fig.clear()


def cover():
    """Three miniature visualizations from the teaching examples / 三个课堂例题。"""
    p = Plate(102, "en", "#102c41")
    cyan, gold = "#55d7c1", "#ffc369"
    for x in (155, 311):
        p.line(x, 13, x, 89, "#355365", .7)
    for x, letter, label in [(14, "A", "12 → 2"), (170, "B", "4 × 500 ns"),
                             (326, "C", "ΔG‡")]:
        p.label(x, 15, letter, 11, cyan, True, "left")
        p.label(x+125, 15, label, 10, WHITE, True, "right")
    groups = teaching_screen()
    positions = [{r["card"]: 59+(i-(len(group)-1)/2)*5.6
                  for i, r in enumerate(group)} for group in groups]
    for i, column in enumerate(positions):
        x = 15 + 30*i
        for card, y in column.items():
            selected = card in positions[-1]
            color = (gold if card == "C04" else cyan) if selected else "#86a8b9"
            if i:
                before = positions[i-1][card]
                p.curve([(x-30, before), (x-13, before), (x-17, y), (x, y)],
                        color, 1.5 if selected else .6, z=3 if selected else 1)
            p.dot(x, y, 2.3 if selected else 1.55, color, "#102c41", .4)
    trace = np.array(toy_trace())
    for j, c in enumerate((cyan, "#9cc7ff", "#cfb9ff", gold), 1):
        p.ax.plot(170+trace[:, 0]*.25, 119-trace[:, j]*28, color=c, lw=1.15)
    syn, anti, ts = toy_levels()["M1"]
    top = 86-ts*.8
    p.curve([(325, 51), (332, 80), (337, 86), (348, 86),
             (368, 86), (371, top), (389, top),
             (407, top), (411, 86-anti*.8), (430, 86-anti*.8),
             (440, 86-anti*.8), (445, 72), (451, 48)], cyan, 1.9)
    p.line(348, top, 430, top, "#9cc7ff", .7, "--")
    for x, level in [(348, syn), (430, anti)]:
        p.arrow(x, 82-level*.8, x, top, gold)
        p.dot(x, 86-level*.8, 2.6, gold, INK)
    p.dot(389, top, 3, WHITE, INK)
    return p


def selection(lang):
    """Reported counts in Figure 1 and evidence in Figure 2 of Yim et al."""
    p = Plate(107, lang)
    t = p.tr
    p.rect(0, 0, WIDTH, 64, PALE)
    p.label(8, 12, t("图 1    逐轮入围的分子数", "Fig. 1    Compounds retained at each stage"),
            10, BLUE, True, "left")
    xs = [42, 144, 242, 330, 422]
    labels = [t("起始库", "Library"), "AutoDock-GPU", "Glide SP", "Glide XP",
              t("对接与 ABFE", "Docking + ABFE")]
    for i, (x, n, label) in enumerate(zip(xs, [230000, 10000, 1000, 60, 34], labels)):
        p.label(x, 33, f"{n:,}", 14, INK if i<4 else TEAL, True)
        p.label(x, 52, label, 9.3)
        if i < 4:
            mid = (xs[i]+xs[i+1])/2
            p.arrow(mid-8, 33, mid+8, 33, BLUE)
    p.rect(0, 68, WIDTH, 39, MINT)
    p.label(8, 79, t("图 2    从 34 个候选中追踪 EN10", "Fig. 2    Follow EN10 among the 34 candidates"),
            10, TEAL, True, "left")
    for x, left, right in [(8, "热稳定性", "Thermal shift"), (156, "探针富集", "Probe enrichment"),
                            (310, "母体竞争", "Competition")]:
        p.dot(x+3, 97, 2.5, TEAL, TEAL)
        p.label(x+12, 97, t(left, right), 9.6, INK, False, "left")
    return p


def poses(lang):
    p = Plate(92, lang)
    t = p.tr
    rows = [("P1", -8.2), ("P1", -8.0), ("P2", -7.0),
            ("P3", -6.9), ("P2", -7.6), ("P4", -6.2)]
    ordered = sorted(rows, key=lambda r: r[1])
    seen = set()
    p.label(4, 10, t("六个姿势按分数从低到高排列", "Six poses in ascending score order"), 10, BLUE, True, "left")
    for i, (name, score) in enumerate(ordered):
        x = 4 + i*77.4
        repeat = name in seen
        winner = not repeat and len(seen) < 2
        color = RUST if repeat else TEAL if winner else MUTED
        p.rect(x, 22, 72, 44, SAND if repeat else MINT if winner else PALE)
        p.label(x+36, 34, name, 11.5, color, True)
        p.label(x+36, 53, f"−{abs(score):.1f}", 11)
        p.label(x+36, 79, t("同号", "Same ID") if repeat else
                t("入选", "Keep") if winner else t("候补", "Reserve"), 9.3, color, winner)
        seen.add(name)
    return p


def uncertainty(lang):
    p = Plate(101, lang)
    t = p.tr
    data = normalized(toy_thermal())
    contrast = comparison(data)
    p.label(5, 10, t("55 °C 信号（%）", "Signal at 55 °C (%)"), 10, BLUE, True, "left")
    p.label(254, 10, t("均值差（百分点）", "Mean difference (percentage points)"), 10, TEAL, True, "left")
    p.line(242, 6, 242, 96)
    for j, row in enumerate(r for r in data if r["temp_C"] == 55):
        y = 36+29*j
        c = (BLUE, TEAL)[j]
        p.label(5, y, (t("对照", "Control"), "C04")[j], 9.7, c, True, "left")
        p.line(56, y, 224, y)
        for k in ["r1", "r2", "r3"]:
            p.dot(56+row[k]*2.8, y, 2.6, c)
        p.label(56+row["mean_pct"]*2.8, y-11, f'{row["mean_pct"]:.0f}', 9.3, c, True)
    for i in [0, 20, 40, 60]:
        p.label(56+2.8*i, 87, str(i), 9.3, MUTED)
    low, high, delta = [contrast[k] for k in ("ci95_low_pp", "ci95_high_pp", "delta_pp")]
    x1, x2, x3 = [261+(v-15)*7.7 for v in (low, delta, high)]
    p.line(x1, 52, x3, 52, TEAL, 2.2)
    for x, v in [(x1, low), (x3, high)]:
        p.line(x, 46, x, 58, TEAL, 1.6)
        p.label(x, 36, f"{v:.2f}", 9.3)
    p.dot(x2, 52, 4.6, TEAL)
    p.label(x2, 36, f"{delta:.0f}", 11, TEAL, True)
    p.label(360, 84, t("95% 置信区间", "95% confidence interval"), 9.5, MUTED)
    return p


def channel(p, x, y, dock):
    """Schematic membrane cross section. Gold dots are generic ligand symbols."""
    for side in (-1, 1):
        for j in range(6):
            a = x+side*(32+j*9)
            for sign in (-1, 1):
                for d in (-1.45, 1.45):
                    p.line(a+d, y+sign*11, a+d, y+sign*1.5, "#8caebb", .95)
                p.dot(a, y+sign*13, 3.5, "#8caebb", WHITE, .35)
        pts = [(x+side*u, y+v) for u, v in [
            (9, 21), (9, 4), (13, -6), (4, -18), (18, -30), (26, -22),
            (27, -13), (30, -3), (19, 10), (26, 17), (24, 25), (14, 25), (9, 21)]]
        p.curve(pts, "#0d6075", 1.1, "#70b5c2", 3)
        p.curve([(x+side*u, y+v) for u, v in [(12, -18), (24, -6), (12, 6), (17, 17)]],
                "#e4f1f5", 2.3, z=4)
    if dock:
        p.ax.add_patch(patches.Rectangle((x-15, y-14), 30, 27, ec=RUST,
                                          fc="none", ls="--", lw=1.1, zorder=5))
        p.dot(x, y, 4.4, "#ffae3d", INK)
    else:
        for dx, dy in [(-57, -24), (-36, -30), (4, -30), (46, -26), (69, -31)]:
            p.dot(x+dx, y+dy, 3.4, "#ffae3d", INK)


def starting_points(lang):
    p = Plate(126, lang)
    t = p.tr
    for j, title, line in [
        (0, t("对接   ·   图 4d", "Docking   ·   Fig. 4d"),
         t("搜索区域内的一个预测姿势", "One pose in a search box")),
        (1, t("动力学初态   ·   8FFO", "MD starting model   ·   8FFO"),
         t("配体分散在水相中", "Ligands dispersed in water"))]:
        left = 238*j
        mid = left+115
        p.rect(left, 0, 230, 126, PALE if not j else MINT)
        p.label(mid, 15, title, 10.5, BLUE if not j else TEAL, True)
        channel(p, mid, 66, j == 0)
        p.label(mid, 111, line, 9.8)
    return p


def workbook(lang):
    p = Plate(98, lang)
    t = p.tr
    p.label(6, 12, t("工作表行号", "Sheet row"), 10, BLUE, True, "left")
    p.label(6, 44, t("A 列时间", "A  ·  time"), 10, INK, True, "left")
    p.label(6, 78, t("B 列范围", "B  ·  range"), 10, TEAL, True, "left")
    p.rect(104, 62, 362, 31, MINT)
    for x, row in [(122, 2), (193, 3), (311, 202), (431, 5002)]:
        p.label(x, 12, str(row), 10.5, BLUE, True)
        p.line(x, 22, x, 33)
        p.label(x, 44, f"{(row-2)/10:g} ns", 10)
    for x in (250, 373):
        p.label(x, 29, "…", 15, MUTED)
    p.label(285, 78, t("第 1 次模拟    B202:B5002    共 4,801 帧",
                      "Run 1    B202:B5002    4,801 frames"), 10, TEAL, True)
    return p


def intervals(lang):
    p = Plate(119, lang)
    t = p.tr
    p.label(6, 11, t("起点", "Start"), 10, BLUE, True, "left")
    p.label(193, 11, t("同一次模拟，均保留到 500 ns", "Same run, all ending at 500 ns"),
            9.6, BLUE, True)
    p.label(346, 11, t("帧数", "Frames"), 9.6, BLUE, True)
    p.label(425, 11, t("中位数", "Median"), 9.6, BLUE, True)
    for j, r in enumerate(w for w in windows(toy_trace()) if w["run"] == 1):
        y, c = 36+30*j, [BLUE, TEAL, RUST][j]
        start = r["start_ns"]
        p.label(6, y, f"{start} ns", 10.2, INK, True, "left")
        p.rect(71, y-5, 238, 10, "#dce6eb")
        p.rect(71+238*start/500, y-5, 238*(1-start/500), 10, c, 2)
        p.label(346, y, str(r["frames"]), 10)
        p.label(425, y, f'{r["median_A"]:.3f} Å', 10.3, c, True)
    p.line(309, 24, 309, 108, MUTED, .8, "--", z=4)
    return p


def energy(lang):
    p = Plate(156, lang)
    t = p.tr
    syn, anti, ts = toy_levels()["M1"]
    p.label(4, 11, t("相对自由能", "Relative G") + "   (kJ/mol)", 10, BLUE, True, "left")
    p.label(462, 11, t("课堂模型 M1", "Teaching model M1"), 9.8, MUTED, False, "right")
    p.arrow(35, 121, 35, 24, MUTED)
    p.arrow(35, 121, 460, 121, MUTED)
    p.label(249, 144, t("构象变化方向", "Conformational coordinate"), 10, MUTED)
    y1, y2, top = (110-1.2*g for g in (syn, anti, ts))
    p.label(22, y1, "0", 9.5)
    p.label(22, top, "64", 9.5)
    p.line(35, top, 405, top, RULE, .85, "--")
    p.line(35, y1, 132, y1, RULE, .85, "--")
    p.line(359, y2, 425, y2, RULE, .85, "--")
    p.curve([(49, 59), (57, 75), (67, y1), (108, y1),
             (169, y1), (180, top), (243, top),
             (306, top), (312, y2), (372, y2),
             (406, y2), (425, 80), (446, 54)], INK, 2)
    for x, y, color, side, value in [(108, y1, TEAL, "syn", syn), (372, y2, RUST, "anti", anti)]:
        p.arrow(x, y-4, x, top, color)
        p.dot(x, y, 3.2, color)
        p.label(x, 132, f"{side}  {value}", 10, color, True)
    p.label(124, 61, f"{ts-syn}", 12.5, TEAL, True)
    p.label(355, 61, f"{ts-anti}", 12.5, RUST, True)
    p.dot(243, top, 3.5, INK)
    p.label(243, 18, t("过渡态 TS   64", "Transition state   64"), 10.6, INK, True)
    p.label(243, 100, t("两端相差 4", "End states differ by 4"), 9.7, MUTED)
    return p


def calibration(lang):
    """Equation from Xu et al., supplement p. 46. Only the example ratio is invented."""
    p = Plate(133, lang)
    t = p.tr
    intercept, slope, reading = 1.49628, .01045, .97378
    x = (intercept-reading)/slope

    def y(r):
        return 105-(r-.4)*79

    def position(f):
        return 53+2.1*f

    p.label(96, 13, t("信号比 R", "Signal ratio R"), 9.8, INK, True, "left")
    p.line(53, 17, 53, 105, MUTED)
    p.line(53, 105, 263, 105, MUTED)
    for i in [0, 50, 100]:
        p.label(position(i), 116, f"{i}%", 9.4, MUTED)
    p.label(279, 104, "syn", 9.5, BLUE)
    for v in [1.5, .5]:
        p.label(45, y(v), str(v), 9.3, MUTED, False, "right")
    p.line(53, y(intercept), 263, y(intercept-100*slope), BLUE, 2)
    p.arrow(53, y(reading), position(x)-4, y(reading), RUST)
    p.arrow(position(x), y(reading)+5, position(x), 105, RUST)
    p.dot(position(x), y(reading), 3.8, RUST)
    p.label(49, y(reading), f"{reading:.5f}", 9.1, RUST, True, "right")
    p.rect(305, 9, 161, 114, PALE)
    p.label(385, 30, t("从信号读组成", "Read the composition"), 10, BLUE, True)
    p.label(385, 55, "R = 0.97378", 10.3)
    p.arrow(385, 66, 385, 82, RUST)
    p.label(385, 101, f"syn = {x:.0f}%", 13, RUST, True)
    return p


def prediction(lang):
    p = Plate(127, lang)
    t = p.tr
    p.label(6, 11, t("样品", "Sample"), 9.5, INK, True, "left")
    p.label(97, 11, t("预测值", "Predicted"), 9.5, INK, True)
    p.label(169, 11, t("已知值", "Known"), 9.5, INK, True)
    p.label(332, 11, t("预测减已知（百分点）", "Predicted − known (percentage points)"),
            9.5, BLUE, True)
    p.line(4, 23, 464, 23)
    mid = 334
    p.line(mid, 26, mid, 112, MUTED)
    p.label(mid, 119, "0", 9.2, MUTED)
    for j, (ratio, known) in enumerate(zip([1.28, 1.03, .67], [20, 50, 80])):
        predicted = round((1.5-ratio)/.01, 4)
        delta = predicted-known
        c = TEAL if delta>0 else RUST
        y = 40+28*j
        p.label(6, y, f"{j+1:02d}", 10.1, INK, True, "left")
        p.label(97, y, f"{predicted:g}%", 10)
        p.label(169, y, f"{known}%", 10)
        end = mid+delta*27
        p.rect(min(end, mid), y-5, abs(delta)*27, 10, c)
        p.label(end+(15 if delta>0 else -15), y, f"{delta:+g}".replace("-", "−"),
                10, c, True)
    return p


LESSONS = {"a1": selection, "a4": poses, "a8": uncertainty,
           "b1": starting_points, "b5": workbook, "b10": intervals,
           "c1": energy, "c9": calibration, "c10": prediction}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lang", choices=("both", "en", "zh-CN"), default="both")
    parser.add_argument("--out", type=Path, default=ROOT/"results"/"illustrations")
    args = parser.parse_args()
    languages = ("zh-CN", "en") if args.lang == "both" else (args.lang,)
    if "zh-CN" in languages:
        chinese_font()
    args.out.mkdir(exist_ok=True, parents=True)
    cover().write(args.out/"cover.png")
    for lang in languages:
        for key, plot in LESSONS.items():
            plot(lang).write(args.out/f"{key}.{lang}.png")
    print(f"{len(languages)*len(LESSONS)+1} PNGs in {args.out}")


if __name__ == "__main__":
    main()
