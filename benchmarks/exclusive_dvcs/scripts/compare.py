#!/usr/bin/env python3
"""One setup: e p -> e' p' gamma of EpIC against MILOU, in the setup's fiducial range.

Reads the YODA files the Rivet analysis MC_EIC_DVCS wrote for the six samples of the setup
({epic,milou}_{bh,dvcs,all}.yoda, cross sections in nb) and each sample's cross section as its
generator integrated it ({sample}.json), and compares
  * the Bethe-Heitler cross section, which depends on QED and the proton form factors only:
    integrated, against Q2, x, y and |t|, and against phi;
  * the DVCS cross section and the sum of the processes, where the models differ;
  * the slope of the DVCS cross section in |t|;
  * the sum of the processes against Bethe-Heitler plus DVCS in each generator;
  * four-momentum conservation and the part of the generated events inside the fiducial range.

Writes report.md, tests.json (common_bench test format), comparison.json, cross_sections.png and
phi.png to --results.
  compare.py --setups benchmarks/exclusive_dvcs/setups.yml --setup ep_10x100 \
             --results results/exclusive_dvcs/ep_10x100
"""
import argparse
import json
import sys
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402
import yoda  # noqa: E402

# --- the checks
BH_TOLERANCE = 0.03             # Bethe-Heitler cross section, EpIC / MILOU, against 1
BH_SHAPE_TOLERANCE = 0.10       # the same in coarse bins of Q2, x, y and |t|, and in bins of phi
RATIO_BAND = (0.5, 2.0)         # EpIC / MILOU, DVCS and sum of the processes
SLOPE_BAND = (0.8, 1.25)        # EpIC / MILOU, exponential slope of the DVCS cross section in |t|
SUM_TOLERANCE = 0.05            # |sum - BH - DVCS| / sum in each generator
UNBALANCED_MAX = 1e-3           # part of the fiducial cross section violating four-momentum conservation
FIDUCIAL_MIN = 0.99             # part of the generated cross section inside the fiducial range
N_SIGMA = 2.0                   # a check passes when its range is reached within this many standard errors
N_COARSE = 5                    # coarse bins per variable of the Bethe-Heitler shape check
MIN_RELATIVE_ERROR = 0.2        # bins with a larger statistical error stay out of fits and shape checks

GENERATORS = ("epic", "milou")
PROCESSES = ("bh", "dvcs", "all")
LABEL = {"epic": "EpIC", "milou": "MILOU"}
PROCESS_LABEL = {"bh": "Bethe-Heitler", "dvcs": "DVCS", "all": "sum of the processes"}
VARIABLES = [  # histogram, axis label, unit of the cross section, logarithmic x
    ("Q2", "Q² [GeV²]", "nb/GeV²", True),
    ("xB", "$x_B$", "nb", True),
    ("y", "y", "nb", False),
    ("t", "|t| [GeV²]", "nb/GeV²", False),
]

COLOR = {"epic": "#2a78d6", "milou": "#eb6834"}
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e1e0d9"


class Histogram:
    def __init__(self, estimate):
        bins = estimate.bins()
        self.lo = np.array([b.xMin() for b in bins])
        self.hi = np.array([b.xMax() for b in bins])
        self.value = np.array([b.val() for b in bins])
        self.error = np.array([b.totalErrAvg() if b.val() != 0 else 0.0 for b in bins])

    @property
    def width(self):
        return self.hi - self.lo

    @property
    def mid(self):
        return 0.5 * (self.lo + self.hi)

    def integral(self):
        return float(np.sum(self.value * self.width)), float(math.sqrt(np.sum((self.error * self.width) ** 2)))

    def coarse(self, n):
        """Integrals (value, error) of n groups of adjacent filled bins with about equal content."""
        filled = np.nonzero(self.value > 0)[0]
        if len(filled) == 0:
            return []
        content = self.value[filled] * self.width[filled]
        cumulative = np.cumsum(content) / np.sum(content)
        groups = [filled[(cumulative > i / n - 1e-12) & (cumulative <= (i + 1) / n + 1e-12)] for i in range(n)]
        groups[0] = filled[cumulative <= 1 / n + 1e-12]
        return [(float(self.lo[g[0]]), float(self.hi[g[-1]]), g) for g in groups if len(g)]

    def sum_over(self, indices):
        return (float(np.sum(self.value[indices] * self.width[indices])),
                float(math.sqrt(np.sum((self.error[indices] * self.width[indices]) ** 2))))


def read_sample(results, sample):
    """Histograms and counters of a sample by name (the analysis path carries its options)."""
    objects = {}
    for path, obj in yoda.read(str(results / f"{sample}.yoda")).items():
        if path.startswith("/RAW") or "/MC_EIC_DVCS" not in path:
            continue
        name = path.rsplit("/", 1)[1]
        if hasattr(obj, "bins"):
            objects[name] = Histogram(obj)
        else:
            objects[name] = (obj.val(), obj.totalErrAvg() if obj.val() != 0 else 0.0)
    info = json.loads((results / f"{sample}.json").read_text(encoding="utf-8"))
    return objects, info


def ratio(a, b):
    """a/b of two (value, error) with its error."""
    if b[0] == 0 or a[0] == 0:
        return float("nan"), float("nan")
    r = a[0] / b[0]
    return r, abs(r) * math.hypot(a[1] / a[0], b[1] / b[0])


def with_integration_error(sample):
    """Fiducial cross section with the statistical error of the sample and the error of the
    generator's integral added in quadrature."""
    objects, info = sample
    value, error = objects["sigma_fiducial"]
    relative = info["cross_section_error_nb"] / info["cross_section_nb"]
    return value, math.hypot(error, value * relative)


def slope(histogram):
    """Exponential slope b of dsigma/d|t| ~ exp(-b |t|): weighted linear fit to the logarithm."""
    if not np.any(histogram.value > 0):
        return float("nan"), float("nan")
    use = (histogram.value > 0) & (histogram.error > 0) & (histogram.error < MIN_RELATIVE_ERROR * histogram.value)
    use &= histogram.lo > histogram.lo[np.nonzero(histogram.value > 0)[0][0]]   # first filled bin is cut by the range
    if np.sum(use) < 3:
        return float("nan"), float("nan")
    x, y = histogram.mid[use], np.log(histogram.value[use])
    w = (histogram.value[use] / histogram.error[use]) ** 2
    sw, sx, sy = np.sum(w), np.sum(w * x), np.sum(w * y)
    sxx, sxy = np.sum(w * x * x), np.sum(w * x * y)
    det = sw * sxx - sx * sx
    return float(-(sw * sxy - sx * sy) / det), float(math.sqrt(sw / det))


def in_band(value, error, low, high):
    """pass when [low, high] is reached within N_SIGMA errors."""
    if not math.isfinite(value):
        return False
    error = error if math.isfinite(error) else 0.0
    return value + N_SIGMA * error >= low and value - N_SIGMA * error <= high


def make_test(setup, name, title, description, value, error, low, high, quantity):
    passed = in_band(value, error, low, high)
    if not math.isfinite(value):
        verdict = "not available"
    elif passed:
        verdict = "in range"
    else:
        verdict = "above range" if value > high else "below range"
    return {
        "name": f"exclusive_dvcs_{setup}_{name}", "title": title, "description": description,
        "quantity": quantity, "target": f"{low:g} to {high:g}", "value": value if math.isfinite(value) else -1.0,
        "error": error if math.isfinite(error) else -1.0, "verdict": verdict,
        "weight": 1.0, "result": "pass" if passed else "fail",
    }


def shape_deviation(a, b, groups_of):
    """Largest |a/b - 1| over groups of bins of two histograms, the group it occurs in, and whether
    every group is within BH_SHAPE_TOLERANCE of 1 within N_SIGMA errors."""
    worst, worst_error, worst_range, all_within = 0.0, 0.0, None, True
    for low, high, indices in groups_of:
        r, dr = ratio(a.sum_over(indices), b.sum_over(indices))
        if not math.isfinite(r):
            continue
        if abs(r - 1) > worst:
            worst, worst_error, worst_range = abs(r - 1), dr, (low, high)
        if abs(r - 1) - N_SIGMA * dr > BH_SHAPE_TOLERANCE:
            all_within = False
    return worst, worst_error, worst_range, all_within


def style(ax):
    ax.grid(True, color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(INK2)
    ax.tick_params(which="both", colors=INK2, labelsize=8)


def steps(ax, histogram, **kwargs):
    filled = histogram.value > 0
    if not np.any(filled):
        return
    first, last = np.nonzero(filled)[0][[0, -1]]
    edges = np.append(histogram.lo[first:last + 1], histogram.hi[last])
    ax.stairs(histogram.value[first:last + 1], edges, **kwargs)


def figure_cross_sections(samples, title, path):
    fig, axes = plt.subplots(4, len(VARIABLES), figsize=(3.6 * len(VARIABLES), 9.6), sharex="col",
                             gridspec_kw={"height_ratios": [2, 2, 2, 1.3]})
    for column, (name, xlabel, unit, logx) in enumerate(VARIABLES):
        for row, process in enumerate(PROCESSES):
            ax = axes[row, column]
            style(ax)
            for generator in GENERATORS:
                steps(ax, samples[f"{generator}_{process}"][0][name], color=COLOR[generator], linewidth=2,
                      label=LABEL[generator])
            ax.set_yscale("log")
            if logx:
                ax.set_xscale("log")
            ax.set_ylabel(f"dσ/d{xlabel.split(' [')[0]} [{unit}]", fontsize=8, color=INK2)
            ax.set_title(PROCESS_LABEL[process], fontsize=9, color=INK, loc="left")
            if row == 0 and column == 0:
                ax.legend(frameon=False, fontsize=8, labelcolor=INK)
        ax = axes[3, column]
        style(ax)
        for process, marker in zip(PROCESSES, ("o", "s", "^")):
            a, b = samples[f"epic_{process}"][0][name], samples[f"milou_{process}"][0][name]
            use = (a.value > 0) & (b.value > 0) & (a.error < MIN_RELATIVE_ERROR * a.value) & (b.error < MIN_RELATIVE_ERROR * b.value)
            r = a.value[use] / b.value[use]
            dr = r * np.hypot(a.error[use] / a.value[use], b.error[use] / b.value[use])
            ax.errorbar(a.mid[use] if not logx else np.sqrt(a.lo[use] * a.hi[use]), r, yerr=dr, fmt=marker,
                        markersize=4, color=INK if process == "bh" else INK2, markerfacecolor="none" if process != "bh" else INK,
                        linewidth=0.8, label=PROCESS_LABEL[process])
        ax.axhline(1.0, color=INK2, linewidth=0.8)
        ax.set_yscale("log")
        ax.set_ylabel("EpIC / MILOU", fontsize=8, color=INK2)
        ax.set_xlabel(xlabel, fontsize=9, color=INK)
        if column == 2:
            ax.legend(frameon=False, fontsize=7, labelcolor=INK, ncol=1, loc="upper right")
    fig.suptitle(title, fontsize=10, color=INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(path, dpi=150)
    plt.close(fig)


def figure_phi(samples, title, path):
    fig, axes = plt.subplots(1, len(PROCESSES), figsize=(3.8 * len(PROCESSES), 3.4))
    for ax, process in zip(axes, PROCESSES):
        style(ax)
        for generator in GENERATORS:
            steps(ax, samples[f"{generator}_{process}"][0]["phi"], color=COLOR[generator], linewidth=2,
                  label=LABEL[generator])
        ax.set_ylim(bottom=0)
        ax.set_xlabel("φ [rad]", fontsize=9, color=INK)
        ax.set_ylabel("dσ/dφ [nb/rad]", fontsize=8, color=INK2)
        ax.set_title(PROCESS_LABEL[process], fontsize=9, color=INK, loc="left")
    axes[0].legend(frameon=False, fontsize=8, labelcolor=INK)
    fig.suptitle(title, fontsize=10, color=INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(path, dpi=150)
    plt.close(fig)


def finite(obj):
    """obj with every number that is not finite replaced by None, for JSON."""
    if isinstance(obj, dict):
        return {key: finite(value) for key, value in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [finite(value) for value in obj]
    if isinstance(obj, float) and not math.isfinite(obj):
        return None
    return obj


def fmt(value, error=None, digits=3):
    if value is None or not math.isfinite(value):
        return "n/a"
    if error is None or not math.isfinite(error):
        return f"{value:.{digits}g}"
    return f"{value:.{digits}g} ± {error:.2g}"


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--setups", required=True)
    parser.add_argument("--setup", required=True)
    parser.add_argument("--results", required=True, help="folder with the YODA and JSON files; outputs go there")
    args = parser.parse_args()
    setup = yaml.safe_load(Path(args.setups).read_text(encoding="utf-8"))[args.setup]
    results = Path(args.results)
    samples = {f"{g}_{p}": read_sample(results, f"{g}_{p}") for g in GENERATORS for p in PROCESSES}

    sigma = {name: with_integration_error(sample) for name, sample in samples.items()}
    tests = []
    comparison = {"setup": args.setup, "cross_section_nb": {name: list(value) for name, value in sigma.items()}}

    # Bethe-Heitler: integrated, shape, phi
    bh_ratio = ratio(sigma["epic_bh"], sigma["milou_bh"])
    tests.append(make_test(args.setup, "bh_cross_section", "Bethe-Heitler cross section, EpIC / MILOU",
                           "Fiducial Bethe-Heitler cross section of EpIC over MILOU's", *bh_ratio,
                           1 - BH_TOLERANCE, 1 + BH_TOLERANCE, "ratio"))
    shape_rows, shape_worst, shape_ok = [], (0.0, 0.0, None, None), True
    for name, xlabel, _, _ in VARIABLES:
        a, b = samples["epic_bh"][0][name], samples["milou_bh"][0][name]
        worst, error, where, ok = shape_deviation(a, b, b.coarse(N_COARSE))
        shape_rows.append((xlabel, worst, error, where, ok))
        shape_ok &= ok
        if worst > shape_worst[0]:
            shape_worst = (worst, error, where, xlabel)
    shape_test = make_test(args.setup, "bh_shape", "Bethe-Heitler against Q², x, y, |t|: largest |EpIC / MILOU − 1|",
                           f"Largest deviation from 1 of the Bethe-Heitler ratio in {N_COARSE} bins of each of Q2, x, y and |t|",
                           shape_worst[0], shape_worst[1], 0.0, BH_SHAPE_TOLERANCE, "deviation")
    shape_test["result"] = "pass" if shape_ok else "fail"
    shape_test["verdict"] = "in range" if shape_ok else "above range"
    tests.append(shape_test)

    a, b = samples["epic_bh"][0]["phi"], samples["milou_bh"][0]["phi"]
    phi_groups = [(float(a.lo[i]), float(a.hi[i]), np.array([i])) for i in range(len(a.lo))]
    phi_worst, phi_error, phi_where, phi_ok = shape_deviation(a, b, phi_groups)
    phi_test = make_test(args.setup, "bh_phi", "Bethe-Heitler against φ: largest |EpIC / MILOU − 1|",
                         "Largest deviation from 1 of the Bethe-Heitler ratio in the bins of phi",
                         phi_worst, phi_error, 0.0, BH_SHAPE_TOLERANCE, "deviation")
    phi_test["result"] = "pass" if phi_ok else "fail"
    phi_test["verdict"] = "in range" if phi_ok else "above range"
    tests.append(phi_test)
    modulation = {}
    for generator in GENERATORS:
        h = samples[f"{generator}_bh"][0]["phi"]
        modulation[generator] = float(np.max(h.value) / np.min(h.value)) if np.min(h.value) > 0 else float("nan")

    # DVCS and the sum
    dvcs_ratio = ratio(sigma["epic_dvcs"], sigma["milou_dvcs"])
    tests.append(make_test(args.setup, "dvcs_cross_section", "DVCS cross section, EpIC / MILOU",
                           "Fiducial DVCS cross section of EpIC over MILOU's", *dvcs_ratio, *RATIO_BAND, "ratio"))
    all_ratio = ratio(sigma["epic_all"], sigma["milou_all"])
    tests.append(make_test(args.setup, "sum_cross_section", "Sum of the processes, EpIC / MILOU",
                           "Fiducial cross section of Bethe-Heitler, DVCS and interference of EpIC over MILOU's",
                           *all_ratio, *RATIO_BAND, "ratio"))
    slopes = {generator: slope(samples[f"{generator}_dvcs"][0]["t"]) for generator in GENERATORS}
    slope_ratio = ratio(slopes["epic"], slopes["milou"])
    tests.append(make_test(args.setup, "dvcs_t_slope", "DVCS t slope, EpIC / MILOU",
                           "Exponential slope of the DVCS cross section in |t| of EpIC over MILOU's",
                           *slope_ratio, *SLOPE_BAND, "ratio"))
    slopes_x = {generator: [slope(samples[f"{generator}_dvcs"][0][f"t_x{i}"]) for i in range(3)] for generator in GENERATORS}

    # each generator on its own
    sum_rows = {}
    for generator in GENERATORS:
        total, bh, dvcs = (sigma[f"{generator}_{p}"] for p in ("all", "bh", "dvcs"))
        rest = total[0] - bh[0] - dvcs[0]
        rest_error = math.sqrt(total[1] ** 2 + bh[1] ** 2 + dvcs[1] ** 2)
        value, error = rest / total[0], rest_error / total[0]
        sum_rows[generator] = (value, error)
        tests.append(make_test(args.setup, f"{generator}_process_sum",
                               f"{LABEL[generator]}: (sum − Bethe-Heitler − DVCS) / sum",
                               f"Interference integrated over phi, as part of the sum of the processes, in {LABEL[generator]}",
                               value, error, -SUM_TOLERANCE, SUM_TOLERANCE, "fraction"))
    quality = {}
    for generator in GENERATORS:
        unbalanced = max(samples[f"{generator}_{p}"][0]["unbalanced"][0] / samples[f"{generator}_{p}"][0]["sigma_fiducial"][0]
                         for p in PROCESSES)
        fiducial = min(samples[f"{generator}_{p}"][0]["sigma_fiducial"][0] / samples[f"{generator}_{p}"][0]["events"][0]
                       for p in PROCESSES)
        skipped = sum(samples[f"{generator}_{p}"][1].get("events_skipped", 0) for p in PROCESSES)
        quality[generator] = {"unbalanced": unbalanced, "fiducial": fiducial, "skipped": skipped}
        tests.append(make_test(args.setup, f"{generator}_momentum", f"{LABEL[generator]}: four-momentum conservation",
                               "Largest part of a sample's fiducial cross section with |sum(in) - sum(out)| > 1e-4 sqrt(s)",
                               unbalanced, 0.0, 0.0, UNBALANCED_MAX, "fraction"))
        tests.append(make_test(args.setup, f"{generator}_fiducial", f"{LABEL[generator]}: generated events in the fiducial range",
                               "Smallest part of a sample's generated cross section that the analysis finds inside the range it was generated in",
                               fiducial, 0.0, FIDUCIAL_MIN, 1.0, "fraction"))

    comparison.update({
        "bh_ratio": list(bh_ratio), "dvcs_ratio": list(dvcs_ratio), "sum_ratio": list(all_ratio),
        "t_slope": {g: list(v) for g, v in slopes.items()}, "t_slope_ratio": list(slope_ratio),
        "t_slope_x": {g: [list(v) for v in values] for g, values in slopes_x.items()},
        "process_sum": {g: list(v) for g, v in sum_rows.items()},
        "bh_phi_max_over_min": modulation, "quality": quality,
        "generated": {name: sample[1] for name, sample in samples.items()},
    })

    q2, y, x, t = setup["q2"], setup["y"], setup["x"], setup["t"]
    title = (f"e p → e′ p′ γ, {setup['ebeam']}×{setup['hbeam']} GeV, {q2[0]:g} < Q² < {q2[1]:g} GeV², "
             f"{y[0]:g} < y < {y[1]:g}, {t[0]:g} < |t| < {t[1]:g} GeV²")
    figure_cross_sections(samples, title, results / "cross_sections.png")
    figure_phi(samples, title, results / "phi.png")

    n_pass = sum(test["result"] == "pass" for test in tests)
    md = [f"# Exclusive photon electroproduction, {args.setup}: EpIC vs MILOU", "",
          f"{setup['lepton']} p at {setup['ebeam']}×{setup['hbeam']} GeV; fiducial range {q2[0]:g} < Q² < {q2[1]:g} GeV², "
          f"{y[0]:g} < y < {y[1]:g}, {x[0]:g} < x_B < {x[1]:g}, {t[0]:g} < |t| < {t[1]:g} GeV², all φ; "
          "no radiative corrections. Cross sections from the Rivet analysis MC_EIC_DVCS; errors are statistical, "
          "with the error of each generator's integral added for the integrated cross sections.", "",
          f"**{n_pass} of {len(tests)} checks pass.**", "",
          "| check | value | range | result |", "|---|---|---|---|"]
    for test in tests:
        md.append(f"| {test['title']} | {fmt(test['value'], test['error'] if test['error'] > 0 else None)} | "
                  f"{test['target']} | {'pass' if test['result'] == 'pass' else '**' + test['verdict'] + '**'} |")
    md += ["", "## Fiducial cross sections", "",
           "| process | EpIC [nb] | MILOU [nb] | EpIC / MILOU |", "|---|---|---|---|"]
    for process, r in zip(PROCESSES, (bh_ratio, dvcs_ratio, all_ratio)):
        md.append(f"| {PROCESS_LABEL[process]} | {fmt(*sigma[f'epic_{process}'], 4)} | {fmt(*sigma[f'milou_{process}'], 4)} | {fmt(*r, 4)} |")
    md.append("| sum − Bethe-Heitler − DVCS, over the sum | " + " | ".join(fmt(*sum_rows[g]) for g in GENERATORS) + " | |")
    md += ["", "![cross sections](cross_sections.png)", "",
           "Rows: Bethe-Heitler, DVCS, sum of the processes, and the ratio EpIC / MILOU of each "
           f"(bins with a statistical error below {MIN_RELATIVE_ERROR:.0%}).", "",
           "## Bethe-Heitler in bins", "",
           f"Largest |EpIC / MILOU − 1| over {N_COARSE} bins of about equal cross section per variable:", "",
           "| variable | largest deviation | in | within range |", "|---|---|---|---|"]
    for xlabel, worst, error, where, ok in shape_rows:
        md.append(f"| {xlabel} | {fmt(worst, error)} | {where[0]:.3g} – {where[1]:.3g} | {'yes' if ok else '**no**'} |"
                  if where else f"| {xlabel} | n/a | | |")
    md += ["", "## Azimuth", "", "![phi](phi.png)", "",
           "φ is the angle between the lepton plane and the plane of the virtual and the real photon "
           "(Trento convention). Largest over smallest bin of the Bethe-Heitler dσ/dφ: "
           + ", ".join(f"{LABEL[g]} {fmt(modulation[g])}" for g in GENERATORS) + ".", "",
           "## DVCS t slope", "",
           "Slope b of dσ/d|t| ∝ exp(−b |t|), fitted to the DVCS samples "
           f"(bins with a statistical error below {MIN_RELATIVE_ERROR:.0%}, without the first filled bin):", "",
           "| range | EpIC b [GeV⁻²] | MILOU b [GeV⁻²] |", "|---|---|---|",
           f"| fiducial | {fmt(*slopes['epic'])} | {fmt(*slopes['milou'])} |"]
    x_ranges = [f"x_B < 10⁻³", "10⁻³ < x_B < 10⁻²", "x_B > 10⁻²"]
    for i, label in enumerate(x_ranges):
        md.append(f"| {label} | {fmt(*slopes_x['epic'][i])} | {fmt(*slopes_x['milou'][i])} |")
    md += ["", "## Samples", "",
           "| sample | generator's cross section [nb] | events | skipped | in fiducial range | unbalanced |",
           "|---|---|---|---|---|---|"]
    for name, (objects, info) in samples.items():
        md.append(f"| {name} | {fmt(info['cross_section_nb'], info['cross_section_error_nb'], 5)} | {info['events']} | "
                  f"{info.get('events_skipped', 0)} | {objects['sigma_fiducial'][0] / objects['events'][0]:.4f} | "
                  f"{objects['unbalanced'][0] / objects['sigma_fiducial'][0]:.2g} |")
    md += ["", "Every histogram of the analysis, the six samples overlaid: [plots/index.html](plots/index.html).", ""]

    (results / "report.md").write_text("\n".join(md), encoding="utf-8")
    (results / "tests.json").write_text(json.dumps({"tests": tests}, indent=1))
    (results / "comparison.json").write_text(json.dumps(finite(comparison), indent=1))
    print("\n".join(md[:8 + len(tests)]))


if __name__ == "__main__":
    main()
