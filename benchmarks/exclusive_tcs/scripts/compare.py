#!/usr/bin/env python3
"""One setup: e p -> e' p' l+ l- of EpIC against lAger and the reference Bethe-Heitler calculation.

Reads the YODA files the Rivet analysis MC_EIC_TCS wrote for the seven samples of the setup
(epic_{bh,tcs,all,angles}.yoda, reference_{bh,massless}.yoda, lager_bh.yoda, cross sections in nb) and each sample's
cross section as its generator integrated it ({sample}.json), and compares
  * EpIC's Bethe-Heitler cross section to the reference without lepton mass (the same physics:
    integrated, against Q'2, |t|, y, Q2, theta and phi) and with it (what EpIC leaves out);
  * lAger's Bethe-Heitler cross section (e+ e- pairs) to the reference without lepton mass in the same way;
  * the event records: the angles of the leptons against the range EpIC was asked for, and the
    azimuth between the electron's scattering plane and the hadron plane;
  * the sum of the processes against Bethe-Heitler plus TCS, and the mean of cos(phi), which is the
    interference of the two;
  * four-momentum conservation and the part of the generated events inside the fiducial range.

Writes report.md, tests.json (common_bench test format), comparison.json, cross_sections.png and
angles.png to --results.
  compare.py --setups benchmarks/exclusive_tcs/setups.yml --setup ep_10x100_mumu \
             --results results/exclusive_tcs/ep_10x100_mumu --phi-window 0.5 1.5
"""
import argparse
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402
import yoda  # noqa: E402

# --- the checks
FORMULA_MAX = 1e-4              # reference calculation against the formula EpIC uses, and its gauge invariance
BH_TOLERANCE = 0.03             # Bethe-Heitler cross section, EpIC / reference, against 1
BH_SHAPE_TOLERANCE = 0.10       # the same in coarse bins of each variable
SUM_TOLERANCE = 0.05            # |sum - BH - TCS| / sum
COS_PHI_MAX = 0.01              # |<cos phi>| of a Bethe-Heitler sample
ANGLES_MIN = 0.99               # part of EpIC's events at the lepton angles it was asked for
UNBALANCED_MAX = 1e-3           # part of the fiducial cross section violating four-momentum conservation
FIDUCIAL_MIN = 0.99             # part of the generated cross section inside the fiducial range
N_SIGMA = 2.0                   # a check passes when its range is reached within this many standard errors
N_COARSE = 5                    # coarse bins per variable of the shape checks
MIN_RELATIVE_ERROR = 0.2        # bins with a larger statistical error stay out of the ratio panels

LABEL = {"epic_bh": "EpIC, Bethe-Heitler", "epic_tcs": "EpIC, TCS", "epic_all": "EpIC, sum of the processes",
         "epic_angles": "EpIC, Bethe-Heitler, window of the lepton angles",
         "reference_bh": "reference, Bethe-Heitler", "reference_massless": "reference, Bethe-Heitler, massless leptons",
         "lager_bh": "lAger, Bethe-Heitler, e⁺e⁻"}
FULL_RANGE = ("epic_bh", "epic_tcs", "epic_all", "reference_bh", "reference_massless", "lager_bh")
VARIABLES = [  # histogram, axis label, quantity of the cross section, unit, logarithmic x
    ("Mll2", "Q′² [GeV²]", "Q′²", "nb/GeV²", True),
    ("t_log", "|t| [GeV²]", "|t|", "nb/GeV²", True),
    ("y", "y", "y", "nb", False),
    ("logQ2", "log₁₀(Q²/GeV²)", "log₁₀Q²", "nb", False),
]
ANGLES = [("theta", "θ [rad]", "θ", "nb/rad", False), ("phi", "φ [rad]", "φ", "nb/rad", False)]

COLOR = {"epic": "#2a78d6", "reference": "#eb6834", "lager": "#1baf7a"}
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

    def coarse(self, n):
        """n groups of adjacent filled bins with about equal content: (low, high, indices)."""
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
        if path.startswith("/RAW") or "/MC_EIC_TCS" not in path:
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
    generator's integral added in quadrature, unless the integral is a count of the same events (lAger)."""
    objects, info = sample
    value, error = objects["sigma_fiducial"]
    if info.get("integral_from_events"):
        return value, error
    relative = info["cross_section_error_nb"] / info["cross_section_nb"]
    return value, math.hypot(error, value * relative)


def mean_cos_phi(sample):
    """Mean of cos(phi) over the fiducial events, with its statistical error."""
    objects, info = sample
    sigma = objects["sigma_fiducial"][0]
    if sigma <= 0:
        return float("nan"), float("nan")
    mean = objects["sum_cos_phi"][0] / sigma
    mean_square = objects["sum_cos_phi_squared"][0] / sigma
    n = info["events"] * sigma / objects["events"][0]
    return mean, math.sqrt(max(mean_square - mean**2, 0.0) / n)


def in_band(value, error, low, high):
    """pass when [low, high] is reached within N_SIGMA errors."""
    if not math.isfinite(value):
        return False
    error = error if math.isfinite(error) else 0.0
    return value + N_SIGMA * error >= low and value - N_SIGMA * error <= high


def make_test(setup, name, title, description, value, error, low, high, quantity, passed=None):
    if passed is None:
        passed = in_band(value, error, low, high)
    if not math.isfinite(value):
        verdict = "not available"
    elif passed:
        verdict = "in range"
    else:
        verdict = "below range" if value < low else "above range"
    return {
        "name": f"exclusive_tcs_{setup}_{name}", "title": title, "description": description,
        "quantity": quantity, "target": f"{low:g} to {high:g}", "value": value if math.isfinite(value) else -1.0,
        "error": error if math.isfinite(error) else -1.0, "verdict": verdict,
        "weight": 1.0, "result": "pass" if passed else "fail",
    }


def shape_deviation(a, b, groups_of):
    """Largest |a/b - 1| over groups of bins of two histograms, its error, the group it occurs in,
    and whether every group is within BH_SHAPE_TOLERANCE of 1 within N_SIGMA errors."""
    worst, worst_error, worst_range, all_within = 0.0, 0.0, None, True
    for low, high, indices in groups_of:
        r, dr = ratio(a.sum_over(indices), b.sum_over(indices))
        if not math.isfinite(r):
            r, dr = (0.0, 0.0) if b.sum_over(indices)[0] > 0 else (float("nan"), 0.0)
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


def ratio_points(ax, a, b, logx, **kwargs):
    use = (a.value > 0) & (b.value > 0) & (a.error < MIN_RELATIVE_ERROR * a.value) & (b.error < MIN_RELATIVE_ERROR * b.value)
    r = a.value[use] / b.value[use]
    dr = r * np.hypot(a.error[use] / a.value[use], b.error[use] / b.value[use])
    x = np.sqrt(a.lo[use] * a.hi[use]) if logx else a.mid[use]
    ax.errorbar(x, r, yerr=dr, markersize=4, linewidth=0.8, **kwargs)


def figure_cross_sections(samples, title, path):
    columns = VARIABLES
    fig, axes = plt.subplots(2, len(columns), figsize=(3.6 * len(columns), 5.6), sharex="col",
                             gridspec_kw={"height_ratios": [2, 1.2]})
    for column, (name, xlabel, quantity, unit, logx) in enumerate(columns):
        ax = axes[0, column]
        style(ax)
        steps(ax, samples["reference_massless"][0][name], color=COLOR["reference"], linewidth=2,
              label="reference, Bethe-Heitler (massless)")
        steps(ax, samples["epic_bh"][0][name], color=COLOR["epic"], linewidth=2, label="EpIC, Bethe-Heitler")
        steps(ax, samples["epic_tcs"][0][name], color=COLOR["epic"], linewidth=1.2, linestyle=(0, (4, 2)), label="EpIC, TCS")
        steps(ax, samples["lager_bh"][0][name], color=COLOR["lager"], linewidth=1.2, linestyle=(0, (1, 1)),
              label="lAger, Bethe-Heitler (e⁺e⁻)")
        ax.set_yscale("log")
        if logx:
            ax.set_xscale("log")
        reference = samples["reference_massless"][0][name]
        filled = np.nonzero(reference.value > 0)[0]
        if len(filled):
            low, high = reference.lo[filled[0]], reference.hi[filled[-1]]
            ax.set_xlim((low / 1.15, high * 1.15) if logx else (low - 0.03 * (high - low), high + 0.03 * (high - low)))
        ax.set_ylabel(f"dσ/d{quantity} [{unit}]", fontsize=8, color=INK2)
        if column == 0:
            ax.legend(frameon=False, fontsize=7, labelcolor=INK)
        ax = axes[1, column]
        style(ax)
        ratio_points(ax, samples["epic_bh"][0][name], samples["reference_massless"][0][name], logx, fmt="o",
                     color=INK, label="EpIC / reference (massless)")
        ratio_points(ax, samples["lager_bh"][0][name], samples["reference_massless"][0][name], logx, fmt="^",
                     color=COLOR["lager"], label="lAger / reference (massless)")
        ratio_points(ax, samples["reference_bh"][0][name], samples["reference_massless"][0][name], logx, fmt="s",
                     color=INK2, markerfacecolor="none", label="reference with lepton mass / massless")
        ax.axhline(1.0, color=INK2, linewidth=0.8)
        ax.set_ylim(0.8, 1.2)
        ax.set_ylabel("ratio, Bethe-Heitler", fontsize=8, color=INK2)
        ax.set_xlabel(xlabel, fontsize=9, color=INK)
        if column == 0:
            ax.legend(frameon=False, fontsize=7, labelcolor=INK, loc="lower left")
    fig.suptitle(title, fontsize=10, color=INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(path, dpi=150)
    plt.close(fig)


def figure_angles(samples, title, path):
    fig, axes = plt.subplots(1, 4, figsize=(15.2, 3.5))
    panels = [("theta", "θ of the l⁻ [rad]", "Bethe-Heitler", ("reference_massless", "epic_bh", "lager_bh")),
              ("phi", "φ of the l⁻ [rad]", "Bethe-Heitler", ("reference_massless", "epic_bh", "lager_bh")),
              ("phi_eh", "azimuth of p′ from the electron plane [rad]", "Bethe-Heitler", ("reference_massless", "epic_bh", "lager_bh")),
              ("phi_forward", "φ of the l⁻ [rad], θ < π/2", "EpIC: sum of the processes and Bethe-Heitler", ("epic_all", "epic_bh"))]
    for ax, (name, xlabel, heading, pair) in zip(axes, panels):
        style(ax)
        for sample in pair:
            generator = sample.split("_")[0]
            dashed = sample in ("epic_all", "lager_bh")
            steps(ax, samples[sample][0][name], color=COLOR[generator], linewidth=1.2 if dashed else 2,
                  linestyle=(0, (4, 2)) if dashed else "-",
                  label={"reference_massless": "reference (massless)", "epic_bh": "EpIC, Bethe-Heitler",
                         "epic_all": "EpIC, sum of the processes", "lager_bh": "lAger, Bethe-Heitler (e⁺e⁻)"}[sample])
        ax.set_ylim(bottom=0)
        ax.set_xlabel(xlabel, fontsize=9, color=INK)
        ax.set_ylabel("dσ/dangle [nb/rad]", fontsize=8, color=INK2)
        ax.set_title(heading, fontsize=9, color=INK, loc="left")
        ax.legend(frameon=False, fontsize=7, labelcolor=INK)
    fig.suptitle(title, fontsize=10, color=INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.93))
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
    parser.add_argument("--phi-window", type=float, nargs=2, required=True, help="range of phi of the sample epic_angles")
    args = parser.parse_args()
    setup = yaml.safe_load(Path(args.setups).read_text(encoding="utf-8"))[args.setup]
    results = Path(args.results)
    samples = {name: read_sample(results, name) for name in LABEL}
    sigma = {name: with_integration_error(sample) for name, sample in samples.items()}
    pair = {"e": "e⁺e⁻", "mu": "μ⁺μ⁻", "tau": "τ⁺τ⁻"}[setup["lepton"]]
    tests = []

    # the reference calculation itself
    reference_info = samples["reference_bh"][1]
    closure = max(reference_info["formula_closure"], reference_info["gauge_violation"])
    tests.append(make_test(args.setup, "reference_formula", "Reference: |numerical / formula − 1|, and gauge invariance",
                           "Largest deviation of the reference cross section without lepton mass from the formula of "
                           "Berger, Diehl and Pire at 2000 points of the range, and largest |M|^2 with the photon's "
                           "polarisation replaced by its momentum, over |M|^2", closure, 0.0, 0.0, FORMULA_MAX, "deviation"))

    # Bethe-Heitler: integrated, without and with the lepton mass
    formula_ratio = ratio(sigma["epic_bh"], sigma["reference_massless"])
    tests.append(make_test(args.setup, "bh_formula", "Bethe-Heitler, EpIC / reference without lepton mass",
                           "Fiducial Bethe-Heitler cross section of EpIC over the reference calculation with massless "
                           "leptons, which is the cross section EpIC implements", *formula_ratio,
                           1 - BH_TOLERANCE, 1 + BH_TOLERANCE, "ratio"))
    mass_ratio = ratio(sigma["epic_bh"], sigma["reference_bh"])
    tests.append(make_test(args.setup, "bh_cross_section", "Bethe-Heitler, EpIC / reference",
                           "Fiducial Bethe-Heitler cross section of EpIC over the reference calculation with the "
                           "lepton mass", *mass_ratio, 1 - BH_TOLERANCE, 1 + BH_TOLERANCE, "ratio"))
    mass_effect = ratio(sigma["reference_bh"], sigma["reference_massless"])

    lager_ratio = ratio(sigma["lager_bh"], sigma["reference_massless"])
    tests.append(make_test(args.setup, "lager_bh_cross_section", "Bethe-Heitler, lAger / reference without lepton mass",
                           "Fiducial Bethe-Heitler cross section of lAger (e+ e- pairs, whose mass is negligible) over "
                           "the reference calculation with massless leptons", *lager_ratio,
                           1 - BH_TOLERANCE, 1 + BH_TOLERANCE, "ratio"))
    epic_lager_ratio = ratio(sigma["epic_bh"], sigma["lager_bh"])

    # Bethe-Heitler in bins, and the azimuth of the proton from the electron plane in the event records
    shape_rows, planes = {}, {}
    for sample, label, prefix in (("epic_bh", "EpIC", ""), ("lager_bh", "lAger", "lager_")):
        rows, shape_worst, shape_ok = [], (0.0, 0.0), True
        for name, xlabel, _, _, _ in VARIABLES + ANGLES:
            a, b = samples[sample][0][name], samples["reference_massless"][0][name]
            worst, error, where, ok = shape_deviation(a, b, b.coarse(N_COARSE))
            rows.append((xlabel, worst, error, where, ok))
            shape_ok &= ok
            if worst > shape_worst[0]:
                shape_worst = (worst, error)
        shape_rows[label] = rows
        tests.append(make_test(args.setup, f"{prefix}bh_shape",
                               f"Bethe-Heitler against Q′², |t|, y, Q², θ, φ: largest |{label} / reference − 1|",
                               f"Largest deviation from 1 of {label} over the massless reference in {N_COARSE} bins of each "
                               "of Q'2, |t|, y, Q2, theta and phi", *shape_worst, 0.0, BH_SHAPE_TOLERANCE,
                               "deviation", passed=shape_ok))
        a, b = samples[sample][0]["phi_eh"], samples["reference_massless"][0]["phi_eh"]
        planes[label] = plane = shape_deviation(a, b, [(float(b.lo[i]), float(b.hi[i]), np.array([i])) for i in range(len(b.lo))])
        tests.append(make_test(args.setup, f"{prefix}bh_electron_plane",
                               f"Azimuth of the proton from the electron plane: largest |{label} / reference − 1|",
                               f"Largest deviation from 1 of {label} over the reference in the bins of the azimuth of the "
                               "scattered proton about the photon, counted from the electron's scattering plane",
                               plane[0], plane[1], 0.0, BH_SHAPE_TOLERANCE, "deviation", passed=plane[3]))
    plane = planes["EpIC"]

    # event records: the lepton angles EpIC was asked for
    angles_objects = samples["epic_angles"][0]
    in_window = angles_objects["sigma_fiducial"][0] / angles_objects["events"][0]
    tests.append(make_test(args.setup, "epic_lepton_angles", "EpIC: events at the lepton angles asked for",
                           "Part of EpIC's events, generated with theta below pi/2 and phi in a window, whose l- is "
                           "found there (theta: angle of the l+ to the scattered proton, as PARTONS defines it)",
                           in_window, 0.0, ANGLES_MIN, 1.0, "fraction"))

    # the processes
    total, bh, tcs = sigma["epic_all"], sigma["epic_bh"], sigma["epic_tcs"]
    rest = (total[0] - bh[0] - tcs[0]) / total[0]
    rest_error = math.sqrt(total[1] ** 2 + bh[1] ** 2 + tcs[1] ** 2) / total[0]
    tests.append(make_test(args.setup, "epic_process_sum", "EpIC: (sum − Bethe-Heitler − TCS) / sum",
                           "Interference integrated over the angles, as part of the sum of the processes",
                           rest, rest_error, -SUM_TOLERANCE, SUM_TOLERANCE, "fraction"))
    cos_phi = {name: mean_cos_phi(samples[name]) for name in FULL_RANGE}
    for name, label in (("epic_bh", "EpIC"), ("lager_bh", "lAger"), ("reference_bh", "Reference")):
        tests.append(make_test(args.setup, f"{name.split('_')[0]}_charge_symmetry", f"{label}: mean cos φ of Bethe-Heitler",
                               "Mean of cos(phi) over the Bethe-Heitler events, which the symmetry of the process "
                               "under the exchange of l+ and l- makes vanish"
                               + (", up to the interference with the J/psi amplitude lAger adds" if name == "lager_bh" else ""),
                               *cos_phi[name], -COS_PHI_MAX, COS_PHI_MAX,
                               "mean"))

    quality = {}
    for generator, names in (("epic", ("epic_bh", "epic_tcs", "epic_all")), ("lager", ("lager_bh",)),
                             ("reference", ("reference_bh", "reference_massless"))):
        label = {"epic": "EpIC", "lager": "lAger", "reference": "Reference"}[generator]
        unbalanced = max(samples[n][0]["unbalanced"][0] / samples[n][0]["sigma_fiducial"][0] for n in names)
        fiducial = min(samples[n][0]["sigma_fiducial"][0] / samples[n][0]["events"][0] for n in names)
        quality[generator] = {"unbalanced": unbalanced, "fiducial": fiducial}
        tests.append(make_test(args.setup, f"{generator}_momentum", f"{label}: four-momentum conservation",
                               "Largest part of a sample's fiducial cross section with |sum(in) - sum(out)| > 1e-4 sqrt(s)",
                               unbalanced, 0.0, 0.0, UNBALANCED_MAX, "fraction"))
        if generator == "lager":   # samples a larger range than the fiducial one
            continue
        tests.append(make_test(args.setup, f"{generator}_fiducial", f"{label}: generated events in the fiducial range",
                               "Smallest part of a sample's generated cross section that the analysis finds inside "
                               "the range it was generated in", fiducial, 0.0, FIDUCIAL_MIN, 1.0, "fraction"))

    tcs_over_bh = ratio(sigma["epic_tcs"], sigma["epic_bh"])
    comparison = {
        "setup": args.setup, "cross_section_nb": {name: list(value) for name, value in sigma.items()},
        "bh_epic_over_massless_reference": list(formula_ratio), "bh_epic_over_reference": list(mass_ratio),
        "bh_lager_over_massless_reference": list(lager_ratio), "bh_epic_over_lager": list(epic_lager_ratio),
        "bh_lepton_mass_effect": list(mass_effect), "tcs_over_bh": list(tcs_over_bh),
        "process_sum": [rest, rest_error], "mean_cos_phi": {name: list(value) for name, value in cos_phi.items()},
        "lepton_angles_in_window": in_window, "electron_plane_deviation": {label: list(value[:2]) for label, value in planes.items()},
        "reference": {key: reference_info[key] for key in ("formula_closure", "gauge_violation", "formula_points")},
        "quality": quality, "generated": {name: sample[1] for name, sample in samples.items()},
    }

    y, q2, t, mll2, theta = (setup[key] for key in ("y", "q2", "t", "mll2", "theta"))
    title = (f"e p → e′ p′ {pair}, {setup['ebeam']}×{setup['hbeam']} GeV, {mll2[0]:g} < Q′² < {mll2[1]:g} GeV², "
             f"{t[0]:g} < |t| < {t[1]:g} GeV², {y[0]:g} < y < {y[1]:g}, Q² < {q2[1]:g} GeV², "
             f"{theta[0]:.3f} < θ < {theta[1]:.3f}")
    figure_cross_sections(samples, title, results / "cross_sections.png")
    figure_angles(samples, title, results / "angles.png")

    n_pass = sum(test["result"] == "pass" for test in tests)
    window = f"{theta[0]:.3f} < θ < {math.pi / 2:.3f}, {args.phi_window[0]:g} < φ < {args.phi_window[1]:g}"
    md = [f"# Exclusive lepton pairs, {args.setup}: EpIC vs lAger and reference", "",
          f"e p → e′ p′ {pair} at {setup['ebeam']}×{setup['hbeam']} GeV; fiducial range {mll2[0]:g} < Q′² < {mll2[1]:g} GeV², "
          f"{t[0]:g} < |t| < {t[1]:g} GeV², {y[0]:g} < y < {y[1]:g}, {q2[0]:g} < Q² < {q2[1]:g} GeV², "
          f"{theta[0]:.3f} < θ < {theta[1]:.3f}, all φ; no radiative corrections. Cross sections from the Rivet "
          "analysis MC_EIC_TCS; errors are statistical, with the error of each generator's integral added for the "
          "integrated cross sections.", "",
          f"**{n_pass} of {len(tests)} checks pass.**", "",
          "| check | value | range | result |", "|---|---|---|---|"]
    for test in tests:
        md.append(f"| {test['title']} | {fmt(test['value'], test['error'] if test['error'] > 0 else None)} | "
                  f"{test['target']} | {'pass' if test['result'] == 'pass' else '**' + test['verdict'] + '**'} |")
    md += ["", "## Fiducial cross sections", "", "| sample | cross section [nb] | mean cos φ |", "|---|---|---|"]
    for name in FULL_RANGE:
        md.append(f"| {LABEL[name]} | {fmt(*sigma[name], 4)} | {fmt(*cos_phi[name])} |")
    md += ["", "| ratio | value |", "|---|---|",
           f"| Bethe-Heitler, EpIC / reference without lepton mass | {fmt(*formula_ratio, 4)} |",
           f"| Bethe-Heitler, EpIC / reference | {fmt(*mass_ratio, 4)} |",
           f"| Bethe-Heitler, lAger / reference without lepton mass | {fmt(*lager_ratio, 4)} |",
           f"| Bethe-Heitler, EpIC / lAger | {fmt(*epic_lager_ratio, 4)} |",
           f"| Bethe-Heitler, reference with / without lepton mass | {fmt(*mass_effect, 4)} |",
           f"| EpIC, TCS / Bethe-Heitler | {fmt(*tcs_over_bh)} |",
           f"| EpIC, (sum − Bethe-Heitler − TCS) / sum | {fmt(rest, rest_error)} |",
           "", "![cross sections](cross_sections.png)", "",
           "Upper row: EpIC's Bethe-Heitler and TCS, lAger and the reference. Lower row: Bethe-Heitler of EpIC and lAger over the "
           "massless reference, and the effect of the lepton mass in the reference "
           f"(bins with a statistical error below {MIN_RELATIVE_ERROR:.0%}).", "",
           "## Bethe-Heitler in bins", "",
           f"Largest |generator / reference without lepton mass − 1| over {N_COARSE} bins of about equal cross section per variable:", "",
           "| generator | variable | largest deviation | in | within range |", "|---|---|---|---|---|"]
    for label, rows in shape_rows.items():
        for xlabel, worst, error, where, ok in rows:
            md.append(f"| {label} | {xlabel} | {fmt(worst, error)} | {where[0]:.3g} – {where[1]:.3g} | {'yes' if ok else '**no**'} |"
                      if where else f"| {label} | {xlabel} | n/a | | |")
    md += ["", "## Angles", "", "![angles](angles.png)", "",
           "θ, φ: angles of the l⁻ in the pair's rest frame, z axis opposite to the scattered proton, x axis along "
           "the transverse momentum of the incoming proton (Berger, Diehl, Pire; PARTONS: θ is the angle between "
           "the l⁺ and the scattered proton).", "",
           f"- EpIC's sample generated in {window} has {in_window:.4f} of its events there.",
           f"- Azimuth of the scattered proton from the electron's scattering plane: largest |EpIC / reference − 1| "
           f"over its bins is {fmt(plane[0], plane[1])}; for lAger {fmt(*planes['lAger'][:2])}.",
           f"- Mean cos φ, which is the interference of TCS and Bethe-Heitler: {fmt(*cos_phi['epic_all'])} in EpIC's "
           f"sum of the processes, {fmt(*cos_phi['epic_bh'])} in its Bethe-Heitler.", "",
           "## Samples", "",
           "| sample | generator's cross section [nb] | events | in its range | unbalanced |", "|---|---|---|---|---|"]
    for name, (objects, info) in samples.items():
        md.append(f"| {name} | {fmt(info['cross_section_nb'], info['cross_section_error_nb'], 5)} | {info['events']} | "
                  f"{objects['sigma_fiducial'][0] / objects['events'][0]:.4f} | "
                  + (f"{objects['unbalanced'][0] / objects['sigma_fiducial'][0]:.2g} |" if objects['sigma_fiducial'][0] > 0 else "n/a |"))
    lager_info = samples["lager_bh"][1]
    md += ["", "lAger samples all lepton angles and |t| up to 4 GeV², so only part of its events are in the fiducial range, "
           "and its cross section outside that range is not a prediction: its accept-reject maximum, "
           f"{lager_info['max_cross_section']:.3g} nb/GeV⁴, holds in the fiducial range only, where "
           f"{lager_info['truncated_fraction']:.1e} of the cross section lies above it and is lost.",
           "", f"Reference: {reference_info['points']} points, unweighting efficiency "
           f"{reference_info['unweighting_efficiency']:.3f}; against the formula at {reference_info['formula_points']} "
           f"points: largest deviation {reference_info['formula_closure']:.1e}, gauge invariance {reference_info['gauge_violation']:.1e}.",
           "", "Every histogram of the analysis, the samples overlaid: [plots/index.html](plots/index.html).", ""]

    (results / "report.md").write_text("\n".join(md), encoding="utf-8")
    (results / "tests.json").write_text(json.dumps({"tests": tests}, indent=1))
    (results / "comparison.json").write_text(json.dumps(finite(comparison), indent=1))
    print("\n".join(md[:8 + len(tests)]))


if __name__ == "__main__":
    main()
