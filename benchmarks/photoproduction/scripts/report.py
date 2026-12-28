#!/usr/bin/env python3
"""Per-setup report of the photoproduction benchmark: figures, tests.json and report.md.

  report.py --setups setups.yml --generators-file generators.yml --generators pythia6 pythia8 \
            --setup hera_820 --input sim_output/photoproduction/hera_820 --output results/photoproduction/hera_820

Reads <input>/<generator>_<sample>.yoda and .json of every generator and sample of the setup. A generator
that is a variant of another one (generators.yml) shares the samples of the processes it does not change;
it is drawn and tested only where its own samples enter.
"""

import argparse
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import yaml
from matplotlib.ticker import MaxNLocator, NullFormatter

import reference
from histograms import CHI2_MAX, REL_TOL, Hist, Samples, compare, reference_data
from run_sample import resolve

# Color, line style and marker of a generator, by its position in generators.yml
GENERATOR_STYLES = [
    ("#257de0", "-", "s"),
    ("#f47230", (0, (5, 1.5)), "^"),
    ("#00b894", (0, (3, 1, 1, 1)), "D"),
    ("#f2a600", (0, (1, 1)), "v"),
    ("#ee7fac", (0, (7, 2)), "P"),
]
CLASSES = ("resolved", "elastic", "diffractive", "direct", "dis")
CLASS_LABEL = {
    "resolved": "resolved photon, non-diffractive",
    "elastic": "elastic (γp → Vp)",
    "diffractive": "diffractive",
    "direct": "direct photon (γg → qq̄, γq → qg)",
    "dis": "DIS (γ*q → q)",
}
CLASS_COLOR = {"resolved": "#257de0", "elastic": "#f47230", "diffractive": "#00b894", "direct": "#f2a600", "dis": "#ee7fac"}
CLASS_STYLE = {"resolved": "-", "elastic": (0, (1, 1)), "diffractive": (0, (5, 1.5)), "direct": (0, (3, 1, 1, 1)), "dis": (0, (7, 2))}
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e1e0d9"
REFERENCE_COLOR = "#52514e"
DATA_BAND = "#d6d4ca"  # uncertainty of the data in ratio panels
RATIO_PRECISION = 0.5  # generator/generator ratios are drawn for bins with a smaller relative uncertainty

# HERA combined sigma_red at sqrt(s) = 300 GeV (HERA_2015_I1377206, d02): Q2 bin edges of the Rivet
# analysis without its masked bin [1.0, 1.1], and the Q2 of the data in each bin [GeV^2]
SIGMA_RED_EDGES = [(0.01, 0.05), (0.05, 0.07), (0.07, 0.09), (0.09, 0.12), (0.12, 0.18), (0.18, 0.22), (0.22, 0.32),
                   (0.32, 0.4), (0.4, 0.45), (0.45, 0.6), (0.6, 0.7), (0.7, 1.0), (1.1, 1.3), (1.3, 1.7), (1.7, 2.3),
                   (2.3, 3.1), (3.1, 3.8), (3.8, 5.3), (5.3, 8.0), (8.0, 9.1), (9.1, 11.0), (11.0, 13.0)]  # fmt: skip
SIGMA_RED_Q2 = [0.045, 0.065, 0.085, 0.11, 0.15, 0.2, 0.25, 0.35, 0.4, 0.5, 0.65, 0.85, 1.2, 1.5, 2.0, 2.7, 3.5,
                4.5, 6.5, 8.5, 10.0, 12.0]  # fmt: skip
# The first bin is four times wider than its distance to the data's Q2: left out of the test
SIGMA_RED_FIRST = 1
SIGMA_RED_RANGES = [
    ("lowq2", "0.05 < Q² < 1 GeV²", 0.05, 1.0),
    ("q2_1_3", "1 < Q² < 3 GeV²", 1.0, 3.1),
    ("q2_3_13", "3 < Q² < 13 GeV²", 3.1, 13.0),
]

# Ranges of log10 Q2 for the comparison with ALLM97
Q2_RANGES = [
    ("quasi_real", "1e-5 < Q² < 1e-2 GeV²", -5.0, -2.0),
    ("transition", "0.1 < Q² < 1 GeV²", -1.0, 0.0),
    ("dis", "1 < Q² < 10 GeV²", 0.0, 1.0),
    ("dis_high", "3.2 < Q² < 10 GeV²", 0.5, 1.0),
]
Q2_REAL = 0.01  # the analysis' Q2REAL: quasi-real photons for sigma(gamma p)


def style_axes(ax):
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(labelsize=8, colors=INK2)
    for spine in ax.spines.values():
        spine.set_color("#c3c2b7")


def draw(ax, hist, x=None, scale=1.0, marker="o", **style):
    """A histogram as a step line with its statistical error band (points for a discrete axis)."""
    edges = hist.edges if x is None else x
    values, errors = hist.values * scale, hist.errors * scale
    if hist.discrete:
        style.pop("ls", None)
        ax.errorbar(edges, values, errors, marker=marker, ms=4, lw=0, elinewidth=1, **style)
        return
    ax.stairs(values, edges, lw=2, baseline=None, **style)
    # two points per bin: a bin keeps its band when its neighbour has no value (step="post" would drop it)
    ax.fill_between(np.repeat(edges, 2)[1:-1], np.repeat(values - errors, 2), np.repeat(values + errors, 2),
                    alpha=0.2, lw=0, color=style.get("color"))  # fmt: skip


def draw_data(ax, hist, label):
    ax.errorbar(hist.centers, hist.values, hist.errors, xerr=None if hist.discrete else hist.widths / 2,
                fmt="o", ms=4, color=INK, elinewidth=1, lw=0, label=label, zorder=5)  # fmt: skip


def ratio_axes(ax, ylabel, limits=(0.0, 2.0)):
    ax.axhline(1.0, color=INK2, lw=0.8)
    ax.set_ylim(*limits)
    ax.set_ylabel(ylabel, fontsize=8, color=INK2)
    style_axes(ax)


def ratio(numerator, denominator, max_relative_error=None):
    """Bin-by-bin ratio with the errors of both in quadrature; no value where the denominator is empty.

    With max_relative_error, bins with an empty numerator or a less precise ratio have no value either:
    a bin of one event has an error of 100 %, an empty one an error of 0.
    """
    n, d = numerator, denominator
    with np.errstate(divide="ignore", invalid="ignore"):
        values = n.values / d.values
        errors = np.hypot(n.errors / d.values, n.values * d.errors / d.values**2)
        undefined = ~(d.values > 0) | ~np.isfinite(values)
        if max_relative_error is not None:
            undefined |= ~(n.values > 0) | (errors > max_relative_error * np.abs(values))
    values[undefined] = np.nan
    errors[undefined] = np.nan
    return Hist(n.edges, values, errors, n.discrete)


def exact(hist):
    """The histogram without errors: the denominator of a ratio whose own uncertainty is drawn as a band."""
    return Hist(hist.edges, hist.values, np.zeros_like(hist.values), hist.discrete)


def finish(figure, path, title):
    figure.suptitle(title, fontsize=10, color=INK, x=0.01, ha="left")
    figure.savefig(path, dpi=150)
    plt.close(figure)


def with_error(value, error):
    """Value ± error, both to the decimals of two significant digits of the error."""
    if not (math.isfinite(value) and math.isfinite(error)):
        return "–"
    if error <= 0:
        return number(value)
    decimals = max(0, 1 - math.floor(math.log10(error)))
    return f"{value:.{decimals}f} ± {error:.{decimals}f}"


def number(value, digits=3):
    return "–" if value is None or not math.isfinite(value) else f"{value:.{digits}g}"


class Setup:
    def __init__(self, args):
        with open(args.setups) as setups_file:
            self.config = yaml.safe_load(setups_file)[args.setup]
        with open(args.generators_file) as generators_file:
            configurations = yaml.safe_load(generators_file)
        self.name = args.setup
        self.input = Path(args.input)
        self.output = Path(args.output)
        self.output.mkdir(parents=True, exist_ok=True)
        self.samples = self.config["samples"]
        self.generators = list(args.generators)
        self.label = {g: configurations[g]["title"] for g in self.generators}
        self.style = {}
        for g in self.generators:
            color, line, marker = GENERATOR_STYLES[list(configurations).index(g) % len(GENERATOR_STYLES)]
            self.style[g] = {"color": color, "ls": line, "marker": marker}
        # the generator whose files hold the sample: the generator itself, or the one it is a variant of
        self.source = {
            g: {s: resolve(configurations, g, options["process"])[0] for s, options in self.samples.items()}
            for g in self.generators
        }
        self.info = {
            g: {s: json.loads((self.input / f"{self.source[g][s]}_{s}.json").read_text()) for s in self.samples}
            for g in self.generators
        }
        # a generator may not provide a sample (Sherpa: generators.yml, or what is installed)
        self.has = {g: {s: self.info[g][s].get("available", True) for s in self.samples} for g in self.generators}
        # ... or have no cross section below a Q2 (Sherpa: the lower limit of its PDF)
        self.q2_min = {g: configurations[g].get("q2_min", 0.0) for g in self.generators}
        self.mc = {
            g: Samples({s: self.input / f"{self.source[g][s]}_{s}.yoda" for s in self.samples if self.has[g][s]})
            for g in self.generators
        }
        self.s = next(iter(self.info[self.generators[0]].values()))["s"]
        self.tests = []
        self.figures = []
        self.tables = []
        # samples covering all Q2 with the same y range: the inclusive Q2 spectrum and the particle spectra
        self.inclusive = [s for s in self.samples if s in ("lowq2", "dis")]
        self.fiducial = self.samples[self.inclusive[0]] if self.inclusive else None

    def shown(self, samples, partial=False):
        """The generators to show for a quantity made from these samples.

        Not the variants that share all of them, and not the generators without them (partial: without any of them).
        """
        have = any if partial else all
        return [
            g for g in self.generators
            if any(self.source[g][s] == g for s in samples) and have(self.has[g][s] for s in samples)
        ]  # fmt: skip

    def missing(self, generator, samples):
        return not all(self.has[generator][s] for s in samples)

    def line(self, g):
        return {"color": self.style[g]["color"], "ls": self.style[g]["ls"]}

    def points(self, g):
        return {**self.style[g], "ms": 4, "lw": 1.2}

    def header(self, generators, first="quantity"):
        return [f"| {first} | " + " | ".join(self.label[g] for g in generators) + " |", "|---" * (len(generators) + 1) + "|"]

    def test(self, generator, name, title, description, quantity, target, value, verdict, result):
        self.tests.append({
            "name": f"photoproduction_{self.name}_{generator}_{name}",
            "title": f"{self.name}, {generator}: {title}",
            "description": description,
            "quantity": quantity,
            "target": target,
            "value": value,
            "weight": 1.0,
            "verdict": verdict,
            "result": result,
            "generator": generator,
            "check": name,
        })  # fmt: skip

    def w_of_y(self, y):
        return np.sqrt(reference.M_PROTON**2 + np.asarray(y) * (self.s - reference.M_PROTON**2))

    # ---------------------------------------------------------------------------------------------
    def sigma_gamma_p(self):
        """sigma(gamma p) against W from the quasi-real cross section and the photon flux."""
        if "lowq2" not in self.samples:
            return
        generators = self.shown(["lowq2"])
        y_low, y_high = self.samples["lowq2"]["y"]
        w_min = self.samples["lowq2"]["w_min"]
        figure, (top, bottom) = plt.subplots(2, 1, figsize=(6.4, 5.6), sharex=True, constrained_layout=True,
                                             gridspec_kw={"height_ratios": [2.4, 1]})  # fmt: skip
        measured = {}
        for g in generators:
            hist = self.mc[g].get("MC_EIC_LOWQ2", "dsigma_dlog10y_real", ["lowq2"])
            y_edges = 10**hist.edges
            inside = (y_edges[:-1] >= y_low * 0.999) & (y_edges[1:] <= y_high * 1.001) & (self.w_of_y(y_edges[:-1]) >= w_min)
            flux = np.array([
                reference.flux_integral(a, b, 0.0, Q2_REAL) if use else np.nan
                for a, b, use in zip(y_edges[:-1], y_edges[1:], inside)
            ])  # fmt: skip
            sigma = (hist.values * hist.widths / flux * 1e-3)[inside]  # [microbarn]
            error = (hist.errors * hist.widths / flux * 1e-3)[inside]
            w = self.w_of_y(np.sqrt(y_edges[:-1] * y_edges[1:]))[inside]
            measured[g] = (w, sigma, error)
            dl = reference.sigma_gamma_p_dl(w)
            top.errorbar(w, sigma, error, label=self.label[g], **self.points(g))
            bottom.errorbar(w, sigma / dl, error / dl, **self.points(g))
        w_range = measured[generators[0]][0]
        w_fine = np.geomspace(w_range.min() * 0.9, max(w_range.max() * 1.1, 230 if w_range.max() > 150 else 0), 100)
        top.plot(w_fine, reference.sigma_gamma_p_dl(w_fine), color=REFERENCE_COLOR, lw=1.5, ls=":", label="Donnachie-Landshoff 1992 fit")
        top.plot(w_fine, reference.sigma_gamma_star_p_allm97(w_fine, 1e-8), color=REFERENCE_COLOR, lw=1.2, ls="-.", label="ALLM97, Q² → 0")
        data_in_range = [d for d in reference.SIGMA_GAMMA_P_DATA if w_fine[0] < d["w"] < w_fine[-1]]
        for i, d in enumerate(data_in_range):
            total = math.hypot(d["stat"], d["syst"])
            dl = reference.sigma_gamma_p_dl(d["w"])
            data_style = {"fmt": "o" if i == 0 else "X", "ms": 6, "color": INK, "elinewidth": 1.2, "capsize": 2, "zorder": 5}
            top.errorbar(d["w"], d["sigma"], total, label=f"{d['label']}: {d['sigma']:g} ± {total:.0f} µb", **data_style)
            bottom.errorbar(d["w"], d["sigma"] / dl, total / dl, **data_style)
        top.set_xscale("log")
        top.set_ylim(0, None)
        top.set_ylabel("σ(γp) [µb]", fontsize=9)
        top.legend(fontsize=8, frameon=False, loc="lower left")
        top.set_title(f"from σ(ep) with Q² < {Q2_REAL:g} GeV², divided by the photon flux", fontsize=9, color=INK2, loc="left")
        style_axes(top)
        ratio_axes(bottom, "ratio to DL fit", (0.5, 1.7))
        bottom.set_xlabel("W [GeV]", fontsize=9)
        finish(figure, self.output / "sigma_gamma_p.png", f"{self.config['title']}: total photoproduction cross section")
        self.figures.append(("sigma_gamma_p.png", "Total γp cross section against W, extracted from the generated ep "
                             f"cross section at Q² < {Q2_REAL:g} GeV² with the equivalent-photon flux."))  # fmt: skip

        # Test: against the HERA measurements where the setup reaches them, else against the DL fit (5 % assumed)
        rows = []
        for g in generators:
            w, sigma, error = measured[g]
            if data_in_range:
                weights = [1 / (d["stat"] ** 2 + d["syst"] ** 2) for d in data_in_range]
                target = sum(wt * d["sigma"] for wt, d in zip(weights, data_in_range)) / sum(weights)
                target_error = 1 / math.sqrt(sum(weights))
                near = (w > 180) & (w < 235)
                what = "H1 and ZEUS at W = 200 and 209 GeV"
                window = "180 < W < 235 GeV"
            else:
                near = np.ones_like(w, dtype=bool)
                target = float(np.mean(reference.sigma_gamma_p_dl(w)))
                target_error = 0.05 * target
                what = "the Donnachie-Landshoff fit (5 % assumed)"
                window = f"{w.min():.0f} < W < {w.max():.0f} GeV"
            if not near.any():
                continue
            value = float(np.mean(sigma[near]))
            value_error = float(np.sqrt(np.sum(error[near] ** 2)) / near.sum())
            pull = (value - target) / math.hypot(target_error, value_error)
            agree = abs(pull) < 2.0
            verdict = "agree" if agree else "high" if pull > 0 else "low"
            self.test(g, "sigma_gamma_p", "total γp cross section",
                      f"mean σ(γp) for {window} against {what}; within 2 standard deviations",
                      "σ(γp) [µb]", target, value, verdict, "pass" if agree else "fail")  # fmt: skip
            rows.append(f"| {self.label[g]} | {value:.1f} ± {value_error:.1f} | {target:.1f} ± {target_error:.1f} | "
                        f"{pull:+.1f} σ" + ("" if agree else f" **{verdict}**") + " |")  # fmt: skip
        if rows:
            self.tables.append((
                "Total γp cross section",
                f"Mean σ(γp) [µb] for {window}, against {what}.",
                ["| generator | σ(γp) | reference | difference |", "|---|---|---|---|"] + rows,
            ))  # fmt: skip

    # ---------------------------------------------------------------------------------------------
    def cross_section_q2(self):
        """d sigma / d log10 Q2 against ALLM97, and its subprocess composition."""
        if not self.inclusive:
            return
        generators = self.shown(self.inclusive, partial=True)
        y_low, y_high = self.fiducial["y"]
        w_min = self.fiducial["w_min"]
        spectra = {g: self.mc[g].get("MC_EIC_LOWQ2", "dsigma_dlog10q2", self.inclusive) for g in generators}
        for g, hist in spectra.items():
            # no value in the Q2 range of a sample the generator does not have (lowq2 below 1 GeV^2, dis above)
            for sample, in_range in (("lowq2", hist.centers < 0), ("dis", hist.centers > 0)):
                if sample in self.inclusive and not self.has[g][sample]:
                    hist.values[in_range] = np.nan
                    hist.errors[in_range] = np.nan
            below = (10 ** hist.edges[:-1] < self.q2_min[g]) & (hist.centers > 0)
            hist.values[below] = np.nan
            hist.errors[below] = np.nan
        edges = spectra[generators[0]].edges
        q2_edges = 10**edges
        q2_max = 30 if "dis" in self.samples else 1.0
        fine = np.linspace(edges[0], np.log10(q2_max), 160)
        allm_fine = reference.dsigma_dlog10q2_allm97(10**fine, y_low, y_high, self.s, w_min)
        # reference averaged over each bin of log10 Q2
        allm_bins = np.array([
            np.mean(reference.dsigma_dlog10q2_allm97(10 ** np.linspace(a, b, 9), y_low, y_high, self.s, w_min))
            for a, b in zip(edges[:-1], edges[1:])
        ])  # fmt: skip
        allm = Hist(edges, allm_bins, np.zeros_like(allm_bins))

        # the subprocess classes of the generators with their own samples in every range
        composed = [g for g in generators if all(self.source[g][s] == g and self.has[g][s] for s in self.inclusive)]
        figure = plt.figure(figsize=(11, 3.3 + 1.6 * max(len(composed), 2)), constrained_layout=True)
        grid = figure.add_gridspec(2 * len(composed), 2)
        split = max(1, round(2 * len(composed) * 0.68))
        top = figure.add_subplot(grid[:split, 0])
        bottom = figure.add_subplot(grid[split:, 0], sharex=top)
        for g in generators:
            draw(top, spectra[g], x=q2_edges, scale=1e-3, label=self.label[g], **self.line(g))
            draw(bottom, ratio(spectra[g], allm), x=q2_edges, **self.line(g))
        top.plot(10**fine, allm_fine * 1e-3, color=REFERENCE_COLOR, lw=1.5, ls=":", label="ALLM97 fit of the measured F₂ (F_L = 0)")
        top.set_xscale("log")
        top.set_xlim(1e-7, q2_max)
        top.set_ylim(0, None)
        top.set_ylabel("dσ(ep)/dlog₁₀Q² [µb]", fontsize=9)
        top.legend(fontsize=8, frameon=False, loc="lower left")
        top.tick_params(labelbottom=False)
        style_axes(top)
        ratio_axes(bottom, "generator / ALLM97")
        bottom.set_xlabel("Q² [GeV²]", fontsize=9)
        top.set_title(f"{y_low:g} < y < {y_high:g}, W > {w_min:g} GeV", fontsize=9, color=INK2, loc="left")

        handles = {}
        for row, g in enumerate(composed):
            ax = figure.add_subplot(grid[2 * row : 2 * row + 2, 1], sharex=top)
            for cls in CLASSES:
                hist = self.mc[g].get("MC_EIC_LOWQ2", f"dsigma_dlog10q2_{cls}", self.inclusive)
                if hist is not None and hist.values.sum() > 0:
                    draw(ax, hist, x=q2_edges, scale=1e-3, color=CLASS_COLOR[cls], ls=CLASS_STYLE[cls])
                    handles[cls] = plt.Line2D([], [], color=CLASS_COLOR[cls], ls=CLASS_STYLE[cls], lw=2)
            ax.set_ylim(0, None)
            ax.set_ylabel("dσ/dlog₁₀Q² [µb]", fontsize=9)
            ax.set_title(f"{self.label[g]}: subprocess classes", fontsize=9, color=INK2, loc="left")
            ax.tick_params(labelbottom=row == len(composed) - 1)
            style_axes(ax)
        ax.set_xlabel("Q² [GeV²]", fontsize=9)
        figure.legend([handles[c] for c in CLASSES if c in handles], [CLASS_LABEL[c] for c in CLASSES if c in handles],
                      loc="outside lower right", ncols=3, fontsize=8, frameon=False)  # fmt: skip
        finish(figure, self.output / "cross_section_q2.png", f"{self.config['title']}: inclusive cross section against Q²")
        self.figures.append(("cross_section_q2.png", "Inclusive ep cross section against Q², with the ALLM97 "
                             "parametrization of the measured F₂ as reference, and its composition by subprocess class."))  # fmt: skip

        rows = []
        for key, label, low, high in Q2_RANGES:
            needed = ["lowq2"] if high <= 0.0 else ["dis"]
            if not set(needed) <= set(self.samples):
                continue
            reference_value, _ = allm.integral(low, high)
            cells = []
            for g in generators:
                if self.missing(g, needed) or (high > 0.0 and 10**low < 0.999 * self.q2_min[g]):
                    cells.append("–")
                    continue
                if g not in self.shown(needed):
                    cells.append("as " + self.label[self.source[g][needed[0]]])
                    continue
                value, error = spectra[g].integral(low, high)
                r = value / reference_value
                agree = abs(r - 1) < REL_TOL
                verdict = "agree" if agree else "high" if r > 1 else "low"
                self.test(g, f"cross_section_{key}", f"σ(ep) for {label}",
                          f"generator over ALLM97 (F_L = 0) for {y_low:g} < y < {y_high:g}, W > {w_min:g} GeV; within {REL_TOL:.0%}",
                          "σ / σ(ALLM97)", 1.0, r, verdict, "pass" if agree else "fail")  # fmt: skip
                cells.append(f"{value * 1e-3:.3f} ± {error * 1e-3:.3f} ({r:.2f})" + ("" if agree else f" **{verdict}**"))
            rows.append(f"| {label} | {reference_value * 1e-3:.3f} | " + " | ".join(cells) + " |")
        header = self.header(generators, "Q² range")
        header = [header[0].replace("| Q² range |", "| Q² range | ALLM97 |"), header[1] + "---|"]
        self.tables.append((
            "Cross section by Q² range",
            f"σ(ep) [µb] for {y_low:g} < y < {y_high:g}, W > {w_min:g} GeV; in parentheses the ratio to ALLM97.",
            header + rows,
        ))  # fmt: skip

    # ---------------------------------------------------------------------------------------------
    def sigma_reduced(self):
        """HERA combined reduced cross sections at low Q2 (sqrt(s) = 300 GeV)."""
        analysis = "HERA_2015_I1377206"
        samples = [s for s in self.samples if analysis in self.samples[s].get("analyses", [])]
        if not samples:
            return
        generators = self.shown(samples, partial=True)
        data = reference_data(analysis)
        names = [f"d02-x01-y{i + 1:02d}" for i in range(len(SIGMA_RED_EDGES))]
        # the samples that fill a Q2 bin: photoproduction below 1 GeV^2, DIS above
        bin_samples = [[s for s in samples if (self.samples[s]["process"] == "dis") == (a >= 1.0)] for a, _ in SIGMA_RED_EDGES]
        per_bin = {g: [self.mc[g].get(analysis, name, samples) for name in names] for g in generators}
        measured = [(data[name].values > 0) & np.isfinite(data[name].values) for name in names]

        figure = plt.figure(figsize=(11, 6.4), constrained_layout=True)
        grid = figure.add_gridspec(2, 4, height_ratios=[1.25, 1])
        ax = figure.add_subplot(grid[0, :])
        q2 = np.array(SIGMA_RED_Q2)
        # the data's uncertainty of the mean over x: the mean relative uncertainty (fully correlated points)
        data_error = np.array([np.mean(data[n].errors[use] / data[n].values[use]) for n, use in zip(names, measured)])
        ax.fill_between(q2, 1 - data_error, 1 + data_error, color=DATA_BAND, lw=0, label="uncertainty of the data")
        for g, offset in zip(generators, np.linspace(0.97, 1.03, len(generators))):
            means, errors = [], []
            for i, hist in enumerate(per_bin[g]):
                d, use = data[names[i]], measured[i]
                if self.missing(g, bin_samples[i]) or SIGMA_RED_EDGES[i][0] < self.q2_min[g]:
                    means.append(np.nan)
                    errors.append(np.nan)
                    continue
                means.append(np.mean(hist.values[use] / d.values[use]))
                errors.append(np.sqrt(np.sum((hist.errors[use] / d.values[use]) ** 2)) / max(int(np.sum(use)), 1))
            ax.errorbar(q2 * offset, means, errors, label=self.label[g], **self.points(g))
        ax.axhline(1.0, color=INK2, lw=0.8)
        ax.axvspan(SIGMA_RED_EDGES[0][0], SIGMA_RED_EDGES[0][1], color=GRID, alpha=0.6, lw=0)
        ax.set_xscale("log")
        ax.set_ylim(0, 2.6)
        ax.set_xlabel("Q² [GeV²]", fontsize=9)
        ax.set_ylabel("σ_red generator / data, mean over x", fontsize=9)
        ax.set_title("HERA combined e⁺p, √s = 300 GeV (H1 and ZEUS, EPJC 75 (2015) 580); shaded: bin much wider than its "
                     "distance to the data's Q², not tested", fontsize=9, color=INK2, loc="left")  # fmt: skip
        ax.legend(fontsize=8, frameon=False, loc="upper left")
        style_axes(ax)
        for column, i in enumerate((3, 7, 14, 18)):
            panel = figure.add_subplot(grid[1, column])
            d, use = data[names[i]], measured[i]
            panel.errorbar(d.centers[use], d.values[use], d.errors[use], fmt="o", ms=4, color=INK, elinewidth=1, label="HERA", zorder=5)
            for g in generators:
                if self.missing(g, bin_samples[i]) or SIGMA_RED_EDGES[i][0] < self.q2_min[g]:
                    continue
                hist = per_bin[g][i]
                panel.errorbar(hist.centers[use], hist.values[use], hist.errors[use], **self.points(g))
            x = d.centers[use]
            if x.max() / x.min() > 20:
                panel.set_xscale("log")
            else:
                panel.xaxis.set_major_locator(MaxNLocator(4))
                panel.ticklabel_format(axis="x", style="sci", scilimits=(0, 0))
                panel.xaxis.get_offset_text().set_fontsize(8)
                panel.xaxis.set_minor_formatter(NullFormatter())
            panel.set_ylim(0, None)
            panel.set_title(f"Q² = {SIGMA_RED_Q2[i]:g} GeV²", fontsize=9, color=INK2, loc="left")
            panel.set_xlabel("x", fontsize=9)
            if column == 0:
                panel.set_ylabel("σ_red", fontsize=9)
                panel.legend(fontsize=8, frameon=False, loc="lower left")
            style_axes(panel)
        finish(figure, self.output / "sigma_reduced.png", f"{self.config['title']}: reduced cross section at low Q²")
        self.figures.append(("sigma_reduced.png", "Reduced cross section against the HERA combined data "
                             "(Rivet HERA_2015_I1377206): ratio to data against Q², and σ_red against x at four Q²."))  # fmt: skip

        rows = []
        for key, label, low, high in SIGMA_RED_RANGES:
            needed = [s for s in samples if (self.samples[s]["process"] == "dis") == (low >= 1.0)]
            cells = []
            for g in generators:
                if self.missing(g, needed) or low < self.q2_min[g]:
                    cells.append("–")
                    continue
                if g not in self.shown(needed):
                    cells.append("as " + self.label[self.source[g][needed[0]]])
                    continue
                mc_values, mc_errors, d_values, d_errors = [], [], [], []
                for i, (a, b) in enumerate(SIGMA_RED_EDGES):
                    if i < SIGMA_RED_FIRST or a < low * 0.999 or b > high * 1.001:
                        continue
                    mc_values += list(per_bin[g][i].values[measured[i]])
                    mc_errors += list(per_bin[g][i].errors[measured[i]])
                    d_values += list(data[names[i]].values[measured[i]])
                    d_errors += list(data[names[i]].errors[measured[i]])
                edges = np.arange(len(d_values) + 1)
                result = compare(Hist(edges, mc_values, mc_errors), Hist(edges, d_values, d_errors))
                self.data_test(g, f"sigma_reduced_{key}", f"σ_red for {label}", "HERA combined σ_red at √s = 300 GeV", result)
                cells.append(self.cell(result))
            rows.append(f"| {label} | " + " | ".join(cells) + " |")
        self.tables.append(("Reduced cross section", "Generator against the HERA combined data: mean generator/data, "
                            "mean |generator/data − 1| and χ²/ndf over the points.", self.header(generators, "Q² range") + rows))  # fmt: skip

    def data_test(self, generator, name, title, data_label, result):
        description = (f"{data_label}: agree when χ²/ndf < {CHI2_MAX:g} (data and generator errors) or the mean "
                       f"|generator/data − 1| < {REL_TOL:.0%}; {result.get('points', 0)} points, "
                       f"χ²/ndf = {result.get('chi2_ndf', float('nan')):.1f}")  # fmt: skip
        self.test(generator, name, title, description, "mean generator / data", 1.0, result.get("mean_ratio"),
                  result["verdict"], result["result"])  # fmt: skip

    @staticmethod
    def cell(result):
        if result["result"] == "error":
            return "–"
        text = f"{result['mean_ratio']:.2f}, {result['mean_deviation']:.0%}, {result['chi2_ndf']:.1f}"
        return text if result["result"] == "pass" else f"{text} **{result['verdict']}**"

    # ---------------------------------------------------------------------------------------------
    def data_panels(self, analysis, panels, filename, title, caption, data_label, scale=None):
        """Histograms of a Rivet analysis against their reference data, with ratio panels and tests."""
        samples = [s for s in self.samples if analysis in self.samples[s].get("analyses", [])]
        if not samples:
            return
        generators = self.shown(samples)
        data = reference_data(analysis)
        factor = scale(self.samples[samples[0]]) if scale else 1.0
        figure, axes = plt.subplots(2, len(panels), figsize=(4.0 * len(panels), 5.4), sharex="col", constrained_layout=True,
                                    gridspec_kw={"height_ratios": [2.3, 1]})  # fmt: skip
        rows = []
        for column, panel in enumerate(panels):
            top, bottom = axes[0, column], axes[1, column]
            d = data[panel["name"]]
            draw_data(top, d, data_label)
            cells = []
            for g in generators:
                hist = self.mc[g].get(analysis, panel["name"], samples).scaled(factor)
                draw(top, hist, label=self.label[g], marker=self.style[g]["marker"], **self.line(g))
                r = ratio(hist, exact(d))
                bottom.errorbar(d.centers, r.values, r.errors, **{**self.points(g), "ms": 3.5, "lw": 1})
                result = compare(hist, d)
                self.data_test(g, panel["test"], panel["title"], data_label, result)
                cells.append(self.cell(result))
            relative = np.divide(d.errors, d.values, out=np.zeros_like(d.errors), where=d.values > 0)
            if d.discrete:
                bottom.fill_between(d.centers, 1 - relative, 1 + relative, color=DATA_BAND, lw=0)
            else:
                bottom.stairs(1 + relative, d.edges, baseline=1 - relative, fill=True, color=DATA_BAND, lw=0)
            if panel.get("log", True):
                top.set_yscale("log")
            else:
                top.set_ylim(0, None)
            top.set_ylabel(panel["ylabel"], fontsize=9)
            top.set_title(panel["title"], fontsize=9, color=INK2, loc="left")
            style_axes(top)
            ratio_axes(bottom, "generator / data", panel.get("ratio", (0.0, 2.5)))
            bottom.set_xlabel(panel["xlabel"], fontsize=9)
            if column == 0:
                top.legend(fontsize=7.5, frameon=False, loc=panel.get("legend", "best"))
            rows.append(f"| {panel['title'].replace('|', chr(92) + '|')} | " + " | ".join(cells) + " |")
        finish(figure, self.output / filename, f"{self.config['title']}: {title}")
        self.figures.append((filename, caption + " Ratio panels: the bars are the statistical uncertainty of the "
                             "generator, the band is the uncertainty of the data."))  # fmt: skip
        self.tables.append((title[0].upper() + title[1:], f"Generator against {data_label}: mean generator/data, "
                            "mean |generator/data − 1| and χ²/ndf over the bins.", self.header(generators, "distribution") + rows))  # fmt: skip

    def h1_charged(self):
        def per_flux(sample):
            # the analysis gives sigma(ep); H1 divided by the photon flux integral F = 0.0136 of its y range
            return 1 / reference.flux_integral(sample["y"][0], sample["y"][1], 0.0, sample["q2"][1])

        self.data_panels(
            "H1_1998_I477556",
            [
                {"name": "d01-x01-y01", "test": "h1_charged_pt", "title": "charged particles, |η| < 1",
                 "xlabel": "p_T [GeV]", "ylabel": "d²σ(γp)/dp_T² dη [nb/GeV²]"},
                {"name": "d02-x01-y01", "test": "h1_charged_eta_pt2", "title": "charged particles, p_T > 2 GeV",
                 "xlabel": "η (laboratory)", "ylabel": "dσ(γp)/dη [nb]", "log": False},
                {"name": "d02-x01-y02", "test": "h1_charged_eta_pt3", "title": "charged particles, p_T > 3 GeV",
                 "xlabel": "η (laboratory)", "ylabel": "dσ(γp)/dη [nb]", "log": False},
            ],
            "h1_charged.png", "charged particles in photoproduction (H1)",
            "Charged-particle cross sections in tagged photoproduction, Q² < 0.01 GeV², 0.3 < y < 0.7 "
            "(H1, EPJC 10 (1999) 363; Rivet H1_1998_I477556). The generated ep cross section is divided by the "
            "photon flux integral of this range (0.0136), as in the measurement.",
            "H1 1999", scale=per_flux,
        )  # fmt: skip

    def zeus_multiplicity(self):
        self.data_panels(
            "ZEUS_2021_I1869927",
            [
                {"name": "d09-x01-y01", "test": "zeus_nch", "title": "multiplicity, N_ch ≥ 20",
                 "xlabel": "N_ch (0.1 < p_T < 5 GeV, −1.5 < η < 2)", "ylabel": "1/N dN/dN_ch", "legend": "lower left"},
                {"name": "d10-x01-y01", "test": "zeus_pt", "title": "p_T spectrum, N_ch ≥ 20",
                 "xlabel": "p_T [GeV]", "ylabel": "normalized dN/dp_T"},
                {"name": "d11-x01-y01", "test": "zeus_eta", "title": "pseudorapidity, N_ch ≥ 20",
                 "xlabel": "η (laboratory)", "ylabel": "normalized dN/dη", "log": False, "ratio": (0.5, 1.5)},
            ],
            "zeus_multiplicity.png", "high-multiplicity photoproduction (ZEUS)",
            "Normalized charged-particle distributions in photoproduction (Q² < 1 GeV²) events with N_ch ≥ 20 "
            "(ZEUS, JHEP 12 (2021) 102; Rivet ZEUS_2021_I1869927).",
            "ZEUS 2021",
        )  # fmt: skip

    # ---------------------------------------------------------------------------------------------
    def hadrons(self):
        """Generator against generator: charged hadrons at Q2 < 1 GeV^2."""
        if "lowq2" not in self.samples:
            return
        generators = self.shown(["lowq2"])
        first = generators[0]
        panels = [
            ("eta_charged_lowq2", "η (laboratory, hadron beam along +z)", "dσ/dη [µb]", "charged particles, p_T > 0.1 GeV", False, False),
            ("pt_charged_lowq2", "p_T [GeV]", "dσ/dp_T [µb/GeV]", "charged particles, |η| < 3.5", True, True),
            ("nch_lowq2", "N_ch (p_T > 0.1 GeV, |η| < 3.5)", "dσ/dN_ch [µb]", "charged multiplicity", False, True),
            ("eta_et_lowq2", "η (laboratory)", "dE_T/dη × σ [µb GeV]", "transverse energy flow", False, False),
        ]
        figure, axes = plt.subplots(2, len(panels), figsize=(3.6 * len(panels), 5.2), sharex="col", constrained_layout=True,
                                    gridspec_kw={"height_ratios": [2.3, 1]})  # fmt: skip
        for column, (name, xlabel, ylabel, title, logx, logy) in enumerate(panels):
            top, bottom = axes[0, column], axes[1, column]
            hists = {g: self.mc[g].get("MC_EIC_LOWQ2", name, ["lowq2"]) for g in generators}
            for g in generators:
                draw(top, hists[g], scale=1e-3, label=self.label[g], marker=self.style[g]["marker"], **self.line(g))
                if g != first:
                    draw(bottom, ratio(hists[g], hists[first], RATIO_PRECISION), marker=self.style[g]["marker"], **self.line(g))
            if logx:
                top.set_xscale("log")
            if logy:
                top.set_yscale("log")
            top.set_ylabel(ylabel, fontsize=9)
            top.set_title(title, fontsize=9, color=INK2, loc="left")
            style_axes(top)
            ratio_axes(bottom, f"ratio to {self.label[first].split(' (')[0]}", (0.0, 3.0))
            bottom.set_xlabel(xlabel, fontsize=9)
            if column == 0:
                top.legend(fontsize=7.5, frameon=False, loc="lower center")
        sample = self.samples["lowq2"]
        finish(figure, self.output / "hadrons.png",
               f"{self.config['title']}: hadronic final state for Q² < 1 GeV², {sample['y'][0]:g} < y < {sample['y'][1]:g}, W > {sample['w_min']:g} GeV")  # fmt: skip
        self.figures.append(("hadrons.png", "Charged particles and transverse energy flow of the generators for "
                             "Q² < 1 GeV² (no data): cross sections, so the difference in σ(γp) is included. Bands: statistical "
                             f"uncertainty; ratio bins with more than {RATIO_PRECISION:.0%} of it are not drawn."))  # fmt: skip

        rows = []
        for name, label in (("pt_pion_lowq2", "σ(π±) [µb]"), ("pt_kaon_lowq2", "σ(K±) [µb]"), ("pt_proton_lowq2", "σ(p, p̄) [µb]")):
            cells = []
            for g in generators:
                value, error = self.mc[g].get("MC_EIC_LOWQ2", name, ["lowq2"]).integral()
                cells.append(f"{value * 1e-3:.2f} ± {error * 1e-3:.2f}")
            rows.append(f"| {label}, p_T > 0.1 GeV, \\|η\\| < 3.5 | " + " | ".join(cells) + " |")
        cells = []
        for g in generators:
            nch = self.mc[g].get("MC_EIC_LOWQ2", "nch_lowq2", ["lowq2"])
            cells.append(f"{np.sum(nch.centers * nch.values) / np.sum(nch.values):.2f}")
        rows.append("| mean charged multiplicity per event | " + " | ".join(cells) + " |")
        self.tables.append(("Particle yields for Q² < 1 GeV² (information)", "No data, no test.",
                            self.header(generators) + rows))  # fmt: skip

    def electron_background(self):
        """pi- against the scattered electron in the electron-going and central regions."""
        if not {"lowq2", "dis"} <= set(self.samples):
            return
        generators = self.shown(["lowq2", "dis"])
        regions = [("backward", "−3.5 < η < −1.7"), ("barrel", "−1.7 < η < 1.3")]
        figure, axes = plt.subplots(2, 3, figsize=(11.5, 6.4), sharex=True, constrained_layout=True)
        rows = []
        for row, (region, eta_label) in enumerate(regions):
            def total(particle, generator):
                result = None
                for q2_range in ("lowq2", "dis"):
                    result = self.mc[generator].get("MC_EIC_LOWQ2", f"p_{particle}_{region}_{q2_range}") + result
                return result

            pions = {g: total("piminus", g) for g in generators}
            electrons = {g: total("electron", g) for g in generators}
            for g in generators:
                draw(axes[row, 0], pions[g], scale=1e-3, label=self.label[g], **self.line(g))
                draw(axes[row, 1], electrons[g], scale=1e-3, **self.line(g))
                draw(axes[row, 2], ratio(pions[g], electrons[g], RATIO_PRECISION), **self.line(g))
            axes[row, 0].set_ylabel("dσ/dp [µb/GeV]", fontsize=9)
            axes[row, 0].set_title(f"π⁻, all Q², {eta_label}", fontsize=9, color=INK2, loc="left")
            axes[row, 1].set_title(f"scattered electron, all Q², {eta_label}", fontsize=9, color=INK2, loc="left")
            axes[row, 2].set_ylabel("π⁻ / e⁻", fontsize=9)
            axes[row, 2].set_title(f"π⁻ per scattered electron, {eta_label}", fontsize=9, color=INK2, loc="left")
            axes[row, 1].set_ylabel("dσ/dp [µb/GeV]", fontsize=9)
            for ax in axes[row]:
                ax.set_xscale("log")
                ax.set_yscale("log")
                ax.yaxis.set_minor_formatter(NullFormatter())
                style_axes(ax)
            axes[row, 0].legend(fontsize=7.5, frameon=False, loc="lower left")
            for low, high in ((0.5, 2.0), (2.0, 5.0), (5.0, 25.0)):
                sigma, per_electron = [], []
                for g in generators:
                    n_pi, pi_error = pions[g].integral(low, high)
                    n_e, e_error = electrons[g].integral(low, high)
                    sigma.append(with_error(n_pi * 1e-3, pi_error * 1e-3))
                    if n_e > 0:
                        r_error = math.hypot(pi_error / n_e, n_pi * e_error / n_e**2)
                        per_electron.append(with_error(n_pi / n_e, r_error))
                    else:
                        per_electron.append("–")
                rows.append(f"| {eta_label}, {low:g} < p < {high:g} GeV | " + " | ".join(sigma + per_electron) + " |")
        for ax in axes[1]:
            ax.set_xlabel("p [GeV]", fontsize=9)
        sample = self.samples["lowq2"]
        finish(figure, self.output / "electron_background.png",
               f"{self.config['title']}: π⁻ background to the scattered electron, {sample['y'][0]:g} < y < {sample['y'][1]:g}, W > {sample['w_min']:g} GeV")  # fmt: skip
        self.figures.append(("electron_background.png", "Momentum spectra of π⁻ and of the scattered electron in the "
                             "electron-going and central acceptance, summed over all Q², and their ratio: the hadron "
                             "contamination that electron identification has to suppress (generator level, no data). Bands: "
                             f"statistical uncertainty; ratio bins with more than {RATIO_PRECISION:.0%} of it are not drawn."))  # fmt: skip
        header = ("| region | " + " | ".join(f"σ(π⁻) [µb], {self.label[g]}" for g in generators) + " | "
                  + " | ".join(f"π⁻/e⁻, {self.label[g]}" for g in generators) + " |")  # fmt: skip
        self.tables.append(("π⁻ background to the scattered electron (information)",
                            "π⁻ cross section summed over all Q², and π⁻ per scattered electron in the same momentum range, with statistical uncertainties. No data, no test.",
                            [header, "|---" * (2 * len(generators) + 1) + "|"] + rows))  # fmt: skip

    # ---------------------------------------------------------------------------------------------
    def write(self):
        (self.output / "tests.json").write_text(json.dumps({"tests": self.tests}, indent=1, ensure_ascii=False), encoding="utf-8")
        md = [f"# {self.name}: {self.config['title']}", ""]
        counts = []
        for g in self.generators:
            tests = [t for t in self.tests if t["generator"] == g]
            counts.append(f"{self.label[g]} {sum(t['result'] == 'pass' for t in tests)} of {len(tests)}")
        md += ["Checks passed: " + "; ".join(counts) + ".", ""]
        md += ["## Samples", "",
               "| sample | process | Q² [GeV²] | y | generator | version | events | σ(ep) [µb] | seed |", "|---|---|---|---|---|---|---|---|---|"]  # fmt: skip
        for sample, settings in self.samples.items():
            q2 = f"{settings['q2'][0] if settings['q2'][0] is not None else 'min'} – {settings['q2'][1] if settings['q2'][1] is not None else 'max'}"
            for g in self.generators:
                if self.source[g][sample] != g:
                    continue
                info = self.info[g][sample]
                if not self.has[g][sample]:
                    md.append(f"| {sample} | {settings['process']} | {q2} | – | {self.label[g]} | | "
                              f"not generated: {info.get('reason', '')} | – | – |")  # fmt: skip
                    continue
                cut_at_generation = info["generator"].lower().startswith("pythia6") or settings["process"] == "photoproduction"
                y_range = f"{settings['y'][0]:g} – {settings['y'][1]:g}" if cut_at_generation else "all (cut in the analysis)"
                md.append(f"| {sample} | {settings['process']} | {q2} | {y_range} | {self.label[g]} | {info.get('version', '')} | "
                          f"{info['events']} | {info['sigma_mb'] * 1e3:.4g} | {info.get('seed', '–')} |")  # fmt: skip
        md += [""]
        for title, text, rows in self.tables:
            md += [f"## {title}", "", text, ""] + rows + [""]
        md += ["## Figures", ""]
        for filename, caption in self.figures:
            md += [f"![{filename}]({filename})", "", caption, ""]
        (self.output / "report.md").write_text("\n".join(md) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--setups", required=True)
    parser.add_argument("--generators-file", required=True, help="generators.yml")
    parser.add_argument("--generators", required=True, nargs="+", help="the configurations to compare")
    parser.add_argument("--setup", required=True)
    parser.add_argument("--input", required=True, help="directory of the setup's .yoda and .json files")
    parser.add_argument("--output", required=True, help="directory for the figures, tests.json and report.md")
    args = parser.parse_args()
    setup = Setup(args)
    setup.sigma_gamma_p()
    setup.cross_section_q2()
    setup.sigma_reduced()
    setup.h1_charged()
    setup.zeus_multiplicity()
    setup.hadrons()
    setup.electron_background()
    setup.write()
    failed = [t["name"] for t in setup.tests if t["result"] != "pass"]
    print(f"{args.setup}: {len(setup.tests) - len(failed)} of {len(setup.tests)} checks passed")
    for name in failed:
        print(f"  not passed: {name}")


if __name__ == "__main__":
    main()
