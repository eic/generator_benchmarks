#!/usr/bin/env python3
"""One setup: inclusive e p -> e' X of the generators against the reference calculation.

Reads the YODA file the Rivet analysis MC_EIC_DIS wrote for every generator ({generator}.yoda, the
unscaled histograms and counters), the cross section each generator integrated ({generator}.json) and
the reference (reference_fixed.json, reference_running.json: alpha(0) or running alpha), and compares
  * the fiducial cross section of each generator with the reference that has its alpha;
  * the same in groups of bins of Q2, x and y;
  * x and Q2 of the scattered electron with the parton momentum fraction and the scale the generator
    records for the hard process;
  * four-momentum conservation.
Samples given with --information (DJANGOH, Pythia 8 and Herwig 7 with QED radiation) get the same numbers and are drawn, but
no checks: the reference is the Born cross section.

Writes report.md, tests.json (common_bench test format), comparison.json and cross_sections.png to
--results.
  compare.py --setups benchmarks/inclusive_dis/setups.yml --setup ep_10x100 \
             --binning benchmarks/inclusive_dis/rivet/binning.json \
             --results results/inclusive_dis/ep_10x100 --information djangoh_rad:fixed -- \
             pythia8:fixed sherpa:fixed herwig:running djangoh:fixed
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
CONVERGENCE_MAX = 1e-3          # reference: change of the cross section when the grid is halved
SIGMA_TOLERANCE = 0.03          # fiducial cross section, generator / reference, against 1
SHAPE_TOLERANCE = 0.05          # the same in groups of bins of Q2, x and y
X_SHIFTED_MAX = 0.05            # part of the events whose x is more than 2% from the recorded parton x
Q2_SHIFTED_MAX = 0.01           # part of the events whose Q2 is more than 2% from the recorded scale squared
UNBALANCED_MAX = 1e-3           # part of the fiducial cross section violating four-momentum conservation
N_SIGMA = 2.0                   # a check passes when its range is reached within this many standard errors
N_GROUPS = 5                    # groups of bins per variable, of about equal reference cross section

VARIABLES = [("Q2", "log₁₀(Q²/GeV²)", "Q²"), ("x", "log₁₀ x", "x"), ("y", "y", "y")]
LABEL = {"pythia8": "Pythia 8", "sherpa": "Sherpa", "herwig": "Herwig 7", "djangoh": "DJANGOH",
         "djangoh_rad": "DJANGOH with QED radiation", "pythia8_rad": "Pythia 8 with QED radiation",
         "herwig_rad": "Herwig 7 with QED radiation", "pythia6": "PYTHIA 6",
         "pythia6_rad": "PYTHIA 6 with RADGEN"}
COLOR = {"pythia8": "#2a78d6", "sherpa": "#eb6834", "herwig": "#1a936f", "djangoh": "#8a4fbf", "djangoh_rad": "#8a4fbf",
         "pythia8_rad": "#2a78d6", "herwig_rad": "#1a936f", "pythia6": "#b8860b", "pythia6_rad": "#b8860b"}
MARKER = {"pythia8": "o", "sherpa": "s", "herwig": "^", "djangoh": "D", "djangoh_rad": "D", "pythia8_rad": "o",
          "herwig_rad": "^", "pythia6": "v", "pythia6_rad": "P"}
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e1e0d9"


class Sample:
    """The unscaled objects of one YODA file, in nb with the generator's cross section."""

    def __init__(self, path, info):
        self.info = info
        self.objects = {}
        for key, obj in yoda.read(str(path)).items():
            if key.startswith("/RAW/MC_EIC_DIS"):
                self.objects[key.rsplit("/", 1)[1]] = obj
        events = self.objects["events"]
        self.norm = info["cross_section_nb"] / events.sumW()
        self.n_events = events.numEntries()

    def counter(self, name):
        c = self.objects[name]
        return c.sumW() * self.norm, math.sqrt(c.sumW2()) * self.norm

    def histogram(self, name):
        bins = self.objects[name].bins()
        return (np.array([b.sumW() for b in bins]) * self.norm, np.sqrt(np.array([b.sumW2() for b in bins])) * self.norm,
                np.array([b.xMin() for b in bins] + [bins[-1].xMax()]))


def test(setup, name, title, description, quantity, value, error, low, high):
    """A common_bench test: passes when the value is in [low, high] within N_SIGMA errors."""
    passed = math.isfinite(value) and low - N_SIGMA * error <= value <= high + N_SIGMA * error
    verdict = "in range" if passed else ("not finite" if not math.isfinite(value) else "below" if value < low else "above")
    return {
        "name": f"inclusive_dis_{setup}_{name}", "title": title, "description": description,
        "quantity": quantity, "target": f"{low:g} to {high:g}", "value": value if math.isfinite(value) else -1.0,
        "error": error if math.isfinite(error) else -1.0, "verdict": verdict,
        "weight": 1.0, "result": "pass" if passed else "fail",
    }


def groups(reference, n):
    """Consecutive groups of the bins the reference fills, each with about 1/n of its cross section."""
    total, out, current, running = float(np.sum(reference)), [], [], 0.0
    for i, value in enumerate(reference):
        if value <= 0:
            continue
        current.append(i)
        running += value
        if running >= total * (len(out) + 1) / n - 1e-12 and len(out) < n - 1:
            out.append(current)
            current = []
    if current:
        out.append(current)
    return out


def shape(values, errors, reference, edges):
    """Ratios to the reference in groups of bins, and the largest deviation from the overall ratio 1."""
    rows, worst = [], (0.0, 0.0, None)
    for indices in groups(reference, N_GROUPS):
        value, error, ref = values[indices].sum(), math.sqrt((errors[indices] ** 2).sum()), reference[indices].sum()
        ratio, ratio_error = value / ref, error / ref
        rows.append({"low": float(edges[indices[0]]), "high": float(edges[indices[-1] + 1]), "ratio": ratio, "error": ratio_error})
        if abs(ratio - 1) - N_SIGMA * ratio_error > abs(worst[0]) - N_SIGMA * worst[1] or worst[2] is None:
            worst = (ratio - 1, ratio_error, rows[-1])
    return rows, worst


def figure(path, setup_name, setup, samples, references, alpha_of, information):
    fig, axes = plt.subplots(2, len(VARIABLES), figsize=(4.6 * len(VARIABLES), 5.6), sharex="col",
                             gridspec_kw={"height_ratios": [2.2, 1], "hspace": 0.06, "wspace": 0.24})
    for column, (name, label, _) in enumerate(VARIABLES):
        top, bottom = axes[0][column], axes[1][column]
        fixed = np.array(references["fixed"]["histograms"][name])
        for generator, sample in samples.items():
            values, errors, edges = sample.histogram(name)
            centres = 0.5 * (edges[1:] + edges[:-1])
            reference = np.array(references[alpha_of[generator]]["histograms"][name])
            keep = (reference > 0.002 * reference.sum()) & (values > 0)
            # open markers: not checked against the reference
            face = "none" if generator in information else COLOR[generator]
            top.errorbar(centres[keep], values[keep], yerr=errors[keep], fmt=MARKER[generator], ms=3.5, lw=1,
                         color=COLOR[generator], mfc=face, label=LABEL[generator])
            bottom.errorbar(centres[keep], values[keep] / reference[keep], yerr=errors[keep] / reference[keep],
                            fmt=MARKER[generator], ms=3.5, lw=1, color=COLOR[generator], mfc=face)
        for alpha, style in (("fixed", "-"), ("running", "--")):
            reference = np.array(references[alpha]["histograms"][name])
            top.stairs(reference, edges, color=INK, lw=1.1, ls=style, label=f"reference, {'α(0)' if alpha == 'fixed' else 'running α'}")
        top.set_yscale("log")
        positive = fixed[fixed > 0.002 * fixed.sum()]
        top.set_ylim(0.5 * positive.min(), 2.5 * positive.max())
        top.set_ylabel("σ per bin [nb]", color=INK2)
        bottom.axhline(1.0, color=INK, lw=0.8)
        bottom.axhspan(1 - SHAPE_TOLERANCE, 1 + SHAPE_TOLERANCE, color=GRID, alpha=0.6, lw=0)
        bottom.set_ylim(0.7, 1.3)
        bottom.set_xlabel(label, color=INK2)
        bottom.set_ylabel("generator / its reference", color=INK2)
        filled = np.nonzero(fixed > 0.002 * fixed.sum())[0]
        bottom.set_xlim(edges[filled[0]], edges[filled[-1] + 1])
        for axis in (top, bottom):
            axis.grid(color=GRID, lw=0.6)
            axis.set_axisbelow(True)
            axis.tick_params(colors=INK2)
            for spine in axis.spines.values():
                spine.set_color(GRID)
    axes[0][0].legend(frameon=False, fontsize=8, labelcolor=INK)
    fig.suptitle(f"{setup_name}: e p → e′ X, {setup['ebeam']}×{setup['hbeam']} GeV, "
                 f"{setup['q2'][0]:g} < Q² < {setup['q2'][1]:g} GeV², {setup['y'][0]:g} < y < {setup['y'][1]:g}, {setup['pdf']}",
                 fontsize=10, color=INK, y=0.94)
    fig.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(fig)


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--setups", required=True)
    parser.add_argument("--setup", required=True)
    parser.add_argument("--binning", required=True)
    parser.add_argument("--results", required=True)
    parser.add_argument("--information", nargs="*", default=[], metavar="SAMPLE:ALPHA",
                        help="samples to show against the reference without checks")
    parser.add_argument("generators", nargs="+", help="generator:alpha, alpha is fixed or running")
    args = parser.parse_args()
    results = Path(args.results)
    setup = yaml.safe_load(Path(args.setups).read_text())[args.setup]
    binning = json.loads(Path(args.binning).read_text())
    alpha_of = dict(item.split(":") for item in args.generators + args.information)
    information = {item.split(":")[0] for item in args.information}
    references = {alpha: json.loads((results / f"reference_{alpha}.json").read_text()) for alpha in ("fixed", "running")}
    samples = {g: Sample(results / f"{g}.yoda", json.loads((results / f"{g}.json").read_text())) for g in alpha_of}

    checked, comparison, lines = [], {"setup": args.setup, "generators": {}, "information": {}}, []
    fixed = references["fixed"]
    checked.append(test(args.setup, "reference_convergence", "Reference: convergence of the integration",
                      "Relative change of the reference cross section when the grid is halved in both directions",
                      "relative change", max(r["convergence"] for r in references.values()), 0.0, 0.0, CONVERGENCE_MAX))
    comparison["reference"] = {alpha: {k: r[k] for k in ("cross_section_nb", "cross_section_error_nb", "convergence", "z_exchange")}
                               for alpha, r in references.items()}

    table = ["| generator | α | σ generated [nb] | σ fiducial [nb] | reference [nb] | ratio | largest deviation in bins | x shifted | Q² shifted | unbalanced |",
             "|---|---|---|---|---|---|---|---|---|---|"]
    details = []
    for generator, sample in samples.items():
        reference = references[alpha_of[generator]]
        name = LABEL[generator]
        # the analysis and the reference must bin alike
        for variable, (n, low, high) in binning["histograms"].items():
            edges = sample.histogram(variable)[2]
            if len(edges) != n + 1 or abs(edges[0] - low) > 1e-9 or abs(edges[-1] - high) > 1e-9:
                raise SystemExit(f"{generator}: histogram {variable} of the analysis is not binned as binning.json")
        sigma, error = sample.counter("sigma_fiducial")
        ratio, ratio_error = sigma / reference["cross_section_nb"], error / reference["cross_section_nb"]
        # the checks of a sample that is shown for information are not counted
        tests = checked if generator not in information else []
        tests.append(test(args.setup, f"{generator}_cross_section", f"{name}: fiducial cross section / reference",
                          f"Fiducial cross section of {name} over the leading-order reference with the same PDF set and "
                          f"{'running α' if alpha_of[generator] == 'running' else 'α(0)'}",
                          "ratio", ratio, ratio_error, 1 - SIGMA_TOLERANCE, 1 + SIGMA_TOLERANCE))
        worst, shapes = (0.0, 0.0, None, None), {}
        for variable, _, symbol in VARIABLES:
            values, errors, edges = sample.histogram(variable)
            rows, candidate = shape(values, errors, np.array(reference["histograms"][variable]), edges)
            shapes[variable] = rows
            if worst[2] is None or abs(candidate[0]) - N_SIGMA * candidate[1] > abs(worst[0]) - N_SIGMA * worst[1]:
                worst = (*candidate, symbol)
        tests.append(test(args.setup, f"{generator}_shape", f"{name}: cross section in bins of Q², x, y / reference",
                          f"Largest deviation from 1 of {name} over the reference in {N_GROUPS} groups of bins of each of "
                          "log Q², log x and y (electron method)",
                          "ratio − 1", worst[0], worst[1], -SHAPE_TOLERANCE, SHAPE_TOLERANCE))
        recorded = sample.counter("recorded")[0]
        fractions = {}
        for counter, maximum, symbol, what in (("x_shifted", X_SHIFTED_MAX, "x", "parton momentum fraction"),
                                               ("q2_shifted", Q2_SHIFTED_MAX, "Q²", "scale squared")):
            value, value_error = sample.counter(counter)
            fraction = value / recorded if recorded > 0 else float("nan")
            fraction_error = value_error / recorded if recorded > 0 else float("nan")
            fractions[counter] = fraction
            tests.append(test(args.setup, f"{generator}_electron_{counter.split('_')[0]}",
                              f"{name}: electron {symbol} against the recorded hard process",
                              f"Part of the fiducial events of {name} whose {symbol} from the scattered electron is more than "
                              f"2% from the {what} recorded for the hard process (GenPdfInfo)",
                              "fraction", fraction, fraction_error, 0.0, maximum))
        unbalanced = sample.counter("unbalanced")[0] / sigma
        tests.append(test(args.setup, f"{generator}_momentum", f"{name}: four-momentum conservation",
                          f"Part of the fiducial cross section of {name} in events whose final state misses the beams' "
                          "four-momentum by more than 10⁻⁴ √s", "fraction", unbalanced, 0.0, 0.0, UNBALANCED_MAX))
        n_charged = sample.counter("sum_charged")[0] / sigma
        comparison["information" if generator in information else "generators"][generator] = {
            "alpha": alpha_of[generator], "version": sample.info.get("version"),
            "rejected_fraction": sample.info.get("rejected_fraction"),
            "cross_section_generated_nb": sample.info["cross_section_nb"],
            "cross_section_generated_error_nb": sample.info.get("cross_section_error_nb"),
            "cross_section_fiducial_nb": sigma, "cross_section_fiducial_error_nb": error,
            "reference_nb": reference["cross_section_nb"], "ratio": ratio, "ratio_error": ratio_error,
            "shape": shapes, "x_shifted": fractions["x_shifted"], "q2_shifted": fractions["q2_shifted"],
            "recorded_fraction": recorded / sigma, "unbalanced": unbalanced, "mean_charged": n_charged,
            "events": sample.n_events,
        }
        table.append(f"| {name} {sample.info.get('version', '')}{' (not checked)' if generator in information else ''} | "
                     f"{alpha_of[generator]} | {sample.info['cross_section_nb']:.4g} | "
                     f"{sigma:.4g} ± {error:.2g} | {reference['cross_section_nb']:.4g} | {ratio:.4f} ± {ratio_error:.4f} | "
                     f"{worst[0]:+.3f} ± {worst[1]:.3f} ({worst[3]} {worst[2]['low']:.3g} to {worst[2]['high']:.3g}) | "
                     f"{fractions['x_shifted']:.3f} | {fractions['q2_shifted']:.4f} | {unbalanced:.2g} |")
        details.append(f"**{name}**, ratio to its reference in groups of bins (mean charged multiplicity {n_charged:.2f}):")
        details.append("")
        details.append("| variable | " + " | ".join(f"group {i + 1}" for i in range(N_GROUPS)) + " |")
        details.append("|---|" + "---|" * N_GROUPS)
        for variable, label, _ in VARIABLES:
            cells = [f"{r['ratio']:.3f} ± {r['error']:.3f}<br>{r['low']:.3g} to {r['high']:.3g}" for r in shapes[variable]]
            details.append(f"| {label} | " + " | ".join(cells + [""] * (N_GROUPS - len(cells))) + " |")
        details.append("")

    figure(results / "cross_sections.png", args.setup, setup, samples, references, alpha_of, information)

    tests = checked
    n_pass = sum(t["result"] == "pass" for t in tests)
    lines += [f"# Inclusive DIS, {args.setup}", "",
              f"e p → e′ X at {setup['ebeam']}×{setup['hbeam']} GeV, {setup['q2'][0]:g} < Q² < {setup['q2'][1]:g} GeV², "
              f"{setup['y'][0]:g} < y < {setup['y'][1]:g}, W² > {setup['w2']:g} GeV², PDF set {setup['pdf']}; "
              "Q², x, y from the scattered electron.", "",
              f"**{n_pass} of {len(tests)} checks pass.**", "",
              f"Reference (leading order, {fixed['flavours']} massless flavours, scale Q²): "
              f"{fixed['cross_section_nb']:.5g} nb with α(0), {references['running']['cross_section_nb']:.5g} nb with running α "
              f"(Z exchange {fixed['z_exchange']:+.2%}; integration converged to {fixed['convergence']:.1e}).", ""]
    lines += table + ["",
                      "x shifted, Q² shifted: part of the fiducial events whose electron x (Q²) is more than 2% from the parton "
                      "momentum fraction (scale squared) the generator records for the hard process.", "",
                      "![cross sections](cross_sections.png)", "",
                      "Points: generators; lines: reference with α(0) (solid) and running α (dashed). Lower panels: each "
                      f"generator over the reference with its α; band: ±{SHAPE_TOLERANCE:.0%}."
                      + (" Open markers and \"not checked\": " + ", ".join(LABEL[g] for g in sorted(information))
                         + ", against the Born reference for information; Q², x, y are those of the scattered "
                         "electron, whatever was radiated." if information else ""), ""]
    lines += details
    lines += ["## Checks", "", "| check | value | range | result |", "|---|---|---|---|"]
    for t in tests:
        value = f"{t['value']:.4g}" + (f" ± {t['error']:.2g}" if t["error"] > 0 else "")
        lines.append(f"| {t['title']} | {value} | {t['target']} | {'pass' if t['result'] == 'pass' else '**' + t['verdict'] + '**'} |")
    lines += ["", "Every histogram of the analysis: [plots](plots/index.html).", ""]
    (results / "report.md").write_text("\n".join(lines), encoding="utf-8")
    (results / "tests.json").write_text(json.dumps({"tests": tests}, indent=1))
    (results / "comparison.json").write_text(json.dumps(comparison, indent=1))
    print("\n".join(lines))


if __name__ == "__main__":
    main()
