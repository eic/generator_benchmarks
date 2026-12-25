#!/usr/bin/env python3
"""One setup: charm in e p -> e' X of the samples against the reference calculations.

Reads the YODA file the Rivet analysis MC_EIC_CHARM_DIS wrote for every sample ({sample}.yoda, the
unscaled histograms and counters), the cross section each generator integrated ({sample}.json), the
charm references (reference_fixed.json, reference_running.json: alpha(0) or running alpha; each with
bgf, boson-gluon fusion with a massive charm quark, and zm, charm from the proton) and the inclusive
benchmark's reference, and compares
  * the charm-tagged fiducial cross section of each sample with the reference of its mechanism, in
    total and in groups of bins of Q2, x and y (a check), and with the other reference (a result);
  * for a boson-gluon-fusion sample whose events have another scale than the reference: the cross
    section the generator integrates at the reference's scale with the reference in the same range;
  * the tagged events by the parton the generator records for the hard process;
  * charm-number conservation, the kinds of charm hadrons, four-momentum conservation.

Writes report.md, tests.json (common_bench test format), comparison.json, cross_sections.png and
hadrons.png to --results.
  compare.py --setups benchmarks/charm_dis/setups.yml --inclusive-setups benchmarks/inclusive_dis/setups.yml \
             --setup ep_10x100 --binning benchmarks/inclusive_dis/rivet/binning.json \
             --results results/charm_dis/ep_10x100 --inclusive-results results/inclusive_dis/ep_10x100 \
             pythia8:fixed:zm sherpa:fixed:zm herwig:running:zm sherpa_bgf:fixed:bgf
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

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "inclusive_dis" / "scripts"))
import compare as inclusive  # noqa: E402  (groups of bins, colours, N_SIGMA)

# --- the checks
CONVERGENCE_MAX = 1e-3          # references: change of the cross section when the grids are halved
SIGMA_TOLERANCE = 0.03          # charm cross section, sample / reference of its mechanism, against 1
SHAPE_TOLERANCE = 0.05          # the same in groups of bins of Q2, x and y
CHARM_ODD_MAX = 1e-3            # part of the tagged events with unequal numbers of charm hadrons and antihadrons
LOST_MAX = 1e-3                 # part of the events with a recorded incoming charm quark without any charm hadron
OTHER_MAX = 1e-3                # part of the last charm hadrons that are none of D0, D+, Ds, Lambda_c, Xi_c, Omega_c
UNBALANCED_MAX = 1e-3           # part of the tagged cross section violating four-momentum conservation
N_SIGMA = inclusive.N_SIGMA
N_GROUPS = inclusive.N_GROUPS

ANALYSIS = "MC_EIC_CHARM_DIS"
VARIABLES = inclusive.VARIABLES
LABEL = {**inclusive.LABEL, "sherpa_bgf": "Sherpa, massive BGF", "pythia6": "Pythia 6"}
COLOR = {**inclusive.COLOR, "sherpa_bgf": "#8a3ffc", "pythia6": "#b28600"}
MARKER = {**inclusive.MARKER, "sherpa_bgf": "D", "pythia6": "v"}
MECHANISM = {"zm": "charm from the proton", "bgf": "boson-gluon fusion", "mixed": "both, and resolved photons"}
KINDS = ["D0", "Dplus", "Ds", "Lambda_c", "Xi_c", "Omega_c", "other"]
INK, INK2, GRID = inclusive.INK, inclusive.INK2, inclusive.GRID


class Sample:
    """The unscaled objects of one YODA file, in nb with the generator's cross section."""

    def __init__(self, path, info):
        self.info = info
        self.objects, self.finalised = {}, {}
        for key, obj in yoda.read(str(path)).items():
            if key.startswith(f"/RAW/{ANALYSIS}"):
                self.objects[key.rsplit("/", 1)[1]] = obj
            elif not key.startswith("/RAW/") and "[" not in key:
                self.finalised[key] = obj           # the analyses with measurements
        events = self.objects["events"]
        self.norm = info["cross_section_nb"] / events.sumW()
        self.n_events = events.numEntries()

    def counter(self, name):
        c = self.objects[name]
        return c.sumW() * self.norm, math.sqrt(c.sumW2()) * self.norm

    def entries(self, name):
        return self.objects[name].numEntries()

    def histogram(self, name):
        bins = self.objects[name].bins()
        return (np.array([b.sumW() for b in bins]) * self.norm, np.sqrt(np.array([b.sumW2() for b in bins])) * self.norm,
                np.array([b.xMin() for b in bins] + [bins[-1].xMax()]))

    def fraction(self, numerator, denominator):
        """Ratio of two counters, the first a subset of the second, with its binomial error."""
        a, b = self.counter(numerator)[0], self.counter(denominator)[0]
        if b <= 0:
            return float("nan"), float("nan")
        p, n = a / b, max(self.entries(denominator), 1)
        return p, math.sqrt(max(p * (1 - p), 0.0) / n)


def test(setup, name, title, description, quantity, value, error, low, high):
    """A common_bench test: passes when the value is in [low, high] within N_SIGMA errors."""
    passed = math.isfinite(value) and low - N_SIGMA * error <= value <= high + N_SIGMA * error
    verdict = "in range" if passed else ("not finite" if not math.isfinite(value) else "below" if value < low else "above")
    return {
        "name": f"charm_dis_{setup}_{name}", "title": title, "description": description,
        "quantity": quantity, "target": f"{low:g} to {high:g}", "value": value if math.isfinite(value) else -1.0,
        "error": error if math.isfinite(error) else -1.0, "verdict": verdict,
        "weight": 1.0, "result": "pass" if passed else "fail",
    }


def style(axis):
    axis.grid(color=GRID, lw=0.6)
    axis.set_axisbelow(True)
    axis.tick_params(colors=INK2)
    for spine in axis.spines.values():
        spine.set_color(GRID)


def figure_cross_sections(path, title, samples, references, alpha_of):
    """Charm cross section against Q2, x, y with both references, and the ratio to boson-gluon fusion."""
    fig, axes = plt.subplots(2, len(VARIABLES), figsize=(4.6 * len(VARIABLES), 5.8), sharex="col",
                             gridspec_kw={"height_ratios": [2.2, 1], "hspace": 0.06, "wspace": 0.24})
    for column, (name, label, _) in enumerate(VARIABLES):
        top, bottom = axes[0][column], axes[1][column]
        bgf = np.array(references["fixed"]["bgf"]["histograms"][name])
        zm = np.array(references["fixed"]["zm"]["histograms"][name])
        keep_reference = bgf > 0.002 * bgf.sum()
        edges = None
        for sample_name, sample in samples.items():
            values, errors, edges = sample.histogram(name)
            centres = 0.5 * (edges[1:] + edges[:-1])
            own = np.array(references[alpha_of[sample_name]]["bgf"]["histograms"][name])
            keep = keep_reference & (values > 0)
            top.errorbar(centres[keep], values[keep], yerr=errors[keep], fmt=MARKER[sample_name], ms=3.5, lw=1,
                         color=COLOR[sample_name], label=LABEL[sample_name])
            bottom.errorbar(centres[keep], values[keep] / own[keep], yerr=errors[keep] / own[keep],
                            fmt=MARKER[sample_name], ms=3.5, lw=1, color=COLOR[sample_name])
        top.stairs(bgf, edges, color=INK, lw=1.2, label="reference: massive boson-gluon fusion")
        top.stairs(zm, edges, color=INK, lw=1.1, ls="--", label="reference: charm from the proton")
        with np.errstate(divide="ignore", invalid="ignore"):
            bottom.stairs(np.where(keep_reference, zm / bgf, np.nan), edges, color=INK, lw=1.1, ls="--")
        top.set_yscale("log")
        shown = np.concatenate([bgf[keep_reference], zm[keep_reference]])
        top.set_ylim(0.4 * shown[shown > 0].min(), 4 * shown.max())
        top.set_ylabel("σ(charm) per bin [nb]", color=INK2)
        bottom.axhline(1.0, color=INK, lw=0.8)
        bottom.set_ylim(0.0, 6.0)
        bottom.set_xlabel(label, color=INK2)
        bottom.set_ylabel("/ boson-gluon fusion", color=INK2)
        filled = np.nonzero(keep_reference)[0]
        bottom.set_xlim(edges[filled[0]], edges[filled[-1] + 1])
        style(top)
        style(bottom)
    axes[0][0].legend(frameon=False, fontsize=7.5, labelcolor=INK, loc="lower center")
    fig.suptitle(title, fontsize=10, color=INK, y=0.94)
    fig.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(fig)


def figure_hadrons(path, title, samples):
    """Shapes (unit area) of the D0 distributions, the charm-hadron pair and the number of hadrons."""
    panels = [("D0_pT", "D⁰ p_T [GeV], laboratory"), ("D0_eta", "D⁰ η, hadron beam along +z"), ("D0_z", "D⁰ z = P·p / P·q"),
              ("hadron_pTstar", "charm hadron p_T against γ* [GeV]"), ("pair_dphi", "Δφ(hadron, antihadron), laboratory"),
              ("pair_mass", "m(hadron, antihadron) [GeV]")]
    fig, axes = plt.subplots(2, 3, figsize=(13.8, 6.6), gridspec_kw={"hspace": 0.3, "wspace": 0.22})
    for axis, (name, label) in zip(axes.ravel(), panels):
        for sample_name, sample in samples.items():
            values, errors, edges = sample.histogram(name)
            total = values.sum()
            if total <= 0:
                continue
            width = np.diff(edges)
            axis.errorbar(0.5 * (edges[1:] + edges[:-1]), values / total / width, yerr=errors / total / width,
                          fmt=MARKER[sample_name], ms=3, lw=0.9, color=COLOR[sample_name], label=LABEL[sample_name])
        axis.set_xlabel(label, color=INK2)
        axis.set_ylabel("1/N dN/dx", color=INK2)
        axis.set_ylim(bottom=0)
        style(axis)
    axes[0][0].legend(frameon=False, fontsize=8, labelcolor=INK)
    fig.suptitle(title, fontsize=10, color=INK, y=0.94)
    fig.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(fig)


def plot_titles(analysis):
    """Histogram path -> title, from the analysis's .plot file."""
    import rivet
    titles, current = {}, None
    plot_file = rivet.findAnalysisPlotFile(analysis + ".plot")
    for line in Path(plot_file).read_text().splitlines() if plot_file else []:
        if line.startswith("BEGIN PLOT"):
            current = line.split()[-1]
        elif line.startswith("Title=") and current:
            titles[current] = line[len("Title="):].replace("$", "").replace("^*", "*").replace("^0", "⁰").strip()
    return titles


def data_comparison(analyses, samples):
    """The samples against the measurements of Rivet analyses run on the same events: per histogram
    the integral over the measured range, sample / data, and chi2 per bin with the errors of both.
    Returns (markdown lines, {analysis: {histogram: {sample: {...}}}})."""
    import rivet
    lines, out = [], {}
    for analysis in analyses:
        reference = yoda.read(rivet.findAnalysisRefFile(analysis + ".yoda"))
        titles = plot_titles(analysis)
        out[analysis] = {}
        lines += [f"### {analysis}", "",
                  "| histogram | data, integral | " + " | ".join(LABEL[s] for s in samples) + " |",
                  "|---|---|" + "---|" * len(samples)]
        for key in sorted(k for k in reference if k.startswith(f"/REF/{analysis}/")):
            path = key[len("/REF"):]
            data = reference[key]
            width = np.diff(np.array(data.xEdges()))
            value = np.array([b.val() for b in data.bins()])
            error = np.array([b.totalErrAvg() for b in data.bins()])
            integral, integral_error = float((value * width).sum()), float(np.sqrt(((error * width) ** 2).sum()))
            cells, out[analysis][path] = [], {"data_integral": integral, "data_integral_error": integral_error}
            for name, sample in samples.items():
                mc = sample.finalised.get(path)
                if mc is None or len(mc.bins()) != len(value):
                    cells.append("")
                    continue
                mc_value = np.array([b.val() for b in mc.bins()])
                mc_error = np.array([b.totalErrAvg() for b in mc.bins()])
                ratio = float((mc_value * width).sum()) / integral
                chi2 = float((((mc_value - value) ** 2) / (error**2 + mc_error**2)).sum()) / len(value)
                out[analysis][path][name] = {"ratio": ratio, "chi2_per_bin": chi2}
                cells.append(f"{ratio:.2f} ({chi2:.1f})")
            if any(cells):      # the analysis fills it
                lines.append(f"| {titles.get(path, path.rsplit('/', 1)[1])} `{path.rsplit('/', 1)[1]}` | {integral:.3g} ± {integral_error:.2g} | "
                             + " | ".join(cells) + " |")
        lines.append("")
    return lines, out


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--setups", required=True)
    parser.add_argument("--inclusive-setups", required=True)
    parser.add_argument("--setup", required=True)
    parser.add_argument("--binning", required=True)
    parser.add_argument("--results", required=True)
    parser.add_argument("--inclusive-results", required=True, help="the inclusive benchmark's folder with reference_<alpha>.json")
    parser.add_argument("samples", nargs="+", help="sample:alpha:mechanism, alpha is fixed or running, mechanism zm or bgf")
    args = parser.parse_args()
    results = Path(args.results)
    setup = yaml.safe_load(Path(args.setups).read_text())[args.setup]
    setup = {**yaml.safe_load(Path(args.inclusive_setups).read_text())[setup["inclusive"]], **setup}
    binning = json.loads(Path(args.binning).read_text())
    alpha_of = {item.split(":")[0]: item.split(":")[1] for item in args.samples}
    mechanism_of = {item.split(":")[0]: item.split(":")[2] for item in args.samples}
    references = {alpha: json.loads((results / f"reference_{alpha}.json").read_text()) for alpha in ("fixed", "running")}
    inclusive_references = {alpha: json.loads((Path(args.inclusive_results) / f"reference_{alpha}.json").read_text())
                            for alpha in ("fixed", "running")}
    samples = {s: Sample(results / f"{s}.yoda", json.loads((results / f"{s}.json").read_text())) for s in alpha_of}

    tests, comparison = [], {"setup": args.setup, "samples": {}}
    fixed = references["fixed"]
    convergence = max(r[k]["convergence"] for r in references.values() for k in ("bgf", "bgf_zm_set", "bgf_generated", "zm"))
    tests.append(test(args.setup, "reference_convergence", "References: convergence of the integration",
                      "Largest relative change of a reference cross section when its grids are halved",
                      "relative change", convergence, 0.0, 0.0, CONVERGENCE_MAX))
    comparison["reference"] = {alpha: {k: {q: v for q, v in r[k].items() if q != "histograms"}
                                       for k in ("bgf", "bgf_zm_set", "bgf_generated", "zm")} | {
                                           "inclusive_nb": inclusive_references[alpha]["cross_section_nb"]}
                               for alpha, r in references.items()}

    table = ["| sample | mechanism | α | σ fiducial [nb] | σ charm [nb] | charm fraction | / charm from the proton | / boson-gluon fusion | largest deviation in bins |",
             "|---|---|---|---|---|---|---|---|---|"]
    partons = ["| sample | incoming c | incoming g | incoming u, d, s | incoming b | recorded c without charm hadron | "
               "mean x(electron) / x(recorded), incoming c |", "|---|---|---|---|---|---|---|"]
    light = None
    hadrons = ["| sample | hadrons per tagged event | D⁰ | D⁺ | D_s⁺ | Λ_c⁺ | Ξ_c, Ω_c | other | D*⁺ per hadron | unequal c, c̄ | charm from bottom [nb] | charmonium only [nb] |",
               "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    details = []
    for name, sample in samples.items():
        reference = references[alpha_of[name]]
        mechanism = mechanism_of[name]
        own = reference.get(mechanism)       # none for a sample with several mechanisms
        if light is None:
            y_groups = inclusive.groups(np.array(inclusive_references["fixed"]["histograms"]["y"])
                                        - np.array(fixed["zm"]["histograms"]["y"]), N_GROUPS)
            y_edges = sample.histogram("y")[2]
            light = ["| sample | all | " + " | ".join(f"y {y_edges[g[0]]:.3g} to {y_edges[g[-1] + 1]:.3g}" for g in y_groups) + " |",
                     "|---|---|" + "---|" * len(y_groups)]
        label = LABEL[name]
        for variable, (n, low, high) in binning["histograms"].items():
            edges = sample.histogram(variable)[2]
            if len(edges) != n + 1 or abs(edges[0] - low) > 1e-9 or abs(edges[-1] - high) > 1e-9:
                raise SystemExit(f"{name}: histogram {variable} of the analysis is not binned as binning.json")
        fiducial, fiducial_error = sample.counter("sigma_fiducial")
        sigma, error = sample.counter("sigma_charm")
        ratios = {k: (sigma / reference[k]["cross_section_nb"], error / reference[k]["cross_section_nb"]) for k in ("zm", "bgf")}
        charm_fraction = sample.fraction("sigma_charm", "sigma_fiducial")

        # the reference of the sample's mechanism: a check where the sample has the reference's scale
        same_scale = own is not None and "cross_section_reference_scale_nb" not in sample.info
        worst, shapes = (0.0, 0.0, None, None), {}
        for variable, _, symbol in VARIABLES if own else []:
            values, errors, edges = sample.histogram(variable)
            rows, candidate = inclusive.shape(values, errors, np.array(own["histograms"][variable]), edges)
            shapes[variable] = rows
            if worst[2] is None or abs(candidate[0]) - N_SIGMA * candidate[1] > abs(worst[0]) - N_SIGMA * worst[1]:
                worst = (*candidate, symbol)
        parton_level = None
        if same_scale:
            tests.append(test(args.setup, f"{name}_cross_section", f"{label}: charm cross section / reference",
                              f"Charm-tagged fiducial cross section of {label} over the leading-order reference of its "
                              f"mechanism ({MECHANISM[mechanism]})", "ratio", *ratios[mechanism],
                              1 - SIGMA_TOLERANCE, 1 + SIGMA_TOLERANCE))
            tests.append(test(args.setup, f"{name}_shape", f"{label}: charm cross section in bins of Q², x, y / reference",
                              f"Largest deviation from 1 of {label} over the reference of its mechanism in {N_GROUPS} groups "
                              "of bins of each of log Q², log x and y (electron method)",
                              "ratio − 1", worst[0], worst[1], -SHAPE_TOLERANCE, SHAPE_TOLERANCE))
        elif own:
            generated = reference["bgf_generated"]
            parton_level = (sample.info["cross_section_reference_scale_nb"] / generated["cross_section_nb"],
                            sample.info["cross_section_reference_scale_error_nb"] / generated["cross_section_nb"])
            tests.append(test(args.setup, f"{name}_parton_level", f"{label}: integrated cross section at the reference's scale / reference",
                              f"Cross section {label} integrates for Q² > {generated['q2_min']:g} GeV² with the scale of the "
                              "reference, over the reference in the same range", "ratio", *parton_level,
                              1 - SIGMA_TOLERANCE, 1 + SIGMA_TOLERANCE))

        # events without the tag against the inclusive reference without its charm part
        untagged = {}
        inclusive_reference = inclusive_references[alpha_of[name]]
        rest_nb = inclusive_reference["cross_section_nb"] - reference["zm"]["cross_section_nb"]
        for variable, _, _ in VARIABLES:
            values, errors, edges = sample.histogram(variable)
            every, every_errors, _ = sample.histogram(f"all_{variable}")
            rest = np.array(inclusive_reference["histograms"][variable]) - np.array(reference["zm"]["histograms"][variable])
            untagged[variable] = inclusive.shape(every - values, np.sqrt(np.maximum(every_errors**2 - errors**2, 0.0)), rest, edges)[0]
        untagged_ratio = ((fiducial - sigma) / rest_nb, math.sqrt(max(fiducial_error**2 - error**2, 0.0)) / rest_nb)
        x_ratio = sample.objects["x_ratio_in_charm"]
        x_ratio_mean = x_ratio.xMean() if x_ratio.numEntries() > 0 else None
        tagged = sample.counter("sigma_charm")[0]
        recorded = {k: sample.counter(f"tag_in_{k}")[0] / tagged for k in ("charm", "gluon", "light", "bottom")}
        lost = sample.fraction("lost_in_charm", "in_charm") if sample.entries("in_charm") else (0.0, 0.0)
        if sample.entries("in_charm"):
            tests.append(test(args.setup, f"{name}_charm_kept", f"{label}: incoming charm quarks end in charm hadrons",
                              f"Part of the fiducial events of {label} with a charm quark recorded as the proton's parton of "
                              "the hard process (GenPdfInfo) that have neither an open-charm hadron nor charmonium",
                              "fraction", *lost, 0.0, LOST_MAX))
        odd = sample.fraction("charm_odd", "sigma_charm")
        tests.append(test(args.setup, f"{name}_charm_number", f"{label}: charm-number conservation",
                          f"Part of the charm-tagged events of {label} without bottom hadrons whose numbers of charm "
                          "hadrons and antihadrons differ", "fraction", *odd, 0.0, CHARM_ODD_MAX))
        n_hadrons = sample.counter("hadrons")[0]
        kinds = {k: sample.fraction(k, "hadrons") for k in KINDS}
        tests.append(test(args.setup, f"{name}_hadron_kinds", f"{label}: charm hadrons are D⁰, D⁺, D_s, Λ_c, Ξ_c or Ω_c",
                          f"Part of the last charm hadrons of each decay chain of {label} that are of another kind (the "
                          "fractions of the six kinds then sum to one)", "fraction", *kinds["other"], 0.0, OTHER_MAX))
        unbalanced = sample.counter("unbalanced")[0] / tagged
        tests.append(test(args.setup, f"{name}_momentum", f"{label}: four-momentum conservation",
                          f"Part of the charm-tagged cross section of {label} in events whose final state misses the beams' "
                          "four-momentum by more than 10⁻⁴ √s", "fraction", unbalanced, 0.0, 0.0, UNBALANCED_MAX))
        dstar = (sample.counter("Dstar")[0] / n_hadrons, math.sqrt(max(sample.entries("Dstar"), 1)) / max(sample.entries("hadrons"), 1))
        comparison["samples"][name] = {
            "alpha": alpha_of[name], "mechanism": mechanism, "version": sample.info.get("version"),
            "cross_section_generated_nb": sample.info["cross_section_nb"],
            "cross_section_generated_error_nb": sample.info.get("cross_section_error_nb"),
            "cross_section_fiducial_nb": fiducial, "cross_section_fiducial_error_nb": fiducial_error,
            "cross_section_charm_nb": sigma, "cross_section_charm_error_nb": error,
            "charm_fraction": charm_fraction[0], "charm_fraction_error": charm_fraction[1],
            "ratio_zm": ratios["zm"][0], "ratio_zm_error": ratios["zm"][1],
            "ratio_bgf": ratios["bgf"][0], "ratio_bgf_error": ratios["bgf"][1],
            "same_scale_as_reference": same_scale, "parton_level_ratio": parton_level and parton_level[0],
            "parton_level_ratio_error": parton_level and parton_level[1],
            "shape": shapes, "worst": {"deviation": worst[0], "error": worst[1], "variable": worst[3], **(worst[2] or {})},
            "untagged_ratio": untagged_ratio[0], "untagged_ratio_error": untagged_ratio[1], "untagged_shape": untagged,
            "x_over_recorded_x_in_charm": x_ratio_mean,
            "recorded_parton": recorded, "lost_in_charm": lost[0], "charm_odd": odd[0],
            "hadrons_per_tagged_event": n_hadrons / tagged, "kinds": {k: v[0] for k, v in kinds.items()},
            "kinds_error": {k: v[1] for k, v in kinds.items()}, "dstar_per_hadron": dstar[0], "dstar_per_hadron_error": dstar[1],
            "charm_from_bottom_nb": sample.counter("charm_from_bottom")[0], "charmonium_only_nb": sample.counter("charmonium")[0],
            "unbalanced": unbalanced, "events": sample.n_events, "tagged_events": sample.entries("sigma_charm"),
        }
        bold = {k: ("**" if k == mechanism and same_scale else "") for k in ("zm", "bgf")}
        table.append(f"| {label} {sample.info.get('version', '')} | {MECHANISM[mechanism]} | {alpha_of[name]} | "
                     f"{fiducial:.4g} ± {fiducial_error:.2g} | {sigma:.4g} ± {error:.2g} | {charm_fraction[0]:.4f} ± {charm_fraction[1]:.4f} | "
                     + " | ".join(f"{bold[k]}{ratios[k][0]:.3f} ± {ratios[k][1]:.3f}{bold[k]}" for k in ("zm", "bgf"))
                     + (f" | {worst[0]:+.3f} ± {worst[1]:.3f} ({worst[3]} {worst[2]['low']:.3g} to {worst[2]['high']:.3g}) |" if own else " | |"))
        partons.append(f"| {label} | " + " | ".join(f"{recorded[k]:.4f}" for k in ("charm", "gluon", "light", "bottom"))
                       + f" | {lost[0]:.4f} | " + ("" if x_ratio_mean is None else f"{x_ratio_mean:.3f}") + " |")
        if mechanism != "bgf":
            light.append(f"| {label} | {untagged_ratio[0]:.3f} ± {untagged_ratio[1]:.3f} | "
                         + " | ".join(f"{r['ratio']:.3f} ± {r['error']:.3f}" for r in untagged["y"]) + " |")
        hadrons.append(f"| {label} | {n_hadrons / tagged:.3f} | "
                       + " | ".join(f"{kinds[k][0]:.3f} ± {kinds[k][1]:.3f}" for k in ("D0", "Dplus", "Ds", "Lambda_c"))
                       + f" | {kinds['Xi_c'][0] + kinds['Omega_c'][0]:.3f} | {kinds['other'][0]:.4f} | {dstar[0]:.3f} ± {dstar[1]:.3f} | "
                       f"{odd[0]:.4f} | {sample.counter('charm_from_bottom')[0]:.3g} | {sample.counter('charmonium')[0]:.3g} |")
        if not own:
            continue
        details.append(f"**{label}**, charm cross section over the reference of its mechanism ({MECHANISM[mechanism]}) in groups of bins:")
        details.append("")
        details.append("| variable | " + " | ".join(f"group {i + 1}" for i in range(N_GROUPS)) + " |")
        details.append("|---|" + "---|" * N_GROUPS)
        for variable, variable_label, _ in VARIABLES:
            cells = [f"{r['ratio']:.3f} ± {r['error']:.3f}<br>{r['low']:.3g} to {r['high']:.3g}" for r in shapes[variable]]
            details.append(f"| {variable_label} | " + " | ".join(cells + [""] * (N_GROUPS - len(cells))) + " |")
        details.append("")

    title = (f"{args.setup}: e p → e′ c c̄ X, {setup['ebeam']}×{setup['hbeam']} GeV, {setup['q2'][0]:g} < Q² < {setup['q2'][1]:g} GeV², "
             f"{setup['y'][0]:g} < y < {setup['y'][1]:g}")
    figure_cross_sections(results / "cross_sections.png", title, samples, references, alpha_of)
    figure_hadrons(results / "hadrons.png", title + "; charm-tagged events, unit area", samples)

    n_pass = sum(t["result"] == "pass" for t in tests)
    running = references["running"]
    bgf, zm = fixed["bgf"], fixed["zm"]
    inclusive_nb = inclusive_references["fixed"]["cross_section_nb"]
    lines = [f"# Charm in DIS, {args.setup}", "",
             f"e p → e′ X with an open-charm hadron at {setup['ebeam']}×{setup['hbeam']} GeV, {setup['q2'][0]:g} < Q² < {setup['q2'][1]:g} GeV², "
             f"{setup['y'][0]:g} < y < {setup['y'][1]:g}, W² > {setup['w2']:g} GeV²; Q², x, y from the scattered electron.", "",
             f"**{n_pass} of {len(tests)} checks pass.**", "",
             "References (leading order, α(0); with running α in brackets):", "",
             "| reference | PDF set | flavours | α_s(M_Z) | σ charm [nb] | part of the inclusive reference |", "|---|---|---|---|---|---|",
             f"| boson-gluon fusion, m_c = {fixed['mc']:g} GeV, μ² = Q² + 4 m_c² | {bgf['pdf']} | {bgf['pdf_flavours']} | {bgf['alpha_s_mz']:.4f} | "
             f"{bgf['cross_section_nb']:.4g} ({running['bgf']['cross_section_nb']:.4g}) | {bgf['cross_section_nb'] / inclusive_nb:.4f} |",
             f"| the same with the gluon and α_s of the variable-flavour set | {fixed['bgf_zm_set']['pdf']} | {fixed['bgf_zm_set']['pdf_flavours']} | "
             f"{fixed['bgf_zm_set']['alpha_s_mz']:.4f} | {fixed['bgf_zm_set']['cross_section_nb']:.4g} ({running['bgf_zm_set']['cross_section_nb']:.4g}) | "
             f"{fixed['bgf_zm_set']['cross_section_nb'] / inclusive_nb:.4f} |",
             f"| charm from the proton, massless, μ² = Q² | {zm['pdf']} | {zm['pdf_flavours']} | | {zm['cross_section_nb']:.4g} "
             f"({running['zm']['cross_section_nb']:.4g}) | {zm['cross_section_nb'] / inclusive_nb:.4f} |",
             f"| inclusive (quark-parton model, inclusive benchmark) | {zm['pdf']} | {zm['pdf_flavours']} | | {inclusive_nb:.4g} "
             f"({inclusive_references['running']['cross_section_nb']:.4g}) | 1 |", "",
             f"F_L is {bgf['fl_part']:+.2%} of the boson-gluon-fusion cross section; Z exchange changes charm from the proton by "
             f"{zm['z_exchange']:+.2%} (boson-gluon fusion has the photon only); integrations converged to {convergence:.1e}.", ""]
    lines += table + ["", "Ratios to the references with the sample's α. Bold: the reference of the sample's mechanism where the sample has "
                      "its scale (checked); the other ratios are results. Largest deviation in bins: against the reference of the "
                      "sample's mechanism.", ""]
    for name, c in comparison["samples"].items():
        if c["parton_level_ratio"] is not None:
            info = samples[name].info
            lines += [f"{LABEL[name]}: the events have the generator's default scale. Integrated for Q² > {fixed['bgf_generated']['q2_min']:g} GeV²: "
                      f"{info['cross_section_nb']:.4g} ± {info['cross_section_error_nb']:.2g} nb with the default scale, "
                      f"{info['cross_section_reference_scale_nb']:.4g} ± {info['cross_section_reference_scale_error_nb']:.2g} nb with μ² = Q² + 4 m_c², "
                      f"reference in the same range {references[c['alpha']]['bgf_generated']['cross_section_nb']:.4g} nb: ratio "
                      f"**{c['parton_level_ratio']:.4f} ± {c['parton_level_ratio_error']:.4f}** (checked).", ""]
    lines += ["![charm cross sections](cross_sections.png)", "",
              "Points: samples; lines: references with α(0), massive boson-gluon fusion (solid) and charm from the proton (dashed). "
              "Lower panels: over boson-gluon fusion (with the sample's α).", "",
              "## Where the charm comes from", "",
              "Charm-tagged events by the proton's parton of the hard process as the generator records it (GenPdfInfo), as parts of "
              "the tagged cross section; then the part of the events with a recorded charm quark that have no charm hadron, and for those "
              "events the mean of the electron's x over the recorded momentum fraction.", ""]
    lines += partons + ["", "## Events without charm", "",
                        "Fiducial cross section of the events without the charm tag over the inclusive reference without its "
                        "charm part (the sample's α), in total and in groups of bins of y. A loss of charm events that the "
                        "generator makes up with other events shows here as an excess.", ""] + light
    lines += ["", "## Charm hadrons", "",
                        "Last charm hadron of each decay chain in tagged events, without those from bottom hadrons; kinds as parts of all, "
                        "antiparticles included.", ""]
    lines += hadrons + ["", "![charm hadrons](hadrons.png)", ""]
    lines += details
    if setup.get("data"):
        data_lines, comparison["data"] = data_comparison(setup["data"], samples)
        lines += ["## Measurements", "",
                  "Rivet analyses with data on the same events. Per histogram: integral over the measured range, sample / data, "
                  "and in brackets χ² per bin with the errors of data and sample (data errors summed in quadrature for the "
                  "integral, correlations ignored). Histograms the analysis does not fill are left out; normalised ones are as the "
                  "analysis normalises them, so only their χ² is of use. Results, not checks; the comparison plots are in "
                  "[plots](plots/index.html).", ""] + data_lines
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
