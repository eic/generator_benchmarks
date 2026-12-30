#!/usr/bin/env python3
"""One setup: inclusive e- p -> nu X of the generators against the reference calculation.

Reads the YODA file the Rivet analysis MC_EIC_CCDIS wrote for every generator ({generator}.yoda, the
unscaled histograms and counters), what each generator reports about its sample ({generator}.json of
sample_info.py) and the references (reference_{generator}.json with that generator's electroweak
parameters, reference_common.json with the Fermi constant), and compares
  * the fiducial cross section of each generator with its reference;
  * the same in groups of bins of Q2, x and y of the scattered neutrino;
  * x and Q2 of the neutrino with the parton momentum fraction and the scale the generator records for
    the hard process;
  * the quark flavours at the W vertex with the reference;
  * the part of the hard-process events the generator rejected, and four-momentum conservation.
Reported without a check: the cross section from the recorded hard process, and what the hadronic
final state (Jacquet-Blondel) gives.

Writes report.md, tests.json (common_bench test format), comparison.json and cross_sections.png to
--results.
  cc_compare.py --setups benchmarks/inclusive_cc_dis/setups.yml --setup ep_18x275 \
                --binning benchmarks/inclusive_cc_dis/rivet/binning.json \
                --results results/inclusive_cc_dis/ep_18x275 pythia8 sherpa herwig
"""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
import yaml
import yoda

# the grouping of bins, the styles and the tolerances shared with the neutral-current comparison
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "inclusive_dis" / "scripts"))
import compare as nc  # noqa: E402
from compare import (COLOR, CONVERGENCE_MAX, GRID, INK, INK2, LABEL, MARKER, N_GROUPS, N_SIGMA,  # noqa: E402
                     Q2_SHIFTED_MAX, SHAPE_TOLERANCE, SIGMA_TOLERANCE, UNBALANCED_MAX, X_SHIFTED_MAX, plt, shape)

# --- checks of this benchmark only
FLAVOUR_TOLERANCE = 0.01        # parts of the cross section by quark flavour at the W vertex, against the reference
REJECTED_MAX = 0.01             # part of the hard-process events the generator rejected

ANALYSIS = "MC_EIC_CCDIS"
VARIABLES = [("Q2", "log₁₀(Q²/GeV²)", "Q²"), ("x", "log₁₀ x", "x"), ("y", "y", "y")]
QUARK = {1: "d", 2: "u", 3: "s", 4: "c", 5: "b", 6: "t"}


def edge(value):
    """A bin edge for the tables (log10 x = 0 comes out of the histogram as 1e-15)."""
    return f"{0.0 if abs(value) < 1e-9 else value:.3g}"


def quark(pid):
    pid = int(pid)
    return QUARK[abs(pid)] + ("" if pid > 0 else "̄")


class Sample(nc.Sample):
    """The unscaled objects of one YODA file, in pb with the cross section of the generator's events."""

    def __init__(self, path, info):
        self.info = info
        self.objects = {key.rsplit("/", 1)[1]: obj for key, obj in yoda.read(str(path)).items()
                        if key.startswith(f"/RAW/{ANALYSIS}")}
        events = self.objects["events"]
        self.norm = info["cross_section_pb"] / events.sumW()
        self.n_events = events.numEntries()

    def fractions(self, name):
        """PDG id -> part of the histogram's content, with its binomial error."""
        bins = self.objects[name].bins()
        total = sum(b.sumW() for b in bins)
        entries = sum(b.numEntries() for b in bins)
        return {int(round(b.xMid())): (b.sumW() / total, math.sqrt(max(b.sumW() / total * (1 - b.sumW() / total), 0) / entries))
                for b in bins if b.sumW() > 0} if total > 0 else {}


def test(setup, name, title, description, quantity, value, error, low, high):
    """A common_bench test, as in the neutral-current comparison, under this benchmark's name."""
    t = nc.test(setup, name, title, description, quantity, value, error, low, high)
    t["name"] = f"inclusive_cc_dis_{setup}_{name}"
    return t


def figure(path, setup_name, setup, samples, references, reference_of):
    """Cross section per bin against Q2, x, y of the neutrino; below, each generator over its reference,
    from the neutrino and from the hadronic final state."""
    fig, axes = plt.subplots(3, len(VARIABLES), figsize=(4.6 * len(VARIABLES), 7.4), sharex="col",
                             gridspec_kw={"height_ratios": [2.2, 1, 1], "hspace": 0.07, "wspace": 0.24})
    common = references["common"]
    for column, (name, label, _) in enumerate(VARIABLES):
        top, middle, bottom = axes[0][column], axes[1][column], axes[2][column]
        reference = np.array(common["histograms"][name])
        filled = reference > 0.002 * reference.sum()
        for generator, sample in samples.items():
            own = np.array(references[reference_of.get(generator, generator)]["histograms"][name])
            face = "none" if generator in reference_of else COLOR[generator]
            for axis, histogram in ((middle, name), (bottom, f"{name}_jb")):
                values, errors, edges = sample.histogram(histogram)
                centres = 0.5 * (edges[1:] + edges[:-1])
                keep = filled & (values > 0)
                if histogram == name:
                    top.errorbar(centres[keep], values[keep], yerr=errors[keep], fmt=MARKER[generator], ms=3.5, lw=1,
                                 color=COLOR[generator], mfc=face, label=LABEL[generator])
                axis.errorbar(centres[keep], values[keep] / own[keep], yerr=errors[keep] / own[keep],
                              fmt=MARKER[generator], ms=3.5, lw=1, color=COLOR[generator], mfc=face)
        top.stairs(reference, edges, color=INK, lw=1.1, label="reference, G_F")
        top.set_yscale("log")
        top.set_ylim(0.3 * reference[filled].min(), 2.5 * reference[filled].max())
        top.set_ylabel("σ per bin [pb]", color=INK2)
        for axis, what in ((middle, "neutrino"), (bottom, "JB")):
            axis.axhline(1.0, color=INK, lw=0.8)
            axis.axhspan(1 - SHAPE_TOLERANCE, 1 + SHAPE_TOLERANCE, color=GRID, alpha=0.6, lw=0)
            axis.set_ylim(0.5, 1.5)
            axis.set_ylabel(f"{what} / its reference", color=INK2, fontsize=9)
        bottom.set_xlabel(label, color=INK2)
        indices = np.nonzero(filled)[0]
        bottom.set_xlim(edges[indices[0]], edges[indices[-1] + 1])
        for axis in (top, middle, bottom):
            axis.grid(color=GRID, lw=0.6)
            axis.set_axisbelow(True)
            axis.tick_params(colors=INK2)
            for spine in axis.spines.values():
                spine.set_color(GRID)
    axes[0][0].legend(frameon=False, fontsize=8, labelcolor=INK)
    fig.suptitle(f"{setup_name}: e⁻ p → ν X, {setup['ebeam']}×{setup['hbeam']} GeV, Q² > {setup['q2'][0]:g} GeV², "
                 f"{setup['y'][0]:g} < y < {setup['y'][1]:g}, {setup['pdf']}", fontsize=10, color=INK, y=0.93)
    fig.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(fig)


def coupling(parameters):
    if parameters["coupling"] == "gf":
        return f"G_F = {parameters['gf']:.6g} GeV⁻²"
    alpha = parameters["alpha"]
    return (f"α {'running' if alpha == 'running' else f'= 1/{1 / float(alpha):.2f}'}, "
            f"sin²θ_W = {parameters['sin2w']:g}")


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--setups", required=True)
    parser.add_argument("--setup", required=True)
    parser.add_argument("--binning", required=True)
    parser.add_argument("--results", required=True)
    parser.add_argument("--information", nargs="*", default=[], metavar="SAMPLE:GENERATOR",
                        help="samples (with QED radiation) that get the same numbers against the reference of "
                             "GENERATOR and are drawn, but add no check")
    parser.add_argument("generators", nargs="+")
    args = parser.parse_args()
    reference_of = dict(item.split(":") for item in args.information)
    results = Path(args.results)
    setup = yaml.safe_load(Path(args.setups).read_text())[args.setup]
    binning = json.loads(Path(args.binning).read_text())
    references = {name: json.loads((results / f"reference_{name}.json").read_text()) for name in args.generators + ["common"]}
    samples = {g: Sample(results / f"{g}.yoda", json.loads((results / f"{g}.json").read_text()))
               for g in args.generators + list(reference_of)}
    common = references["common"]

    checked, comparison = [], {"setup": args.setup, "generators": {}, "information": {}}
    tests = checked
    tests.append(test(args.setup, "reference_convergence", "Reference: convergence of the integration",
                      "Relative change of the reference cross section when the grid is halved in both directions",
                      "relative change", max(r["convergence"] for r in references.values()), 0.0, 0.0, CONVERGENCE_MAX))
    comparison["reference"] = {name: {k: r[k] for k in ("cross_section_pb", "cross_section_error_pb", "convergence",
                                                         "incoming", "outgoing", "off_diagonal")}
                               for name, r in references.items()}

    table = ["| generator | σ of the events [pb] | σ fiducial [pb] | its reference [pb] | ratio | hard process / reference | "
             "largest deviation in bins | x shifted | Q² shifted | rejected | unbalanced |",
             "|---|---|---|---|---|---|---|---|---|---|---|"]
    parameter_table = ["| generator | coupling | M_W [GeV] | V_ud, V_us, V_ub, V_cd, V_cs, V_cb | its reference / G_F reference |", "|---|---|---|---|---|"]
    flavour_table = ["| | " + " | ".join(f"{quark(f)} →" for f in (2, 4, -1, -3, -5)) + " | changes generation |", "|---|" + "---|" * 6,
                     "| reference, G_F, diagonal CKM | " + " | ".join(f"{common['incoming'].get(str(f), 0):.4f}" for f in (2, 4, -1, -3, -5))
                     + f" | {common['off_diagonal']:.4f} |"]
    jb_table = ["| generator | σ fiducial, JB [pb] | JB / neutrino | in both / neutrino | ⟨y_JB / y⟩ | ⟨Q²_JB / Q²⟩ | ⟨n charged⟩ |",
                "|---|---|---|---|---|---|---|"]
    details = []
    for generator, sample in samples.items():
        reference = references[reference_of.get(generator, generator)]
        name = LABEL[generator]
        # the checks of a sample that is shown for information are not counted
        tests = checked if generator not in reference_of else []
        parameters = sample.info["parameters"]
        # the analysis and the reference must bin alike
        for variable, (n, low, high) in binning["histograms"].items():
            edges = sample.histogram(variable)[2]
            if len(edges) != n + 1 or abs(edges[0] - low) > 1e-9 or abs(edges[-1] - high) > 1e-9:
                raise SystemExit(f"{generator}: histogram {variable} of the analysis is not binned as binning.json")
        sigma, error = sample.counter("sigma_fiducial")
        ratio, ratio_error = sigma / reference["cross_section_pb"], error / reference["cross_section_pb"]
        tests.append(test(args.setup, f"{generator}_cross_section", f"{name}: fiducial cross section / reference",
                          f"Fiducial cross section of {name} (kinematics from the neutrino) over the leading-order reference "
                          f"with the same PDF set and the generator's electroweak parameters ({coupling(parameters)})",
                          "ratio", ratio, ratio_error, 1 - SIGMA_TOLERANCE, 1 + SIGMA_TOLERANCE))
        worst, shapes = (0.0, 0.0, None, None), {}
        for variable, _, symbol in VARIABLES:
            values, errors, edges = sample.histogram(variable)
            rows, candidate = shape(values, errors, np.array(reference["histograms"][variable]), edges)
            shapes[variable] = rows
            if worst[2] is None or abs(candidate[0]) - N_SIGMA * candidate[1] > abs(worst[0]) - N_SIGMA * worst[1]:
                worst = (*candidate, symbol)
        tests.append(test(args.setup, f"{generator}_shape", f"{name}: cross section in bins of Q², x, y / reference",
                          f"Largest deviation from 1 of {name} over its reference in {N_GROUPS} groups of bins of each of "
                          "log Q², log x and y of the neutrino",
                          "ratio − 1", worst[0], worst[1], -SHAPE_TOLERANCE, SHAPE_TOLERANCE))
        recorded = sample.counter("recorded")[0]
        fractions = {}
        for counter, maximum, symbol, what in (("x_shifted", X_SHIFTED_MAX, "x", "parton momentum fraction"),
                                               ("q2_shifted", Q2_SHIFTED_MAX, "Q²", "scale squared")):
            value, value_error = sample.counter(counter)
            fraction = value / recorded if recorded > 0 else float("nan")
            fraction_error = value_error / recorded if recorded > 0 else float("nan")
            fractions[counter] = fraction
            tests.append(test(args.setup, f"{generator}_neutrino_{counter.split('_')[0]}",
                              f"{name}: neutrino {symbol} against the recorded hard process",
                              f"Part of the fiducial events of {name} whose {symbol} from the scattered neutrino is more than "
                              f"2% from the {what} recorded for the hard process (GenPdfInfo)",
                              "fraction", fraction, fraction_error, 0.0, maximum))
        # flavours at the W vertex: incoming quark, and the part changing generation
        incoming = sample.fractions("quark_in")
        found, found_error = sample.counter("quark_line")
        off = sample.counter("off_diagonal")[0] / found if found > 0 else float("nan")
        off_error = math.sqrt(max(off * (1 - off), 0) / max(sample.objects["quark_line"].numEntries(), 1)) if found > 0 else float("nan")
        deviations = [(off - reference["off_diagonal"], off_error, "changing generation")]
        for flavour, expected in reference["incoming"].items():
            value, value_error = incoming.get(int(flavour), (0.0, 0.0))
            deviations.append((value - expected, value_error, f"incoming {quark(flavour)}"))
        if found > 0:
            flavour_worst = max(deviations, key=lambda d: abs(d[0]) - N_SIGMA * d[1])
        else:
            flavour_worst = (float("nan"), float("nan"), "no quark line found")
        tests.append(test(args.setup, f"{generator}_flavour", f"{name}: quark flavours at the W vertex",
                          f"Largest difference between {name} and its reference in the parts of the fiducial cross section "
                          "by incoming quark flavour and in the part where the quark changes generation",
                          "difference of fractions", flavour_worst[0], flavour_worst[1], -FLAVOUR_TOLERANCE, FLAVOUR_TOLERANCE))
        rejected = sample.info.get("rejected_fraction", float("nan"))
        tests.append(test(args.setup, f"{generator}_rejected", f"{name}: rejected hard-process events",
                          f"Part of the events of the hard process that {name} did not turn into a written event",
                          "fraction", rejected, 0.0, 0.0, REJECTED_MAX))
        unbalanced = sample.counter("unbalanced")[0] / sigma
        tests.append(test(args.setup, f"{generator}_momentum", f"{name}: four-momentum conservation",
                          f"Part of the fiducial cross section of {name} in events whose final state misses the beams' "
                          "four-momentum by more than 10⁻⁴ √s", "fraction", unbalanced, 0.0, 0.0, UNBALANCED_MAX))

        hard, hard_error = sample.counter("sigma_fiducial_rec")
        jb, jb_error = sample.counter("sigma_fiducial_jb")
        both = sample.counter("sigma_fiducial_both")[0]
        y_ratio, q2_ratio = sample.counter("sum_y_ratio")[0] / sigma, sample.counter("sum_q2_ratio")[0] / sigma
        n_charged = sample.counter("sum_charged")[0] / sigma
        own_over_common = reference["cross_section_pb"] / common["cross_section_pb"]
        comparison["information" if generator in reference_of else "generators"][generator] = {
            "version": sample.info.get("version"), "parameters": parameters,
            "cross_section_events_pb": sample.info["cross_section_pb"],
            "cross_section_events_error_pb": sample.info.get("cross_section_error_pb"),
            "cross_section_matrix_element_pb": sample.info.get("cross_section_matrix_element_pb"),
            "cross_section_fiducial_pb": sigma, "cross_section_fiducial_error_pb": error,
            "reference_pb": reference["cross_section_pb"], "ratio": ratio, "ratio_error": ratio_error,
            "reference_over_common": own_over_common, "ratio_to_common": ratio * own_over_common,
            "hard_process_ratio": hard / reference["cross_section_pb"], "hard_process_ratio_error": hard_error / reference["cross_section_pb"],
            "shape": shapes, "x_shifted": fractions["x_shifted"], "q2_shifted": fractions["q2_shifted"],
            "recorded_fraction": recorded / sigma, "rejected": rejected, "unbalanced": unbalanced,
            "incoming": {str(k): v[0] for k, v in incoming.items()}, "off_diagonal": off,
            "outgoing": {str(k): v[0] for k, v in sample.fractions("quark_out").items()},
            "flavour_worst": {"difference": flavour_worst[0], "error": flavour_worst[1], "what": flavour_worst[2]},
            "jb_fiducial_pb": jb, "jb_fiducial_error_pb": jb_error, "jb_over_neutrino": jb / sigma, "jb_both_over_neutrino": both / sigma,
            "mean_y_ratio": y_ratio, "mean_q2_ratio": q2_ratio, "mean_charged": n_charged, "events": sample.n_events,
        }
        table.append(f"| {name} {sample.info.get('version', '')}{' (not checked)' if generator in reference_of else ''} | "
                     f"{sample.info['cross_section_pb']:.4g} | "
                     f"{sigma:.4g} ± {error:.2g} | {reference['cross_section_pb']:.4g} | {ratio:.4f} ± {ratio_error:.4f} | "
                     f"{hard / reference['cross_section_pb']:.4f} | "
                     f"{worst[0]:+.3f} ± {worst[1]:.3f} ({worst[3]} {edge(worst[2]['low'])} to {edge(worst[2]['high'])}) | "
                     f"{fractions['x_shifted']:.3f} | {fractions['q2_shifted']:.4f} | {rejected:.4f} | {unbalanced:.2g} |")
        if generator not in reference_of:
            parameter_table.append(f"| {name} | {coupling(parameters)} | {parameters['mw']:g} | "
                                   + ", ".join(f"{v:.4g}" for v in parameters["ckm"]) + f" | {own_over_common:.4f} |")
        flavour_table.append(f"| {name} | " + " | ".join(f"{incoming.get(f, (0.0, 0.0))[0]:.4f}" for f in (2, 4, -1, -3, -5))
                             + f" | {off:.4f} |")
        flavour_table.append(f"| its reference | " + " | ".join(f"{reference['incoming'].get(str(f), 0):.4f}" for f in (2, 4, -1, -3, -5))
                             + f" | {reference['off_diagonal']:.4f} |")
        jb_table.append(f"| {name} | {jb:.4g} ± {jb_error:.2g} | {jb / sigma:.4f} | {both / sigma:.4f} | {y_ratio:.4f} | {q2_ratio:.4f} | {n_charged:.2f} |")
        details.append(f"**{name}**, ratio to its reference in groups of bins (neutrino):")
        details.append("")
        details.append("| variable | " + " | ".join(f"group {i + 1}" for i in range(N_GROUPS)) + " |")
        details.append("|---|" + "---|" * N_GROUPS)
        for variable, label, _ in VARIABLES:
            cells = [f"{r['ratio']:.3f} ± {r['error']:.3f}<br>{edge(r['low'])} to {edge(r['high'])}" for r in shapes[variable]]
            details.append(f"| {label} | " + " | ".join(cells + [""] * (N_GROUPS - len(cells))) + " |")
        details.append("")

    figure(results / "cross_sections.png", args.setup, setup, samples, references, reference_of)

    tests = checked
    n_pass = sum(t["result"] == "pass" for t in tests)
    lines = [f"# Inclusive charged-current DIS, {args.setup}", "",
             f"e⁻ p → ν X at {setup['ebeam']}×{setup['hbeam']} GeV, Q² > {setup['q2'][0]:g} GeV², "
             f"{setup['y'][0]:g} < y < {setup['y'][1]:g}, W² > {setup['w2']:g} GeV², PDF set {setup['pdf']}.", "",
             f"**{n_pass} of {len(tests)} checks pass.**", "",
             f"Reference (leading order, {common['flavours']} massless flavours, scale Q², Fermi constant, diagonal CKM): "
             f"{common['cross_section_pb']:.5g} pb (integration converged to {common['convergence']:.1e}). Each generator is "
             "compared with the reference that has its own electroweak parameters:", ""]
    lines += parameter_table + [""] + table + [
        "",
        "σ of the events: what the generator reports for the events it wrote. σ fiducial: from the scattered neutrino. "
        "Hard process / reference: the fiducial cross section when Q², x, y are taken from the scale and the parton momentum "
        "fraction the generator records (GenPdfInfo). x shifted, Q² shifted: part of the fiducial events whose neutrino x (Q²) "
        "is more than 2% from the recorded one. Rejected: part of the hard-process events the generator did not write."
        + (" Open markers and \"not checked\": " + ", ".join(LABEL[g] for g in reference_of)
           + ", against the Born reference of the same generator, for information; Q², x, y are those of the neutrino, "
           "whatever was radiated." if reference_of else ""), "",
        "![cross sections](cross_sections.png)", "",
        "Points: generators; line: reference with the Fermi constant. Lower panels: each generator over its own reference, "
        f"with Q², x, y from the neutrino and from the hadronic final state (JB); band: ±{SHAPE_TOLERANCE:.0%}.", "",
        "## Quark flavours at the W vertex", "",
        "Parts of the fiducial cross section by incoming quark, and the part where the quark changes generation "
        "(u–s, u–b, c–d, c–b):", ""]
    lines += flavour_table + ["", "## Hadronic final state (Jacquet–Blondel)", "",
                              f"From all particles but neutrinos within |η| < {setup['eta']:g}: y = Σ(E − p_z) / 2E_e, Q² = p_T² / (1 − y), "
                              "x = Q² / (s y). No check; the reference does not predict these numbers.", ""]
    lines += jb_table + ["",
                         "JB / neutrino: fiducial cross section with the fiducial range applied to the JB variables over the one from "
                         "the neutrino. In both: events inside both ranges. ⟨…⟩: mean over the events in the neutrino's range.", ""]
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
