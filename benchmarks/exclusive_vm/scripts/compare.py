#!/usr/bin/env python3
"""One setup: coherent e+A -> e' A' V of Sartre against eSTARlight, in the setup's fiducial range.

Reads the four samples of the setup (each generator on e+A and on e+p), weights every event with
(printed cross section) / (generated events), and compares
  * the coherent cross section in the fiducial range (Q2 and y of setups.yml), and where x_pomeron < 0.01;
  * its dependence on Q2, W and |t|;
  * each generator's nuclear ratio sigma(eA, coherent) / sigma(ep, elastic) against Q2, where x_pomeron < 0.01
    (there eSTARlight's coherence-length cut is inactive, and without absorption the ratio is flat);
  * eSTARlight against the reference calculation of its formulae (estarlight_model.py), which then
    says what each ingredient of that calculation is worth;
  * eSTARlight's e+A cross section without absorption (SELECT_IMPULSE_VM = 1) against A^2 times its
    own forward e+p cross section, which it must equal whatever the model of absorption.

Writes report.md, tests.json (common_bench test format), comparison.json, cross_sections.png and
nuclear_ratio.png to --out.
  compare.py --setups benchmarks/exclusive_vm/setups.yml --setup eAu_phi_9x100 \
             --sim sim_output/exclusive_vm/eAu_phi_9x100 --out results/exclusive_vm/eAu_phi_9x100
"""
import argparse
import json
import math
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402

from estarlight_model import MP, Model, Options  # noqa: E402
from events import BRANCHING, PID, electron_gamma, estarlight_printed, hadron_gamma, read_estarlight, read_sartre  # noqa: E402

# --- the checks
CLOSURE_TOLERANCE = 0.02        # reference calculation against the cross section eSTARlight prints
IMPULSE_TOLERANCE = 0.05        # eSTARlight without absorption against A^2 times its forward e+p cross section
W_TRANSPARENCY = 30.0           # W [GeV] of the transparency table
RATIO_BAND = (0.5, 2.0)         # Sartre / eSTARlight, coherent cross section in the fiducial range
SHAPE_BAND = (0.5, 2.0)         # that ratio in the highest Q2 bin over the lowest
NUCLEAR_RATIO_MIN = 0.8         # sigma(eA)/sigma(ep) in the highest Q2 bin over the lowest: must not fall
N_SIGMA = 2.0                   # a check passes when its band is reached within this many standard errors
SMALL_X = 0.01                  # x_pomeron below which the dipole model is meant to hold

N_Q2_BINS = 5
W_STEP, T_STEP, T_MAX = 5.0, 0.0025, 0.1
N_ENERGY = 1500                 # photon-energy points of the reference calculation
SYMBOL = {"phi": "φ", "jpsi": "J/ψ"}

# Sartre, eSTARlight, and eSTARlight's formulae with the Q2 factor under a square root
COLOR = {"sartre": "#2a78d6", "estarlight": "#eb6834", "sqrt": "#1baf7b"}
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e1e0d9"
LABEL = {"sartre": "Sartre", "estarlight": "eSTARlight"}

VARIANTS = [  # label, what changes against the generator's calculation
    ("as coded: σ(VN) → F σ(VN)", {}),
    ("σ(VN) → √F σ(VN)", {"q2_on_sigma_vn": "sqrt"}),
    ("σ(VN) → M²/(M²+Q²) σ(VN), rest of F on the γ*→V vertex", {"q2_on_sigma_vn": "dipole"}),
    ("σ(VN) as at Q² = 0, F on σ(γA → VA)", {"q2_on_sigma_vn": "nucleus"}),
    ("as coded, converged t integral", {"t_integral": "fine"}),
    ("as coded, no coherence-length cut", {"coherence_cut": False}),
    ("as coded, classical Glauber", {"glauber": "classical"}),
    ("as coded, no absorption", {"glauber": "impulse"}),
    ("√F, no absorption (= A² × forward e+p)", {"q2_on_sigma_vn": "sqrt", "glauber": "impulse"}),
]
SPLITS = [("as coded: S = F, V = 1", "linear"), ("S = √F, V = 1", "sqrt"),
          ("S = M²/(M²+Q²), V² = F/S²", "dipole"), ("S = 1, V² = F", "nucleus")]


def style_axes(ax):
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(labelsize=8, colors=INK2)
    for spine in ax.spines.values():
        spine.set_color("#c3c2b7")


def cross_section(sample, mask):
    """Cross section [nb] of the events in mask and its statistical error."""
    count = int(np.count_nonzero(mask))
    return sample["weight_nb"] * count, sample["weight_nb"] * math.sqrt(count)


def binned(sample, mask, values, edges):
    counts = np.histogram(values[mask], edges)[0]
    return sample["weight_nb"] * counts, sample["weight_nb"] * np.sqrt(counts)


def ratio(a, a_err, b, b_err):
    """a/b with its error; nan where either is empty."""
    a, a_err, b, b_err = (np.asarray(v, float) for v in (a, a_err, b, b_err))
    with np.errstate(divide="ignore", invalid="ignore"):
        value = np.where((a > 0) & (b > 0), a / b, np.nan)
        error = value * np.sqrt((a_err / a) ** 2 + (b_err / b) ** 2)
    return value, error


def within(value, error, band):
    """True when [band] is reached within N_SIGMA errors of the value."""
    low, high = band
    return bool(value + N_SIGMA * error >= low and (high is None or value - N_SIGMA * error <= high))


def table_grids(path):
    """Axes of Sartre's amplitude tables from tableInspector output: first bin centre and number of bins."""
    grids = []
    for block in Path(path).read_text().split("Table ID")[1:]:
        grid = {}
        for name, low, high, bins, scale in re.findall(
                r"\b(Q2|W2|t) = \[([0-9.eE+-]+), ([0-9.eE+-]+); bins = (\d+); (lin|log)\]", block):
            low, high, bins = float(low), float(high), int(bins)
            if name == "t":
                low, high = sorted((abs(low), abs(high)))
            first = math.sqrt(low * (high / low) ** (1 / bins)) if scale == "log" else low + 0.5 * (high - low) / bins
            grid[name] = {"low": low, "high": high, "bins": bins, "scale": scale, "first_centre": first,
                          "step": None if scale == "log" else (high - low) / bins}
        file = re.search(r"file = (\S+)", block)
        grid["file"] = file.group(1) if file else "?"
        grids.append(grid)
    return grids


def number(value, error=None, spec=".3g"):
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return "–"
    return f"{value:{spec}}" + (f" ± {error:.2g}" if error is not None else "")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--setups", required=True, help="setups.yml")
    parser.add_argument("--setup", required=True)
    parser.add_argument("--sim", required=True, help="sim_output/exclusive_vm/<setup>")
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    setup = yaml.safe_load(Path(args.setups).read_text())[args.setup]
    sim, out = Path(args.sim), Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    target, meson = setup["target"], setup["meson"]
    q2_range, y_range = tuple(setup["q2"]), tuple(setup["y"])
    gammas = electron_gamma(setup["ebeam"]), hadron_gamma(setup["hbeam"])
    model = {"eA": Model(PID[meson], target["Z"], target["A"], *gammas), "ep": Model(PID[meson], 1, 1, *gammas)}
    process = f"e + {target['name']} → e′ {target['name']}′ {SYMBOL[meson]}"

    samples = {}
    for system in ("eA", "ep"):
        samples["sartre", system] = read_sartre(sim / f"sartre_{system}" / "sartre.root", sim / f"sartre_{system}" / "sartre.log")
        samples["estarlight", system] = read_estarlight(sim / f"estarlight_{system}" / "slight.out",
                                                        sim / f"estarlight_{system}" / "slight.log", model[system])
    fiducial = {key: (s["q2"] >= q2_range[0]) & (s["q2"] < q2_range[1]) & (s["y"] > y_range[0]) & (s["y"] < y_range[1])
                & s["coherent"] for key, s in samples.items()}
    generators = ("sartre", "estarlight")

    # --- integrated cross sections
    sigma = {key: cross_section(samples[key], fiducial[key]) for key in samples}
    sigma_small_x = {g: cross_section(samples[g, "eA"], fiducial[g, "eA"] & (samples[g, "eA"]["xpom"] < SMALL_X)) for g in generators}
    ratio_fiducial = ratio(*sigma["sartre", "eA"], *sigma["estarlight", "eA"])
    ratio_small_x = ratio(*sigma_small_x["sartre"], *sigma_small_x["estarlight"])
    ratio_ep = ratio(*sigma["sartre", "ep"], *sigma["estarlight", "ep"])

    # --- differential cross sections
    q2_edges = np.geomspace(*q2_range, N_Q2_BINS + 1)
    w_max = math.sqrt(model["eA"].s)
    w_edges = np.arange(0.0, w_max + W_STEP, W_STEP)
    t_edges = np.arange(0.0, T_MAX + 0.5 * T_STEP, T_STEP)
    spectra = {}
    for key, sample in samples.items():
        spectra[key] = {"q2": binned(sample, fiducial[key], sample["q2"], q2_edges),
                        "w": binned(sample, fiducial[key], sample["w"], w_edges),
                        "t": binned(sample, fiducial[key], -sample["t"], t_edges)}
    ratio_q2 = ratio(*spectra["sartre", "eA"]["q2"], *spectra["estarlight", "eA"]["q2"])
    with np.errstate(invalid="ignore"):
        shape = ratio(ratio_q2[0][-1], ratio_q2[1][-1], ratio_q2[0][0], ratio_q2[1][0])
    small_x = {key: binned(s, fiducial[key] & (s["xpom"] < SMALL_X), s["q2"], q2_edges) for key, s in samples.items()}
    nuclear = {g: ratio(*small_x[g, "eA"], *small_x[g, "ep"]) for g in generators}
    nuclear_slope = {g: ratio(nuclear[g][0][-1], nuclear[g][1][-1], nuclear[g][0][0], nuclear[g][1][0]) for g in generators}

    # --- reference calculation of eSTARlight's formulae
    as_coded = Options()
    closure_model = model["eA"].cross_section(q2_range, as_coded)
    closure = closure_model / samples["estarlight", "eA"]["sigma_nb"]
    variants = [(label, model["eA"].cross_section(q2_range, as_coded.but(**changes), y_range=y_range)) for label, changes in VARIANTS]
    reference = variants[0][1]
    fine_q2 = np.geomspace(*q2_range, 31)
    fine_w = np.arange(0.0, w_max + 2.5, 2.5)
    curves = {}
    for name, options in (("coded", as_coded), ("sqrt", as_coded.but(q2_on_sigma_vn="sqrt")),
                          ("frozen", as_coded.but(q2_on_sigma_vn="nucleus")),
                          ("impulse", as_coded.but(q2_on_sigma_vn="sqrt", glauber="impulse"))):
        def calculate(bins, system="eA", options=options, xpom_max=None):
            return model[system].cross_section(q2_range, options, y_range=y_range, xpom_max=xpom_max, bins=bins, n_energy=N_ENERGY)

        curves[name] = {"q2": calculate(("q2", fine_q2)), "w": calculate(("w", fine_w)), "q2_coarse": calculate(("q2", q2_edges)),
                        "q2_small_x": calculate(("q2", fine_q2), xpom_max=SMALL_X)}
    model_ep = {"q2_small_x": calculate(("q2", fine_q2), "ep", as_coded, SMALL_X), "total": calculate(None, "ep", as_coded)}
    sqrt_total = dict(variants)[VARIANTS[1][0]]

    # --- eSTARlight without absorption: forward coherent production on A free nucleons is A^2 times the nucleon's
    impulse_printed = estarlight_printed(sim / "estarlight_eA_impulse" / "slight.log")
    impulse_expected = model["eA"].cross_section(q2_range, as_coded.but(q2_on_sigma_vn="sqrt", glauber="impulse"))
    impulse_ratio = impulse_printed / impulse_expected
    q2_points = np.sqrt(q2_edges[1:] * q2_edges[:-1])
    w_transparency = min(W_TRANSPARENCY, 0.5 * w_max)
    transparency = [(label, model["eA"].transparency(w_transparency, q2_points, as_coded.but(q2_on_sigma_vn=name)),
                     model["eA"].transparency(w_transparency, q2_points, as_coded.but(q2_on_sigma_vn=name, glauber="impulse")))
                    for label, name in SPLITS]
    ratio_sartre_sqrt = sigma["sartre", "eA"][0] / sqrt_total

    # --- Sartre's table grid against the generated range
    sartre = samples["sartre", "eA"]
    grids = table_grids(sim / "sartre_eA" / "tables.txt")
    w2_first = min(g["W2"]["first_centre"] for g in grids)
    w2_step = min(g["W2"]["step"] for g in grids if g["W2"]["step"])
    t_first = min(g["t"]["first_centre"] for g in grids)
    coherent_total = cross_section(sartre, fiducial["sartre", "eA"])[0]
    below_w2 = cross_section(sartre, fiducial["sartre", "eA"] & (sartre["w"] ** 2 < w2_first))[0] / coherent_total
    below_t = cross_section(sartre, fiducial["sartre", "eA"] & (-sartre["t"] < t_first))[0] / coherent_total
    grid_points = int(np.count_nonzero(w2_first + w2_step * np.arange(1000) < model["eA"].s))
    large_x = {g: 1 - sigma_small_x[g][0] / sigma[g, "eA"][0] for g in generators}

    # --- tests
    def test(name, title, description, quantity, target_value, value, passed, verdict):
        return {"name": f"exclusive_vm_{args.setup}_{name}", "title": f"{args.setup}: {title}", "description": description,
                "quantity": quantity, "target": target_value, "value": value, "weight": 1.0,
                "result": "pass" if passed else "fail", "verdict": verdict}

    band = f"{RATIO_BAND[0]:g}–{RATIO_BAND[1]:g}"
    tests = [
        test("estarlight_closure", "reference calculation reproduces eSTARlight",
             f"eSTARlight's formulae integrated independently over the generated range, over the cross section eSTARlight prints; within {CLOSURE_TOLERANCE:.0%}",
             "reference / eSTARlight", 1.0, closure, abs(closure - 1) < CLOSURE_TOLERANCE,
             "agree" if abs(closure - 1) < CLOSURE_TOLERANCE else "differ"),
        test("ratio_fiducial", "coherent cross section, Sartre / eSTARlight",
             f"coherent e+A cross section in the fiducial range; within {band}",
             "Sartre / eSTARlight", 1.0, float(ratio_fiducial[0]), within(*ratio_fiducial, RATIO_BAND),
             "agree" if within(*ratio_fiducial, RATIO_BAND) else "differ"),
        test("ratio_q2_dependence", "Q2 dependence of Sartre / eSTARlight",
             f"Sartre / eSTARlight in the highest Q2 bin over the lowest; within {SHAPE_BAND[0]:g}–{SHAPE_BAND[1]:g}",
             "double ratio", 1.0, float(shape[0]), within(*shape, SHAPE_BAND),
             "agree" if within(*shape, SHAPE_BAND) else "differ"),
    ]
    ok = abs(impulse_ratio - 1) < IMPULSE_TOLERANCE
    tests.append(test("estarlight_impulse_limit", "eSTARlight without absorption is A² times its e+p",
                      "eSTARlight e+A cross section with SELECT_IMPULSE_VM = 1 over A² times its forward e+p cross "
                      f"section through its nuclear form factor (reference calculation); within {IMPULSE_TOLERANCE:.0%}",
                      "eSTARlight / expectation", 1.0, impulse_ratio, ok, "consistent" if ok else "inconsistent"))
    for g in generators:
        ok = within(*nuclear_slope[g], (NUCLEAR_RATIO_MIN, None))
        tests.append(test(f"{g}_nuclear_ratio", f"{LABEL[g]}: nuclear ratio does not fall with Q2",
                          f"σ(eA, coherent)/σ(ep) where x_pomeron < {SMALL_X:g}, highest Q2 bin over the lowest; at least {NUCLEAR_RATIO_MIN:g} "
                          "(absorption weakens as the dipole shrinks)",
                          "double ratio", 1.0, float(nuclear_slope[g][0]), ok, "flat or rising" if ok else "falls"))
    (out / "tests.json").write_text(json.dumps({"tests": tests}, indent=1))

    comparison = {
        "setup": args.setup, "process": process, "q2_range": q2_range, "y_range": y_range,
        "events": {f"{g}_{s}": len(samples[g, s]["q2"]) for g, s in samples},
        "printed_nb": {f"{g}_{s}": samples[g, s]["sigma_nb"] for g, s in samples},
        "fiducial_nb": {f"{g}_{s}": sigma[g, s] for g, s in samples},
        "small_x_nb": sigma_small_x,
        "ratio_fiducial": ratio_fiducial, "ratio_small_x": ratio_small_x, "ratio_ep": ratio_ep,
        "q2_edges": q2_edges, "ratio_q2": ratio_q2, "ratio_q2_last_over_first": shape,
        "nuclear_ratio": nuclear, "nuclear_ratio_last_over_first": nuclear_slope,
        "reference": {"closure": closure, "variants_nb": dict(variants), "ep_nb": model_ep["total"],
                      "sartre_over_sqrt": ratio_sartre_sqrt},
        "impulse_limit": {"estarlight_nb": impulse_printed, "expected_nb": impulse_expected, "ratio": impulse_ratio},
        "transparency": {"w": w_transparency, "q2": q2_points,
                         "rows": {label: {"glauber": t, "no_absorption": t0} for label, t, t0 in transparency}},
        "sartre_tables": {"grids": grids, "fraction_below_first_w2_centre": below_w2,
                          "fraction_below_first_t_centre": below_t, "w2_grid_points_in_range": grid_points},
        "sartre_coherent_fraction": float(np.mean(sartre["coherent"])),
    }
    (out / "comparison.json").write_text(json.dumps(
        comparison, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else [v.tolist() if hasattr(v, "tolist") else v for v in o]))

    # --- figure: cross sections against Q2, W and |t|
    fig, axes = plt.subplots(2, 3, figsize=(16, 7.2), facecolor="#fcfcfb", sharex="col",
                             gridspec_kw={"height_ratios": [3, 1.25], "hspace": 0.06, "wspace": 0.24})
    panels = (("q2", q2_edges, fine_q2, "Q² [GeV²]", "dσ/dQ² [nb/GeV²]"),
              ("w", w_edges, fine_w, "W [GeV]", "dσ/dW [nb/GeV]"),
              ("t", t_edges, None, "|t| [GeV²]", "dσ/d|t| [nb/GeV²]"))
    for column, (variable, edges, fine, x_label, y_label) in enumerate(panels):
        top, bottom = axes[0][column], axes[1][column]
        widths, centres = np.diff(edges), 0.5 * (edges[1:] + edges[:-1])
        if variable == "q2":
            centres = np.sqrt(edges[1:] * edges[:-1])
        for g in generators:
            values, errors = (v / widths for v in spectra[g, "eA"][variable])
            shown = values > 0
            top.stairs(np.where(shown, values, np.nan), edges, color=COLOR[g], lw=1.2, alpha=0.55)
            top.errorbar(centres[shown], values[shown], errors[shown], fmt="o", ms=4, color=COLOR[g], lw=1.2,
                         mec="#fcfcfb", mew=0.6, label=LABEL[g])
        if fine is not None:
            fine_centres = np.sqrt(fine[1:] * fine[:-1]) if variable == "q2" else 0.5 * (fine[1:] + fine[:-1])
            for name, color, style, label in (("coded", INK, (0, (4, 2)), "eSTARlight formulae, as coded"),
                                              ("sqrt", COLOR["sqrt"], "-", "eSTARlight formulae, √ of the Q² factor in σ(VN)")):
                curve = curves[name][variable] / np.diff(fine)
                top.plot(fine_centres[curve > 0], curve[curve > 0], color=color, ls=style, lw=1.6 if name == "sqrt" else 1.0, label=label)
        top.set_yscale("log")
        top.set_ylabel(y_label, fontsize=9, color=INK)
        style_axes(top)
        value, error = ratio(*spectra["sartre", "eA"][variable], *spectra["estarlight", "eA"][variable])
        shown = np.isfinite(value)
        bottom.axhspan(*RATIO_BAND, color=GRID, alpha=0.6, lw=0)
        bottom.axhline(1.0, color=INK2, lw=0.8)
        bottom.errorbar(centres[shown], value[shown], error[shown], fmt="o", ms=4, color=INK, lw=1.1, label="Sartre / eSTARlight")
        if variable == "q2":
            value, error = ratio(*spectra["sartre", "eA"]["q2"], curves["sqrt"]["q2_coarse"], 0 * curves["sqrt"]["q2_coarse"])
            bottom.errorbar(centres, value, error, fmt="s", ms=4, color=COLOR["sqrt"], lw=1.1, label="Sartre / formulae with √")
            top.set_xscale("log")
            bottom.legend(fontsize=7.5, frameon=False, ncol=2, loc="lower left")
        bottom.set_yscale("log")
        low, high = bottom.get_ylim()
        bottom.set_ylim(min(low, 0.1), max(high, 10.0))
        bottom.set_ylabel("ratio", fontsize=9, color=INK)
        bottom.set_xlabel(x_label, fontsize=9, color=INK)
        style_axes(bottom)
    axes[0][0].legend(fontsize=8, frameon=False, loc="lower left")
    fig.suptitle(f"{process}, {setup['ebeam']}×{setup['hbeam']} GeV: coherent cross section, "
                 f"{q2_range[0]:g} < Q² < {q2_range[1]:g} GeV², {y_range[0]:g} < y < {y_range[1]:g}",
                 fontsize=11, color=INK, x=0.125, ha="left", y=0.94)
    fig.savefig(out / "cross_sections.png", dpi=110, bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)

    # --- figure: nuclear ratio against Q2
    fig, ax = plt.subplots(figsize=(7.6, 4.8), facecolor="#fcfcfb")
    q2_centres = np.sqrt(q2_edges[1:] * q2_edges[:-1])
    fine_centres = np.sqrt(fine_q2[1:] * fine_q2[:-1])
    with np.errstate(divide="ignore", invalid="ignore"):
        ax.plot(fine_centres, curves["impulse"]["q2_small_x"] / model_ep["q2_small_x"], color=INK2, lw=1.0, ls=(0, (1, 2)),
                label="eSTARlight formulae, √ and no absorption")
        ax.plot(fine_centres, curves["sqrt"]["q2_small_x"] / model_ep["q2_small_x"], color=COLOR["sqrt"], lw=1.6,
                label="eSTARlight formulae, √ of the Q² factor in σ(VN)")
        ax.plot(fine_centres, curves["frozen"]["q2_small_x"] / model_ep["q2_small_x"], color=INK2, lw=1.0, ls=(0, (5, 1, 1, 1)),
                label="eSTARlight formulae, absorption as at Q² = 0")
        ax.plot(fine_centres, curves["coded"]["q2_small_x"] / model_ep["q2_small_x"], color=INK, lw=1.0, ls=(0, (4, 2)),
                label="eSTARlight formulae, as coded")
    for g in generators:
        value, error = nuclear[g]
        shown = np.isfinite(value)
        ax.errorbar(q2_centres[shown], value[shown], error[shown], fmt="o", ms=5, color=COLOR[g], lw=1.2,
                    mec="#fcfcfb", mew=0.6, label=LABEL[g])
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Q² [GeV²]", fontsize=9, color=INK)
    ax.set_ylabel(f"σ(e{target['name']}, coherent) / σ(ep)", fontsize=9, color=INK)
    ax.set_title(f"Nuclear ratio, {SYMBOL[meson]}, {setup['ebeam']}×{setup['hbeam']} GeV, "
                 f"{y_range[0]:g} < y < {y_range[1]:g}, " + r"$x_{\mathbb{P}}$" + f" < {SMALL_X:g}", fontsize=10, color=INK, loc="left")
    ax.legend(fontsize=8, frameon=False)
    style_axes(ax)
    fig.savefig(out / "nuclear_ratio.png", dpi=110, bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)

    # --- report
    n_pass = sum(t["result"] == "pass" for t in tests)
    decay, branching = BRANCHING[meson]
    estarlight = samples["estarlight", "eA"]
    md = [f"# {args.setup}", "",
          f"{process}, {setup['ebeam']} GeV on {setup['hbeam']} GeV per nucleon. Fiducial range: "
          f"{q2_range[0]:g} < Q² < {q2_range[1]:g} GeV², {y_range[0]:g} < y < {y_range[1]:g}, coherent events. "
          f"Sartre: {setup['sartre']['model']} {setup['sartre']['parameter_set']}, real-amplitude correction "
          f"{'on' if setup['sartre']['real_amplitude'] else 'off'}, skewedness correction "
          f"{'on' if setup['sartre']['skewedness'] else 'off'}, λ ≤ {setup['sartre']['max_lambda']:g}. eSTARlight: coherent narrow resonance, quantum Glauber. "
          f"{len(sartre['q2'])} Sartre and {len(estarlight['q2'])} eSTARlight events per sample.", "",
          f"**{n_pass} of {len(tests)} checks pass.**", "",
          "| check | value | passes when | verdict |", "|---|---|---|---|",
          f"| reference calculation / eSTARlight, generated range | {closure:.4f} | within {CLOSURE_TOLERANCE:.0%} of 1 | {tests[0]['verdict']} |",
          f"| Sartre / eSTARlight, fiducial | {number(*ratio_fiducial)} | {band} | {tests[1]['verdict']} |",
          f"| Sartre / eSTARlight, highest Q² bin over lowest | {number(*shape)} | {SHAPE_BAND[0]:g}–{SHAPE_BAND[1]:g} | {tests[2]['verdict']} |",
          f"| eSTARlight without absorption / (A² × its e+p), generated range | {impulse_ratio:.3g} | within {IMPULSE_TOLERANCE:.0%} of 1 | {tests[3]['verdict']} |",
          f"| Sartre: σ(eA)/σ(ep) at x_ℙ < {SMALL_X:g}, highest Q² bin over lowest | {number(*nuclear_slope['sartre'])} | ≥ {NUCLEAR_RATIO_MIN:g} | {tests[4]['verdict']} |",
          f"| eSTARlight: σ(eA)/σ(ep) at x_ℙ < {SMALL_X:g}, highest Q² bin over lowest | {number(*nuclear_slope['estarlight'])} | ≥ {NUCLEAR_RATIO_MIN:g} | {tests[5]['verdict']} |",
          "", f"A check passes when its range is reached within {N_SIGMA:g} statistical errors.", "",
          "## Cross sections [nb]", "",
          "| | Sartre | eSTARlight | Sartre / eSTARlight |", "|---|---|---|---|",
          f"| e+A, coherent, fiducial | {number(*sigma['sartre', 'eA'])} | {number(*sigma['estarlight', 'eA'])} | {number(*ratio_fiducial)} |",
          f"| e+A, coherent, fiducial and x_ℙ < {SMALL_X:g} | {number(*sigma_small_x['sartre'])} | {number(*sigma_small_x['estarlight'])} | {number(*ratio_small_x)} |",
          f"| e+p, elastic, fiducial | {number(*sigma['sartre', 'ep'])} | {number(*sigma['estarlight', 'ep'])} | {number(*ratio_ep)} |",
          f"| σ(eA)/σ(ep) | {number(*ratio(*sigma['sartre', 'eA'], *sigma['sartre', 'ep']))} | "
          f"{number(*ratio(*sigma['estarlight', 'eA'], *sigma['estarlight', 'ep']))} | |",
          "", "![cross sections](cross_sections.png)", "",
          f"| Q² bin [GeV²] | Sartre [nb] | eSTARlight [nb] | Sartre / eSTARlight | Sartre σ(eA)/σ(ep), x_ℙ < {SMALL_X:g} | eSTARlight σ(eA)/σ(ep), x_ℙ < {SMALL_X:g} |",
          "|---|---|---|---|---|---|"]
    for i in range(N_Q2_BINS):
        md.append(f"| {q2_edges[i]:.3g}–{q2_edges[i + 1]:.3g} | {number(spectra['sartre', 'eA']['q2'][0][i], spectra['sartre', 'eA']['q2'][1][i])} | "
                  f"{number(spectra['estarlight', 'eA']['q2'][0][i], spectra['estarlight', 'eA']['q2'][1][i])} | "
                  f"{number(ratio_q2[0][i], ratio_q2[1][i])} | {number(nuclear['sartre'][0][i], nuclear['sartre'][1][i])} | "
                  f"{number(nuclear['estarlight'][0][i], nuclear['estarlight'][1][i])} |")
    md += ["", "![nuclear ratio](nuclear_ratio.png)", "",
           "## What the generators print", "",
           "| | value [nb] | what it is |", "|---|---|---|",
           f"| Sartre, `Total cross-section` | {sartre['sigma_nb']:.4g} | coherent + incoherent, generated range "
           f"(t, Q², W: {sartre.get('limits', {})}), no branching ratio; {comparison['sartre_coherent_fraction']:.1%} of the events are coherent |",
           f"| eSTARlight, `Total cross section` | {estarlight['sigma_nb']:.4g} | coherent, generated range, no branching ratio |",
           f"| eSTARlight, `cross section of the generated sample` | {number(estarlight['sigma_with_br_nb'], spec='.4g')} | "
           f"the same times the branching ratio ({decay}: {branching:.4g}) |",
           "", "The comparison above uses the first two, per generated event, with the same cuts on both.", "",
           "## eSTARlight's formulae, piece by piece", "",
           "Reference calculation (`scripts/estarlight_model.py`) in the fiducial range, one change at a time against "
           "the generator's calculation.", "",
           "| calculation | σ [nb] | over as coded | Sartre over it |", "|---|---|---|---|"]
    for label, value in variants:
        md.append(f"| {label} | {value:.4g} | {value / reference:.3g} | {sigma['sartre', 'eA'][0] / value:.3g} |")
    md += ["", f"e+p in the same calculation: {model_ep['total']:.4g} nb.", "",
           "## Where the Q² factor goes", "",
           "F(Q²) = (M²/(M²+Q²))ⁿ is the measured Q² dependence of σ(γ*p → Vp). In the Glauber calculation it can "
           "scale σ(VN) by S and the γ*→V vertex by V; the e+p cross section is recovered when V²S² = F. "
           f"Forward transparency T = dσ/dt(γ*A → VA) / (A² dσ/dt(γ*p → Vp)) at t = 0, W = {w_transparency:g} GeV, "
           "with and without absorption (T = 1 without absorption, whatever the model):", "",
           "| Q² [GeV²] | " + " | ".join(f"{q:.3g}" for q in q2_points) + " |", "|---|" + "---|" * len(q2_points)]
    for label, with_glauber, without in transparency:
        md.append(f"| {label} | " + " | ".join(f"{t:.3g}" for t in with_glauber) + " |")
        md.append(f"| the same, no absorption | " + " | ".join(f"{t:.3g}" for t in without) + " |")
    md += ["", f"eSTARlight itself with `SELECT_IMPULSE_VM = 1` prints {impulse_printed:.4g} nb in the generated range; "
           f"A² times its forward e+p cross section, through its nuclear form factor, is {impulse_expected:.4g} nb "
           f"(ratio {impulse_ratio:.3g}).", "",
           "## Sartre's amplitude tables against the generated range", "",
           "| table | Q² | W² | \\|t\\| |", "|---|---|---|---|"]
    for grid in grids:
        cells = [f"{grid[n]['low']:g}–{grid[n]['high']:g}, {grid[n]['bins']} {grid[n]['scale']} bins" for n in ("Q2", "W2", "t")]
        md.append(f"| `{grid['file']}` | " + " | ".join(cells) + " |")
    md += ["", f"The tables are read between their first and last bin centres; outside, the amplitude keeps its value at "
           f"the nearest centre. The first W² centre is {w2_first:.4g} GeV² (W = {math.sqrt(w2_first):.3g} GeV), the step "
           f"{w2_step:.4g} GeV²: {grid_points} grid points below s = {model['eA'].s:.0f} GeV². The first |t| centre is "
           f"{t_first:.3g} GeV².", "",
           "| share of the coherent fiducial cross section | Sartre | eSTARlight |", "|---|---|---|",
           f"| below the first W² centre of the tables | {below_w2:.1%} | |",
           f"| below the first \\|t\\| centre of the tables | {below_t:.1%} | |",
           f"| at x_ℙ > {SMALL_X:g} | {large_x['sartre']:.1%} | {large_x['estarlight']:.1%} |", ""]
    (out / "report.md").write_text("\n".join(md))
    print("\n".join(md[:14]))


if __name__ == "__main__":
    main()
