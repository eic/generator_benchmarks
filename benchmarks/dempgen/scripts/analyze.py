#!/usr/bin/env python3
"""One setup of the DEMPgen benchmark.

Reads the three DEMPgen samples of the setup (main; seed_same: same seed, fewer tries; seed_other:
next seed) and checks

  every setup   the generator ran and wrote events; the event record (two beams, three final-state
                particles of the right species); four-momentum conservation; mass shells; Q2, W, -t and
                the sampled quantities inside the ranges the generator declares; the seed (same seed:
                same events, weights scale with 1/tries; other seed: other events);
  pi+ setups    the event weights against the reference cross section of model.py, event by event
                (normalization and shape), and their sum against the reference cross section integrated
                independently; the share of the reference cross section inside the box DEMPgen samples;
                the reference's own Jacobians against numerical derivatives.

Writes report.md, tests.json (common_bench test format), comparison.json and, for pi+ setups,
cross_sections.png and weights.png to --out.
  analyze.py --setups benchmarks/dempgen/setups.yml --setup pip_5x100 --source sim_output/dempgen/source \
             --sim sim_output/dempgen/pip_5x100 --out results/dempgen/pip_5x100
"""
import argparse
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402

import model as ref  # noqa: E402
from events import PDG, read_hepmc, read_summary  # noqa: E402

# --- what DEMPgen declares per ejectile (src/eic_evgen/eic.cc): PDG codes and masses [GeV] of meson and
# recoil, generated range of Q2 [GeV2] and W [GeV], largest -t [GeV2] its parametrization covers
SPECIES = {
    ("pi+", "neutron"): {"pid": (211, 2112), "mass": (0.13957039, 0.93956542), "q2": (3.5, 35.0), "w": (2.0, 10.2), "t": 1.3,
                         "process": "e p → e′ π⁺ n"},
    ("K+", "Lambda"): {"pid": (321, 3122), "mass": (0.493677, 1.115683), "q2": (1.0, 35.0), "w": (2.0, 10.0), "t": 2.0,
                       "process": "e p → e′ K⁺ Λ"},
    ("K+", "Sigma0"): {"pid": (321, 3212), "mass": (0.493677, 1.192642), "q2": (1.0, 35.0), "w": (2.0, 10.0), "t": 2.0,
                       "process": "e p → e′ K⁺ Σ⁰"},
    ("pi0", "proton"): {"pid": (111, 2212), "mass": (0.1349768, 0.93827209), "q2": (5.0, 1000.0), "w": (2.0, 10.0), "t": 0.5,
                        "process": "e p → e′ π⁰ p"},
}
ELECTRON_MASS, PROTON_MASS = 0.000510999, 0.93827209

# --- the checks
MOMENTUM_TOLERANCE = 1e-6       # GeV: largest component of (beams - final state)
MASS_TOLERANCE = 1e-4           # GeV: sqrt(E2 - p2) and the mass field against the PDG mass
RANGE_MARGIN = 1e-9             # relative slack on the declared ranges
WEIGHT_TOLERANCE = 0.02         # median of weight / reference weight against 1
SHAPE_TOLERANCE = 0.05          # 97.5% over 2.5% quantile of weight / reference weight against 1
SIGMA_BAND = (0.8, 1.25)        # sum of weights / luminosity over the integrated reference cross section
COVERAGE_MIN = 0.99             # share of the reference cross section inside the box DEMPgen samples
JACOBIAN_TOLERANCE = 1e-3       # reference Jacobians against numerical derivatives (median over events)
N_SIGMA = 2.0                   # a band is met when reached within this many standard errors
N_REFERENCE = 4_000_000         # points of the reference integration
N_JACOBIAN = 2000               # events of the Jacobian check

# DEMPgen, the reference, and DEMPgen's events carrying the reference weight
COLOR = {"dempgen": "#eb6834", "reference": "#2a78d6", "reweighted": "#1baf7b"}
INK, INK2, GRID, SURFACE = "#0b0b0b", "#52514e", "#e1e0d9", "#fcfcfb"


def style_axes(ax):
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(labelsize=8, colors=INK2)
    for spine in ax.spines.values():
        spine.set_color("#c3c2b7")


def weighted_sum(weights, n_tried):
    """Monte Carlo estimate sum(w) of n_tried points (most of weight 0) and its standard error."""
    total = float(np.sum(weights))
    return total, math.sqrt(max(float(np.sum(weights ** 2)) - total ** 2 / n_tried, 0.0))


def in_band(value, error, band):
    return band[0] - N_SIGMA * error <= value <= band[1] + N_SIGMA * error


def number(value, error=None):
    if value is None or not math.isfinite(value):
        return "–"
    return f"{value:.4g}" if error is None else f"{value:.4g} ± {error:.2g}"


def load(sim, sample):
    directory = Path(sim) / sample
    status = (directory / "status.txt").read_text().split()
    events = {"n": 0}
    if (directory / "events.hepmc3").stat().st_size:
        events = read_hepmc(directory / "events.hepmc3")
    summary = read_summary(directory / "summary.txt") if (directory / "summary.txt").stat().st_size else {}
    return {"exit": int(status[0]), "tries": int(status[1]), "seed": int(status[2]), "events": events, "summary": summary}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--setups", required=True)
    parser.add_argument("--setup", required=True)
    parser.add_argument("--sim", required=True, help="sim_output/dempgen/<setup>: main, seed_same, seed_other")
    parser.add_argument("--source", required=True, help="DEMPgen source tree (parametrization of the pi+ cross section)")
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    setup = yaml.safe_load(Path(args.setups).read_text())[args.setup]
    species = SPECIES[setup["ejectile"], setup["recoil"]]
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    samples = {name: load(args.sim, name) for name in ("main", "seed_same", "seed_other")}
    main_sample = samples["main"]
    ev, summary, tries = main_sample["events"], main_sample["summary"], main_sample["tries"]
    lumi = float(setup["luminosity"]) * 1e-30             # weight [Hz] = sigma [ub] x lumi
    ebeam, hbeam = float(setup["ebeam"]), float(setup["hbeam"])
    e_range = [ebeam * f for f in setup["e_energy"]]
    t_max = min(float(setup["t_max"]), species["t"])

    tests, rows = [], []

    def test(name, title, description, quantity, target, value, passed, shown, passes_when):
        verdict = "pass" if passed else "fail"
        tests.append({"name": f"dempgen_{args.setup}_{name}", "title": f"{args.setup}: {title}", "description": description,
                      "quantity": quantity, "target": target, "value": value, "weight": 1.0, "result": verdict,
                      "verdict": verdict})
        rows.append(f"| `{name}` | {quantity} | {shown} | {passes_when} | {verdict} |")

    # --- the generator ran
    ran = all(s["exit"] == 0 and s["events"]["n"] > 0 for s in samples.values())
    exits = ", ".join(f"{name}: exit {s['exit']}, {s['events']['n']} events" for name, s in samples.items())
    test("generator_runs", "DEMPgen runs and writes events",
         "exit status 0 and at least one event in each of the setup's three samples",
         "samples with exit status 0 and events", 3, sum(s["exit"] == 0 and s["events"]["n"] > 0 for s in samples.values()),
         ran, exits, "all three")
    comparison = {"setup": args.setup, "process": species["process"], "tries": tries, "events": ev["n"],
                  "samples": {name: {"exit": s["exit"], "tries": s["tries"], "seed": s["seed"], "events": s["events"]["n"]}
                              for name, s in samples.items()}}
    md_physics = []

    if main_sample["exit"] == 0 and ev["n"] > 0:
        kin = ref.kinematics(ev["beam_e"], ev["beam_h"], ev["e"], ev["meson"])
        weight = ev["weight"]

        # --- event record
        expected_pid = np.array([PDG["electron"], PDG["proton"], PDG["electron"], *species["pid"]])
        record = np.all(ev["pid"] == expected_pid, axis=1) & np.all(ev["status"] == [4, 4, 1, 1, 1], axis=1) \
            & np.isfinite(weight) & (weight > 0)
        beam_ok = bool(np.allclose(ev["beam_e"][:, 3], ebeam) and np.allclose(ev["beam_h"][:, 2], hbeam)
                       and np.all(ev["beam_e"][:, 2] < 0) and ev["units"] == ["GEV", "MM"])
        test("event_record", "HepMC3 event record",
             "every event: beams e⁻ and p (status 4) with the setup's energies along -z and +z, final state e⁻, "
             "meson and recoil baryon of the setup (status 1), one finite positive weight; units GeV, mm",
             "fraction of events with the expected record", 1.0, float(record.mean()) if beam_ok else 0.0,
             bool(record.all()) and beam_ok, f"{record.mean():.4f}" + ("" if beam_ok else " (beams or units differ)"), "1")

        # --- four-momentum conservation, mass shells
        imbalance = float(np.abs(ev["beam_e"] + ev["beam_h"] - ev["e"] - ev["meson"] - ev["recoil"]).max())
        test("four_momentum", "four-momentum conservation",
             "largest component of (beams − final state) over all events [GeV]",
             "max \\|Δp^μ\\| [GeV]", 0.0, imbalance, imbalance < MOMENTUM_TOLERANCE, f"{imbalance:.2g}", f"< {MOMENTUM_TOLERANCE:g}")
        masses = [ELECTRON_MASS, PROTON_MASS, ELECTRON_MASS, *species["mass"]]
        offshell = 0.0
        for column, (key, mass) in enumerate(zip(("beam_e", "beam_h", "e", "meson", "recoil"), masses)):
            p = ev[key]
            # m from E - |p| avoids the cancellation in E2 - p2 at 100 GeV
            momentum = ref.mag3(p)
            from_vector = np.sqrt(np.clip((p[:, 3] - momentum) * (p[:, 3] + momentum), 0, None))
            offshell = max(offshell, float(np.abs(from_vector - mass).max()), float(np.abs(ev["mass"][:, column] - mass).max()))
        test("mass_shell", "particles on their mass shells",
             "largest deviation of √(E²−p²) and of the particle's mass entry from the PDG mass, all five particles [GeV]",
             "max \\|m − m_PDG\\| [GeV]", 0.0, offshell, offshell < MASS_TOLERANCE, f"{offshell:.2g}", f"< {MASS_TOLERANCE:g}")

        # --- declared ranges
        theta_e, theta_x = ref.polar(ev["e"]), ref.polar(ev["meson"])

        def inside(values, low, high):
            return (values >= low * (1 - RANGE_MARGIN) - RANGE_MARGIN) & (values <= high * (1 + RANGE_MARGIN) + RANGE_MARGIN)
        in_range = inside(kin["q2"], *species["q2"]) & inside(kin["w"], *species["w"]) & inside(kin["t"], 0.0, t_max) \
            & inside(ev["e"][:, 3], *e_range) & inside(theta_e, *setup["e_theta"]) & inside(theta_x, *setup["x_theta"])
        test("kinematic_range", "events inside the declared ranges",
             f"Q², W, −t from the four-vectors inside the generator's range for this meson "
             f"({species['q2'][0]:g}–{species['q2'][1]:g} GeV², {species['w'][0]:g}–{species['w'][1]:g} GeV, −t < {t_max:g} GeV²), "
             "scattered electron energy and angle and meson angle inside the configured sampling ranges",
             "fraction of events inside", 1.0, float(in_range.mean()), bool(in_range.all()), f"{in_range.mean():.4f}", "1")

        comparison["ranges"] = {key: [float(values.min()), float(values.max())] for key, values in
                                (("q2", kin["q2"]), ("w", kin["w"]), ("t", kin["t"]), ("x", kin["x"]), ("y", kin["y"]),
                                 ("e_energy", ev["e"][:, 3]), ("e_theta", theta_e), ("x_theta", theta_x))}
        comparison["weights"] = {"sum_hz": float(weight.sum()), "min": float(weight.min()), "max": float(weight.max()),
                                 "effective_events": float(weight.sum() ** 2 / np.sum(weight ** 2))}
    comparison["summary"] = {key: summary.get(key) for key in ("tried", "recorded", "psf", "psf_actual", "psf_ratio",
                                                               "tried_over_physical", "cuts", "ranges")}

    # --- seed
    if ran:
        same, other = samples["seed_same"]["events"], samples["seed_other"]["events"]
        n = same["n"]
        vectors = ("e", "meson", "recoil")
        identical = ev["n"] >= n and all(np.array_equal(same[key], ev[key][:n]) for key in vectors)
        scale = samples["seed_same"]["tries"] / tries
        scaled = identical and bool(np.allclose(same["weight"] * scale, weight[:n], rtol=1e-9))
        differs = other["n"] != n or not all(np.array_equal(same[key], other[key]) for key in vectors)
        passed = identical and scaled and differs
        shown = ("same seed: " + ("same events" if identical else "different events")
                 + (", weights ∝ 1/tries" if scaled else ", weights do not scale with 1/tries")
                 + "; next seed: " + ("different events" if differs else "same events"))
        test("seed", "generator_seed controls the events",
             f"the {n} events of a run with {samples['seed_same']['tries']} tries are the first events of the main run "
             f"({tries} tries, same seed) with weights larger by the ratio of tries; a run with the next seed differs",
             "conditions met (same seed reproduces, weights scale with 1/tries, next seed differs)", 3,
             int(identical) + int(scaled) + int(differs), passed, shown, "all three")

    # --- pi+: the reference cross section
    if (setup["ejectile"], setup["recoil"]) == ("pi+", "neutron") and main_sample["exit"] == 0 and ev["n"] > 0:
        pion = ref.PiPlusModel(Path(args.source) / "src/eic_evgen/PiPlus_sig_Param.cc")
        vectors = (ev["beam_e"], ev["beam_h"], ev["e"], ev["meson"])
        norm = summary["psf"] * lumi / tries                     # weight = d5sigma x fPSF x lumi / tries
        sigma5, parts = ref.five_fold(pion, *vectors)
        reference_weight = sigma5 * norm
        modelled = reference_weight > 0
        ratio = weight[modelled] / reference_weight[modelled]
        low, median, high = (float(v) for v in np.quantile(ratio, [0.025, 0.5, 0.975]))
        variants = {}
        for flux in ("coded", "reference"):
            for jacobian in ("coded", "reference"):
                coded = ref.weight_as_coded(pion, *vectors, flux=flux, jacobian=jacobian)[modelled] * norm
                variants[f"flux {flux}, Jacobian {jacobian}"] = [float(v) for v in np.quantile(weight[modelled] / coded, [0.025, 0.5, 0.975])]
        as_coded = variants["flux coded, Jacobian coded"]
        flux_ratio = float((ev["beam_h"][0, 3] + ev["beam_h"][0, 2]) / ref.MP)

        test("weight_normalization", "event weights: normalization",
             "median over events of DEMPgen's weight over (reference d⁵σ/dE′dΩ_e dΩ_X at the event's four-vectors) × "
             f"(sampled phase-space volume) × luminosity / tries; within {WEIGHT_TOLERANCE:.0%} of 1",
             "median of weight / reference weight", 1.0, median, abs(median - 1) < WEIGHT_TOLERANCE, number(median),
             f"within {WEIGHT_TOLERANCE:.0%} of 1")
        test("weight_shape", "event weights: dependence on the kinematics",
             "97.5% quantile over 2.5% quantile of DEMPgen's weight over the reference weight: 1 when the weights "
             f"follow the reference cross section up to a constant; within {SHAPE_TOLERANCE:.0%} of 1",
             "weight / reference weight, 97.5% over 2.5% quantile", 1.0, high / low, abs(high / low - 1) < SHAPE_TOLERANCE,
             number(high / low), f"within {SHAPE_TOLERANCE:.0%} of 1")

        # integrated: DEMPgen's weights against the reference, sampled in (ln Q2, W, -t)
        rng = np.random.default_rng(20240306)
        inv = ref.sample_invariant(pion, ebeam, hbeam, N_REFERENCE, rng, species["q2"], species["w"], t_max)
        inv_theta_e, inv_theta_x = ref.polar(inv["e"]), ref.polar(inv["meson"])
        fiducial = (inv["weight"] > 0) & (inv["e"][:, 3] > e_range[0]) & (inv["e"][:, 3] < e_range[1]) \
            & (inv_theta_e > setup["e_theta"][0]) & (inv_theta_e < setup["e_theta"][1]) \
            & (inv_theta_x > setup["x_theta"][0]) & (inv_theta_x < setup["x_theta"][1])
        inv_weight = np.where(fiducial, inv["weight"], 0.0)
        sigma_ref = weighted_sum(inv_weight, N_REFERENCE)
        sigma_gen = tuple(v / lumi for v in weighted_sum(weight, tries))
        sigma_rew = tuple(v / lumi for v in weighted_sum(reference_weight, tries))
        sigma_ratio = sigma_gen[0] / sigma_ref[0]
        sigma_ratio_error = sigma_ratio * math.hypot(sigma_gen[1] / sigma_gen[0], sigma_ref[1] / sigma_ref[0])
        test("cross_section", "cross section from the sum of weights",
             "Σ weights / luminosity over the reference cross section integrated in (Q², W, −t) over the generator's "
             f"range and the configured sampling ranges; {SIGMA_BAND[0]:g}–{SIGMA_BAND[1]:g} within {N_SIGMA:g} standard errors",
             "σ(DEMPgen) / σ(reference)", 1.0, sigma_ratio, in_band(sigma_ratio, sigma_ratio_error, SIGMA_BAND),
             number(sigma_ratio, sigma_ratio_error), f"{SIGMA_BAND[0]:g}–{SIGMA_BAND[1]:g}")

        # the box DEMPgen samples ("Calculated" ranges of its summary) against the reference cross section
        box = summary["ranges"]
        in_box = fiducial & (inv["e"][:, 3] >= box["electron energies low"][1]) & (inv["e"][:, 3] <= box["electron energies high"][1]) \
            & (inv_theta_e >= box["electron angles low"][1]) & (inv_theta_e <= box["electron angles high"][1]) \
            & (inv_theta_x >= box["ejectile angles low"][1]) & (inv_theta_x <= box["ejectile angles high"][1])
        coverage = float(inv["weight"][in_box].sum() / sigma_ref[0])
        test("phase_space_coverage", "sampled box covers the cross section",
             "share of the reference cross section (generator's range of Q², W, −t and configured sampling ranges) inside "
             "the box of scattered-electron energy and angle and meson angle that DEMPgen computes and samples",
             "share of σ(reference) inside the sampled box", 1.0, coverage, coverage >= COVERAGE_MIN, f"{coverage:.4f}",
             f"≥ {COVERAGE_MIN:g}")

        # the reference's own Jacobians, numerically
        chosen = np.where(fiducial)[0][:N_JACOBIAN]
        electron, meson = ref.jacobian_check(*(inv[key][chosen] for key in ("beam_e", "beam_h", "e", "meson")))
        jacobian = max(float(np.median(np.abs(electron - 1))), float(np.median(np.abs(meson - 1))))
        test("reference_jacobians", "reference: Jacobians against numerical derivatives",
             "the reference's photon flux in collider variables and its Jacobian (t, φ) → meson solid angle against "
             "central differences of the kinematic maps; median over events of |ratio − 1| (the larger of the two)",
             "median \\|analytic / numerical − 1\\|", 0.0, jacobian, jacobian < JACOBIAN_TOLERANCE, f"{jacobian:.1g}",
             f"< {JACOBIAN_TOLERANCE:g}")

        effective = {"dempgen": float(weight.sum() ** 2 / np.sum(weight ** 2)),
                     "reference": float(reference_weight.sum() ** 2 / np.sum(reference_weight ** 2))}
        comparison["reference"] = {
            "modelled_events": int(modelled.sum()), "weight_ratio_quantiles": [low, median, high], "variants": variants,
            "flux_ratio": flux_ratio, "sigma_nb": {"dempgen": [v * 1e3 for v in sigma_gen], "reference": [v * 1e3 for v in sigma_ref],
                                                   "dempgen_events_reference_weights": [v * 1e3 for v in sigma_rew]},
            "sigma_ratio": [sigma_ratio, sigma_ratio_error], "coverage": coverage,
            "jacobian_check": {"electron": float(np.median(np.abs(electron - 1))), "meson": float(np.median(np.abs(meson - 1)))},
            "effective_events": effective,
        }

        # --- figure: cross sections against Q2, W and -t
        q2_edges = np.geomspace(species["q2"][0], species["q2"][1], 9)
        w_edges = np.linspace(species["w"][0], species["w"][1], 9)
        t_edges = np.linspace(0.0, t_max, 9)
        panels = (("q2", q2_edges, "Q² [GeV²]", "dσ/dQ² [nb/GeV²]"), ("w", w_edges, "W [GeV]", "dσ/dW [nb/GeV]"),
                  ("t", t_edges, "−t [GeV²]", "dσ/d(−t) [nb/GeV²]"))
        series = {"reference": (inv, inv_weight * 1e3, N_REFERENCE, "reference calculation"),
                  "dempgen": (kin, weight / lumi * 1e3, tries, "DEMPgen: Σ weights / luminosity"),
                  "reweighted": (kin, reference_weight / lumi * 1e3, tries, "DEMPgen events with the reference weight")}
        spectra = {}
        fig, axes = plt.subplots(2, 3, figsize=(16, 7.2), facecolor=SURFACE, sharex="col",
                                 gridspec_kw={"height_ratios": [3, 1.25], "hspace": 0.06, "wspace": 0.24})
        for column, (variable, edges, x_label, y_label) in enumerate(panels):
            top, bottom = axes[0][column], axes[1][column]
            widths = np.diff(edges)
            centres = np.sqrt(edges[1:] * edges[:-1]) if variable == "q2" else 0.5 * (edges[1:] + edges[:-1])
            for name, (source, weights, n_tried, label) in series.items():
                total = np.histogram(source[variable], edges, weights=weights)[0]
                square = np.histogram(source[variable], edges, weights=weights ** 2)[0]
                error = np.sqrt(np.clip(square - total ** 2 / n_tried, 0, None))
                spectra[name, variable] = (total, error)
                shown = total > 0
                if name == "reference":
                    top.stairs(np.where(shown, total / widths, np.nan), edges, color=COLOR[name], lw=2, label=label)
                else:
                    top.errorbar(centres[shown], (total / widths)[shown], (error / widths)[shown], fmt="o" if name == "dempgen" else "s",
                                 ms=5, color=COLOR[name], lw=1.2, mec=SURFACE, mew=0.6, label=label)
            for name in ("dempgen", "reweighted"):
                total, error = spectra[name, variable]
                reference = spectra["reference", variable][0]
                shown = (total > 0) & (reference > 0)
                bottom.errorbar(centres[shown], (total / reference)[shown], (error / reference)[shown],
                                fmt="o" if name == "dempgen" else "s", ms=5, color=COLOR[name], lw=1.2, mec=SURFACE, mew=0.6)
            bottom.axhline(1, color=COLOR["reference"], lw=2)
            for ax in (top, bottom):
                ax.set_yscale("log")
                style_axes(ax)
            if variable == "q2":
                bottom.set_xscale("log")
            top.set_ylabel(y_label, fontsize=9, color=INK)
            bottom.set_ylabel("ratio to reference", fontsize=9, color=INK)
            bottom.set_xlabel(x_label, fontsize=9, color=INK)
        axes[0][0].legend(fontsize=8, frameon=False, labelcolor=INK, loc="lower left")
        fig.suptitle(f"{args.setup}: {species['process']}, {ebeam:g} GeV on {hbeam:g} GeV, −t < {t_max:g} GeV²",
                     fontsize=11, color=INK, x=0.125, ha="left", y=0.94)
        fig.savefig(out / "cross_sections.png", dpi=110, bbox_inches="tight")
        plt.close(fig)
        comparison["spectra_nb"] = {f"{name}_{variable}": {"sum": total, "error": error}
                                    for (name, variable), (total, error) in spectra.items()}
        comparison["edges"] = {"q2": q2_edges, "w": w_edges, "t": t_edges}

        # --- figure: weight over reference weight, event by event
        fig, axes = plt.subplots(1, 3, figsize=(16, 4.4), facecolor=SURFACE, sharey=True, gridspec_kw={"wspace": 0.06})
        for ax, variable, x_label in zip(axes, ("q2", "w", "t"), ("Q² [GeV²]", "W [GeV]", "−t [GeV²]")):
            ax.scatter(parts[variable][modelled], ratio, s=5, color=COLOR["dempgen"], alpha=0.35, lw=0, rasterized=True)
            ax.axhline(1, color=COLOR["reference"], lw=2)
            ax.axhline(flux_ratio, color=INK2, lw=1, ls=(0, (4, 2)))
            ax.set_yscale("log")
            if variable == "q2":
                ax.set_xscale("log")
            ax.set_xlabel(x_label, fontsize=9, color=INK)
            style_axes(ax)
        axes[0].set_ylabel("DEMPgen weight / reference weight", fontsize=9, color=INK)
        axes[2].annotate("reference", (1, 1), xycoords=("axes fraction", "data"), xytext=(-4, 4), textcoords="offset points",
                         ha="right", fontsize=8, color=INK)
        axes[2].annotate(f"(E_p + p_p)/M = {flux_ratio:.4g}", (1, flux_ratio), xycoords=("axes fraction", "data"), xytext=(-4, 4),
                         textcoords="offset points", ha="right", fontsize=8, color=INK)
        fig.suptitle(f"{args.setup}: event weights, {int(modelled.sum())} events", fontsize=11, color=INK, x=0.125, ha="left", y=0.97)
        fig.savefig(out / "weights.png", dpi=110, bbox_inches="tight")
        plt.close(fig)

        def interval(values):
            return f"{values[1]:.6g} ({values[0]:.4g}–{values[2]:.4g})"
        reproduced = abs(as_coded[1] - 1) < 1e-3 and abs(as_coded[2] / as_coded[0] - 1) < 1e-3
        md_physics = [
            "## Cross section", "",
            f"Range: {species['q2'][0]:g} < Q² < {species['q2'][1]:g} GeV², {species['w'][0]:g} < W < {species['w'][1]:g} GeV, "
            f"−t < {t_max:g} GeV², and the configured sampling ranges. Luminosity {float(setup['luminosity']):.3g} cm⁻² s⁻¹.", "",
            "| | σ [nb] | effective events |", "|---|---|---|",
            f"| reference, integrated in (Q², W, −t) | {number(sigma_ref[0] * 1e3, sigma_ref[1] * 1e3)} | |",
            f"| DEMPgen: Σ weights / luminosity | {number(sigma_gen[0] * 1e3, sigma_gen[1] * 1e3)} | {effective['dempgen']:.0f} of {ev['n']} |",
            f"| DEMPgen events with the reference weight | {number(sigma_rew[0] * 1e3, sigma_rew[1] * 1e3)} | {effective['reference']:.0f} of {ev['n']} |",
            "", "Effective events: (Σw)²/Σw². The third row tests DEMPgen's sampling alone: it agrees with the first "
            "when the sampled box covers the cross section, whatever the generator's weights.", "",
            "![cross sections](cross_sections.png)", "",
            "## Event weights", "",
            "DEMPgen's weight over the weight recomputed from the event's four-vectors, median and central 95% of the events:", "",
            "| weight recomputed with | DEMPgen / recomputed |", "|---|---|",
            f"| DEMPgen's expressions (v1.2.4 and v1.2.5, `DEMP_Reaction.cc`) | {interval(as_coded)} |",
            f"| the same, reference Jacobian dΩ*/dΩ | {interval(variants['flux coded, Jacobian reference'])} |",
            f"| the same, reference photon flux | {interval(variants['flux reference, Jacobian coded'])} |",
            f"| reference (both replaced) | {interval(variants['flux reference, Jacobian reference'])} |", "",
            ("DEMPgen's weights are those of the expressions of v1.2.4 and v1.2.5. " if reproduced else
             "DEMPgen's weights are **not** those of the expressions of v1.2.4 and v1.2.5: the two factors below do not explain this version. ")
            + f"Against the reference they differ in the photon flux, by the constant (E_p + p_p)/M = {flux_ratio:.4g}, and in the "
            "Jacobian of the meson's solid angle, by a factor that depends on the event (README.md).", "",
            "![weights](weights.png)", ""]

    # --- report
    n_pass = sum(t["result"] == "pass" for t in tests)
    md = [f"# {args.setup}", "",
          f"{species['process']}, {ebeam:g} GeV electrons on {hbeam:g} GeV protons, calculation method {setup['calc_method']}. "
          f"{tries} tries, {ev['n']} events ({ev['n'] / tries:.3%}).", "",
          f"{n_pass} of {len(tests)} checks pass.", "",
          "| test | quantity | value | passes when | result |", "|---|---|---|---|---|"] + rows + [""]
    if main_sample["exit"] != 0 or ev["n"] == 0:
        md += [f"DEMPgen ended with exit status {main_sample['exit']} and {ev['n']} events; the last lines of its log:", "", "```"]
        log = Path(args.sim) / "main" / "dempgen.log"
        md += (log.read_text(errors="replace").splitlines()[-8:] if log.exists() else []) + ["```", ""]
    md += md_physics
    if summary.get("tried"):
        cuts = {name: count for name, count in summary["cuts"].items() if count and "check" not in name.replace("check failure", "")}
        md += ["## Generator summary", "",
               "| tries ending as | number | share |", "|---|---|---|"]
        md += [f"| {name} | {count} | {count / summary['tried']:.3%} |" for name, count in cuts.items()]
        md += [f"| recorded | {summary['recorded']} | {summary['recorded'] / summary['tried']:.3%} |", "",
               "| sampled quantity | configured | sampled box | events |", "|---|---|---|---|"]
        for label, key in (("scattered electron energy [GeV]", "electron energies"), ("scattered electron angle [deg]", "electron angles"),
                           ("meson angle [deg]", "ejectile angles")):
            low_values, high_values = summary["ranges"][f"{key} low"], summary["ranges"][f"{key} high"]
            md.append(f"| {label} | " + " | ".join(f"{a:g}–{b:g}" for a, b in zip(low_values, high_values)) + " |")
        md += ["", f"Volume of the sampled box (fPSF): {summary['psf']:g} GeV sr². DEMPgen's summary proposes two "
               f"\"weight correction factors\", {summary['psf_ratio']:g} (box spanned by the recorded events over the sampled box) and "
               f"{summary['tried_over_physical']:g} (tries over tries with a kinematic solution). Neither belongs on the weights: "
               "the estimate Σ weights = σ × luminosity already holds for uniform sampling of the box with every try counted "
               "(tries without a solution have weight 0), and the checks above use the weights as written.", ""]
    (out / "report.md").write_text("\n".join(md))
    (out / "tests.json").write_text(json.dumps({"tests": tests}, indent=1))
    (out / "comparison.json").write_text(json.dumps(
        comparison, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else [v.tolist() if hasattr(v, "tolist") else v for v in o]))
    print("\n".join(md[:8 + len(rows)]))


if __name__ == "__main__":
    main()
