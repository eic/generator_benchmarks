#!/usr/bin/env python3
"""One setup: e p -> e' p V of eSTARlight, Sartre and lAger, against each other and against HERA.

Every sample is weighted with (printed cross section)/(generated events) and unfolded to
    sigma(gamma* p -> V p) = sigma(e p -> e p V in a bin of W and Q2) / (transverse photons in that bin)
with one flux for all generators (models.flux_t). HERA quotes sigma_T + sigma_L at epsilon ~ 0.99; at the
EIC epsilon is lower at large y, so events are reweighted to epsilon = 1 with each generator's own
sigma_L/sigma_T: Sartre's longitudinal events by 1/epsilon, lAger's by (1 + R)/(1 + epsilon R); eSTARlight
has no sigma_L term (its Q2 factor is fitted to the total).

Regime photo: sigma(gamma p)(W), its exponent delta, the t slope b and the normalization, where
Q2 < 0.01 GeV^2 (Sartre: 0.001-0.01 GeV^2), against HERA photoproduction; lAger against eSTARlight near
threshold. Regime dis: sigma(Q2) in a W window, its exponent n and the normalization at the lowest HERA Q2.

Writes report.md, tests.json (common_bench test format), comparison.json and cross_sections.png to --out.
  compare.py --setups benchmarks/exclusive_vm_ep/setups.yml --hera benchmarks/exclusive_vm_ep/hera.yml \
             --setup ep_jpsi_18x275_photo --sim sim_output/exclusive_vm_ep/ep_jpsi_18x275_photo \
             --out results/exclusive_vm_ep/ep_jpsi_18x275_photo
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

import models  # noqa: E402
from models import ME, MESON, MP, Lager, epsilon, flux_integral, flux_t, s_of, y_of  # noqa: E402
from estarlight_model import Model as EstarlightModel  # noqa: E402
from samples import READERS, counts  # noqa: E402

# --- the checks
CLOSURE_TOLERANCE = 0.02        # reference calculation against the printed cross section
IMBALANCE_TOLERANCE = 1e-3      # largest four-momentum imbalance of an event, in units of sqrt(s)
RATIO_BAND = (0.5, 2.0)         # generator / eSTARlight, sigma(gamma* p)
SHAPE_BAND = (0.5, 2.0)         # that ratio in the highest Q2 bin over the lowest
SIGMA_ALLOWANCE = 0.20          # model allowance on sigma(generator)/sigma(HERA), added to 2 data errors
DELTA_ALLOWANCE = 0.10          # on the exponent delta of W^delta
N_ALLOWANCE = 0.10              # on the exponent n of (Q2 + M^2)^-n
B_ALLOWANCE = 0.10              # on the t slope, as a fraction of the measured b
N_SIGMA = 2.0                   # data and statistical errors enter with this factor

# --- the ranges
Q2_PHOTO = 0.01                 # photoproduction: Q2 below this [GeV^2]
Y_MAX = 0.9                     # W bins end at sqrt(Y_MAX s)
W_HERA_MIN = 30.0               # lower end of the W range compared with HERA [GeV]
W_WINDOW = (0.45, 0.9)          # dis: W window of the Q2 dependence, in units of sqrt(Y_MAX s)
N_W_BINS, N_Q2_BINS, N_T_BINS = 14, 8, 10
N_DELTA_BINS = 5                # W bins of the fit of delta, inside the overlap of the HERA range with the setup's
DELTA_MIN_RANGE = 1.5           # that overlap must span at least this factor in W, or delta is not compared
DECAY = {"rho": (211,), "phi": (321,), "jpsi": (11, 13), "upsilon": (11, 13)}
T_FIT_MAX = {"rho": 0.5, "phi": 0.5, "jpsi": 1.2, "upsilon": 1.2}

COLOR = {"estarlight": "#eb6834", "sartre": "#2a78d6", "sartre_nocorr": "#7fb2ea", "lager": "#1baf7b"}
LABEL = {"estarlight": "eSTARlight", "sartre": "Sartre", "sartre_nocorr": "Sartre, no corrections", "lager": "lAger"}
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e1e0d9"


def number(value, error=None, spec=".3g"):
    if value is None or (isinstance(value, float) and not math.isfinite(value)):
        return "–"
    return f"{value:{spec}}" + (f" ± {error:.2g}" if error is not None else "")


def data_error(entry, side):
    """Uncertainty of a HERA value towards larger (+1) or smaller (-1) values: stat, syst and normalization in quadrature."""
    syst = entry["syst"][0 if side > 0 else 1]
    return math.hypot(entry["stat"], syst)


def weighted_line(x, y, error, degree=1):
    """Weighted polynomial fit; coefficients (highest power first) and their errors."""
    coefficients, covariance = np.polyfit(x, y, degree, w=1 / error, cov="unscaled")
    return coefficients, np.sqrt(np.diag(covariance))


class Setup:
    def __init__(self, name, options, sim):
        self.name, self.options, self.sim = name, options, Path(sim)
        self.meson, self.regime = options["meson"], options["regime"]
        self.mass = MESON[self.meson]["mass"]
        self.s = s_of(options["ebeam"], options["hbeam"])
        self.w_max = math.sqrt(Y_MAX * self.s)
        self.q2_generated = tuple(options["q2"])
        self.samples, self.unavailable, self.ones = {}, {}, {}

    def q2_range(self, generator, q2_range):
        """The part of a Q2 range a generator covers: Sartre's tables start at 0.001 GeV^2."""
        low = max(q2_range[0], 0.001) if generator.startswith("sartre") else q2_range[0]
        return (low, q2_range[1])

    def read(self):
        for generator in self.options["generators"]:
            directory = self.sim / generator
            kind = "sartre" if generator.startswith("sartre") else generator
            if kind == "lager":
                status = (directory / "status.txt").read_text().strip()
                if status != "ok":
                    self.unavailable[generator] = status
                    continue
            files = {"estarlight": ("slight.out", "slight.log"), "sartre": ("sartre.root", "sartre.log"),
                     "lager": ("lager.root", "lager.log")}[kind]
            sample = READERS[kind](directory / files[0], directory / files[1], self.options["ebeam"], self.options["hbeam"],
                                   DECAY[self.meson])
            eps = epsilon(np.clip(sample["y"], 1e-9, 1 - 1e-9), np.clip(sample["q2"], 1e-30, None))
            if kind == "sartre":    # sigma_T + epsilon sigma_L -> sigma_T + sigma_L
                sample["to_epsilon_1"] = np.where(sample["longitudinal"], 1 / np.clip(eps, 1e-3, None), 1.0)
            elif kind == "lager":
                r = Lager(self.meson, self.options["ebeam"], self.options["hbeam"]).r(sample["q2"])
                sample["to_epsilon_1"] = (1 + r) / (1 + sample["epsilon"] * r)
            else:
                sample["to_epsilon_1"] = np.ones(len(eps))
            sample["eps"] = eps
            self.samples[generator] = sample

    def unfold(self, generator, w_range, q2_range, extra=None):
        """sigma_T + sigma_L of gamma* p -> V p [nb], flux-averaged over the W and Q2 ranges, and its error."""
        sample = self.samples[generator]
        q2_range = self.q2_range(generator, q2_range)
        mask = ((sample["w"] >= w_range[0]) & (sample["w"] < w_range[1]) & (sample["q2"] >= q2_range[0])
                & (sample["q2"] < q2_range[1]))
        if extra is not None:
            mask &= extra
        value, error = counts(sample, mask, weights=sample["to_epsilon_1"])
        photons = flux_integral(self.s, w_range, q2_range, n_w=80, n_q2=200)
        return (value / photons, error / photons) if photons > 0 else (float("nan"), float("nan"))

    def unfold_bins(self, generator, w_edges, q2_edges):
        """Unfolded cross section in bins of W (one Q2 range) or of Q2 (one W range)."""
        if len(q2_edges) == 2:
            cells = [((lo, hi), tuple(q2_edges)) for lo, hi in zip(w_edges[:-1], w_edges[1:])]
        else:
            cells = [(tuple(w_edges), (lo, hi)) for lo, hi in zip(q2_edges[:-1], q2_edges[1:])]
        result = np.array([self.unfold(generator, *cell) for cell in cells])
        return result[:, 0], result[:, 1]

    def t_slope(self, generator, w_range, q2_range, t_range, quadratic=False):
        """b of dsigma/d|t| ~ exp(-b|t| (+ c t^2)) from a fit to N_T_BINS bins of |t|, with its error."""
        sample = self.samples[generator]
        q2_range = self.q2_range(generator, q2_range)
        mask = ((sample["w"] >= w_range[0]) & (sample["w"] < w_range[1]) & (sample["q2"] >= q2_range[0])
                & (sample["q2"] < q2_range[1]))
        edges = np.linspace(t_range[0], t_range[1], N_T_BINS + 1)
        value, error = counts(sample, mask, -sample["t"], edges)
        used = value > 0
        if np.count_nonzero(used) < 4:
            return float("nan"), float("nan"), (edges, value, error)
        centres = 0.5 * (edges[1:] + edges[:-1])
        coefficients, errors = weighted_line(centres[used], np.log(value[used]), error[used] / value[used], 2 if quadratic else 1)
        return float(-coefficients[-2]), float(errors[-2]), (edges, value, error)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--setups", required=True)
    parser.add_argument("--hera", required=True)
    parser.add_argument("--setup", required=True)
    parser.add_argument("--sim", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    options = yaml.safe_load(Path(args.setups).read_text())[args.setup]
    setup = Setup(args.setup, options, args.sim)
    hera = yaml.safe_load(Path(args.hera).read_text())[setup.meson].get(setup.regime, {})
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    setup.read()
    meson, regime, symbol = setup.meson, setup.regime, MESON[setup.meson]["symbol"]
    generators = list(options["generators"])
    available = [g for g in generators if g in setup.samples]
    photo = regime == "photo"
    threshold = setup.mass + MP
    w_hera = (W_HERA_MIN, setup.w_max)
    tests, md_checks = [], []

    def test(name, title, description, quantity, target, value, passed, verdict, error=False):
        tests.append({"name": f"exclusive_vm_ep_{args.setup}_{name}", "title": f"{args.setup}: {title}", "description": description,
                      "quantity": quantity, "target": target, "value": value if value is None or math.isfinite(value) else None,
                      "weight": 1.0, "result": "error" if error else "pass" if passed else "fail", "verdict": verdict})
        md_checks.append(f"| `{name}` | {quantity} | {number(value) if not error else '–'} | {description} | "
                         + (f"**{verdict}**" if error or not passed else verdict) + " |")

    def unavailable_test(name, generator, title, quantity):
        test(name, title, f"not evaluated: lAger {setup.unavailable[generator]}", quantity, 1.0, None, False,
             f"error: lAger {setup.unavailable[generator]}", error=True)

    # --- 1. closure of the printed cross section, events
    closure, events = {}, {}
    for generator in generators:
        kind = "sartre" if generator.startswith("sartre") else generator
        if kind == "sartre":
            continue
        if generator in setup.unavailable:
            unavailable_test(f"{generator}_closure", generator, f"{LABEL[generator]}: reference calculation", "reference / printed")
            continue
        if kind == "estarlight":
            model = EstarlightModel(MESON[meson]["pid"], 1, 1, options["ebeam"] / ME, options["hbeam"] / MP)
            reference = model.cross_section((max(setup.q2_generated[0], 1e-30), setup.q2_generated[1]))
        else:
            reference = Lager(meson, options["ebeam"], options["hbeam"]).cross_section((max(setup.q2_generated[0], 1e-12), setup.q2_generated[1]))
        closure[generator] = (reference, setup.samples[generator]["sigma_nb"], reference / setup.samples[generator]["sigma_nb"])
        ok = abs(closure[generator][2] - 1) < CLOSURE_TOLERANCE
        test(f"{generator}_closure", f"{LABEL[generator]}: reference calculation reproduces the printed cross section",
             f"the generator's formulae integrated independently over the generated range, over the printed cross section; within {CLOSURE_TOLERANCE:.0%} of 1",
             "reference / printed", 1.0, closure[generator][2], ok, "agree" if ok else "differ")
    for generator in generators:
        if generator in setup.unavailable:
            unavailable_test(f"{generator}_events", generator, f"{LABEL[generator]}: events", "bad events")
            continue
        sample = setup.samples[generator]
        relative = sample["imbalance"] / math.sqrt(setup.s)
        bad = int(np.count_nonzero(~sample["content"] | ~(relative < IMBALANCE_TOLERANCE)))
        events[generator] = {"events": len(relative), "wrong_content": int(np.count_nonzero(~sample["content"])),
                             "max_imbalance_gev": float(sample["imbalance"].max()), "median_imbalance_gev": float(np.median(sample["imbalance"])),
                             "unbalanced": int(np.count_nonzero(~(relative < IMBALANCE_TOLERANCE)))}
        test(f"{generator}_events", f"{LABEL[generator]}: exclusive final state and four-momentum conservation",
             f"events whose final state is not e′ p′ and the decay products of the {symbol}, or whose four-momentum imbalance "
             f"exceeds {IMBALANCE_TOLERANCE:g} √s; none", "bad events", 0.0, float(bad), bad == 0, "none" if bad == 0 else f"{bad} events")

    # --- 2. unfolded cross sections
    w_edges = np.geomspace(threshold * 1.01, setup.w_max, N_W_BINS + 1)
    w_centres = np.sqrt(w_edges[1:] * w_edges[:-1])
    if photo:
        q2_fid = (0.0, Q2_PHOTO)
        w_window = w_hera
    else:
        q2_fid = setup.q2_generated
        w_window = (W_WINDOW[0] * setup.w_max, W_WINDOW[1] * setup.w_max)
    q2_edges = np.geomspace(*setup.q2_generated, N_Q2_BINS + 1) if not photo else np.array([1e-9, 1e-7, 1e-5, 1e-3, 1e-2, 1e-1, 1.0])
    sigma_w = {g: setup.unfold_bins(g, w_edges, q2_fid) for g in available}
    sigma_q2 = {g: setup.unfold_bins(g, w_window, q2_edges) for g in available}
    sigma_window = {g: setup.unfold(g, w_window, q2_fid) for g in available}
    t_max = T_FIT_MAX[meson]
    slopes = {g: setup.t_slope(g, w_window, q2_fid, (0.0, t_max)) for g in available}

    def ratio(a, b):
        value = a[0] / b[0] if b[0] > 0 and a[0] > 0 else float("nan")
        return value, value * math.hypot(a[1] / a[0], b[1] / b[0]) if math.isfinite(value) else float("nan")

    def in_band(value, error, band):
        return bool(math.isfinite(value) and value + N_SIGMA * error >= band[0] and value - N_SIGMA * error <= band[1])

    # --- 3. generator / eSTARlight
    ratios, shape_ratios, threshold_ratio = {}, {}, None
    band = f"{RATIO_BAND[0]:g}–{RATIO_BAND[1]:g}"
    range_text = (f"{w_window[0]:.0f} < W < {w_window[1]:.0f} GeV, " + (f"Q² < {Q2_PHOTO:g} GeV²" if photo else f"{q2_fid[0]:g} < Q² < {q2_fid[1]:g} GeV²"))
    for generator in generators:
        if generator == "estarlight":
            continue
        if generator in setup.unavailable:
            unavailable_test(f"ratio_{generator}_estarlight", generator, f"{LABEL[generator]} / eSTARlight", f"{LABEL[generator]} / eSTARlight")
            if not photo:
                unavailable_test(f"ratio_q2_{generator}_estarlight", generator, f"Q² dependence of {LABEL[generator]} / eSTARlight", "double ratio")
            elif meson in ("jpsi", "upsilon"):
                unavailable_test(f"threshold_ratio_{generator}_estarlight", generator, f"{LABEL[generator]} / eSTARlight near threshold", f"{LABEL[generator]} / eSTARlight")
            continue
        ratios[generator] = ratio(sigma_window[generator], sigma_window["estarlight"])
        ok = in_band(*ratios[generator], RATIO_BAND)
        test(f"ratio_{generator}_estarlight", f"σ(γ*p → {symbol}p), {LABEL[generator]} / eSTARlight",
             f"σ_T + σ_L unfolded in {range_text}; within {band}", f"{LABEL[generator]} / eSTARlight", 1.0, ratios[generator][0], ok,
             "agree" if ok else "differ")
        if not photo:
            per_bin = [ratio((sigma_q2[generator][0][i], sigma_q2[generator][1][i]), (sigma_q2["estarlight"][0][i], sigma_q2["estarlight"][1][i]))
                       for i in (0, N_Q2_BINS - 1)]
            shape_ratios[generator] = ratio(per_bin[1], per_bin[0])
            ok = in_band(*shape_ratios[generator], SHAPE_BAND)
            test(f"ratio_q2_{generator}_estarlight", f"Q² dependence of {LABEL[generator]} / eSTARlight",
                 f"that ratio in {q2_edges[-2]:.3g} < Q² < {q2_edges[-1]:.3g} GeV² over {q2_edges[0]:.3g} < Q² < {q2_edges[1]:.3g} GeV²; within {SHAPE_BAND[0]:g}–{SHAPE_BAND[1]:g}",
                 "double ratio", 1.0, shape_ratios[generator][0], ok, "agree" if ok else "differ")
        elif generator == "lager":
            w_threshold = (threshold * 1.01, 2 * threshold)
            threshold_ratio = ratio(setup.unfold("lager", w_threshold, q2_fid), setup.unfold("estarlight", w_threshold, q2_fid))
            ok = in_band(*threshold_ratio, RATIO_BAND)
            test("threshold_ratio_lager_estarlight", f"σ(γp → {symbol}p) near threshold, lAger / eSTARlight",
                 f"unfolded in {w_threshold[0]:.1f} < W < {w_threshold[1]:.1f} GeV, Q² < {Q2_PHOTO:g} GeV²; within {band}",
                 "lAger / eSTARlight", 1.0, threshold_ratio[0], ok, "agree" if ok else "differ")

    # --- 4. HERA
    hera_results = {g: {} for g in generators}

    def hera_test(generator, key, title, quantity, description, value, error, reference, allowed, passed_text=("compatible", "incompatible")):
        if generator in setup.unavailable:
            unavailable_test(f"{generator}_hera_{key}", generator, f"{LABEL[generator]}: {title}", quantity)
            return
        ok = bool(math.isfinite(value) and abs(value - reference) <= allowed + N_SIGMA * error)
        hera_results[generator][key] = {"value": value, "error": error, "reference": reference, "allowed": allowed, "pass": ok}
        test(f"{generator}_hera_{key}", f"{LABEL[generator]}: {title}", description, quantity, reference, value, ok, passed_text[0] if ok else passed_text[1])

    reachable = [p for p in hera.get("sigma", []) if p["window"][1] <= 1.001 * setup.w_max] if photo else []
    point = max(reachable, key=lambda p: p["w"]) if reachable else None
    fits_w, fits_q2 = {}, {}
    for generator in generators:
        have = generator in setup.samples
        if photo:
            if point:
                value, error = setup.unfold(generator, point["window"], q2_fid) if have else (float("nan"), 0.0)
                side = 1 if value > point["value"] else -1
                allowed = N_SIGMA * data_error(point, side) + SIGMA_ALLOWANCE * point["value"]
                hera_test(generator, "sigma", f"σ(γp → {symbol}p) at W = {point['w']:g} GeV", "σ [nb]",
                          f"unfolded in {point['window'][0]:g} < W < {point['window'][1]:g} GeV, Q² < {Q2_PHOTO:g} GeV², against "
                          f"{number(float(point['value']))} nb ({point['ref']}); within {N_SIGMA:g} data errors + {SIGMA_ALLOWANCE:.0%}",
                          value, error, point["value"], allowed)
            entry = hera.get("delta")
            fit_range = (max(W_HERA_MIN, entry["w_range"][0]), min(setup.w_max, entry["w_range"][1])) if entry else None
            if entry and fit_range[1] >= DELTA_MIN_RANGE * fit_range[0]:
                fit_edges = np.geomspace(*fit_range, N_DELTA_BINS + 1)
                if have:
                    values, errors = setup.unfold_bins(generator, fit_edges, q2_fid)
                    used = values > 0
                if have and np.count_nonzero(used) >= 3:
                    coefficients, errors = weighted_line(np.log(np.sqrt(fit_edges[1:] * fit_edges[:-1]))[used], np.log(values[used]), errors[used] / values[used])
                    fits_w[generator] = (float(coefficients[0]), float(errors[0]), *fit_range)
                else:
                    fits_w[generator] = (float("nan"), 0.0, *fit_range)
                side = 1 if fits_w[generator][0] > entry["value"] else -1
                hera_test(generator, "delta", "W dependence, σ ∝ W^δ", "δ",
                          f"fit to the unfolded σ(W) in {fits_w[generator][2]:.0f} < W < {fits_w[generator][3]:.0f} GeV, against "
                          f"{entry['value']:g} ({entry['ref']}, {entry['w_range'][0]:g} < W < {entry['w_range'][1]:g} GeV); within {N_SIGMA:g} data errors + {DELTA_ALLOWANCE:g}",
                          fits_w[generator][0], fits_w[generator][1], entry["value"], N_SIGMA * data_error(entry, side) + DELTA_ALLOWANCE)
            if "b" in hera:
                entry = hera["b"]
                t_range = (entry["t_range"][0], min(entry["t_range"][1], t_max))
                quadratic = meson == "rho"
                value, error, _ = setup.t_slope(generator, w_window, q2_fid, t_range, quadratic) if have else (float("nan"), 0.0, None)
                side = 1 if value > entry["value"] else -1
                hera_test(generator, "b", "t slope", "b [GeV⁻²]",
                          f"fit of exp(−b|t|{' + ct²' if quadratic else ''}) in {t_range[0]:g} < |t| < {t_range[1]:g} GeV², {range_text}, against "
                          f"{entry['value']:g} GeV⁻² at W = {entry['w']:g} GeV ({entry['ref']}); within {N_SIGMA:g} data errors + {B_ALLOWANCE:.0%}",
                          value, error, entry["value"], N_SIGMA * data_error(entry, side) + B_ALLOWANCE * entry["value"])
        else:
            if "n" in hera:
                entry = hera["n"]
                used = (q2_edges[:-1] >= entry["q2_range"][0] * 0.8) & (q2_edges[1:] <= entry["q2_range"][1] * 1.25)
                q2_centres = np.sqrt(q2_edges[1:] * q2_edges[:-1])
                if have and np.count_nonzero(used & (sigma_q2[generator][0] > 0)) >= 3:
                    used &= sigma_q2[generator][0] > 0
                    coefficients, errors = weighted_line(np.log(q2_centres[used] + setup.mass ** 2), np.log(sigma_q2[generator][0][used]),
                                                         sigma_q2[generator][1][used] / sigma_q2[generator][0][used])
                    fits_q2[generator] = (float(-coefficients[0]), float(errors[0]), float(q2_edges[:-1][used].min()), float(q2_edges[1:][used].max()))
                else:
                    fits_q2[generator] = (float("nan"), 0.0, *entry["q2_range"])
                side = 1 if fits_q2[generator][0] > entry["value"] else -1
                hera_test(generator, "n", "Q² dependence, σ ∝ (Q² + M²)^−n", "n",
                          f"fit to the unfolded σ(Q²) in {fits_q2[generator][2]:.2g} < Q² < {fits_q2[generator][3]:.2g} GeV², "
                          f"{w_window[0]:.0f} < W < {w_window[1]:.0f} GeV, against {entry['value']:g} at W = {entry['w']:g} GeV ({entry['ref']}); "
                          f"within {N_SIGMA:g} data errors + {N_ALLOWANCE:g}",
                          fits_q2[generator][0], fits_q2[generator][1], entry["value"], N_SIGMA * data_error(entry, side) + N_ALLOWANCE)
            table = hera.get("sigma_q2")
            if table and 1.1 * table["w"] <= setup.w_max:
                q2, value_ref, stat, up, down = table["rows"][0]
                value, error = setup.unfold(generator, (0.9 * table["w"], 1.1 * table["w"]), (0.8 * q2, 1.25 * q2)) if have else (float("nan"), 0.0)
                side = 1 if value > value_ref else -1
                relative = math.hypot(math.hypot(stat, up if side > 0 else down) / value_ref, table["norm"][0 if side > 0 else 1])
                hera_test(generator, "sigma", f"σ(γ*p → {symbol}p) at Q² = {q2:g} GeV², W = {table['w']:g} GeV", "σ [nb]",
                          f"σ_T + σ_L unfolded in {0.8 * q2:.3g} < Q² < {1.25 * q2:.3g} GeV², {0.9 * table['w']:.0f} < W < {1.1 * table['w']:.0f} GeV, "
                          f"against {value_ref:g} nb ({table['ref']}); within {N_SIGMA:g} data errors + {SIGMA_ALLOWANCE:.0%}",
                          value, error, value_ref, (N_SIGMA * relative + SIGMA_ALLOWANCE) * value_ref)
    (out / "tests.json").write_text(json.dumps({"tests": tests}, indent=1))

    # --- 5. what the samples are made of
    properties = {}
    for generator in available:
        sample = setup.samples[generator]
        q2_range = setup.q2_range(generator, q2_fid)
        mask = (sample["w"] >= w_window[0]) & (sample["w"] < w_window[1]) & (sample["q2"] >= q2_range[0]) & (sample["q2"] < q2_range[1])
        poisson = sample["weight_nb"] * math.sqrt(max(np.count_nonzero(mask), 1))
        flux_ratio = models.GENERATOR_FLUX["sartre" if generator.startswith("sartre") else generator](
            np.clip(sample["y"], 1e-9, 1 - 1e-9), np.clip(sample["q2"], 1e-30, None), setup.s) / flux_t(
            np.clip(sample["y"], 1e-9, 1 - 1e-9), np.clip(sample["q2"], 1e-30, None))
        properties[generator] = {
            "printed_nb": sample["sigma_nb"], "events": len(sample["q2"]), "events_in_window": int(np.count_nonzero(mask)),
            "mean_epsilon": float(sample["eps"][mask].mean()) if mask.any() else None,
            "mean_to_epsilon_1": float(sample["to_epsilon_1"][mask].mean()) if mask.any() else None,
            "error_over_poisson": counts(sample, mask)[1] / poisson,
            "repeated_t": float(np.mean(sample["t"][1:] == sample["t"][:-1])),
            "coherent_fraction": float(np.mean(sample["coherent"])),
            "longitudinal_fraction": float(np.mean(sample["longitudinal"])) if "longitudinal" in sample else None,
            "flux_over_benchmark": [float(np.nanmin(flux_ratio)), float(np.nanmax(flux_ratio))],
            "q2_min": float(sample["q2"].min()), "w_min": float(sample["w"].min()), "w_max": float(sample["w"].max()),
            "sigma_with_br_nb": sample.get("sigma_with_br_nb"), "root_finder_errors": sample.get("root_finder_errors"),
            "b": slopes[generator][:2]}

    comparison = {"setup": args.setup, "meson": meson, "regime": regime, "s": setup.s, "w_window": w_window, "q2_fiducial": q2_fid,
                  "unavailable": setup.unavailable, "closure": closure, "events": events, "properties": properties,
                  "w_edges": w_edges, "sigma_w": sigma_w, "q2_edges": q2_edges, "sigma_q2": sigma_q2, "sigma_window": sigma_window,
                  "ratios": ratios, "ratio_q2_last_over_first": shape_ratios, "threshold_ratio": threshold_ratio,
                  "fits_w": fits_w, "fits_q2": fits_q2, "hera": hera_results}
    (out / "comparison.json").write_text(json.dumps(
        comparison, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else [v.tolist() if hasattr(v, "tolist") else v for v in o]))

    # --- 6. figure
    fig, axes = plt.subplots(1, 3, figsize=(17, 4.9), facecolor="#fcfcfb", gridspec_kw={"wspace": 0.24})

    def style(ax, x_label, y_label):
        ax.grid(True, color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        ax.tick_params(labelsize=8, colors=INK2)
        ax.set_xlabel(x_label, fontsize=9, color=INK)
        ax.set_ylabel(y_label, fontsize=9, color=INK)
        for spine in ax.spines.values():
            spine.set_color("#c3c2b7")

    def draw(ax, centres, edges, values, errors, generator):
        shown = values > 0
        ax.stairs(np.where(shown, values, np.nan), edges, color=COLOR[generator], lw=1.0, alpha=0.5)
        ax.errorbar(centres[shown], values[shown], errors[shown], fmt="o", ms=4, color=COLOR[generator], lw=1.2, mec="#fcfcfb", mew=0.6,
                    label=LABEL[generator])

    for generator in available:
        draw(axes[0], w_centres, w_edges, *sigma_w[generator], generator)
        draw(axes[1], np.sqrt(q2_edges[1:] * q2_edges[:-1]), q2_edges, *sigma_q2[generator], generator)
        edges, values, errors = slopes[generator][2]
        per_photon = np.diff(edges) * flux_integral(setup.s, w_window, setup.q2_range(generator, q2_fid), n_w=80, n_q2=200)
        draw(axes[2], 0.5 * (edges[1:] + edges[:-1]), edges, values / per_photon, errors / per_photon, generator)
    if photo:
        for p in hera.get("sigma", []):
            axes[0].errorbar([p["w"]], [p["value"]], [[data_error(p, -1)], [data_error(p, 1)]], fmt="s", ms=5, color=INK, lw=1.2,
                             label=p["ref"] if p is hera["sigma"][0] or p["ref"] != hera["sigma"][0]["ref"] else None)
    elif hera.get("sigma_q2"):
        rows = np.array(hera["sigma_q2"]["rows"], float)
        axes[1].errorbar(rows[:, 0], rows[:, 1], [np.hypot(rows[:, 2], rows[:, 4]), np.hypot(rows[:, 2], rows[:, 3])], fmt="s", ms=5,
                         color=INK, lw=1.2, label=f"{hera['sigma_q2']['ref']}, W = {hera['sigma_q2']['w']:g} GeV")
    q2_text = f"Q² < {Q2_PHOTO:g} GeV²" if photo else f"{q2_fid[0]:g} < Q² < {q2_fid[1]:g} GeV²"
    for ax in axes[:2]:
        ax.set_xscale("log")
    for ax in axes:
        ax.set_yscale("log")
    style(axes[0], "W [GeV]", f"σ(γ*p → {symbol}p) [nb], {q2_text}")
    style(axes[1], "Q² [GeV²]", f"σ(γ*p → {symbol}p) [nb], {w_window[0]:.0f} < W < {w_window[1]:.0f} GeV")
    style(axes[2], "|t| [GeV²]", f"dσ(γ*p)/d|t| [nb/GeV²], {w_window[0]:.0f} < W < {w_window[1]:.0f} GeV, {q2_text}")
    axes[0].legend(fontsize=8, frameon=False)
    if not photo:
        axes[1].legend(fontsize=8, frameon=False)
    fig.suptitle(f"e p → e′ p′ {symbol}, {options['ebeam']}×{options['hbeam']} GeV, {regime}: σ_T + σ_L unfolded with one transverse flux"
                 + ("; lAger: " + setup.unavailable["lager"] if "lager" in setup.unavailable else ""),
                 fontsize=11, color=INK, x=0.125, ha="left", y=0.97)
    fig.savefig(out / "cross_sections.png", dpi=110, bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)

    # --- 7. report
    n_pass = sum(t["result"] == "pass" for t in tests)
    n_error = sum(t["result"] == "error" for t in tests)
    md = [f"# {args.setup}", "",
          f"e p → e′ p′ {symbol}, {options['ebeam']} GeV on {options['hbeam']} GeV (√s = {math.sqrt(setup.s):.1f} GeV), generated in "
          f"{setup.q2_generated[0]:g} < Q² < {setup.q2_generated[1]:g} GeV² (Sartre from 0.001 GeV²). Generators: "
          + ", ".join(LABEL[g] for g in generators) + ".", ""]
    if setup.unavailable:
        md += [f"**lAger was not run: {setup.unavailable['lager']}.** Its checks have the result `error`.", ""]
    md += [f"**{n_pass} of {len(tests)} checks pass" + (f", {n_error} could not be evaluated" if n_error else "") + ".**", "",
           "| check | quantity | value | passes when | verdict |", "|---|---|---|---|---|"] + md_checks
    md += ["", f"Generator statistical errors enter every range with {N_SIGMA:g} standard errors; they come from the scatter of "
           "50 consecutive batches of each sample.", "",
           "## Samples", "",
           "| generator | printed cross section [nb] | events | reference / printed | wrong final state | largest four-momentum imbalance [GeV] | "
           f"error / Poisson error | events repeating the previous t | lowest W [GeV] | ⟨ε⟩ in the window | flux / benchmark flux |",
           "|---|---|---|---|---|---|---|---|---|---|---|"]
    for generator in available:
        p, e = properties[generator], events[generator]
        md.append(f"| {LABEL[generator]} | {p['printed_nb']:.4g} ({setup.samples[generator]['printed']}) | {p['events']} | "
                  f"{number(closure[generator][2], spec='.4f') if generator in closure else '–'} | {e['wrong_content']} | {e['max_imbalance_gev']:.2g} | "
                  f"{p['error_over_poisson']:.2f} | {p['repeated_t']:.1%} | {p['w_min']:.3g} | {number(p['mean_epsilon'])} | "
                  f"{p['flux_over_benchmark'][0]:.4f}–{p['flux_over_benchmark'][1]:.4f} |")
    extra = []
    for generator in available:
        p = properties[generator]
        if p["longitudinal_fraction"] is not None:
            extra.append(f"{LABEL[generator]}: {p['coherent_fraction']:.1%} of the events are labelled coherent, {p['longitudinal_fraction']:.1%} longitudinal; all events are used.")
        if p["root_finder_errors"]:
            extra.append(f"lAger: {p['root_finder_errors']} `GSLRootFinder::Solve` errors in the log (solution for the t slope).")
        if p["sigma_with_br_nb"]:
            extra.append(f"eSTARlight also prints {p['sigma_with_br_nb']:.4g} nb with the branching ratio of its decay channel ({p['sigma_with_br_nb'] / p['printed_nb']:.4f}); not used.")
    md += [""] + [f"* {line}" for line in extra] + ["", "The window is " + range_text + ".", "",
           "## σ(γ*p → Vp) = σ_T + σ_L [nb]", "", "![cross sections](cross_sections.png)", "",
           "| W [GeV] | " + " | ".join(LABEL[g] for g in available) + " |", "|---|" + "---|" * len(available)]
    for i in range(N_W_BINS):
        md.append(f"| {w_edges[i]:.3g}–{w_edges[i + 1]:.3g} | " + " | ".join(number(sigma_w[g][0][i], sigma_w[g][1][i]) if sigma_w[g][0][i] > 0 else "–" for g in available) + " |")
    md += ["", (f"Q² < {Q2_PHOTO:g} GeV²" if photo else f"{q2_fid[0]:g} < Q² < {q2_fid[1]:g} GeV², flux-averaged") + ".", "",
           "| Q² [GeV²] | " + " | ".join(LABEL[g] for g in available) + " |", "|---|" + "---|" * len(available)]
    for i in range(len(q2_edges) - 1):
        md.append(f"| {q2_edges[i]:.3g}–{q2_edges[i + 1]:.3g} | " + " | ".join(number(sigma_q2[g][0][i], sigma_q2[g][1][i]) if sigma_q2[g][0][i] > 0 else "–" for g in available) + " |")
    md += ["", f"{w_window[0]:.0f} < W < {w_window[1]:.0f} GeV.", "",
           "| in the window | " + " | ".join(LABEL[g] for g in available) + " |", "|---|" + "---|" * len(available),
           "| σ(γ*p), flux-averaged [nb] | " + " | ".join(number(*sigma_window[g]) for g in available) + " |",
           "| over eSTARlight | " + " | ".join(number(*ratios[g]) if g in ratios else "1" for g in available) + " |",
           f"| b, exp(−b\\|t\\|) in \\|t\\| < {t_max:g} GeV² [GeV⁻²] | " + " | ".join(number(*slopes[g][:2]) for g in available) + " |"]
    if fits_w:
        md.append("| δ | " + " | ".join(number(*fits_w[g][:2]) if g in fits_w else "–" for g in available) + " |")
    if fits_q2:
        md.append("| n | " + " | ".join(number(*fits_q2[g][:2]) if g in fits_q2 else "–" for g in available) + " |")
    md.append("")
    (out / "report.md").write_text("\n".join(md))
    print("\n".join(md[:8 + len(md_checks)]))


if __name__ == "__main__":
    main()
