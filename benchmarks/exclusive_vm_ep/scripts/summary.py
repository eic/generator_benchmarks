#!/usr/bin/env python3
"""All setups on one page: results/exclusive_vm_ep/summary.md and summary.png, and
results/exclusive_vm_ep.json, the benchmark result in the collect_tests format (definition from
benchmark.json, every setup's tests.json, pass fraction against the target; "error" when a check could
not be evaluated, as for lAger samples of a container whose lAger does not start).

  summary.py --benchmark benchmarks/exclusive_vm_ep/benchmark.json --results results/exclusive_vm_ep \
             --output results/exclusive_vm_ep.json SETUP [SETUP ...]
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

GENERATORS = ["estarlight", "sartre", "sartre_nocorr", "lager"]
LABEL = {"estarlight": "eSTARlight", "sartre": "Sartre", "sartre_nocorr": "Sartre, no corrections", "lager": "lAger"}
COLOR = {"estarlight": "#eb6834", "sartre": "#2a78d6", "sartre_nocorr": "#7fb2ea", "lager": "#1baf7b"}


def value(test, spec=".3g"):
    if test is None:
        return ""
    if test["result"] == "error":
        return "**error**"
    text = f"{test['value']:{spec}}" if test["value"] is not None else "–"
    return text if test["result"] == "pass" else f"**{text}**"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--benchmark", required=True)
    parser.add_argument("--results", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("setups", nargs="+")
    args = parser.parse_args()
    result = json.loads(Path(args.benchmark).read_text())
    results_dir = Path(args.results)
    tests, rows, hera_rows, comparisons, unavailable = [], [], [], {}, set()
    for setup in args.setups:
        setup_tests = json.loads((results_dir / setup / "tests.json").read_text())["tests"]
        comparisons[setup] = json.loads((results_dir / setup / "comparison.json").read_text())
        unavailable |= set(comparisons[setup]["unavailable"].values())
        tests += setup_tests
        prefix = f"exclusive_vm_ep_{setup}_"
        by_name = {t["name"][len(prefix):]: t for t in setup_tests}
        n_pass = sum(t["result"] == "pass" for t in setup_tests)
        failing = ", ".join(f"`{name}`" for name, t in by_name.items() if t["result"] == "fail")
        window = comparisons[setup]["sigma_window"]
        rows.append(f"| [{setup}]({setup}/report.md) | {n_pass}/{len(setup_tests)} | "
                    + f"{window['estarlight'][0]:.4g} | "
                    + " | ".join(value(by_name.get(f"ratio_{g}_estarlight")) for g in GENERATORS[1:])
                    + f" | {value(by_name.get('threshold_ratio_lager_estarlight'))} | {failing} |")
        for key in ("sigma", "delta", "b", "n"):
            entries = {g: by_name.get(f"{g}_hera_{key}") for g in GENERATORS}
            if any(entries.values()):
                reference = next(t for t in entries.values() if t)
                hera_rows.append(f"| {setup} | {reference['quantity']} | {reference['target']:.4g} | "
                                 + " | ".join(value(entries[g]) for g in GENERATORS) + " |")

    result["target"] = float(result["target"])
    result["tests"] = tests
    result["n_tests"] = len(tests)
    for outcome in ("pass", "fail", "error"):
        result[f"n_{outcome}"] = sum(t["result"] == outcome for t in tests)
    result["maximum"] = sum(t.get("weight", 1.0) for t in tests)
    result["sum"] = sum(t.get("weight", 1.0) for t in tests if t["result"] == "pass")
    result["value"] = result["sum"] / result["maximum"] if tests else -1
    result["result"] = ("error" if not tests or result["n_error"]
                        else "pass" if result["value"] >= result["target"] else "fail")
    Path(args.output).write_text(json.dumps(result, indent=1))

    # photoproduction: sigma(gamma p -> V p) against W, one panel per meson, all beam energies
    mesons = [m for m in ("rho", "phi", "jpsi", "upsilon") if any(c["meson"] == m and c["regime"] == "photo" for c in comparisons.values())]
    if mesons:
        fig, axes = plt.subplots(1, len(mesons), figsize=(4.6 * len(mesons), 4.4), facecolor="#fcfcfb", squeeze=False)
        for ax, meson in zip(axes[0], mesons):
            for setup, c in comparisons.items():
                if c["meson"] != meson or c["regime"] != "photo":
                    continue
                edges = np.array(c["w_edges"])
                centres = np.sqrt(edges[1:] * edges[:-1])
                for generator, (values, errors) in c["sigma_w"].items():
                    values, errors = np.array(values, float), np.array(errors, float)
                    shown = values > 0
                    ax.errorbar(centres[shown], values[shown], errors[shown], fmt="o" if "18x275" in setup else "^", ms=3.5, lw=1.0,
                                color=COLOR[generator], mec="#fcfcfb", mew=0.4,
                                label=f"{LABEL[generator]}, {setup.split('_')[2]}")
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlabel("W [GeV]", fontsize=9)
            ax.set_ylabel(f"σ(γp → {meson} p) [nb], Q² < 0.01 GeV²", fontsize=9)
            ax.grid(True, color="#e1e0d9", lw=0.6)
            ax.tick_params(labelsize=8)
            ax.legend(fontsize=6.5, frameon=False)
        fig.savefig(results_dir / "summary.png", dpi=110, bbox_inches="tight", facecolor=fig.get_facecolor())
        plt.close(fig)
    else:
        (results_dir / "summary.png").write_bytes(b"")

    md = [f"# {result['title']}", "",
          f"{result['n_pass']} of {result['n_tests']} checks pass over {len(args.setups)} setups, {result['n_fail']} fail, "
          f"{result['n_error']} could not be evaluated (benchmark result: **{result['result']}**, target pass fraction {result['target']}).", ""]
    if unavailable:
        md += ["**lAger was not run: " + "; ".join(sorted(unavailable)) + ".** Every check on lAger is an `error`.", ""]
    md += ["| setup | checks | eSTARlight σ(γ*p) in the window [nb] | " + " | ".join(f"{LABEL[g]} / eSTARlight" for g in GENERATORS[1:])
           + " | lAger / eSTARlight near threshold | failing checks |", "|---|---|---|---|---|---|---|---|"] + rows
    md += ["", "σ(γ*p → Vp) = σ_T + σ_L, unfolded with one transverse flux; photo: Q² < 0.01 GeV² and 30 GeV < W; dis: "
           "the generated Q² range and a W window (each setup's page). Bold: outside the range of the check.", "",
           "## Against HERA", "",
           "| setup | quantity | HERA | " + " | ".join(LABEL[g] for g in GENERATORS) + " |", "|---|---|---|---|---|---|---|"] + hera_rows
    md += ["", "Ranges, references and allowances are on each setup's page. ![photoproduction](summary.png)", ""]
    versions = results_dir / "versions.txt"
    if versions.exists():
        md += ["```", versions.read_text().rstrip(), "```", ""]
    (results_dir / "summary.md").write_text("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main()
