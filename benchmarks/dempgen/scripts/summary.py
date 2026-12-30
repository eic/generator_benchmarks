#!/usr/bin/env python3
"""All setups on one page: results/dempgen/summary.md, and results/dempgen.json, the benchmark result
in the physics_benchmarks collect_tests format (definition from benchmark.json, every setup's
tests.json, pass fraction against the target).

  summary.py --benchmark benchmarks/dempgen/benchmark.json --results results/dempgen \
             --output results/dempgen.json SETUP [SETUP ...]
"""
import argparse
import json
from pathlib import Path

COLUMNS = [  # header, test name without the dempgen_<setup>_ prefix, format of the value
    ("runs", "generator_runs", None),
    ("event record", "event_record", None),
    ("max \\|Δp\\| [GeV]", "four_momentum", ".1g"),
    ("max \\|m − m_PDG\\| [GeV]", "mass_shell", ".1g"),
    ("in range", "kinematic_range", None),
    ("seed", "seed", None),
    ("weight / reference, median", "weight_normalization", ".4g"),
    ("the same, 97.5% over 2.5%", "weight_shape", ".3g"),
    ("σ / σ(reference)", "cross_section", ".3g"),
    ("box coverage", "phase_space_coverage", ".3f"),
]


def cell(test, form):
    if test is None:
        return "–"
    if form is None:
        return "pass" if test["result"] == "pass" else "**fail**"
    value = format(test["value"], form)
    return value if test["result"] == "pass" else f"**{value}**"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--benchmark", required=True, help="benchmark.json: name, title, description, target")
    parser.add_argument("--results", required=True, help="results/dempgen, one folder per setup")
    parser.add_argument("--output", required=True, help="the collect_tests JSON to write")
    parser.add_argument("setups", nargs="+")
    args = parser.parse_args()
    result = json.loads(Path(args.benchmark).read_text())
    results_dir = Path(args.results)
    tests, rows = [], []
    for setup in args.setups:
        setup_tests = json.loads((results_dir / setup / "tests.json").read_text())["tests"]
        tests += setup_tests
        prefix = f"dempgen_{setup}_"
        by_name = {t["name"][len(prefix):]: t for t in setup_tests}
        comparison = json.loads((results_dir / setup / "comparison.json").read_text())
        n_pass = sum(t["result"] == "pass" for t in setup_tests)
        rows.append(f"| [{setup}]({setup}/report.md) | {comparison['process']} | {comparison['events']} | {n_pass}/{len(setup_tests)} | "
                    + " | ".join(cell(by_name.get(name), form) for _, name, form in COLUMNS) + " |")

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

    versions = results_dir / "versions.txt"
    md = [f"# {result['title']}", "",
          f"{result['n_pass']} of {result['n_tests']} checks pass over {len(args.setups)} setups "
          f"(benchmark result: **{result['result']}**, target pass fraction {result['target']}). "
          "Each setup's page has the numbers and figures.", "",
          "| setup | process | events | checks | " + " | ".join(header for header, _, _ in COLUMNS) + " |",
          "|---|---|---|---|" + "---|" * len(COLUMNS)] + rows + [
          "", "Bold: check failed. The last four columns exist for π⁺, where the benchmark has a reference "
          "calculation of the cross section: DEMPgen's event weight over the reference weight for the same "
          "four-vectors (median over events within 2% of 1; 97.5% over 2.5% quantile within 5% of 1), "
          "Σ weights / luminosity over the integrated reference cross section (0.8–1.25), and the share of the "
          "reference cross section inside the box DEMPgen samples (≥ 0.99).", ""]
    if versions.exists():
        md += ["```", versions.read_text().rstrip(), "```", ""]
    (results_dir / "summary.md").write_text("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main()
