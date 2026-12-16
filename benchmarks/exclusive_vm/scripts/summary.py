#!/usr/bin/env python3
"""All setups on one page: results/exclusive_vm/summary.md, and results/exclusive_vm.json, the
benchmark result in the physics_benchmarks collect_tests format (definition from benchmark.json,
every setup's tests.json, pass fraction against the target).

  summary.py --benchmark benchmarks/exclusive_vm/benchmark.json --results results/exclusive_vm \
             --output results/exclusive_vm.json SETUP [SETUP ...]
"""
import argparse
import json
from pathlib import Path

COLUMNS = [  # header, test name without the exclusive_vm_<setup>_ prefix
    ("reference / eSTARlight", "estarlight_closure"),
    ("eSTARlight without absorption / (A² × its e+p)", "estarlight_impulse_limit"),
    ("Sartre / eSTARlight", "ratio_fiducial"),
    ("the same, highest over lowest Q² bin", "ratio_q2_dependence"),
    ("Sartre σ(eA)/σ(ep) at x_ℙ < 0.01, highest over lowest Q² bin", "sartre_nuclear_ratio"),
    ("eSTARlight σ(eA)/σ(ep) at x_ℙ < 0.01, highest over lowest Q² bin", "estarlight_nuclear_ratio"),
]


def cell(test):
    value = f"{test['value']:.3g}"
    return value if test["result"] == "pass" else f"**{value}** ({test['verdict']})"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--benchmark", required=True, help="benchmark.json: name, title, description, target")
    parser.add_argument("--results", required=True, help="results/exclusive_vm, one folder per setup")
    parser.add_argument("--output", required=True, help="the collect_tests JSON to write")
    parser.add_argument("setups", nargs="+")
    args = parser.parse_args()
    result = json.loads(Path(args.benchmark).read_text())
    results_dir = Path(args.results)
    tests, rows = [], []
    for setup in args.setups:
        setup_tests = json.loads((results_dir / setup / "tests.json").read_text())["tests"]
        tests += setup_tests
        prefix = f"exclusive_vm_{setup}_"
        by_name = {t["name"][len(prefix):]: t for t in setup_tests}
        comparison = json.loads((results_dir / setup / "comparison.json").read_text())
        n_pass = sum(t["result"] == "pass" for t in setup_tests)
        rows.append(f"| [{setup}]({setup}/report.md) | {n_pass}/{len(setup_tests)} | "
                    + " | ".join(cell(by_name[name]) for _, name in COLUMNS)
                    + f" | {comparison['reference']['sartre_over_sqrt']:.3g} |")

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
          "Coherent cross sections in each setup's fiducial range; each setup's page has the numbers and figures.", "",
          "| setup | checks | " + " | ".join(header for header, _ in COLUMNS) + " | Sartre / eSTARlight formulae with √ |",
          "|---|---|" + "---|" * len(COLUMNS) + "---|"] + rows + [
          "", "Bold: outside the range of the check (reference within 2% of eSTARlight; eSTARlight without "
          "absorption within 5% of A² times its forward e+p cross section; ratios within 0.5–2; "
          "nuclear-ratio trend at least 0.8). The last column is not a check: Sartre over the reference "
          "calculation of eSTARlight's formulae with the Q² factor of σ(γ*p → Vp) entering σ(VN) under a "
          "square root, as the optical theorem has it, instead of linearly, as coded.", ""]
    if versions.exists():
        md += ["```", versions.read_text().rstrip(), "```", ""]
    (results_dir / "summary.md").write_text("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main()
