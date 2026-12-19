#!/usr/bin/env python3
"""All setups on one page: results/photoproduction/summary.md, and results/photoproduction.json, the
benchmark result in the physics_benchmarks collect_tests format (definition from benchmark.json,
every setup's tests.json, pass fraction against the target).

  summary.py --benchmark benchmarks/photoproduction/benchmark.json --results results/photoproduction \
             --generators-file benchmarks/photoproduction/generators.yml --generators pythia6 pythia8 \
             --output results/photoproduction.json SETUP [SETUP ...]
"""
import argparse
import json
from pathlib import Path

import yaml


def cell(test):
    """The value of a check, with the verdict in bold when it does not pass."""
    if test is None:
        return "–"
    value = "–" if test["value"] is None else f"{test['value']:.3g}"
    return value if test["result"] == "pass" else f"{value} **{test.get('verdict', test['result'])}**"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--benchmark", required=True, help="benchmark.json: name, title, description, target")
    parser.add_argument("--results", required=True, help="results/photoproduction, one folder per setup")
    parser.add_argument("--generators-file", required=True, help="generators.yml")
    parser.add_argument("--generators", required=True, nargs="+")
    parser.add_argument("--output", required=True, help="the collect_tests JSON to write")
    parser.add_argument("setups", nargs="+")
    args = parser.parse_args()
    result = json.loads(Path(args.benchmark).read_text())
    with open(args.generators_file) as generators_file:
        titles = {name: options["title"] for name, options in yaml.safe_load(generators_file).items()}
    results_dir = Path(args.results)

    tests, sections = [], []
    for setup in args.setups:
        setup_tests = json.loads((results_dir / setup / "tests.json").read_text())["tests"]
        tests += setup_tests
        checks = list(dict.fromkeys(t["check"] for t in setup_tests))
        by_key = {(t["check"], t["generator"]): t for t in setup_tests}
        heading = (results_dir / setup / "report.md").read_text(encoding="utf-8").splitlines()[0].lstrip("# ")
        rows = []
        for check in checks:
            any_test = next(t for t in setup_tests if t["check"] == check)
            target = f"{any_test['target']:.4g}" if isinstance(any_test["target"], (int, float)) else str(any_test["target"])
            title = any_test["title"].split(": ", 1)[1].replace("|", "\\|")
            rows.append(f"| {title} | {any_test['quantity']} | {target} | "
                        + " | ".join(cell(by_key.get((check, g))) for g in args.generators) + " |")
        sections += [f"## [{heading}]({setup}/report.md)", "",
                     "| check | quantity | target | " + " | ".join(titles[g] for g in args.generators) + " |",
                     "|---|---|---|" + "---|" * len(args.generators)] + rows + [""]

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
    Path(args.output).write_text(json.dumps(result, indent=1, ensure_ascii=False), encoding="utf-8")

    counts = []
    for g in args.generators:
        own = [t for t in tests if t["generator"] == g]
        counts.append(f"| {titles[g]} | {sum(t['result'] == 'pass' for t in own)} of {len(own)} |")
    md = ["# Photoproduction and low Q²: Pythia6, Pythia8 and Sherpa against HERA data", "",
          f"{result['n_pass']} of {result['n_tests']} checks pass over {len(args.setups)} setups "
          f"(benchmark result: **{result['result']}**, target pass fraction {result['target']}). "
          "Each setup's page has the numbers and figures.", "",
          "| generator | checks passed |", "|---|---|"] + counts + [""] + sections + [
          "A value without remark agrees with its target; otherwise the verdict is given: *high* or *low* "
          "(the generator is above or below the reference), *differ* (the shape differs). Cross sections are "
          "compared within 20 % (σ(γp): 2 standard deviations of the measurement), distributions by χ²/ndf < 4 "
          "or a mean deviation below 20 %. –: the generator shares these samples with the configuration it is a "
          "variant of, or does not provide them (Sherpa: hard processes only; see the setup's page).", ""]
    (results_dir / "summary.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
