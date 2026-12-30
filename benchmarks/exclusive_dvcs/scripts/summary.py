#!/usr/bin/env python3
"""All setups on one page: results/exclusive_dvcs/summary.md, and results/exclusive_dvcs.json, the
benchmark result in the physics_benchmarks collect_tests format (definition from benchmark.json,
every setup's tests.json, pass fraction against the target).

  summary.py --benchmark benchmarks/exclusive_dvcs/benchmark.json --results results/exclusive_dvcs \
             --output results/exclusive_dvcs.json SETUP [SETUP ...]
"""
import argparse
import json
import sys
from pathlib import Path

COLUMNS = [  # header, test name without the exclusive_dvcs_<setup>_ prefix
    ("BH, EpIC / MILOU", "bh_cross_section"),
    ("BH in bins of Q², x, y, |t|: largest deviation", "bh_shape"),
    ("BH in bins of φ: largest deviation", "bh_phi"),
    ("DVCS, EpIC / MILOU", "dvcs_cross_section"),
    ("sum, EpIC / MILOU", "sum_cross_section"),
    ("DVCS t slope, EpIC / MILOU", "dvcs_t_slope"),
]
OWN = ["epic_process_sum", "milou_process_sum", "epic_momentum", "milou_momentum", "epic_fiducial", "milou_fiducial"]


def cell(test):
    value = f"{test['value']:.3g}"
    return value if test["result"] == "pass" else f"**{value}** ({test['verdict']})"


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--benchmark", required=True, help="benchmark.json: name, title, description, target")
    parser.add_argument("--results", required=True, help="results/exclusive_dvcs, one folder per setup")
    parser.add_argument("--output", required=True, help="the collect_tests JSON to write")
    parser.add_argument("setups", nargs="+")
    args = parser.parse_args()
    result = json.loads(Path(args.benchmark).read_text(encoding="utf-8"))
    results_dir = Path(args.results)
    tests, rows = [], []
    for setup in args.setups:
        setup_tests = json.loads((results_dir / setup / "tests.json").read_text(encoding="utf-8"))["tests"]
        tests += setup_tests
        prefix = f"exclusive_dvcs_{setup}_"
        by_name = {t["name"][len(prefix):]: t for t in setup_tests}
        n_pass = sum(t["result"] == "pass" for t in setup_tests)
        own = [name for name in OWN if by_name[name]["result"] != "pass"]
        rows.append(f"| [{setup}]({setup}/report.md) | {n_pass}/{len(setup_tests)} | "
                    + " | ".join(cell(by_name[name]) for _, name in COLUMNS)
                    + f" | {'all pass' if not own else '**' + ', '.join(own) + '**'} |")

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
          "Cross sections of e p → e′ p′ γ in each setup's fiducial range, from the Rivet analysis MC_EIC_DVCS; "
          "each setup's page has the numbers and figures.", "",
          "| setup | checks | " + " | ".join(header for header, _ in COLUMNS) + " | checks of each generator |",
          "|---|---|" + "---|" * len(COLUMNS) + "---|"] + rows + [
          "", "Bold: outside the range of the check (Bethe-Heitler within 3% integrated and within 10% in bins; "
          "DVCS and sum within 0.5–2; t slope within 0.8–1.25). The last column: sum of the processes against "
          "Bethe-Heitler plus DVCS (within 5%), four-momentum conservation, and generated events inside the "
          "fiducial range (at least 99%), for each generator.", ""]
    if versions.exists():
        md += ["```", versions.read_text().rstrip(), "```", ""]
    (results_dir / "summary.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
