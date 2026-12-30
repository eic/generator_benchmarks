#!/usr/bin/env python3
"""All setups on one page: results/inclusive_dis/summary.md, and results/inclusive_dis.json, the
benchmark result in the physics_benchmarks collect_tests format (definition from benchmark.json,
every setup's tests.json, pass fraction against the target).

  summary.py --benchmark benchmarks/inclusive_dis/benchmark.json --results results/inclusive_dis \
             --output results/inclusive_dis.json SETUP [SETUP ...]
"""
import argparse
import json
import sys
from pathlib import Path

LABEL = {"pythia8": "Pythia 8", "sherpa": "Sherpa", "herwig": "Herwig 7", "djangoh": "DJANGOH",
         "djangoh_rad": "DJANGOH with QED radiation", "pythia8_rad": "Pythia 8 with QED radiation",
         "herwig_rad": "Herwig 7 with QED radiation", "pythia6": "PYTHIA 6",
         "pythia6_rad": "PYTHIA 6 with RADGEN"}


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--benchmark", required=True, help="benchmark.json: name, title, description, target")
    parser.add_argument("--results", required=True, help="results/inclusive_dis, one folder per setup")
    parser.add_argument("--output", required=True, help="the collect_tests JSON to write")
    parser.add_argument("setups", nargs="+")
    args = parser.parse_args()
    result = json.loads(Path(args.benchmark).read_text(encoding="utf-8"))
    results_dir = Path(args.results)
    tests, rows = [], []
    for setup in args.setups:
        setup_tests = json.loads((results_dir / setup / "tests.json").read_text(encoding="utf-8"))["tests"]
        comparison = json.loads((results_dir / setup / "comparison.json").read_text(encoding="utf-8"))
        tests += setup_tests
        failed = {t["name"] for t in setup_tests if t["result"] != "pass"}
        for generator, c in list(comparison["generators"].items()) + list(comparison.get("information", {}).items()):
            prefix = f"inclusive_dis_{setup}_{generator}_"
            fails = sorted(name[len(prefix):] for name in failed if name.startswith(prefix))
            verdict = ("not checked" if generator in comparison.get("information", {})
                       else "all pass" if not fails else "**" + ", ".join(fails) + "**")
            worst = max((abs(r["ratio"] - 1) for rows_ in c["shape"].values() for r in rows_), default=0.0)
            rows.append(f"| [{setup}]({setup}/report.md) | {LABEL.get(generator, generator)} | {c['alpha']} | "
                        f"{c['cross_section_fiducial_nb']:.4g} | {c['reference_nb']:.4g} | "
                        f"{c['ratio']:.4f} ± {c['ratio_error']:.4f} | {worst:.3f} | {c['x_shifted']:.3f} | "
                        f"{c['q2_shifted']:.4f} | {verdict} |")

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
          "Fiducial cross sections of e p → e′ X from the Rivet analysis MC_EIC_DIS, against the leading-order "
          "reference with the same PDF set and the generator's α; each setup's page has the numbers and figures.", "",
          "| setup | generator | α | σ fiducial [nb] | reference [nb] | ratio | largest deviation in bins | x shifted | Q² shifted | failing checks |",
          "|---|---|---|---|---|---|---|---|---|---|"] + rows + [
          "", "Checks per generator: cross section within 3% of the reference; within 5% in groups of bins of Q², x, y; "
          "at most 5% (1%) of the events with an electron x (Q²) more than 2% from the parton momentum fraction "
          "(scale squared) recorded for the hard process; four-momentum conservation. Per setup: convergence of the "
          "reference integration.", ""]
    if versions.exists():
        md += ["```", versions.read_text().rstrip(), "```", ""]
    (results_dir / "summary.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
