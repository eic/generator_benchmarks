#!/usr/bin/env python3
"""All setups on one page: results/charm_dis/summary.md, and results/charm_dis.json, the benchmark
result in the physics_benchmarks collect_tests format (definition from benchmark.json, every setup's
tests.json, pass fraction against the target).

  summary.py --benchmark benchmarks/charm_dis/benchmark.json --results results/charm_dis \
             --output results/charm_dis.json SETUP [SETUP ...]
"""
import argparse
import json
import sys
from pathlib import Path

LABEL = {"pythia8": "Pythia 8", "sherpa": "Sherpa", "herwig": "Herwig 7", "sherpa_bgf": "Sherpa, massive BGF", "pythia6": "Pythia 6"}
MECHANISM = {"zm": "charm from the proton", "bgf": "boson-gluon fusion", "mixed": "both, and resolved photons"}


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--benchmark", required=True, help="benchmark.json: name, title, description, target")
    parser.add_argument("--results", required=True, help="results/charm_dis, one folder per setup")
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
        reference = comparison["reference"]["fixed"]
        rows.append(f"| [{setup}]({setup}/report.md) | reference: boson-gluon fusion | | {reference['bgf']['cross_section_nb']:.4g} | "
                    f"{reference['bgf']['cross_section_nb'] / reference['inclusive_nb']:.4f} | "
                    f"{reference['bgf']['cross_section_nb'] / reference['zm']['cross_section_nb']:.3f} | 1 | | |")
        rows.append(f"| | reference: charm from the proton | | {reference['zm']['cross_section_nb']:.4g} | "
                    f"{reference['zm']['cross_section_nb'] / reference['inclusive_nb']:.4f} | 1 | "
                    f"{reference['zm']['cross_section_nb'] / reference['bgf']['cross_section_nb']:.3f} | | |")
        for sample, c in comparison["samples"].items():
            prefix = f"charm_dis_{setup}_{sample}_"
            fails = sorted(name[len(prefix):] for name in failed if name.startswith(prefix))
            parton = "" if c["parton_level_ratio"] is None else f"{c['parton_level_ratio']:.4f} ± {c['parton_level_ratio_error']:.4f}"
            rows.append(f"| | {LABEL.get(sample, sample)} | {MECHANISM[c['mechanism']]} | "
                        f"{c['cross_section_charm_nb']:.4g} ± {c['cross_section_charm_error_nb']:.2g} | "
                        f"{c['charm_fraction']:.4f} | {c['ratio_zm']:.3f} ± {c['ratio_zm_error']:.3f} | "
                        f"{c['ratio_bgf']:.3f} ± {c['ratio_bgf_error']:.3f} | {parton} | "
                        f"{'all pass' if not fails else '**' + ', '.join(fails) + '**'} |")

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
          "Fiducial cross sections of e p → e′ X with an open-charm hadron from the Rivet analysis MC_EIC_CHARM_DIS, against "
          "two leading-order references; each setup's page has the numbers and figures.", "",
          "| setup | sample | mechanism | σ charm [nb] | part of inclusive | / charm from the proton | / boson-gluon fusion | "
          "integrated at the reference's scale / reference | failing checks |",
          "|---|---|---|---|---|---|---|---|---|"] + rows + [
          "", "Checks per sample: charm cross section within 3% of the reference of its mechanism and within 5% in groups of "
          "bins of Q², x, y (for a sample whose events have another scale than the reference: the cross section integrated at "
          "the reference's scale within 3%); events with a recorded incoming charm quark have a charm hadron; equal numbers "
          "of charm hadrons and antihadrons; no charm hadrons of unknown kind; four-momentum conservation. Per setup: "
          "convergence of the reference integrations. The ratio to the reference of the other mechanism is a result, not a check.", ""]
    if versions.exists():
        md += ["```", versions.read_text().rstrip(), "```", ""]
    (results_dir / "summary.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
