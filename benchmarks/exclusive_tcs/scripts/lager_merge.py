#!/usr/bin/env python3
"""Merge the runs of one lAger sample into one HepMC3 file, and their cross sections.

lAger's cross section is volume * events / trials, with the same volume in every run, so the merged
one is (sum of events) / (sum of events / cross section).

  lager_merge.py --runs run0 run1 ... --maximum maximum.json --events events.hepmc --info sample.json
"""
import argparse
import json
import math
import re
from pathlib import Path


def only(folder, pattern):
    files = sorted(Path(folder).glob(pattern))
    if len(files) != 1:
        raise SystemExit(f"{folder}: {len(files)} files {pattern}, expected 1; did lAger finish?")
    return files[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--runs", nargs="+", required=True, help="output folders of the runs")
    parser.add_argument("--maximum", required=True, help="JSON of lager_config.py")
    parser.add_argument("--events", required=True, help="HepMC3 file to write")
    parser.add_argument("--info", required=True, help="JSON to write: cross section [nb] and event count")
    args = parser.parse_args()

    total, inverse, written = 0, 0.0, 0
    with open(args.events, "w") as output:
        output.write("HepMC::Version 3.03.00\nHepMC::Asciiv3-START_EVENT_LISTING\n")
        for run in args.runs:
            log = only(run, "*.log").read_text(errors="replace")
            events = re.search(r"Total number of generated events: (\d+)", log)
            sigma = re.search(r"Total accepted cross section \[nb\]: (\S+)", log)
            if not events or not sigma:
                raise SystemExit(f"{run}: no cross section in the log; did lAger finish?")
            total += int(events.group(1))
            inverse += int(events.group(1)) / float(sigma.group(1))
            with open(only(run, "*.hepmc")) as source:
                for line in source:
                    if line.startswith("HepMC::") or not line.strip():
                        continue
                    if line.startswith("E "):   # lAger numbers every event 0
                        fields = line.split()
                        fields[1] = str(written)
                        written += 1
                        line = " ".join(fields) + "\n"
                    output.write(line)
        output.write("HepMC::Asciiv3-END_EVENT_LISTING\n\n")
    if written != total:
        raise SystemExit(f"{written} events in the HepMC3 files, {total} in the logs")
    sigma = total / inverse
    info = {
        "generator": "lager", "runs": len(args.runs), "events": total, "events_skipped": 0,
        # of the range lAger samples, which is larger than the fiducial range, and distorted outside it
        "cross_section_nb": sigma, "cross_section_error_nb": sigma / math.sqrt(total),
        # the fiducial cross section is volume * (fiducial events) / trials: the statistical error of the
        # sample is all of its error
        "integral_from_events": True,
        **json.loads(Path(args.maximum).read_text(encoding="utf-8")),
    }
    Path(args.info).write_text(json.dumps(info, indent=1) + "\n")
    print(f"{total} events, {sigma:.6g} nb in the range sampled")


if __name__ == "__main__":
    main()
