#!/usr/bin/env python3
"""Cross section and event count of an EpIC sample, from the run attributes EpIC writes at the end
of its HepMC3 file (integrated_cross_section_value, in nb) and the times in its log.

  epic_info.py --events events.hepmc --log epic.log --info sample.json
"""
import argparse
import json
import os
import re
from pathlib import Path

TAIL_BYTES = 65536


def run_attributes(path):
    """The 'A <name> <value>' lines of the run information at the end of the file."""
    with open(path, "rb") as events:
        events.seek(max(0, os.path.getsize(path) - TAIL_BYTES))
        tail = events.read().decode(errors="replace")
    return dict(re.findall(r"^A ([a-z_]+) (.*)$", tail, flags=re.MULTILINE))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--events", required=True, help="EpIC's HepMC3 file")
    parser.add_argument("--log", required=True, help="EpIC's log")
    parser.add_argument("--info", required=True, help="JSON to write: cross section [nb] and event count")
    args = parser.parse_args()
    attributes = run_attributes(args.events)
    try:
        info = {
            "generator": "epic",
            "cross_section_nb": float(attributes["integrated_cross_section_value"]),
            "cross_section_error_nb": float(attributes["integrated_cross_section_uncertainty"]),
            "events": int(attributes["generated_events_number"]),
            "events_skipped": 0,
        }
    except KeyError as missing:
        raise SystemExit(f"{args.events}: no run attribute {missing}; did EpIC finish?")
    log = Path(args.log).read_text(errors="replace")
    for key, pattern in (("initialisation_s", r"Initialization time \[s\]: (\S+)"),
                         ("generation_s", r"Generation time \(total\) \[s\]: (\S+)")):
        match = re.search(pattern, log)
        if match:
            info[key] = float(match.group(1))
    Path(args.info).write_text(json.dumps(info, indent=1) + "\n")
    print(f"{info['events']} events, {info['cross_section_nb']:.6g} +- {info['cross_section_error_nb']:.3g} nb")


if __name__ == "__main__":
    main()
