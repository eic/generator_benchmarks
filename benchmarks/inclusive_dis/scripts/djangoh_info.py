#!/usr/bin/env python3
"""sample.json of a DJANGOH run, from its standard output file (<OUTFILENAM>_out.dat).

DJANGOH (HERACLES) integrates the cross section in the cuts of the steering card and samples the
requested number of events; LEPTO and JETSET then make the hadronic final state. Events for which
that fails are not written to the HepMC3 file, and the cross section DJANGOH gives the written events
is the integrated one times the written part. That is the cross section of the sample.

  djangoh_info.py djangoh_out.dat --name djangoh [--label born] > sample.json
"""
import argparse
import json
import re
import sys

NUMBER = r"([-+]?[0-9.]+(?:[EeDd][-+]?[0-9]+)?)"
# as HERACLES lists them after the integration: (label in sample.json, text in the output)
CHANNELS = [
    ("nc_non_radiative", r"\*\* NEUTRAL CURRENT:.*?VIRTUAL & SOFT CONTRIBUTIONS\s+SIG2\s+"),
    ("nc_initial_state_radiation", r"\*\* NEUTRAL CURRENT:.*?INITIAL STATE LEPTONIC RADIATION\s+"),
    ("nc_final_state_radiation", r"\*\* NEUTRAL CURRENT:.*?FINAL STATE LEPTONIC RADIATION\s+"),
    ("nc_compton", r"\*\* NEUTRAL CURRENT:.*?COMPTON CONTRIBUTION\s+"),
    ("cc_non_radiative", r"\*\* CHARGED CURRENT:.*?VIRTUAL & SOFT CONTRIBUTIONS\s+SIG2C\s+"),
    ("cc_leptonic_radiation_kp", r"\*\* CHARGED CURRENT:.*?LEPTONIC RADIATION \(1/k\.p\)\s+SIG31C\s+"),
    ("cc_quarkonic_radiation", r"\*\* CHARGED CURRENT:.*?QUARKONIC RADIATION \(1/k\.q\)\s+SIG32C\s+"),
    ("cc_leptonic_radiation_kqs", r"\*\* CHARGED CURRENT:.*?LEPTONIC RADIATION \(1/k\.qs\)\s+SIG33C\s+"),
]


def number(text):
    return float(text.replace("D", "E").replace("d", "e"))


def find(pattern, text, what):
    match = re.search(pattern, text, re.S)
    if not match:
        raise SystemExit(f"djangoh_info.py: no {what} in the output of DJANGOH")
    return match


def parse(text):
    """The numbers of one run: cross sections in nb."""
    integrated = {}
    for label, pattern in CHANNELS:
        match = re.search(pattern + NUMBER + r"\s+\+/-\s+" + NUMBER + r"\s+NB", text, re.S)
        if match and number(match.group(1)) != 0:
            integrated[label] = [number(match.group(1)), number(match.group(2))]
    if not integrated:
        raise SystemExit("djangoh_info.py: no integrated cross section in the output of DJANGOH")
    total = sum(value for value, _ in integrated.values())
    error = sum(error**2 for _, error in integrated.values()) ** 0.5
    requested = int(find(r"NUMBER OF EVENTS REQUESTED\s+NEVENT =\s+([0-9]+)", text, "number of events").group(1))
    written = find(r"HepMC3 output:\s+([0-9]+) Events written\s+([0-9]+) Events without hadronic final state, not written"
                   r"\s+Cross section of the written events =\s+" + NUMBER + r" nb", text, "HepMC3 summary")
    n_written, n_failed, sigma_written = int(written.group(1)), int(written.group(2)), number(written.group(3))
    masses = find(r"BOSON MASSES:\s+MW =\s+" + NUMBER + r" GEV,\s+MZ =\s+" + NUMBER + r" GEV,\s+SW2 =\s+" + NUMBER,
                  text, "boson masses")
    lpar = {int(i): int(v) for i, v in re.findall(r"LPAR\(\s*([0-9]+)\) =\s+(-?[0-9]+)", text)}
    version = re.search(r"VERSION\s+([0-9.]+)", text)
    cuts = {name.lower(): number(value) for name, value in
            re.findall(r"\b(XMIN|XMAX|Q2MIN|WMIN|YMIN|YMAX)=\s*" + NUMBER, text)}
    return {
        "version": version.group(1) if version else "unknown",
        # the part of the integrated cross section whose events have a hadronic final state
        "cross_section_nb": total * n_written / requested,
        "cross_section_error_nb": error * n_written / requested,
        "cross_section_integrated_nb": total,
        "cross_section_written_nb": sigma_written,
        "channels_nb": {label: value for label, (value, _) in integrated.items()},
        "events": n_written, "events_requested": requested, "events_failed_hadronisation": n_failed,
        "rejected_fraction": 1 - n_written / requested,
        "parameters": {"m_w": number(masses.group(1)), "m_z": number(masses.group(2)), "sin2_theta": number(masses.group(3)),
                       "lpar": lpar, "cuts": cuts},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("output", help="<OUTFILENAM>_out.dat of the run")
    parser.add_argument("--name", default="djangoh", help="name of the sample in the benchmark")
    parser.add_argument("--label", default="born", help="what the card switches on: born or radiative")
    args = parser.parse_args()
    with open(args.output, errors="replace") as f:
        result = parse(f.read())
    # the writer rounds its cross section to five digits
    if abs(result["cross_section_written_nb"] / result["cross_section_nb"] - 1) > 1e-3:
        raise SystemExit("djangoh_info.py: the cross section of the written events is not the integrated one times "
                         f"the written part: {result['cross_section_written_nb']} against {result['cross_section_nb']} nb")
    print(json.dumps({"generator": args.name, "mode": args.label, **result}, indent=1))


if __name__ == "__main__":
    sys.exit(main())
