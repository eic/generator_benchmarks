#!/usr/bin/env python3
"""MILOU's ASCII event file (asc_15x50_dvcs.out, written by print_asc.f) as HepMC3, for Rivet.

Every event becomes one vertex: the beams (status 4) in, and the final-state particles (status 1)
out. The exchanged photon of MILOU's record is left out. Events with a momentum that is not a
number are skipped and counted. MILOU's events are unweighted; the cross section BASES integrated
(bases_ele_ipro2_5x50.out, nb) is written to the events in pb and to --info, with the event counts.

  milou2hepmc.py --events asc_15x50_dvcs.out --bases bases_ele_ipro2_5x50.out \
                 --output events.hepmc --info sample.json
"""
import argparse
import json
import math
import re
from pathlib import Path

import pyhepmc

NB_TO_PB = 1000.0


def bases_cross_section(path):
    """(cross section, error) in nb, as dvcs_ini.f writes them after the integration."""
    text = Path(path).read_text(errors="replace")
    value = re.search(r"Total cross-section \(nb\)\s*:\s*(\S+)", text)
    error = re.search(r"Error\s*:\s*(\S+)", text)
    if not value or not error:
        raise ValueError(f"no cross section in {path}")
    return float(value.group(1)), float(error.group(1))


def read_events(path):
    """Yield (header, particles): header is the list of numbers of the event line (0, event, lines,
    weight, process, radiation, x, Q2, y, -t, ...), particles are (status, pid, px, py, pz, E, m)."""
    header, particles = None, []
    with open(path, errors="replace") as lines:
        for line in lines:
            fields = line.split()
            if not fields:
                continue
            if "Event finished" in line:
                if header is not None:
                    yield header, particles
                header, particles = None, []
            elif fields[0] == "0" and len(fields) >= 10:
                try:
                    header = [float(field) for field in fields]
                except ValueError:
                    header = None
            elif header is not None and len(fields) == 14 and fields[0].isdigit():
                status, pid = int(fields[1]), int(fields[2])
                particles.append((status, pid) + tuple(float(field) for field in fields[6:11]))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--events", required=True, help="MILOU's asc_15x50_dvcs.out")
    parser.add_argument("--bases", required=True, help="MILOU's bases_ele_ipro2_5x50.out")
    parser.add_argument("--output", required=True, help="HepMC3 file to write")
    parser.add_argument("--info", required=True, help="JSON to write: cross section [nb] and event counts")
    parser.add_argument("--max-events", type=int, default=0, help="stop after this many events (0: all)")
    args = parser.parse_args()

    sigma, error = bases_cross_section(args.bases)
    n_written = n_bad = 0
    with pyhepmc.open(args.output, "w") as output:
        for header, particles in read_events(args.events):
            if args.max_events and n_written >= args.max_events:
                break
            beams = [p for p in particles if p[0] == 21 and p[1] != 22]
            final = [p for p in particles if p[0] == 1]
            if len(beams) != 2 or len(final) < 3 or not all(math.isfinite(x) for p in beams + final for x in p[2:]):
                n_bad += 1
                continue
            event = pyhepmc.GenEvent(pyhepmc.Units.GEV, pyhepmc.Units.MM)
            event.event_number = n_written
            vertex = pyhepmc.GenVertex()
            for status, pid, px, py, pz, energy, mass in beams:
                particle = pyhepmc.GenParticle((px, py, pz, energy), pid, 4)
                particle.generated_mass = mass
                vertex.add_particle_in(particle)
            for status, pid, px, py, pz, energy, mass in final:
                particle = pyhepmc.GenParticle((px, py, pz, energy), pid, 1)
                particle.generated_mass = mass
                vertex.add_particle_out(particle)
            event.add_vertex(vertex)
            event.weights = [1.0]
            cross_section = pyhepmc.GenCrossSection()
            cross_section.set_cross_section(sigma * NB_TO_PB, error * NB_TO_PB)
            event.cross_section = cross_section
            output.write(event)
            n_written += 1
    if n_written == 0:
        raise SystemExit(f"no usable event in {args.events}")
    Path(args.info).write_text(json.dumps({
        "generator": "milou", "cross_section_nb": sigma, "cross_section_error_nb": error,
        "events": n_written, "events_skipped": n_bad}, indent=1) + "\n")
    print(f"{n_written} events, {n_bad} skipped, {sigma:.6g} +- {error:.3g} nb")


if __name__ == "__main__":
    main()
