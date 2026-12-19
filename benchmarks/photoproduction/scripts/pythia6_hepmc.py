#!/usr/bin/env python3
"""Run pythia6-eic (PYTHIA-RAD-CORR) and write its events as HepMC3 text, without an intermediate file.

pythia6-eic writes a text event file, the name of which is the first line of its steering card, and
prints the cross section only when it ends. Here that file is a FIFO: the events are converted while
the generator runs, and the last event is held back until the generator has ended, so that it carries
the final cross section (Rivet normalizes with the cross section of the last event it reads).

  pythia6_hepmc.py --card cards/pythia6_eic.card --pbeam 130 --ebeam 9 --events 100000 \
      --q2 1e-9 1 --y 0.01 0.95 --wmin 10 --log pythia6.log --summary pythia6.json --output events.hepmc

The card gives the physics settings (lines 8 and after); beams, number of events and the kinematic
range of lines 2-7 and of CKIN(65), (66), (77), (78) are set from the arguments.

Event record: lines 1 and 2 of PYJETS are the beams (status 4), K(I,1) = 1..10 final (status 1),
K(I,1) = 21 documentation (status 3), the rest decayed or fragmented (status 2). A particle is
attached to its mother K(I,3); those without one, or with a beam as mother, leave the primary vertex.
The PYTHIA subprocess MSTI(1) is the event attribute signal_process_id, as for Pythia8.
"""

import argparse
import json
import os
import re
import subprocess
import sys
import tempfile

HEADER_LINES = 6  # of the pythia6-eic event file
EVENT_END = "Event finished"


def steering_card(base, args, event_file):
    """The base card with the run settings of the arguments; returns the text."""
    with open(base) as card:
        lines = card.read().splitlines()
    if len(lines) < 13:
        raise ValueError(f"{base}: not a pythia6-eic steering card")
    head = [
        event_file,
        str(args.lepton),
        f"{args.pbeam:g}, {args.ebeam:g}",
        f"{args.events},0",
        f"{args.x[0]:g}, {args.x[1]:g}",
        f"{args.y[0]:g}, {args.y[1]:g}",
        f"{args.q2[0]:g}, {args.q2[1]:g}",
    ]
    overridden = re.compile(r"\s*CKIN\((65|66|77|78)\)\s*=")
    body = [line for line in lines[7:] if line.strip() and not overridden.match(line)]
    body += [
        f"CKIN(65)={args.q2[0]:g}",
        f"CKIN(66)={args.q2[1]:g}",
        f"CKIN(77)={args.wmin:g}",
        f"CKIN(78)={args.wmax:g}",
    ]
    body += args.set
    return "\n".join(head + body) + "\n"


def convert(stream, out, flush_last):
    """Convert the event file to HepMC3. flush_last() gives the cross section [pb] for the last event.

    Returns the number of events written.
    """
    out.write("HepMC::Version 3.02.06\nHepMC::Asciiv3-START_EVENT_LISTING\nW Weight\n")
    for _ in range(HEADER_LINES):
        if not stream.readline():
            raise RuntimeError("pythia6-eic wrote no event file header")
    n_events = 0
    pending = None  # the last event, written when the next one or the cross section is known
    header, particles = None, []
    for line in stream:
        if line.startswith(" ==="):
            if EVENT_END in line:
                if pending is not None:
                    out.write(event_text(n_events, *pending, cross_section=None))
                    n_events += 1
                pending = (header, particles)
                header, particles = None, []
            continue
        fields = line.split()
        if header is None:
            header = fields
        else:
            particles.append(fields)
    if pending is not None:
        out.write(event_text(n_events, *pending, cross_section=flush_last()))
        n_events += 1
    out.write("HepMC::Asciiv3-END_EVENT_LISTING\n\n")
    return n_events


def event_text(number, header, particles, cross_section):
    """One event in HepMC3 text. header and particles are the split lines of the pythia6-eic file."""
    # pythia6-eic leaves out lines whose mother is beyond the record, so the line numbers can have gaps
    index = {fields[0]: i + 1 for i, fields in enumerate(particles)}
    body = []
    n_vertices = 1
    has_daughters = set()
    for i, fields in enumerate(particles, start=1):
        ks, pdg, mother = int(fields[1]), fields[2], index.get(fields[3], 0)
        if i <= 2:
            body.append(f"P {i} 0 {pdg} {fields[6]} {fields[7]} {fields[8]} {fields[9]} {fields[10]} 4\n")
            if i == 2:
                body.append("V -1 0 [1,2]\n")
            continue
        status = 1 if 1 <= ks <= 10 else 3 if ks == 21 else 2
        if mother <= 2 or mother >= i:
            origin = -1
        else:
            origin = mother
            if mother not in has_daughters:
                has_daughters.add(mother)
                n_vertices += 1
        body.append(f"P {i} {origin} {pdg} {fields[6]} {fields[7]} {fields[8]} {fields[9]} {fields[10]} {status}\n")
    lines = [f"E {number} {n_vertices} {len(particles)}\n", "U GEV MM\n", "W 1\n"]
    if cross_section is not None:
        lines.append(f"A 0 GenCrossSection {cross_section:.8e} 0 -1 -1\n")
    else:
        lines.append("A 0 GenCrossSection 1 0 -1 -1\n")
    lines.append(f"A 0 signal_process_id {header[3]}\n")
    # the event record has six decimals: too few to get a small Q2 from the lepton momenta
    lines.append(f"A 0 generator_Q2 {header[11]}\n")
    return "".join(lines + body)


def parse_log(path):
    """Cross section, seed and subprocess table from the pythia6-eic log."""
    summary = {"generator": "Pythia6", "processes": {}}
    in_table = False
    with open(path, errors="replace") as log:
        for line in log:
            if "SEED =" in line:
                summary["seed"] = int(line.split("=")[1])
            elif "Pythia total cross section normalisation" in line:
                # [microbarn]
                summary["sigma_mb"] = float(line.split(":")[1].split()[0]) * 1e-3
            elif "Total Number of generated events" in line:
                summary["events"] = int(line.split()[-1])
            elif "Total Number of trials" in line:
                summary["tried"] = int(line.split()[-1])
            elif "PYTHIA version" in line or "This is PYTHIA version" in line:
                match = re.search(r"version\s+(\d\.\d+)", line)
                if match:
                    summary["version"] = match.group(1)
            elif "Subprocess" in line and "Number of points" in line:
                in_table = True
            elif in_table:
                # " I  99 q + gamma* -> q              I       925155       3865352 I  1.752D-02 I"
                match = re.match(r"\s*I\s+(\d+)\s+(.*?)\s+I\s+(\d+)\s+(\d+)\s+I\s+([\d.DE+-]+)\s+I", line)
                if match:
                    code, name, generated, _tried, sigma = match.groups()
                    key = code if "* hadron" not in name else name
                    summary["processes"][key] = {
                        "name": name,
                        "accepted": int(generated),
                        "sigma_mb": float(sigma.replace("D", "E")),
                    }
                elif "Total number of errors" in line:
                    in_table = False
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--exe", default="pythia6-eic")
    parser.add_argument("--card", required=True, help="steering card with the physics settings")
    parser.add_argument("--lepton", type=int, default=11, help="lepton beam: 11 or -11")
    parser.add_argument("--pbeam", type=float, required=True, help="proton beam momentum [GeV]")
    parser.add_argument("--ebeam", type=float, required=True, help="lepton beam momentum [GeV]")
    parser.add_argument("--events", type=int, required=True)
    parser.add_argument("--x", type=float, nargs=2, default=[1e-9, 0.99], metavar=("MIN", "MAX"))
    parser.add_argument("--y", type=float, nargs=2, default=[1e-9, 1.0], metavar=("MIN", "MAX"))
    parser.add_argument("--q2", type=float, nargs=2, default=[1e-9, 1.0], metavar=("MIN", "MAX"), help="[GeV^2]")
    parser.add_argument("--wmin", type=float, default=2.0, help="minimum W [GeV]")
    parser.add_argument("--wmax", type=float, default=-1.0, help="maximum W [GeV], negative for none")
    parser.add_argument("--set", action="append", default=[], metavar="PYGIVE", help="extra setting, e.g. MSTP(81)=1")
    parser.add_argument("--save-card", metavar="FILE", help="keep the steering card that was run")
    parser.add_argument("--log", required=True)
    parser.add_argument("--summary", required=True, help="output JSON: cross section, seed, subprocesses")
    parser.add_argument("--output", required=True, help="HepMC3 text file (can be a FIFO)")
    args = parser.parse_args()

    with tempfile.TemporaryDirectory(prefix="pythia6_") as workdir:
        # pythia6-eic reads the file name as a Fortran list-directed string: quoted, since it holds '/'
        fifo = os.path.join(workdir, "events.txt")
        os.mkfifo(fifo)
        card = os.path.join(workdir, "card")
        with open(card, "w") as card_file:
            card_file.write(steering_card(args.card, args, f"'{fifo}'"))
        if args.save_card:
            with open(args.save_card, "w") as card_file:
                card_file.write(steering_card(args.card, args, "'events.txt'"))
        with open(card) as stdin, open(args.log, "w") as log:
            generator = subprocess.Popen([args.exe], stdin=stdin, stdout=log, stderr=subprocess.STDOUT, cwd=workdir)

        def final_cross_section():
            generator.wait()
            return parse_log(args.log).get("sigma_mb", 0.0) * 1e9  # [pb]

        try:
            with open(fifo) as stream, open(args.output, "w") as out:
                n_events = convert(stream, out, final_cross_section)
        finally:
            if generator.poll() is None:
                generator.kill()
            generator.wait()

    summary = parse_log(args.log)
    summary["written"] = n_events
    with open(args.summary, "w") as summary_file:
        json.dump(summary, summary_file, indent=2)
        summary_file.write("\n")
    if generator.returncode != 0 or "sigma_mb" not in summary or n_events != args.events:
        sys.exit(f"pythia6-eic failed (exit code {generator.returncode}, {n_events} of {args.events} events); see {args.log}")


if __name__ == "__main__":
    main()
