#!/usr/bin/env python3
"""Run Sherpa with a run card of cards/ and pass its HepMC3 events on, without an intermediate file.

Sherpa writes HepMC3 text into a FIFO in its working directory (compressed, to the name with .gz, where
it is built with gzip); the events are passed to --output with three changes:
  * mirrored in z: Sherpa needs the lepton as beam 1 (along +z), the analyses expect the HERA and EIC
    convention (hadron beam along +z);
  * photoproduction: only the events with y = 1 - E'/E inside --y are kept (Sherpa 3.0 has no cut on the
    photon energy of its equivalent-photon spectrum) and the cross section is scaled by the kept fraction;
  * only the nominal weight and its cross section are kept.

  sherpa_hepmc.py --card cards/sherpa_dis.yaml --lepton 11 --pbeam 130 --ebeam 9 --events 100000 \
      --q2 1 none --seed 1 --log sherpa.log --summary sherpa.json --output events.hepmc

The card gives the physics settings; beams, Q2 range, number of events, seed and output are appended.
"""

import argparse
import gzip
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading

Q2_OPEN = 1e12
PHOTON_PDF_LIBRARY = "SASGSherpa"


def prefix():
    """Installation prefix of the Sherpa on PATH, or None."""
    exe = shutil.which("Sherpa")
    return os.path.dirname(os.path.dirname(os.path.realpath(exe))) if exe else None


def has_library(name):
    """Whether this Sherpa has the library (the photon PDFs are missing in a build without internal PDFs)."""
    root = prefix()
    return any(
        entry.startswith(f"lib{name}.")
        for lib in ("lib", "lib64")
        for directory, _, entries in os.walk(os.path.join(root, lib))
        for entry in entries
    )


def version():
    try:
        return subprocess.run(["Sherpa-config", "--version"], capture_output=True, text=True).stdout.strip()
    except OSError:
        return ""


def run_card(base, args, event_file):
    """The card with the run settings of the arguments; returns the text."""
    with open(base) as card:
        text = card.read().replace("LEPTON", str(args.lepton)).rstrip()
    lines = [
        text,
        "",
        "# run settings (sherpa_hepmc.py)",
        f"BEAMS: [{args.lepton}, 2212]",
        f"BEAM_ENERGIES: [{args.ebeam:g}, {args.pbeam:g}]",
        f"EVENTS: {args.events}",
        f"RANDOM_SEED: {args.seed}",
        f"EVENT_OUTPUT: HepMC3_GenEvent[{event_file}]",
    ]
    if args.photoproduction:
        lines += ["EPA:", f"  Q2Max: {args.q2[1]:g}"]
    else:
        q2_high = Q2_OPEN if args.q2[1] is None else args.q2[1]
        lines += ["SELECTORS:", f"  - [Q2, {args.lepton}, {args.lepton}, {args.q2[0]:g}, {q2_high:g}]"]
    return "\n".join(lines) + "\n"


def flip(token):
    """The number with the opposite sign, as text."""
    return token[1:] if token.startswith("-") else "-" + token


class Filter:
    """Mirror the events, select y and rewrite weights and cross section (see the module docstring)."""

    def __init__(self, out, y_range):
        self.out = out
        self.y_range = y_range
        self.read = 0
        self.kept = 0
        self.sigma_pb = 0.0
        self.sigma_err_pb = 0.0

    def event(self, lines):
        self.read += 1
        beam_energy = scattered_energy = lepton = None
        for i, line in enumerate(lines):
            kind = line[:2]
            if kind == "P ":
                tokens = line.split()  # P id parent pdg px py pz e m status
                tokens[6] = flip(tokens[6])
                if self.y_range and scattered_energy is None:
                    if lepton is None and tokens[9] == "4" and tokens[3].lstrip("-") in ("11", "13"):
                        lepton, beam_energy = tokens[3], float(tokens[7])
                    elif tokens[9] == "1" and tokens[3] == lepton:
                        scattered_energy = float(tokens[7])
                lines[i] = " ".join(tokens) + "\n"
            elif kind in ("V ", "E ") and "@" in line:
                tokens = line.split()
                at = tokens.index("@")
                tokens[at + 3] = flip(tokens[at + 3])
                lines[i] = " ".join(tokens) + "\n"
            elif kind == "W ":
                lines[i] = " ".join(line.split()[:2]) + "\n"
        keep = True
        if self.y_range:
            if beam_energy is None or scattered_energy is None:
                raise ValueError(f"event {self.read}: no beam or scattered lepton")
            keep = self.y_range[0] <= 1 - scattered_energy / beam_energy <= self.y_range[1]
        self.kept += keep
        fraction = self.kept / self.read
        for i, line in enumerate(lines):
            if line.startswith("A 0 GenCrossSection "):
                tokens = line.split()
                self.sigma_pb = float(tokens[3]) * fraction
                self.sigma_err_pb = float(tokens[4]) * fraction
                lines[i] = f"A 0 GenCrossSection {self.sigma_pb:.8e} {self.sigma_err_pb:.8e} {self.kept} {self.read}\n"
                break
        if keep:
            self.out.writelines(lines)

    def run(self, stream):
        event = None
        for line in stream:
            if line.startswith("E "):
                if event:
                    self.event(event)
                event = [line]
            elif event is None:
                # header: the run's weight names
                self.out.write("W Weight\n" if line.startswith("W ") else line)
            elif line.startswith("HepMC::"):
                self.event(event)
                event = None
                self.out.write(line)
            else:
                event.append(line)
        if event:
            self.event(event)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--card", required=True)
    parser.add_argument("--lepton", type=int, default=11)
    parser.add_argument("--pbeam", type=float, required=True)
    parser.add_argument("--ebeam", type=float, required=True)
    parser.add_argument("--events", type=int, required=True, help="generated events (before the selection of y)")
    parser.add_argument("--q2", nargs=2, required=True, help="Q2 range; 'none' for an open limit")
    parser.add_argument("--photoproduction", action="store_true", help="equivalent-photon run: --q2 1 is EPA:Q2Max")
    parser.add_argument("--y", nargs=2, type=float, help="photoproduction: keep the events in this range of y")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--log", required=True)
    parser.add_argument("--summary", required=True, help="JSON: events, cross section")
    parser.add_argument("--save-card", help="write the run card here")
    parser.add_argument("--output", required=True, help="HepMC3 text output (a FIFO or a file)")
    args = parser.parse_args()
    args.q2 = [None if value.lower() == "none" else float(value) for value in args.q2]
    if shutil.which("Sherpa") is None:
        sys.exit("Sherpa is not on PATH")

    with tempfile.TemporaryDirectory(prefix="sherpa_") as workdir:
        # A Sherpa built with gzip writes the events compressed, to the name with .gz: a FIFO for either
        fifos = {name: os.path.join(workdir, name) for name in ("events", "events.gz")}
        for path in fifos.values():
            os.mkfifo(path)
        card = run_card(args.card, args, "events")
        with open(os.path.join(workdir, "Sherpa.yaml"), "w") as card_file:
            card_file.write(card)
        if args.save_card:
            with open(args.save_card, "w") as card_file:
                card_file.write(card)
        with open(args.log, "w") as log:
            sherpa = subprocess.Popen(["Sherpa"], cwd=workdir, stdout=log, stderr=subprocess.STDOUT)
        # Sherpa opens its FIFO only after the integration: do not block forever if it fails before
        opened = {}
        lock = threading.Lock()

        def open_events(name):
            stream = open(fifos[name], "rb")
            with lock:
                if "stream" in opened:  # released below: Sherpa writes to the other one
                    stream.close()
                    return
                opened["stream"] = gzip.open(stream, "rt") if name.endswith(".gz") else io.TextIOWrapper(stream)
                opened["name"] = name

        openers = [threading.Thread(target=open_events, args=(name,), daemon=True) for name in fifos]
        for opener in openers:
            opener.start()
        while "stream" not in opened:
            openers[0].join(timeout=1)
            if "stream" not in opened and sherpa.poll() is not None:
                # the files it left tell where the events went, if it wrote them under another name
                files = ", ".join(
                    f"{name} ({os.lstat(os.path.join(workdir, name)).st_size} bytes)" for name in sorted(os.listdir(workdir))
                )
                sys.exit(f"Sherpa ended with exit code {sherpa.returncode} before writing events; see {args.log}\n"
                         f"files of its working directory: {files}")  # fmt: skip
        # release the thread that waits on the FIFO Sherpa does not use
        for name, path in fifos.items():
            if name != opened["name"]:
                try:
                    os.close(os.open(path, os.O_WRONLY | os.O_NONBLOCK))
                except OSError:
                    pass
        with opened["stream"] as stream, open(args.output, "w") as out:
            events = Filter(out, args.y if args.photoproduction else None)
            events.run(stream)
        status = sherpa.wait()
    if status != 0:
        sys.exit(f"Sherpa exit code {status}; see {args.log}")
    if events.kept == 0:
        sys.exit("no events kept")

    summary = {
        "generator": "Sherpa",
        "version": version(),
        "events": events.kept,
        "generated": events.read,
        "sigma_mb": events.sigma_pb * 1e-9,
        "sigma_err_mb": events.sigma_err_pb * 1e-9,
        "seed": args.seed,
    }
    with open(args.log) as log:
        match = re.findall(r"Nominal\s+([0-9.eE+-]+)\s", re.sub(r"\x1b\[[0-9;]*m", "", log.read()))
    if match:
        summary["sigma_generated_mb"] = float(match[-1]) * 1e-9  # Sherpa's result before the selection of y
    with open(args.summary, "w") as summary_file:
        json.dump(summary, summary_file, indent=2)
        summary_file.write("\n")


if __name__ == "__main__":
    main()
