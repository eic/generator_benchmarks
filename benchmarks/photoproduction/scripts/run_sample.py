#!/usr/bin/env python3
"""Generate one sample of the photoproduction benchmark and analyze it with Rivet on the fly.

The generator writes HepMC3 into a FIFO that Rivet reads, so no event file is kept.

  run_sample.py --setups setups.yml --generators generators.yml --setup eic_9x130 --sample lowq2 \
      --generator pythia6 --events 100000 --seed 1 --cards cards --bin sim_output/photoproduction/bin \
      --rivet-path sim_output/photoproduction/rivet --out sim_output/photoproduction/eic_9x130/pythia6_lowq2

Outputs: <out>.yoda (Rivet histograms), <out>.json (cross section, subprocesses, settings),
<out>.cmnd or <out>.card (the generator steering), <out>.log, <out>.rivet.log.

Sherpa makes a sample from one run per card (direct and resolved photoproduction are separate runs), each
analyzed on its own and added with rivet-merge; the files of a run have its name before the extension.
A sample that Sherpa does not provide (see generators.yml), or cannot provide as installed, gets an
empty <out>.yoda and "available": false with the reason in <out>.json, so that the workflow goes on.
"""

import argparse
import json
import math
import os
import shutil
import signal
import subprocess
import sys
import tempfile
import time

import yaml

import sherpa_hepmc

M_PROTON = 0.93827209
M_ELECTRON = 0.51099895e-3
PYTHIA6_Q2_FLOOR = 1e-9  # GeV^2, as in the pythia6-eic low-Q2 cards; below the kinematic limit for y < 0.03
PYTHIA6_Q2_OPEN = 1e5
HEARTBEAT = 300  # s between the progress lines of a running sample


def kinematics(setup):
    """Squared ep centre-of-mass energy of the setup."""
    e_lepton = math.hypot(setup["ebeam"], M_ELECTRON)
    e_proton = math.hypot(setup["pbeam"], M_PROTON)
    return M_PROTON**2 + M_ELECTRON**2 + 2 * (e_lepton * e_proton + setup["ebeam"] * setup["pbeam"])


def w_of_y(y, s):
    """W at Q2 = 0 for the inelasticity y."""
    return math.sqrt(M_PROTON**2 + y * (s - M_PROTON**2))


def resolve(generators, name, process):
    """The configuration that generates the process for the generator: itself, or the one it is a variant of."""
    generator = generators[name]
    if "like" in generator and process not in generator.get("processes", []):
        return resolve(generators, generator["like"], process)
    if "like" in generator:
        base = resolve(generators, generator["like"], process)[1]
        merged = {**base, **{k: v for k, v in generator.items() if k != "set"}}
        merged["set"] = list(base.get("set", [])) + list(generator.get("set", []))
        return name, merged
    return name, generator


def pythia8_steering(generator, setup, sample, cards, events, seed):
    """Steering file text for Pythia8: the process card, the generator's settings and those of the sample."""
    s = kinematics(setup)
    with open(os.path.join(cards, generator["cards"][sample["process"]])) as card:
        lines = [card.read().rstrip(), ""]
    if generator.get("set"):
        lines += ["! generator configuration", *generator["set"], ""]
    lines += ["! sample settings"]
    lines += [
        "Beams:frameType = 2",
        "Beams:idA = 2212",
        f"Beams:eA = {setup['pbeam']}",
        f"Beams:idB = {setup['lepton']}",
        f"Beams:eB = {setup['ebeam']}",
    ]
    if sample["process"] == "photoproduction":
        lines += [
            f"Photon:Q2max = {sample['q2'][1]}",
            f"Photon:Wmin = {max(sample['w_min'], w_of_y(sample['y'][0], s)):.6g}",
            f"Photon:Wmax = {w_of_y(sample['y'][1], s):.6g}",
        ]
    else:
        # no cut on y or W at generation: the analysis selects
        lines += [f"PhaseSpace:Q2Min = {sample['q2'][0]}"]
        if sample["q2"][1] is not None:
            lines += [f"PhaseSpace:Q2Max = {sample['q2'][1]}"]
    lines += [f"Main:numberOfEvents = {events}", "Random:setSeed = on", f"Random:seed = {seed}"]
    return "\n".join(lines) + "\n"


def pythia6_arguments(generator, setup, sample, events):
    """Arguments of pythia6_hepmc.py for the sample (the same card for photoproduction and DIS)."""
    q2_low = sample["q2"][0] if sample["q2"][0] is not None else PYTHIA6_Q2_FLOOR
    q2_high = sample["q2"][1] if sample["q2"][1] is not None else PYTHIA6_Q2_OPEN
    return [
        "--lepton", str(setup["lepton"]),
        "--pbeam", str(setup["pbeam"]),
        "--ebeam", str(setup["ebeam"]),
        "--events", str(events),
        "--q2", f"{q2_low:g}", f"{q2_high:g}",
        "--y", str(sample["y"][0]), str(sample["y"][1]),
        "--wmin", str(sample["w_min"]),
        *[argument for setting in generator.get("set", []) for argument in ("--set", setting)],
    ]  # fmt: skip


def sherpa_unavailable(configuration, sample_name, sample):
    """Why Sherpa cannot provide the sample, or None."""
    if sample_name not in configuration.get("samples", [sample_name]):
        return configuration.get("not_provided", "not provided by this configuration")
    if shutil.which("Sherpa") is None:
        return "Sherpa is not installed"
    needs_photon_pdf = sample["process"] == "photoproduction"
    if needs_photon_pdf and not sherpa_hepmc.has_library(sherpa_hepmc.PHOTON_PDF_LIBRARY):
        return (f"this Sherpa has no lib{sherpa_hepmc.PHOTON_PDF_LIBRARY} (photon PDFs for the resolved photon): "
                "built without internal PDFs")  # fmt: skip
    return None


def sherpa_arguments(setup, sample, events, seed):
    """Arguments of sherpa_hepmc.py for the sample."""
    arguments = [
        "--lepton", str(setup["lepton"]),
        "--pbeam", str(setup["pbeam"]),
        "--ebeam", str(setup["ebeam"]),
        "--events", str(events),
        "--seed", str(seed),
        "--q2", *["none" if value is None else f"{value:g}" for value in sample["q2"]],
    ]  # fmt: skip
    if sample["process"] == "photoproduction":
        arguments += ["--photoproduction", "--y", str(sample["y"][0]), str(sample["y"][1])]
    return arguments


def tail(path, lines=40):
    """The last lines of a log file, for the diagnostics of a failed sample."""
    try:
        with open(path, errors="replace") as log:
            return "".join(log.readlines()[-lines:]).rstrip()
    except OSError as error:
        return f"({error})"


def cpu_seconds(process):
    """CPU time used by the process itself (user + system), or None where /proc does not tell."""
    try:
        with open(f"/proc/{process.pid}/stat") as stat:
            fields = stat.read().rsplit(")", 1)[1].split()
        return (int(fields[11]) + int(fields[12])) / os.sysconf("SC_CLK_TCK")
    except (OSError, IndexError, ValueError):
        return None


def pipe_to_rivet(command, generator_log, analyses, yoda, rivet_log, environment, timeout=0, logs=()):
    """Run the generator command, which writes HepMC3 to the FIFO it gets as {fifo}, and Rivet on that FIFO.

    Every HEARTBEAT seconds a line with the CPU time of both processes and the last line of their logs goes to
    stderr: it shows which side is busy. After timeout seconds (0: no limit) both are stopped. A sample that
    fails prints the ends of its logs (generator_log, rivet_log and logs) to stderr.
    """
    all_logs = [generator_log, *logs, rivet_log]
    failure = None
    with tempfile.TemporaryDirectory(prefix="photoproduction_") as workdir:
        fifo = os.path.join(workdir, "events.hepmc")
        os.mkfifo(fifo)
        command = [fifo if argument == "{fifo}" else argument for argument in command]
        rivet_command = ["rivet", "--ignore-beams", "-o", yoda]
        for analysis in analyses:
            rivet_command += ["-a", analysis]
        rivet_command.append(fifo)
        with open(generator_log, "w") as log, open(rivet_log, "w") as rivet_output:
            start = time.monotonic()
            generator = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
            rivet = subprocess.Popen(rivet_command, stdout=rivet_output, stderr=subprocess.STDOUT, env=environment)
            processes = (("generator", generator), ("rivet", rivet))
            next_heartbeat = HEARTBEAT
            # If one side dies before opening the FIFO the other blocks forever: stop both then
            status = {}
            while len(status) < 2:
                for name, process in processes:
                    if name in status:
                        continue
                    try:
                        status[name] = process.wait(timeout=1)
                    except subprocess.TimeoutExpired:
                        continue
                    if status[name] != 0:
                        for other in (generator, rivet):
                            if other.poll() is None:
                                other.kill()
                elapsed = time.monotonic() - start
                if elapsed >= next_heartbeat or (timeout and elapsed >= timeout and len(status) < 2):
                    next_heartbeat += HEARTBEAT
                    print(f"{yoda}: {elapsed / 60:.1f} min", file=sys.stderr)
                    for (name, process), path in zip(processes, (generator_log, rivet_log)):
                        state = f"exit code {status[name]}" if name in status else "running"
                        cpu = cpu_seconds(process)
                        cpu = "" if cpu is None else f", {cpu:.0f} s CPU"
                        last = tail(path, 1).splitlines()[-1:] or [""]
                        print(f"  {name}: {state}{cpu}; last line of {path}: {last[0][:200]}", file=sys.stderr)
                    sys.stderr.flush()
                if timeout and elapsed >= timeout and len(status) < 2:
                    failure = f"stopped after {timeout / 60:.0f} min (--timeout)"
                    for name, process in processes:
                        if process.poll() is None:
                            # the generator can be a converter script with the generator as its child: stop both
                            os.killpg(process.pid, signal.SIGKILL) if process is generator else process.kill()
                        status[name] = process.wait()
    if failure is None and (status["generator"] != 0 or status["rivet"] != 0):
        failure = "failed"
    if failure:
        for path in all_logs:
            print(f"----- end of {path} -----\n{tail(path)}", file=sys.stderr)
        sys.exit(f"{yoda}: {failure}: generator exit code {status['generator']}, rivet exit code {status['rivet']}")


def run_sherpa(args, configuration, setup, sample, analyses, environment, scripts):
    """One Sherpa run per card, each through Rivet, added with rivet-merge; writes <out>.yoda and <out>.json."""
    cards = configuration["cards"][sample["process"]]
    events = max(1, int(args.events * configuration.get("events", {}).get(sample["process"], 1)))
    runs = {}
    for card in cards:
        name = os.path.splitext(card)[0]
        part = f"{args.out}.{name}"
        command = [
            sys.executable, os.path.join(scripts, "sherpa_hepmc.py"),
            "--card", os.path.join(args.cards, card),
            "--log", part + ".log", "--summary", part + ".json", "--save-card", part + ".yaml", "--output", "{fifo}",
            *sherpa_arguments(setup, sample, events, args.seed),
        ]  # fmt: skip
        pipe_to_rivet(command, part + ".convert.log", analyses, part + ".yoda", part + ".rivet.log", environment,
                      timeout=args.timeout, logs=[part + ".log"])
        with open(part + ".json") as summary_file:
            runs[name] = json.load(summary_file)
    parts = [f"{args.out}.{name}.yoda" for name in runs]
    if len(parts) == 1:
        shutil.copyfile(parts[0], args.out + ".yoda")
    else:
        # different processes: the cross sections add (rivet-merge without --equiv)
        with open(args.out + ".merge.log", "w") as log:
            subprocess.run(["rivet-merge", "-o", args.out + ".yoda", *parts], stdout=log, stderr=subprocess.STDOUT,
                           env=environment, check=True)  # fmt: skip
    first = next(iter(runs.values()))
    summary = {
        "generator": first["generator"],
        "version": first["version"],
        "events": sum(run["events"] for run in runs.values()),
        "sigma_mb": sum(run["sigma_mb"] for run in runs.values()),
        "sigma_err_mb": math.sqrt(sum(run["sigma_err_mb"] ** 2 for run in runs.values())),
        "seed": args.seed,
        "runs": runs,
    }
    with open(args.out + ".json", "w") as summary_file:
        json.dump(summary, summary_file, indent=2)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--setups", required=True)
    parser.add_argument("--setup", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--generators", required=True, help="generators.yml")
    parser.add_argument("--generator", required=True, help="a configuration of generators.yml")
    parser.add_argument("--events", type=int, required=True)
    parser.add_argument("--seed", type=int, default=1, help="Pythia8 and Sherpa: pythia6-eic seeds itself from /dev/urandom")
    parser.add_argument("--cards", required=True, help="directory of the steering cards")
    parser.add_argument("--bin", required=True, help="directory of pythia8_hepmc")
    parser.add_argument("--rivet-path", required=True, help="directory of the MC_EIC_LOWQ2 plugin")
    parser.add_argument("--out", required=True, help="output prefix")
    parser.add_argument("--timeout", type=float, default=0, help="minutes after which a generator run is stopped (0: no limit)")
    args = parser.parse_args()
    args.timeout *= 60

    with open(args.setups) as setups_file:
        setup = yaml.safe_load(setups_file)[args.setup]
    sample = setup["samples"][args.sample]
    with open(args.generators) as generators_file:
        source, configuration = resolve(yaml.safe_load(generators_file), args.generator, sample["process"])
    if source != args.generator:
        sys.exit(f"{args.generator} shares its {sample['process']} samples with {source}: generate that one")
    scripts = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)

    options = f"YMIN={sample['y'][0]}:YMAX={sample['y'][1]}:WMIN={sample['w_min']}"
    analyses = [f"MC_EIC_LOWQ2:{options}"] + list(sample.get("analyses", []))
    environment = dict(os.environ)
    environment["RIVET_ANALYSIS_PATH"] = os.pathsep.join(
        filter(None, [os.path.abspath(args.rivet_path), environment.get("RIVET_ANALYSIS_PATH")])
    )

    available = True
    if configuration["program"] == "sherpa":
        reason = sherpa_unavailable(configuration, args.sample, sample)
        if reason:
            available = False
            print(f"{args.out}: not generated: {reason}")
            open(args.out + ".yoda", "w").close()
            with open(args.out + ".json", "w") as summary_file:
                json.dump({"generator": "Sherpa", "available": False, "reason": reason}, summary_file)
        else:
            run_sherpa(args, configuration, setup, sample, analyses, environment, scripts)
    elif configuration["program"] == "pythia8":
        steering = args.out + ".cmnd"
        with open(steering, "w") as steering_file:
            steering_file.write(pythia8_steering(configuration, setup, sample, args.cards, args.events, args.seed))
        command = [os.path.join(args.bin, "pythia8_hepmc"), steering, "{fifo}", args.out + ".json"]
        pipe_to_rivet(command, args.out + ".log", analyses, args.out + ".yoda", args.out + ".rivet.log", environment,
                      timeout=args.timeout)
    else:
        pythia6 = shutil.which("pythia6-eic")
        if pythia6 is None:
            sys.exit("pythia6-eic is not on PATH")
        command = [
            sys.executable, os.path.join(scripts, "pythia6_hepmc.py"),
            "--exe", pythia6,
            "--card", os.path.join(args.cards, configuration["card"]),
            "--log", args.out + ".log", "--summary", args.out + ".json", "--output", "{fifo}",
            "--save-card", args.out + ".card",
            *pythia6_arguments(configuration, setup, sample, args.events),
        ]  # fmt: skip
        pipe_to_rivet(command, args.out + ".convert.log", analyses, args.out + ".yoda", args.out + ".rivet.log", environment,
                      timeout=args.timeout, logs=[args.out + ".log"])

    with open(args.out + ".json") as summary_file:
        summary = json.load(summary_file)
    summary.update(
        setup=args.setup,
        sample=args.sample,
        process=sample["process"],
        q2=sample["q2"],
        y=sample["y"],
        w_min=sample["w_min"],
        s=kinematics(setup),
        analyses=analyses,
    )
    summary.setdefault("available", available)
    summary["configuration"] = args.generator
    summary["settings"] = configuration.get("set", [])
    if configuration["program"] == "pythia8":
        summary["seed"] = args.seed
    with open(args.out + ".json", "w") as summary_file:
        json.dump(summary, summary_file, indent=2)
        summary_file.write("\n")


if __name__ == "__main__":
    main()
