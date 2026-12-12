#!/usr/bin/env python3
"""Generate one sample of the photoproduction benchmark and analyze it with Rivet on the fly.

The generator writes HepMC3 into a FIFO that Rivet reads, so no event file is kept.

  run_sample.py --setups setups.yml --generators generators.yml --setup eic_9x130 --sample lowq2 \
      --generator pythia6 --events 100000 --seed 1 --cards cards --bin sim_output/photoproduction/bin \
      --rivet-path sim_output/photoproduction/rivet --out sim_output/photoproduction/eic_9x130/pythia6_lowq2

Outputs: <out>.yoda (Rivet histograms), <out>.json (cross section, subprocesses, settings),
<out>.cmnd or <out>.card (the generator steering), <out>.log, <out>.rivet.log.
"""

import argparse
import json
import math
import os
import subprocess
import sys
import tempfile

import yaml

M_PROTON = 0.93827209
M_ELECTRON = 0.51099895e-3
PYTHIA6_Q2_FLOOR = 1e-9  # GeV^2, as in the pythia6-eic low-Q2 cards; below the kinematic limit for y < 0.03
PYTHIA6_Q2_OPEN = 1e5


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


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--setups", required=True)
    parser.add_argument("--setup", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--generators", required=True, help="generators.yml")
    parser.add_argument("--generator", required=True, help="a configuration of generators.yml")
    parser.add_argument("--events", type=int, required=True)
    parser.add_argument("--seed", type=int, default=1, help="Pythia8 only: pythia6-eic seeds itself from /dev/urandom")
    parser.add_argument("--cards", required=True, help="directory of the steering cards")
    parser.add_argument("--bin", required=True, help="directory of pythia6-eic and pythia8_hepmc")
    parser.add_argument("--rivet-path", required=True, help="directory of the MC_EIC_LOWQ2 plugin")
    parser.add_argument("--out", required=True, help="output prefix")
    args = parser.parse_args()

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

    with tempfile.TemporaryDirectory(prefix="photoproduction_") as workdir:
        fifo = os.path.join(workdir, "events.hepmc")
        os.mkfifo(fifo)
        if configuration["program"] == "pythia8":
            steering = args.out + ".cmnd"
            with open(steering, "w") as steering_file:
                steering_file.write(pythia8_steering(configuration, setup, sample, args.cards, args.events, args.seed))
            command = [os.path.join(args.bin, "pythia8_hepmc"), steering, fifo, args.out + ".json"]
            generator_log = open(args.out + ".log", "w")
        else:
            command = [
                sys.executable, os.path.join(scripts, "pythia6_hepmc.py"),
                "--exe", os.path.abspath(os.path.join(args.bin, "pythia6-eic")),
                "--card", os.path.join(args.cards, configuration["card"]),
                "--log", args.out + ".log", "--summary", args.out + ".json", "--output", fifo,
                "--save-card", args.out + ".card",
                *pythia6_arguments(configuration, setup, sample, args.events),
            ]  # fmt: skip
            generator_log = open(args.out + ".convert.log", "w")
        rivet_command = ["rivet", "--ignore-beams", "-o", args.out + ".yoda"]
        for analysis in analyses:
            rivet_command += ["-a", analysis]
        rivet_command.append(fifo)

        with generator_log, open(args.out + ".rivet.log", "w") as rivet_log:
            generator = subprocess.Popen(command, stdout=generator_log, stderr=subprocess.STDOUT)
            rivet = subprocess.Popen(rivet_command, stdout=rivet_log, stderr=subprocess.STDOUT, env=environment)
            # If one side dies before opening the FIFO the other blocks forever: stop both then
            status = {}
            while len(status) < 2:
                for name, process in (("generator", generator), ("rivet", rivet)):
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
        if status["generator"] != 0 or status["rivet"] != 0:
            sys.exit(f"{args.out}: generator exit code {status['generator']}, rivet exit code {status['rivet']}; see the logs")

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
    summary["configuration"] = args.generator
    summary["settings"] = configuration.get("set", [])
    if configuration["program"] == "pythia8":
        summary["seed"] = args.seed
    with open(args.out + ".json", "w") as summary_file:
        json.dump(summary, summary_file, indent=2)
        summary_file.write("\n")


if __name__ == "__main__":
    main()
