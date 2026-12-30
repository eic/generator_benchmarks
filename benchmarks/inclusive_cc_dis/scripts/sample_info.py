#!/usr/bin/env python3
"""What a generator reports about its charged-current sample, in one format: sample.json with the cross
section of the events [pb], the part of the hard-process events it rejected, and the electroweak
parameters its matrix element used, which the reference calculation takes (cc_reference.py --parameters).

  sample_info.py pythia8 --info info.json --log pythia8.log --output sample.json
  sample_info.py sherpa  --log sherpa.log --events N --output sample.json
  sample_info.py herwig  --out DIS.out --read read.out --version "Herwig 7.3.0" --events N --output sample.json
  sample_info.py djangoh --out djangoh_out.dat --output sample.json

parameters: coupling "gf" with gf [GeV^-2], or "alpha" with alpha (a number or "running") and sin2w;
mw [GeV]; ckm = |V_ud|, |V_us|, |V_ub|, |V_cd|, |V_cs|, |V_cb|.
"""
import argparse
import cmath
import json
import math
import re
import sys
from pathlib import Path

# DJANGOH's output is read as in the neutral-current benchmark
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "inclusive_dis" / "scripts"))
import djangoh_info  # noqa: E402

# DJANGOH takes the muon decay constant as input (GSW-PARAM, LPARIN(1) = 2) and does not print its value
G_MU = 1.1663788e-5             # GeV^-2


def pythia8(args):
    """Cross section from the driver's info.json (nb); parameters from the settings and the W entry of
    the particle table that Pythia lists at initialisation (Init:showAllSettings, showOneParticleData)."""
    info = json.load(open(args.info))
    log = open(args.log, errors="replace").read()

    def setting(name):
        return float(re.search(r"\|\s*" + re.escape(name) + r"\s*\|\s*([-+0-9.eE]+)\s*\|", log).group(1))

    order = int(setting("SigmaProcess:alphaEMorder"))
    alpha = {1: "running", 0: setting("StandardModel:alphaEM0"), -1: setting("StandardModel:alphaEMmZ")}[order]
    mw = float(re.search(r"^\s*24\s+W\+\s+W-\s+\d+\s+\d+\s+\d+\s+([0-9.]+)", log, re.M).group(1))
    tried = info["events"] + info["events_failed"]
    return {"generator": "pythia8", "version": info["version"],
            "cross_section_pb": 1e3 * info["cross_section_nb"], "cross_section_error_pb": 1e3 * info["cross_section_error_nb"],
            "events": info["events"], "rejected_fraction": info["events_failed"] / tried,
            "parameters": {"coupling": "alpha", "alpha": alpha, "sin2w": setting("StandardModel:sin2thetaW"), "mw": mw,
                           "ckm": [setting(f"StandardModel:V{a}{b}") for a in "uc" for b in "dsb"]}}


def sherpa(args):
    """Sherpa prints the integral of the matrix element and, after the run, the cross section of the
    events it kept ("Nominal"), which is also what it writes to the HepMC file; the two differ when the
    interface to the shower rejects events ("Jet_Evolution: rejected (trials)"). G_mu scheme: G_F from the
    vacuum expectation value it prints. Its CKM matrix is diagonal unless set otherwise."""
    log = re.sub(r"\x1b\[[0-9;]*m", "", open(args.log, errors="replace").read())
    me, me_error = re.findall(r"2_2__e-__j__ve__j : ([0-9.eE+-]+) pb \+- \( ([0-9.eE+-]+) pb", log)[-1]
    nominal, nominal_error = re.findall(r"Nominal\s+([0-9.eE+-]+)\s+[0-9.eE+-]+ %\s+([0-9.eE+-]+)", log)[-1]
    rejected = re.findall(r'From "Jet_Evolution:\w+": (\d+) \((\d+)\)', log)
    version = re.search(r"SHERPA\s+v?([0-9.]+)", log) or re.search(r"Sherpa version ([0-9.]+)", log)
    if "Gmu scheme" not in log:
        raise SystemExit("sherpa: the electroweak scheme is not G_mu; sample_info.py does not know its coupling")
    vev = float(re.findall(r"vev\s+=\s+([0-9.]+)", log)[-1])
    mw = float(re.findall(r"W\+\s+24\s+([0-9.]+)", log)[-1])
    return {"generator": "sherpa", "version": version.group(1) if version else "unknown",
            "cross_section_pb": float(nominal), "cross_section_error_pb": float(nominal_error),
            "cross_section_matrix_element_pb": float(me), "cross_section_matrix_element_error_pb": float(me_error),
            "events": args.events,
            "rejected_fraction": int(rejected[-1][0]) / int(rejected[-1][1]) if rejected else 0.0,
            "parameters": {"coupling": "gf", "gf": 1 / (math.sqrt(2) * vev**2), "mw": mw, "ckm": [1, 0, 0, 0, 1, 0]}}


def herwig(args):
    """Cross section and the attempted events from DIS.out; the parameters are the last lines of the
    output of `Herwig read`, where the input file asks for them in this order: electroweak scheme, Fermi
    constant, W mass, and the CKM angles theta_12, theta_13, theta_23, delta."""
    line = [l for l in open(args.out) if l.startswith("Total (from generated events)")][-1]
    generated, attempted = (int(n) for n in line.split(":")[1].split()[:2])
    mantissa, digits, exponent = re.search(r"([0-9.]+)\(([0-9]+)\)e([-+0-9]+)\s*$", line).groups()
    decimals = len(mantissa.split(".")[1]) if "." in mantissa else 0
    scale = 10.0 ** int(exponent) * 1e3                      # nb -> pb
    answers = [l.strip() for l in open(args.read) if l.strip()][-7:]
    if "GMuScheme" not in answers[0]:
        raise SystemExit(f"herwig: electroweak scheme {answers[0]}; sample_info.py knows the coupling of GMuScheme only")
    gf, mw, t12, t13, t23, delta = (float(a.split()[0]) for a in answers[1:])
    s12, s13, s23, c12, c13, c23 = (f(t) for f in (math.sin, math.cos) for t in (t12, t13, t23))
    phase = cmath.exp(1j * delta)
    ckm = [c12 * c13, s12 * c13, s13, abs(-s12 * c23 - c12 * s23 * s13 * phase), abs(c12 * c23 - s12 * s23 * s13 * phase), s23 * c13]
    return {"generator": "herwig", "version": args.version.replace("Herwig", "").strip(),
            "cross_section_pb": float(mantissa) * scale, "cross_section_error_pb": int(digits) * 10.0 ** -decimals * scale,
            "events": args.events, "rejected_fraction": 1 - generated / attempted,
            "parameters": {"coupling": "gf", "gf": gf, "mw": mw, "ckm": ckm}}


def djangoh(args):
    """DJANGOH at Born level (GSW-PARAM with LPARIN(2) = 0) and G_mu as input (LPARIN(1) = 2): the cross
    section of the written events, and for the reference the Fermi constant with the W mass DJANGOH
    prints (it derives M_W from G_mu and M_Z). Its integrated Born cross section is that of the Fermi
    constant to 0.4 % (README.md), not that of pi alpha / (sqrt(2) sin^2(theta_W) M_W^2) with alpha(0)
    and its on-shell sin^2(theta_W), which is 6 % lower. No quark mixing: u, c and the antiquarks of d, s
    with unit weight."""
    with open(args.out, errors="replace") as f:
        run = djangoh_info.parse(f.read())
    lpar = run["parameters"]["lpar"]
    if lpar[4] != 2:
        raise SystemExit("djangoh: sample_info.py knows the coupling of the Born term with G_mu fixed only "
                         f"(LPAR(4) = 2), not LPAR(4) = {lpar[4]}")
    mw, mz = run["parameters"]["m_w"], run["parameters"]["m_z"]
    return {"generator": "djangoh", "version": run["version"],
            "cross_section_pb": 1e3 * run["cross_section_nb"], "cross_section_error_pb": 1e3 * run["cross_section_error_nb"],
            "cross_section_integrated_pb": 1e3 * run["cross_section_integrated_nb"],
            "events": run["events"], "rejected_fraction": run["rejected_fraction"],
            "parameters": {"coupling": "gf", "gf": G_MU, "mw": mw, "ckm": [1, 0, 0, 0, 1, 0]},
            "djangoh": {"m_z": mz, "sin2w": 1 - (mw / mz) ** 2, "cuts": run["parameters"]["cuts"],
                        "corrections": lpar[2] != 0, "channels_pb": {k: 1e3 * v for k, v in run["channels_nb"].items()}}}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("generator", choices=("pythia8", "sherpa", "herwig", "djangoh"))
    parser.add_argument("--info", help="pythia8: info.json of the driver")
    parser.add_argument("--log", help="pythia8, sherpa: the generator's log")
    parser.add_argument("--out", help="herwig: DIS.out; djangoh: djangoh_out.dat")
    parser.add_argument("--read", help="herwig: output of `Herwig read`")
    parser.add_argument("--version", default="unknown", help="herwig: first line of `Herwig --version`")
    parser.add_argument("--events", type=int, help="sherpa, herwig: events written")
    parser.add_argument("--note", action="append", default=[], help="KEY=VALUE to store with the sample")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    sample = {"pythia8": pythia8, "sherpa": sherpa, "herwig": herwig, "djangoh": djangoh}[args.generator](args)
    sample.update(item.split("=", 1) for item in args.note)
    with open(args.output, "w", encoding="utf-8") as f:
        json.dump(sample, f, indent=1)
    print(json.dumps(sample, indent=1))


if __name__ == "__main__":
    main()
