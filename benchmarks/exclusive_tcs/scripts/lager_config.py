#!/usr/bin/env python3
"""Configuration of lAger's Bethe-Heitler pair model (oleksii_jpsi_bh) for one setup.

lAger keeps a trial point with probability (cross section) / max_cross_section, a constant that its
configuration has to provide. The cross section is largest where a lepton is collinear with the
photon, outside the fiducial range, and lAger can restrict neither the lepton angles in the pair's
rest frame nor t. The maximum is therefore taken in the fiducial range only: points above it are
kept with probability 1, which distorts lAger's sample (and the total it prints) outside the fiducial
range and leaves the cross section inside, volume * (events in the range) / trials, correct.
To keep the efficiency usable the maximum is the --quantile of the fiducial points, not the largest;
the part of the fiducial cross section above it is lost, and is computed here (truncated_fraction).

The formula used for this is the massless one of bh_pairs.py; it enters the efficiency, not the result.

  lager_config.py --ebeam 10 --hbeam 100 --y 0.05 0.95 --q2 1e-6 0.1 --t 0.01 0.3 --mll2 2.25 9 \
                  --theta 0.785 2.356 --output lager.json --info maximum.json
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from bh_pairs import M_PROTON, MASS, bdp_formula, flux

T_SLOPE = 1.13   # lAger draws t flat in exp(1.13 t); its accept-reject step includes the jacobian


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--ebeam", type=float, required=True, help="electron beam energy [GeV]")
    parser.add_argument("--hbeam", type=float, required=True, help="proton beam energy [GeV]")
    for name in ("y", "q2", "t", "mll2", "theta"):
        parser.add_argument(f"--{name}", type=float, nargs=2, required=True)
    parser.add_argument("--quantile", type=float, default=0.9999)
    parser.add_argument("--points", type=int, default=1000000)
    parser.add_argument("--output", required=True, help="lAger configuration to write")
    parser.add_argument("--info", required=True, help="JSON to write: the maximum and the part of the cross section above it")
    args = parser.parse_args()

    # the fiducial range, sampled in lAger's variables: ln y, ln Q2, exp(1.13 t), Q'2, cos(theta), phi
    rng = np.random.default_rng(1)
    n = args.points
    y = np.exp(rng.uniform(math.log(args.y[0]), math.log(args.y[1]), n))
    q2 = np.exp(rng.uniform(math.log(args.q2[0]), math.log(args.q2[1]), n))
    t = np.log(rng.uniform(math.exp(-T_SLOPE * args.t[1]), math.exp(-T_SLOPE * args.t[0]), n)) / T_SLOPE
    mll2 = rng.uniform(args.mll2[0], args.mll2[1], n)
    theta = np.arccos(rng.uniform(math.cos(args.theta[1]), math.cos(args.theta[0]), n))
    phi = rng.uniform(0, 2 * math.pi, n)
    nu = y * 2 * args.ebeam * args.hbeam / M_PROTON
    with np.errstate(invalid="ignore"):   # not a number where the kinematics does not exist
        sigma = np.nan_to_num(bdp_formula(nu, t, mll2, theta, phi)) * np.exp(-T_SLOPE * t) / T_SLOPE
    photons = np.where(q2 > (y * MASS[11]) ** 2 / (1 - y), flux(y, q2, MASS[11]) * y * q2, 0.0)
    maximum = float(np.quantile(sigma[sigma > 0], args.quantile))
    weights = photons * sigma
    # lAger's maximum is this one times the largest photon flux (d ln y d ln Q2)
    truncated = float(1 - np.minimum(weights, maximum * photons.max()).sum() / weights.sum())

    def text(values):
        return [f"{value:.10g}" for value in values]

    configuration = {"mc": {
        "type": "lager", "tag": "", "run": "1", "events": "1", "output_hepmc": "true",
        "generator": {
            "type": "bh",
            "vertex": {"type": "origin"},
            "beam": {
                "lepton": {"type": "constant", "particle_type": "e-", "dir": ["0", "0", "-1"], "energy": f"{args.ebeam:g}"},
                "ion": {"type": "constant", "particle_type": "proton", "dir": ["0", "0", "1"], "energy": f"{args.hbeam:g}"},
            },
            "target": {"type": "primary"},
            "photon": {"type": "vphoton", "y_range": text(args.y), "Q2_range": text(args.q2)},
            "process_0": {
                "type": "oleksii_jpsi_bh",
                "Mll_range": text(math.sqrt(value) for value in args.mll2),
                "max_cross_section": f"{maximum:.6g}",
                "T_0": "0",
                # laboratory angles [deg] and momenta [GeV] of the leptons: no cut
                "theta_range": ["0", "180"],
                "p_range": ["0", f"{args.ebeam + args.hbeam:g}"],
            },
        },
        "detector": {"type": "4pi"},
        "decay": {"vm_decay_lepton_type": "11", "vm_branching_ratio": "1"},   # the pair is made by the process
        "reconstruction": {},
    }}
    Path(args.output).write_text(json.dumps(configuration, indent=1) + "\n")
    Path(args.info).write_text(json.dumps({"max_cross_section": maximum, "truncated_fraction": truncated}, indent=1) + "\n")
    print(f"maximum {maximum:.4g} nb/GeV4, {truncated:.2e} of the fiducial cross section above it")


if __name__ == "__main__":
    main()
