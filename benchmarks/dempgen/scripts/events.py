"""DEMPgen output: the HepMC3 event file, and the summary (.txt) the generator writes next to it."""
import re

import numpy as np

PDG = {"electron": 11, "proton": 2212, "neutron": 2112, "pi+": 211, "pi0": 111, "K+": 321,
       "Lambda": 3122, "Sigma0": 3212}


def read_hepmc(path):
    """Events of a DEMPgen HepMC3 file: dict of arrays, momenta as (n, 4) arrays (px, py, pz, E) in GeV.

    DEMPgen writes two beam particles (status 4: electron, hadron) and three final-state particles
    (status 1: scattered electron, meson, recoil baryon) per event, and one weight.
    """
    weights, rows, pids, statuses, masses = [], [], [], [], []
    units, in_event = None, False
    with open(path) as lines:
        for line in lines:
            tag = line[:2]
            if tag == "P ":
                f = line.split()
                pids.append(int(f[3]))
                rows.append((float(f[4]), float(f[5]), float(f[6]), float(f[7])))
                masses.append(float(f[8]))
                statuses.append(int(f[9]))
            elif tag == "W " and in_event:        # before the first event, "W" counts the weights
                weights.append(float(line.split()[1]))
            elif tag == "E ":
                in_event = True
            elif tag == "U ":
                units = line.split()[1:3]
    n = len(weights)
    if n == 0:
        return {"n": 0}
    if len(rows) != 5 * n:
        raise ValueError(f"{path}: {len(rows)} particles in {n} events, expected 5 per event")
    p = np.array(rows).reshape(n, 5, 4)
    return {
        "n": n, "units": units, "weight": np.array(weights),
        "pid": np.array(pids).reshape(n, 5), "status": np.array(statuses).reshape(n, 5),
        "mass": np.array(masses).reshape(n, 5),
        "beam_e": p[:, 0], "beam_h": p[:, 1], "e": p[:, 2], "meson": p[:, 3], "recoil": p[:, 4],
    }


def read_summary(path):
    """Numbers of the generator's summary file: seed, tried/recorded events, every cut counter, the two
    'weight correction factors', and the table of ranges (user-defined, calculated, actual)."""
    text = open(path).read()
    out = {"cuts": {}, "ranges": {}}

    def number(label, cast=float):
        match = re.search(rf"^{re.escape(label)}\s+(\S+)", text, re.M)
        return cast(match.group(1)) if match else None

    out["seed"] = number("Seed used for the Random Number Generator", int)
    out["tried"] = number("Total events tried", int)
    out["recorded"] = number("Total events recorded", int)
    out["cut"] = number("Total events cut", int)
    out["psf_ratio"] = number("Ratio of phase space factors (fPSF_org/fPSF)")
    out["tried_over_physical"] = number("Ratio of tried to physical events")
    for match in re.finditer(r"^Events cut due to (.+?)\s{2,}(\d+)\s", text, re.M):
        out["cuts"][match.group(1)] = int(match.group(2))
    for match in re.finditer(r"^Scattered (electron energies|electron angles|ejectile angles) \((Low|High)\)"
                             r"\s+(\S+)\s+(\S+)\s+(\S+)", text, re.M):
        out["ranges"][f"{match.group(1)} {match.group(2).lower()}"] = [float(match.group(i)) for i in (3, 4, 5)]
    match = re.search(r"^Phase space factors \(fPSF fSF_org\)\s+(\S+)\s+(\S+)", text, re.M)
    if match:
        out["psf"], out["psf_actual"] = float(match.group(1)), float(match.group(2))
    return out
