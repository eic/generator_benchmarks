"""Generator output of the two generators as one table of events per sample.

A sample is a dict of numpy arrays, one entry per generated event,
    q2 [GeV^2], w [GeV], y, t [GeV^2, negative], xpom, coherent (bool)
plus the scalars
    sigma_nb      cross section the generator prints for what it generated (see the readers)
    weight_nb     sigma_nb / number of events: the cross section one event stands for
"""
import re

import numpy as np

from estarlight_model import ME, MP, MESONS

UNITS_NB = {"barn": 1e9, "mb": 1e6, "microb": 1e3, "nanob": 1.0, "picob": 1e-3, "femtob": 1e-6}


def _in_nb(value, unit):
    unit = unit.rstrip(".")
    for name, factor in UNITS_NB.items():
        if unit.startswith(name):
            return float(value) * factor
    raise ValueError(f"unknown cross section unit {unit!r}")


def read_estarlight(output, log, model):
    """eSTARlight text output (slight.out) and log; model is the estarlight_model.Model of the run.

    GAMMA lines carry the photon energy in the target rest frame and Q2, t lines the momentum transfer.
    sigma_nb is "Total cross section", which has no branching ratio; sigma_with_br_nb is "The cross
    section of the generated sample", which has the branching ratio of the decay channel.
    """
    energy, q2, t = [], [], []
    with open(output) as lines:
        for line in lines:
            if line.startswith("GAMMA:"):
                fields = line.split()
                energy.append(float(fields[1]))
                q2.append(float(fields[2]))
            elif line.startswith("t:"):
                t.append(float(line.split()[1]))
    energy, q2, t = np.array(energy), np.array(q2), np.array(t)
    text = open(log).read()
    total = re.search(r"Total cross section:\s*([0-9.eE+-]+)\s*(\S+)", text)
    sample = re.search(r"cross section of the generated sample is\s*([0-9.eE+-]+)\s*(\S+)", text)
    if total is None or len(energy) == 0 or len(t) != len(energy):
        raise RuntimeError(f"{log}: no cross section or no events")
    sigma = _in_nb(*total.groups())
    w2 = MP ** 2 + 2 * MP * energy - q2
    mass2 = model.meson["mass"] ** 2
    return {"q2": q2, "w": np.sqrt(np.clip(w2, 0, None)), "y": energy / model.e_electron, "t": t,
            "xpom": (mass2 + q2 - t) / (w2 + q2 - MP ** 2), "coherent": np.ones(len(q2), bool),
            "sigma_nb": sigma, "sigma_with_br_nb": _in_nb(*sample.groups()) if sample else None,
            "weight_nb": sigma / len(q2)}


def estarlight_printed(log):
    """ "Total cross section" [nb] of an eSTARlight log: what was generated, no branching ratio."""
    total = re.search(r"Total cross section:\s*([0-9.eE+-]+)\s*(\S+)", open(log).read())
    if total is None:
        raise RuntimeError(f"{log}: no cross section")
    return _in_nb(*total.groups())


def read_sartre(rootfile, log):
    """ROOT tree of Sartre's examples/sartreMain and its log.

    sigma_nb is "Total cross-section": coherent plus incoherent, both photon polarizations, the
    generated range in t, Q2 and W, no branching ratio. Events carry the diffractive mode.
    """
    import uproot

    event = uproot.open(rootfile)["tree"]["event"].array(library="np")
    text = open(log).read()
    total = re.search(r"Total cross-section:\s*([0-9.eE+-]+)\s*nb", text)
    if total is None or len(event) == 0:
        raise RuntimeError(f"{log}: no cross section or no events")
    limits = {name: [float(low), float(high)] for name, low, high in
              re.findall(r"^\s*(t|Q2|W)=\[([0-9.eE+-]+),\s*([0-9.eE+-]+)\]", text, flags=re.M)}
    sigma = float(total.group(1))
    return {"q2": event["Q2"], "w": event["W"], "y": event["y"], "t": event["t"], "xpom": event["xpom"],
            "coherent": event["dmode"] == 0, "sigma_nb": sigma, "weight_nb": sigma / len(event), "limits": limits}


def electron_gamma(ebeam):
    return ebeam / ME


def hadron_gamma(hbeam):
    """Lorentz factor of the hadron beam from its energy per nucleon (eSTARlight: nucleon mass = proton mass)."""
    return hbeam / MP


PID = {"phi": 333, "jpsi": 443}
BRANCHING = {"phi": ("K+K-", 0.489), "jpsi": ("e+e-, mu+mu- average", 0.5 * (0.05971 + 0.05961))}
DAUGHTER = {"phi": 321, "jpsi": 11}   # Sartre userInt: decay daughter of sartreMain
assert all(pid in MESONS for pid in PID.values())
