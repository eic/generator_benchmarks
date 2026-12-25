"""The three generators' output as one table of events per sample.

A sample is a dict with one numpy entry per generated event,
    q2 [GeV^2], w [GeV], y, t [GeV^2, negative],
    imbalance [GeV]   largest component of (sum of beam four-momenta) - (sum of final-state four-momenta)
    content           True when the final state is e-, p and the decay products of the vector meson
                      (plus photons, which PHOTOS adds in lAger)
    coherent          Sartre's label of the event (dmode == 0); True for the others
and the scalars
    sigma_nb          cross section the generator prints for the generated range, without branching ratio
    weight_nb         sigma_nb / number of events
    printed           the printed lines the numbers come from
"""
import re

import numpy as np

from models import ME, MP

UNITS_NB = {"barn": 1e9, "mb": 1e6, "microb": 1e3, "nanob": 1.0, "picob": 1e-3, "femtob": 1e-6}
MASS = {11: ME, 13: 0.1056583745, 211: 0.13957039, 321: 0.493677, 22: 0.0}
N_BATCHES = 50


def _in_nb(value, unit):
    unit = unit.rstrip(".")
    for name, factor in UNITS_NB.items():
        if unit.startswith(name):
            return float(value) * factor
    raise ValueError(f"unknown cross section unit {unit!r}")


def beams(ebeam, hbeam):
    """Four-momenta (px, py, pz, E) of the electron (-z) and the proton (+z)."""
    return (np.array([0.0, 0.0, -np.sqrt(ebeam ** 2 - ME ** 2), ebeam]),
            np.array([0.0, 0.0, np.sqrt(hbeam ** 2 - MP ** 2), hbeam]))


def read_estarlight(output, log, ebeam, hbeam, decay):
    """slight.out: per event GAMMA (photon energy in the target rest frame, Q2), t, TARGET and SOURCE
    (scattered proton and electron) and one TRACK per decay product. The beams are not written; they are
    taken from the configured Lorentz factors (ebeam, hbeam)."""
    energy, q2, t, target, source, tracks, track_ids = [], [], [], [], [], [], []
    with open(output) as lines:
        for line in lines:
            key = line[:7]
            if key.startswith("GAMMA:"):
                fields = line.split()
                energy.append(float(fields[1]))
                q2.append(float(fields[2]))
                tracks.append(np.zeros(4))
                track_ids.append([])
            elif key.startswith("t:"):
                t.append(float(line.split()[1]))
            elif key == "TARGET:":
                target.append([float(v) for v in line.split()[1:5]])
            elif key == "SOURCE:":
                source.append([float(v) for v in line.split()[1:5]])
            elif key.startswith("TRACK:"):
                fields = line.split()
                p = [float(v) for v in fields[2:5]]
                pdg = int(fields[-1])
                tracks[-1] += np.array(p + [np.sqrt(sum(v * v for v in p) + MASS[abs(pdg)] ** 2)])
                track_ids[-1].append(abs(pdg))
    energy, q2, t = np.array(energy), np.array(q2), np.array(t)
    text = open(log).read()
    total = re.search(r"Total cross section:\s*([0-9.eE+-]+)\s*(\S+)", text)
    with_br = re.search(r"cross section of the generated sample is\s*([0-9.eE+-]+)\s*(\S+)", text)
    if total is None or len(energy) == 0 or not len(t) == len(energy) == len(target) == len(source):
        raise RuntimeError(f"{log}: no cross section or incomplete events")
    sigma = _in_nb(*total.groups())
    e_in, p_in = beams(ebeam, hbeam)
    imbalance = np.abs(e_in + p_in - np.array(target) - np.array(source) - np.array(tracks)).max(axis=1)
    e_electron = (2 * (e_in[3] * p_in[3] - e_in[2] * p_in[2])) / (2 * MP)   # electron energy in the target rest frame
    w2 = MP ** 2 + 2 * MP * energy - q2
    return {"q2": q2, "w": np.sqrt(np.clip(w2, 0, None)), "y": energy / e_electron, "t": t,
            "imbalance": imbalance, "content": np.array([len(ids) == 2 and ids[0] == ids[1] and ids[0] in decay for ids in track_ids]),
            "coherent": np.ones(len(q2), bool), "sigma_nb": sigma, "weight_nb": sigma / len(q2),
            "sigma_with_br_nb": _in_nb(*with_br.groups()) if with_br else None,
            "printed": f"`Total cross section: {total.group(1)} {total.group(2)}`"}


def read_sartre(rootfile, log, ebeam, hbeam, decay):
    """Tree of Sartre's examples/sartreMain. `Total cross-section` is everything generated: both photon
    polarizations, the events labelled coherent and incoherent, no branching ratio."""
    import uproot

    tree = uproot.open(rootfile)["tree"]
    event = tree["event"].array(library="np")
    text = open(log).read()
    total = re.search(r"Total cross-section:\s*([0-9.eE+-]+)\s*nb", text)
    if total is None or len(event) == 0:
        raise RuntimeError(f"{log}: no cross section or no events")

    def four(name):
        vector = tree[name].array(library="ak")
        return np.stack([np.asarray(vector["fP"][axis]) for axis in ("fX", "fY", "fZ")] + [np.asarray(vector["fE"])], axis=1)

    balance = four("eIn") + four("pIn") - four("eOut") - four("pOut") - four("vmDaughter1") - four("vmDaughter2")
    configured = np.abs(four("eIn")[0] - beams(ebeam, hbeam)[0]).max() + np.abs(four("pIn")[0] - beams(ebeam, hbeam)[1]).max()
    daughters = re.search(r"Will decay vector meson: \S+ -> (\S+) (\S+)", text)
    sigma = float(total.group(1))
    tried = re.search(r"(\d+) events generated, (\d+) tried", text)
    return {"q2": event["Q2"], "w": event["W"], "y": event["y"], "t": event["t"],
            "imbalance": np.abs(balance).max(axis=1), "content": np.full(len(event), daughters is not None and configured < 1e-3),
            "coherent": event["dmode"] == 0, "longitudinal": event["pol"] == 1,
            "sigma_nb": sigma, "weight_nb": sigma / len(event),
            "tried": int(tried.group(2)) if tried else None,
            "printed": f"`Total cross-section: {total.group(1)} nb`"}


def read_lager(rootfile, log, ebeam, hbeam, decay):
    """lAger's ROOT tree. Particle status: 11 beams, 13 scattered lepton, 14 recoil, 22 vector meson,
    30 decay products. `Total accepted cross section` has no branching ratio."""
    import awkward as ak
    import uproot

    tree = uproot.open(rootfile)["lAger"]
    text = open(log).read()
    total = re.search(r"Total accepted cross section \[nb\]:\s*([0-9.eE+-]+)", text)
    if total is None or tree.num_entries == 0:
        raise RuntimeError(f"{log}: no cross section or no events")
    kin = tree.arrays(["W", "Q2", "y", "t", "epsilon"], library="np")
    part = tree.arrays(["particles.fPdgCode", "particles.fStatusCode", "particles.fPx", "particles.fPy",
                        "particles.fPz", "particles.fE"], library="ak")
    status, pdg = part["particles.fStatusCode"], part["particles.fPdgCode"]
    beam, final = status == 11, (status == 13) | (status == 14) | (status == 30)
    imbalance = np.zeros(len(kin["W"]))
    for component in ("fPx", "fPy", "fPz", "fE"):
        values = part[f"particles.{component}"]
        imbalance = np.maximum(imbalance, np.abs(np.asarray(ak.sum(values[beam], axis=1) - ak.sum(values[final], axis=1))))
    expected = [sorted([11, 2212, d, d]) for d in decay]
    content = np.array([sorted(abs(i) for i in ids if i != 22) in expected for ids in ak.to_list(pdg[final])])
    e_in, p_in = beams(ebeam, hbeam)
    first = {c: np.asarray(part[f"particles.{c}"][0]) for c in ("fPz", "fE")}
    content &= abs(first["fE"][0] - e_in[3]) + abs(first["fE"][1] - p_in[3]) < 1e-3
    sigma = float(total.group(1))
    failures = len(re.findall(r"GSLRootFinder::Solve", text))
    return {"q2": kin["Q2"].astype(float), "w": kin["W"].astype(float), "y": kin["y"].astype(float),
            "t": kin["t"].astype(float), "epsilon": kin["epsilon"].astype(float), "imbalance": imbalance,
            "content": content, "coherent": np.ones(len(imbalance), bool), "sigma_nb": sigma,
            "weight_nb": sigma / len(imbalance), "root_finder_errors": failures,
            "printed": f"`Total accepted cross section [nb]: {total.group(1)}`"}


def counts(sample, mask, values=None, edges=None, weights=None):
    """Cross section [nb] of the events in mask, in total or per bin of values, with its statistical error
    from the scatter of N_BATCHES consecutive batches of the sample: valid also for a sample whose
    successive events are correlated (Sartre's Markov-chain sampler)."""
    mask = np.asarray(mask, bool)
    n = len(mask)
    batch = np.minimum(np.arange(n) * N_BATCHES // n, N_BATCHES - 1)
    weights = np.ones(n) if weights is None else np.asarray(weights, float)
    if values is None:
        index, inside, bins = np.zeros(n, int), mask, 1
    else:
        index = np.digitize(values, edges) - 1
        inside, bins = mask & (index >= 0) & (index < len(edges) - 1), len(edges) - 1
    per_batch, squares = np.zeros((N_BATCHES, bins)), np.zeros(bins)
    np.add.at(per_batch, (batch[inside], index[inside]), weights[inside])
    np.add.at(squares, index[inside], weights[inside] ** 2)
    total = per_batch.sum(axis=0)
    error = np.sqrt(N_BATCHES / (N_BATCHES - 1.0) * ((per_batch - total / N_BATCHES) ** 2).sum(axis=0))
    error = np.maximum(error, np.sqrt(squares))   # never below the Poisson error
    total, error = sample["weight_nb"] * total, sample["weight_nb"] * error
    return (float(total[0]), float(error[0])) if values is None else (total, error)


READERS = {"estarlight": read_estarlight, "sartre": read_sartre, "lager": read_lager}
