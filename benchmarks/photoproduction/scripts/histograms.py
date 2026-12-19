"""Rivet (YODA) histograms as numpy arrays, summed over the samples of a setup; and the comparison rule."""

import glob
import os
import subprocess

import numpy as np
import yoda

CHI2_MAX = 4.0  # agreement with data: chi2/ndf below this (about 2 sigma per point) ...
REL_TOL = 0.20  # ... or mean |MC/data - 1| below this


class Hist:
    """A binned estimate: bin edges (or the values of a discrete axis), values and errors."""

    def __init__(self, edges, values, errors, discrete=False):
        self.edges = np.asarray(edges, dtype=float)
        self.values = np.asarray(values, dtype=float)
        self.errors = np.asarray(errors, dtype=float)
        self.discrete = discrete

    @classmethod
    def from_yoda(cls, estimate):
        bins = estimate.bins()
        edges = np.asarray(estimate.xEdges(), dtype=float)
        values = [b.val() for b in bins]
        errors = [b.totalErrAvg() for b in bins]
        return cls(edges, values, errors, discrete=len(edges) == len(bins))

    @property
    def centers(self):
        return self.edges if self.discrete else 0.5 * (self.edges[:-1] + self.edges[1:])

    @property
    def widths(self):
        return np.ones_like(self.edges) if self.discrete else np.diff(self.edges)

    def integral(self, low=-np.inf, high=np.inf):
        """Sum of value * width over the bins inside [low, high], with its error."""
        inside = (self.centers >= low) & (self.centers <= high)
        return (
            float(np.sum((self.values * self.widths)[inside])),
            float(np.sqrt(np.sum(((self.errors * self.widths)[inside]) ** 2))),
        )

    def __add__(self, other):
        if other is None:
            return self
        return Hist(self.edges, self.values + other.values, np.hypot(self.errors, other.errors), self.discrete)

    __radd__ = __add__

    def scaled(self, factor):
        return Hist(self.edges, self.values * factor, self.errors * abs(factor), self.discrete)


class Samples:
    """The YODA files of one generator in a setup, one per sample."""

    def __init__(self, files):
        self.objects = {name: yoda.read(path) for name, path in files.items()}

    def _key(self, sample, analysis, name):
        for key in self.objects[sample]:
            if key.startswith("/RAW") or not key.endswith("/" + name):
                continue
            if key.split("/")[1].split(":")[0] == analysis:
                return key
        return None

    def get(self, analysis, name, samples=None):
        """The histogram summed over the samples that have it (all are cross sections, so they add); None without any."""
        total = None
        for sample in samples or self.objects:
            if sample not in self.objects:
                continue
            key = self._key(sample, analysis, name)
            if key is not None:
                total = Hist.from_yoda(self.objects[sample][key]) + total
        return total

    def names(self, analysis):
        found = set()
        for objects in self.objects.values():
            for key in objects:
                parts = key.split("/")
                if not key.startswith("/RAW") and parts[1].split(":")[0] == analysis:
                    found.add(parts[-1])
        return sorted(found)


def reference_data(analysis):
    """Reference data of a Rivet analysis as {name: Hist}, from Rivet's data path."""
    directories = os.environ.get("RIVET_DATA_PATH", "").split(os.pathsep)
    try:
        directories.append(subprocess.run(["rivet-config", "--datadir"], capture_output=True, text=True).stdout.strip())
    except OSError:
        pass
    for directory in filter(None, directories):
        for path in glob.glob(os.path.join(directory, analysis + ".yoda*")):
            prefix = f"/REF/{analysis}/"
            return {key[len(prefix):]: Hist.from_yoda(obj) for key, obj in yoda.read(path).items() if key.startswith(prefix)}
    raise FileNotFoundError(f"no reference data for {analysis} in {directories}")


def compare(mc, data, mask=None):
    """Agreement of a prediction with data, bin by bin.

    Returns chi2/ndf (data and MC errors in quadrature), the mean MC/data and the mean |MC/data - 1|
    over the bins, and the verdict: agree when chi2/ndf < CHI2_MAX or the mean deviation < REL_TOL.
    """
    use = np.isfinite(data.values) & (data.values > 0) & np.isfinite(mc.values) & (data.errors > 0)
    if mask is not None:
        use &= mask
    n = int(np.sum(use))
    if n == 0:
        return {"points": 0, "verdict": "no data", "result": "error"}
    ratio = mc.values[use] / data.values[use]
    chi2 = float(np.sum((mc.values[use] - data.values[use]) ** 2 / (data.errors[use] ** 2 + mc.errors[use] ** 2)))
    deviation = float(np.mean(np.abs(ratio - 1)))
    mean_ratio = float(np.mean(ratio))
    agree = chi2 / n < CHI2_MAX or deviation < REL_TOL
    verdict = "agree" if agree else "high" if mean_ratio > 1 + REL_TOL else "low" if mean_ratio < 1 - REL_TOL else "differ"
    return {
        "points": n,
        "chi2_ndf": chi2 / n,
        "mean_ratio": mean_ratio,
        "mean_deviation": deviation,
        "verdict": verdict,
        "result": "pass" if agree else "fail",
    }
