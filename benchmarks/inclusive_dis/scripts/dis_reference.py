#!/usr/bin/env python3
"""Reference cross section of inclusive neutral-current DIS, e- p -> e- X, at leading order.

    d sigma / dx dQ2 = 2 pi alpha^2 / (x Q^4) [ Y+ F2 + Y- xF3 ],    Y+- = 1 +- (1 - y)^2,

with the structure functions of the quark-parton model for photon and Z exchange and their
interference (PDG, "Structure functions", unpolarised e-),

    F2  = x sum_q A_q (q + qbar),   A_q = e_q^2 - 2 e_q gV_q gV_e eta + (gV_e^2 + gA_e^2)(gV_q^2 + gA_q^2) eta^2
    xF3 = x sum_q B_q (q - qbar),   B_q = -2 e_q gA_q gA_e eta + 4 gV_q gA_q gV_e gA_e eta^2
    eta = G_F M_Z^2 / (2 sqrt(2) pi alpha) * Q^2 / (Q^2 + M_Z^2),

massless quarks of five flavours, F_L = 0, factorisation scale Q^2, and the parton distributions of an
LHAPDF set. alpha is alpha(0), or with --alpha running the parametrisation of the running coupling that
Pythia and ThePEG (Herwig) share. This is what a leading-order event generator integrates when it
uses the same distributions and the same couplings; no parton shower or hadronisation changes Q2, x, y of
the scattered lepton.

The cross section is integrated over the fiducial range with the midpoint rule on a grid in
(ln Q2, ln y), x = Q2 / (y (s - M^2)), and binned exactly as the Rivet analysis MC_EIC_DIS bins it
(binning.json next to that analysis). The integration is repeated on half the grid as a check.

  dis_reference.py --ebeam 10 --hbeam 100 --pdf NNPDF31_nnlo_as_0118_mc --q2 10 1000 --y 0.01 0.95 \
                   --w2 10 --binning ../rivet/binning.json --output reference.json
"""
import argparse
import json
import math
import sys
import time

import numpy as np

ALPHA = 1 / 137.035999084
G_FERMI = 1.1663788e-5          # GeV^-2
M_Z = 91.1876                   # GeV
SIN2_THETA = 0.23121            # PDG, MS-bar at M_Z
M_PROTON = 0.93827208816        # GeV
M_ELECTRON = 0.00051099895      # GeV
GEV2_NB = 0.3893793721e6        # (hbar c)^2 in GeV^2 nb

# PDG id: charge, weak isospin
QUARKS = {1: (-1 / 3, -1 / 2), 2: (2 / 3, 1 / 2), 3: (-1 / 3, -1 / 2), 4: (2 / 3, 1 / 2), 5: (-1 / 3, -1 / 2)}


def alpha_running(q2):
    """alpha(Q2) as in Pythia (ULALEM, AlphaEM order 1) and ThePEG's SimpleAlphaEM: leptonic loops and the
    hadronic vacuum polarisation fitted by Burkhardt and Pietrzyk."""
    q2 = np.asarray(q2, dtype=float)
    aempi = ALPHA / (3 * math.pi)
    log = np.log(q2)
    rpigg = np.select(
        [q2 < 2e-6, q2 < 0.09, q2 < 9.0, q2 < 1e4],
        [0.0 * q2,
         aempi * (13.4916 + log) + 0.00835 * np.log1p(q2),
         aempi * (16.3200 + 2 * log) + 0.00238 * np.log1p(3.927 * q2),
         aempi * (13.4955 + 3 * log) + 0.00165 + 0.00299 * np.log1p(q2)],
        aempi * (13.4955 + 3 * log) + 0.00221 + 0.00293 * np.log1p(q2))
    return ALPHA / (1 - rpigg)


def couplings(q2, photon_only=False, alpha=ALPHA, sin2_theta=SIN2_THETA):
    """A_q and B_q of the docstring for each quark flavour, for arrays of Q2."""
    eta = np.zeros_like(q2) if photon_only else (
        G_FERMI * M_Z**2 / (2 * math.sqrt(2) * math.pi * alpha) * q2 / (q2 + M_Z**2))
    gv_e, ga_e = -1 / 2 + 2 * sin2_theta, -1 / 2
    a, b = {}, {}
    for flavour, (charge, isospin) in QUARKS.items():
        gv_q, ga_q = isospin - 2 * charge * sin2_theta, isospin
        a[flavour] = charge**2 - 2 * charge * gv_q * gv_e * eta + (gv_e**2 + ga_e**2) * (gv_q**2 + ga_q**2) * eta**2
        b[flavour] = -2 * charge * ga_q * ga_e * eta + 4 * gv_q * ga_q * gv_e * ga_e * eta**2
    return a, b


def structure_functions(pdf, x, q2, photon_only=False, flavours=5, running=False):
    """F2 and xF3 at leading order for arrays x, Q2 (flattened internally)."""
    shape = x.shape
    x, q2 = x.ravel(), q2.ravel()
    a, b = couplings(q2, photon_only, alpha_running(q2) if running else ALPHA)
    quarks = [flavour for flavour in QUARKS if flavour <= flavours]
    xf = {flavour: np.empty(len(x)) for flavour in quarks + [-f for f in quarks]}
    for i in range(len(x)):
        for flavour in xf:
            xf[flavour][i] = pdf.xfxQ2(flavour, float(x[i]), float(q2[i]))
    f2 = sum(a[f] * (xf[f] + xf[-f]) for f in quarks)
    xf3 = sum(b[f] * (xf[f] - xf[-f]) for f in quarks)
    return f2.reshape(shape), xf3.reshape(shape)


def grid(args, n):
    """Cell centres and cross section per cell (nb) on an n x n grid in (ln Q2, ln y)."""
    s_minus = 2 * (args.ebeam * args.hbeam + math.sqrt(args.ebeam**2 - M_ELECTRON**2)
                   * math.sqrt(args.hbeam**2 - M_PROTON**2)) + M_ELECTRON**2     # s - M^2
    edges_q2 = np.linspace(math.log(args.q2[0]), math.log(args.q2[1]), n + 1)
    edges_y = np.linspace(math.log(args.y[0]), math.log(args.y[1]), n + 1)
    ln_q2, ln_y = np.meshgrid(0.5 * (edges_q2[1:] + edges_q2[:-1]), 0.5 * (edges_y[1:] + edges_y[:-1]), indexing="ij")
    q2, y = np.exp(ln_q2), np.exp(ln_y)
    x = q2 / (y * s_minus)
    w2 = M_PROTON**2 + q2 * (1 - x) / x
    inside = (x < 1) & (w2 > args.w2) & (x > args.pdf_object.xMin) & (q2 > args.pdf_object.q2Min)
    f2, xf3 = np.zeros_like(x), np.zeros_like(x)
    f2[inside], xf3[inside] = structure_functions(args.pdf_object, x[inside], q2[inside], args.photon_only,
                                                     args.flavours, args.alpha == "running")
    y_plus, y_minus = 1 + (1 - y) ** 2, 1 - (1 - y) ** 2
    # d sigma / dx dQ2 times the Jacobian x Q2 of (x, Q2) -> (ln Q2, ln y)
    alpha = alpha_running(q2) if args.alpha == "running" else ALPHA
    density = 2 * math.pi * alpha**2 / q2 * (y_plus * f2 + y_minus * xf3) * GEV2_NB
    cell = (edges_q2[1] - edges_q2[0]) * (edges_y[1] - edges_y[0])
    sigma = np.where(inside, density * cell, 0.0)
    return {"q2": q2, "y": y, "x": x, "w2": w2, "sigma": sigma, "f2": f2, "xf3": xf3}


def histograms(cells, binning):
    """The cross section in the bins of the Rivet analysis: name -> values per bin (nb)."""
    q2, x, y, sigma = (cells[key].ravel() for key in ("q2", "x", "y", "sigma"))
    variables = {"Q2": np.log10(q2), "x": np.log10(x), "y": y, "W": np.sqrt(np.maximum(cells["w2"].ravel(), 0.0))}
    out = {}
    for name, (n, low, high) in binning["histograms"].items():
        out[name] = np.histogram(variables[name], bins=n, range=(low, high), weights=sigma)[0].tolist()
    (nx, x_low, x_high), (nq, q_low, q_high) = binning["cells"]["x"], binning["cells"]["Q2"]
    ix = np.floor((variables["x"] - x_low) / (x_high - x_low) * nx).astype(int)
    iq = np.floor((variables["Q2"] - q_low) / (q_high - q_low) * nq).astype(int)
    ok = (ix >= 0) & (ix < nx) & (iq >= 0) & (iq < nq)
    out["cells"] = np.bincount((ix + nx * iq)[ok], weights=sigma[ok], minlength=nx * nq).tolist()
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--ebeam", type=float, required=True, help="electron beam energy [GeV]")
    parser.add_argument("--hbeam", type=float, required=True, help="proton beam energy [GeV]")
    parser.add_argument("--pdf", required=True, help="LHAPDF set (member 0)")
    parser.add_argument("--q2", type=float, nargs=2, required=True, metavar=("MIN", "MAX"), help="[GeV^2]")
    parser.add_argument("--y", type=float, nargs=2, required=True, metavar=("MIN", "MAX"))
    parser.add_argument("--w2", type=float, default=0.0, help="lower limit of W^2 [GeV^2]")
    parser.add_argument("--photon-only", action="store_true", help="no Z exchange")
    parser.add_argument("--alpha", choices=("fixed", "running"), default="fixed",
                        help="alpha(0), or running with Q2 (photon exchange; the Z terms keep G_F)")
    parser.add_argument("--flavours", type=int, default=5, choices=(3, 4, 5), help="quark flavours in the proton")
    parser.add_argument("--points", type=int, default=1200, help="grid points per dimension")
    parser.add_argument("--binning", required=True, help="binning.json of the Rivet analysis")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    import lhapdf
    lhapdf.setVerbosity(0)
    args.pdf_object = lhapdf.mkPDF(args.pdf, 0)
    with open(args.binning, encoding="utf-8") as f:
        binning = json.load(f)

    start = time.time()
    cells = grid(args, args.points)
    coarse = grid(args, args.points // 2)
    sigma, sigma_coarse = float(cells["sigma"].sum()), float(coarse["sigma"].sum())
    # the midpoint rule converges as 1/n^2: the error of the fine grid is a third of the difference
    error = abs(sigma - sigma_coarse) / 3
    photon = dict(vars(args), photon_only=True)
    sigma_photon = float(grid(argparse.Namespace(**photon), args.points // 2)["sigma"].sum()) if not args.photon_only else sigma_coarse

    result = {
        "generator": "reference", "pdf": args.pdf, "pdf_lhapdf_id": args.pdf_object.lhapdfID,
        "cross_section_nb": sigma, "cross_section_error_nb": error,
        "convergence": abs(sigma - sigma_coarse) / sigma, "points": args.points,
        "z_exchange": 0.0 if args.photon_only else sigma_coarse / sigma_photon - 1,
        "alpha": ALPHA, "alpha_mode": args.alpha, "sin2_theta": SIN2_THETA, "m_z": M_Z, "g_fermi": G_FERMI, "flavours": args.flavours,
        "histograms": histograms(cells, binning), "integration_s": time.time() - start,
    }
    with open(args.output, "w", encoding="utf-8") as f:
        json.dump(result, f, indent=1)
    print(f"{sigma:.6g} +- {error:.2g} nb (convergence {result['convergence']:.1e}, "
          f"Z exchange {result['z_exchange']:+.2%}, {result['integration_s']:.0f} s)")


if __name__ == "__main__":
    sys.exit(main())
