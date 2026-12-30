#!/usr/bin/env python3
"""Reference cross section of inclusive charged-current DIS, e- p -> nu X, at leading order.

W- exchange couples the left-handed electron to u-type quarks and d-type antiquarks. In the
quark-parton model with massless quarks, for an electron beam of longitudinal polarisation P,

    d sigma / dx dQ2 = (1 - P) G^2 / (2 pi) (M_W^2 / (M_W^2 + Q2))^2 [ U + (1 - y)^2 Dbar ],

    U    = sum_i (|V_id|^2 + |V_is|^2 + |V_ib|^2) q_i,     i = u, c
    Dbar = sum_j (|V_uj|^2 + |V_cj|^2) qbar_j,             j = d, s, b     (no top in the final state)

which is the PDG form 4 pi alpha^2 / (x y Q2) eta_W [Y+ F2 + Y- xF3] with F2 = 2x(U + Dbar),
xF3 = 2x(U - Dbar), eta_W = 1/2 (G M_W^2 / (4 pi alpha) Q2 / (Q2 + M_W^2))^2. G is the Fermi constant
(--coupling gf), or what a generator normalising with alpha and sin2(theta_W) uses (--coupling alpha),

    G = pi alpha / (sqrt(2) sin2(theta_W) M_W^2),

with alpha a number or "running" (the parametrisation Pythia and ThePEG share, at Q2). For e+ p the
roles are those of Ubar and D; only e- is implemented. F_L = 0, factorisation scale Q2, parton
distributions of an LHAPDF set (member 0).

The cross section is integrated over the fiducial range with the midpoint rule on a grid in
(ln Q2, ln y), x = Q2 / (y (s - M^2)), and binned exactly as the Rivet analysis MC_EIC_CCDIS bins it
(binning.json next to that analysis). The integration is repeated on half the grid as a check.

  cc_reference.py --ebeam 18 --hbeam 275 --pdf NNPDF31_nnlo_as_0118_mc --q2 100 1e5 --y 0.01 0.9 \
                  --w2 10 --binning ../rivet/binning.json --output reference.json
"""
import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

# constants, the running alpha and nothing else from the neutral-current reference
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "inclusive_dis" / "scripts"))
from dis_reference import ALPHA, G_FERMI, GEV2_NB, M_ELECTRON, M_PROTON, alpha_running  # noqa: E402

M_W = 80.377                    # GeV, PDG
GEV2_PB = GEV2_NB * 1e3
# |V_ud|, |V_us|, |V_ub|, |V_cd|, |V_cs|, |V_cb|
CKM_DIAGONAL = (1.0, 0.0, 0.0, 0.0, 1.0, 0.0)


def transitions(ckm, flavours):
    """Incoming parton -> {outgoing quark: |V|^2}, for u-type quarks and d-type antiquarks, without top."""
    v = {(2, 1): ckm[0], (2, 3): ckm[1], (2, 5): ckm[2], (4, 1): ckm[3], (4, 3): ckm[4], (4, 5): ckm[5]}
    out = {}
    for (up, down), element in v.items():
        if up > flavours or down > flavours:
            continue
        out.setdefault(up, {})[down] = element**2
        out.setdefault(-down, {})[-up] = element**2
    return out


def fermi(args, q2):
    """G of the docstring for arrays of Q2 [GeV^-2]."""
    if args.coupling == "gf":
        return np.full_like(q2, args.gf)
    alpha = alpha_running(q2) if args.alpha == "running" else float(args.alpha)
    return np.full_like(q2, 1.0) * math.pi * alpha / (math.sqrt(2) * args.sin2w * args.mw**2)


def grid(args, n):
    """Cell centres and cross section per cell (pb), in total and per incoming parton, on an n x n grid
    in (ln Q2, ln y)."""
    s_minus = 2 * (args.ebeam * args.hbeam + math.sqrt(args.ebeam**2 - M_ELECTRON**2)
                   * math.sqrt(args.hbeam**2 - M_PROTON**2)) + M_ELECTRON**2     # s - M^2
    edges_q2 = np.linspace(math.log(args.q2[0]), math.log(min(args.q2[1], args.y[1] * s_minus)), n + 1)
    edges_y = np.linspace(math.log(args.y[0]), math.log(args.y[1]), n + 1)
    ln_q2, ln_y = np.meshgrid(0.5 * (edges_q2[1:] + edges_q2[:-1]), 0.5 * (edges_y[1:] + edges_y[:-1]), indexing="ij")
    q2, y = np.exp(ln_q2), np.exp(ln_y)
    x = q2 / (y * s_minus)
    w2 = M_PROTON**2 + q2 * (1 - x) / x
    pdf = args.pdf_object
    inside = (x < 1) & (w2 > args.w2) & (x > pdf.xMin) & (q2 > pdf.q2Min)
    # d sigma / dx dQ2 times the Jacobian x Q2 of (x, Q2) -> (ln Q2, ln y), without the parton density
    common = ((1 - args.polarisation) * fermi(args, q2) ** 2 / (2 * math.pi) * (args.mw**2 / (args.mw**2 + q2)) ** 2
              * q2 * GEV2_PB * (edges_q2[1] - edges_q2[0]) * (edges_y[1] - edges_y[0]))
    index = np.nonzero(inside)
    parts = {}
    for flavour, final in transitions(args.ckm, args.flavours).items():
        xf = np.zeros_like(x)
        xf[index] = [pdf.xfxQ2(flavour, float(a), float(b)) for a, b in zip(x[index], q2[index])]
        parts[flavour] = common * sum(final.values()) * xf * (1.0 if flavour > 0 else (1 - y) ** 2)
    return {"q2": q2, "y": y, "x": x, "sigma": sum(parts.values()), "parts": parts}


def histograms(cells, binning):
    """The cross section in the bins of the Rivet analysis: name -> values per bin (pb)."""
    variables = {"Q2": np.log10(cells["q2"]).ravel(), "x": np.log10(cells["x"]).ravel(), "y": cells["y"].ravel()}
    return {name: np.histogram(variables[name], bins=n, range=(low, high), weights=cells["sigma"].ravel())[0].tolist()
            for name, (n, low, high) in binning["histograms"].items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--ebeam", type=float, required=True, help="electron beam energy [GeV]")
    parser.add_argument("--hbeam", type=float, required=True, help="proton beam energy [GeV]")
    parser.add_argument("--pdf", required=True, help="LHAPDF set (member 0)")
    parser.add_argument("--q2", type=float, nargs=2, required=True, metavar=("MIN", "MAX"), help="[GeV^2]")
    parser.add_argument("--y", type=float, nargs=2, required=True, metavar=("MIN", "MAX"))
    parser.add_argument("--w2", type=float, default=0.0, help="lower limit of W^2 [GeV^2]")
    parser.add_argument("--coupling", choices=("gf", "alpha"), default="gf",
                        help="normalisation: the Fermi constant, or alpha and sin2(theta_W)")
    parser.add_argument("--gf", type=float, default=G_FERMI, help="Fermi constant [GeV^-2]")
    parser.add_argument("--alpha", default=str(ALPHA), help="for --coupling alpha: a value, or running")
    parser.add_argument("--sin2w", type=float, default=0.23121, help="for --coupling alpha")
    parser.add_argument("--mw", type=float, default=M_W, help="W mass [GeV]")
    parser.add_argument("--ckm", type=float, nargs=6, default=CKM_DIAGONAL, metavar="V",
                        help="|V_ud| |V_us| |V_ub| |V_cd| |V_cs| |V_cb| (default: diagonal)")
    parser.add_argument("--parameters", help="a sample.json of sample_info.py: its parameters replace --coupling, --gf, "
                        "--alpha, --sin2w, --mw and --ckm")
    parser.add_argument("--flavours", type=int, default=5, choices=(3, 4, 5), help="quark flavours, incoming and outgoing")
    parser.add_argument("--polarisation", type=float, default=0.0, help="longitudinal polarisation of the electron beam")
    parser.add_argument("--points", type=int, default=1000, help="grid points per dimension")
    parser.add_argument("--binning", required=True, help="binning.json of the Rivet analysis")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    if args.parameters:
        with open(args.parameters, encoding="utf-8") as f:
            for key, value in json.load(f)["parameters"].items():
                setattr(args, key, value)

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
    # the cross section by incoming and by outgoing parton (PDG id), and the part changing generation
    table = transitions(args.ckm, args.flavours)
    incoming = {str(f): float(part.sum()) / sigma for f, part in cells["parts"].items()}
    outgoing, off_diagonal = {}, 0.0
    for flavour, final in table.items():
        for out, element in final.items():
            if element == 0:
                continue
            share = incoming[str(flavour)] * element / sum(final.values())
            outgoing[str(out)] = outgoing.get(str(out), 0.0) + share
            if (abs(flavour) + 1) // 2 != (abs(out) + 1) // 2:
                off_diagonal += share
    result = {
        "generator": "reference", "pdf": args.pdf, "pdf_lhapdf_id": args.pdf_object.lhapdfID,
        "cross_section_pb": sigma, "cross_section_error_pb": error,
        "convergence": abs(sigma - sigma_coarse) / sigma, "points": args.points,
        "coupling": args.coupling, "gf": args.gf, "alpha": args.alpha, "sin2w": args.sin2w, "mw": args.mw,
        "g_effective_at_q2min": float(fermi(args, np.array([args.q2[0]]))[0]),
        "ckm": [float(v) for v in args.ckm], "flavours": args.flavours, "polarisation": args.polarisation,
        "incoming": incoming, "outgoing": outgoing, "off_diagonal": off_diagonal,
        "histograms": histograms(cells, binning), "integration_s": time.time() - start,
    }
    with open(args.output, "w", encoding="utf-8") as f:
        json.dump(result, f, indent=1)
    print(f"{sigma:.6g} +- {error:.2g} pb (convergence {result['convergence']:.1e}, {result['integration_s']:.0f} s); incoming: "
          + ", ".join(f"{k} {v:.4f}" for k, v in incoming.items()) + f"; off-diagonal {off_diagonal:.4f}")


if __name__ == "__main__":
    sys.exit(main())
