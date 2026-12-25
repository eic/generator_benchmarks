#!/usr/bin/env python3
"""Reference cross sections of charm production in neutral-current DIS, e- p -> e- c cbar X.

Two leading-order calculations, in the fiducial range of the scattered electron and binned as the
Rivet analysis bins (rivet/binning.json of the inclusive benchmark). The output has bgf also with
the PDF set of zm (bgf_zm_set) and in the range a generator integrates (bgf_generated):

bgf   Boson-gluon fusion, gamma* g -> c cbar, with a massive charm quark and no charm in the proton
      (fixed-flavour-number scheme, order alpha_s):

          d sigma / dx dQ2 = 2 pi alpha^2 / (x Q^4) [ Y+ F2c - y^2 FLc ],    Y+ = 1 + (1 - y)^2,

          Fkc(x, Q2) = e_c^2 alpha_s(mu^2) / (2 pi) int_{a x}^{1} dxi/xi  z  xi g(xi, mu^2)  Ck(z, r),
          z = x / xi,   r = m_c^2 / Q^2,   a = 1 + 4 r,   beta^2 = 1 - 4 r z / (1 - z),
          L = ln((1 + beta) / (1 - beta)),

          C2 = [z^2 + (1 - z)^2 + 4 z (1 - 3 z) r - 8 z^2 r^2] L + beta [-1 + 8 z (1 - z) - 4 z (1 - z) r]
          CL = 4 z (1 - z) beta - 8 z^2 r L

      (Witten, Nucl. Phys. B104 (1976) 445; Glueck, Hoffmann, Reya, Z. Phys. C13 (1982) 119), photon
      exchange only, mu^2 = Q^2 + 4 m_c^2 for both scales, gluon and alpha_s from one LHAPDF set.
      For m_c -> 0, C2 -> (z^2 + (1 - z)^2) ln(Q^2 (1 - z) / (m_c^2 z)) - 1 + 8 z (1 - z) and
      CL -> 4 z (1 - z): the massless gluon coefficient functions with the collinear logarithm.
      --check-apfel compares C2 and CL with APFEL++ (Cm21gNC, CmL1gNC).

zm    Charm from the proton: the quark-parton model of the inclusive benchmark's reference
      (dis_reference.py: photon and Z exchange, scale Q^2, F_L = 0) for the charm quark alone,
      F2 = A_c x (c + cbar). This is the charm part of what a leading-order generator integrates for
      e q -> e q with a variable-flavour PDF set; it has no threshold and no charm mass.

The two are not to be added: at this order the charm distribution of a variable-flavour set is the
collinear part of bgf.

alpha is alpha(0), or with --alpha running the parametrisation Pythia and ThePEG share
(dis_reference.py). The outer integration is the midpoint rule in (ln Q2, ln y), the inner one
Gauss-Legendre in ln xi; both are repeated with half the points as a check.

  charm_reference.py --ebeam 10 --hbeam 100 --pdf NNPDF31_nnlo_pch_as_0118_nf_3 --pdf-zm NNPDF31_nnlo_as_0118_mc \
                     --mc 1.51 --q2 10 1000 --y 0.01 0.95 --w2 10 --generated-q2 9 --binning binning.json --output reference.json
"""
import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "inclusive_dis" / "scripts"))
import dis_reference as nc  # noqa: E402

E_CHARM = 2 / 3


def coefficients(z, r):
    """C2 and CL of the docstring for arrays z and r; zero outside the threshold."""
    with np.errstate(invalid="ignore", divide="ignore"):
        beta2 = 1 - 4 * r * z / (1 - z)
        open_ = beta2 > 0
        beta = np.sqrt(np.where(open_, beta2, 0.0))
        log = np.where(open_, np.log((1 + beta) / np.where(open_, 1 - beta, 1.0)), 0.0)
    c2 = (z**2 + (1 - z) ** 2 + 4 * z * (1 - 3 * z) * r - 8 * z**2 * r**2) * log \
        + beta * (-1 + 8 * z * (1 - z) - 4 * z * (1 - z) * r)
    cl = 4 * z * (1 - z) * beta - 8 * z**2 * r * log
    return np.where(open_, c2, 0.0), np.where(open_, cl, 0.0)


def gluon(pdf, xi, mu2):
    """xi g(xi, mu2) for arrays."""
    return np.array([pdf.xfxQ2(21, float(a), float(b)) for a, b in zip(xi.ravel(), mu2.ravel())]).reshape(xi.shape)


def charm_structure_functions(pdf, x, q2, mc, scale_factor, n_inner):
    """F2c and FLc of boson-gluon fusion for 1d arrays x, Q2."""
    r = mc**2 / q2
    mu2 = q2 + scale_factor * mc**2
    alpha_s = np.array([pdf.alphasQ2(float(m)) for m in mu2])
    nodes, weights = np.polynomial.legendre.leggauss(n_inner)
    lower = np.log((1 + 4 * r) * x)                      # ln xi from ln(a x) to 0
    ln_xi = 0.5 * lower[:, None] * (1 - nodes[None, :])
    jacobian = -0.5 * lower[:, None] * weights[None, :]
    xi = np.exp(ln_xi)
    z = x[:, None] / xi
    c2, cl = coefficients(z, r[:, None] * np.ones_like(z))
    g = gluon(pdf, xi, mu2[:, None] * np.ones_like(xi))
    prefactor = E_CHARM**2 * alpha_s / (2 * math.pi)
    return prefactor * (jacobian * z * g * c2).sum(axis=1), prefactor * (jacobian * z * g * cl).sum(axis=1)


def cells(args, n, q2_range, y_range, w2_min):
    """Cell centres of an n x n grid in (ln Q2, ln y), as dis_reference.grid."""
    edges_q2 = np.linspace(math.log(q2_range[0]), math.log(q2_range[1]), n + 1)
    edges_y = np.linspace(math.log(y_range[0]), math.log(y_range[1]), n + 1)
    ln_q2, ln_y = np.meshgrid(0.5 * (edges_q2[1:] + edges_q2[:-1]), 0.5 * (edges_y[1:] + edges_y[:-1]), indexing="ij")
    q2, y = np.exp(ln_q2), np.exp(ln_y)
    x = q2 / (y * args.s_minus)
    w2 = nc.M_PROTON**2 + q2 * (1 - x) / x
    cell = (edges_q2[1] - edges_q2[0]) * (edges_y[1] - edges_y[0])
    return {"q2": q2, "y": y, "x": x, "w2": w2, "inside": (x < 1) & (w2 > w2_min), "cell": cell}


def bgf(args, pdf, n, n_inner, q2_range=None, y_range=None, w2_min=None):
    """Boson-gluon fusion: the grid with the cross section per cell (nb); by default in the fiducial range."""
    c = cells(args, n, q2_range or args.q2, y_range or args.y, args.w2 if w2_min is None else w2_min)
    q2, y, x = c["q2"], c["y"], c["x"]
    # partonic threshold: W^2 - M^2 = Q^2 (1 - x) / x > 4 m_c^2
    inside = c["inside"] & (q2 * (1 - x) / x > 4 * args.mc**2) & ((1 + 4 * args.mc**2 / q2) * x > pdf.xMin)
    f2, fl = np.zeros_like(x), np.zeros_like(x)
    f2[inside], fl[inside] = charm_structure_functions(pdf, x[inside], q2[inside], args.mc, args.scale_factor, n_inner)
    alpha = nc.alpha_running(q2) if args.alpha == "running" else nc.ALPHA
    # d sigma / dx dQ2 times the Jacobian x Q2 of (x, Q2) -> (ln Q2, ln y)
    density = 2 * math.pi * alpha**2 / q2 * ((1 + (1 - y) ** 2) * f2 - y**2 * fl) * nc.GEV2_NB
    c["sigma"] = np.where(inside, density * c["cell"], 0.0)
    c["sigma_fl"] = np.where(inside, 2 * math.pi * alpha**2 / q2 * (-y**2 * fl) * nc.GEV2_NB * c["cell"], 0.0)
    return c


def bgf_result(args, pdf, binning, **ranges):
    """The entry of the output for one PDF set and range: cross section, convergence, histograms."""
    fine = bgf(args, pdf, args.points, args.inner_points, **ranges)
    coarse = bgf(args, pdf, args.points // 2, args.inner_points // 2, **ranges)
    sigma, sigma_coarse = float(fine["sigma"].sum()), float(coarse["sigma"].sum())
    info = pdf.set()
    return {
        "pdf": info.name, "pdf_lhapdf_id": pdf.lhapdfID, "pdf_flavours": int(info.get_entry("NumFlavors")),
        "alpha_s_mz": pdf.alphasQ(nc.M_Z), "alpha_s_at_q2_10": pdf.alphasQ2(10.0 + args.scale_factor * args.mc**2),
        "cross_section_nb": sigma, "cross_section_error_nb": abs(sigma - sigma_coarse) / 3,
        "convergence": abs(sigma - sigma_coarse) / sigma, "fl_part": float(fine["sigma_fl"].sum()) / sigma,
        "histograms": nc.histograms(fine, binning),
    }


def zm(args, n, photon_only=False):
    """Charm from the proton in the quark-parton model: the grid with the cross section per cell (nb)."""
    c = cells(args, n, args.q2, args.y, args.w2)
    q2, y, x = c["q2"], c["y"], c["x"]
    pdf = args.pdf_zm_object
    inside = c["inside"] & (x > pdf.xMin) & (q2 > pdf.q2Min)
    alpha = nc.alpha_running(q2) if args.alpha == "running" else nc.ALPHA
    a, b = nc.couplings(q2[inside], photon_only, alpha[inside] if args.alpha == "running" else nc.ALPHA)
    quark, antiquark = (np.array([pdf.xfxQ2(pid, float(u), float(v)) for u, v in zip(x[inside], q2[inside])]) for pid in (4, -4))
    f2, xf3 = np.zeros_like(x), np.zeros_like(x)
    f2[inside], xf3[inside] = a[4] * (quark + antiquark), b[4] * (quark - antiquark)
    density = 2 * math.pi * alpha**2 / q2 * ((1 + (1 - y) ** 2) * f2 + (1 - (1 - y) ** 2) * xf3) * nc.GEV2_NB
    c["sigma"] = np.where(inside, density * c["cell"], 0.0)
    return c


def check_apfel():
    """The dependence of C2 and CL on z and m_c^2 / Q^2 against APFEL++'s order-alpha_s massive gluon
    coefficient functions. APFEL++ expands in alpha_s / (4 pi) and convolutes in z / eta,
    eta = Q^2 / (Q^2 + 4 m^2), with a factor eta in the function: Cm21gNC(eta).Regular(z / eta) is
    2 eta C2(z). The normalisation of the docstring's formula is fixed by its massless limit."""
    import apfelpy
    worst = 0.0
    for q2_over_m2 in (0.5, 4.0, 40.0, 400.0):
        r = 1 / q2_over_m2
        eta = 1 / (1 + 4 * r)
        for fraction in (0.05, 0.3, 0.6, 0.9, 0.99):
            z = fraction * eta
            c2, cl = coefficients(np.array([z]), np.array([r]))
            theirs2 = apfelpy.Cm21gNC(eta).Regular(fraction) / (2 * eta)
            theirsl = apfelpy.CmL1gNC(eta).Regular(fraction) / (2 * eta)
            print(f"Q2/m2 = {q2_over_m2:6g}  z = {z:.5f}  C2 {c2[0]:+.6e}  APFEL++ {theirs2:+.6e}   "
                  f"CL {cl[0]:+.6e}  APFEL++ {theirsl:+.6e}")
            worst = max(worst, abs(c2[0] / theirs2 - 1), abs(cl[0] / theirsl - 1))
    print(f"largest relative difference {worst:.1e}")
    return worst


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--check-apfel", action="store_true", help="only compare C2, CL with APFEL++ and exit")
    parser.add_argument("--ebeam", type=float, help="electron beam energy [GeV]")
    parser.add_argument("--hbeam", type=float, help="proton beam energy [GeV]")
    parser.add_argument("--pdf", help="LHAPDF set (member 0) of the gluon and alpha_s of bgf")
    parser.add_argument("--pdf-zm", help="LHAPDF set (member 0) of the charm distribution of zm")
    parser.add_argument("--mc", type=float, default=1.51, help="charm mass [GeV]")
    parser.add_argument("--scale-factor", type=float, default=4.0, help="mu^2 = Q^2 + this * m_c^2")
    parser.add_argument("--q2", type=float, nargs=2, metavar=("MIN", "MAX"), help="[GeV^2]")
    parser.add_argument("--y", type=float, nargs=2, metavar=("MIN", "MAX"))
    parser.add_argument("--w2", type=float, default=0.0, help="lower limit of W^2 [GeV^2]")
    parser.add_argument("--generated-q2", type=float, help="lower limit of Q^2 of bgf_generated [GeV^2]")
    parser.add_argument("--alpha", choices=("fixed", "running"), default="fixed")
    parser.add_argument("--points", type=int, default=400, help="grid points per dimension")
    parser.add_argument("--inner-points", type=int, default=48, help="Gauss-Legendre points of the convolution")
    parser.add_argument("--binning", help="binning.json of the Rivet analysis MC_EIC_DIS")
    parser.add_argument("--output")
    args = parser.parse_args()
    if args.check_apfel:
        return 0 if check_apfel() < 1e-9 else 1

    import lhapdf
    lhapdf.setVerbosity(0)
    args.pdf_object = lhapdf.mkPDF(args.pdf, 0)
    args.pdf_zm_object = lhapdf.mkPDF(args.pdf_zm, 0)
    binning = json.loads(Path(args.binning).read_text(encoding="utf-8"))

    args.s_minus = 2 * (args.ebeam * args.hbeam + math.sqrt(args.ebeam**2 - nc.M_ELECTRON**2)
                        * math.sqrt(args.hbeam**2 - nc.M_PROTON**2)) + nc.M_ELECTRON**2     # s - M^2
    start = time.time()
    result = {"generator": "reference", "mc": args.mc, "scale": f"Q2 + {args.scale_factor:g} mc2", "alpha_mode": args.alpha,
              "points": args.points, "inner_points": args.inner_points}
    result["bgf"] = bgf_result(args, args.pdf_object, binning)
    # the same with the gluon and alpha_s of the set of zm
    result["bgf_zm_set"] = bgf_result(args, args.pdf_zm_object, binning)
    # the range a generator integrates when it only has a lower limit on Q2: no limit on W, y down to
    # the threshold x = Q2 / (Q2 + 4 mc2)
    q2_low = args.generated_q2
    result["bgf_generated"] = bgf_result(args, args.pdf_object, binning, q2_range=(q2_low, args.s_minus),
                                         y_range=((q2_low + 4 * args.mc**2) / args.s_minus, 1.0), w2_min=0.0)
    result["bgf_generated"]["q2_min"] = q2_low
    fine, coarse = zm(args, args.points), zm(args, args.points // 2)
    sigma, sigma_coarse = float(fine["sigma"].sum()), float(coarse["sigma"].sum())
    result["zm"] = {
        "pdf": args.pdf_zm, "pdf_lhapdf_id": args.pdf_zm_object.lhapdfID,
        "pdf_flavours": int(args.pdf_zm_object.set().get_entry("NumFlavors")),
        "cross_section_nb": sigma, "cross_section_error_nb": abs(sigma - sigma_coarse) / 3,
        "convergence": abs(sigma - sigma_coarse) / sigma,
        "z_exchange": sigma_coarse / float(zm(args, args.points // 2, photon_only=True)["sigma"].sum()) - 1,
        "histograms": nc.histograms(fine, binning),
    }
    result["integration_s"] = time.time() - start
    Path(args.output).write_text(json.dumps(result, indent=1), encoding="utf-8")
    for name in ("bgf", "bgf_zm_set", "bgf_generated", "zm"):
        print(f"{name}: {result[name]['cross_section_nb']:.6g} nb, {result[name]['pdf']} "
              f"(convergence {result[name]['convergence']:.1e})")
    print(f"{result['integration_s']:.0f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
