#!/usr/bin/env python3
"""Reference generator for Bethe-Heitler lepton pairs, e p -> e' p' l+ l-, in the equivalent-photon
approximation: the cross section EpIC's TCSGeneratorService calls BH, from an independent calculation.

  d sigma / (dy dQ2 dt dQ'2 dcos(theta) dphi) = flux(y, Q2) * d sigma(gamma p -> l- l+ p) / (dt dQ'2 dcos(theta) dphi)

- The photoproduction cross section is the squared sum of the two Bethe-Heitler diagrams, evaluated
  numerically from Dirac traces (no closed formula), for a real photon of energy nu = y E in the
  proton rest frame, with the lepton mass (or without, --massless), and with the proton's Dirac and
  Pauli form factors. The form factors are an input and are those of PARTONS (TCSProcessBDP01):
  G_E a dipole with 0.71 GeV2, G_M = 2.7928 G_E.
- flux is the equivalent-photon flux EpIC uses,
  alpha / (2 pi Q2) [(1 + (1-y)^2) / y - 2 (1-y) Q2min / (y Q2)], Q2min = m_e^2 y^2 / (1-y).
- theta, phi are the angles of the l- in the pair's rest frame, with the z axis opposite to the
  scattered proton and the x axis along the transverse momentum of the incoming proton (Berger, Diehl,
  Pire, Eur. Phys. J. C23 (2002) 675; in PARTONS: theta is the angle between the l+ and the scattered
  proton).

Points are drawn flat in ln|t|, ln Q'2, ln y, ln Q2, theta, phi; the integral is the mean weight, and
events are kept with probability weight / cap and have unit weight, except the 0.1 % of the points with
the largest weights, which are kept with weight / cap as event weight. Events are built with the photon's
virtuality Q2 and a uniform angle between the electron's scattering plane and the hadron plane.

--self-test compares the numerical cross section without lepton mass to the formula of Berger, Diehl
and Pire (their eq. 17, as PARTONS codes it) and checks gauge invariance; both go to --info.

  bh_pairs.py --ebeam 10 --hbeam 100 --lepton 13 --y 0.05 0.95 --q2 1e-6 0.1 --t 0.01 0.3 \
              --mll2 2.25 9 --theta 0.785 2.356 --events 50000 --seed 1 --output events.hepmc --info sample.json
"""
import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ALPHA = 1 / 137.035999084
M_PROTON = 0.93827208816
MASS = {11: 0.51099895e-3, 13: 0.1056583755, 15: 1.77686}
GEV2_TO_NB = 0.3893793721e6
MU_PROTON = 2.7928
DIPOLE = 0.71
CHUNK = 20000
CAP_QUANTILE = 0.999   # weights above this quantile are kept as event weights

# Dirac matrices (Dirac representation), index order of four-vectors here: (E, x, y, z)
_I2, _Z2 = np.eye(2), np.zeros((2, 2))
_PAULI = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]])]
GAMMA = np.array([np.block([[_I2, _Z2], [_Z2, -_I2]])] + [np.block([[_Z2, s], [-s, _Z2]]) for s in _PAULI])
METRIC = np.array([1.0, -1.0, -1.0, -1.0])
GAMMA_LOW = GAMMA * METRIC[:, None, None]
ONE = np.eye(4)


def dot(a, b):
    """Minkowski product of (..., 4) arrays ordered (E, x, y, z)."""
    return a[..., 0] * b[..., 0] - (a[..., 1:] * b[..., 1:]).sum(-1)


def slash(a):
    return np.einsum("nm,mab->nab", a, GAMMA_LOW)


def boost(p, beta):
    """p seen from a frame that moves with velocity beta (n, 3)."""
    b2 = (beta * beta).sum(-1)
    gamma = 1 / np.sqrt(1 - b2)
    bp = (beta * p[..., 1:]).sum(-1)
    factor = np.where(b2 > 0, (gamma - 1) * bp / np.where(b2 > 0, b2, 1), 0) - gamma * p[..., 0]
    out = np.empty_like(p)
    out[..., 0] = gamma * (p[..., 0] - bp)
    out[..., 1:] = p[..., 1:] + factor[..., None] * beta
    return out


def unit(v):
    return v / np.linalg.norm(v, axis=-1)[..., None]


def form_factors(t):
    """Dirac and Pauli form factors of the proton, as in PARTONS' TCSProcessBDP01."""
    g_e = 1 / (1 - t / DIPOLE) ** 2
    tau = -t / (4 * M_PROTON**2)
    return (1 + tau * MU_PROTON) / (1 + tau) * g_e, (MU_PROTON - 1) / (1 + tau) * g_e


def final_state(q, p, reference, t, mll2, theta, phi, phi_h, mass):
    """gamma(*)(q) p(p) -> p' l-(k) l+(k'), four-vectors (n, 4) in the frame of q and p.

    phi_h is the azimuth of the pair about q in the gamma p rest frame, counted from the transverse
    direction of `reference`. Returns (valid, p', k, k')."""
    total = q + p
    s = dot(total, total)
    q2 = -dot(q, q)
    m2 = dot(p, p)
    with np.errstate(invalid="ignore", divide="ignore"):
        sqrt_s = np.sqrt(s)
        e1 = (s - q2 - m2) / (2 * sqrt_s)
        p1 = np.sqrt(e1**2 + q2)
        e3 = (s + mll2 - m2) / (2 * sqrt_s)
        p3 = np.sqrt(e3**2 - mll2)
        cos_star = (t + q2 - mll2 + 2 * e1 * e3) / (2 * p1 * p3)
        valid = (s > (np.sqrt(mll2) + np.sqrt(m2)) ** 2) & (np.abs(cos_star) <= 1) & (mll2 > 4 * mass**2)
    cos_star = np.where(valid, cos_star, 0.0)
    p3 = np.where(valid, p3, 1.0)
    e3 = np.where(valid, e3, 2.0)
    beta_cm = total[..., 1:] / total[..., :1]
    q_cm = boost(q, beta_cm)
    ref_cm = boost(reference, beta_cm)
    axis = unit(q_cm[..., 1:])
    e_x = unit(ref_cm[..., 1:] - (ref_cm[..., 1:] * axis).sum(-1)[..., None] * axis)
    e_y = np.cross(axis, e_x)
    sin_star = np.sqrt(1 - cos_star**2)
    direction = (cos_star[..., None] * axis + (sin_star * np.cos(phi_h))[..., None] * e_x
                 + (sin_star * np.sin(phi_h))[..., None] * e_y)
    pair = np.concatenate([e3[..., None], p3[..., None] * direction], axis=-1)
    recoil = np.concatenate([(sqrt_s - e3)[..., None], -p3[..., None] * direction], axis=-1)
    pair = boost(pair, -beta_cm)
    recoil = boost(recoil, -beta_cm)
    # the pair's rest frame: z opposite to the scattered proton, x along the incoming proton's transverse part
    beta_pair = pair[..., 1:] / pair[..., :1]
    recoil_pair = boost(recoil, beta_pair)
    proton_pair = boost(p, beta_pair)
    z = -unit(recoil_pair[..., 1:])
    x = unit(proton_pair[..., 1:] - (proton_pair[..., 1:] * z).sum(-1)[..., None] * z)
    y = np.cross(z, x)
    energy = np.sqrt(mll2) / 2
    momentum = np.sqrt(np.maximum(energy**2 - mass**2, 0.0))
    k_dir = ((np.sin(theta) * np.cos(phi))[..., None] * x + (np.sin(theta) * np.sin(phi))[..., None] * y
             + np.cos(theta)[..., None] * z)
    k = np.concatenate([energy[..., None], momentum[..., None] * k_dir], axis=-1)
    k = boost(k, -beta_pair)
    return valid, recoil, k, pair - k


def matrix_element_squared(q, p, p_out, k, k_bar, mass, photon_sum=None):
    """|M|^2 of gamma p -> l-(k) l+(k_bar) p, averaged over the photon's and the proton's spins and
    summed over the final ones, in units of e^6.

    photon_sum: None for the sum over the photon's polarisations (-g), or 'q' for q q (which gauge
    invariance makes vanish)."""
    n = len(q)
    t = dot(p_out - p, p_out - p)
    f1, f2 = form_factors(t)
    k_s, kb_s, q_s = slash(k), slash(k_bar), slash(q)
    m_one = mass * ONE
    d1 = dot(k - q, k - q) - mass**2
    d2 = dot(q - k_bar, q - k_bar) - mass**2
    s1 = (k_s - q_s + m_one) / d1[:, None, None]
    s2 = (q_s - kb_s + m_one) / d2[:, None, None]
    if photon_sum == "q":
        vertices, weights = q_s[:, None], np.array([1.0])
    else:
        vertices, weights = np.broadcast_to(GAMMA, (n, 4, 4, 4)), -METRIC
    # ubar(k) O^{mu alpha} v(k_bar), O = eps^alpha S1 gamma^mu + gamma^mu S2 eps^alpha, and its Dirac conjugate
    o = (np.einsum("nxab,nbc,mcd->nmxad", vertices, s1, GAMMA)
         + np.einsum("mab,nbc,nxcd->nmxad", GAMMA, s2, vertices))
    o_bar = (np.einsum("mab,nbc,nxcd->nmxad", GAMMA, s1, vertices)
             + np.einsum("nxab,nbc,mcd->nmxad", vertices, s2, GAMMA))
    left = np.einsum("nab,nmxbc->nmxac", k_s + m_one, o)
    right = np.einsum("nab,nvxbc->nvxac", kb_s - m_one, o_bar)
    lepton = np.einsum("nmxab,nvxba,x->nmv", left, right, weights)
    # proton: Gamma^mu = (F1 + F2) gamma^mu - F2 (p + p')^mu / (2 M)
    total = p + p_out
    vertex = ((f1 + f2)[:, None, None, None] * GAMMA[None]
              - (f2 / (2 * M_PROTON))[:, None, None, None] * total[:, :, None, None] * ONE[None, None])
    po_s, p_s = slash(p_out) + M_PROTON * ONE, slash(p) + M_PROTON * ONE
    hadron = np.einsum("nab,nmbc,ncd,nvda->nmv", po_s, vertex, p_s, vertex)
    contracted = np.einsum("nmv,nmv,m,v->n", lepton, hadron, METRIC, METRIC)
    return contracted.real / (4 * t**2)


def photoproduction(nu, t, mll2, theta, phi, mass):
    """d sigma / (dt dQ'2 dcos(theta) dphi) of gamma p -> l- l+ p in nb / GeV4, photon energy nu in
    the proton rest frame; 0 where the kinematics does not exist."""
    n = len(nu)
    q = np.stack([nu, np.zeros(n), np.zeros(n), nu], axis=-1)
    p = np.zeros((n, 4))
    p[:, 0] = M_PROTON
    reference = np.tile(np.array([1.0, 1.0, 0.0, 0.0]), (n, 1))
    valid, p_out, k, k_bar = final_state(q, p, reference, t, mll2, theta, phi, np.zeros(n), mass)
    m2 = matrix_element_squared(q, p, p_out, k, k_bar, mass) * (4 * math.pi * ALPHA) ** 3
    s_m2 = 2 * M_PROTON * nu
    velocity = np.sqrt(np.maximum(1 - 4 * mass**2 / mll2, 0.0))
    sigma = m2 * velocity / (1024 * math.pi**4 * s_m2**2) * GEV2_TO_NB
    return np.where(valid, sigma, 0.0)


def bdp_formula(nu, t, mll2, theta, phi):
    """The same for massless leptons: eq. 17 of Berger, Diehl, Pire, as PARTONS codes it."""
    m2 = M_PROTON**2
    s = m2 + 2 * M_PROTON * nu
    r = np.sqrt((s - mll2 - m2) ** 2 - 4 * mll2 * m2)
    delta_t2 = (-t * t * s - m2 * mll2**2 + t * ((s + m2) * mll2 - (s - m2) ** 2)) / (s - m2) ** 2
    a = r * np.cos(theta)
    b = ((mll2 * (s - m2 - mll2) + t * (s + mll2 - m2)) * np.cos(theta) / r
         - 2 * (s - m2) * np.sqrt(mll2) * np.sqrt(delta_t2) * np.sin(theta) * np.cos(phi) / r)
    big_l = ((mll2 - t) ** 2 - b * b) / 4
    big_a = (s - m2) ** 2 * delta_t2 - t * a * (a + b) - m2 * b * b - t * (4 * m2 - t) * mll2
    big_b = (mll2 + t) ** 2 + b * b
    f1, f2 = form_factors(t)
    result = (f1 + f2) ** 2 * big_b / 2 - (f1**2 - t / (4 * m2) * f2**2) * big_a / t
    return result * ALPHA**3 / (4 * math.pi) / (-t * big_l) / (s - m2) ** 2 * GEV2_TO_NB


def flux(y, q2, electron_mass):
    q2_min = (y * electron_mass) ** 2 / (1 - y)
    return ALPHA / (2 * math.pi * q2) * ((1 + (1 - y) ** 2) / y - 2 * (1 - y) * q2_min / (y * q2))


def self_test(rng, args):
    """Largest |numerical / formula - 1| without lepton mass, and the largest gauge-violating
    |M|^2(q q) / |M|^2, at points of the requested range."""
    n = 2000
    nu = rng.uniform(args.y[0], args.y[1], n) * args.nu_beam
    t = -np.exp(rng.uniform(math.log(args.t[0]), math.log(args.t[1]), n))
    mll2 = np.exp(rng.uniform(math.log(args.mll2[0]), math.log(args.mll2[1]), n))
    theta = rng.uniform(args.theta[0], args.theta[1], n)
    phi = rng.uniform(args.phi[0], args.phi[1], n)
    numerical = photoproduction(nu, t, mll2, theta, phi, 0.0)
    keep = numerical > 0
    formula = bdp_formula(nu[keep], t[keep], mll2[keep], theta[keep], phi[keep])
    closure = float(np.abs(numerical[keep] / formula - 1).max())
    q = np.stack([nu, np.zeros(n), np.zeros(n), nu], axis=-1)[keep]
    p = np.zeros((keep.sum(), 4))
    p[:, 0] = M_PROTON
    reference = np.tile(np.array([1.0, 1.0, 0.0, 0.0]), (len(q), 1))
    mass = MASS[args.lepton]
    _, p_out, k, k_bar = final_state(q, p, reference, t[keep], mll2[keep], theta[keep], phi[keep],
                                     np.zeros(len(q)), mass)
    gauge = float(np.abs(matrix_element_squared(q, p, p_out, k, k_bar, mass, "q")
                         / matrix_element_squared(q, p, p_out, k, k_bar, mass)).max())
    return {"formula_points": int(keep.sum()), "formula_closure": closure, "gauge_violation": gauge}


def sample(rng, n, args, mass):
    """n points: (variables, weights in nb). Variables are y, Q2, t, Q'2, theta, phi."""
    ranges = [(math.log(args.y[0]), math.log(args.y[1])), (math.log(args.q2[0]), math.log(args.q2[1])),
              (math.log(args.t[0]), math.log(args.t[1])), (math.log(args.mll2[0]), math.log(args.mll2[1])),
              tuple(args.theta), tuple(args.phi)]
    volume = math.prod(high - low for low, high in ranges)
    u = np.stack([rng.uniform(low, high, n) for low, high in ranges], axis=-1)
    y, q2, t, mll2 = np.exp(u[:, 0]), np.exp(u[:, 1]), -np.exp(u[:, 2]), np.exp(u[:, 3])
    theta, phi = u[:, 4], u[:, 5]
    weights = np.zeros(n)
    allowed = q2 > (y * MASS[11]) ** 2 / (1 - y)
    for start in range(0, n, CHUNK):
        part = slice(start, start + CHUNK)
        sigma = photoproduction(y[part] * args.nu_beam, t[part], mll2[part], theta[part], phi[part], mass)
        weights[part] = (flux(y[part], q2[part], MASS[11]) * sigma * np.sin(theta[part])
                         * (-t[part]) * mll2[part] * y[part] * q2[part] * volume)
    weights[~allowed] = 0.0
    return np.stack([y, q2, t, mll2, theta, phi], axis=-1), weights


def events(rng, variables, args):
    """Four-vectors (px, py, pz, E) in the laboratory of e, p, e', p', l-, l+ for the points, and the
    mask of those that exist with the photon's virtuality."""
    n = len(variables)
    y, q2, t, mll2, theta, phi = variables.T
    electron_mass = MASS[11]
    beam = np.zeros((n, 4))
    beam[:, 0], beam[:, 3] = args.ebeam, -math.sqrt(args.ebeam**2 - electron_mass**2)
    proton = np.zeros((n, 4))
    proton[:, 0], proton[:, 3] = args.hbeam, math.sqrt(args.hbeam**2 - M_PROTON**2)
    # the scattered electron in the laboratory, where the beams are collinear: its energy and
    # longitudinal momentum from p.k' = (1 - y) p.k and k.k' = Q2 / 2 + m^2 (no large boost, which
    # would cost the precision of Q2 down to 1e-6 GeV2)
    proton_dot = (1 - y) * dot(proton, beam)
    beam_dot = q2 / 2 + electron_mass**2
    determinant = proton[:, 0] * beam[:, 3] - proton[:, 3] * beam[:, 0]
    energy = (proton_dot * beam[:, 3] - beam_dot * proton[:, 3]) / determinant
    longitudinal = (proton_dot * beam[:, 0] - beam_dot * proton[:, 0]) / determinant
    transverse2 = energy**2 - longitudinal**2 - electron_mass**2
    valid = transverse2 >= 0
    transverse = np.sqrt(np.maximum(transverse2, 0.0))
    azimuth = rng.uniform(0, 2 * math.pi, n)
    scattered = np.stack([energy, transverse * np.cos(azimuth), transverse * np.sin(azimuth), longitudinal], axis=-1)
    exists, recoil, k, k_bar = final_state(beam - scattered, proton, beam, t, mll2, theta, phi,
                                           rng.uniform(0, 2 * math.pi, n), MASS[args.lepton])
    valid &= exists
    return valid, [np.concatenate([v[:, 1:], v[:, :1]], axis=-1) for v in (beam, proton, scattered, recoil, k, k_bar)]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--ebeam", type=float, required=True, help="electron beam energy [GeV]")
    parser.add_argument("--hbeam", type=float, required=True, help="proton beam energy [GeV]")
    parser.add_argument("--lepton", type=int, default=11, choices=sorted(MASS), help="PDG code of the pair's l-")
    parser.add_argument("--massless", action="store_true", help="cross section without the pair's lepton mass")
    parser.add_argument("--y", type=float, nargs=2, required=True)
    parser.add_argument("--q2", type=float, nargs=2, required=True, help="photon virtuality [GeV2]")
    parser.add_argument("--t", type=float, nargs=2, required=True, help="|t| [GeV2]")
    parser.add_argument("--mll2", type=float, nargs=2, required=True, help="squared pair mass Q'2 [GeV2]")
    parser.add_argument("--theta", type=float, nargs=2, required=True)
    parser.add_argument("--phi", type=float, nargs=2, default=[0.0, 2 * math.pi])
    parser.add_argument("--events", type=int, default=50000)
    parser.add_argument("--points", type=int, default=200000, help="points per round of sampling")
    parser.add_argument("--max-points", type=int, default=20000000)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--output", help="HepMC3 file to write")
    parser.add_argument("--info", required=True, help="JSON to write: cross section [nb] and event counts")
    args = parser.parse_args()

    start = time.time()
    rng = np.random.default_rng(args.seed)
    proton_momentum = math.sqrt(args.hbeam**2 - M_PROTON**2)
    electron_momentum = math.sqrt(args.ebeam**2 - MASS[11] ** 2)
    # electron energy in the proton rest frame
    args.nu_beam = (args.ebeam * args.hbeam + electron_momentum * proton_momentum) / M_PROTON
    mass = 0.0 if args.massless else MASS[args.lepton]
    info = {"generator": "reference", "lepton": args.lepton, "lepton_mass_in_cross_section": mass}
    if args.self_test:
        info.update(self_test(rng, args))
        print(f"self test: formula closure {info['formula_closure']:.2e}, gauge {info['gauge_violation']:.2e}")

    # partial unweighting: a point is kept with probability min(1, weight / cap) and its event gets the
    # weight max(1, weight / cap), so the rare largest weights do not set the efficiency
    variables, weights = sample(rng, args.points, args, mass)
    while True:
        cap = float(np.quantile(weights, CAP_QUANTILE))
        if np.minimum(weights, cap).sum() / cap >= 1.15 * args.events or len(weights) >= args.max_points:
            break
        more_variables, more_weights = sample(rng, args.points, args, mass)
        variables, weights = np.concatenate([variables, more_variables]), np.concatenate([weights, more_weights])
    n = len(weights)
    sigma = float(weights.mean())
    error = float(weights.std(ddof=1) / math.sqrt(n))
    keep = rng.uniform(0, cap, n) < weights
    event_weights = np.maximum(1.0, weights[keep] / cap)
    valid, particles = events(rng, variables[keep], args)
    info.update({"cross_section_nb": sigma, "cross_section_error_nb": error, "points": n,
                 "unweighting_efficiency": float(np.minimum(weights, cap).mean() / cap),
                 "largest_event_weight": float(event_weights.max()),
                 "events": int(min(valid.sum(), args.events)), "events_skipped": int((~valid).sum()),
                 "generation_s": None})

    if args.output:
        import pyhepmc
        pids = [11, 2212, 11, 2212, args.lepton, -args.lepton]
        masses = [MASS[11], M_PROTON, MASS[11], M_PROTON, MASS[args.lepton], MASS[args.lepton]]
        written = 0
        with pyhepmc.open(args.output, "w") as output:
            for index in np.nonzero(valid)[0][: args.events]:
                event = pyhepmc.GenEvent(pyhepmc.Units.GEV, pyhepmc.Units.MM)
                event.event_number = written
                vertex = pyhepmc.GenVertex()
                for position, (pid, particle_mass) in enumerate(zip(pids, masses)):
                    particle = pyhepmc.GenParticle(tuple(particles[position][index]), pid, 4 if position < 2 else 1)
                    particle.generated_mass = particle_mass
                    (vertex.add_particle_in if position < 2 else vertex.add_particle_out)(particle)
                event.add_vertex(vertex)
                event.weights = [float(event_weights[index])]
                cross_section = pyhepmc.GenCrossSection()
                cross_section.set_cross_section(sigma * 1000, error * 1000)
                event.cross_section = cross_section
                output.write(event)
                written += 1
        info["events"] = written
    info["generation_s"] = time.time() - start
    Path(args.info).write_text(json.dumps(info, indent=1) + "\n")
    print(f"{info['events']} events from {n} points (efficiency {info['unweighting_efficiency']:.3f}), "
          f"{sigma:.6g} +- {error:.3g} nb")
    if info["events"] < args.events:
        sys.exit(f"only {info['events']} of {args.events} events after {n} points")


if __name__ == "__main__":
    main()
