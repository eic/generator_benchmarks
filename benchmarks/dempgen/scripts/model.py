"""Reference calculation of the cross section DEMPgen's EIC module generates for e p -> e' pi+ n.

Shared with DEMPgen: only its parametrization of the virtual-photon cross section,
dsigma_T/dt and dsigma_L/dt on a grid of (W, Q2), parsed here from the generator's source file
src/eic_evgen/PiPlus_sig_Param.cc. Everything else (photon flux, epsilon, Jacobians, phase space)
is written here from the invariant form of the electroproduction cross section,

  d4sigma / (dQ2 dW2 dt dphi) = alpha (W2 - M2) / (16 pi^2 M^2 E^2 Q2 (1 - eps)) * (dsigma_T/dt + eps dsigma_L/dt),

with E = (s - M^2) / 2M the electron energy in the proton rest frame (Hand convention for the flux;
dsigma/dt integrated over the azimuth phi of the meson, as DEMPgen has it).

Units: GeV, microbarn.
"""
import math
import re

import numpy as np

ALPHA = 1 / 137.036               # DEMPgen's value
ME = 0.51099895e-3
MP = 0.93827208816                # DEMPgen: fProton_Mass
MN = 0.9395654205                 # DEMPgen: fNeutron_Mass
MPI = 0.13957018                  # DEMPgen: ParticleMass(PiPlus)

_NUMBER = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
_LINE = re.compile(
    rf"fw\s*>=\s*({_NUMBER})\s*\)\s*&&\s*\(\s*fw\s*<\s*({_NUMBER})\s*\)\s*\)\s*\{{\s*"
    rf"if\s*\(\s*\(\s*fqsq\s*>=\s*({_NUMBER})\s*\)\s*&&\s*\(\s*fqsq\s*<\s*({_NUMBER})\s*\)\s*\)\s*\{{(.*?)\}}")
_PAR = re.compile(rf"par(\d)\s*=\s*({_NUMBER})")


# ---------------------------------------------------------------------------------------------------
# Landau density as ROOT's TMath::Landau(x, mpv, sigma) = phi((x - mpv) / sigma), which DEMPgen evaluates
# through TF1 "landau": phi(l) = 1/(2 pi i) int exp(s ln s + l s) ds, integrated here along the line
# Re(s) = exp(-l - 1) through the saddle point, where the integrand does not oscillate.

def _landau_phi(lam):
    lam = np.atleast_1d(np.asarray(lam, dtype=float))
    out = np.zeros_like(lam)
    low = (lam > -4.5) & (lam < 2.0)    # below -4.5, phi < exp(-exp(3.5)) ~ 4e-15
    saddle = np.exp(-lam[low] - 1)
    y = np.sinh(np.linspace(0.0, 7.0, 6001))            # 0 ... 548, dense near the saddle
    s = saddle[:, None] + 1j * (y[None, :] * np.maximum(1.0, np.sqrt(saddle))[:, None])
    integrand = np.exp(s * np.log(s) + lam[low][:, None] * s).real
    out[low] = np.sum(0.5 * (integrand[:, 1:] + integrand[:, :-1]) * np.diff(s.imag, axis=1), axis=1) / math.pi
    # lam >= 2: the real form 1/pi int_0^inf exp(-u ln u - lam u) sin(pi u) du converges quickly
    high = lam >= 2.0
    u = np.linspace(0.0, 50.0, 20001)[None, 1:] / lam[high][:, None]
    integrand = np.exp(-u * np.log(u) - lam[high][:, None] * u) * np.sin(math.pi * u)
    out[high] = np.sum(integrand, axis=1) * (u[:, 1] - u[:, 0]) / math.pi
    return out


_LANDAU = None


def landau(x, mpv, sigma):
    """TMath::Landau(x, mpv, sigma): not normalized by sigma."""
    global _LANDAU
    if _LANDAU is None:
        grid = np.concatenate([np.linspace(-4.5, 30.0, 6901), np.geomspace(30.0, 1e4, 2000)[1:]])
        _LANDAU = (grid, _landau_phi(grid))
    lam = (np.asarray(x, dtype=float) - mpv) / np.where(np.asarray(sigma) == 0, 1.0, sigma)
    return np.interp(lam, *_LANDAU, left=0.0, right=0.0)


# ---------------------------------------------------------------------------------------------------

class PiPlusModel:
    """dsigma_L/dt and dsigma_T/dt [ub/GeV2] of DEMPgen's pi+ module, as functions of (-t, W, Q2)."""

    def __init__(self, source):
        text = open(source).read()
        split = text.index("void PiPlus_sigmaT_Param")
        self.L = self._table(text[:split], 7)
        self.T = self._table(text[split:], 5)

    @staticmethod
    def _table(text, npar):
        rows = []
        for match in _LINE.finditer(text):
            pars = [0.0] * npar
            for index, value in _PAR.findall(match.group(5)):
                pars[int(index)] = float(value)
            rows.append([float(match.group(i)) for i in (1, 2, 3, 4)] + pars)
        rows = np.array(rows)
        w_edges = np.unique(rows[:, :2])
        q_edges = np.unique(rows[:, 2:4])
        table = np.zeros((len(w_edges) - 1, len(q_edges) - 1, npar))
        filled = np.zeros(table.shape[:2], dtype=bool)
        iw = np.searchsorted(w_edges, rows[:, 0])
        iq = np.searchsorted(q_edges, rows[:, 2])
        # the generator evaluates every line in turn: a later line for the same bin overrides
        for a, b, row in zip(iw, iq, rows):
            if not (math.isclose(w_edges[a + 1], row[1]) and math.isclose(q_edges[b + 1], row[3])):
                raise ValueError(f"parameter bins are not a regular grid at W={row[0]}, Q2={row[2]}")
            table[a, b] = row[4:]
            filled[a, b] = True
        return {"w": w_edges, "q2": q_edges, "par": table, "filled": filled}

    @staticmethod
    def _lookup(table, w, q2):
        iw = np.searchsorted(table["w"], w, side="right") - 1
        iq = np.searchsorted(table["q2"], q2, side="right") - 1
        inside = (iw >= 0) & (iw < len(table["w"]) - 1) & (iq >= 0) & (iq < len(table["q2"]) - 1)
        par = np.zeros(np.shape(w) + (table["par"].shape[-1],))
        par[inside] = table["par"][iw[inside], iq[inside]]
        return par

    def sigma_L(self, t, w, q2):
        t, w, q2 = (np.asarray(v, dtype=float) for v in (t, w, q2))
        p = self._lookup(self.L, w, q2)
        out = np.zeros_like(t)
        low = (t > 0) & (t < 0.15) & (p[..., 0] != 0) & (p[..., 1] != 0) & (p[..., 2] != 0)
        out[low] = p[low, 0] * landau(t[low], p[low, 1], p[low, 2])
        mid = (t > 0.15) & (t < 0.5) & (p[..., 3] != 0) & (p[..., 4] != 0)
        out[mid] = np.exp(p[mid, 3] + p[mid, 4] * t[mid])
        high = (t > 0.5) & (t < 1.3) & (p[..., 5] != 0) & (p[..., 6] != 0)
        out[high] = np.exp(p[high, 5] + p[high, 6] * t[high])
        return out

    def sigma_T(self, t, w, q2):
        t, w, q2 = (np.asarray(v, dtype=float) for v in (t, w, q2))
        p = self._lookup(self.T, w, q2)
        out = np.zeros_like(t)
        low = (t > 0) & (t < 0.2) & (p[..., 0] != 0) & (p[..., 1] != 0) & (p[..., 2] != 0)
        out[low] = p[low, 0] + p[low, 1] * t[low] + p[low, 2] * t[low] ** 2
        high = (t > 0.2) & (t < 1.3) & (p[..., 3] != 0) & (p[..., 4] != 0)
        out[high] = np.exp(p[high, 3] + p[high, 4] * t[high])
        return out

    def sigma(self, t, w, q2, eps):
        """dsigma/dt = dsigma_T/dt + eps dsigma_L/dt [ub/GeV2]."""
        return self.sigma_T(t, w, q2) + eps * self.sigma_L(t, w, q2)


# ---------------------------------------------------------------------------------------------------
# four-vectors: arrays (..., 4) = (px, py, pz, E)

def dot(a, b):
    return a[..., 3] * b[..., 3] - np.sum(a[..., :3] * b[..., :3], axis=-1)


def mag3(a):
    return np.sqrt(np.sum(a[..., :3] ** 2, axis=-1))


def boost(p, frame):
    """p in the rest frame of the four-vector `frame`."""
    mass = np.sqrt(dot(frame, frame))
    energy = dot(p, frame) / mass
    factor = (p[..., 3] + energy) / (frame[..., 3] + mass)
    out = np.empty(np.broadcast(p, frame).shape)
    out[..., :3] = p[..., :3] - factor[..., None] * frame[..., :3]
    out[..., 3] = energy
    return out


def epsilon(q2, w2, s, mass=MP):
    """Virtual-photon polarization from invariants (massless electron):
    eps = (1 - y - gamma2 y2 / 4) / (1 - y + y2 / 2 + gamma2 y2 / 4), gamma2 = 4 M2 x2 / Q2."""
    y = (w2 - mass ** 2 + q2) / (s - mass ** 2)
    g2y2 = 4 * mass ** 2 * q2 / (s - mass ** 2) ** 2       # gamma2 y2 = Q2 / E2
    return (1 - y - g2y2 / 4) / (1 - y + y ** 2 / 2 + g2y2 / 4)


def invariant_flux(q2, w2, s, mass=MP):
    """Gamma with d2sigma/(dQ2 dW2) = Gamma * sigma_v, integrated over the electron azimuth:
    alpha K / (4 pi M E^2 Q2 (1 - eps)), K = (W2 - M2) / 2M, E = (s - M2) / 2M."""
    energy = (s - mass ** 2) / (2 * mass)
    return ALPHA * (w2 - mass ** 2) / (2 * mass) / (4 * math.pi * mass * energy ** 2 * q2
                                                    * (1 - epsilon(q2, w2, s, mass)))


def kinematics(beam_e, beam_h, e, meson):
    """Q2, W, -t, x, y, eps of events, from the four-vectors alone."""
    q = beam_e - e
    q2 = -dot(q, q)
    w2 = dot(beam_h + q, beam_h + q)
    s = dot(beam_e + beam_h, beam_e + beam_h)
    mass2 = dot(beam_h, beam_h)
    diff = q - meson
    return {"q2": q2, "w2": w2, "w": np.sqrt(np.maximum(w2, 0)), "t": -dot(diff, diff), "s": s,
            "x": q2 / (2 * dot(beam_h, q)), "y": dot(beam_h, q) / dot(beam_h, beam_e),
            "eps": epsilon(q2, w2, s, np.sqrt(mass2))}


def cm_momenta(q2, w2, m_meson, m_recoil, mass=MP):
    """Momenta of the photon and of the meson in the gamma* p centre-of-mass frame."""
    w = np.sqrt(w2)
    q_cm = np.sqrt(((w2 - mass ** 2 - q2) / (2 * w)) ** 2 + q2)     # nu*^2 + Q2, nu* = (W2 - M2 - Q2) / 2W
    e_meson = (w2 + m_meson ** 2 - m_recoil ** 2) / (2 * w)
    return q_cm, np.sqrt(np.maximum(e_meson ** 2 - m_meson ** 2, 0))


def five_fold(model, beam_e, beam_h, e, meson, m_meson=MPI, m_recoil=MN):
    """d5sigma / (dE' dOmega_e dOmega_meson) [ub / (GeV sr2)] in the frame the four-vectors are given in:
    the cross section DEMPgen samples, whose event weight is this times
    (phase-space volume) x luminosity / (events tried).

      d5sigma = Gamma_frame * dsigma/dOmega* * dOmega*/dOmega_meson
      Gamma_frame = alpha / (2 pi^2) * E'_frame / E_rest * K / (Q2 (1 - eps))     (d3k'/E' is invariant)
      dsigma/dOmega* = q* p* / pi * dsigma/dt                                     (dt = 2 q* p* dcos(theta*))
      dOmega*/dOmega = p^2 / (gamma p* (p - beta E cos(theta)))                   (theta: to the boost)
    """
    kin = kinematics(beam_e, beam_h, e, meson)
    mass = np.sqrt(dot(beam_h, beam_h))
    e_rest = dot(beam_e, beam_h) / mass
    hand = (kin["w2"] - mass ** 2) / (2 * mass)
    flux = ALPHA / (2 * math.pi ** 2) * e[..., 3] / e_rest * hand / (kin["q2"] * (1 - kin["eps"]))
    q_cm, p_cm = cm_momenta(kin["q2"], kin["w2"], m_meson, m_recoil, mass)
    total = beam_h + beam_e - e                       # gamma* p system
    gamma = total[..., 3] / kin["w"]
    beta = mag3(total) / total[..., 3]
    p = mag3(meson)
    cos_theta = np.sum(meson[..., :3] * total[..., :3], axis=-1) / (p * mag3(total))
    jacobian = p ** 2 / (gamma * p_cm * np.abs(p - beta * meson[..., 3] * cos_theta))
    sigma = model.sigma(kin["t"], kin["w"], kin["q2"], kin["eps"])
    parts = {"flux": flux, "cm": q_cm * p_cm / math.pi, "jacobian": jacobian, "sigma": sigma, **kin}
    return flux * q_cm * p_cm / math.pi * jacobian * sigma, parts


# ---------------------------------------------------------------------------------------------------
# Two independent Monte Carlo integrations of the reference cross section

def boost_back(p, frame):
    """Inverse of boost(): p given in the rest frame of `frame`, returned in the frame of its components."""
    mass = np.sqrt(dot(frame, frame))
    along = np.sum(p[..., :3] * frame[..., :3], axis=-1)
    out = np.empty(np.broadcast(p, frame).shape)
    out[..., 3] = (frame[..., 3] * p[..., 3] + along) / mass
    out[..., :3] = p[..., :3] + frame[..., :3] * (along / (mass * (frame[..., 3] + mass)) + p[..., 3] / mass)[..., None]
    return out


def beams(ebeam, hbeam, mass=MP):
    """Head-on beams as DEMPgen writes them: electron (energy ebeam) along -z, hadron (momentum hbeam) along +z."""
    beam_e = np.array([0.0, 0.0, -math.sqrt(ebeam ** 2 - ME ** 2), ebeam])
    beam_h = np.array([0.0, 0.0, hbeam, math.sqrt(hbeam ** 2 + mass ** 2)])
    return beam_e, beam_h


def polar(p):
    """Polar angle [deg] to +z."""
    return np.degrees(np.arccos(np.clip(p[..., 2] / mag3(p), -1, 1)))


def sample_invariant(model, ebeam, hbeam, n, rng, q2_range, w_range, t_max, m_meson=MPI, m_recoil=MN):
    """Events uniform in (ln Q2, W, -t, both azimuths), weighted with the invariant form of the cross
    section [ub]: the sum of the weights of the events passing a selection is its cross section.
    Electron mass neglected (Q2 >> m2). Returns four-vectors in the collider frame and the weights."""
    beam_h = beams(ebeam, hbeam)[1]
    beam_e = np.array([0.0, 0.0, -ebeam, ebeam])
    s = dot(beam_e + beam_h, beam_e + beam_h)
    q2 = np.exp(rng.uniform(math.log(q2_range[0]), math.log(q2_range[1]), n))
    w = rng.uniform(w_range[0], w_range[1], n)
    t = rng.uniform(0.0, t_max, n)
    phi_e, phi = rng.uniform(0, 2 * math.pi, n), rng.uniform(0, 2 * math.pi, n)
    volume = math.log(q2_range[1] / q2_range[0]) * (w_range[1] - w_range[0]) * t_max
    w2 = w ** 2
    # proton rest frame, electron along -z
    energy = (s - MP ** 2) / (2 * MP)
    nu = (w2 - MP ** 2 + q2) / (2 * MP)
    e_out = energy - nu
    physical = e_out > 0
    cos_e = 1 - q2 / (2 * energy * np.where(physical, e_out, 1.0))
    physical &= np.abs(cos_e) <= 1
    sin_e = np.sqrt(np.clip(1 - cos_e ** 2, 0, None))
    k = np.array([0.0, 0.0, -energy, energy])
    k_out = np.stack([e_out * sin_e * np.cos(phi_e), e_out * sin_e * np.sin(phi_e), -e_out * cos_e, e_out], axis=-1)
    q = k - k_out
    # meson in the gamma* p centre of mass: z' along q, x' in the lepton plane
    q_cm, p_cm = cm_momenta(q2, w2, m_meson, m_recoil)
    e_cm = np.sqrt(p_cm ** 2 + m_meson ** 2)
    nu_cm = (w2 - MP ** 2 - q2) / (2 * w)
    with np.errstate(divide="ignore", invalid="ignore"):
        cos_cm = (q2 - m_meson ** 2 + 2 * nu_cm * e_cm - t) / (2 * q_cm * p_cm)
    physical &= np.abs(cos_cm) <= 1
    cos_cm = np.clip(np.nan_to_num(cos_cm), -1, 1)
    sin_cm = np.sqrt(1 - cos_cm ** 2)
    z_axis = q[..., :3] / mag3(q)[..., None]
    x_axis = k[:3] - np.sum(k[:3] * z_axis, axis=-1)[..., None] * z_axis
    x_axis /= np.linalg.norm(x_axis, axis=-1)[..., None]
    y_axis = np.cross(z_axis, x_axis)
    meson = np.empty((n, 4))
    meson[:, :3] = p_cm[:, None] * (sin_cm * np.cos(phi))[:, None] * x_axis \
        + p_cm[:, None] * (sin_cm * np.sin(phi))[:, None] * y_axis + (p_cm * cos_cm)[:, None] * z_axis
    meson[:, 3] = e_cm
    target = np.array([0.0, 0.0, 0.0, MP])
    meson = boost_back(meson, q + target)
    # to the collider frame: the proton moves along +z
    e_col, meson_col = boost_back(k_out, beam_h), boost_back(meson, beam_h)
    eps = epsilon(q2, w2, s)
    weight = invariant_flux(q2, w2, s) * model.sigma(t, w, q2, eps) * q2 * 2 * w * volume / n
    weight = np.where(physical, weight, 0.0)
    return {"beam_e": np.broadcast_to(beam_e, (n, 4)), "beam_h": np.broadcast_to(beam_h, (n, 4)), "e": e_col,
            "meson": meson_col, "weight": weight, "q2": q2, "w": w, "t": t, "eps": eps}


def meson_from_direction(total, unit, root="high", m_meson=MPI, m_recoil=MN):
    """Four-vector of the meson emitted along `unit` by the system `total` (gamma* p), the recoil having
    mass m_recoil, and whether that solution exists. Energy conservation gives a quadratic equation for
    the meson energy; DEMPgen keeps its larger root ("high"), on which all events at small -t lie."""
    w2 = dot(total, total)
    along = np.sum(total[..., :3] * unit, axis=-1)
    c = w2 + m_meson ** 2 - m_recoil ** 2
    qa = 4 * (total[..., 3] ** 2 - along ** 2)
    qb = -4 * total[..., 3] * c
    disc = qb ** 2 - 4 * qa * (c ** 2 + 4 * along ** 2 * m_meson ** 2)
    with np.errstate(invalid="ignore"):
        energy = (-qb + (1 if root == "high" else -1) * np.sqrt(disc)) / (2 * qa)
        momentum = np.sqrt(energy ** 2 - m_meson ** 2)
        # 2 A p = 2 E_tot E - c before squaring: discard the root that squaring adds
        valid = (w2 > 0) & (disc >= 0) & (energy > m_meson) \
            & np.isclose(2 * along * momentum, 2 * total[..., 3] * energy - c, rtol=1e-9, atol=1e-9)
    meson = np.concatenate([np.nan_to_num(momentum)[..., None] * unit, np.nan_to_num(energy)[..., None]], axis=-1)
    return meson, valid


def sample_collider(model, ebeam, hbeam, n, rng, e_range, theta_e, theta_x, roots="both",
                    m_meson=MPI, m_recoil=MN):
    """Events uniform in DEMPgen's variables (E', cos(theta_e), phi_e, cos(theta_X), phi_X; collider
    frame, energies in GeV, angles in degrees), weighted with five_fold() x volume / n [ub]. A meson
    direction has up to two energies that conserve energy; roots = "both", "high" (the one DEMPgen
    keeps) or "low"."""
    beam_e, beam_h = beams(ebeam, hbeam)
    cos_e = rng.uniform(math.cos(math.radians(theta_e[1])), math.cos(math.radians(theta_e[0])), n)
    cos_x = rng.uniform(math.cos(math.radians(theta_x[1])), math.cos(math.radians(theta_x[0])), n)
    phi_e, phi_x = rng.uniform(0, 2 * math.pi, n), rng.uniform(0, 2 * math.pi, n)
    e_out = rng.uniform(e_range[0], e_range[1], n)
    volume = ((e_range[1] - e_range[0]) * (2 * math.pi) ** 2
              * (math.cos(math.radians(theta_e[0])) - math.cos(math.radians(theta_e[1])))
              * (math.cos(math.radians(theta_x[0])) - math.cos(math.radians(theta_x[1]))))
    p_out = np.sqrt(e_out ** 2 - ME ** 2)
    sin_e = np.sqrt(1 - cos_e ** 2)
    e = np.stack([p_out * sin_e * np.cos(phi_e), p_out * sin_e * np.sin(phi_e), p_out * cos_e, e_out], axis=-1)
    sin_x = np.sqrt(1 - cos_x ** 2)
    unit = np.stack([sin_x * np.cos(phi_x), sin_x * np.sin(phi_x), cos_x], axis=-1)
    total = beam_e + beam_h - e
    out = []
    for root in {"both": ("high", "low"), "high": ("high",), "low": ("low",)}[roots]:
        meson, valid = meson_from_direction(total, unit, root, m_meson, m_recoil)
        index = np.where(valid)[0]
        sigma5, parts = five_fold(model, beam_e, beam_h, e[index], meson[index], m_meson, m_recoil)
        out.append({"beam_e": np.broadcast_to(beam_e, (len(index), 4)),
                    "beam_h": np.broadcast_to(beam_h, (len(index), 4)), "e": e[index], "meson": meson[index],
                    "weight": sigma5 * volume / n, "q2": parts["q2"], "w": parts["w"], "t": parts["t"]})
    return {key: np.concatenate([sample[key] for sample in out]) for key in out[0]}


# ---------------------------------------------------------------------------------------------------
# The event weight as DEMPgen v1.2.4 and v1.2.5 code it (src/eic_evgen/process_routine/DEMP_Reaction.cc)

def weight_as_coded(model, beam_e, beam_h, e, meson, flux="coded", jacobian="coded", m_meson=MPI, m_recoil=MN):
    """d5sigma [ub / (GeV sr2)] with DEMPgen's expressions; the event weight is this times
    fPSF x luminosity / (events tried). Against five_fold() two factors differ:

      flux      fFlux_Factor_Col = alpha/(2 pi^2) * E'/E * K/(Q2 (1 - eps)) with both electron energies
                in the collider frame. For d5sigma in collider-frame variables the scattered energy is
                the collider one but the beam energy is the one in the proton rest frame (five_fold);
                the coded form is larger by E_rest / E_collider = (E_p + p_p) / M.
      jacobian  fJacobian_CM_Col = p^2 / gamma * p* * (p - beta E cos(theta)), theta between meson and
                photon: the product, where dOmega*/dOmega = p^2 / (gamma p* (p - beta E cos(theta))) is the
                quotient, with theta between the meson and the boost (gamma* + p) direction.

    flux, jacobian = "coded" or "reference" switch them one at a time."""
    kin = kinematics(beam_e, beam_h, e, meson)
    mass = np.sqrt(dot(beam_h, beam_h))
    q = beam_e - e
    e_beam = beam_e[..., 3] if flux == "coded" else dot(beam_e, beam_h) / mass
    gamma_v = ALPHA / (2 * math.pi ** 2) * e[..., 3] / e_beam * (kin["w2"] - MP ** 2) / (2 * MP * kin["q2"] * (1 - kin["eps"]))
    q_cm, p_cm = cm_momenta(kin["q2"], kin["w2"], m_meson, m_recoil, mass)
    total = q + beam_h
    gamma, beta = total[..., 3] / kin["w"], mag3(total) / total[..., 3]
    p = mag3(meson)
    if jacobian == "coded":
        cos_theta = np.sum(q[..., :3] * meson[..., :3], axis=-1) / (mag3(q) * p)
        jac = p ** 2 / gamma * p_cm * (p - beta * meson[..., 3] * cos_theta)
    else:
        cos_theta = np.sum(total[..., :3] * meson[..., :3], axis=-1) / (mag3(total) * p)
        jac = p ** 2 / (gamma * p_cm * np.abs(p - beta * meson[..., 3] * cos_theta))
    return model.sigma(kin["t"], kin["w"], kin["q2"], kin["eps"]) * gamma_v * q_cm * p_cm / math.pi * jac


# ---------------------------------------------------------------------------------------------------
# Numerical check of the two Jacobians of five_fold()

def _phi_cm(beam_e, beam_h, e, meson):
    """Azimuth of the meson around the photon, from the lepton plane (proton rest frame)."""
    k, q, p = (boost(v, beam_h)[..., :3] for v in (beam_e, beam_e - e, meson))
    z = q / np.linalg.norm(q, axis=-1)[..., None]
    x = k - np.sum(k * z, axis=-1)[..., None] * z
    x /= np.linalg.norm(x, axis=-1)[..., None]
    y = np.cross(z, x)
    return np.arctan2(np.sum(p * y, axis=-1), np.sum(p * x, axis=-1))


def jacobian_check(beam_e, beam_h, e, meson, m_meson=MPI, m_recoil=MN, step=1e-6):
    """five_fold()'s analytic factors over the same factors from central differences of the kinematic maps
    (E', cos(theta_e)) -> (Q2, W2) and (cos(theta_X), phi_X) -> (t, phi*), per event:

      electron  alpha K / (4 pi M E^2 Q2 (1 - eps)) / 2 pi * |d(Q2, W2) / d(E', cos(theta_e))|  against  Gamma_frame
      meson     1 / 2 pi * |d(t, phi*) / d(cos(theta_X), phi_X)|  against  q* p* / pi * dOmega*/dOmega

    Returns the two arrays of ratios (1 when the reference is right)."""
    def spherical(p):
        r = mag3(p)
        return r, p[..., 2] / r, np.arctan2(p[..., 1], p[..., 0])

    def vector(r, cos, phi, energy):
        sin = np.sqrt(1 - cos ** 2)
        return np.stack([r * sin * np.cos(phi), r * sin * np.sin(phi), r * cos, energy], axis=-1)

    # electron
    _, cos_e, phi_e = spherical(e)
    energy = e[..., 3]

    def q2_w2(energy, cos):
        k = kinematics(beam_e, beam_h, vector(np.sqrt(energy ** 2 - ME ** 2), cos, phi_e, energy), meson)
        return k["q2"], k["w2"]
    h_e, h_c = step * energy, step
    a = [(hi - lo) / (2 * h_e) for hi, lo in zip(q2_w2(energy + h_e, cos_e), q2_w2(energy - h_e, cos_e))]
    b = [(hi - lo) / (2 * h_c) for hi, lo in zip(q2_w2(energy, cos_e + h_c), q2_w2(energy, cos_e - h_c))]
    det_e = np.abs(a[0] * b[1] - a[1] * b[0])
    kin = kinematics(beam_e, beam_h, e, meson)
    mass = np.sqrt(dot(beam_h, beam_h))
    e_rest = dot(beam_e, beam_h) / mass
    hand = (kin["w2"] - mass ** 2) / (2 * mass)
    flux = ALPHA / (2 * math.pi ** 2) * energy / e_rest * hand / (kin["q2"] * (1 - kin["eps"]))
    electron = flux / (invariant_flux(kin["q2"], kin["w2"], kin["s"], mass) / (2 * math.pi) * det_e)

    # meson, at fixed electron
    total = beam_e + beam_h - e
    _, cos_x, phi_x = spherical(meson)

    def t_phi(cos, phi):
        sin = np.sqrt(1 - cos ** 2)
        unit = np.stack([sin * np.cos(phi), sin * np.sin(phi), cos], axis=-1)
        moved = meson_from_direction(total, unit, "high", m_meson, m_recoil)[0]
        diff = beam_e - e - moved
        return -dot(diff, diff), _phi_cm(beam_e, beam_h, e, moved)

    def wrapped(delta):
        return (delta + math.pi) % (2 * math.pi) - math.pi
    t_c = [t_phi(cos_x + step, phi_x), t_phi(cos_x - step, phi_x)]
    t_p = [t_phi(cos_x, phi_x + step), t_phi(cos_x, phi_x - step)]
    dt_dc, dphi_dc = (t_c[0][0] - t_c[1][0]) / (2 * step), wrapped(t_c[0][1] - t_c[1][1]) / (2 * step)
    dt_dp, dphi_dp = (t_p[0][0] - t_p[1][0]) / (2 * step), wrapped(t_p[0][1] - t_p[1][1]) / (2 * step)
    det_x = np.abs(dt_dc * dphi_dp - dt_dp * dphi_dc)
    q_cm, p_cm = cm_momenta(kin["q2"], kin["w2"], m_meson, m_recoil, mass)
    gamma, beta = total[..., 3] / kin["w"], mag3(total) / total[..., 3]
    p = mag3(meson)
    cos_theta = np.sum(meson[..., :3] * total[..., :3], axis=-1) / (p * mag3(total))
    analytic = q_cm * p_cm / math.pi * p ** 2 / (gamma * p_cm * np.abs(p - beta * meson[..., 3] * cos_theta))
    return electron, analytic / (det_x / (2 * math.pi))
