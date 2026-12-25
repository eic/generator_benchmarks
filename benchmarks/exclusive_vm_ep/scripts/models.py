"""Reference calculations of the generators' e+p cross sections, and the photon flux of the benchmark.

  flux_t, epsilon     transverse photon flux d2N/dy dQ2 and polarization parameter used to unfold every
                      sample to sigma(gamma* p -> V p) = sigma_T + epsilon sigma_L
  GENERATOR_FLUX      the transverse flux as each generator codes it, for comparison with flux_t
  estarlight_model    eSTARlight's formulae (exclusive_vm/scripts/estarlight_model.py, with rho0 and
                      Upsilon(1S) added here): sigma(gamma* p) = F(Q2) sigma(gamma p; W), no sigma_L term
  Lager               lAger's oleksii_2vmp (J/psi, Upsilon): sigma(gamma* p) = (1 + epsilon R) D(Q2) sigma_el(W)

Units: GeV, nb.
"""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "exclusive_vm" / "scripts"))
import estarlight_model  # noqa: E402
from estarlight_model import ALPHA, ME, MP  # noqa: E402

_trapezoid = getattr(np, "trapezoid", None) or np.trapz


# --- eSTARlight 1.2.0: mesons the e+A benchmark does not use (photonNucleusCrossSection.cpp)
def _sigma_gp_rho(w):
    """5.0 W^0.22 + 26.0 W^-1.23 ub, scaled linearly to zero between W = 1.8 and 1.6 GeV (negative below, as coded)."""
    scaling = np.where(w < 1.8, (w - 1.6) / 0.2, 1.0)
    return scaling * 1e-4 * (5.0 * w ** 0.22 + 26.0 * w ** -1.23)


def _sigma_gp_upsilon(w):
    threshold = np.clip(1.0 - (9.46030 + MP) ** 2 / w ** 2, 0.0, None)
    return 1e-10 * 6.4 * w ** 0.74 * threshold ** 2


estarlight_model.MESONS.setdefault(113, dict(name="rho0", mass=0.769, slope=11.0, coupling=2.02, c1=2.09, c2=0.0073,
                                             sigma_gp=_sigma_gp_rho))
# the Q2 power of the Upsilon is the rho's (c1 = 2.09, c2 = 0.0073) in the code
estarlight_model.MESONS.setdefault(553, dict(name="Upsilon(1S)", mass=9.46030, slope=4.0, coupling=125.37, c1=2.09,
                                             c2=0.0073, sigma_gp=_sigma_gp_upsilon))

MESON = {  # PDG id, mass [GeV], symbol, decay of the samples, branching ratio the generators quote
    "rho": dict(pid=113, mass=0.77526, symbol="ρ⁰"),
    "phi": dict(pid=333, mass=1.019461, symbol="φ"),
    "jpsi": dict(pid=443, mass=3.096916, symbol="J/ψ"),
    "upsilon": dict(pid=553, mass=9.46030, symbol="Υ(1S)"),
}


# --- kinematics and flux of the benchmark
def s_of(ebeam, hbeam):
    """Squared e+p centre-of-mass energy for head-on beams of the given energies."""
    pe, pp = math.sqrt(ebeam ** 2 - ME ** 2), math.sqrt(hbeam ** 2 - MP ** 2)
    return ME ** 2 + MP ** 2 + 2 * (ebeam * hbeam + pe * pp)


def y_of(w, q2, s):
    return (w ** 2 + q2 - MP ** 2) / (s - MP ** 2)


def q2_min(y):
    """Smallest Q2 at a given y (electron mass)."""
    return ME ** 2 * y ** 2 / (1 - y)


def flux_t(y, q2):
    """d2N_T/dy dQ2 of transverse photons (Budnev et al., Phys. Rept. 15, 181, Eq. 6.17b at Q2 << W2):
    alpha/(2 pi Q2) [ (1 + (1-y)^2)/y - 2 me^2 y / Q2 ]."""
    return ALPHA / (2 * math.pi * q2) * ((1 + (1 - y) ** 2) / y - 2 * ME ** 2 * y / q2)


def epsilon(y, q2=None):
    """Ratio of longitudinal to transverse flux, 2(1-y)/(1 + (1-y)^2) (mass term dropped unless q2 is given)."""
    transverse = 1 + (1 - y) ** 2 - (0.0 if q2 is None else 2 * ME ** 2 * y ** 2 / q2)
    return 2 * (1 - y) / transverse


def _flux_estarlight(y, q2, s):
    """photonNucleusCrossSection::photonFlux for the electron: d2N/dE dQ2 with E the photon energy in the
    target rest frame, here per dy."""
    e_electron = (s - MP ** 2 - ME ** 2) / (2 * MP)
    energy = y * e_electron
    return (ALPHA / math.pi * (1 - y + 0.5 * y * y - (1 - y) * (ME * energy) ** 2 / (e_electron * (e_electron - energy)) / q2)
            / (energy * q2) * e_electron)


def _flux_sartre(y, q2, s):
    """PhotonFlux::fluxTransverse: d2N/dQ2 dW2 = alpha/(2 pi Q2 s y) [1 + (1-y)^2 - 2 (1-y) Q2min/Q2],
    Q2min = me^2 y^2/(1-y), here per dy with dW2 = s dy as the code has it."""
    return ALPHA / (2 * math.pi * q2 * y) * (1 + (1 - y) ** 2 - 2 * (1 - y) * q2_min(y) / q2)


def _flux_lager(y, q2, s):
    """physics::gamma_t (photon.hh): d2N/dQ2 dy, with nu = y E the photon energy in the target rest frame."""
    e_electron = (s - MP ** 2 - ME ** 2) / (2 * MP)
    nu = y * e_electron
    two_rho = (2 * e_electron - nu) ** 2 / (nu ** 2 + q2) + 1 - 4 * ME ** 2 / q2
    return ALPHA / (4 * math.pi) * np.sqrt(nu ** 2 + q2) / (e_electron ** 2 - ME ** 2) * two_rho * e_electron / q2


def _epsilon_lager(y, q2, s):
    e_electron = (s - MP ** 2 - ME ** 2) / (2 * MP)
    nu = y * e_electron
    two_rho = (2 * e_electron - nu) ** 2 / (nu ** 2 + q2) + 1 - 4 * ME ** 2 / q2
    return 1 + (4 * ME ** 2 / q2 - 2) / two_rho


GENERATOR_FLUX = {"estarlight": _flux_estarlight, "sartre": _flux_sartre, "lager": _flux_lager}


def flux_integral(s, w_range, q2_range, n_w=400, n_q2=400, y_max=1.0):
    """Number of transverse photons with W and Q2 in the given ranges: int dW dQ2 flux_t dy/dW."""
    w = np.linspace(w_range[0], w_range[1], n_w)
    y0 = y_of(w, 0.0, s)
    lower = np.maximum(q2_range[0], q2_min(np.clip(y0, 1e-12, 1 - 1e-9)) * (1 + 1e-9))
    upper = np.full_like(w, q2_range[1])
    valid = (upper > lower) & (y0 < y_max)
    log_q2 = np.log(np.where(valid, lower, 1.0))[:, None] + np.linspace(0, 1, n_q2) * np.log(np.where(valid, upper / lower, 1.0))[:, None]
    q2 = np.exp(log_q2)
    y = y_of(w[:, None], q2, s)
    integrand = np.where(valid[:, None] & (y < y_max), flux_t(y, q2) * q2 * 2 * w[:, None] / (s - MP ** 2), 0.0)
    return float(_trapezoid(_trapezoid(np.clip(integrand, 0, None), log_q2, axis=1), w))


# --- lAger 3.7.0, oleksii_2vmp.cc (Gryniuk, Vanderhaeghen, PRD 94, 074001; Gryniuk et al., PRD 102, 014016)
class Lager:
    PARAMETERS = {  # mass, C_el, nu_el = M mp; the examples' R_vm_c, R_vm_n, dipole_n are the same for both
        "jpsi": dict(mass=3.096916, c_el=0.1, f=0.278),
        "upsilon": dict(mass=9.46030, c_el=14.30e-3, f=0.238),
    }
    B_EL, A_EL = 1.27, 1.38
    R_C, R_N, DIPOLE_N = 2.164, 2.131, 2.575
    MP = 0.938272
    HBARC2 = (4.135667662e-15 / (2 * math.pi) * 299792458.0 * 1e6) ** 2 * 1e7   # GeV^2 nb, as coded
    ALPHA = 1 / 137.0

    def __init__(self, meson, ebeam, hbeam):
        self.p = self.PARAMETERS[meson]
        self.s = s_of(ebeam, hbeam)

    def sigma_el(self, w):
        """sigma(gamma p -> V p) [nb] at Q2 = 0: oleksii_2vmp_amplitude::sigma_el."""
        w = np.asarray(w, float)
        mass, mp = self.p["mass"], self.MP
        s = w ** 2
        above = w > mass + mp
        s_safe = np.where(above, s, (mass + mp + 1.0) ** 2)
        q_gp = (s_safe - mp ** 2) / (2 * np.sqrt(s_safe))
        q_vp = np.sqrt((s_safe - (mass + mp) ** 2) * (s_safe - (mass - mp) ** 2) / (4 * s_safe))
        nu = 0.5 * (s_safe - mp ** 2 - mass ** 2)
        nu_el = mp * mass
        result = (4 * math.pi * self.ALPHA * (self.p["f"] / mass) ** 2 / (2 * np.sqrt(s_safe) * q_gp) * (q_vp / q_gp)
                  * self.p["c_el"] * (1 - nu_el / nu) ** self.B_EL * (nu / nu_el) ** self.A_EL * self.HBARC2)
        return np.where(above, result, 0.0)

    def r(self, q2):
        m2 = self.p["mass"] ** 2
        return ((self.R_C * m2 + q2) / (self.R_C * m2)) ** self.R_N - 1

    def dipole(self, q2):
        m2 = self.p["mass"] ** 2
        return (m2 / (m2 + q2)) ** self.DIPOLE_N

    def sigma_photon(self, w, q2, eps):
        return (1 + eps * self.r(q2)) * self.dipole(q2) * self.sigma_el(w)

    def cross_section(self, q2_range, y_range=(0.001, 1.0), n_y=1500, n_q2=600):
        """e p -> e p V [nb] in the generated range, with lAger's own flux and epsilon."""
        s = self.s
        y = np.exp(np.linspace(math.log(y_range[0]), math.log(min(y_range[1], 1 - 1e-6)), n_y))
        e_electron = (s - MP ** 2 - ME ** 2) / (2 * MP)
        kin_max = 4 * e_electron ** 2 * (1 - y)   # not reached by the cross section
        lower = np.maximum(q2_range[0], q2_min(y) * (1 + 1e-9))
        upper = np.minimum(q2_range[1], kin_max)
        valid = upper > lower
        log_q2 = np.log(np.where(valid, lower, 1.0))[:, None] + np.linspace(0, 1, n_q2) * np.log(np.where(valid, upper / lower, 1.0))[:, None]
        q2 = np.exp(log_q2)
        y2d = y[:, None]
        w2 = MP ** 2 + y2d * (s - MP ** 2) - q2
        w = np.sqrt(np.clip(w2, 0, None))
        integrand = _flux_lager(y2d, q2, s) * self.sigma_photon(w, q2, _epsilon_lager(y2d, q2, s)) * q2 * y2d
        integrand = np.where(valid[:, None] & (w2 > 0), integrand, 0.0)
        return float(_trapezoid(_trapezoid(integrand, log_q2, axis=1), np.log(y)))
