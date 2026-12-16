"""Reference calculation of eSTARlight's coherent, narrow-resonance vector-meson cross section.

A numpy transcription of the formulae in eSTARlight 1.2.0 (photonNucleusCrossSection.cpp,
e_narrowResonanceCrossSection.cpp, nucleus.cpp, inputParameters.cpp):

    sigma(e A -> e A V) = int dE dQ2  N(E, Q2)  sigma(gamma* A -> V A; E, Q2)

with E the photon energy in the target rest frame. It reproduces the cross section the generator
prints, so the pieces can be switched one at a time (Options) to see what each is worth:

    q2_on_sigma_vn   "linear"  as coded: sigma(VN) = F(Q2) sigma(VN; Q2=0), F = (M^2/(M^2+Q2))^n,
                               so the coherent cross section, quadratic in sigma(VN) when absorption is
                               weak, falls as F^2 while e+p falls as F
                     "sqrt"    sigma(VN) = sqrt(F) sigma(VN; Q2=0): what the optical theorem gives when
                               sigma(gamma* p -> V p) falls as F
                     "nucleus" sigma(gamma* A -> V A) = F sigma(gamma A -> V A; Q2=0): Eq. 6 of the eSTARlight
                               paper (arXiv:1803.06420) read literally; absorption as in photoproduction
                     "dipole"  sigma(VN) = M^2/(M^2+Q2) sigma(VN; Q2=0), the size of a colour dipole of
                               radius ~ 1/sqrt(Q2 + M^2); the rest of F stays on the photon vertex

                     In general sigma(VN) -> S sigma(VN) and the forward amplitude gets a vertex factor V.
                     sigma(gamma* p -> V p) = F sigma(gamma p -> V p) then needs V^2 S^2 = F: "sqrt" (S = sqrt F,
                     V = 1), "nucleus" (S = 1, V = sqrt F) and "dipole" satisfy it, "linear" (S = F, V = 1) does not.
    t_integral       "gauss10" as coded: 10-point Gauss-Legendre over [tmin, tmin + 0.25 GeV^2]
                     "fine"    converged integral of the same form factor
    coherence_cut    True      as coded: no cross section unless 2E/(Q2 + M^2) > 6.1 A^(1/3) GeV^-1
    glauber          "quantum" (QUANTUM_GLAUBER = 1), "classical", or "impulse" (sigma(VA) = A sigma(VN))

Units: GeV, fm; cross sections in nb.
"""
import math
from dataclasses import dataclass, replace

import numpy as np

_trapezoid = getattr(np, "trapezoid", None) or np.trapz

HBARC = 0.1973269718
ALPHA = 1 / 137.035999074
MP = 0.938272046
ME = 0.000510998928
FM2_TO_NB = 1e7

# 5 positive nodes of the 10-point and 16 of the 32-point Gauss-Legendre rule, as in the generator
_X10 = np.array([0.1488743390, 0.4333953941, 0.6794095683, 0.8650633667, 0.9739065285])
_W10 = np.array([0.2955242247, 0.2692667193, 0.2190863625, 0.1494513492, 0.0666713443])
_X32 = np.array([.0483076656877383162, .144471961582796493, .239287362252137075, .331868602282127650,
                 .421351276130635345, .506899908932229390, .587715757240762329, .663044266930215201,
                 .732182118740289680, .794483795967942407, .849367613732569970, .896321155766052124,
                 .934906075937739689, .964762255587506430, .985611511545268335, .997263861849481564])
_W32 = np.array([.0965400885147278006, .0956387200792748594, .0938443990808045654, .0911738786957638847,
                 .0876520930044038111, .0833119242269467552, .0781938957870703065, .0723457941088485062,
                 .0658222227763618468, .0586840934785355471, .0509980592623761762, .0428358980222266807,
                 .0342738629130214331, .0253920653092620595, .0162743947309056706, .00701861000947009660])


def _gauss(nodes, weights, lower, upper):
    """Abscissae and weights of the symmetric rule on [lower, upper]."""
    half, mid = 0.5 * (upper - lower), 0.5 * (upper + lower)
    return np.concatenate([mid + half * nodes, mid - half * nodes]), half * np.concatenate([weights, weights])


def _tabulated(function, values, points=2000):
    """function(values) for a smooth function of one positive variable, through a log-spaced table."""
    positive = values[values > 0]
    if positive.size == 0:
        return np.zeros_like(values)
    table = np.exp(np.linspace(math.log(positive.min()), math.log(positive.max()) + 1e-12, points))
    return np.where(values > 0, np.interp(np.log(np.clip(values, table[0], None)), np.log(table), function(table)), 0.0)


def _sigma_gp_jpsi(w):
    threshold = np.clip(1.0 - (3.096916 + MP) ** 2 / w ** 2, 0.0, None)
    return 1e-4 * 0.00406 * w ** 0.65 * threshold ** 2


# gamma p -> V p at Q2 = 0 [fm^2], slope b [GeV^-2], f_v^2/4pi, and the Q2 power n = c1 + c2 (M^2 + Q2).
# PROD_PID 443 and 443011 share one Q2 power; 443013 (mu mu) has another.
MESONS = {
    333: dict(name="phi", mass=1.019461, slope=7.0, coupling=13.71, c1=2.15, c2=0.0074,
              sigma_gp=lambda w: 1e-4 * 0.34 * w ** 0.22),
    443: dict(name="J/psi", mass=3.096916, slope=4.0, coupling=10.45, c1=2.45, c2=0.00084, sigma_gp=_sigma_gp_jpsi),
    443011: dict(name="J/psi (ee)", mass=3.096916, slope=4.0, coupling=10.45, c1=2.45, c2=0.00084,
                 sigma_gp=_sigma_gp_jpsi),
    443013: dict(name="J/psi (mumu)", mass=3.096916, slope=4.0, coupling=10.45, c1=2.36, c2=0.0029,
                 sigma_gp=_sigma_gp_jpsi),
}

# Woods-Saxon radius [fm] and central density [fm^-3] by Z; other heavy nuclei use the default formula
NUCLEI = {82: (6.624, 0.160696), 79: (6.38, 0.169551), 29: (4.214, 0.173845)}
SKIN_DEPTH = 0.53


@dataclass(frozen=True)
class Options:
    q2_on_sigma_vn: str = "linear"
    t_integral: str = "gauss10"
    coherence_cut: bool = True
    glauber: str = "quantum"

    def but(self, **changes):
        return replace(self, **changes)


class Model:
    """eSTARlight's cross section for one beam setup. Z = A = 1 is e+p."""

    def __init__(self, pid, Z, A, electron_gamma, target_gamma):
        self.meson = MESONS[pid]
        self.Z, self.A = Z, A
        mass = self.meson["mass"]
        # frames, as inputParameters::init()
        rap_electron, rap_target = math.acosh(electron_gamma), -math.acosh(target_gamma)
        e_electron, e_ion = electron_gamma * ME, target_gamma * A * MP
        pz = math.sqrt(e_electron ** 2 - ME ** 2) - math.sqrt(e_ion ** 2 - (A * MP) ** 2)
        rap_cm = 0.5 * math.log((e_electron + e_ion + pz) / (e_electron + e_ion - pz))
        self.gamma_cm = math.cosh(rap_cm - rap_target)          # target beam in the e+A centre of mass
        gamma_target_frame = math.cosh(rap_electron - rap_target)
        self.e_electron = gamma_target_frame * ME               # electron energy in the target rest frame
        self.s = MP ** 2 + 2 * MP * self.e_electron             # per nucleon
        self.e_min, self.e_max = mass, (gamma_target_frame - 10.0) * ME
        proton_energy = self.gamma_cm * MP
        self.cms_e_min = 0.5 * ((mass + MP) ** 2 - MP ** 2) / (proton_energy + math.sqrt(proton_energy ** 2 - MP ** 2))
        self.cms_e_max = 0.5 * mass * math.exp(9)
        self.coherence_radius = 4.4 if A == 1 else 6.1 * A ** (1 / 3)   # GeV^-1
        if A > 1:
            self.radius, self.rho0 = NUCLEI.get(Z, (1.2 * A ** (1 / 3), 0.138 / (1.13505 - 0.0004283 * A)))

    # --- kinematics
    def w_of(self, energy, q2=0.0):
        """Photon-nucleon centre-of-mass energy; the generator's sigma(W) uses Q2 = 0."""
        return np.sqrt(np.clip(MP ** 2 + 2 * MP * energy - q2, 0.0, None))

    def q2_limits(self, energy):
        return ((ME * energy) ** 2 / (self.e_electron * (self.e_electron - energy)),
                4 * self.e_electron * (self.e_electron - energy))

    def flux(self, energy, q2):
        """d2N/dE dQ2 of transverse photons."""
        y = energy / self.e_electron
        q2_min = self.q2_limits(energy)[0]
        return ALPHA / math.pi * (1 - y + 0.5 * y * y - (1 - y) * q2_min / q2) / (energy * q2)

    def q2_factor(self, q2):
        m2 = self.meson["mass"] ** 2
        return (m2 / (m2 + q2)) ** (self.meson["c1"] + self.meson["c2"] * (m2 + q2))

    # --- nucleus
    def form_factor(self, t):
        q = np.sqrt(t)
        x = q * self.radius / HBARC
        return 3 * (np.sin(x) - x * np.cos(x)) / x ** 3 / (1 + (0.7 * q / HBARC) ** 2)

    def thickness(self, b):
        """Integral of the Woods-Saxon shape along z (10-point rule on [0, 15] fm, as coded), without rho0."""
        z, weights = _gauss(_X10, _W10, 0.0, 15.0)
        r = np.sqrt(np.asarray(b)[..., None] ** 2 + z ** 2)
        return 2 * np.sum(weights / (1 + np.exp((r - self.radius) / SKIN_DEPTH)), axis=-1)

    def sigma_vn(self, w):
        """V-nucleon total cross section [fm^2] at Q2 = 0, from the optical theorem and vector dominance."""
        m = self.meson
        return np.sqrt(16 * math.pi * m["coupling"] * m["slope"] * HBARC ** 2 * m["sigma_gp"](w) / ALPHA)

    def sigma_va(self, sigma_n, glauber):
        """V-nucleus total cross section [fm^2] (32-point rule in b on [0, 25] fm, as coded)."""
        sigma_n = np.asarray(sigma_n, float)
        if glauber == "impulse":
            return self.A * sigma_n
        b, weights = _gauss(_X32, _W32, 0.0, 25.0)
        density = self.rho0 * self.thickness(b)

        def glauber_integral(values):
            exponent = values[:, None] * density
            profile = 2 * (1 - np.exp(-0.5 * exponent)) if glauber == "quantum" else 1 - np.exp(-exponent)
            return np.sum(2 * math.pi * b * weights * profile, axis=-1)

        return _tabulated(glauber_integral, sigma_n)

    def form_factor_integral(self, t_min, method):
        """Integral of |F(t)|^2 over [tmin, tmin + 0.25 GeV^2]."""
        if method == "gauss10":
            nodes, weights = _gauss(_X10, _W10, 0.0, 0.25)
        else:
            nodes, weights = _gauss(_X32, _W32, 0.0, 1.0)   # 32 points on each of 400 pieces
            edges = np.linspace(0.0, 0.25, 401)
            nodes = (edges[:-1, None] + nodes * (edges[1] - edges[0])).ravel()
            weights = np.tile(weights * (edges[1] - edges[0]), 400)
        return _tabulated(lambda values: np.sum(weights * self.form_factor(values[:, None] + nodes) ** 2, axis=-1),
                          np.asarray(t_min, float))

    # --- photon-target cross section
    def allowed(self, energy, q2, options):
        """Where the generator's getcsgA() is non-zero, and the photon energy in the e+A centre of mass."""
        e_prime = self.e_electron - energy
        cos_theta = 1 - q2 / (2 * self.e_electron * e_prime)
        pt2 = e_prime ** 2 * (1 - cos_theta ** 2)
        pz2 = energy ** 2 - q2 - pt2                             # as coded
        ok = (pz2 >= 0) & (np.abs(cos_theta) <= 1)
        if options.coherence_cut:
            ok &= 2 * energy / (q2 + self.meson["mass"] ** 2) >= self.coherence_radius
        boost = math.acosh(self.gamma_cm)
        e_cms = energy * math.cosh(boost) - np.sqrt(np.clip(pz2, 0, None)) * math.sinh(boost)
        ok &= (e_cms >= self.cms_e_min) & (e_cms <= self.cms_e_max)
        return ok, e_cms

    def q2_split(self, q2, options):
        """Where the Q2 factor F goes: S on sigma(VN) and V^2 on the forward cross section."""
        factor = self.q2_factor(q2)
        mass2 = self.meson["mass"] ** 2
        scale = {"linear": factor, "sqrt": np.sqrt(factor), "nucleus": np.ones_like(factor),
                 "dipole": mass2 / (mass2 + q2)}[options.q2_on_sigma_vn]
        vertex2 = np.ones_like(factor) if options.q2_on_sigma_vn in ("linear", "sqrt") else factor / scale ** 2
        return scale, vertex2

    def transparency(self, w, q2, options=Options()):
        """Forward coherent transparency dsigma/dt(gamma* A -> V A) / (A^2 dsigma/dt(gamma* p -> V p)) at t = 0,
        with the calculation's own e+p cross section in the denominator. 1 without absorption."""
        q2 = np.asarray(q2, float)
        scale, vertex2 = self.q2_split(q2, options)
        sigma_n = self.sigma_vn(w) * np.ones_like(q2)
        return vertex2 * self.sigma_va(scale * sigma_n, options.glauber) ** 2 / (self.A ** 2 * self.q2_factor(q2) * sigma_n ** 2)

    def sigma_photon(self, energy, q2, options=Options()):
        """sigma(gamma* + target -> V + target) [nb] on arrays of E [GeV, target frame] and Q2 [GeV^2]."""
        energy, q2 = np.broadcast_arrays(np.asarray(energy, float), np.asarray(q2, float))
        ok, e_cms = self.allowed(energy, q2, options)
        w = self.w_of(energy)
        factor = self.q2_factor(q2)
        if self.A == 1:
            sigma = factor * self.meson["sigma_gp"](w)
        else:
            scale, vertex2 = self.q2_split(q2, options)
            sigma_a = self.sigma_va(scale * self.sigma_vn(w), options.glauber)
            forward = vertex2 * ALPHA * sigma_a ** 2 / (16 * math.pi * self.meson["coupling"] * HBARC ** 2)   # dsigma/dt at t = 0
            safe_e_cms = np.where(ok, e_cms, 1.0)
            t_min = (self.meson["mass"] ** 2 / (4 * safe_e_cms * self.gamma_cm)) ** 2
            sigma = forward * self.form_factor_integral(t_min, options.t_integral)
        return np.where(ok, sigma, 0.0) * FM2_TO_NB

    # --- e + target cross section
    def grid(self, q2_range, n_energy=600, n_q2=240):
        """d2sigma/dlnE dlnQ2 [nb] on a log grid; q2_range None is the full kinematic range."""
        energy = np.exp(np.linspace(math.log(self.e_min), math.log(self.e_max), n_energy))
        kin_min, kin_max = self.q2_limits(energy)
        lower = kin_min if q2_range is None else np.maximum(kin_min, q2_range[0])
        upper = kin_max if q2_range is None else np.minimum(kin_max, q2_range[1])
        valid = upper > lower
        fraction = np.linspace(0.0, 1.0, n_q2)
        log_q2 = np.log(np.where(valid, lower, 1.0))[:, None] + fraction * np.log(np.where(valid, upper / lower, 1.0))[:, None]
        return energy, np.exp(log_q2), valid

    def cross_section(self, q2_range=None, options=Options(), y_range=None, w_range=None, xpom_max=None, bins=None,
                      n_energy=600, n_q2=240):
        """Cross section [nb] within the cuts; with bins = ("q2" or "w", edges) the cross section per bin."""
        energy, q2, valid = self.grid(q2_range, n_energy, n_q2)
        e2d = np.broadcast_to(energy[:, None], q2.shape)
        integrand = self.flux(e2d, q2) * self.sigma_photon(e2d, q2, options) * e2d * q2
        integrand = np.where(valid[:, None], integrand, 0.0)
        y = e2d / self.e_electron
        w = self.w_of(e2d, q2)
        keep = np.ones(q2.shape, bool)
        if y_range is not None:
            keep &= (y > y_range[0]) & (y < y_range[1])
        if w_range is not None:
            keep &= (w > w_range[0]) & (w < w_range[1])
        if xpom_max is not None:                                 # x_pomeron at t = 0
            keep &= (self.meson["mass"] ** 2 + q2) < xpom_max * (w ** 2 + q2 - MP ** 2)
        log_e, log_q2 = np.log(energy), np.log(q2)

        def integrate(mask):
            inner = _trapezoid(np.where(mask, integrand, 0.0), log_q2, axis=1)
            return float(_trapezoid(inner, log_e))

        if bins is None:
            return integrate(keep)
        variable, edges = bins
        values = q2 if variable == "q2" else w
        return np.array([integrate(keep & (values >= lo) & (values < hi)) for lo, hi in zip(edges[:-1], edges[1:])])
