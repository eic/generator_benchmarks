"""Reference cross sections for the photoproduction benchmark: photon flux, sigma(gamma p), F2 at low Q2.

Units: GeV, GeV^2 and nb unless a name says otherwise.
"""

import numpy as np

ALPHA = 1 / 137.035999
M_ELECTRON = 0.51099895e-3
M_PROTON = 0.93827209
GEV2_NB = 0.3893794e6  # (hbar c)^2 [GeV^2 nb]

# Total photoproduction cross sections measured at HERA: W [GeV], sigma, stat., syst. [microbarn]
SIGMA_GAMMA_P_DATA = [
    {"label": "H1 1995", "reference": "Z. Phys. C 69 (1995) 27", "w": 200.0, "sigma": 165.3, "stat": 2.3, "syst": 10.9},
    {"label": "ZEUS 2002", "reference": "Nucl. Phys. B 627 (2002) 3", "w": 209.0, "sigma": 174.0, "stat": 1.0, "syst": 13.0},
]


def q2_min(y):
    """Kinematic lower limit of Q2 for the momentum fraction y of the photon."""
    return M_ELECTRON**2 * y**2 / (1 - y)


def photon_flux(y, q2_low, q2_high):
    """Equivalent-photon flux f(y), integrated over q2_low < Q2 < q2_high (Budnev et al., Phys. Rept. 15 (1975) 181).

    d sigma(ep) = sigma(gamma p) f(y) dy. The lower limit is raised to the kinematic limit where needed.
    """
    y = np.asarray(y, dtype=float)
    low = np.maximum(q2_low, q2_min(y))
    high = np.maximum(q2_high, low)
    return (
        ALPHA
        / (2 * np.pi)
        * ((1 + (1 - y) ** 2) / y * np.log(high / low) - 2 * M_ELECTRON**2 * y * (1 / low - 1 / high))
    )


def flux_integral(y_low, y_high, q2_low, q2_high, points=400):
    """Integral of the photon flux over y_low < y < y_high (logarithmic in y)."""
    log_y = np.linspace(np.log(y_low), np.log(y_high), points)
    y = np.exp(log_y)
    return np.trapezoid(photon_flux(y, q2_low, q2_high) * y, log_y)


def sigma_gamma_p_dl(w):
    """sigma_tot(gamma p) [microbarn] of Donnachie and Landshoff, Phys. Lett. B 296 (1992) 227."""
    s = np.asarray(w, dtype=float) ** 2
    return 67.7 * s**0.0808 + 129.0 * s**-0.4525


# ALLM97: Abramowicz and Levy, hep-ph/9712415
_ALLM97 = {
    "m02": 0.31985,
    "mp2": 49.457,
    "mr2": 0.15052,
    "q02": 0.52544,
    "lam2": 0.06527,
    "cp": (0.28067, 0.22291, 2.1979),
    "ap": (-0.0808, -0.44812, 1.1709),
    "bp": (0.36292, 1.8917, 1.8439),
    "cr": (0.80107, 0.97307, 3.4942),
    "ar": (0.58400, 0.37888, 2.6063),
    "br": (0.01147, 3.7582, 0.49338),
}


def f2_allm97(x, q2):
    """Proton F2 of the ALLM97 parametrization, valid from photoproduction to DIS for W2 > 3 GeV^2."""
    p = _ALLM97
    x = np.asarray(x, dtype=float)
    q2 = np.asarray(q2, dtype=float)
    w2 = M_PROTON**2 + q2 * (1 / x - 1)
    t = np.log(np.log((q2 + p["q02"]) / p["lam2"]) / np.log(p["q02"] / p["lam2"]))

    def rising(c):  # c_R, a_R, b_R, b_P
        return c[0] + c[1] * t ** c[2]

    def falling(c):  # c_P, a_P
        return c[0] + (c[0] - c[1]) * (1 / (1 + t ** c[2]) - 1)

    x_p = 1 / (1 + (w2 - M_PROTON**2) / (q2 + p["mp2"]))
    x_r = 1 / (1 + (w2 - M_PROTON**2) / (q2 + p["mr2"]))
    f2_p = falling(p["cp"]) * x_p ** falling(p["ap"]) * (1 - x) ** rising(p["bp"])
    f2_r = rising(p["cr"]) * x_r ** rising(p["ar"]) * (1 - x) ** rising(p["br"])
    return q2 / (q2 + p["m02"]) * (f2_p + f2_r)


def sigma_gamma_star_p_allm97(w, q2):
    """sigma_T + sigma_L of gamma* p [microbarn] from ALLM97 F2 (Hand convention), with its Q2 -> 0 limit."""
    w = np.asarray(w, dtype=float)
    q2 = np.maximum(np.asarray(q2, dtype=float), 1e-12)
    x = q2 / (w**2 - M_PROTON**2 + q2)
    return 4 * np.pi**2 * ALPHA / (q2 * (1 - x)) * (1 + 4 * M_PROTON**2 * x**2 / q2) * f2_allm97(x, q2) * GEV2_NB * 1e-3


def dsigma_dlog10q2_allm97(q2, y_low, y_high, s, w_min=0.0, points=200):
    """d sigma(ep) / d log10(Q2) [nb] for y_low < y < y_high and W > w_min, from ALLM97 F2 with F_L = 0.

    d2 sigma / dy dQ2 = 2 pi alpha^2 / (y Q^4) [(1 + (1 - y)^2) - 2 m_e^2 y^2 / Q2] F2(x, Q2), x = Q2 / (y s).
    s is the squared ep centre-of-mass energy.
    """
    q2 = np.atleast_1d(np.asarray(q2, dtype=float))
    result = np.zeros_like(q2)
    for i, value in enumerate(q2):
        low = max(y_low, (w_min**2 - M_PROTON**2 + value) / s, 1.001 * value / s)
        if low >= y_high:
            continue
        log_y = np.linspace(np.log(low), np.log(y_high), points)
        y = np.exp(log_y)
        allowed = value > q2_min(y)
        x = np.minimum(value / (y * s), 0.999)
        integrand = (
            2 * np.pi * ALPHA**2 / (y * value**2)
            * ((1 + (1 - y) ** 2) - 2 * M_ELECTRON**2 * y**2 / value)
            * f2_allm97(x, value)
        )
        result[i] = np.trapezoid(np.where(allowed, integrand, 0.0) * y, log_y)
    return result * q2 * np.log(10) * GEV2_NB


def sigma_reduced_allm97(x, q2):
    """Reduced neutral-current cross section at low Q2 and y, where it equals F2 (F_L and xF3 neglected)."""
    return f2_allm97(x, q2)
