"""
Models, likelihood and one-parameter fits for the gas-rich UDG sample.

Each galaxy enters through one point: the observed circular speed v_obs at the
outer radius r_sys, with an asymmetric interval, and the Newtonian speed
v_N = (G M_bar / r_sys)^(1/2) at the same radius, rounded as in the published
table. Four predictions of the speed at r_sys are compared with v_obs:

  Newton   v_N itself.
  MOND     the radial acceleration relation of McGaugh, Lelli & Schombert (2016)
           applied to the Newtonian acceleration G M_bar / r_sys^2.
  HMG      Eqs (1)-(3) of the paper, with one global vicinity-scale factor s.
  LCDM     v_N plus an NFW halo of mass f M_bar, with one global ratio f.

The goodness of fit is the velocity-space chi-square of Eq. (4), in which each
residual is divided by the upper or the lower error of v_obs according to its
sign.
"""

from __future__ import annotations

import csv
import math
from dataclasses import dataclass
from pathlib import Path

from parameters import C_KMS, G, GYR_S, KM_PER_M, KPC_M, KPC_PER_MPC, SAMPLE, par

# HMG angles of the model (paper, Eq. 1): pi/3 for the Universe, pi/2 at the centre
GAMMA_U = math.pi / 3.0
GAMMA_CEN = math.pi / 2.0
# asymptotic floor of the vicinity contrast (paper, Eq. 2)
EPSILON_FLOOR = 1.0 / 6.0


@dataclass(frozen=True)
class Galaxy:
    agc: str
    m_bar: float        # Msun
    m_star: float       # Msun
    r_sys: float        # kpc
    v_obs: float        # km/s
    err_plus: float     # km/s
    err_minus: float    # km/s
    v_newton: float     # km/s


def newton_speed(m_bar: float, r_sys: float) -> float:
    """(G M_bar / r_sys)^(1/2) in km/s, rounded to the resolution of the published table."""
    step = par("sample.newton_speed_resolution")
    return step * round(math.sqrt(G * m_bar / r_sys) / step)


def load_sample(path: Path = SAMPLE) -> list[Galaxy]:
    with open(path, encoding="utf-8") as fh:
        rows = csv.DictReader(line for line in fh if not line.startswith("#"))
        sample = []
        for row in rows:
            m_bar = 10.0 ** float(row["log10_mbar"])
            r_sys = float(row["r_sys_kpc"])
            sample.append(Galaxy(
                agc=row["agc"],
                m_bar=m_bar,
                m_star=10.0 ** float(row["log10_mstar"]),
                r_sys=r_sys,
                v_obs=float(row["v_obs_kms"]),
                err_plus=float(row["v_obs_err_plus_kms"]),
                err_minus=float(row["v_obs_err_minus_kms"]),
                v_newton=newton_speed(m_bar, r_sys),
            ))
        return sample


def above_newton(sample: list[Galaxy]) -> list[Galaxy]:
    """The galaxies whose observed speed exceeds the Newtonian one."""
    return [g for g in sample if g.v_obs > g.v_newton]


# ---------------------------------------------------------------- cosmology

def hubble_rate() -> float:
    """H0 of the LCDM comparison in km/s per kpc."""
    return par("cosmology.H0") / KPC_PER_MPC


def critical_density() -> float:
    """3 H0^2 / (8 pi G) of the LCDM comparison, in Msun/kpc^3."""
    return 3.0 * hubble_rate() ** 2 / (8.0 * math.pi * G)


def hmg_hubble_rate() -> float:
    """H0 = 1/t0 of the hyperconical universe, in km/s per kpc."""
    return KPC_M * KM_PER_M / (par("hmg.t0") * GYR_S)


def vacuum_density() -> float:
    """rho_vac = 3 H0^2 / (8 pi G) of the hyperconical universe, in Msun/kpc^3."""
    return 3.0 * hmg_hubble_rate() ** 2 / (8.0 * math.pi * G)


# ---------------------------------------------------------------- Newton

def v_newton(g: Galaxy) -> float:
    return g.v_newton


# ---------------------------------------------------------------- HMG

def vicinity_contrast(g: Galaxy, s: float) -> float:
    """epsilon_s^2 of Eq. (2): M_bar spread over a sphere of radius s r_sys,
    in units of the vacuum density, plus the floor. s = inf gives the floor."""
    if math.isinf(s):
        return EPSILON_FLOOR
    volume = 4.0 * math.pi * (s * g.r_sys) ** 3 / 3.0
    return g.m_bar / volume / vacuum_density() + EPSILON_FLOOR


def system_angle(g: Galaxy, s: float) -> float:
    """gamma_s of Eq. (1)."""
    v_n2 = g.v_newton ** 2
    v_h2 = (hmg_hubble_rate() * g.r_sys) ** 2
    eps2 = vicinity_contrast(g, s)
    modulation = abs((2.0 * v_n2 - eps2 * v_h2) / (2.0 * v_n2 + eps2 * v_h2))
    sin2 = math.sin(GAMMA_U) ** 2 + (math.sin(GAMMA_CEN) ** 2 - math.sin(GAMMA_U) ** 2) * modulation
    return math.asin(math.sqrt(sin2))


def v_hmg(g: Galaxy, s: float) -> float:
    """Circular speed from the HMG acceleration of Eq. (3)."""
    a_n = g.v_newton ** 2 / g.r_sys
    gamma = system_angle(g, s)
    a_hmg = math.sqrt(a_n ** 2 + a_n * 2.0 * C_KMS * hmg_hubble_rate() * math.cos(gamma) / gamma)
    return math.sqrt(a_hmg * g.r_sys)


# ---------------------------------------------------------------- MOND

def v_mond(g: Galaxy) -> float:
    a0 = par("mond.a0") * KPC_M * KM_PER_M ** 2          # (km/s)^2 / kpc
    g_n = G * g.m_bar / g.r_sys ** 2
    g_obs = g_n / (1.0 - math.exp(-math.sqrt(g_n / a0)))
    return math.sqrt(g_obs * g.r_sys)


# ---------------------------------------------------------------- LCDM

def nfw_concentration(m_halo: float) -> float:
    """c_200 of Dutton & Maccio (2014) at z = 0; m_halo in Msun."""
    h = par("cosmology.H0") / 100.0
    pivot = par("cdm.concentration_pivot_mass")
    log_c = par("cdm.concentration_intercept") + par("cdm.concentration_slope") * math.log10(m_halo * h / pivot)
    return 10.0 ** log_c


def nfw_enclosed_mass(m_halo: float, r: float) -> float:
    def mu(x: float) -> float:
        return math.log1p(x) - x / (1.0 + x)

    r_halo = (3.0 * m_halo / (4.0 * math.pi * par("cdm.overdensity") * critical_density())) ** (1.0 / 3.0)
    c = nfw_concentration(m_halo)
    return m_halo * mu(c * r / r_halo) / mu(c)


def v_cdm(g: Galaxy, f: float) -> float:
    """v_N plus an NFW halo of mass f M_bar, added in quadrature."""
    if f == 0.0:
        return g.v_newton
    return math.sqrt(g.v_newton ** 2 + G * nfw_enclosed_mass(f * g.m_bar, g.r_sys) / g.r_sys)


def stellar_mass_of_halo(m_halo: float) -> float:
    """Stellar-to-halo mass relation of Moster, Naab & White (2013) at z = 0."""
    x = m_halo / 10.0 ** par("cdm.shmr_log10_m1")
    return 2.0 * par("cdm.shmr_normalisation") * m_halo / (x ** -par("cdm.shmr_beta") + x ** par("cdm.shmr_gamma"))


def halo_of_stellar_mass(m_star: float) -> float:
    """Inverse of stellar_mass_of_halo, by bisection in log10 of the halo mass."""
    lo, hi = (math.log10(m) for m in par("cdm.halo_mass_search_range"))
    if not stellar_mass_of_halo(10.0 ** lo) < m_star < stellar_mass_of_halo(10.0 ** hi):
        raise ValueError(f"stellar mass {m_star:.3g} Msun outside the halo mass search range")
    tol = par("numerics.refinement_tolerance")
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        if stellar_mass_of_halo(10.0 ** mid) < m_star:
            lo = mid
        else:
            hi = mid
    return 10.0 ** (0.5 * (lo + hi))


def cosmological_ratio(sample: list[Galaxy]) -> float:
    """Sample mean of M_h / M_bar for the haloes that abundance matching assigns."""
    return sum(halo_of_stellar_mass(g.m_star) / g.m_bar for g in sample) / len(sample)


# ---------------------------------------------------------------- likelihood

def chi2(sample: list[Galaxy], speed) -> float:
    """Eq. (4): speed(g) is the model speed at r_sys."""
    total = 0.0
    for g in sample:
        residual = speed(g) - g.v_obs
        sigma = g.err_plus if residual >= 0.0 else g.err_minus
        total += (residual / sigma) ** 2
    return total


def chi2_hmg(sample: list[Galaxy], s: float) -> float:
    return chi2(sample, lambda g: v_hmg(g, s))


def chi2_cdm(sample: list[Galaxy], f: float) -> float:
    return chi2(sample, lambda g: v_cdm(g, f))


# ---------------------------------------------------------------- fitting

def log_grid(log_range: list[float]) -> list[float]:
    lo, hi = log_range
    n = int(round((hi - lo) * par("numerics.points_per_decade")))
    return [lo + (hi - lo) * i / n for i in range(n + 1)]


def golden_minimum(func, lo: float, hi: float) -> tuple[float, float]:
    """Minimum of func on [lo, hi] by golden section; returns (x, func(x))."""
    ratio = (math.sqrt(5.0) - 1.0) / 2.0
    tol = par("numerics.refinement_tolerance")
    a, b = lo, hi
    c, d = b - ratio * (b - a), a + ratio * (b - a)
    fc, fd = func(c), func(d)
    while b - a > tol:
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - ratio * (b - a)
            fc = func(c)
        else:
            a, c, fc = c, d, fd
            d = a + ratio * (b - a)
            fd = func(d)
    x = 0.5 * (a + b)
    return x, func(x)


def bisect_crossing(func, lo: float, hi: float) -> float:
    """Root of func between lo and hi, where func changes sign."""
    f_lo = func(lo)
    if f_lo * func(hi) > 0.0:
        raise ValueError("no sign change in the bracket")
    tol = par("numerics.refinement_tolerance")
    while abs(hi - lo) > tol:
        mid = 0.5 * (lo + hi)
        f_mid = func(mid)
        if f_lo * f_mid <= 0.0:
            hi = mid
        else:
            lo, f_lo = mid, f_mid
    return 0.5 * (lo + hi)


def grid_minimum(func, xs: list[float]) -> tuple[float, float]:
    """Grid minimum of func, refined by golden section between its neighbours."""
    values = [func(x) for x in xs]
    i = min(range(len(xs)), key=values.__getitem__)
    lo, hi = xs[max(i - 1, 0)], xs[min(i + 1, len(xs) - 1)]
    return golden_minimum(func, lo, hi)


def first_crossing(func, xs: list[float], target: float) -> float:
    """First x along xs at which func reaches target, refined by bisection."""
    left = xs[0]
    for x in xs[1:]:
        if (func(left) - target) * (func(x) - target) <= 0.0:
            return bisect_crossing(lambda y: func(y) - target, left, x)
        left = x
    raise ValueError("the scan does not reach the target")


@dataclass(frozen=True)
class Basin:
    s_best: float        # inf for the asymptotic limit
    chi2_min: float
    limit: float         # one-sided 95 per cent limit: s > limit (outer) or 1/s > limit (reciprocal)


def reciprocal_basin(sample: list[Galaxy]) -> Basin:
    """Minimum over s < 1 and the one-sided limit on 1/s."""
    lo = par("numerics.log10_s_range")[0]
    xs = [x for x in log_grid([lo, 0.0]) if x < 0.0]
    func = lambda x: chi2_hmg(sample, 10.0 ** x)
    x_best, chi2_min = grid_minimum(func, xs)
    target = chi2_min + par("statistics.delta_chi2_one_sided_95")
    upward = [x for x in log_grid([lo, 0.0]) if x >= x_best]
    x_limit = first_crossing(func, [x_best] + upward, target)
    return Basin(10.0 ** x_best, chi2_min, 10.0 ** -x_limit)


def outer_basin(sample: list[Galaxy]) -> Basin:
    """Infimum over s >= 1, reached as s -> inf, and the one-sided limit on s."""
    hi = par("numerics.log10_s_range")[1]
    xs = log_grid([0.0, hi])
    func = lambda x: chi2_hmg(sample, 10.0 ** x)
    chi2_inf = chi2_hmg(sample, math.inf)
    # a finite minimum below the limit, beyond rounding, would make the basin an interior one
    if min(func(x) for x in xs) < chi2_inf * (1.0 - par("numerics.refinement_tolerance")):
        raise ValueError("the outer basin has a minimum below its asymptotic limit")
    target = chi2_inf + par("statistics.delta_chi2_one_sided_95")
    x_limit = first_crossing(func, xs[::-1], target)
    return Basin(math.inf, chi2_inf, 10.0 ** x_limit)


def cdm_best_fit(sample: list[Galaxy]) -> tuple[float, float]:
    """Best global f = M_h / M_bar, scanned in log10 f with f = 0 added."""
    func = lambda x: chi2_cdm(sample, 10.0 ** x)
    x_best, chi2_min = grid_minimum(func, log_grid(par("numerics.log10_f_range")))
    chi2_zero = chi2_cdm(sample, 0.0)
    if chi2_zero < chi2_min:
        return 0.0, chi2_zero
    return 10.0 ** x_best, chi2_min
