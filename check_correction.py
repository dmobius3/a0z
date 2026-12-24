"""Recomputes the corrected numbers in CORRECTION.md. Needs the a0z modules on the path, numpy and scipy; about half a minute.

    PYTHONPATH=/path/to/a0z/scripts python3 check_correction.py            # everything
    PYTHONPATH=/path/to/a0z/scripts python3 check_correction.py --quick    # without the mock galaxies

Sources of the inputs:
  stars in a halo of a given mass     Moster, Naab & White 2013 (arXiv:1205.5807), Table 1; Girelli et al. 2020 (arXiv:2001.02230), Table 4;
                                      Behroozi, Wechsler & Conroy 2013 (arXiv:1207.6105), eq. 3 and best fit, in Bryan & Norman virial masses
  concentration, 200 x critical       Duffy et al. 2008 (arXiv:0804.2486), NFW, all haloes, z = 0 to 2; Dutton & Maccio 2014 (arXiv:1402.7073)
  molecular gas per star, with helium Tacconi et al. 2018 (arXiv:1702.01140), main sequence, beta = 2 fit with S14
  atomic gas                          Chowdhury et al. 2022 (arXiv:2212.06176), fits to mean masses at z = 0 and z = 1, times 1.36 for helium; the z = 1 level is kept at z = 2.
                                      Both less 0.184 dex, the authors' step from mean to typical mass for 0.4 dex of scatter, which they apply at z = 1 only
  KMOS3D medians, spreads, offsets    Uebler et al. 2017 (arXiv:1703.04321), Section 2 and Table 1
  mean dispersions 25 and 50 km/s     Wisnioski et al. 2015 (arXiv:1409.6791), abstract
"""
import math, multiprocessing as mp, sys
import numpy as np
from cosmology import PLANCK18
from btfr import M_SUN_KG
from rotation_curves import M_PER_KPC
from lensing import M_NFW_enclosed, virial_radius_200c, M_dyn_over_Mb_LambdaCDM as lcdm, M_dyn_over_Mb_framework as ours, fractional_lensing_enhancement as root_E
import ubler_forward_model as u

bad = []
def check(label, got, want, dp=2):
    ok = round(got, dp) == round(want, dp)
    print(f"  {'ok ' if ok else 'BAD'} {label}: {got:.{dp}f}" + ("" if ok else f"  (note says {want})"))
    if not ok: bad.append(label)
def check_range(label, got, lo, hi, dp):
    check(label + ", low", min(got), lo, dp); check(label + ", high", max(got), hi, dp)

# ---------------------------------------------------------------- 1. dark matter comparison
E = lambda z: float(PLANCK18.E(z)); h = PLANCK18.H0 / 100
G, K = 4.30091e-6, 3.240779e-14                      # kpc (km/s)^2 / Msun; (km/s)^2/kpc in m/s^2
A0 = 1.2e-10
def solve(f, target, lo, hi):                         # f increasing in 10**x
    for _ in range(70):
        q = (lo + hi) / 2; lo, hi = (q, hi) if f(10 ** q) < target else (lo, q)
    return 10 ** lo
nfw = lambda R, M, c, z: M_NFW_enclosed(R * M_PER_KPC, M, c, z) / M_SUN_KG
duffy = lambda M, z: 5.71 * (M / (2e12 / h)) ** -0.084 * (1 + z) ** -0.47
dutton = lambda M, z: 10 ** (0.520 + 0.385 * math.exp(-0.617 * z ** 1.21) + (-0.101 + 0.026 * z) * math.log10(M / (1e12 / h)))
CONC = (duffy, dutton)
def moster(M, z, c):
    x = z / (1 + z); M1 = 10 ** (11.590 + 1.195 * x); N = 0.0351 - 0.0247 * x; b = 1.376 - 0.826 * x; g = 0.608 + 0.329 * x
    return 2 * M * N / ((M / M1) ** -b + (M / M1) ** g)
def girelli(M, z, c):
    MA = 10 ** (11.83 + 0.18 * z); A = 0.047 * (1 + z) ** -0.40; b = 0.052 * z + 0.92; g = 0.728 * (1 + z) ** -0.16
    return 2 * M * A / ((M / MA) ** -b + (M / MA) ** g)
def virial(M, z, c):                                  # 200 x critical to Bryan & Norman 1998
    x = 0.315 * (1 + z) ** 3 / E(z) ** 2 - 1; D = 18 * math.pi ** 2 + 82 * x - 39 * x * x; R = virial_radius_200c(M, z) / M_PER_KPC; per = M / R ** 3
    r = solve(lambda q: -nfw(q, M, c(M, z), z) / q ** 3, -D / 200 * per, math.log10(R / 2), math.log10(4 * R)); return nfw(r, M, c(M, z), z)
def behroozi(M, z, c):
    m = math.log10(virial(M, z, c)); a = 1 / (1 + z) - 1; n = math.exp(-4 / (1 + z) ** 2)
    e = -1.777 - 0.006 * a * n - 0.119 * a; m1 = 11.514 + (-1.793 * a - 0.251 * z) * n; al = -1.412 + 0.731 * a * n; d = 3.508 + (2.608 * a - 0.043 * z) * n; g = 0.316 + (1.319 * a + 0.279 * z) * n
    F = lambda x: -math.log10(10 ** (al * x) + 1) + d * math.log10(1 + math.exp(x)) ** g / (1 + math.exp(min(700, 10 ** -x)))
    return 10 ** (e + m1 + F(m - m1) - F(0))
RELATIONS = (moster, girelli, behroozi)
halo_of = lambda stars, z, rel=moster, c=duffy: solve(lambda M: rel(M, z, c), stars, 10, 15.6)
def gas_per_star(s, z):                               # z = 0 or 2, star-forming main sequence
    m = math.log10(s); mol = 0.12 - 3.62 * (math.log10(1 + z) - 0.66) ** 2 - 0.35 * (m - 10.7); hi = 0.38 * (m - 10) + 9.634 if z == 0 else 0.32 * (m - 10) + 10.183
    return 10 ** mol + 1.36 * 10 ** (hi - 0.184) / s
stars_of = lambda b, z, gas: solve(lambda s: s * (1 + gas * gas_per_star(s, z)), b, 6, 12.5) if gas else b
def level(R, b, z, gas, rel, c):                      # M_dyn/M_b at fixed baryonic mass b; gas = 0, 0.5 or 1 times the main sequence
    M = halo_of(stars_of(b, z, gas), z, rel, c); return nfw(R, M, c(M, z), z) / b + 1
rise = lambda R, b, gas, rel, c: level(R, b, 2, gas, rel, c) / level(R, b, 0, gas, rel, c)
rises = lambda R, b, gas, rels=RELATIONS: [rise(R, b, gas, r, c) for r in rels for c in CONC]
GALAXIES = (("Sub-L*", 1e10), ("L*", 6e10), ("Giant", 1.5e11))
growth = lambda s: (1 + gas_per_star(s, 2)) / (1 + gas_per_star(s, 0))
boost = lambda y: 1 / (1 - math.exp(-math.sqrt(y)))    # radial acceleration relation, y = g_bar / a0
rar_rise = lambda R, b: boost(G * b / R ** 2 / (A0 / K) / E(2)) / boost(G * b / R ** 2 / (A0 / K))

# ---------------------------------------------------------------- 2. KMOS3D at the measured radius
local = lambda V: 3.75 * math.log10(V) + 2.18
def g_bar(g, a0):
    lo, hi = 1e-9 * g, g
    for _ in range(100):
        x = math.sqrt(lo * hi); lo, hi = (x, hi) if x * boost(x / a0) < g else (lo, x)
    return lo
def offset(z, Re, V, evolving, thin):      # an exponential disc: thin (0.3869), or its mass spread as a sphere, with 0.6454 of it inside 2.2 scale lengths
    Rd = Re / 1.68; R = 2.2 * Rd; a0 = A0 / K * (E(z) if evolving else 1)
    return math.log10(g_bar(V * V / R, a0) * R * (Rd / 0.3869 if thin else R / 0.6454) / G) - local(V)
BINS = {0.9: (4.8, 239, -0.443, 0.04), 2.3: (4.0, 260, -0.27, 0.05)}
SPREADS = {0.9: ((3.0, 7.6), (167, 314)), 2.3: ((2.5, 5.2), (175, 315))}      # 68 per cent ranges of R_e and v_circ,max
BUDGETS = (("statistical only", 0, 0), ("+ local baseline", 0.05 ** 2, 0), ("+ velocity correction", 0.05 ** 2 + 0.10 ** 2, 0), ("baseline shared by the two bins", 0.10 ** 2, 0.05 ** 2), ("both shared", 0, 0.05 ** 2 + 0.10 ** 2))
def joint(predicted, own, shared):
    d = np.array([BINS[z][2] - p for z, p in zip(BINS, predicted)]); cov = np.diag([BINS[z][3] ** 2 + own for z in BINS]) + shared
    return math.sqrt(d @ np.linalg.solve(cov, d))
at_radius = lambda evolving, thin: [offset(z, *BINS[z][:2], evolving, thin) for z in BINS]
far_out = [-math.log10(E(z)) for z in BINS]
def smeared(z, evolving, thin):                        # mean over log-normal spreads in size and speed, 9-point Gauss-Hermite in each
    x, w = np.polynomial.hermite_e.hermegauss(9); w = w / w.sum(); (r0, r1), (v0, v1) = SPREADS[z]; Re, V = BINS[z][:2]
    return sum(a * b * offset(z, Re * (r1 / r0) ** (p / 2), V * (v1 / v0) ** (q / 2), evolving, thin) for p, a in zip(x, w) for q, b in zip(x, w))

# ---------------------------------------------------------------- 3. mock galaxies
CASES = {"as posted": (4.4, 49., 70.), "Uebler Table 1": (4.4 ** 0.5, 30., 49.), "Wisnioski means": (4.4 ** 0.5, 25., 50.)}
def mock(name):
    cut, s1, s2 = CASES[name]; u.V_OVER_SIGMA_CUT = cut; u.SIGMA0_AT_Z_KMS = {0.0: 25., 0.9: s1, 2.3: s2}
    pops = {z: u.generate_population(z, rng=np.random.default_rng(u.SEED + int(round(z * 100)))) for z in (0.9, 2.3)}
    p, d, r = u.grid_search(pops, n_grid=11, verbose=False, criterion="joint")
    p2, d2, r2 = u.refine(pops, p, half_width=0.1, n_grid=11)
    _, d9, _ = u.grid_search(pops, n_grid=11, criterion="per_z_closer", z_focus=0.9, verbose=False)
    d = d2 if r2 < r else d
    return name, (d[0.9], d[2.3], d9[0.9], d9[2.3])

if __name__ == "__main__":
    pool = None if "--quick" in sys.argv else mp.Pool(2)
    runs = pool and pool.map_async(mock, CASES)
    print("1. M_dyn/M_b, z = 2 over z = 0, at fixed baryonic mass. Ours: %.2f" % root_E(2))
    T = {0.0: (1.5e12, 7.5), 2.0: (7.0e11, 3.5)}          # the posted L* halos, paper Table B.2
    for R, want in ((30, 1.07), (100, 0.98), (300, 0.92)): check(f"posted L* halos at {R} kpc", lcdm(R, 2, 6e10, *T[2.0]) / lcdm(R, 0, 6e10, *T[0.0]), want)
    for M, z, want in ((1.5e12, 0, 6.0), (1.0e12, 1, 4.5), (7.0e11, 2, 3.8)): check(f"Duffy concentration of the posted halo at z = {z}", duffy(M, z), want, 1)
    for gas, z, s, m in ((0, 0, 6.0, 3.0), (0, 2, 6.0, 3.3), (1, 0, 5.1, 2.1), (1, 2, 1.8, 1.2)):
        q = stars_of(6e10, z, gas); check(f"L* {'with' if gas else 'without'} gas, z = {z}: stars, 1e10 Msun", q / 1e10, s, 1); check("     its halo, 1e12 Msun", halo_of(q, z) / 1e12, m, 1)
    want = {(0, "Sub-L*"): (3.2, 3.3, 2.3, 3.3), (0, "L*"): (1.8, 1.9, 1.4, 2.1), (0, "Giant"): (2.5, 2.5, 1.1, 2.9), (1, "Sub-L*"): (1.3, 1.3, 1.1, 1.3), (1, "L*"): (1.1, 1.2, 0.9, 1.3), (1, "Giant"): (0.6, 0.7, 0.4, 0.7)}
    for (gas, name), w in want.items():
        b = dict(GALAXIES)[name]; lab = f"{name}, {'main-sequence gas' if gas else 'no gas'}, 100 kpc"
        check_range(lab + ", Moster", rises(100, b, gas, (moster,)), *w[:2], 1); check_range(lab + ", three relations", rises(100, b, gas), *w[2:], 1)
    for name, b in GALAXIES:
        none, half, full = (rises(100, b, k) for k in (0, 0.5, 1)); check(f"{name}: half the gas falls between, for every relation", all(x > y > w for x, y, w in zip(none, half, full)), 1, 0)
    check_range("Sub-L* with half the gas, three relations", rises(100, 1e10, 0.5), 1.6, 1.9, 1); check("Sub-L* gas share at z = 2, per cent", 100 - stars_of(1e10, 2, 1) / 1e8, 92, 0)
    for name, b, lo, hi in (("Sub-L*", 1e10, 53, 93), ("L*", 6e10, 93, 151)): check_range(f"{name}: R200 at z = 2, kpc", [virial_radius_200c(halo_of(stars_of(b, 2, g), 2, r, c), 2) / M_PER_KPC for g in (0, 1) for r in RELATIONS for c in CONC], lo, hi, 0)
    check_range("L* at 30 to 300 kpc, no gas", [x for R in (30, 100, 300) for x in rises(R, 6e10, 0)], 1.3, 2.1, 1); check_range("L* at 30 to 300 kpc, main-sequence gas", [x for R in (30, 100, 300) for x in rises(R, 6e10, 1)], 0.8, 1.4, 1)
    check_range("L* level at z = 2, no gas", [level(100, 6e10, 2, 0, r, c) for r in RELATIONS for c in CONC], 27, 40, 0); check_range("L* level at z = 2, main-sequence gas", [level(100, 6e10, 2, 1, r, c) for r in RELATIONS for c in CONC], 15, 19, 0)
    check("our level there", ours(100, 2, 6e10), 20.86)
    for (name, s), w in zip(GALAXIES, (1.0, 1.2, 1.3)): check(f"{name}: our rise if matched in stars, main-sequence gas", root_E(2) / math.sqrt(growth(s)), w, 1)
    check_range("our rise at 100 kpc from the radial acceleration relation", [rar_rise(100, b) for _, b in GALAXIES], 1.69, 1.73, 2)

    print("\n2. KMOS3D medians at 2.2 disc lengths")
    for (z, (Re, V, obs, s)), wg, wc, wo in zip(BINS.items(), (2.5, 3.5), ((-0.24, -0.12), (-0.34, -0.22)), ((-0.32, -0.20), (-0.54, -0.42))):
        check(f"z = {z}: acceleration in a0", V * V / (2.2 * Re / 1.68) * K / A0, wg, 1)
        for thin, a, b in ((True, wc[0], wo[0]), (False, wc[1], wo[1])):
            check(f"z = {z}, {'thin disc' if thin else 'sphere'}, constant a0", offset(z, Re, V, False, thin), a); check(f"z = {z}, {'thin disc' if thin else 'sphere'}, a0 ~ H(z)", offset(z, Re, V, True, thin), b)
    for z, gap in ((0.9, 0.08), (2.3, 0.20)):
        for thin in (True, False): check(f"gap between the laws at z = {z}", offset(z, *BINS[z][:2], False, thin) - offset(z, *BINS[z][:2], True, thin), gap)
    check("largest shift from the spreads in Table 1", max(abs(smeared(z, ev, t) - offset(z, *BINS[z][:2], ev, t)) for z in BINS for ev in (0, 1) for t in (True, False)), 0.03)
    for (name, own, shared), w in zip(BUDGETS, ((7.6, 6.2, 6.7, 5.3, 8.2), (5.1, 4.3, 4.3, 3.3, 5.1), (2.9, 2.4, 2.4, 1.8, 2.8), (3.1, 2.6, 2.6, 1.9, 2.7), (7.6, 6.1, 6.2, 4.4, 4.7))):
        check(f"joint mismatch, {name}: far-out formula", joint(far_out, own, shared), w[0], 1)
        for (ev, thin), v in zip(((True, True), (True, False), (False, True), (False, False)), w[1:]):
            check(f"     {'a0 ~ H(z)' if ev else 'constant a0'}, {'thin disc' if thin else 'sphere'}", joint(at_radius(ev, thin), own, shared), v, 1)

    if runs:
        print("\n3. Mock galaxies: joint best fit (z = 0.9, 2.3), then best fit to z = 0.9 alone (z = 0.9, 2.3)")
        want = {"as posted": (-0.17, -0.43, -0.29, -0.65), "Uebler Table 1": (-0.17, -0.44, -0.30, -0.76), "Wisnioski means": (-0.17, -0.45, -0.28, -0.77)}
        for name, got in runs.get():
            for lab, g, w in zip(("joint 0.9", "joint 2.3", "best 0.9", "at 2.3"), got, want[name]): check(f"{name}, {lab}", g, w)
        pool.close(); pool.join()
    print("\n" + ("ALL NUMBERS MATCH" if not bad else f"{len(bad)} DO NOT MATCH: " + "; ".join(bad))); sys.exit(bool(bad))
