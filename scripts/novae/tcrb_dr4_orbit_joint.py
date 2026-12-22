"""T CrB in Gaia DR4: is the astrometric orbit the spectroscopic one? EXPLORATORY, written 2026-12-22 after P1-P4 were scored.

P4 finds a photocentre orbit at P = 227.55 d without using the radial velocities. If it is real, its phase must match the
RVs, which the astrometric fit never saw. Then the two together give the inclination and the giant's true orbit.

Conventions: u = argument of latitude of the giant, z = a sin(i) sin(u) (away from us), RV = gamma + K cos(u), so with the
giant's inferior conjunction T_c from orbit.circular_orbit, u = 2 pi (t - T_c)/P - pi/2. The photocentre moves with the
giant, so its Thiele-Innes constants referred to this u must have argument omega = 0 modulo 180 deg.

Stages: (1) phase test; (2) how stable is it? clocks (same transits seen by RVS), noise shared within visits (REML),
leave-one-visit-out, colour / magnitude / acceleration / yearly nuisance terms; (3) joint fit with the phase forced to agree:
alpha, cos i, node by random-walk Metropolis (4 chains, R-hat), the five astrometric parameters marginalised analytically;
visit bootstrap and split halves; (4) why P1 and P3 failed: period error, second harmonic, visit-level errors.
(5) what alpha, K and i say together about the light and the masses. They leave one number free, so no mass is quoted alone.

    python scripts/novae/tcrb_dr4_orbit_joint.py     # ~1 min -> docs/results/tcrb_dr4_orbit_joint.json
"""
from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
from astropy.table import Table

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from celestrium.novae import astrometric_orbit as ao, orbit  # noqa: E402

P0 = 227.5528
DATA = ROOT / "data" / "gaia" / "gaiadr4"
OUT = ROOT / "docs" / "results" / "tcrb_dr4_orbit_joint.json"
T0 = 2455197.5                       # J2010.0 as used for the DR4 epoch times


def _script(name):
    sp = importlib.util.spec_from_file_location(name, ROOT / "scripts" / "novae" / f"{name}.py")
    m = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(m)
    return m


def rv_table(col):
    t = Table.read(DATA / "tcrb_epoch_parameters_rvs_single.ecsv")
    x = {k: np.ma.filled(np.ma.asarray(t[c]).astype(float), np.nan) for k, c in col.items() if k != "ok"}
    ok = np.array([str(v).lower() == "true" for v in t[col["ok"]]]) & np.isfinite(x["v"]) & (x["e"] > 0)
    return x["t"][ok], x["v"][ok], x["e"][ok]


def design(a, Tc, P):
    """Astrometric design with the orbit referred to the giant's argument of latitude."""
    u = 2 * np.pi * (a["t"] - Tc) / P - np.pi / 2
    s, c, tau = np.sin(a["psi"]), np.cos(a["psi"]), (a["t"] - np.median(a["t"])) / 365.25
    M5 = np.stack([s, c, a["f"], s * tau, c * tau], 1)
    X, Y = np.cos(u), np.sin(u)
    return M5, np.stack([X * c, X * s, Y * c, Y * s], 1)          # A, B, F, G


def campbell(A, B, F, G):
    al, ci = ao.thiele_innes(A, B, F, G)
    wpO, wmO = np.arctan2(B - F, A + G), np.arctan2(-B - F, A - G)
    return al, ci, (wpO + wmO) / 2, (wpO - wmO) / 2                # alpha, cos i, omega, Omega (each mod 180 deg)


def wrap180(x):
    return (np.degrees(x) + 90) % 180 - 90


def free_fit(a, sig, Tc, P):
    M5, M4 = design(a, Tc, P)
    M = np.hstack([M5, M4]) / sig[:, None]
    C = np.linalg.inv(M.T @ M)
    b = C @ (M.T @ (a["w"] / sig))
    return b, C, float(np.sum((a["w"] / sig - M @ b) ** 2))


def joint(a, sig, Tc, P, n=30000, seed=3):
    """Posterior of (alpha, cos i, Omega) with omega = 0 at the RV phase; flat priors; 5 linear parameters marginalised."""
    M5, M4 = design(a, Tc, P)
    W5, W4, y = M5 / sig[:, None], M4 / sig[:, None], a["w"] / sig
    Q, _ = np.linalg.qr(W5)
    y1, W1 = y - Q @ (Q.T @ y), W4 - Q @ (Q.T @ W4)
    H, g, y2 = W1.T @ W1, W1.T @ y1, float(y1 @ y1)

    def ti(p):
        al, ci, Om = p
        return al * np.array([np.cos(Om), np.sin(Om), -np.sin(Om) * ci, np.cos(Om) * ci])

    def lnp(p):
        if not (0 < p[0] < 5 and -1 <= p[1] <= 1):
            return -np.inf
        q = ti(p)
        return -0.5 * (y2 - 2 * q @ g + q @ H @ q)

    best = max(((lnp((al, ci, Om)), al, ci, Om) for al in np.linspace(.1, .9, 17) for ci in np.linspace(-.95, .95, 20)
                for Om in np.linspace(0, 2 * np.pi, 37)[:-1]))
    rng = np.random.default_rng(seed)
    chains = []
    for _ in range(4):
        p = np.array(best[1:]) + rng.normal(size=3) * (.03, .05, .05)
        L, ch, step = lnp(p), [], np.array([.035, .07, .08])
        for k in range(n):
            q = p + rng.normal(size=3) * step
            Lq = lnp(q)
            if np.log(rng.uniform()) < Lq - L:
                p, L = q, Lq
            ch.append(p)
        chains.append(ch[n // 5:])
    c = np.array(chains)
    m, v = c.mean(1), c.var(1, ddof=1)
    N = c.shape[1]
    rhat = np.sqrt(((N - 1) / N * v.mean(0) + m.var(0, ddof=1)) / v.mean(0))
    lp = best[0]
    s = c.reshape(-1, 3)
    mode = max(lp, max(lnp(q) for q in s[::50]))
    return s, rhat, -2 * mode


def q3(x, nd=3):
    a, b, c = np.percentile(x, [16, 50, 84])
    return [round(float(b), nd), round(float(b - a), nd), round(float(c - b), nd)]


def rv_harmonic(t, v, e, P, n_h):
    ph = 2 * np.pi * (t - np.median(t)) / P
    X = np.column_stack([np.ones_like(t)] + [f(k * ph) for k in range(1, n_h + 1) for f in (np.cos, np.sin)])
    W = X / e[:, None]
    C = np.linalg.inv(W.T @ W)
    b = C @ (W.T @ (v / e))
    return b, C, float(np.sum(((v - X @ b) / e) ** 2))


def main():
    S = _script("tcrb_dr4_astrometry")
    R = _script("tcrb_gaia_dr4")
    a, meta = S.load(DATA / "tcrb_epoch_astrometry.ecsv")
    t, v, e = rv_table(R.RV_COLS)
    res = {"label": "EXPLORATORY: written after P1-P4 were scored", "script": "scripts/novae/tcrb_dr4_orbit_joint.py"}

    # ---- (4) the RVs: why P1 and P3 failed
    rv = orbit.circular_orbit(t, v, e, P0)
    s = np.sqrt(e ** 2 + rv["jitter"] ** 2)
    grid = np.linspace(222, 233, 2201)
    chi = np.array([orbit._fit_fixed(t, v, s, p, np.median(t))[2] for p in grid])
    k = int(np.argmin(chi))
    inside = grid[chi < chi[k] + 1]
    b1, C1, c1 = rv_harmonic(t, v, s, P0, 1)
    b2, C2, c2 = rv_harmonic(t, v, s, P0, 2)
    K2 = np.hypot(b2[3], b2[4])
    resid = v - np.column_stack([np.ones_like(t), np.cos(2*np.pi*(t-np.median(t))/P0), np.sin(2*np.pi*(t-np.median(t))/P0)]) @ b1
    rng = np.random.default_rng(0)
    vis = np.cumsum(np.r_[True, np.diff(np.sort(t)) > 2])[np.argsort(np.argsort(t))]
    Kb, Pb = [], []
    for _ in range(300):                                          # visits resampled: transits minutes apart share noise
        pick = np.concatenate([np.flatnonzero(vis == q) for q in rng.choice(np.unique(vis), len(np.unique(vis)))])
        bb = rv_harmonic(t[pick], v[pick], s[pick], P0, 1)[0]
        Kb.append(np.hypot(bb[1], bb[2]))
        Pb.append(grid[::20][np.argmin([orbit._fit_fixed(t[pick], v[pick], s[pick], p, np.median(t))[2] for p in grid[::20]])])
    res["rv"] = {"n": len(t), "n_visits": int(vis.max()), "K": [round(rv["K"], 3), round(rv["K_err"], 3)],
                 "K_err_visit_bootstrap": round(float(np.std(Kb)), 3),
                 "period_free": [round(float(grid[k]), 2), round(float((inside.max() - inside.min()) / 2), 2)],
                 "period_err_visit_bootstrap": round(float(np.std(Pb)), 2),
                 "literature_period_delta_chi2": round(float(np.interp(P0, grid, chi) - chi[k]), 2),
                 "first_harmonic_with_second_fitted": round(float(np.hypot(b2[1], b2[2])), 3),
                 "second_harmonic_kms": [round(float(K2), 3), round(float(np.sqrt((C2[3, 3] + C2[4, 4]) / 2)), 3)],
                 "delta_chi2_second_harmonic_2dof": round(c1 - c2, 2),
                 "equivalent_eccentricity_upper": round(float(K2 / rv["K"]), 4),
                 "residual_rms_kms": round(float(np.std(resid)), 3)}

    # ---- (1) phase test
    r = ao.fit(a["t"], a["psi"], a["f"], a["w"], a["s"], P0)
    sig = np.sqrt(a["s"] ** 2 + r.jitter_mas ** 2)
    # DR4 epoch times are days since J2010.0, not JD. Subtracting T0 from them again moves the phase by 16.6 d (26 deg),
    # which the first version did; tcrb_dr4_phase_controls.py caught it.
    Tc = rv["T_conj_giant"] - (T0 if t.max() > 1e5 else 0.0)
    Tc += round((np.median(a["t"]) - Tc) / P0) * P0
    b, C, chi_free = free_fit(a, sig, Tc, P0)
    d = np.random.default_rng(1).multivariate_normal(b[5:9], C[5:9, 5:9], 40000)
    al, ci, om, Om = campbell(*b[5:9])
    dm = campbell(*d.T)
    w0 = float(wrap180(om)); wd = wrap180(dm[2] - om)
    res["phase_test"] = {"omega_deg_expected_0": [round(w0, 1), round(float(np.std(wd)), 1)],
                         "offset_days": round(w0 / 360 * P0, 1), "chance_of_match_this_close": round(abs(w0) / 90, 3)}

    # ---- (2) how stable is the phase?
    from scipy import optimize
    from celestrium.novae import tcrb
    order = np.argsort(a["t"])
    a = {kk: vv[order] for kk, vv in a.items()}
    sig = sig[order]
    av = np.cumsum(np.r_[True, np.diff(a["t"]) > 2])
    tr = t if t.max() < 1e5 else t - T0
    near = np.array([np.min(np.abs(a["t"] - x)) for x in tr]) * 1440

    def omega(m=slice(None), extra=None):
        x = {kk: vv[m] for kk, vv in a.items()}
        M5, M4 = design(x, Tc, P0)
        M = np.hstack([M5, M4] + ([] if extra is None else [extra[m]])) / sig[m][:, None]
        CC = np.linalg.inv(M.T @ M)
        bb = CC @ (M.T @ (x["w"] / sig[m]))
        dd = np.random.default_rng(1).multivariate_normal(bb[5:9], CC[5:9, 5:9], 8000)
        w = float(wrap180(campbell(*bb[5:9])[2]))
        return [round(w, 1), round(float(np.std(wrap180(campbell(*dd.T)[2] - np.radians(w)))), 1)]

    def reml(q):
        jt, jv = np.exp(q)
        L = np.linalg.cholesky(np.diag(a["s"] ** 2 + jt ** 2) + jv ** 2 * (av[:, None] == av[None, :]))
        W, y = np.linalg.solve(L, np.hstack(design(a, Tc, P0))), np.linalg.solve(L, a["w"])
        N = np.linalg.inv(W.T @ W)
        return 0.5 * (float(np.sum((y - W @ (N @ (W.T @ y))) ** 2)) + 2 * np.log(np.diag(L)).sum() - np.linalg.slogdet(N)[1])

    best = min((optimize.minimize(reml, x0, method="Nelder-Mead") for x0 in ([-2, -2], [-3, -2], [-2, -4])), key=lambda z: z.fun)
    g = tcrb.load_gaia_epoch(DATA / "tcrb_epoch.ecsv")
    band = {}
    for bn in ("G", "BP", "RP"):
        o = np.argsort(g[bn]["jd"])
        band[bn] = np.interp(a["t"], g[bn]["jd"][o] - T0, g[bn]["mag"][o])
    sn, cs, tau = np.sin(a["psi"]), np.cos(a["psi"]), (a["t"] - np.median(a["t"])) / 365.25
    yr = 2 * np.pi * a["t"] / 365.25
    col = band["BP"] - band["RP"]
    loo = np.array([omega(av != q)[0] for q in np.unique(av)])
    dense = [q for q in np.unique(av) if (av == q).sum() > 15]
    res["phase_checks"] = {
        "rv_transits_within_1_min_of_an_astrometric_one": [int((near < 1).sum()), len(tr)],
        "jitter_per_transit_mas": round(float(np.exp(best.x[0])), 3), "jitter_shared_within_visit_mas": round(float(np.exp(best.x[1])), 3),
        "omega_leave_one_visit_out_range": [float(loo.min()), float(loo.max())],
        "omega_without_dense_visits": omega(~np.isin(av, dense)),
        "omega_with_colour_and_magnitude_terms": omega(extra=np.stack([np.ones(len(col)), band["G"] - band["G"].mean(), col - col.mean()], 1)),
        "omega_with_acceleration": omega(extra=np.stack([sn * tau ** 2, cs * tau ** 2], 1)),
        "omega_with_yearly_term": omega(extra=np.stack([sn * np.cos(yr), cs * np.cos(yr), sn * np.sin(yr), cs * np.sin(yr)], 1))}

    # ---- (3) joint fit
    post, rhat, chi_j = joint(a, sig, Tc, P0)
    res["free_orbit"] = {"alpha_mas": q3(dm[0]), "inclination_deg": q3(np.degrees(np.arccos(dm[1]))), "chi2": round(chi_free, 1)}
    res["joint_orbit"] = {"alpha_mas": q3(post[:, 0]), "inclination_deg": q3(np.degrees(np.arccos(post[:, 1])), 1), "node_deg": q3(np.degrees(post[:, 2]), 1),
                          "delta_chi2_vs_free_1dof": round(chi_j - chi_free, 1),
                          "rhat": [round(float(x), 4) for x in rhat], "jitter_mas": round(r.jitter_mas, 3)}

    ids = np.unique(av)
    boot = []
    for z in range(150):
        pick = np.concatenate([np.flatnonzero(av == q) for q in rng.choice(ids, len(ids))])
        x = {kk: vv[pick] for kk, vv in a.items()}
        p, _, _ = joint(x, sig[pick], Tc, P0, n=1500, seed=z)
        boot.append((np.median(p[:, 0]), np.degrees(np.arccos(np.median(p[:, 1])))))
    boot = np.array(boot)
    res["visit_bootstrap"] = {"n_visits": int(len(ids)), "alpha_sd": round(float(boot[:, 0].std()), 3),
                              "inclination_sd_deg": round(float(boot[:, 1].std()), 1),
                              "inclination_16_84": [round(float(x), 1) for x in np.percentile(boot[:, 1], [16, 84])]}
    half = a["t"] < np.median(a["t"])
    res["splits"] = {}
    for name, m in (("first_half", half), ("second_half", ~half), ("odd_visits", av % 2 == 1), ("even_visits", av % 2 == 0)):
        x = {kk: vv[m] for kk, vv in a.items()}
        p, _, _ = joint(x, sig[m], Tc, P0, n=6000)
        res["splits"][name] = {"n": int(m.sum()), "alpha": q3(p[:, 0]), "i": q3(np.degrees(np.arccos(p[:, 1])), 1)}

    # ---- (5) light and masses
    n = len(post)
    Kd = rng.normal(rv["K"], max(rv["K_err"], np.std(Kb)), n)
    plx = rng.normal(*meta["five_parameter_check"]["parallax"][:2], n)
    ci = np.cos(np.radians(np.clip(np.degrees(np.arccos(post[:, 1])) + rng.choice(boot[:, 1] - np.median(boot[:, 1]), n), 1, 179)))
    sini = np.sqrt(1 - ci ** 2)
    ag = Kd * P0 * 86400 / (2 * np.pi) / sini / 1.495978707e8                # the giant's orbit [AU]
    ratio = post[:, 0] / plx / ag                                            # = 1 - beta/B
    fm = np.array([orbit.mass_function(P0, k) for k in (rv["K"],)])[0] * (Kd / rv["K"]) ** 3 / sini ** 3
    mw = {}
    for mg in (0.7, 0.93, 1.12):
        m = np.full(n, 1.3)
        for _ in range(60):
            m = (fm * (m + mg) ** 2) ** (1 / 3)
        mw[f"M_WD_if_giant_{mg}"] = q3(m, 2)
    res["light_and_masses"] = {
        "mass_function_Msun": round(orbit.mass_function(P0, rv["K"]), 4), "inclination_deg_with_visit_scatter": q3(np.degrees(np.arccos(ci)), 1),
        "giant_orbit_AU": q3(ag), "photocentre_orbit_AU": q3(post[:, 0] / plx), "photocentre_over_giant": q3(ratio),
        "hot_light_fraction_G_if_1.35_and_0.93": q3((1 - ratio) * 1.35 / (1.35 + 0.93)), **mw,
        "note": "photocentre/giant = 1 - beta/B, beta the hot light fraction in G, B the white dwarf's mass fraction: one free number"}
    OUT.write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
