"""EXP-2026-05, hard-band arm: do 2.3-5 keV sources with an AGN-coloured CatWISE counterpart stay uniform into the plane?

The 30 Nov first look showed the 0.2-2.3 keV Main catalogue losing 44 % of its density at |b| < 5 deg to Galactic gas,
so dipole.md asks for the eRASS1 Hard catalogue. It is small (5,466 sources, Merloni+ 2024), so the whole match runs
over TAP. Gates Z1-Z3 are those registered on 2026-11-30. The rules below were fixed on 2026-12-22, before any match:

  * sample: erass1hard at HEASARC, l > 180 deg, point-like (extent likelihood 0), hard detection likelihood >= 12;
    regions within 5 deg of the LMC and 3 deg of the SMC removed (area removed too, by random points);
  * AGN: a CatWISE2020 source within 3 sigma of the X-ray position (sigma = error_radius (+) 0.5") with W1-W2 >= 0.5 and
    W1 < 15.0, not a star (Gaia parallax/error > 5 within 2");
  * false matches: the same rule at positions shifted by 1-3 arcmin, 8 shifts per source; Z1 = shifted rate / real rate;
  * density: (matches - expected false matches) per deg^2, relative to 40 < |b| < 60. eRASS1 depth follows ecliptic
    latitude, so each bin is also compared with a prediction from the ecliptic-latitude profile measured at |b| > 30;
  * errors: 200 bootstrap resamplings of HEALPix nside-8 patches (7.3 deg);
  * Z3: rank correlation of per-patch AGN density with CatWISE source density inside |b| < 20, |rho| < 0.1 required.

    python scripts/dipole/zoa_erass1_hard.py fetch     # HEASARC + IRSA (CatWISE, Gaia DR3) -> data/dipole/zoa/hard_*.ecsv
    python scripts/dipole/zoa_erass1_hard.py veto      # the Gaia step of fetch alone
    python scripts/dipole/zoa_erass1_hard.py analyse   # -> docs/results/p1_zoa_erass1_hard.json
"""
from __future__ import annotations

import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "dipole" / "zoa"
RES = ROOT / "docs" / "results" / "p1_zoa_erass1_hard.json"
BINS = [(0, 5), (5, 10), (10, 15), (15, 20), (20, 30), (30, 40), (40, 60), (60, 90)]
CONTROL = (40, 60)
N_SHIFT, W1_MAX, COLOUR = 8, 15.0, 0.5
CLOUDS = [(280.47, -32.89, 5.0), (302.81, -44.33, 3.0)]        # LMC, SMC: l, b, radius [deg]


def sep_deg(l1, b1, l2, b2):
    l1, b1, l2, b2 = map(np.radians, (l1, b1, l2, b2))
    return np.degrees(np.arccos(np.clip(np.sin(b1) * np.sin(b2) + np.cos(b1) * np.cos(b2) * np.cos(l1 - l2), -1, 1)))


def in_area(l, b):
    ok = (l % 360) > 180
    for lc, bc, r in CLOUDS:
        ok &= sep_deg(l, b, lc, bc) > r
    return ok


def fetch():
    import pyvo
    from astropy.table import Table, vstack
    OUT.mkdir(parents=True, exist_ok=True)
    hs = pyvo.dal.TAPService("https://heasarc.gsfc.nasa.gov/xamin/vo/tap")
    x = hs.search("SELECT name, ra, dec, lii, bii, error_radius, extent_likelihood, b3_detect_likelihood, b3_flux, "
                  "b3_exposure, srcpos_snr_flag, srcpos_bps_flag, srcpos_scl_flag, srcpos_lga_flag, srcpos_gc_flag "
                  "FROM erass1hard", maxrec=20000).to_table()
    x.write(OUT / "hard_xray.ecsv", overwrite=True)
    x = select(x)
    rng = np.random.default_rng(5)
    ra, dec, rad = (np.asarray(x[c], float) for c in ("ra", "dec", "error_radius"))
    rad = 3 * np.hypot(rad, 0.5)
    rows = []
    for k in range(N_SHIFT + 1):
        d = np.zeros(len(x)) if k == 0 else rng.uniform(1, 3, len(x)) / 60
        pa = rng.uniform(0, 2 * np.pi, len(x))
        rows.append(Table({"xid": np.arange(len(x)), "shift": np.full(len(x), k),
                           "xra": (ra + d * np.sin(pa) / np.cos(np.radians(dec))) % 360, "xdec": dec + d * np.cos(pa),
                           "rad": rad / 3600}))
    pos = vstack(rows)
    pos.write(OUT / "hard_positions.ecsv", overwrite=True)
    irsa = pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP")
    def one(k):                                    # one upload per shift keeps every job short
        r = irsa.run_sync("SELECT u.xid, u.shift, c.ra, c.dec, c.w1mpro, c.w2mpro FROM catwise_2020 AS c, "
                          "TAP_UPLOAD.pos AS u WHERE CONTAINS(POINT('ICRS', c.ra, c.dec), "
                          "CIRCLE('ICRS', u.xra, u.xdec, u.rad)) = 1",
                          uploads={"pos": pos[pos["shift"] == k]}, maxrec=2000000).to_table()
        print("shift", k, "CatWISE sources in the cones:", len(r), flush=True)
        return r

    with ThreadPoolExecutor(3) as ex:
        got = list(ex.map(one, range(N_SHIFT + 1)))
    m = vstack(got, metadata_conflicts="silent")
    m.write(OUT / "hard_catwise.ecsv", overwrite=True)
    veto()


def veto():
    """Flag candidates that are Gaia stars: parallax/error > 5 within 2 arcsec. Gaia DR3 at IRSA, the fallback the plan
    allows: on 22 Dec 2026 the ESA archive aborted or refused (503) the DR4 upload joins. DR3 also avoids DR4's known
    issue of null parallaxes in gaia_source for ~3 million binaries, which this cut would silently pass."""
    import pyvo
    from astropy.table import Table
    m = Table.read(OUT / "hard_catwise.ecsv")
    c = m[agn_colour(m)]
    up = Table({"i": np.arange(len(c)), "cra": np.asarray(c["ra"], float), "cdec": np.asarray(c["dec"], float)})
    svc = pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP")

    def one(part):
        return svc.run_sync("SELECT u.i, g.parallax, g.parallax_error FROM gaia_dr3_source AS g, TAP_UPLOAD.pos AS u "
                            "WHERE CONTAINS(POINT('ICRS', g.ra, g.dec), "
                            f"CIRCLE('ICRS', u.cra, u.cdec, {2/3600:.8f})) = 1",
                            uploads={"pos": part}, maxrec=200000).to_table()

    star = np.zeros(len(c), bool)
    with ThreadPoolExecutor(3) as ex:
        for g in ex.map(one, [up[k:k + 950] for k in range(0, len(up), 950)]):
            plx, err = (np.ma.filled(np.ma.asarray(g[k]).astype(float), np.nan) for k in ("parallax", "parallax_error"))
            star[np.asarray(g["i"], int)[np.nan_to_num(plx / err) > 5]] = True
    c["gaia_star"] = star
    c.write(OUT / "hard_agn.ecsv", overwrite=True)
    print("AGN-coloured candidates:", len(c), "stars among them:", int(star.sum()))


def agn_colour(m):
    w1, w2 = (np.ma.filled(np.ma.asarray(m[k]).astype(float), np.nan) for k in ("w1mpro", "w2mpro"))
    return (w1 - w2 >= COLOUR) & (w1 < W1_MAX)


def select(x):
    ok = (np.asarray(x["extent_likelihood"], float) == 0) & (np.asarray(x["b3_detect_likelihood"], float) >= 12)
    return x[ok & in_area(np.asarray(x["lii"], float), np.asarray(x["bii"], float))]


def analyse():
    from astropy.coordinates import SkyCoord
    from astropy.table import Table
    from astropy_healpix import HEALPix
    from scipy.stats import spearmanr
    x = select(Table.read(OUT / "hard_xray.ecsv"))
    m, c = Table.read(OUT / "hard_catwise.ecsv"), Table.read(OUT / "hard_agn.ecsv")
    l, b = np.asarray(x["lii"], float), np.asarray(x["bii"], float)
    n = len(x)
    c = c[~np.asarray(c["gaia_star"], bool)]
    hit = np.zeros((N_SHIFT + 1, n), bool)
    hit[np.asarray(c["shift"], int), np.asarray(c["xid"], int)] = True
    real, false = hit[0].astype(float), hit[1:].mean(axis=0)

    rng = np.random.default_rng(1)                    # area and ecliptic profile from random points on the half-sky
    N = 3_000_000
    rb, rl = np.degrees(np.arcsin(rng.uniform(-1, 1, N))), rng.uniform(180, 360, N)
    keep = in_area(rl, rb)
    rl, rb = rl[keep], rb[keep]
    dA = 20626.48 / N                                 # deg^2 per random point (half sky)
    hp = HEALPix(8, "nested", frame="galactic")
    pix = lambda L, B: hp.skycoord_to_healpix(SkyCoord(L, B, unit="deg", frame="galactic"))
    ecl = lambda L, B: SkyCoord(L, B, unit="deg", frame="galactic").barycentrictrueecliptic.lat.deg
    ps, pr = pix(l, b), pix(rl, rb)
    es, er = np.abs(ecl(l, b)), np.abs(ecl(rl, rb))
    ebins = np.degrees(np.arcsin(np.linspace(0, 1, 9)))
    ebins[-1] = 90.01
    ks, kr = np.digitize(es, ebins) - 1, np.digitize(er, ebins) - 1
    npix = hp.npix

    def per_pix(w, p, sel):
        return np.bincount(p[sel], weights=None if w is None else w[sel], minlength=npix).astype(float)

    sb = [(np.abs(b) >= lo) & (np.abs(b) < hi) for lo, hi in BINS]
    rbn = [(np.abs(rb) >= lo) & (np.abs(rb) < hi) for lo, hi in BINS]
    quantities = {"xray": np.ones(n), "agn": real - false, "real": real, "false": false}
    S = {q: np.array([per_pix(w, ps, s) for s in sb]) for q, w in quantities.items()}
    A = np.array([per_pix(None, pr, s) for s in rbn]) * dA
    hi30, rhi30 = np.abs(b) > 30, np.abs(rb) > 30
    Es = {q: np.array([per_pix(quantities[q], ps, hi30 & (ks == k)) for k in range(8)]) for q in ("xray", "agn")}
    Ea = np.array([per_pix(None, pr, rhi30 & (kr == k)) for k in range(8)]) * dA
    Aek = np.array([[per_pix(None, pr, s & (kr == k)) for k in range(8)] for s in rbn]) * dA
    ic = BINS.index(CONTROL)

    def stats(wt):
        out = {}
        for q in ("xray", "agn"):
            dens = (S[q] @ wt) / (A @ wt)
            prof = (Es[q] @ wt) / np.maximum(Ea @ wt, 1e-9)
            pred = np.einsum("bkp,p,k->b", Aek, wt, prof) / (A @ wt)
            out[q] = (dens, dens / dens[ic], dens / pred)
        out["false"] = (S["false"] @ wt) / np.maximum(S["real"] @ wt, 1e-9)
        return out

    used = np.flatnonzero(A.sum(axis=0) > 0)
    base = stats(np.ones(npix))
    boot = []
    for _ in range(200):
        boot.append(stats(np.bincount(rng.choice(used, len(used)), minlength=npix).astype(float)))
    sd = lambda f: np.std([f(z) for z in boot], axis=0)
    rows = []
    for i, (lo, hi) in enumerate(BINS):
        r = {"abs_b": [lo, hi], "area_deg2": round(float(A[i].sum()), 1), "n_xray": int(sb[i].sum()),
             "n_agn_raw": int(real[sb[i]].sum()), "false_expected": round(float(false[sb[i]].sum()), 1),
             "false_fraction": [round(float(base["false"][i]), 3), round(float(sd(lambda z: z["false"][i])), 3)],
             "median_hard_exposure_s": round(float(np.median(np.asarray(x["b3_exposure"], float)[sb[i]])), 1)}
        for q in ("xray", "agn"):
            for name, j in (("per_deg2", 0), ("ratio_to_control", 1), ("ratio_to_ecliptic_model", 2)):
                r[f"{q}_{name}"] = [round(float(base[q][j][i]), 4), round(float(sd(lambda z: z[q][j][i])), 4)]
        rows.append(r)

    low = np.abs(b) < 10                                                                   # Z1
    z1 = float(false[low].sum() / real[low].sum())
    w = m[(np.asarray(m["shift"], int) > 0)]                                               # Z3: local CatWISE density
    pos = Table.read(OUT / "hard_positions.ecsv")
    cone = np.bincount(np.asarray(w["xid"], int), minlength=n) / (
        N_SHIFT * np.pi * (np.asarray(pos["rad"][:n], float) ** 2))
    p20 = np.abs(b) < 20
    ap = (A[:4].sum(axis=0))
    good = np.flatnonzero(ap > 20)
    agn_p = np.array([(real - false)[p20 & (ps == p)].sum() / ap[p] for p in good])
    cw_p = np.array([np.median(cone[p20 & (ps == p)]) if (p20 & (ps == p)).any() else np.nan for p in good])
    fin = np.isfinite(cw_p)
    rho, prho = spearmanr(agn_p[fin], cw_p[fin])
    uniform = [r["abs_b"][0] for r in rows if abs(r["agn_ratio_to_ecliptic_model"][0] - 1) <= 0.10]
    res = {"experiment": "EXP-2026-05 hard-band arm", "sample": "erass1hard (Merloni+2024), 2.3-5 keV", "n_selected": n,
           "rules": {"colour": COLOUR, "W1_max": W1_MAX, "shifts": N_SHIFT, "control_abs_b": CONTROL}, "bins": rows,
           "Z1_false_fraction_absb_lt_10": round(z1, 3), "Z1_pass": z1 < 0.2,
           "Z2_bins_within_10pct_of_ecliptic_model_abs_b_from": uniform,
           "Z3_spearman_rho": round(float(rho), 3), "Z3_p": float(prho), "Z3_n_patches": int(fin.sum()),
           "Z3_pass": abs(float(rho)) < 0.1}
    RES.write_text(json.dumps(res, indent=1, default=float))
    print(f"{'|b|':>7} {'nX':>5} {'nAGN':>5} {'false':>6} {'X/ecl':>13} {'AGN/deg2':>16} {'AGN/ctrl':>13} {'AGN/ecl':>13}")
    for r in rows:
        f = lambda k: f"{r[k][0]:.3f}±{r[k][1]:.3f}"
        print(f"{r['abs_b'][0]:3d}-{r['abs_b'][1]:<3d} {r['n_xray']:5d} {r['n_agn_raw']:5d} {r['false_fraction'][0]:6.3f} "
              f"{f('xray_ratio_to_ecliptic_model'):>13} {f('agn_per_deg2'):>16} {f('agn_ratio_to_control'):>13} "
              f"{f('agn_ratio_to_ecliptic_model'):>13}")
    print({k: v for k, v in res.items() if k.startswith("Z")})


if __name__ == "__main__":
    {"fetch": fetch, "veto": veto, "analyse": analyse}[sys.argv[1]]()
