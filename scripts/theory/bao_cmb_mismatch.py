"""T7 pilot: where does the DESI DR2 BAO vs CMB mismatch come from? (exploratory, not pre-registered)

Public inputs only: the 13 DESI DR2 BAO distances with their covariance (CobayaSampler/bao_data) and DESI's compressed CMB prior
on (theta*, w_b, w_bc) (arXiv:2503.14738, eqs 35-36). Fits flat LCDM and w0waCDM, then repeats without each redshift bin in turn.
Checks itself against DESI's published numbers first (Om 0.2975 +/- 0.0086 for BAO alone; delta chi2 -8.0 for w0wa with this prior).

Approximations: r_d from DESI's fitting formula; theta* from the Hu & Sugiyama (1996) z* formula, rescaled once so that Planck 2018's
best fit returns its published theta*; massive neutrinos (0.06 eV) as matter. Sigmas are the two-parameter Wilks conversion.

    python scripts/theory/bao_cmb_mismatch.py        # about a minute; writes docs/results/t7_bao_cmb_mismatch.json
"""
import json
import sys
import urllib.request
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy import optimize
from scipy.stats import chi2, norm

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / "data" / "bao"
URL = "https://raw.githubusercontent.com/CobayaSampler/bao_data/master/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_"
OUT = ROOT / "docs" / "results" / "t7_bao_cmb_mismatch.json"
CKMS, NEFF, MNU, OGH2 = 299792.458, 3.044, 0.06, 2.473e-5
CMB = np.array([0.01041, 0.02223, 0.14208])                  # theta*, w_b, w_bc
CMB_INV = np.linalg.inv(1e-9 * np.array([[0.006621, 0.12444, -1.1929], [0.12444, 21.344, -94.001], [-1.1929, -94.001, 1488.4]]))
BBN = (0.02218, 0.00055)                                     # w_b prior for BAO alone
PLANCK = (0.6736, 0.02237, 0.14237, 0.0104110)               # h, w_b, w_bc, theta* (Planck 2018 TTTEEE+lowE+lensing)
GL = np.polynomial.legendre.leggauss(80)


def load():
    D.mkdir(parents=True, exist_ok=True)
    for k in ("mean", "cov"):
        f = D / f"desi_dr2_{k}.txt"
        if not f.exists():
            f.write_bytes(urllib.request.urlopen(URL + k + ".txt", timeout=60).read())
    rows = [ln.split() for ln in (D / "desi_dr2_mean.txt").read_text().splitlines() if ln and not ln.startswith("#")]
    return (np.array([float(r[0]) for r in rows]), np.array([float(r[1]) for r in rows]), [r[2][:2] for r in rows],
            np.loadtxt(D / "desi_dr2_cov.txt"))


def integral(f, a, b):
    return (b - a) / 2 * np.sum(GL[1] * f((GL[0] + 1) / 2 * (b - a) + a))


def E(z, h, wm, w0, wa, mnu=MNU):
    a = 1 / (1 + z)
    Om, Or = (wm + mnu / 93.14) / h ** 2, OGH2 * (1 + 0.2271 * NEFF) / h ** 2
    return np.sqrt(Om * a ** -3 + Or * a ** -4 + (1 - Om - Or) * a ** (-3 * (1 + w0 + wa)) * np.exp(-3 * wa * (1 - a)))


def r_drag(wb, wm):
    return 147.05 * (wb / 0.02236) ** -0.13 * (wm / 0.1432) ** -0.23 * (NEFF / 3.04) ** -0.1


def z_star(wb, wm):
    g1 = 0.0783 * wb ** -0.238 / (1 + 39.5 * wb ** 0.763)
    return 1048 * (1 + 0.00124 * wb ** -0.738) * (1 + g1 * wm ** (0.560 / (1 + 21.1 * wb ** 1.81)))


def r_star(zs, h, wb, wm):
    def f(y):
        a = np.exp(y)
        return CKMS / (np.sqrt(3 * (1 + 3 * wb / (4 * OGH2) * a)) * a * 100 * h * E(1 / a - 1, h, wm, -1, 0, 0))
    y = np.linspace(np.log(1e-9), -np.log(1 + zs), 7)
    return sum(integral(f, p, q) for p, q in zip(y[:-1], y[1:]))


def D_M(z, h, wm, w0, wa):
    y = np.linspace(0, np.log(1 + z), 4)
    return sum(integral(lambda u: np.exp(u) * CKMS / (100 * h * E(np.exp(u) - 1, h, wm, w0, wa)), p, q) for p, q in zip(y[:-1], y[1:]))


def theta_star(h, wb, wm, w0, wa):
    zs = z_star(wb, wm)
    return r_star(zs, h, wb, wm) / D_M(zs, h, wm, w0, wa)


THETA_CAL = PLANCK[3] / theta_star(*PLANCK[:3], -1, 0)


def cost(p, data, keep, cmb):
    z, d, q, C = data
    h, wb, wm = p[:3]
    w0, wa = p[3:] if len(p) == 5 else (-1, 0)
    if not (0.4 < h < 1 and 0.015 < wb < 0.03 and 0.08 < wm < 0.25 and w0 + wa < 0.3):
        return 1e6
    model = []
    for zz, k in zip(z[keep], [q[i] for i in keep]):
        dm, dh = D_M(zz, h, wm, w0, wa), CKMS / (100 * h * E(zz, h, wm, w0, wa))
        model.append({"DM": dm, "DH": dh, "DV": (zz * dm * dm * dh) ** (1 / 3)}[k] / r_drag(wb, wm))
    r = np.array(model) - d[keep]
    x = r @ np.linalg.solve(C[np.ix_(keep, keep)], r)
    if cmb:
        v = np.array([THETA_CAL * theta_star(h, wb, wm, w0, wa), wb, wm]) - CMB
        return x + v @ CMB_INV @ v
    return x + ((wb - BBN[0]) / BBN[1]) ** 2


def fit(data, keep, cmb, wcdm):
    starts = [[.68, .0222, .142, -.8, -.6], [.66, .0222, .142, -.5, -1.5]] if wcdm else [[.68, .0222, .142]]
    opt = dict(xatol=1e-6, fatol=1e-4, maxiter=6000, maxfev=6000)
    return min((optimize.minimize(cost, s, args=(data, keep, cmb), method="Nelder-Mead", options=opt) for s in starts), key=lambda r: r.fun)


def case(drop):
    data = load()
    z = data[0]
    keep = np.arange(len(z)) if drop is None else np.where(z != drop)[0]

    def sigma(dx):
        return float(norm.isf(chi2.sf(max(dx, 0), 2) / 2))

    def om(p):
        return float((p[2] + MNU / 93.14) / p[0] ** 2)

    b, j, w = fit(data, keep, False, False), fit(data, keep, True, False), fit(data, keep, True, True)
    return {"dropped_z": drop, "n": len(keep), "Om_bao": round(om(b.x), 4), "chi2_bao": round(b.fun, 2), "Om_bao_cmb": round(om(j.x), 4),
            "chi2_bao_cmb": round(j.fun, 2), "mismatch_dchi2": round(j.fun - b.fun, 2), "mismatch_sigma": round(sigma(j.fun - b.fun), 2),
            "w0": round(float(w.x[3]), 3), "wa": round(float(w.x[4]), 3), "w0wa_dchi2": round(j.fun - w.fun, 2),
            "w0wa_sigma": round(sigma(j.fun - w.fun), 2)}


def main():
    z = load()[0]
    with ProcessPoolExecutor(4) as ex:
        rows = list(ex.map(case, [None] + [float(u) for u in np.unique(z)]))
    ref = {"Om_bao": 0.2975, "Om_bao_err": 0.0086, "w0wa_dchi2": 8.0, "source": "DESI DR2, arXiv:2503.14738"}
    ok = abs(rows[0]["Om_bao"] - ref["Om_bao"]) < 0.3 * ref["Om_bao_err"] and abs(rows[0]["w0wa_dchi2"] - ref["w0wa_dchi2"]) < 1
    OUT.write_text(json.dumps({"thread": "T7", "status": "exploratory pilot", "theta_star_calibration": THETA_CAL, "published": ref,
                               "reproduces_published": bool(ok), "rows": rows}, indent=1), encoding="utf-8")
    for r in rows:
        print(r)
    if not ok:
        sys.exit("does not reproduce DESI's published values: do not use")


if __name__ == "__main__":
    main()
