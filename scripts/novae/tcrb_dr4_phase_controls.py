"""Is the 22-degree phase mismatch in T CrB's DR4 orbit ours or the star's? The same test on binaries Gaia has solved.

EXPLORATORY (2026-12-22). Controls: DR4 AstroSpectroSB1 orbits (gaiadr4.nss_two_body_orbit) that resemble T CrB: P 180-300 d,
e < 0.06, G 7.5-10.5, photocentre semi-major axis 0.25-0.9 mas at > 5 sigma, K > 5 km/s; the first 14 by source_id hash order
(random_index), so nobody chose them. For each: circular RV orbit at the catalogue period -> conjunction time -> astrometric fit
without the RVs -> omega, which must be 0 mod 180 deg. DPAC accepted these because astrometry and RVs agree, so this
checks our conventions, clocks and error bars, not nature.

    python scripts/novae/tcrb_dr4_phase_controls.py fetch     # ESA TAP + DataLink -> data/gaia/controls/
    python scripts/novae/tcrb_dr4_phase_controls.py analyse   # -> docs/results/tcrb_dr4_phase_controls.json
"""
from __future__ import annotations

import importlib.util
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from astropy.table import Table

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from celestrium.novae import astrometric_orbit as ao, orbit  # noqa: E402

D = ROOT / "data" / "gaia" / "controls"
OUT = ROOT / "docs" / "results" / "tcrb_dr4_phase_controls.json"


def _script(name):
    sp = importlib.util.spec_from_file_location(name, ROOT / "scripts" / "novae" / f"{name}.py")
    m = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(m)
    return m


def fetch():
    import pyvo
    D.mkdir(parents=True, exist_ok=True)
    # AstroSpectroSB1 rows carry semi_major_axis and inclination; their Thiele-Innes columns are empty.
    q = """SELECT TOP 14 o.source_id, o.period, o.period_error, o.eccentricity, o.eccentricity_error, o.semi_major_axis,
    o.semi_major_axis_error, o.inclination, o.semi_amplitude_primary, o.parallax, g.phot_g_mean_mag, g.random_index
    FROM gaiadr4.nss_two_body_orbit AS o JOIN gaiadr4.gaia_source AS g USING (source_id)
    WHERE o.solution_type = 'AstroSpectroSB1' AND o.period BETWEEN 180 AND 300 AND o.eccentricity < 0.06
    AND g.phot_g_mean_mag BETWEEN 7.5 AND 10.5 AND o.semi_major_axis BETWEEN 0.25 AND 0.9
    AND o.semi_major_axis > 5 * o.semi_major_axis_error AND o.semi_amplitude_primary > 5 ORDER BY g.random_index"""
    t = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap").run_sync(q).to_table()
    t.write(D / "controls.ecsv", overwrite=True)
    print(len(t), "controls", flush=True)
    P = _script("gaia_release_pull")
    ids = [int(x) for x in t["source_id"]]
    kinds = {"EPOCH_ASTROMETRY": "ea", "EPOCH_PARAMETERS_RVS_SINGLE": "rv"}

    def get(kind):
        for sid, tab in P.datalink(kind, ids, "gaiadr4").items():
            tab.write(D / f"{sid}_{kinds[kind]}.ecsv", overwrite=True)
        print(kind, "saved", flush=True)

    with ThreadPoolExecutor(2) as ex:
        list(ex.map(get, kinds))


def phase_test(ea: Path, rvf: Path, period: float) -> dict:
    S, J, R = _script("tcrb_dr4_astrometry"), _script("tcrb_dr4_orbit_joint"), _script("tcrb_gaia_dr4")
    a, _ = S.load(ea)
    J.DATA = rvf.parent
    t = Table.read(rvf)
    x = {k: np.ma.filled(np.ma.asarray(t[c]).astype(float), np.nan) for k, c in R.RV_COLS.items() if k != "ok"}
    ok = np.array([str(v).lower() == "true" for v in t[R.RV_COLS["ok"]]]) & np.isfinite(x["v"]) & (x["e"] > 0)
    if ok.sum() < 8 or len(a["t"]) < 25:
        return {"skipped": f"{int(ok.sum())} RVs, {len(a['t'])} transits"}
    rv = orbit.circular_orbit(x["t"][ok], x["v"][ok], x["e"][ok], period)
    r = ao.fit(a["t"], a["psi"], a["f"], a["w"], a["s"], period)
    sig = np.sqrt(a["s"] ** 2 + r.jitter_mas ** 2)
    off = 0.0 if x["t"][ok].max() < 1e5 else J.T0
    Tc = rv["T_conj_giant"] - off
    Tc += round((np.median(a["t"]) - Tc) / period) * period
    b, C, _ = J.free_fit(a, sig, Tc, period)
    d = np.random.default_rng(1).multivariate_normal(b[5:9], C[5:9, 5:9], 20000)
    al, ci, om, _ = J.campbell(*b[5:9])
    m = J.campbell(*d.T)
    w0, sd = float(J.wrap180(om)), float(np.std(J.wrap180(m[2] - om)))
    sd = float(np.hypot(sd, 360 * rv["T_conj_err"] / period))
    return {"n_transits": len(a["t"]), "n_rv": int(ok.sum()), "K": round(rv["K"], 2), "alpha_mas": round(float(al), 3),
            "alpha_sd": round(float(np.std(m[0])), 3), "cos_i": round(float(ci), 3), "jitter_mas": round(r.jitter_mas, 3),
            "omega_deg": round(w0, 1), "omega_sd": round(sd, 1), "pull": round(w0 / sd, 2)}


def analyse():
    c = Table.read(D / "controls.ecsv")
    rows = []
    for x in c:
        f = [D / f"{int(x['source_id'])}_{k}.ecsv" for k in ("ea", "rv")]
        if all(q.exists() for q in f):
            rows.append({"source_id": str(x["source_id"]), "G": round(float(x["phot_g_mean_mag"]), 2),
                         "period": round(float(x["period"]), 2), "alpha_catalogue": round(float(x["semi_major_axis"]), 3),
                         "cos_i_catalogue": round(float(np.cos(np.radians(x["inclination"]))), 3), **phase_test(*f, float(x["period"]))})
    g = ROOT / "data" / "gaia" / "gaiadr4"
    tc = phase_test(g / "tcrb_epoch_astrometry.ecsv", g / "tcrb_epoch_parameters_rvs_single.ecsv", 227.5528)
    pulls = np.array([r["pull"] for r in rows if "pull" in r])
    res = {"label": "EXPLORATORY control", "script": "scripts/novae/tcrb_dr4_phase_controls.py", "controls": rows,
           "n_controls": len(pulls), "control_pull_mean": round(float(pulls.mean()), 2),
           "control_pull_rms": round(float(np.sqrt(np.mean(pulls ** 2))), 2), "control_pull_max_abs": float(np.abs(pulls).max()),
           "T CrB": tc}
    OUT.write_text(json.dumps(res, indent=1))
    for r in rows + [{"source_id": "T CrB", **tc}]:
        print({k: v for k, v in r.items()})
    print({k: v for k, v in res.items() if k.startswith(("n_c", "control_p"))})


if __name__ == "__main__":
    {"fetch": fetch, "analyse": analyse}[sys.argv[1]]()
