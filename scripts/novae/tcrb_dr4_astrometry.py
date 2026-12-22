"""Score pre-registered prediction P4 (docs/notes/gaia-dr4-preregistration.md): T CrB's DR4 epoch astrometry shows a
photocentre orbit at the spectroscopic period with semi-major axis 0.41-0.62 mas.

Refuted if: no periodic signal at 227.5 d above the noise, or alpha outside the band at > 3 sigma.
Operational reading, fixed here before the data (30 Nov 2026):
  * signal: nested F-test p < 1e-3 at P = 227.5528 d, AND the free period scan (60-1200 d, excluding 330-400 d
    where parallax and a yearly orbit are degenerate) peaks within 227.5 +- 10 d;
  * alpha: refuted if (alpha - 3 sd) > 0.62 or (alpha + 3 sd) < 0.41, sd from the Monte Carlo.
  * held if both pass; "no verdict" if the data are unusable (fewer than 30 transits, or no scan angles).

    python scripts/novae/tcrb_dr4_astrometry.py --dry-run          # synthetic validation, before the release
    python scripts/novae/tcrb_dr4_astrometry.py [--rel gaiadr4]   # after gaia_release_pull.py
Outputs: docs/results/tcrb_dr4_p4.json (real) or docs/results/tcrb_dr4_p4_dryrun.json (SYNTHETIC VALIDATION).
"""
from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from celestrium.novae import astrometric_orbit as ao  # noqa: E402

P_SPEC = 227.5528
BAND = (0.41, 0.62)
PERIODS = np.exp(np.linspace(np.log(60), np.log(1200), 2500))
YEAR_ALIAS = (330, 400)


# DR4 product epoch_astrometry (datamodel 25.3.1): one row per transit, ten-element arrays for SM + AF1-9.
EA_COLS = dict(t="obs_time_tcb", tb="obs_time_bary_corr", psi="scan_pos_angle", f="parallax_factor_al",
               w="centroid_pos_al", s="centroid_pos_error_al", ok="used_by_agis_al")


def _arr(cell):
    """'(1.0, 2.0, null)' -> list of strings, None for missing entries."""
    return [None if x.strip() in ("", "null") else x.strip() for x in str(cell).strip().strip("()").split(",")]


def load_ccd(path: Path):
    """Per-CCD measurements used by AGIS. centroid_pos_error_al leaves out AGIS's source excess noise, which belongs
    to the single-star model; the datamodel says to drop it when the source model changes, and we fit our own jitter."""
    from astropy.table import Table
    t = Table.read(path)
    missing = [c for c in EA_COLS.values() if c not in t.colnames]
    if missing:
        sys.exit(f"stop: {path.name} lacks {missing}; got {t.colnames}")
    out = {k: [] for k in ("t", "psi", "f", "w", "s", "id")}
    lost = 0
    for q, r in enumerate(t):
        c = {k: _arr(r[v]) for k, v in EA_COLS.items() if k not in ("f", "tb")}
        used = [x is not None and x.lower() == "true" for x in c["ok"]]
        try:
            f, tb = float(r[EA_COLS["f"]]), float(r[EA_COLS["tb"]])
        except (TypeError, ValueError):
            f = tb = float("nan")
        if not (np.isfinite(f) and np.isfinite(tb)):       # no parallax factor: AGIS did not use the transit either
            lost += any(used)
            continue
        for k, u in enumerate(used):
            if u and c["w"][k] is not None and c["s"][k] is not None:
                out["t"].append((int(c["t"][k]) + tb) / 8.64e13)      # ns since J2010.0 TCB -> days, barycentric
                out["psi"].append(np.deg2rad(float(c["psi"][k])))
                out["f"].append(f); out["w"].append(float(c["w"][k])); out["s"].append(float(c["s"][k]))
                out["id"].append(q)
    a = {k: np.array(v) for k, v in out.items()}
    exc = float(t["agis_source_excess_noise"][0]) if "agis_source_excess_noise" in t.colnames else 0.0
    return a, {"n_rows": len(t), "n_ccd": len(a["t"]), "agis_transits_lost": int(lost), "agis_excess_noise_mas": exc}


def five_parameter_check(c, exc) -> dict:
    """The single-star solution with AGIS's own weights. It must return gaia_source's parallax and proper motion
    (J2017.5); if it does, units, signs, angles and times are mapped correctly. No orbit is involved."""
    s = np.hypot(c["s"], exc)
    M = ao.design(c["t"], c["psi"], c["f"], None, 2457936.875 - 2455197.5) / s[:, None]
    cov = np.linalg.inv(M.T @ M)
    b, e = cov @ (M.T @ (c["w"] / s)), np.sqrt(np.diag(cov))
    return {k: [round(float(b[i]), 4), round(float(e[i]), 4)] for k, i in (("parallax", 2), ("pmra", 3), ("pmdec", 4))}


def load(path: Path):
    c, meta = load_ccd(path)
    meta["five_parameter_check"] = five_parameter_check(c, meta["agis_excess_noise_mas"])
    out = {k: [] for k in ("t", "psi", "f", "w", "s")}
    for u in np.unique(c["id"]):                           # one point per field-of-view transit (weighted mean)
        m = c["id"] == u
        wt = 1 / c["s"][m] ** 2
        for k in ("t", "psi", "f", "w"):
            out[k].append(np.sum(c[k][m] * wt) / wt.sum())
        out["s"].append(1 / np.sqrt(wt.sum()))
    return ({k: np.array(v) for k, v in out.items()},
            {"file": str(path.relative_to(ROOT)).replace("\\", "/"), "columns": EA_COLS, **meta})


def score(a) -> dict:
    if len(a["t"]) < 30:
        return {"verdict": "no verdict", "reason": f"only {len(a['t'])} transits"}
    r = ao.fit(a["t"], a["psi"], a["f"], a["w"], a["s"], P_SPEC)
    s = np.sqrt(a["s"] ** 2 + r.jitter_mas ** 2)
    d = ao.period_scan(a["t"], a["psi"], a["f"], a["w"], s, PERIODS)
    keep = (PERIODS < YEAR_ALIAS[0]) | (PERIODS > YEAR_ALIAS[1])
    peak = float(PERIODS[keep][np.argmax(d[keep])])
    signal = r.p_value < 1e-3 and abs(peak - 227.5) <= 10
    out_hi = r.alpha_mas - 3 * r.alpha_sd_mas > BAND[1]
    out_lo = r.alpha_mas + 3 * r.alpha_sd_mas < BAND[0]
    verdict = "held" if signal and not (out_hi or out_lo) else "refuted"
    why = []
    if not signal:
        why.append(f"no orbit signal (p = {r.p_value:.2g}, scan peak {peak:.1f} d)")
    if out_hi or out_lo:
        why.append(f"alpha {r.alpha_mas:.3f} +- {r.alpha_sd_mas:.3f} mas outside {BAND} at > 3 sigma")
    i_deg = float(np.degrees(np.arccos(np.clip(abs(r.cos_i), 0, 1))))
    return {"verdict": verdict, "reason": "; ".join(why) or "orbit detected at the spectroscopic period, alpha in band",
            "fit": r.as_dict(), "inclination_deg_from_cos_i": i_deg, "scan_peak_d": peak,
            "scan_top5_d": [float(x) for x in PERIODS[keep][np.argsort(d[keep])[-5:]][::-1]]}


def dry_run() -> dict:
    """SYNTHETIC VALIDATION: the scorer on Gaia-like sampling with the predicted signal, with no signal, and with
    one below the band, at the DR3-implied per-transit noise (0.10-0.30 mas) plus 0.1 mas giant jitter."""
    t, psi, f = ao.synthetic_scan()
    cases = {"predicted_0.5mas": 0.5, "no_orbit": 0.0, "low_0.15mas": 0.15, "high_1.0mas": 1.0}
    out = {}
    for name, alpha in cases.items():
        res = []
        for sig in (0.10, 0.20, 0.30):
            vs = []
            for seed in range(50):
                w, s = ao.inject(t, psi, f, alpha, P_SPEC, float(np.hypot(sig, 0.1)), seed=seed)
                vs.append(score({"t": t, "psi": psi, "f": f, "w": w, "s": np.full_like(w, sig)})["verdict"])
            res.append({"sigma_mas": sig, "held_fraction": vs.count("held") / len(vs)})
        out[name] = res
    return {"label": "SYNTHETIC VALIDATION (not a result)", "transits": len(t), "cases": out}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rel", default="gaiadr4")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    stamp = datetime.now(timezone.utc).isoformat(timespec="minutes")
    if a.dry_run:
        res = {"run": stamp, "prediction": "P4", **dry_run()}
        p = ROOT / "docs" / "results" / "tcrb_dr4_p4_dryrun.json"
    else:
        f = ROOT / "data" / "gaia" / a.rel / "tcrb_epoch_astrometry.ecsv"
        if not f.exists():
            cands = sorted((ROOT / "data" / "gaia" / a.rel).glob("tcrb_*astrometry*.ecsv"))
            if not cands:
                sys.exit(f"no epoch astrometry for T CrB under data/gaia/{a.rel}; run gaia_release_pull.py first")
            f = cands[0]
        data, meta = load(f)
        res = {"run": stamp, "prediction": "P4", "release": a.rel, **meta, **score(data)}
        p = ROOT / "docs" / "results" / "tcrb_dr4_p4.json"
    p.write_text(json.dumps(res, indent=1))
    print(json.dumps({k: v for k, v in res.items() if k != "fit"}, indent=1)[:3000])
    print("wrote", p.relative_to(ROOT))


if __name__ == "__main__":
    main()
