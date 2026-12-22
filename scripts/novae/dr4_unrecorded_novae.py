"""EXP-2026-09 pilot: Galactic novae missed by optical surveys, in Gaia DR4 epoch data (July 2014 - January 2020).

EXPLORATORY pilot, 2026-12-22. It fixes the tools and confirms one object; the experiment itself needs the gates in
docs/programmes/novae.md first. The lead source is WTP 15aafrqh, already published as a NEOWISE nova candidate
(Zuckerman+ 2023, arXiv:2303.08795). VSX does not know that and the main SIMBAD server was down when we searched, so we first
took it for new: check a SIMBAD mirror (simbad.idia.ac.za) before calling anything unrecorded.

  search   DR4 variables with G range > 6, peak G < 17, >= 5 transits, |b| < 10 -> smooth (Abbe < 0.5), >= 8 transits,
           not LPV, class empty or N -> VSX within 5": known nova / other known variable / not in VSX
           (DR4's own classifier also labels the lead source N; VSX lists it as an R CrB star, from DR3)
  vet      one source: DR4 epoch photometry, 2MASS and AllWISE before the event, NEOWISE through it, power-law decline
  spectra  Gaia's own epoch BP/RP spectra (EPOCH_SPECTRUM_XP) of the source and of a catalogued nova, V919 Car: H-alpha
  figure   docs/figures/rn/dr4_nova_candidate.png

    python scripts/novae/dr4_unrecorded_novae.py search
    python scripts/novae/dr4_unrecorded_novae.py vet
    python scripts/novae/dr4_unrecorded_novae.py spectra
    python scripts/novae/dr4_unrecorded_novae.py figure
"""
from __future__ import annotations

import importlib.util
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import requests
from astropy.table import Table

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / "data" / "gaia" / "novae"
OUT = ROOT / "docs" / "results" / "p2_dr4_nova_pilot.json"
CAND = 5982550798063894656
RA, DEC = 238.47354, -50.54041
T0 = 2455197.5                              # DR4 epoch times are days since J2010.0
REF_NOVA = 5240511875294608896               # V919 Car, nova 2014 (OGLE-IV)
# DR4 RP pseudo-wavelength -> wavelength [nm], sampled from the table shipped with GaiaXPy 3.0.0 (v198u)
WL = np.arange(600, 1021, 20)
PWL = np.array([7.11, 10.38, 13.43, 16.27, 18.92, 21.41, 23.74, 25.93, 28.01, 29.98, 31.85, 33.65, 35.37, 37.03, 38.63, 40.18,
                41.68, 43.15, 44.58, 45.98, 47.35, 48.69])
Q = """SELECT v.source_id, a.ra, a.dec, a.l, a.b, v.range_mag_g_fov, v.min_mag_g_fov, v.median_mag_g_fov, v.num_selected_g_fov,
v.abbe_mag_g_fov, v.median_mag_bp, v.median_mag_rp, v.in_vari_long_period_variable, c.classifier_best_class_name
FROM gaiadr4.vari_summary AS v JOIN gaiadr4.all_source_astrometry AS a USING (source_id)
LEFT JOIN gaiadr4.vari_classifier_result AS c ON c.source_id = v.source_id
WHERE v.range_mag_g_fov > 6 AND v.min_mag_g_fov < 17 AND v.num_selected_g_fov >= 5 AND a.b BETWEEN -10 AND 10"""


def num(t, c):
    return np.ma.filled(np.ma.asarray(t[c]).astype(float), np.nan)


def year(jd):
    return 2000 + (np.asarray(jd) - 2451545.0) / 365.25


def save(key, val):
    D.mkdir(parents=True, exist_ok=True)
    res = json.loads(OUT.read_text()) if OUT.exists() else {"label": "EXPLORATORY pilot", "script": "scripts/novae/dr4_unrecorded_novae.py"}
    res[key] = val
    OUT.write_text(json.dumps(res, indent=1))


def vsx(ra, dec, radius=5 / 3600):
    for _ in range(3):
        try:
            j = requests.get("https://vsx.aavso.org/index.php", timeout=30, params={
                "view": "api.list", "ra": ra, "dec": dec, "radius": radius, "format": "json"}).json()["VSXObjects"]
            return [{"name": x["Name"], "type": x.get("VariabilityType", ""), "max": x.get("MaxMag", ""), "min": x.get("MinMag", "")}
                    for x in (j.get("VSXObject", []) if isinstance(j, dict) else [])]
        except (requests.RequestException, ValueError):
            time.sleep(3)
    raise RuntimeError(f"VSX did not answer for {ra} {dec}")


def search():
    import pyvo
    D.mkdir(parents=True, exist_ok=True)
    f = D / "range6.ecsv"
    if not f.exists():
        svc = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")
        svc.run_sync(Q, maxrec=20000).to_table().write(f)
    t = Table.read(f)
    t = t[np.unique(np.asarray(t["source_id"]), return_index=True)[1]]        # classifier rows repeat sources
    cls = np.array([str(x) if not np.ma.is_masked(x) else "" for x in t["classifier_best_class_name"]])
    lpv = np.array([str(x).lower() == "true" for x in t["in_vari_long_period_variable"]])
    col = num(t, "median_mag_bp") - num(t, "median_mag_rp")
    ok = ((num(t, "abbe_mag_g_fov") < 0.5) & (num(t, "num_selected_g_fov") >= 8) & ~lpv & (col > 0) & (col < 6)
          & np.isin(cls, ["", "--", "N"]))
    s = t[ok]
    with ThreadPoolExecutor(3) as ex:
        v = list(ex.map(lambda r: vsx(float(r["ra"]), float(r["dec"])), s))
    rows, kinds = [], {"known nova": 0, "other known variable": 0, "not in VSX": 0}
    for r, m in zip(s, v):
        nova = any(x["type"].split(":")[0].split("+")[0] in ("N", "NA", "NB", "NC", "NR", "NL/V", "V838MON") for x in m)
        k = "known nova" if nova else "other known variable" if m else "not in VSX"
        kinds[k] += 1
        rows.append({"source_id": str(r["source_id"]), "l": round(float(r["l"]), 2), "b": round(float(r["b"]), 2),
                     "peak_G": round(float(r["min_mag_g_fov"]), 2), "range": round(float(r["range_mag_g_fov"]), 2), "status": k,
                     "vsx": [f"{x['name']} ({x['type']})" for x in m]})
    save("search", {"n_sources": len(t), "n_after_cuts": len(s), "counts": kinds, "rows": rows})
    print(len(t), "sources;", len(s), "after cuts;", kinds)
    for r in rows:
        if r["status"] != "known nova":
            print(r)


def irsa(cat, radius, cols, extra=""):
    r = requests.get("https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query", timeout=100, params={
        "catalog": cat, "spatial": "cone", "objstr": f"{RA} {DEC}", "radius": radius, "radunits": "arcsec", "outfmt": 1,
        "selcols": cols, "constraints": extra})
    r.raise_for_status()
    return Table.read(r.text, format="ascii.ipac")


def datalink(kind, ids):
    sp = importlib.util.spec_from_file_location("g", ROOT / "scripts" / "novae" / "gaia_release_pull.py")
    g = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(g)
    return g.datalink(kind, ids, "gaiadr4")


def rp_spectra(sid):
    """[(year, wavelength nm, flux, error)] from the epoch RP spectra, time-ordered."""
    f = D / f"{sid}_xp.ecsv"
    if not f.exists():
        for k, tab in datalink("EPOCH_SPECTRUM_XP", [CAND, REF_NOVA]).items():
            tab.write(D / f"{k}_xp.ecsv", overwrite=True)
    t = Table.read(f)

    def arr(v):
        return np.array([float(q) if q.strip() not in ("", "null", "NaN") else np.nan for q in str(v).strip("()[] ").split(",")])

    out = []
    for i in np.argsort(num(t, "rp_obs_time")):
        x, y, e = (arr(t[f"rp_{k}"][i]) for k in ("pseudo_wavelength", "flux", "flux_error"))
        if len(x) == len(y) == len(e) and len(x) > 30:
            out.append((float(year(num(t, "rp_obs_time")[i] + T0)), np.interp(x, PWL, WL), y, e, x))
    return out


def halpha(x, y, e):
    """Line over continuum summed across pseudo-wavelength 13-19 (H-alpha is at 15.76), and its signal-to-noise."""
    L, C = (x >= 13) & (x <= 19), ((x >= 9) & (x <= 12)) | ((x >= 20) & (x <= 23))
    c = np.polyval(np.polyfit(x[C], y[C], 1), x[L])
    n = y[L] - c
    se = np.sqrt(np.nansum(e[L] ** 2) + (L.sum() * np.sqrt(np.nanmean(e[C] ** 2) / C.sum())) ** 2)
    return np.nansum(n) / np.nansum(c), np.nansum(n) / se, np.nansum(x[L] * np.clip(n, 0, None)) / np.nansum(np.clip(n, 0, None))


def spectra():
    res = {}
    for sid, name in ((CAND, "candidate"), (REF_NOVA, "V919 Car")):
        rows = []
        for yr, _, y, e, x in rp_spectra(sid):
            r, sn, cen = halpha(x, y, e)
            if sn > 5 and 0 < r < 50:                       # drops empty continua and corrupted transits
                rows.append([round(yr, 3), round(float(r), 2), round(float(sn)), round(float(cen), 2)])
        res[name] = rows
    save("halpha_epoch_rp", {"columns": ["year", "line_over_continuum", "S/N", "centroid (H-alpha = 15.76)"], **res})
    for k, v in res.items():
        print(k, len(v), v[:4], "...", v[-2:])


def light_curve():
    f = D / f"{CAND}_epoch.ecsv"
    if not f.exists():
        datalink("EPOCH_PHOTOMETRY", [CAND])[CAND].write(f)
    t = Table.read(f)
    t = t[np.isfinite(num(t, "g_mag"))]
    return t[np.argsort(num(t, "g_obs_time"))]


def vet():
    from astropy.coordinates import SkyCoord, get_sun
    from astropy.time import Time
    from scipy.optimize import least_squares
    D.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(3) as ex:
        a, b, c = (ex.submit(irsa, *q) for q in (("fp_psc", 10, "designation,ra,dec,j_m,h_m,k_m,jdate"),
                                                ("allwise_p3as_psd", 10, "designation,ra,dec,w1mpro,w2mpro"),
                                                ("neowiser_p1bs_psd", 30, "mjd,ra,dec,w1mpro,w1sigmpro,w2mpro,w2sigmpro")))
        tm, aw, nw = a.result(), b.result(), c.result()
    nw.write(D / f"{CAND}_neowise.ecsv", overwrite=True)
    t = light_curve()
    x, m = num(t, "g_obs_time"), num(t, "g_mag")
    f = lambda p: p[0] + 2.5 * p[2] * np.log10(np.clip(x - p[1], 1, None)) - m
    fit = min((least_squares(f, [m[0], x[0] - d, 2.0]) for d in (5, 30, 80, 200)), key=lambda z: z.cost)
    on = Time(fit.x[1] + T0, format="jd")
    mjd, dist = num(nw, "mjd"), num(nw, "dist")
    ep = np.round((mjd - 56700) / 182.6)
    seasons = []
    for k in np.unique(ep):
        w = ep == k
        n = w & (dist < 1.5)
        seasons.append({"year": round(float(year(np.median(mjd[w]) + 2400000.5)), 2), "exposures": int(len(np.unique(np.round(mjd[w], 4)))),
                        "detections_within_1.5arcsec": int(n.sum()),
                        "W1": round(float(np.nanmedian(num(nw, "w1mpro")[n])), 2) if n.any() else None,
                        "W2": round(float(np.nanmedian(num(nw, "w2mpro")[n])), 2) if n.any() else None})
    c0 = SkyCoord(RA, DEC, unit="deg")
    sun = {d: round(float(SkyCoord(get_sun(Time(d)).ra, get_sun(Time(d)).dec).separation(c0).deg)) for d in
           ("2014-10-01", "2014-11-01", "2014-11-28", "2014-12-20", "2015-01-20")}
    bprp = num(t, "bp_mag") - num(t, "rp_mag")
    res = {"source_id": str(CAND), "ra": RA, "dec": DEC, "l": 329.97, "b": 2.50, "vsx_label": vsx(RA, DEC),
           "gaia": {"n": len(t), "first": [Time(x[0] + T0, format="jd").iso[:10], round(float(m[0]), 2)],
                    "last": [Time(x[-1] + T0, format="jd").iso[:10], round(float(m[-1]), 2)],
                    "largest_rebrightening_mag": round(float(max(0, (m[:-1] - m[1:]).max())), 2),
                    "bp_rp_first": round(float(bprp[0]), 2), "bp_rp_one_month_later": round(float(bprp[2]), 2)},
           "power_law_decline": {"index": round(float(fit.x[2]), 2), "onset": on.iso[:10], "rms_mag": round(float(np.sqrt(np.mean(fit.fun ** 2))), 2)},
           "sun_separation_deg": sun, "neowise": seasons,
           "2mass_within_10arcsec": [[str(r["designation"]), round(float(r["dist"]), 1), float(r["j_m"]), float(r["k_m"])] for r in tm],
           "allwise_within_10arcsec": [[str(r["designation"]), round(float(r["dist"]), 1), float(r["w1mpro"])] for r in aw],
           "known_as": "WTP 15aafrqh (NEOWISE nova candidate, Zuckerman+ 2023, MNRAS 523, 3555; SIMBAD mirror, 22 Dec 2026)",
           "not_done": "no ground-based spectrum; no full literature search beyond SIMBAD (one paper listed)"}
    save("candidate", res)
    print(json.dumps(res, indent=1))


def figure():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink, mute, blue, org = "#191919", "#666666", "#257de0", "#f47230"
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": mute,
                         "xtick.color": mute, "ytick.color": mute, "axes.labelcolor": ink})
    t, nw = light_curve(), Table.read(D / f"{CAND}_neowise.ecsv")
    res = json.loads(OUT.read_text())["candidate"]
    fig = plt.figure(figsize=(11.6, 4.8), dpi=170)
    gs = fig.add_gridspec(4, 2, width_ratios=(1.45, 1), hspace=0.12, wspace=0.14)
    ax = fig.add_subplot(gs[:, 0])
    ax.axvspan(2014.65, float(year(num(t, "g_obs_time")[0] + T0)), color="#ecebe4", lw=0, zorder=0)
    ax.text(2014.85, 21.3, "eruption\nin here", ha="center", va="bottom", color=mute, fontsize=8)
    ax.plot(year(num(t, "g_obs_time") + T0), num(t, "g_mag"), "o", ms=5, color=blue, mec="white", mew=0.6, label="Gaia G")
    det = [s for s in res["neowise"] if s["W1"] is not None]
    ax.plot([s["year"] for s in det], [s["W1"] for s in det], "s", ms=6, color=org, mec="white", mew=0.6, label="NEOWISE W1 (3.4 µm)")
    pre = [s for s in res["neowise"] if s["year"] < 2015]
    for s in pre:
        ax.plot([s["year"]], [13.0], marker="v", ms=7, color="white", mec=org, mew=1.4, ls="none",
                label="NEOWISE, not detected (W1 > 13)" if s is pre[0] else None)
        ax.annotate(f"{s['exposures']}\nlooks", (s["year"], 13.0), xytext=(0, 7), textcoords="offset points", ha="center",
                    fontsize=7.5, color=mute)
    ax.set_ylim(21.6, 7.4)
    ax.set_xlim(2013.9, 2018.0)
    ax.set_xticks(range(2014, 2019))
    ax.set_ylabel("magnitude")
    ax.grid(axis="y", color="#e6e5de", lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, loc="upper right", fontsize=8)
    ax.set_title("Brightness", loc="left", fontsize=9.5, color=ink)
    cand, ref = rp_spectra(CAND), rp_spectra(REF_NOVA)
    pick = [min(cand, key=lambda q: abs(q[0] - y)) for y in (2015.05, 2015.154, 2015.51)]
    rows = [(q, blue, f"candidate, {q[0]:.2f}") for q in pick] + [(ref[0], mute, f"V919 Car (known nova), {ref[0][0]:.2f}")]
    for k, (q, colour, lab) in enumerate(rows):
        b = fig.add_subplot(gs[k, 1])
        w = (q[1] > 610) & (q[1] < 960)
        b.plot(q[1][w], q[2][w] / np.nanmax(q[2][w]), color=colour, lw=2)
        for line, nm in ((656.3, "Hα"), (844.6, "O I")):
            b.axvline(line, color="#d9d8d0", lw=1, zorder=0)
            if k == 0:
                b.text(line, 1.53, nm, ha="center", va="bottom", fontsize=8, color=mute)
        b.text(0.985, 0.93, lab, transform=b.transAxes, ha="right", va="top", fontsize=8, color=ink)
        b.set_ylim(0, 1.5)
        b.set_yticks([])
        b.set_xlim(610, 960)
        b.spines["left"].set_visible(False)
        b.tick_params(labelbottom=k == 3)
        if k == 0:
            b.set_title("Gaia red spectra, each scaled to its peak", loc="left", fontsize=9.5, color=ink, pad=17)
    b.set_xlabel("wavelength (nm)")
    fig.suptitle("A nova the optical surveys missed: WTP 15aafrqh in Norma (Gaia DR4 5982550798063894656)", x=0.075, ha="left",
                 fontsize=11, color=ink, y=1.0)
    out = ROOT / "docs" / "figures" / "rn" / "dr4_nova_candidate.png"
    fig.savefig(out, facecolor="white", bbox_inches="tight")
    print(out.name)


if __name__ == "__main__":
    {"search": search, "vet": vet, "spectra": spectra, "figure": figure}[sys.argv[1]]()
