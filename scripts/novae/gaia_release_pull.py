"""Gaia release-day pull (written for DR4, 2 Dec 2026): find the newest release, then pull epoch photometry and
astrometry for every P2 target in one go.

    python scripts/novae/gaia_release_pull.py             # newest gaiadrN on the archive
    python scripts/novae/gaia_release_pull.py --discover  # just list the new release's tables (do this first on DR4 day)

For each target: cone search in <rel>.gaia_source (5", brightest match), keep the astrometry row, then one DataLink
request per product for all targets together, the products side by side (DR4: from 40 s to several minutes each). Files
already on disk are kept, so a rerun resumes an interrupted pull; --refresh fetches everything again. Writes, under
data/gaia/<rel>/: <slug>_source.ecsv, <slug>_epoch.ecsv (photometry), <slug>_epoch_astrometry.ecsv,
<slug>_epoch_parameters_rvs_single.ecsv, and manifest.json. Tables keep the archive's own column names;
celestrium.novae.tcrb.load_gaia_epoch reads both the DR3 and the DR4 names. A product the archive does not hold for a
source is recorded as absent, never guessed at.
"""
from __future__ import annotations

import argparse
import io
import json
import re
import sys
import zipfile
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import requests

ROOT = Path(__file__).resolve().parents[2]
TAP = "https://gea.esac.esa.int/tap-server/tap"
DATALINK = "https://gea.esac.esa.int/data-server/data"
# J2000 positions from AAVSO VSX (read 2026-12-22), fixed here so a name-resolver outage cannot stop a pull: on
# 22 Dec 2026 Sesame timed out and SIMBAD was down. Proper motions are far inside the 5" cone.
TARGETS = {
    "tcrb": (239.87567, 25.92017), "rs_oph": (267.55487, -6.70794), "v3890_sgr": (277.68038, -24.01914),
    "v745_sco": (268.84262, -33.24961), "su_lyn": (100.72975, 55.47422), "v347_nor": (243.50461, -56.99112),
    "de_cir": (229.46954, -61.95452), "v407_cyg": (315.54092, 45.77575), "rt_cru": (188.72392, -64.56558),
}
# product -> file suffix. DR4 names from the datamodel (epoch_astrometry 25.3.1, rvs_epoch_parameters_single 25.18.2).
PRODUCTS = {"EPOCH_PHOTOMETRY": "epoch", "EPOCH_ASTROMETRY": "epoch_astrometry",
            "EPOCH_PARAMETERS_RVS_SINGLE": "epoch_parameters_rvs_single"}


def archive_state() -> str:
    """'open', 'busy' or 'closed'. Before a release the archive serves an HTML splash page in place of TAP results
    (seen 2026-11-27); on release day it answers with an HTML 'SERVICE ERROR - 429' page when the anonymous job queue
    (50 jobs, shared by every anonymous user) is full (seen 2026-12-02)."""
    try:
        r = requests.get(TAP + "/sync", timeout=30, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                                                           "QUERY": "SELECT TOP 1 source_id FROM gaiadr3.gaia_source"})
    except requests.RequestException:
        return "closed"
    if r.ok and r.text.lstrip().startswith("source_id"):
        return "open"
    return "busy" if r.status_code == 429 or "429" in r.text or "maximum number of jobs" in r.text else "closed"


def archive_open() -> bool:
    return archive_state() == "open"


def newest(svc) -> str:
    names = [str(r["table_name"]) for r in svc.search("SELECT table_name FROM tap_schema.tables")]
    rel = sorted({int(m.group(1)) for t in names if (m := re.match(r"gaiadr(\d+)\.gaia_source$", t))})
    return f"gaiadr{rel[-1]}", names


def datalink(kind: str, sids: list, rel: str) -> dict:
    """{source_id: Table} for one product. DR4 dropped the INDIVIDUAL structure (HTTP 500 "has been deprecated");
    DATAMODEL_STANDARD returns one file per source, named <KIND>_Gaia_DR4_<source_id>.csv."""
    from astropy.table import Table
    r = requests.post(DATALINK, timeout=(30, 600), data={
        "RETRIEVAL_TYPE": kind, "ID": ",".join(str(s) for s in sids), "FORMAT": "csv",
        "DATA_STRUCTURE": "DATAMODEL_STANDARD" if int(rel[6:]) >= 4 else "INDIVIDUAL",
        "RELEASE": f"Gaia DR{rel[6:]}", "USE_ZIP_ALWAYS": "true"})
    if r.content[:2] != b"PK":
        raise ValueError(re.sub(r"\s+", " ", re.sub(r"<[^>]*>|\{[^}]*\}", " ", r.text))[-300:])
    out = {}
    with zipfile.ZipFile(io.BytesIO(r.content)) as z:
        for n in z.namelist():
            m = re.search(r"(\d{6,})\.csv$", n)
            if m:
                out[int(m.group(1))] = Table.read(io.BytesIO(z.read(n)), format="ascii.csv")
    return out


def describe(man: dict, ids: dict, slug: str, src) -> None:
    """Record a matched source. DR4 leaves parallax and RUWE null in gaia_source for ~3 million sources whose
    astrometry comes from the binary pipeline (known issue, 2 Dec 2026), so null values are skipped, not read as 0."""
    ids[slug] = int(src["source_id"][0])
    man["targets"][slug] = {"source_id": ids[slug], **{
        c: float(src[c][0]) for c in ("phot_g_mean_mag", "parallax", "parallax_error", "ruwe")
        if not np.ma.is_masked(src[c][0])}}


def main():
    import pyvo
    from astropy.table import Table
    ap = argparse.ArgumentParser()
    ap.add_argument("--discover", action="store_true")
    ap.add_argument("--release")
    ap.add_argument("--refresh", action="store_true", help="fetch files that are already on disk again")
    a = ap.parse_args()
    state = archive_state()
    if state == "busy":
        sys.exit("Gaia archive is up but its anonymous job queue is full (429). Retry in 15-30 min; don't loop faster.")
    if state != "open":
        sys.exit("Gaia archive is closed (pre-release splash page or down). DR4 opens 2 Dec 2026 12:00 CET; retry then.")
    svc = pyvo.dal.TAPService(TAP)
    rel, names = newest(svc)
    rel = a.release or rel
    print("release:", rel)
    if a.discover:
        for t in sorted(n for n in names if n.startswith(rel + ".")):
            print(" ", t)
        return
    out = ROOT / "data" / "gaia" / rel
    out.mkdir(parents=True, exist_ok=True)
    man = {"release": rel, "pulled": datetime.now(timezone.utc).isoformat(timespec="minutes"), "targets": {}}
    ids = {}
    for slug, (ra, dec) in TARGETS.items():
        have = out / f"{slug}_source.ecsv"
        if have.exists() and not a.refresh:
            describe(man, ids, slug, Table.read(have))
            continue
        q = (f"SELECT TOP 3 * FROM {rel}.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
             f"CIRCLE('ICRS',{ra},{dec},{5/3600})) ORDER BY phot_g_mean_mag")
        try:
            src = svc.search(q).to_table()[:1]
        except pyvo.dal.DALServiceError as exc:
            man["targets"][slug] = {"source_error": str(exc)[:200]}; print(slug, "query failed"); continue
        if not len(src):
            man["targets"][slug] = {"match": None}; print(slug, "no match"); continue
        src.write(have, overwrite=True)
        describe(man, ids, slug, src)

    def product(kind):
        """'' on success, else the reason. Files are written as soon as the product arrives, so a rerun resumes."""
        suffix = PRODUCTS[kind]
        want = {k: v for k, v in ids.items() if a.refresh or not (out / f"{k}_{suffix}.ecsv").exists()}
        try:
            tabs = datalink(kind, list(want.values()), rel) if want else {}
        except (requests.RequestException, ValueError, zipfile.BadZipFile) as exc:
            return str(exc)[:300]
        for slug, sid in want.items():
            if sid in tabs:
                tabs[sid].write(out / f"{slug}_{suffix}.ecsv", overwrite=True)
        return ""

    with ThreadPoolExecutor(len(PRODUCTS)) as ex:
        errors = {k: e for k, e in zip(PRODUCTS, ex.map(product, PRODUCTS)) if e}
    for kind, suffix in PRODUCTS.items():
        for slug in ids:
            f = out / f"{slug}_{suffix}.ecsv"
            man["targets"][slug][f"n_{suffix}"] = len(Table.read(f)) if f.exists() else 0
    man["errors"] = errors
    for slug, info in man["targets"].items():
        print(slug, info)
    (out / "manifest.json").write_text(json.dumps(man, indent=1))
    if errors:
        sys.exit(f"incomplete, rerun to resume: {errors}")


if __name__ == "__main__":
    main()
