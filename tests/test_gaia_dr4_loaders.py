"""The DR4 scorers read the archive's real column names and units (hermetic: synthetic tables in the DR4 layout)."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest
from astropy.table import Table

from celestrium.novae import astrometric_orbit as ao

ROOT = Path(__file__).resolve().parents[1]


def _script(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / "novae" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _tuple(v, fmt="{}"):
    return "(" + ", ".join("null" if x is None else fmt.format(x) for x in v) + ")"


def _astrometry_table(alpha, seed=3):
    """epoch_astrometry rows: ten-element arrays (SM + AF1-9), ns since J2010, degrees, mas."""
    t, psi, f = ao.synthetic_scan(seed=1)
    w, _ = ao.inject(t, psi, f, alpha, 227.5528, 1e-6, seed=seed)
    w = w - 4.4 * np.sin(psi) * (t - 1300) / 365.25 + 12.1 * np.cos(psi) * (t - 1300) / 365.25   # T CrB's motion
    rng = np.random.default_rng(seed)
    rows = []
    for ti, p, fi, wi in zip(t, psi, f, w):
        ns = int((ti + 1650) * 8.64e13)
        rows.append({"obs_time_tcb": _tuple([ns + k * 4_850_000_000 for k in range(10)]), "obs_time_bary_corr": 1e11,
                     "scan_pos_angle": _tuple([np.degrees(p)] * 10), "parallax_factor_al": fi,
                     "centroid_pos_al": _tuple([99.0] + list(wi + rng.normal(0, 0.15, 8)) + [None]),   # SM off; no AF9
                     "centroid_pos_error_al": _tuple([0.1] + [0.15] * 8 + [None]),
                     "used_by_agis_al": _tuple(["false"] + ["true"] * 8 + ["false"]),
                     "agis_source_excess_noise": 0.24})
    rows.append({**rows[0], "parallax_factor_al": np.nan, "used_by_agis_al": _tuple(["false"] * 10)})   # AGIS gap
    return Table(rows=rows)


@pytest.mark.parametrize("alpha,verdict", [(0.5, "held"), (0.0, "refuted")])
def test_astrometry_loader_and_scorer_on_the_dr4_layout(tmp_path, monkeypatch, alpha, verdict):
    mod = _script("tcrb_dr4_astrometry")
    monkeypatch.setattr(mod, "ROOT", tmp_path)
    p = tmp_path / "tcrb_epoch_astrometry.ecsv"
    _astrometry_table(alpha).write(p)
    a, meta = mod.load(p)
    assert len(a["t"]) == 90 and meta["agis_transits_lost"] == 0        # the unused SM value 99 never enters
    plx, err = meta["five_parameter_check"]["parallax"]
    assert abs(plx - 1.092) < 5 * err
    assert abs(meta["five_parameter_check"]["pmdec"][0] - 12.1) < 0.3
    assert mod.score(a)["verdict"] == verdict


def test_rv_loader_uses_the_observing_time_not_its_correction(tmp_path):
    mod = _script("tcrb_gaia_dr4")
    rng = np.random.default_rng(0)
    t = np.sort(rng.uniform(1700, 3700, 80))
    v = -27.8 + 23.8 * np.sin(2 * np.pi * (t + 2455197.5 - mod.T_MIN_PHOT) / 227.5528) + rng.normal(0, 0.3, 80)
    ok = np.arange(80) != 5
    v[5] = 400.0                                                        # flagged invalid by the archive
    p = tmp_path / "tcrb_epoch_parameters_rvs_single.ecsv"
    Table({"rad_vel_bary_corr": rng.normal(0, 15, 80), "obs_time_bary_corr": rng.normal(0, 3e11, 80),   # decoys first
           "obs_time_rv": t, "radial_velocity": v, "radial_velocity_error": np.full(80, 0.3),
           "raw_radial_velocity_error": np.full(80, 0.1),
           "rv_validity_flag": ["true" if x else "false" for x in ok]}).write(p)
    r = mod.rv_part(p)
    assert r["n_transits"] == 80 and r["n_valid"] == 79
    assert abs(r["K"] - 23.8) < 0.3 and all(r["checks"].values())


def test_epoch_photometry_reads_dr4_column_names(tmp_path):
    from celestrium.novae.tcrb import load_gaia_epoch
    p = tmp_path / "e.ecsv"
    cols = {}
    for b in ("g", "bp", "rp"):
        cols.update({f"{b}_obs_time": [1718.2, 1755.9], f"{b}_mag": [8.8, 9.0], f"{b}_flux": [5e6, 4e6],
                     f"{b}_flux_error": [5e3, 4e3]})
    Table(cols).write(p)
    g = load_gaia_epoch(p)["G"]
    assert np.allclose(g["jd"], [2456915.7, 2456953.4]) and np.allclose(g["err"], 1.0857e-3)
