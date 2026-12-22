"""Hermetic checks for the December 2026 scripts: H-alpha measurement, DR4 time offset, BAO distances, conformal gate."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


def _load(rel):
    sp = importlib.util.spec_from_file_location(Path(rel).stem, ROOT / rel)
    m = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(m)
    return m


def test_halpha_finds_a_line_and_ignores_a_flat_continuum():
    n = _load("scripts/novae/dr4_unrecorded_novae.py")
    x = np.arange(0, 60, 0.98)
    e = np.full_like(x, 2.0)
    flat = 100 + 0.5 * x
    r, sn, _ = n.halpha(x, flat, e)
    assert abs(r) < 0.01 and abs(sn) < 1
    r, sn, cen = n.halpha(x, flat + 900 * np.exp(-0.5 * ((x - 15.76) / 1.0) ** 2), e)
    assert r > 2 and sn > 50 and abs(cen - 15.76) < 0.3


def test_corrupted_gaia_windows_are_rejected():
    n = _load("scripts/novae/dr4_unrecorded_novae.py")
    x = np.arange(0, 60, 0.98)
    y = 50 + 900 * np.exp(-0.5 * ((x - 15.76) / 1.0) ** 2)
    assert not n.glitch(y)                                                        # a strong line is a spectrum
    y[30:33] = 1e5
    assert n.glitch(y)                                                            # three saturated samples are not


def test_orbit_fit_returns_the_injected_phase_and_the_old_offset_bug_would_break_it():
    """22 Dec 2026: DR4 times are already days since J2010.0; subtracting it again moved the phase by 16.6 d."""
    j = _load("scripts/novae/tcrb_dr4_orbit_joint.py")
    rng = np.random.default_rng(4)
    P, Tc, n, sig = 227.5528, 2455825.694 - j.T0, 400, 0.05
    a = {"t": np.sort(rng.uniform(1835, 3672, n)), "psi": rng.uniform(0, 2 * np.pi, n), "f": rng.normal(0, 0.7, n)}

    def phase(Tc_used):
        M5, O = j.design(a, Tc_used, P)
        c = np.linalg.lstsq(np.hstack([M5, O]) / sig, a["w"] / sig, rcond=None)[0][5:]
        return j.campbell(*c)

    al, ci = 0.45, np.cos(np.radians(60))
    M5, O = j.design(a, Tc, P)
    a["w"] = O @ np.array([al, 0.0, 0.0, al * ci]) + M5 @ np.array([0.3, -0.2, 1.1, 0.5, -0.4]) + rng.normal(0, sig, n)
    good, bad = phase(Tc), phase(Tc - j.T0)
    assert good[0] == pytest.approx(al, abs=0.02) and abs(j.wrap180(good[2])) < 4
    assert abs(j.wrap180(bad[2])) > 20


def test_bao_distances_and_theta_star():
    b = _load("scripts/theory/bao_cmb_mismatch.py")
    assert b.E(0.0, 0.67, 0.142, -1, 0) == pytest.approx(1.0)
    assert abs(b.THETA_CAL - 1) < 0.005                                          # the fitting formula is good to 0.5 %
    assert b.r_drag(0.02237, 0.14237) == pytest.approx(147.09, abs=0.3)          # Planck 2018
    assert b.D_M(0.01, 0.7, 0.147, -1, 0) == pytest.approx(299792.458 * 0.01 / 70, rel=0.01)


def test_the_calibrated_gate_is_p_above_lambda_not_the_set_formula():
    """CLAUDE.md 3.A: calibration selects p >= lambda. With rare targets the set formula p >= 1 - lambda is far less pure."""
    from celestrium.engines.astrojev import conformal_risk_control_calibrate

    rng = np.random.default_rng(1)

    def draw(n):
        y = (rng.random(n) > 0.1).astype(int)
        p = np.where(y == 0, rng.beta(6, 2, n), rng.beta(1, 5, n))
        return np.column_stack([p, 1 - p]), y

    gate, sets = [], []
    for _ in range(40):
        lam = conformal_risk_control_calibrate(*draw(300), alpha_risk=0.05)["lambda_hat"]
        p, y = draw(5000)
        for rule, out in ((p[:, 0] >= lam, gate), (p[:, 0] >= 1 - lam, sets)):
            out.append((rule & (y != 0)).sum() / max(rule.sum(), 1))
    assert np.mean(gate) < 0.08
    assert np.mean(sets) > 0.4
