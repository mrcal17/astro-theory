# Gaia DR4: predictions fixed before the data

**Date**: 2026-11-30
**Programme**: P2 · accreting white dwarfs and recurrent novae
**Verdict**: pre-registered on 30 November 2026; scored on 22 December: P2 and P4 held, P1 and P3 refuted as written (see the last section)

Gaia DR4 publishes, for the first time, every epoch measurement from 66 months of the mission: individual radial velocities, epoch photometry and epoch XP spectra for every source. We fix two sets of predictions before the release so that the data can prove them wrong. This page is committed on 30 November 2026; the git history dates it. Changes made after the data arrive will be logged as amendments with reasons, never edited in place.

## 1. T Coronae Borealis: four blind predictions

T CrB is a recurrent nova whose red giant orbits a white dwarf of about 1.35 M☉ every 227.6 days. Its orbit has been measured from the ground, but never from one instrument with uniform sampling over five years. DR4's epoch radial velocities make that possible.

| | Prediction | Basis | Refuted if |
|---|---|---|---|
| **P1** | Giant's RV semi-amplitude K = 23.8 ± 1.5 km/s at fixed P = 227.5528 d | M_WD 1.35, M_giant 0.93 M☉, i = 61° | \|K − 23.8\| > 3σ: the adopted masses or inclination are wrong |
| **P2** | The RV inferior conjunction coincides with the ellipsoidal light-curve minimum (JD 2461061.17 + n × 227.6) to within 0.05 in phase, modulo 0.5 | Geometry: ellipsoidal minima occur at conjunctions | Offset > 0.05: irradiation or a hot spot distorts the photometric ephemeris, and our eruption calendar inherits a bias |
| **P3** | A free-period RV scan peaks in 227.46–227.61 d | Spread of published periods | Outside: the period is changing or the literature is inconsistent |

The circular-orbit fit marginalises over a jitter term set so that χ²/dof = 1, and its uncertainties come from 4,000 Monte Carlo resamplings. Two further checks were tested on DR3 data and are therefore not blind: the G-band ellipsoidal amplitude (0.105 mag) and the bluing of BP−RP through the 2015 onset of the super-active phase (−0.32 ± 0.03 mag/yr). DR4 extends both to 2020.

Code: [`scripts/novae/tcrb_gaia_dr4.py`](../../scripts/novae/tcrb_gaia_dr4.py), [`celestrium/novae/orbit.py`](../../celestrium/novae/orbit.py).

### Addendum, 30 November: a fourth prediction, from the astrometry

Added before the release; P1–P3 are unchanged. T CrB's DR3 astrometry is noisier than a single star's (RUWE 1.64), and DR3 published no orbital solution for it. The orbit alone can explain the excess. With a = 0.96 AU and the giant carrying the light, the photocentre should move by α = 0.41–0.62 mas at ϖ = 1.092 mas. The range spans hot-component light fractions 0–0.2 and i = 55–67°. That predicts 0.22–0.36 mas rms along the scan. RUWE implies 0.13–0.39 mas, if the per-transit precision for a G = 8.7 star is 0.10–0.30 mas (an assumed band). The two overlap. Convective jitter of the giant's photocentre is not modelled, so this is a consistency check, not a detection.

| | Prediction | Refuted if |
|---|---|---|
| **P4** | DR4 epoch astrometry shows a photocentre orbit at the spectroscopic period with semi-major axis 0.41–0.62 mas | No periodic signal at 227.5 d above the noise, or α outside the band at > 3σ: the hot component contributes more light than assumed, or the mass ratio is wrong |

**How P4 will be scored (fixed 30 November, before the data).** Each field-of-view transit is fitted as five astrometric parameters plus a circular photocentre orbit at P = 227.5528 d. The orbit enters through four linear Thiele–Innes constants, so the fit is ordinary weighted least squares. A jitter term brings χ²/dof to 1. "A periodic signal above the noise" means the nested F-test against the single-star model gives p < 10⁻³ *and* a free period scan (60–1200 d, skipping 330–400 d where a yearly orbit and the parallax are degenerate) peaks within 10 d of 227.5 d. "Outside the band at > 3σ" uses the Monte Carlo spread of α. On Gaia-like synthetic sampling (90 transits, 0.1–0.3 mas noise plus 0.1 mas jitter) the scorer holds an injected 0.5 mas orbit 50 times out of 50 at every noise level, never holds on pure noise or on a 1.0 mas orbit, and holds a 0.15 mas orbit at most 10 % of the time. Code: [`scripts/novae/tcrb_dr4_astrometry.py`](../../scripts/novae/tcrb_dr4_astrometry.py), [`celestrium/novae/astrometric_orbit.py`](../../celestrium/novae/astrometric_orbit.py); dry run (synthetic validation, not a result): `docs/results/tcrb_dr4_p4_dryrun.json`.

If P4 holds, the shape of the astrometric ellipse gives the inclination independently of the light-curve models, and with K from P1 it gives the two masses. That is the measurement the eruption-timing arguments have been missing. Code and numbers: [`scripts/novae/rn_astrometric_wobble.py`](../../scripts/novae/rn_astrometric_wobble.py), `docs/results/p2_rn_astrometric_wobble.json`. RS Oph is consistent in the same way, but its 454-day period is close enough to a year that the parallax fit absorbs part of the signal, so it carries no prediction.

## 2. How many T CrB analogues are there? (EXP-2026-08)

**Question.** T CrB and RS Oph are symbiotic recurrent novae: massive white dwarfs fed by red giants. About 300 Galactic symbiotic stars are confirmed, against population estimates of 10³–10⁵. How many unrecognised symbiotics does DR4 reveal, and which ones most resemble T CrB?

**Design.**
- **Positives:** confirmed Galactic symbiotics (New Online Database of Symbiotic Variables, Merc et al. 2019, as updated).
- **Negatives:** field red giants matched in G and BP−RP. Symbiotics are about 10⁻⁵ of giants, so label noise is negligible.
- **Features, intrinsic only:**
  - XP-spectrum Hα and blue-excess indices;
  - DR4 epoch-photometry variability (scatter beyond the orbital term, and colour–magnitude slope);
  - WISE colours, GALEX UV excess, eROSITA eRASS1 X-ray to optical flux;
  - RUWE.
  - Missing bands are handled by the evidential (AstroJev) heteroscedastic missing-band model.
- **Excluded from features:** sky position and Galactic latitude, so the classifier cannot learn the survey footprint.
- **Hold-out by discovery epoch:** train on symbiotics known before 2010; test on those found since, mostly by Hα surveys. The question is whether the method would have found the recent discoveries.
- **Error control:** conformal p-values calibrated on held-out negatives, with Benjamini–Hochberg at a false-discovery rate of 0.10. Every candidate carries a posterior interval and an epistemic-vacuity score.

**Gates, fixed now.**
- **C1, recovery.** Hold-out recall at FDR 0.10 must be ≥ 0.5. If it is below 0.3, the method is refuted and no candidate list is published.
- **C2, no spatial leak.** Among negatives, the score's rank correlation with |b| must satisfy |ρ| < 0.1.
- **C3, shuffle null.** With labels permuted, the number of candidates must be consistent with the nominal FDR.

**Predictions.**
- **Q1:** 30–300 new symbiotic candidates with G < 17 at FDR 0.10. Below 30 means Gaia adds little beyond Hα surveys. Above 300 means either the population is large or C3 is failing.
- **Q2:** T CrB, RS Oph, V3890 Sgr and V745 Sco all rank in the top 5 % of the known symbiotics on a T CrB-likeness score: Mahalanobis distance to the T CrB/RS Oph centroid in feature space. If any falls outside the top 20 %, the score does not capture what makes a recurrent nova.

**Cost and follow-up.** Under $3 of Modal compute. Spectroscopic confirmation of candidates needs outside telescopes and is not part of this test.

## Scoring

Each prediction will be marked held or refuted on this page, with the numbers, within a week of the release. Results enter the [ledger](../ledger.md) as EXP-2026-08 and under EXP-2026-Y.

---

## Scores, 22 December 2026 (added after the data; nothing above this line was changed except the verdict line)

DR4 opened on 2 December. We scored it on 22 December, thirteen days later than the week we promised. The column mapping for DR4's files was committed before any verdict (commit 251399a); the rules are the ones fixed above. T CrB has 87 valid radial velocities and 202 astrometric transits, between October 2014 and January 2020.

| | Prediction | Measured | Verdict |
|---|---|---|---|
| **P1** | K = 23.8 ± 1.5 km/s | 24.21 ± 0.09 km/s | **Refuted as coded**: 4.6σ using the fit error alone. The table above allows ±1.5 km/s, and by that reading it holds easily (0.27σ). We wrote two different rules and must own the stricter one. The verdict also depends on the fit: the Gaia team's own multi-harmonic model gives 23.87 ± 0.09 km/s, which passes both rules. We score our registered circular fit. |
| **P2** | RV and light-curve conjunctions agree to 0.05 in phase | 0.003 | **Held** |
| **P3** | Free period scan peaks in 227.46–227.61 d | 227.3 d | **Refuted as written**, but the test was badly designed: DR4's own period uncertainty is comparable to the 0.15 d window (bootstrap over visits: ± 0.11 d; the Gaia team's own fit: ± 0.38 d). It says nothing about a changing period. |
| **P4** | Photocentre orbit of 0.41–0.62 mas at the spectroscopic period | 0.435 ± 0.033 mas; F = 79, p ≈ 10⁻³⁹; free scan peaks at 225.9 d | **Held** |

Results: `docs/results/tcrb_gaia_dr4.json`, `docs/results/tcrb_dr4_p4.json`.

**Four corrections and notes on this page.**
1. *Name clash.* The scoring script and the programme page used "P4" and "P5" for two photometry checks (ellipsoidal amplitude, bluer in 2015–16). Those were never blind. P4 here always means the astrometric wobble.
2. *"With K from P1 it gives the two masses" was wrong.* The wobble depends on the giant's orbit *and* on how much light the hot component adds. That leaves two equations and three unknowns, so one more input is needed.
3. *P1–P3 are three days older than this page.* They were first written in the script on 27 November (commit 09d2940), which is the date in the results file. The page and P4 followed on 30 November. All of it predates the release.
4. *EXP-2026-08 has not run.* Between the pre-registration and today the Gaia team published its own DR4 symbiotic catalogue (Merc+, arXiv:2612.03528: 468 sources, 75 never suggested before). The census as designed here would repeat it. It is re-scoped in the [programme page](../programmes/novae.md#standing-hypotheses-and-proposals-22-december-2026), and C1–C3, Q1 and Q2 stay unscored.

### Exploratory: do the two orbits agree?

This part was done after the scores and is not a pre-registered test. The astrometric fit never saw the radial velocities, but the velocities also fix *when* the giant is nearest to us. If the wobble is the orbit, the two must agree on that date.

- **They agree.** The astrometric orbit is offset by 4.1° ± 5.5° (2.6 days out of 227.6). A wrong orbit would land this close about 5 % of the time. The result is stable when any one visit is dropped (2.4° to 7.3°), and when colour, brightness, acceleration or yearly terms are added.
- **The same test on 14 ordinary binaries works.** We picked spectroscopic–astrometric binaries of similar period, brightness and wobble from DR4 in random order. Their offsets scatter as the errors say they should (rms 0.95σ, worst 2.3σ), and we recover their published wobble sizes. The controls also caught a bug: our first version subtracted the time zero point twice and showed a false 4σ mismatch.
- **Inclination: 62° ± 6°** (± 4° from the fit, ± 4° more from resampling visits). This is independent of any light-curve model and agrees with Munari+ 2025 (61°).
- **What it says about the masses.** K, the period and this inclination give a white dwarf of 1.37 (+0.15, −0.10) M☉ *if* the giant is 0.93 M☉. For giants of 0.70 and 1.12 M☉ it is 1.21 and 1.49 M☉. The last value is above the 1.44 M☉ limit, which mildly favours a giant lighter than about 1 M☉. The hot component then supplies 19 % ± 5 % of the G-band light.
- **Why P1 failed.** The velocities show a second harmonic of 0.62 ± 0.11 km/s, which a circular orbit does not have. Tidal distortion of the giant can produce one. K itself is uncertain by about 0.15 km/s once transits minutes apart are not counted as independent.
- **Which star is in front.** The deeper light minimum falls within 0.01 in phase of the moment the giant is *nearest* to us. That settles a question left open on 14 October: the published ephemeris has no half-orbit error. Our Roche model puts the deeper minimum on the wrong side, so it is missing light on the face the giant turns to the white dwarf.

Code: [`scripts/novae/tcrb_dr4_orbit_joint.py`](../../scripts/novae/tcrb_dr4_orbit_joint.py), [`scripts/novae/tcrb_dr4_phase_controls.py`](../../scripts/novae/tcrb_dr4_phase_controls.py); numbers: `docs/results/tcrb_dr4_orbit_joint.json`, `docs/results/tcrb_dr4_phase_controls.json`. Caveats: the giant's surface convection moves its light centre by an amount we fit only as extra noise (0.15 mas per transit), and the hot component brightened and reddened during the mission, which we treat as constant.
