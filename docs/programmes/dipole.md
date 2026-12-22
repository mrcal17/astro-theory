# P1 · Cosmic dipole (Euclid DR1 line)

**Status**: active; Euclid DR1-Foundation released 12 Nov 2026 and forecast on its real footprint (a dress rehearsal: 1.6σ); complete DR1 mid-2027; Zone of Avoidance hard-band test scored 22 Dec 2026 (undecided at this depth) · **Code**: [`celestrium/dipole/`](../../celestrium/dipole/) · [`scripts/dipole/`](../../scripts/dipole/) · earlier pipeline in [`Archive/2026-06-G-dipole/`](../../Archive/2026-06-G-dipole/ARCHIVE.md)
**Ledger**: EXP-2026-B, E, I, J, K, L, O, P, W, 01, 05, 07, 07b

## What stands after the 2026-10-14 audit

- **Machinery worth keeping**: pseudo-C_l mask deconvolution (B), injection–recovery linearity (K, sound as synthetic validation), affine-invariant MCMC with R̂ diagnostics (P), raw-sample selection-function deprojection and literature reconciliation (L), real-catalogue object mining (I).
- **Not supported as claimed**: the "4.9σ" tension (never computed), the >100σ cloud null (E), the ΔBIC = +180.7 multi-tracer result (W, nested-likelihood violation), all significances from independent-Poisson likelihoods (O, P, W), and anything using classifier weights trained with (l, b) features (B, J).

## Rerun item 1 done: CatWISE and Quaia with clustering-aware errors (2026-11-27, EXP-2026-07)

Same estimator on every sample: a Poisson fit of monopole + dipole (+ an ecliptic-latitude template for CatWISE) times the selection function, in ICRS at nside 64. Each variant gets 2,000 mocks with Gaussian clustering, plus the kinematic dipole along the CMB direction. The clustering amplitude is fitted to the data's own residual pseudo-C_ℓ over 8 ≤ ℓ ≤ 60, so the mocks carry as much large-scale power as the real sky. Code: `scripts/dipole/quasar_dipole_maps.py` → `scripts/dipole/modal_quasar_dipole.py`. Results: `docs/results/p1_quasar_dipole_rerun.json`.

| sample, cut | N | D | D / D_kin | (l, b) | excess over kinematic |
|---|---|---|---|---|---|
| Secrest+21 published, \|b\|>30 | 1.26M | 0.0158 | 2.2 | (240, 28) | **4.0σ** |
| Secrest+21, \|b\|>40 | 0.94M | 0.0128 | 1.8 | (235, 33) | 1.8σ |
| Secrest+21, \|b\|>50 | 0.62M | 0.0133 | 1.8 | (231, 30) | 1.2σ |
| Quaia G<20.0, \|b\|>30 | 0.53M | 0.0173 | 3.4 | (304, 30) | 4.0σ |
| Quaia G<20.0, \|b\|>40 | 0.40M | 0.0109 | 2.1 | (257, 50) | 1.7σ (p_amp 0.13) |
| Quaia G<20.0, \|b\|>50 | 0.27M | 0.0122 | 2.4 | (231, 34) | 0.9σ (p_amp 0.25) |
| Quaia G<20.5, \|b\|>30 / 40 / 50 | 0.91 / 0.68 / 0.46M | 0.020 / 0.0125 / 0.0116 | 4.3 / 2.7 / 2.5 | (334,34) / (324,63) / (256,66) | 7.8 / 4.9 / 3.4σ |

What this says:
- **Reproduction:** on Secrest's own sample (Zenodo 8303800, their 292 exclusion circles) the amplitude and direction come back to within 2% and 2°. With clustering-aware mocks the excess is 4.0σ, not their 4.9σ. That sits between Bashir+25 (3.3–3.6σ, arXiv:2511.00822) and the original.
- **CatWISE is self-consistent across cuts:** the amplitude stays at 1.8–2.2× kinematic and the direction stays within 10° of (235, 30). The significance falls only because the sky shrinks. Latitude cuts do not explain the excess away. Selection templates may: see the December 2026 literature below.
- **Quaia is not self-consistent across cuts:** the |b|>30 excess comes from the 30–40° band. At |b|>40° the G<20.0 dipole points 5° from the CMB and its amplitude is consistent with kinematic, in line with Mittal+24. G<20.5 drifts in direction too (334° → 256°), so its selection function is not good enough near the plane. Without the selection function the dipole is 0.041.
- **Clustering is not the story:** the fitted clustering amplitude raises σ_D by only 5–10% over shot noise. The quasar dipole error budget is shot noise plus systematics. Our own June CatWISE pull (no dereddening, no artefact masks) gave 0.026 with residual power 11–32× clustering. It is recorded as contaminated and must not be cited.
- **The open question this leaves:** at |b|>40°, CatWISE (235, 33) and Quaia G<20.0 (257, 50) differ by about 25°, and their amplitudes are 1.8× and 2.1× kinematic. Are they one consistent dipole, and is it kinematic? The two samples share WISE photometry and many objects, so they are not independent. A joint fit has to model the shared shot noise (cross-match) and the shared WISE scan systematics (ecliptic template). Proposed below as the next experiment.

Caveats: Gaussian rather than lognormal fields; CatWISE borrows the Quaia n(z) shape, with its amplitude rescaled to the data (r ≈ 2.5–2.9); no stellar-contamination model; the |b| variants are nested, not independent. p_amp = 0.0005 is the 1/2001 floor, so for those rows quote the χ² excess.

**Extension (2026-11-28):** redshift and magnitude slices plus a disjoint split of the two catalogues (in both, CatWISE-only, Quaia-only), with Gaia membership selection modelled. The excess sits only in subsets with excess residual large-scale power. The cleanest set, doubly confirmed quasars with r ≈ 1.3, gives about 2× kinematic at 1.5–2.6σ. Write-up: [`docs/notes/quasar-dipole-systematics.md`](../notes/quasar-dipole-systematics.md).

## Zone of Avoidance (EXP-2026-05, re-scoped 2026-11-30)

Every dipole measurement masks the Galactic plane, |b| < 20–30°, because optical and even mid-IR quasar selection fails there: dust reddens, stars crowd. X-rays above 2 keV and the WISE bands both go through most of the dust. (Corrected 22 Dec 2026: the first version said nobody had matched this pair in the plane. Salvato+ 2025, arXiv:2509.02842, A&A 704, A344, published eRASS1 × CatWISE counterparts outside the Legacy Survey area, 55,326 sources at 83 % purity and completeness. We found no published test of how *uniform* such a sample is with latitude, so gates Z2 and Z3 are the open part.)

**Question.** In the eRASS1 half of the sky (l > 180°), how far into the plane does an X-ray-selected AGN sample, confirmed by a CatWISE counterpart, keep the same surface density it has at high latitude?

**Why it is hard.** CatWISE holds about 8 × 10⁴ sources per deg² at b = 0 against about 28 eRASS1 sources per deg². With eRASS1 positional errors of a few arcsec, chance coincidences dominate a naive match. The false-match rate is therefore measured, not modelled: we re-run the match against the eRASS1 positions shifted by 1–3 arcmin, many times.

**Plan.**
1. Pull eRASS1 Main (DET_LIKE > 6, EXT = 0) and the CatWISE sources within 3σ of each X-ray position for |b| < 30° and a control strip at 40° < |b| < 60°.
2. Match by likelihood ratio, using positional error, W1 magnitude prior and W1 − W2 colour.
3. Veto stars by Gaia parallax over error > 5 (DR4 from 2 Dec, else DR3).
4. Count AGN, meaning reliable matches with W1 − W2 ≥ 0.5, per deg² in |b| bins and in E(B−V) bins. Normalise by the eRASS1 exposure so the scan pattern is not mistaken for structure.

**Gates, fixed now.**
- **Z1, match purity.** The shifted-position false-match fraction must be < 0.2 at |b| < 10° after the reliability cut. Otherwise the plane is unusable at eRASS1 depth, and that is the result.
- **Z2, uniformity.** The verdict is the lowest |b| at which the exposure-corrected AGN density agrees with the high-latitude control within 10 %, with errors from 200 bootstrap resamplings of sky patches.
- **Z3, no imprinted structure.** The density must not correlate with CatWISE source density at fixed |b|, |ρ| < 0.1. Crowding that leaks into the counts would otherwise imprint the Galaxy on the dipole.

**Milestones.** Data in hand by **7 December 2026**; result and ledger entry by **14 December 2026**. Both are on the observing calendar.

**First look (30 November, raw X-ray counts only).** eRASS1 Main v1.2 has 903,519 point sources with DET_LIKE_0 > 6 in the German half-sky; the median positional error is 4.3″. Their surface density falls from 49.5 ± 0.1 per deg² at 40° < |b| < 60° to 37.5 at 10–15° and 27.7 ± 0.1 at |b| < 5°, which is 0.56 of the high-latitude value. The median exposure barely changes with latitude (141–168 s), so this is absorption of the 0.2–2.3 keV band by Galactic gas, not scan depth. Stars add sources in the plane, so the AGN deficit there is larger still. The soft band alone will not fill the mask near b = 0; the counterpart step should add the eRASS1 Hard catalogue (2.3–5 keV) and test whether its density stays flat. Script: [`scripts/dipole/zoa_erass1_counts.py`](../../scripts/dipole/zoa_erass1_counts.py); numbers: `docs/results/p1_zoa_erass1_counts.json`.

**Result, hard band (22 December 2026, eight days late).** The first look showed that the soft band cannot carry the plane, so we ran the hard-band arm: 4,879 point sources from the eRASS1 Hard catalogue (2.3–5 keV, l > 180°, detection likelihood ≥ 12), matched to CatWISE within 3σ, cut at W1 − W2 ≥ 0.5 and W1 < 15, with Gaia DR3 stars removed. The rules were written down on 22 December before any match, but after the 30 November first look. The soft-band arm (steps 1–2 on eRASS1 Main) was not run, because Salvato+ 2025 already did that match. Script: [`scripts/dipole/zoa_erass1_hard.py`](../../scripts/dipole/zoa_erass1_hard.py); numbers: `docs/results/p1_zoa_erass1_hard.json`.

| \|b\| | hard sources | AGN | false matches | hard sources / model | AGN / model |
|---|---|---|---|---|---|
| 0–5° | 545 | 121 | 4.4 % | 1.49 ± 0.16 | **0.55 ± 0.07** |
| 5–10° | 483 | 172 | 0.1 % | 1.25 ± 0.11 | 0.76 ± 0.09 |
| 10–15° | 437 | 205 | 0.2 % | 1.13 ± 0.09 | 0.90 ± 0.09 |
| 15–20° | 427 | 196 | 0.3 % | 1.11 ± 0.10 | 0.86 ± 0.09 |
| 20–30° | 907 | 494 | 0.1 % | 1.24 ± 0.12 | 1.14 ± 0.12 |
| 30–40° | 697 | 418 | < 0.1 % | 1.10 ± 0.07 | 1.11 ± 0.08 |
| 40–60° (control) | 950 | 537 | < 0.1 % | 0.98 ± 0.05 | 0.95 ± 0.05 |
| 60–90° | 433 | 260 | < 0.1 % | 0.91 ± 0.05 | 0.95 ± 0.06 |

"Model" is the density expected from survey depth, which follows ecliptic latitude, fitted at |b| > 30°. Errors come from 200 bootstraps of sky patches.

- **Z1, purity: passed.** 1.9 % false matches at |b| < 10°, against a limit of 20 %. Asking for an AGN colour removes almost every chance match, even in the plane.
- **Z2, uniformity: undecided.** No bin below 40° is within 10 % of the control. But the errors are 7–12 % per bin, as large as the gate itself, so this sample cannot pass or fail a 10 % test. What it does show is a real loss inside 10°: 2.7σ low at 5–10° and 6.8σ low inside 5°.
- **Z3, no imprint: failed.** AGN density rises with CatWISE source density: ρ = +0.19 against a limit of 0.1 (p = 0.02, 148 patches). At fixed |b| and ecliptic latitude it is still +0.26. Crowding would give a negative sign, so this looks like shared survey depth that the ecliptic model does not remove.
- **What it means for the dipole.** Hard X-rays plus an infrared colour do find clean AGN deep in the plane. They do not yet give a uniform sample there, and with about 2,400 AGN in all, the shot noise on a dipole is several times the kinematic signal. The mask cannot shrink on this evidence.

**Next for this test.** Run Z2 and Z3 on the published Salvato+ 2025 table, and on eROSITA DR2 (released 31 July 2026, deeper). Both servers were unreachable on 22 December.

## What the 2026 literature changes (review of 22 December 2026)

- **The CatWISE excess shrinks when selection is fitted, not masked.** Williams (arXiv:2612.35505, 21 Dec) fits selection templates and finds the excess falling from 4.7σ to 3.1σ and from 2.1× to 1.7× kinematic, with the direction moving about 40° to (191°, 35°). The errors are Poisson only. Our EXP-2026-07 has the opposite strength and weakness: clustering-aware errors, but one ecliptic template. **Neither paper nor repo has done both at once.** That is now the top item in the queue.
- **Other samples still see an excess.** AllWISE at 2.1×, 3.9σ (Lee, arXiv:2608.06458). Radio at 5.7σ (Land-Strykowski+, arXiv:2607.25703), though RACS counts carry a temperature-dependent systematic (arXiv:2610.35207).
- **Redshift dipoles, which do not depend on counting sources, look kinematic.** DESI gives 358 +55/−48 km/s (arXiv:2608.30914) and 444 ± 204 km/s (arXiv:2606.00551), against 370 km/s from the CMB.
- **The cross-dipole idea needs new partners.** Our November note proposed CatWISE-only × Quaia-only on the grounds that their systematics are unrelated. They are not: Quaia uses unWISE photometry too. Several joint fits also exist (arXiv:2206.05624, 2305.15335, 2406.01871, 2503.02470, 2509.18689). NVSS × CatWISE with shared objects removed is the cleaner pair, after a power forecast.
- **Gaia DR4 gives two new inputs:** Gaia-CRF4 (2.83 million quasars, 14,510 of them at |sin b| < 0.1; arXiv:2612.06165) and a 5.37-million-row quasar candidate table (arXiv:2612.02792). DR4's known issues warn of quasars with large negative parallaxes and of wrong crossmatches in the reference frame, so cut on neither blindly.

## Standing hypotheses

| | Hypothesis | Now | What would refute it |
|---|---|---|---|
| **H1** | The CatWISE excess is at least partly selection | open, strengthened by Williams 2026 | Templates and clustering mocks fitted together leave > 4σ with the direction unchanged |
| **H2** | Quaia's excess is contamination and selection, not sky | supported for G < 20 (EXP-2026-07: consistent with kinematic at \|b\| > 40°, and in every bin below z = 2.5) | The z < 2.5, \|b\| > 40° dipole exceeds kinematic at > 3σ with DR4 quasars |
| **H3** | A dipole can be measured inside today's Galactic mask | not supported at eRASS1 hard-band depth | already failing: Z3, and a 45 % deficit inside 5° |

## Rerun queue

0. **EXP-2026-07b, templates and clustering together** (proposed 22 Dec 2026, gates to be fixed before running). Refit the Secrest+21 CatWISE sample with Williams-style selection templates free, and judge the excess on our 2,000 clustering mocks passed through the *same* template fit. Injection first: the fit must return an injected kinematic dipole to within 10 %, because free templates can absorb a real one. About one Modal run.

1. ~~**Clustering-aware errors**~~ done for CatWISE (Secrest+21) and Quaia, 2026-11-27 (EXP-2026-07, above). Remaining: NVSS/RACS/LoTSS (DR3, 19 Feb 2026) radio samples. The rule stays: no significance without ≥ 10³ mocks on the real mask and selection function, or a jackknife over sky patches.
2. **Purification without spatial priors**: retrain without (l, b), assert checkpoint loads, model the post-cut selection mask (fixes B, J, L).
3. **Multi-tracer co-inference** with a working optimiser (verify max lnL(H2) ≥ max lnL(H1)) and overdispersed likelihood (fixes W).
4. **Euclid DR1**: ~~σ_D forecast on the real DR1-Foundation footprint~~ done 2026-11-27 (1.6σ with 2,000 mocks: a dress rehearsal, it cannot separate the claimed anomaly from clustering). The measurement waits for the complete DR1 (mid-2027). The headline is a measurement with honest errors, whatever its sign.

## Euclid: why it matters and what DR1 can do

**Why.** Every published dipole excess above 3σ rests on WISE, radio or Gaia selection. Euclid's wide survey is deep, optical plus near-infrared, and selected independently of all three. A Euclid dipole is therefore the cleanest test of whether the excess is on the sky or in the catalogues. The expected kinematic amplitudes were fixed in advance from Euclid's own number-count slopes and spectral indices (50,000 Monte Carlo draws): 0.0047 ± 0.0002 for VIS galaxies, 0.0046 ± 0.0001 for the combined galaxy sample, 0.0056 ± 0.0004 for quasars.

**What DR1-Foundation can do (released 12 Nov 2026): rehearse.** Three forecasts, each more realistic than the last, separate a dipole of 0.012 from the kinematic 0.0047:

| Forecast | Footprint | Clustering model | σ_D | Separation |
|---|---|---|---|---|
| Sept 2026 | three model patches, 1,900 deg² | quadrupole only | 0.0040 | 1.8σ |
| 27 Nov 2026 | the real one: 10,990 VIS tiles, ≈2,410 deg² at ≥ 50 % coverage | quadrupole only | 0.0039 | 1.86σ (quasars alone 1.27σ) |
| 27 Nov 2026 | the same | full C_ℓ to ℓ = 191, 2,000 mocks | **0.0046** | **1.6σ** |

- **The limit is sky, not depth.** Shot noise is negligible (0.0004). On so small a mask, ordinary clustering leaks into the dipole, and under clustering alone the 95th percentile of |D| is 0.014, as large as the claimed anomaly. The estimator itself is unbiased: an injected 0.012 comes back as 0.0121 ± 0.0002.
- **These errors are a lower bound.** Stars, depth and extinction are not in the mocks yet.
- **What would make it a measurement:** wider sky (the complete DR1, tentatively 16 June 2027, then DR2), or a joint fit with Quaia and CatWISE that shares the cut-sky multipoles.
- **Inputs already located in the archive:** `dr1.mer_catalogue_wide_survey` (478 columns; six sample tiles give about 16 clean galaxies per arcmin² at I_E < 24.5), `dr1.phz_catalogue` (photo-z per source), and the `vmpz_healpix_*` footprint, depth and bitmask maps, which are the selection function we need.

Code: `celestrium/dipole/forecast.py` (`celestrium forecast`), `mocks.py` (`celestrium mock`), `ellis_baldwin.py` (`celestrium ellis-baldwin`); `scripts/dipole/euclid_dr1f_footprint_forecast.py` and `modal_dr1f_mocks.py` → `docs/results/euclid_dr1f_footprint_forecast.json`, `euclid_dr1f_mocks.json`. The June–September 2026 preparation notes that stood here are in the git history (last at commit 867ee4c).
