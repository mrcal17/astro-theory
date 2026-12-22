# P3 · Calibrated triage engines, validated on real data

**Status**: rebuild; the first real labelled benchmark is chosen and proposed (EXP-2026-11) · **Code**: [`celestrium/engines/`](../../celestrium/engines/) (evidential ML), [`celestrium/transients/`](../../celestrium/transients/) (streams, multi-messenger, FRB, GW tiling, ToO), [`celestrium/explore/`](../../celestrium/explore/) (parked, synthetic-only)
**Scripts**: [`scripts/engines/`](../../scripts/engines/), [`scripts/transients/`](../../scripts/transients/), [`scripts/explore/`](../../scripts/explore/)
**Ledger**: EXP-2026-A, D, F, H, M, N, Q, R, S, T, U, V, X, 04, 11

## Question

Can evidential (Dirichlet) classifiers with conformal risk control make follow-up decisions that are both
useful and honestly calibrated **on the real sky**? The machinery exists (AstroJev family, RLCD calibration,
CRC gating, ToO serialisers). What does not exist yet is a single result on real, independently labelled data.

## What stands after the 2026-10-14 audit

- **EXP-G** (sound): ten live archive pipelines verified.
- Reusable machinery: Dirichlet heads, debiased calibration error, CRC routines, ToO serialisers (schema-valid), the CHIME/FRB loader.
- Everything else is synthetic-only, leaky, or withdrawn; see the audit notes in [`../ledger.md`](../ledger.md).

## EXP-2026-11 · Does vacuity earn its place? (proposed 22 December 2026)

The programme's central claim is that a network's *evidential vacuity* (how little evidence it has seen) tells us when not to trust it. Our gate uses it: `u_epi ≤ 0.35` before any large telescope is asked for. Nothing in this repo has ever tested that number on real data.

- **Data, proven.** The ZTF Bright Transient Survey benchmark released with FLARE (Sasli+, arXiv:2610.30656; MIT licence; commit `99ab6b0c`): 10,550 light curves with spectroscopic classes, 20 MB.
- **The test is a shift that happens in practice.** Spectra exist for bright objects and decisions are needed for faint ones. Train on bright objects up to 2021 (≤ 18.5 mag, 3,677). Calibrate on bright ones from 2022–23 (1,877). Recalibrate on a few faint ones from the same years (705). Test on faint ones from 2024 on (623), opened once.
- **No leaks.** Redshift, absolute magnitude, sky position and Galactic latitude are excluded. We checked the one column named `label` in the light curves: it is a constant −1.
- **Opponents.** Boosted trees with temperature scaling and split conformal sets; a five-network ensemble; the evidential network's own maximum probability.
- **Vacuity passes if**, keeping the most trusted 50 % of objects, it beats the best opponent's accuracy by ≥ 5 points *and* its own maximum probability by ≥ 2 points (95 % paired bootstrap).
- **Sets pass if** nominal 90 % sets cover ≥ 85 % of the Ia and of the core-collapse objects separately, with mean size ≤ 2.
- **If vacuity fails, we delete `u_epi ≤ 0.35`** from the gate and from CLAUDE.md §3.A.
- **Our prediction: it fails.** In a pilot on the development years only, vacuity carried almost the same information as one minus the maximum probability, and set coverage fell to 0.62–0.84 under the shift. The literature agrees: vacuity K/S depends on the number of classes (arXiv:2605.06382) and, for graph networks, on hyperparameters (arXiv:2610.03418). FLARE's own 90 % sets cover 55 % when a model trained on full light curves sees five-day ones.
- **Cost.** $0, CPU only, one session.

## Rerun queue (in priority order)

1. **EXP-2026-11** above. It replaces the Gaia DR3 + SDSS/DESI benchmark (F/H/M): the FLARE set is smaller, has real labels, and tests the shift that matters.
2. **Alert-stream replay** (A, R): the same classifier on archived ZTF alerts, with false discoveries counted per field (CLAUDE.md §3.J). Fink's Rubin alerts matched to TNS classes are the runner-up dataset.
3. **FRB with independent labels** (X): localised CHIME/ASKAP bursts with host redshifts as truth.
4. **Scheduling without an oracle** (N): screening outcomes sampled from the classifier's own posterior; report the gain with intervals.
5. Dropped: BALD target selection for 4MOST (EXP-04). The survey began on 26 November 2026 and we had not started.
6. Parked until there is real data: exoplanets (Q), cosmic dawn (S), space weather (T), GW tiling (U), flow cross-calibration (V).

## Engineering debt surfaced by the audit

- `scripts/engines/modal_train_astrojev.py` silently falls back to a synthetic corpus when the catalogue read fails: make it raise.
- Missing checkpoints silently give untrained weights in several scripts (CLAUDE.md §3.O).
- Four overlapping AstroJev modules duplicate the Dirichlet KL and encoder blocks; consolidate on `engines/astrojev.py`.
- `celestrium/dashboard.py` hard-codes experiment claims (including the uncomputed "4.9σ").
- `tests/test_real_data_streaming.py` uses random arrays, not real catalogues.
