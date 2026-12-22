# docs/ — map

| Where | What | Kind |
|---|---|---|
| [`ledger.md`](./ledger.md) | Every experiment (EXP-2026-A…Z, 01–11) with data, artifacts, findings and the 2026-10-14 audit status | **source of truth** |
| [`programmes/`](./programmes/) | One page per research programme: question, what stands, rerun queue | living |
| ↳ [`dipole.md`](./programmes/dipole.md) | P1 cosmic dipole / Euclid DR1 | |
| ↳ [`novae.md`](./programmes/novae.md) | P2 accreting white dwarfs & recurrent novae (T CrB) | |
| ↳ [`transients.md`](./programmes/transients.md) | P3 calibrated triage engines on real data | |
| ↳ [`theory.md`](./programmes/theory.md) | P4 theory threads / idea ledger | |
| ↳ [`particles.md`](./programmes/particles.md) | P5 particles and the dark sector (CERN open data, Fermi, direct detection) | |
| [`results/`](./results/) | Machine-readable results JSON written by the scripts | generated |
| [`figures/`](./figures/) | All figures (`figures/tcrb/` for P2) | generated |
| [`reference/`](./reference/) | Stable reference: data atlas, imaging guide, literature reviews, local papers (`papers/`, git-ignored) | reference |
| [`engineering/roadmap.md`](./engineering/roadmap.md) | Instrument (CLI/kernel/site) architecture and phase log | living |
| [`manuscripts/`](./manuscripts/) | Paper prospectus and drafts (claims predate the audit; check the ledger) | drafts |
| [`history/`](./history/) | Devlogs, superseded plans and overview docs, kept for the record (not maintained; may overclaim) | archive |

Dated observables and data releases: `python -m celestrium calendar` (source: `celestrium/watchlist.py`).

## Programme board

The one place to see every programme side by side. Update it whenever a programme's state or next step changes;
the programme page holds the detail, the ledger holds the results.

| Programme | State | What stands | Next step | Next date |
|---|---|---|---|---|
| **P1** [Cosmic dipole](./programmes/dipole.md) | active | CatWISE and Quaia with clustering-aware errors (EXP-2026-07): CatWISE excess 4.0σ, Quaia consistent with kinematic at \|b\| > 40°. Hard X-rays find clean AGN in the plane but not a uniform sample (EXP-2026-05) | **EXP-2026-07b**: selection templates and clustering in one fit | Full Euclid DR1, about 16 June 2027 |
| **P2** [Recurrent novae](./programmes/novae.md) | active | T CrB's orbit seen in Gaia DR4 astrometry (EXP-2026-Y: two predictions held, two refuted as written); V347 Nor 1943 nova candidate (EXP-2026-Z); Gaia's own spectra support four of NEOWISE's missed nova candidates, two of them unnamed (EXP-2026-09 pilot) | **EXP-2026-09**: what does Gaia say about every other missed eruption? Then EXP-2026-10 (black holes on plates) and the re-scoped EXP-2026-08 | T CrB optical fade 28 Dec; eruption windows from late Feb 2027 |
| **P3** [Triage engines](./programmes/transients.md) | rebuild | Ten live archive pipelines (EXP-G); reusable calibration machinery. All earlier engine results synthetic or withdrawn | **EXP-2026-11**: does vacuity earn its place? On 10,550 real labelled ZTF light curves | none set |
| **P4** [Theory threads](./programmes/theory.md) | exploring | T7 pilot reproduces DESI and traces the dark-energy hint to one distance bin. T3 and T4 merged into P1, T5 parked, T6 on watch | **T7** predictions 1–3 on public CMB data | DESI DR2 spectra, first half of 2027 |
| **P5** [Particles & dark sector](./programmes/particles.md) | active | CMS 2012 dimuon scan on 61.5M events: no narrow resonance, p_global = 0.63 (EXP-2026-06) | LZ230616 from its public HEPData tables; a neutrino recipe ready before T CrB erupts | LZ230616 review March 2027 |
