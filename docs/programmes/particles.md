# P5 · Particles and the dark sector (open collider and indirect-detection data)

**Status**: active since 27 November 2026; threads reviewed 22 December. CMS dimuon scan done (no resonance); the LZ event is next, because its data are now public · **Code**: [`celestrium/particles/`](../../celestrium/particles/) · [`scripts/particles/`](../../scripts/particles/)
**Ledger**: EXP-2026-06

## Question

The world's particle data is now mostly public: the LHC experiments' open data (CMS 2010–2016, ATLAS 13 TeV PHYSLITE,
LHCb ntupling service, ALICE), HEPData's published likelihoods and tables, Fermi-LAT photons, IceCube and Auger event
releases. What can a small team with calibrated inference and cloud compute say honestly with it? The house rules
carry over from the astronomy programmes. Every excess is quoted with a toy-calibrated global significance. Every
null result comes with a limit. Nothing gets compared with a published claim unless our selection really matches theirs.

## EXP-2026-06 · CMS 2012 dimuon spectrum and a calibrated narrow-resonance scan

Data: [CERN Open Data record 12341](https://opendata.cern.ch/record/12341), 61.5M CMS events from 2012 Run B+C
(8 TeV, DoubleMuParked, about 11.6 fb⁻¹), reduced to muon kinematics. Script: `scripts/particles/cms2012_dimuon.py`
(`hist` → `analyse` → `toys --modal`). Results: `docs/results/p5_cms2012_dimuon.json`.

**Result (2026-11-27).** 61,540,413 events; 31.1M with exactly two muons; 23.9M opposite-sign pairs.

![cms2012_dimuon_spectrum](../figures/particles/cms2012_dimuon_spectrum.png)

*Calibration on known resonances.* Fitted masses are low by a consistent per-mille amount: J/ψ -1.22 ± 0.04 ‰, ψ(2S) -1.19 ± 0.07 ‰, Υ(1S) -1.47 ± 0.06 ‰, Z -4.2 ± 0.04 ‰. That is about −1.2 ‰ at low mass growing to −4 ‰ at the Z, which is consistent with the missing muon momentum-scale corrections and final-state radiation pulling the Z peak down. Errors are inflated by √(deviance/dof) because the simple line shapes miss radiative tails. Relative resolution: about 1.0 % (J/ψ, Υ) to 1.5 % (Z). These points define the scan's σ(m).

*Narrow-resonance scan.* The scan covers 12.8–18 GeV and 24–65 GeV: 206 masses, half-σ steps, ±6σ windows, and a local exp-cubic background. The 18–24 GeV band is excluded. It holds the HLT_Mu17_Mu8 turn-on knee, which appears in both opposite- and same-sign pairs and produces fake ±8σ "signals" for any smooth background. The window/order rule is logged in the script header. **It was not pre-registered**: the diagnostic runs that chose it printed per-configuration local-Z summaries over the scan region, maxima included. For a null result this cannot inflate significance, but a future excess on this scan should be checked against the alternatives in the table of configurations (win 6/8/10 × order 2–6), not only the chosen one. Local Z over the scan: mean 0.03, std 1.01, no |Z| > 3. **Largest excess: local 2.42σ at 30.6 GeV.** Against 1,000 background-only toys on Modal, **p_global = 0.63** (95% CI 0.60–0.66). In 95% of the toys the largest local excess is below 3.42σ. **No narrow dimuon resonance is seen.** At 28 GeV: local Z = +1.00, fitted yield 1072 ± 1067 events, 95% UL 2828 events. This inclusive sample is not the b-jet-tagged selection of the CMS hint, so the number neither confirms nor excludes it.

![cms2012_dimuon_scan](../figures/particles/cms2012_dimuon_scan.png)

**Limits of this dataset.** It has no luminosity mask, efficiencies or muon momentum corrections, so yields are in
events, not σ×B, and the mass scale is raw reconstruction. The CMS 28 GeV hint (JHEP 11 (2018) 161) used b-jet + forward-jet
categories. This inclusive scan can show only whether something there is visible without those cuts. It cannot test the hint.

## Dark-sector threads (reviewed 22 December 2026)

| Thread | Where it stands | Verdict |
|---|---|---|
| **D2 · LZ230616** | One nuclear-recoil-like event at 248 ± 23 ± 23 keV, 2.6σ global (LZ, announced 1 Sep 2026). **The data are public**: events and per-operator limits on [HEPData](https://www.hepdata.net/record/ins3199115) (doi 10.17182/hepdata.182472.v1). A November version of this page said they were not. XENONnT's inelastic search is consistent with background (arXiv:2608.15149). One paper claims LZ's published efficiency curve is wrong and moves the best fit to 230 keV (arXiv:2612.25030). Solar capture excludes the endothermic higgsino reading (arXiv:2609.02775). | **Next up.** See the plan below |
| **D1 · Fermi 20 GeV halo** | Totani's halo-like excess (arXiv:2507.07209) is real but follows the Fermi bubbles, not dark matter (Foster, arXiv:2612.15648; Foster & Cholis, arXiv:2610.10695). With other bubble templates it cannot be told from foreground error (arXiv:2607.08552). Abazajian+ (arXiv:2610.23713) had already run 281 foreground models. | **Parked.** Our idea, a correlation with a stellar halo tracer, was meant to separate halo from foreground. The bubbles now explain the signal, so there is little left to separate. Reopens if an excess survives outside the bubbles |
| **D3 · Terrestrial dark photons** | Earth–ionosphere cavity search at Eskdalemuir. The search paper's abstract reports only limits (arXiv:2509.15783); we could not verify the "several candidates" we quoted in November. | **Parked** until candidate frequencies are published |
| **D4 · Cosmic-ray dipole and P1** | Auger's Phase I data show a dipole at 8–16 EeV and an overdensity near Centaurus above 32 EeV (arXiv:2611.14233). | **Merged into P1** as a literature note. The deflections are too uncertain to test the quasar dipole |

### Plan for D2: does one event at 248 keV survive an honest prior? (proposed, no experiment number yet)

Take LZ's public event list and operator limits, and ask what recoil energies a single-event excess should have come from under each published operator. Then compare the best-fit energy with and without the disputed efficiency curve. **Gate:** reproduce LZ's published limit for at least three operators to 20 % before saying anything new. **Kill:** stop if the reproduction fails, which is likely, because the acceptance in the high-energy sideband is not public (arXiv:2609.04175). Cost $0. This is a reinterpretation of someone else's result and can only narrow the possibilities.

## Other open-data streams worth opening

- **HEPData**: published likelihoods and tables. D2 is the first use.
- **IceCube IceTracks-DR2** (14 years of tracks, released 21 May 2026; it replaces the 10-year set): neutrinos from novae in our catalogues. It ends in 2022, so it covers RS Oph's 2021 eruption but not T CrB's.
- **CMS 2016 NanoAOD** (Run 2, 13 TeV): the same dimuon code at higher energy; Higgs → 4ℓ as a showcase.
- **ATLAS 13 TeV open data** (PHYSLITE): a cross-experiment check of anything seen in CMS.

## Scope: the CMS 28 GeV hint with open data (2026-11-27)

- **Source:** the hint is in CMS-HIG-16-017 (arXiv:1808.01890).
  - At 8 TeV: SR1 4.2σ local / 3.0σ global, SR2 2.9σ, m = 28.3 GeV, width 1.8 GeV.
  - At 13 TeV (2016): SR1 +2.0σ, SR2 −1.4σ.
- **Other searches:** ATLAS-CONF-2019-036 (139 fb⁻¹) sees nothing. No follow-up since; INSPIRE shows the topic dormant from 2023 to 2026.
- **Open data:** CMS 2016 NanoAODv9 SingleMuon G+H (records 30530 and 30563, 16.4 fb⁻¹; validated runs 14220; luminosity 1059) has jets, b-tags and forward jets. The 2012 SingleMu B+C records (31127 and 31133, 11.5 fb⁻¹) have ak5 jets and CSV b-tags. Running it costs under $3 of Modal.
- **Verdict:** this would only reproduce CMS on a subset of their own events, so it is not independent evidence. Worth doing only to validate a jets + b-tag pipeline, pre-registered first. The independent test would be ATLAS open data (13 TeV, 2015–16; availability not yet checked).

## Rerun / next queue

1. **D2 on HEPData**: reproduce LZ's limits for three operators, then decide.
2. **A neutrino recipe ready for T CrB**: a script that counts tracks in a cone around a star in any time window, with an off-time background. Test it on RS Oph's August 2021 eruption in IceTracks-DR2. When T CrB erupts, only IceCube's public alerts will be available at first, so fix now what we would conclude from zero, one or two alerts.
3. Dropped: extending the EXP-06 scan to 5–8.5 GeV. CMS has covered 4.00–7.95 GeV with 175 fb⁻¹ and sees nothing (CMS-PAS-EXO-25-019), fifteen times our luminosity.
4. Done: look-elsewhere toys for EXP-06 (27 November, p_global = 0.63).
