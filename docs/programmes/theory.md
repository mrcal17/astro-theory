# P4 · Theory threads (idea ledger)

**Status**: exploring; reviewed 22 December 2026. **T7** (one BAO–CMB mismatch behind several puzzles) is new, has a working pilot and is closest to graduating. T1 and T2 stay open, T3 and T4 moved into P1, T5 is parked, T6 is on watch.

Three earlier candidates are closed, because others have done them:
- *Inflation after ACT.* The high n_s is not ACT's own: ACT alone gives 0.9666 ± 0.0076, and the CMB together gives 0.9693 ± 0.0029. It rises to 0.974 only when DESI's BAO is added (arXiv:2512.05108). The tension with Starobinsky inflation "holds only for ΛCDM" (arXiv:2607.28445). What is left of the question lives in T7.
- *Local f_NL from Quaia.* Done twice: −20.5 +19.0/−18.1 (arXiv:2504.20992) and −3 ± 14 (arXiv:2601.16948). DESI DR1 is tighter, −3.6 ± 9 (arXiv:2411.17623).
- *Physics-informed denoising of old archives.* Never got a specific question. EXP-Z tried a learned detector on plates and it lost to a simple one.

---

## Thread ledger

The theory wing's running list of **lines of inquiry**: physics questions and methodological
bets we're thinking about, *before* (and whether) they harden into a concrete build. This is
deliberately more speculative than its neighbours:

- [`directions.md`](../reference/directions.md) / [`candidates.md`](../history/candidates-2026-06.md) / [`field-map.md`](../reference/field-map.md)
  rank the **data-project backlog** (A–H) on leverage — the "what to pull and test" map.
- [`../roadmap.md`](../engineering/roadmap.md) tracks the **Celestrium tool's** technical development.
- **This file** tracks the *ideas* — including ones that may never become a data pull, or that
  cut across several projects. A thread graduates to `directions.md` when it becomes a ranked,
  desk-tractable build.

**Shared math theory** (Leech lattice / quasicrystal BAO seeds, codes → lattices → moonshine, the number 24)
lives in [`math/group-theory/`](../../../math/group-theory/README.md) — see its `leech-cosmology-program.md`.

**Thread template:** one-line question · why it's live · key refs · honest desk-tractability ·
status (`watch` / `exploring` / `graduating` / `parked`) · cross-links.

---

## T1 · Non-Gaussian tails, ζ⁴, and "beyond perturbation theory" (the Creminelli line)
**Question.** Primordial black hole (PBH) abundance is set by the *far tail* of the probability
distribution P(ζ) of the curvature perturbation — you need ζ above an O(1) collapse threshold.
But that tail is exactly where the standard expansion in correlators (bispectrum ⟨ζ³⟩↔f_NL,
trispectrum ⟨ζ⁴⟩↔g_NL/τ_NL) breaks down: for ζ ≳ 1/f_NL each higher cumulant matters *more*, not
less, so people "resort to numerics" (stochastic-inflation Fokker–Planck, δN, lattice).

**Why it's live.** Creminelli & collaborators' **"Beyond perturbation theory in inflation"**
(2021, JCAP 06 051) computes the tail non-perturbatively via a semiclassical / saddle-point
(ħ→0) treatment — resumming all tree-level Witten diagrams — giving a tail like
P(ζ) ~ exp(−c·ζ^(3/2)/√λ), *non-analytic* in the coupling. The 2024 follow-up
("Non-perturbative wavefunction of the universe…", JHEP 03 010) and 2026 "Large n-point
functions in resonant inflation" (JCAP 01 064) push the same program. The community tail
literature is converging here too (e.g. "non-perturbative non-Gaussianity and PBHs"
arXiv:2211.08348; "The hand-made tail" JHEP 05 (2022) 052; "Large power spectrum and PBHs in
the EFT of inflation" JHEP 01 (2022) 074). The talk's "ζ⁴ for PBHs at the tail" is the entry
point; the "and beyond" is precisely that truncating at ζ³/ζ⁴ is *not enough* — the tower
resums into a non-perturbative exponential.

**Desk-tractability.** The *analytics* (saddle-point profiles, large-deviation / instanton
methods for P(ζ)) are genuinely paper-and-pencil + light numerics — within reach of a theory
desk with the right hands. The *forecasting* angle (which inflation+tail model predicts what PBH
mass function, vs. which observational window) is a structured-table artifact we build well.

**2026 update.** Two developments. Cruces (arXiv:2611.15050) argues that the usual stochastic-inflation equations are quantitatively
justified only at linear order. If that holds, brute-force Langevin runs and learned steppers (T2) solve the wrong equation in the tail.
Teuscher (arXiv:2607.16152) carries non-Gaussian tails into halo and void abundances, which gives this thread its first late-time
observable. *Next move:* reproduce the ζ^(3/2) tail for one potential, then ask what it predicts for the rarest voids.

**Status:** `exploring`. Refs added to `refs.bib`. Cross-links: PBH attack-surface (project **D**,
[`candidates.md`](../history/candidates-2026-06.md)); reheating/oscillons (project **F**, [`directions.md`](../reference/directions.md)).

---

## T2 · Learnability under a compute bound — *epiplexity as the diagnostic* (surrogates downstream)
**Question.** The recurring frustration in T1 (and across inflation/reheating) is being forced
into expensive numerics. Before asking *how* to learn a surrogate, ask the prior question:
**for a computationally bounded observer, how much of this is learnable structure vs. irreducible
noise — at our budget?** That is exactly what **epiplexity** measures.

**Epiplexity (Finzi, Qiu, Jiang, Izmailov, Kolter, Wilson, 2026, [arXiv:2601.03220](https://arxiv.org/abs/2601.03220)).**
Relative to a compute budget T, it splits a source's information into **epiplexity** S_T (learnable
structure) and **time-bounded entropy** H_T (what *looks* like noise to a T-bounded observer).
Formally S_T(X)=|P⋆| for the program minimizing a time-bounded two-part code
P⋆=argmin_{P∈𝒫_T}{|P|+𝔼[log 1/P(X)]}; H_T(X)=𝔼[log 1/P⋆(X)]. Estimated by **prequential coding**
(area under the training loss curve above the final loss — cheap, heuristic) or **requential
coding** (cumulative teacher→student KL — rigorous, 2–10× compute). Tellingly, the paper's
testbed includes **elementary cellular automata**: Rule 30 (chaotic) → high H_T, *low* S_T =
computationally irreducible; Rule 54 → *high* S_T = learnable emergent structure. "The same object
may appear random or structured depending on the computational resources of the observer."

**Why this is the stronger tool (and reframes the NCA idea).** Epiplexity is a *diagnostic*
(is there a learnable nail, and can our budget reach it?); a surrogate like NCA is a *generative*
hammer. They compose — **measure first, build second** — and epiplexity directly adjudicates the
T1/T2 questions:
- The **ζ-tail** is *epiplectically simple*: Creminelli's saddle-point P(ζ)~exp(−c·ζ^{3/2}/√λ) IS
  the short program (high S_T, low H_T). So epiplexity predicts "don't throw a surrogate at it —
  a cheap closed form exists"; the win is analytic, exactly as Creminelli found. (Caveat: epiplexity
  says a short program *exists*; it doesn't hand you the physics — it's descriptive, not generative.)
- **Preheating / oscillon lattices** (project **F**) are the open case: parametric resonance →
  turbulent fields → is the evolution Rule-54-like (surrogate-worthy) or Rule-30-like (irreducible,
  surrogate will memorise noise and fail to extrapolate)? **Measure the epiplexity of the lattice
  data before sinking compute into any NCA/neural-operator surrogate.** This is the rigorous version
  of "which bottlenecks are ML-tractable."
- A deep reframing of "resort to numerics": simulation *creates* epiplexity a bounded observer
  couldn't access from the initial data + equations alone (the paper's first paradox). "Resort to
  numerics" = the structure is real but locked behind compute; the live question is whether a
  *cheaper* program — analytic (Creminelli) or learned — can unlock it at our budget.

**The desk-tractable build (this is what *we* could actually do — and it fits Leon's ML background):**
an **"epiplexity triage of cosmological numerics."** Generate 2–3 cheap datasets (a 1D
stochastic-inflation ζ-trajectory ensemble; a 1D/2D preheating toy lattice; a δN map), estimate
epiplexity via prequential coding at a fixed FLOP budget, and rank them simple↔irreducible — using
the ζ-tail (known to be epiplectically simple) as a *validation* case the estimator should confirm.
Output: a principled map of where ML surrogates can help in the inflation/PBH/reheating program.
Small-GPT-scale, on-brand for our wing, and hard for a pure-physics *or* pure-ML group to produce.

**Honest caveats.** Epiplexity is (1) **budget-relative** — conclusions can flip with T, so the
FLOP budget must be fixed and reported; (2) **representation-dependent** — measured on a *encoding*
of the field (real-space vs. Fourier modes vs. multipoles), and the right physics variables can
expose structure a naïve tokenisation hides (this is where physics judgment enters, and it rhymes
with the EFT/squeezed-limit choice of variables); (3) **estimator-young** — prequential is
heuristic, requential is compute-hungry; (4) NCA-as-surrogate keeps its own caveats (discretised
not symbolic operator; chaotic fields won't extrapolate) — but now we'd only reach for it *after*
epiplexity says the structure is there.

**Empirical update — the GNCA run (Gemini, 2026-06-25; `../../../GNCA/`).** An overnight autonomous
run built **GNCA+** — a log-space, probability-conserving graph "cellular automaton" (a learned
Fokker–Planck stepper) — and benchmarked it on 10 inflation regimes for the PBH mass fraction β.
The result is a **clean, valuable negative** and a near-perfect confirmation of the epiplexity
thesis: the model reproduces β only where the tail is *mild* (quantum-diffusion ratio 0.86,
plateau-Starobinsky 0.49) and is wrong by **7–8 orders of magnitude in every deep-tail regime**
(axion-resonance ×1.9e7, extreme-multifield ×2.1e8, ghost-condensate ×1.3e7) — i.e. it fails
*exactly* in the PBH-relevant rare-event regime. Three takeaways to fold in:
- **Believe the table, not the prose.** Gemini's own notes call it a "revolutionary breakthrough …
  accurate to 10⁻⁴⁵", flatly contradicted by its own benchmark. Autonomous-LLM grandiosity — always
  re-derive the verdict from the numbers. (And the headline GRAPE/symmetry architecture in the scope
  doc is an unimplemented `pass` stub; the real artifact is the much simpler Log-CFR stepper.)
- **The negative *is* the epiplexity result, obtained the expensive way.** The 10-regime table sorts
  regimes into learnable (mild tail) vs. not (deep tail) — which is what an epiplexity estimate would
  have told us *before* training. Strong motivation to measure first.
- **One genuinely reusable nugget:** the **Log-CFR** — doing the probability-conservation update
  entirely in log-space to dodge float underflow down to ~1e-300. Worth keeping for any tail work.
- **The reframe that would actually help:** don't regress deep-tail PDF *values* (sample-starved —
  you can't observe a 1e-15 event); learn the **drift/diffusion operator in the data-rich bulk** and
  let the conservative stepper *extrapolate* into the tail, **validated against the saddle-point
  analytic tail (T1)** — and get tail samples via importance sampling / normalising flows (→ T4),
  not brute Langevin.

**Status:** `exploring` (upgraded from `watch` — epiplexity gives the thread a concrete, testable
first move; the GNCA negative sharpens it). Cross-links: T1 (the ζ-tail as the epiplectically-simple
validation case); project **F** (preheating lattices = the open epiplexity question); project **C′**
(the triage as a methods census); sibling experiment `GNCA/`.

---

## T3 · Simulation-based inference for the dipole (merged into P1, 22 December 2026)
The idea: a partial footprint, a selection function and clustering noise make the dipole likelihood intractable, so learn it from mocks.
Others have now used simulation-based inference on CatWISE (arXiv:2602.05070) and on radio surveys (arXiv:2607.25703, 2610.35207).
What nobody has published is a fit that treats selection templates and clustering together. That is EXP-2026-07b on the
[dipole page](./dipole.md), and it starts with a plain likelihood. SBI comes back only if that likelihood fails its injection test.
**Status:** `merged` → P1.

## T4 · Normalising flows for selection functions and rare events (merged, 22 December 2026)
Two uses with nothing in common except the tool. Learning a survey's selection function belongs to P1 (EXP-2026-07b). Drawing deep-tail ζ
events belongs to T2. **Status:** `merged` → P1 and T2.

## T5 · Symbolic regression as the readable alternative to a black box (parked, 22 December 2026)
Where T2 finds learnable structure, PySR could write it down, for example by rediscovering the ζ^(3/2) exponent. There is nothing to run
it on until T2 has data. **Status:** `parked`; it reopens when T2's first dataset exists.

## T6 · Horizons as finite systems: the null-cone quantization of gravity (opened 2026-11-27)
**Question.** If a causal diamond of bounded size has a *finite-dimensional* Hilbert space, what does that imply for the
things we can measure, such as de Sitter horizon entropy, the cosmological constant as a count of states, and the dipole/large-angle anomalies
read as horizon-scale physics?
**Why it's live.** Chandrasekaran, *An algebraic quantization of gravity from the null cone* (arXiv:2611.34924, 25 Nov 2026,
hep-th/gr-qc, 54 pp; unrefereed; heavy AI-assisted calculation reported in the press). Vacuum GR, first-order form. It solves the constraints
on intersecting null cones at finite G_N, quantizes the reduced phase space (Gaussian wavefunctions → a type I factor) and builds a
Lorentzian path integral with absolutely convergent sums. The checks it reports: a finite non-perturbative graviton pair amplitude
(where the G_N expansion diverges logarithmically), Bekenstein–Hawking entropy for marginally trapped surfaces, Sen's one-loop log
coefficient for large Schwarzschild black holes, and the semiclassical Einstein equations at one loop.
**Honest read.** Every check is a consistency test against known results. None is a new observable.
The new claims are the finite amplitude and the finite-dimensional diamond.
**Update, 22 December 2026.** The paper is contested. Mogni's Comment (arXiv:2611.40520) says the finite dimension is not established,
and we found no reply. Silva (arXiv:2611.36695) finds that the full clock reading is infinite at every coupling. Ageev (arXiv:2612.15375) adds
matter. Wait for this to settle before building on it. Nothing in our data tests them directly. The nearest
contact is the horizon/complexity reading set below (Susskind 2016; the dS time-reversal paper), which this thread now absorbs.
What we can do is read the paper properly and reproduce one calculation (the log coefficient, or the pair amplitude) with symbolic tools.
That is a check on the AI-assisted algebra, not on nature. Related precedent: Wieland, *Quantum geometry of the null cone*
(PRD 112, 044042, 2025); Ciambelli & Klinger, arXiv:2607.07785 (operator-algebraic quantization on null hypersurfaces).
**Status:** `watch`. Cross-links: the July 2026 reading set below; P5 dark-sector threads (none yet).

## T7 · One mismatch behind several puzzles? (opened 2026-12-22)
**Question.** Four headline anomalies share one ingredient, DESI's BAO distances: dark energy that seems to weaken (w0wa), neutrino
masses that come out near or below zero, a high n_s that disfavours Starobinsky inflation, and a CMB optical depth that some analyses want higher.
Are these four discoveries, or four views of one small disagreement between BAO and the CMB about the matter density?
**Why it's live.**
- The evidence for changing dark energy has slipped from 3.1σ to 2.7σ with new DESI data (arXiv:2607.27410), and is 3.1–3.3σ with merged
  supernovae (arXiv:2609.05053). New host-galaxy masses push one supernova sample the other way, to 4.0σ (arXiv:2609.05321).
- One distance bin, luminous red galaxies at z = 0.706 ("LRG2"), supplies the whole BAO preference (arXiv:2609.04334).
- An optical depth of 0.09, or a larger lensing amplitude, restores agreement inside ΛCDM (arXiv:2612.18978).
- n_s falls back to 0.969 when BAO is removed (arXiv:2512.05108).
- *Against us:* the "negative" neutrino mass appears about equally in geometry and in growth (arXiv:2610.20977). Growth is not BAO, so one
  mismatch may not be enough.

**Pilot (22 December 2026, exploratory).** [`bao_cmb_mismatch.py`](../../scripts/theory/bao_cmb_mismatch.py) fits DESI's 13 public distances
with a compressed CMB prior in ten seconds. It reproduces DESI's own numbers: Ω_m = 0.297 from BAO alone (0.2975 ± 0.0086 published) and
Δχ² = −7.9 for w0wa (−8.0 published). Then we dropped one redshift at a time:

| Dropped bin | BAO–CMB mismatch in ΛCDM | w0wa preference |
|---|---|---|
| none | 1.6σ | 2.3σ |
| **z = 0.706 (LRG2)** | **1.1σ** | **1.4σ** |
| any other single bin | 1.5–1.9σ | 2.2–2.5σ |

This agrees with arXiv:2609.04334 by a different route. It is a leave-one-out on a bin others had already flagged, so it carries no weight as a discovery.

**Predictions, fixed before the other three puzzles are fitted.** Using the same data with and without LRG2:
1. *n_s:* at least 40 % of the shift caused by adding BAO disappears without LRG2.
2. *Σm_ν:* the 95 % limit loosens by at least 0.02 eV without LRG2.
3. *τ:* the preferred optical depth moves toward the CMB-only value without LRG2.
4. *The next DESI BAO release:* the LRG2 distances move toward the ΛCDM curve set by the other bins, and w0wa from BAO + CMB falls below 2σ.

**What would kill it.** Predictions 1–3 fail in two of three cases, or a new DESI release strengthens w0wa with LRG2 left out.
**Cost.** $0 for the pilot; predictions 1–3 need public CMB likelihoods or chains and a few CPU-hours. That access is *not yet tested*.
**Status:** `graduating`. Results: `docs/results/t7_bao_cmb_mismatch.json`. Cross-links: `directions.md` (dark energy, birefringence).

---

## Backlog (unstarted threads to flesh out later)
- Consistency relations / squeezed limits as model-independent discriminators (the other half of
  the Creminelli toolkit) — does any live anomaly touch them?
- EFT-of-inflation operator basis → which operators are observationally reachable by 2027 data.
- Cosmic birefringence is 4.8σ if instrument priors are taken at face value (arXiv:2608.06480), but 0.05° ± 0.12° when Planck is
  calibrated from ACT (arXiv:2612.13768). A calibration question for now, not a theory one.

### Reading set of July 2026 (PDFs local in `docs/reference/papers/`, git-ignored)
Filed on 22 December 2026, so nothing is left unclassified:
- **T2 (stochastic dynamics):** Moffat, *A Self-Organized Critical Universe* (gr-qc/9702014); Jin & Li (arXiv:2409.18103);
  Hairer & Mattingly (arXiv:0810.2777); Bruned, Chandra, Chevyrev & Hairer (JEMS 23, 2021).
- **T6 (horizons):** Susskind, *Computational complexity and black hole horizons* (Fortschr. Phys. 64, 2016); Betzios & Papadoulaki
  (arXiv:2311.09289); *Is Time Reversal in de Sitter Space a Spontaneously Broken Gauge Symmetry?* (arXiv:2603.12434).
