# RESULTS — phase 0.5: the direction structure of real WL × baryons (2026-07-10)

For a reconvene that has read PLAN.md, not the code. Everything below is exact
closed-form computation through the UNMODIFIED stage-0 instrument (`eftsbi/`, its 25
tests untouched and green; 48 tests total green — every new input matrix has a sanity
test, including a <5% validation of our Limber C_ℓ against CAMB's own source windows).
Numbers: `results/phase05_summary.json`; figures `results/phase05_M1..M4*.png`;
run details: SLURM jobs 15620436–15620517; logs `log/2026-07-10-phase05-*.md`.

**Setup.** Euclid-like tomography (f_sky 0.36, 30 gal/arcmin², σ_ε 0.26, 3 z-bins,
20 log ℓ-bands in [100, 5000], 6 spectra → 120 band powers, Gaussian cross-pair
covariance), θ = (Ω_m, σ₈, n_s) at the CAMELS fiducial, derivatives from CAMB
(takahashi) through our own Limber integrator. Baryon templates: CAMELS public-release
Pk ratios P_hydro/P_DMO (IllustrisTNG + SIMBA; 27 CV realizations each; 1P feedback
extremes; 8 redshifts) — **the /project mirror lacks the hydro leg entirely; data
fetched from the public release instead (flag for the share maintainer, owner
`juzgh`)** — plus a 9-member BCM parametric family. γ = contamination SNR in this
survey (stage-0 convention). Schemes: stage-0 transplants (per-(pair, ℓ-band)
indicators m=2/m=4 above ℓ=500; per-pair derivative ladder) + the designed
minimal-flexibility scheme (PCA of the whole 81-template baryon family). Window
criteria unchanged (bias ≤ 0.25σ, inflation ≤ 50%); every γ_max below is linear in
the bias threshold.

---

## Verdict in one paragraph

Real baryons in a Euclid-like survey are a **γ = 30–140 SNR effect** (TNG CV median
54, SIMBA CV median 124; unmitigated they bias (Ω_m, σ₈, n_s) by (−5, +5, −17)σ to
(−7, +2, −26)σ) — the joint-window regime (γ ≲ 2, unchanged from stage-0) is out by
1.5–2 orders of magnitude, so direction-resolved reporting is mandatory (P17
confirmed). The direction structure, however, is the OPPOSITE of P14's guess: baryon
suppression acts as a red tilt over the fitted range, so **n_s is the sacrificial
direction** (γ_max ≈ 1.3, safety factor 72–78) **and σ₈ is the defensible one** —
the toy's tilt-conceded structure carried over. Protection is real but bounded: the
best channel in the study (the K=1 baryon-PCA scheme) keeps a family-simultaneous
σ₈ window to γ_max = 24, a factor **2.4** short of the full CAMELS+BCM family at
its real amplitudes — i.e. it cuts the σ₈ bias from +5σ to ≤ 0.6σ at ≤ 50% variance
cost, missing the pre-registered 0.25σ bar. Since no direction reaches safety ≤ 1,
**G-0.5 resolves to: phase 1's primary claim is certificate-and-reporting**, with a
quantified protection-lite rider on σ₈ and a mandatory blind-spot declaration: the
certificate sees TNG-like feedback (α-share 0.7–0.9) but is nearly blind to
SIMBA-like feedback (α-share 0.09–0.20), whose smoother, deeper suppression is
99.9% signal-mimicking.

## M0.5-1 — overlap spectrum (`phase05_M1_overlaps.png`)

- Canonical correlations between span(S̃) and the counterterm span, survey metric:
  bands (m=2 and m=4 identical spans): **(0.9988, 0.938, 0.738)**; ladder:
  (0.981, 0.865, 0.405); PCA: 0.994 (K=1).
- The 81-template baryon family is **nearly rank-1** in the survey metric: one PC
  captures 97.0% of its variance. "Baryons" in this data space is essentially one
  direction — good news for low-K channel design, bad news for overlap: that
  direction is 92–99.9% inside the 3-dim signal span (‖P_S̃û‖: TNG CV 0.95–0.99,
  SIMBA CV 0.997–0.999, BCM 0.92–0.99).
- Stage-0's warning stands quantitatively: every scheme, including the designed one,
  has top overlap ≥ 0.98 — the overlap is a property of the contamination, not of
  the scheme construction.

## M0.5-2 — per-direction tolerances (`phase05_M2_gamma_max.png`)

- Joint (all-θ) γ_max: **1.2–2.0** across all schemes × templates — same as the toy.
- Per-template, per-direction envelopes reach 300–870 for σ₈, but these ride
  template-specific bias zero-crossings at template-specific Λ. The honest number is
  **family-simultaneous** (one common cutoff must work for every plausible feedback
  shape): σ₈ = 5.8/7.6/8.1 (bands m2/m4/ladder, Λ*_ℓ ≈ 2500–3500) and **23.9 (PCA,
  Λ*_ℓ ≈ 900)**; Ω_m = 6.7–8.0; n_s = 1.2–1.4 (all schemes; the conceded axis).
- The transplanted band schemes crash EVERY direction below Λ_ℓ ≈ 3000 (72 free
  templates blow the 50% inflation cap globally); the K=1 PCA channel keeps Ω_m/σ₈
  windows open at every cutoff and concedes only its single direction. **Flexibility,
  not overlap, is the design axis that matters** — minimal physics-matched K wins.
- **Safety factors** (min over Λ of max over templates of γ_phys/γ_max — ≤ 1 means
  genuinely protected against the family as realized in nature): best = **PCA|σ₈ =
  2.41**; transplants|σ₈ 4.2–5.2; Ω_m 12.6–18.3; n_s 72–78. Nothing ≤ 1.

## M0.5-3 — certificate blind spot (`phase05_M3_blind_spot.png`)

Unit-SNR contamination, channel fully on (Λ_ℓ = 150), θ-share vs α-share:

- bands m=2: TNG mean **α 0.69 / θ 0.33**; SIMBA mean **α 0.12 / θ 0.92**; BCM
  0.67–0.87 / 0.07–0.35. The blind spot is suite-dependent: SIMBA's suppression
  (stronger, extending to lower k) is 99.9% signal-mimicking and the θ-fit silently
  absorbs it; TNG's shape is caught by the high-ℓ templates.
- PCA channel, signed decomposition (new diagnostic; α∥û + θ∥û ≈ 1.00 in every row —
  the decomposition closes, a pipeline-wide internal check): TNG **+1.50 / −0.50**,
  BCM(0.2, 5) **+2.39 / −1.40**, SIMBA **+0.20 / +0.80**. With a physics-matched K=1
  channel the certificate is not "blind" so much as **miscalibrated by the
  confounding geometry**: the fitted amplitude over/undershoots the true one by
  ×0.2–×2.4 with the θ-fit compensating. It is a detection statistic, not an
  amplitude estimate, unless debiased by the (computable, closed-form) response
  matrix.
- P15's geometric premise holds universally (‖P_S̃ũ‖² = 0.85–0.998 ≥ 0.5); its
  operational half ("θ absorbs the majority") holds for SIMBA-like feedback only.

## M0.5-4 — physical γ (`phase05_M4_physical_gamma.png`)

| family | n | γ (min / median / max) |
|---|---|---|
| TNG CV | 27 | 30 / 54 / 74 |
| SIMBA CV | 27 | 85 / 124 / 140 |
| TNG 1P (feedback extremes) | 9 | 11 / 34 / 52 |
| SIMBA 1P | 9 | 19 / 103 / 156 |
| BCM sweep | 9 | 3.9 / 27 / 111 |

Unmitigated biases at the suite means: TNG (−5.4, +5.2, −16.9)σ; SIMBA
(−7.3, +2.4, −25.6)σ in (Ω_m, σ₈, n_s). Every single template exceeds γ = 3.9.

## P14–P17 verdicts

| | Claim | Verdict |
|---|---|---|
| **P14** (65%) | amplitude most baryon-degenerate (toy inverts); protected/conceded ≥ 10× | **Structure refuted, ratio confirmed.** No inversion: n_s is the most conceded axis (baryons ≈ red tilt) and σ₈ the best protected — amplitude and tilt swapped roles relative to the prediction, in the OTHER direction. Ratio ≥ 10×: yes — PCA simultaneous σ₈/n_s = 19×; ladder per-template 58×. |
| **P15** (60%) | ‖P_S̃ũ‖² ≥ 0.5, θ-fit absorbs the majority | **Premise confirmed everywhere** (0.85–0.998). Majority-absorption is suite-dependent: SIMBA yes (θ-share 0.92), TNG no (0.33) — blind-spot severity tracks how far the suppression reaches below the template floor. |
| **P16** (50%) | overlap-minimizing scheme improves worst-direction γ_max ≥ 2× | **Refuted as stated** — overlap cannot be designed away (PCA ρ₁ = 0.994; its conceded direction is WORSE: 0.72 vs 1.35). But the designed scheme wins where it matters: best-direction simultaneous γ_max 23.9 vs 5.8–8.1 (≈ 3–4×) and windows open at all cutoffs. The right design variable turned out to be flexibility (K), not overlap. |
| **P17** (70%) | realistic γ ≥ 3; joint window not the regime | **Confirmed decisively:** γ = 3.9–156, CV medians 54/124; joint γ_max ≈ 1.2–2.0. |

## G-0.5 outcome (shapes phase 1; cannot kill)

On the operationally honest reading (family-simultaneous safety factor — a real
analysis fixes Λ before knowing which feedback nature chose), **no scheme yields any
direction with γ_max ≥ realistic γ**: best safety = 2.41 (PCA, σ₈). Per the
pre-registered gate: **phase 1's core is certificate-and-reporting** (honest
widening + blind-spot declaration). Quantified riders the gate text didn't
anticipate, reported for the reconvene:

1. **Protection-lite on σ₈ is real:** the PCA channel bounds the σ₈ bias at ≤ 0.6σ
   against the ENTIRE feedback family at real amplitudes, with ≤ 50% inflation
   (vs +5σ unmitigated). Under a 0.6σ bias criterion — criteria-linearity is exact —
   σ₈ IS protected. Phase 1 keeps the Λ-channel with this explicitly weakened claim.
2. **n_s must ship as conceded, always** (safety 72–78; −17 to −26σ unmitigated).
3. The certificate needs its confounding debias (the closed-form response matrix)
   to be reported as an amplitude; raw, it is a detection statistic with
   suite-dependent sensitivity (α-share 0.09–0.9).

## Thesis-ready paragraph + table (Chapter 4 deliverable — flagged for direct reuse)

> In a Euclid-like tomographic weak-lensing survey (f_sky = 0.36, 30 gal/arcmin²,
> three tomographic bins, 100 ≤ ℓ ≤ 5000), baryonic feedback as measured in the
> CAMELS suites is not a perturbation but a 30–140σ feature of the data vector:
> ignoring it biases (Ω_m, σ₈, n_s) by up to (−7, +5, −26)σ. In the survey metric —
> the inner product defined by the band-power covariance, where such questions must
> be posed — the entire plausible feedback family (54 CAMELS realizations, feedback
> extremes, and a BCM parametric sweep) collapses to a single direction (one
> principal component carries 97% of its variance) that lies 92–99.9% inside the
> three-dimensional signal span. This geometry fixes what any marginalization scheme
> can achieve: the suppression mimics a red spectral tilt, so n_s absorbs the damage
> and is unprotectable (residual bias ≥ 17σ equivalent, or unbounded variance),
> while σ₈ can be defended by a single physics-matched discrepancy template at a
> cost of ≤ 50% variance inflation, leaving a residual σ₈ bias of at most 0.6
> statistical standard deviations against the full family. Flexible band-level
> nuisance schemes (12–72 free amplitudes) are strictly worse: they destroy all
> three directions' constraining power before controlling the bias. The fitted
> discrepancy amplitude tracks TNG-like feedback but is nearly blind to SIMBA-like
> feedback (it recovers 9–20% of the injected amplitude), so a fitted-amplitude
> "certificate" must be quoted together with its computable confounding response.

| direction | unmitigated bias (TNG / SIMBA) | best simultaneous γ_max (scheme, Λ*_ℓ) | safety factor | verdict |
|---|---|---|---|---|
| Ω_m | −5.4σ / −7.3σ | 8.0 (ladder, 2240) | 12.6 | conceded at real γ |
| σ₈ | +5.2σ / +2.4σ | **23.9 (PCA, 890)** | **2.4** | protected at 0.6σ level |
| n_s | −16.9σ / −25.6σ | 1.4 (bands m4, 2820) | 72 | sacrificial, always |
| joint (all θ) | — | 1.2–2.0 (any) | ≥ 25 | not an operating regime |

(γ_max linear in the 0.25σ bias criterion; safety = worst-case γ_phys/γ_max over the
template family at a common cutoff; full grids in `results/phase05_summary.json`.)

## Deviations & data notes (also in log/)

- `/project/rrg-lplevass/shared/CAMELS` holds only the DM-only IC stage of
  IllustrisTNG L25n256 (+2 z=0 snapshots) — no hydro suites, no SIMBA, no evolved
  Pk. Phase 0.5 used the public-release Pk products
  (`users.flatironinstitute.org/~camels/Pk/`, 1152 files, `scripts/fetch_camels_pk.sh`,
  manifest committed). **Action item: tell the share maintainer.**
- Measured ratios truncated at k = 25 h/Mpc (box Nyquist ≈ 32; beyond is shot
  noise). Ratio = 1 imposed below the box's fundamental mode (k < 0.36 h/Mpc).
- BCM family taken z-independent (periphery; CAMELS ratios carry the z-evolution).
- CAMB not on the cluster wheelhouse → PyPI wheel in the repo venv; our Limber vs
  CAMB source windows: median 0.5%, max < 5% (tested).

## What phase 1 inherits

- **Report per direction**: σ₈ with the protection-lite claim; Ω_m best-effort;
  n_s conceded with the Λ-channel widening as the honest error bar.
- **Channel design**: K=1–2 physics-matched (CAMELS-PCA) templates, NOT band-level
  flexibility; operate near Λ*_ℓ ≈ 900 (σ₈-optimal, family-simultaneous).
- **Certificate**: ship the confounding-debiased amplitude (response matrix is
  closed-form) + the suite-dependence caveat; SIMBA-like feedback is the stress test.
- NPE replication target unchanged (Jeffrey+ baseline) with the Λ-channel grafted on
  the protectable directions.
