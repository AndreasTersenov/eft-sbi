# 2026-07-10 — phase 0.5: M0.5-1..4 on Euclid-like × CAMELS

## Hypothesis

The direction structure of real WL × baryons differs from the stage-0 toy: baryon
suppression is smooth and amplitude-like, so the toy's protected direction
(amplitude) may become the conceded one (P14). Certificate blind spot expected to
be severe (P15); the PCA scheme should beat the transplants (P16); physical baryon
amplitudes should sit at γ ≥ 3 (P17).

## Setup

Inputs per log/2026-07-10-phase05-setup.md; built and sanity-tested (46 tests
green, stage-0 25 untouched). Deviations from the briefing pack so far:
- The /project CAMELS mirror holds only the DM-only IC stage — no hydro leg, no
  evolved Pk. Templates instead built from the PUBLIC CAMELS release Pk products
  (users.flatironinstitute.org/~camels/Pk/), fetched by scripts/fetch_camels_pk.sh
  (1152 files: TNG+SIMBA × hydro+DM × CV 27 + 1P feedback extremes × 8 z). This
  satisfies the frozen core's construction (a) with the named data; flagged for
  the share maintainer.
- Measured ratios truncated at k = 25 h/Mpc (box Nyquist ≈ 32; beyond is shot
  noise/aliasing — ratios there hit 0.37–2.8, clearly unphysical).
- CAMB (PyPI wheel) + own Limber integrator, validated against CAMB source
  windows (median 0.5%, max <5% over the used ℓ range).

## Expectations (written before looking at run output)

- **M0.5-1:** top canonical correlation ≥ 0.99 for band schemes (they were 0.997
  in the toy; real S has 3 smooth directions over 120 data points — worse).
  ‖P_S̃û‖ for CAMELS templates: high, 0.85–0.98 — smooth suppression mimics
  (Ω_m, σ₈) shifts. BCM similar. PCA scheme's ρ₁ lower than transplants but still
  ≥0.9 (it must span u, and u overlaps S).
- **M0.5-2:** amplitude-like directions (Ω_m, σ₈, and the conceded combination —
  expected ≈ S₈-like) have γ_max ~ O(1); n_s and the protected combination
  γ_max ≥ 10× higher (P14 says ≥10× for at least one scheme; I expect it for the
  PCA scheme at least). Joint γ_max < 1 everywhere.
- **M0.5-3:** θ-share > 0.5 for CAMELS means with the transplanted schemes (P15
  confirmed); PCA scheme shifts share toward α (it spans u better per DOF) but
  cannot beat the ‖P_S̃û‖ geometry — expect θ-share still ≥ 0.3.
- **M0.5-4:** Euclid-like SNR of a 10–25% high-ℓ suppression across 120 bands
  with f_sky=0.36: γ in the tens to hundreds — far above the joint window (P17
  strongly confirmed); the interesting question is whether it also exceeds the
  protected-direction γ_max.

## Result

(SLURM jobs 15620436/63/93/517; full numbers in results/phase05_summary.json)

- **M0.5-1:** overlap spectra ρ = (0.9988, 0.938, 0.738) bands, (0.981, 0.865,
  0.405) ladder, 0.994 for the K=1 PCA scheme (one PC captures 97.0% of the whole
  81-template family — the baryon family is nearly rank-1 in the survey metric).
  ‖P_S̃û‖ = 0.92–0.999 for every template (SIMBA 0.997–0.999). Expectation ✓.
- **M0.5-2:** joint γ_max = 1.2–2.0 (as in the toy). Per-template per-direction
  envelopes reach 300–870 (σ₈) — but these ride template-specific bias
  zero-crossings: the family-SIMULTANEOUS values collapse to σ₈: 5.8–8.1
  (transplants), 23.9 (PCA, Λ_ℓ≈900); n_s: 1.2–1.4 everywhere. Surprise vs
  expectation: n_s (not the amplitude) is the most conceded axis, and σ₈ is the
  best-protected — P14's inversion did NOT happen, doubly so.
- **Safety factors** (each template at its own physical amplitude, common Λ):
  best in study = PCA|σ₈ = 2.41; transplants|σ₈ 4.2–5.2; n_s 72–78. Nothing ≤ 1.
- **M0.5-3:** θ-share (channel fully on, bands_m2): SIMBA 0.92, TNG 0.33,
  BCM 0.15–0.35. PCA signed shares reveal anticorrelated overshoot: α response
  ×(+1.5..+2.4) with θ pulling −0.5..−1.4 (TNG/BCM), vs α +0.2 / θ +0.8 (SIMBA);
  α_along_u + θ_along_u ≈ 1.00 in every case (decomposition closes — internal check).
- **M0.5-4:** γ_phys: TNG CV 30–74 (median 54), SIMBA CV 85–140 (median 124),
  1P 11–156, BCM 3.9–110. Unmitigated biases at the CV means:
  TNG (−5.4, +5.2, −16.9)σ, SIMBA (−7.3, +2.4, −25.6)σ in (Ω_m, σ₈, n_s).

## Updated belief

- The joint-window story is dead at realistic amplitudes (needed γ≲2, real γ=30–140),
  exactly as P17 anticipated. Direction-resolved reporting is mandatory.
- The direction structure of real WL×baryons: baryon suppression acts as a RED TILT
  over the fitted ℓ-range, so n_s is the sacrificial direction (unmitigated −17 to
  −26σ, unprotectable, safety 72–78) and σ₈ is the defensible one. The toy's
  structure (tilt conceded) carried over; P14's predicted inversion was wrong.
- Overlap cannot be designed away (P16 refuted as stated): the PCA scheme lowers
  flexibility, not overlap (0.994), and concedes its single direction HARDER than
  the transplants — but it is the only scheme whose σ₈ window survives at all
  cutoffs simultaneously and it wins where it matters (σ₈ simultaneous 23.9 vs
  5.8–8.1). Minimal physics-matched flexibility is the right design axis.
- Certificate: blind spot is real and suite-dependent (P15 conditional): the
  certificate sees TNG-like feedback (α-share 0.7–0.9) but is nearly blind to
  SIMBA-like feedback (0.09–0.20), and with the K=1 channel the fitted amplitude
  over/undershoots ×0.2–×2.4 — it is a DETECTION statistic, not an amplitude
  estimate, unless debiased by the (computable) confounding geometry.
- G-0.5: on the operationally honest (family-simultaneous) reading, no direction
  reaches safety ≤ 1 → phase 1 core = certificate-and-reporting; quantified rider:
  the PCA channel bounds the σ₈ bias at ≤ 0.6σ against the entire family (vs +5σ
  unmitigated) at ≤50% inflation — a protection-lite claim at a relaxed criterion,
  exactly quantified by the safety factor 2.41 (criteria-linear).
