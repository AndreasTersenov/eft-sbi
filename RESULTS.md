# RESULTS — stage-0 exact analysis (2026-07-09)

For a reader who knows PLAN.md but not this code. Every number below is produced by
gate-validated closed-form machinery (25 pytest tests green: the four PLAN validation
gates — brute-force grid match, γ=0 unbiasedness, orthogonality ⇒ decoupling, both Λ
limits — plus moment/geometry/monotonicity checks). Configuration and all numbers:
`results/summary.json`; figures `results/M1…M5*.png`; algebra `notes/derivation.md`.

**Instantiation** (FREE PERIPHERY): 40 log-spaced bands k∈[0.02,1]; p=3 signal
directions (amplitude / tilt / running about pivot k=0.2); noise std ∝ k^{-1/2};
contamination u normalized so **γ = its total SNR in the data**. Contamination shapes:
a localized high-k bump (k=0.7±0.15) and a smooth baryon-like suppression. Power
counting: per-band templates (k≥0.3) with σ_i(Λ) = σ_nat (k_i/Λ)^m for m=2 and m=4,
and a derivative ladder (k/Λ)^{2(j+1)}, K=4 — three schemes; conclusions below are
scheme-insensitive except where flagged. Window criteria: |bias_i| ≤ 0.25 σ_i(Λ)
(all i) AND variance inflation ≤ 50% (all i); the bias threshold enters all window
results exactly linearly, so rescaling it rescales γ_max proportionally.

---

## Verdict in one paragraph

The EFT logic is exactly right about *shape*: bias falls monotonically (provably —
see the theorem candidate) as the cutoff drops, variance inflation is almost perfectly
rank-one along the predicted signal–counterterm degenerate direction, and a usable-Λ
window exists whenever the S–C overlap ω is below a threshold **ω\* ≈ 0.92**
(criteria above) — far from "only when the problem is easy". The catch: for a smooth
3-parameter signal, every honest counterterm construction we tried lands at
ω = 0.976–0.9996, ABOVE that threshold, so the **joint** window is empty unless
γ ≲ 1 (γ_max = 0.67–0.94 across schemes; 0.74–1.07 at p=2). What survives — with
strong numbers — is the *localized* version: the amplitude-like direction keeps a
window out to γ ≈ 450 (bump) / 2.7 (suppression) while the tilt-like direction, which
is 99.7% degenerate with the counterterms, pays all the conservatism. The certificate
tracks contamination well (response slope 0.81–0.91) unless the contamination mimics
signal, in which case the θ-fit absorbs it (67%) and the certificate is nearly blind
(slope 0.09–0.11). Project gate K-1 is **not triggered**, but the pitch must be
re-worded from "global robustness dial" to "direction-resolved conservatism plus a
certificate with a declared, computable blind spot".

---

## M1 — bias vs cutoff (`results/M1_bias_vs_cutoff.png`)

- Mahalanobis bias ‖b‖_F (bias in units of posterior σ) falls 2–3 decades as Λ drops
  over [3, 0.05], for every scheme and both contaminations. At γ=3 it starts at
  2.5–3.0σ with the channel off (the danger being managed) and ends at 0.02–0.29σ.
- Exactly **linear in γ** (b = γ·F⁻¹S̃ᵀMũ — closed form), so one curve determines all
  contamination levels.
- Contamination **inside** the counterterm span: bias → 0 as Λ → 0 (P10a's clause,
  confirmed). Partial-span: bias floors at γ·r(0) where r(0)² = 1 − (span fraction);
  verified numerically to 3 digits (suppression: r(0)=0.096 vs √(1−0.9907)).
- ‖b‖_F is monotone for the band schemes; the ladder shows a small non-monotone bump
  near Λ≈1 (bound still monotone). The *bound* γ·r(Λ) (below) is provably monotone and
  is tight within a factor ~2 over most of the range.

## M2 — trade-off frontier and the Λ window (`results/M2_frontier.png`)

- The frontier (worst-component bias vs worst-component inflation, traced by Λ) shows
  the problem plainly: by the time bias meets 0.25σ at γ=3, inflation is 160% (bands
  m=2), 160–260% (m=4), 530% (ladder) — versus the 50% cap.
- **Joint windows: empty** for all schemes × {bump, suppression} × γ∈{1,3,5,10} at
  p=3. The exact tolerance is γ_max = 0.25/A1: **0.82/0.91** (bands m=2, bump/sup),
  **0.70/0.86** (bands m=4), **0.69/0.94** (ladder). p=2 (drop running): 0.74–1.07,
  with one-grid-point windows appearing at γ=1.
- **Per-direction windows** (the M3 result turned into tolerances): with the same
  criteria applied per component, γ_max(amp) = **447** (bump, bands m=2; 26–299 other
  schemes) and 2.7–2.9 (suppression), while γ_max(tilt) = 0.69–0.96 and
  γ_max(running) = 1.3–2.5. The method protects the direction that is not degenerate
  with the discrepancy channel, at essentially no cost there (amp inflation 25% at the
  γ=3 bias-controlled cutoff), and concedes the degenerate ones.

## M3 — localized conservatism (`results/M3_anisotropy.png`)

Prediction P10b (≥80% of inflation in 1–2 directions): **confirmed, stronger**.
In σ₀-normalized coordinates the top inflation eigenvector carries 91.5–97% of
tr(inflation) (median 96.5%) at every Λ; top two carry ≥99.97%. The top eigenvector
aligns with the *predicted* direction — the image in θ-space of the top canonical pair
between span(S̃) and the counterterm span — with median |cos| = 0.9997 (min 0.80,
occurring only at high Λ where the inflation is itself ≈ 0 and the eigenvector is
noise). The design sentence "conservative only in particular ways" is, in the linear
case, an identity: precision loss = (UᵀS̃)ᵀdiag(w)(UᵀS̃), rank ≤ K, supported on the
projection of the signal onto the weighted counterterm span (derivation.md §4).

## M4 — certificate behavior (`results/M4_certificate.png`)

Certificate = posterior fitted discrepancy amplitude; response slope
d E[‖Cα‖²_{N⁻¹}]/dγ² ∈ [0,1] measures the fraction of contamination power the channel
recovers (1 = perfect tracking).

- **Bump** (83% signal-span overlap): slope 0.25 at Λ=2 (channel too weak), **0.81** at
  Λ=0.3, **0.91** at Λ=0.08 — tracking is good once the cutoff is at/below the
  contamination scale; response is exactly linear in γ (√(E_γ−E_0) = γ·√slope).
- **Suppression** (99.94% signal-span overlap): slope ≤ 0.11 everywhere. Exact
  decomposition at Λ=0.08: the θ-fit absorbs 67% of the contamination amplitude, the
  counterterms 33% — **the certificate is blind precisely to signal-mimicking
  contamination**. The governing variable is contamination-vs-SIGNAL-span overlap
  ‖P_S̃ũ‖, not the counterterm span fraction (which is 99% here).
- **Warning light** ("anomalously large ‖α‖ ⇒ cutoff too high"): the z-score of the
  naturalness-units amplitude does spike in the too-high-Λ region and relaxes once
  inside a bias-controlled cutoff (correct qualitative behavior), but z=3 requires
  γ ≳ 5.6 (bump) and never fires for the suppression at γ ≤ 10.

## M5 — confounding map and the overlap threshold (`results/M5_confounding.png`)

Pure-geometry experiment: one counterterm template at controlled overlap ω with
span(S̃); contamination fully absorbable; prior width = the cutoff dial. Deliverable
numbers (criteria as above):

- Cost of de-biasing (minimum inflation subject to the bias criterion) rises steeply
  with ω; the 50% cap is crossed at **ω\*(γ) = 0.92 for γ = 3, 5, 10** (γ=1: ≥ 0.98,
  censored by the sweep edge). A finite usable window exists for all ω < ω\* — the
  threshold in P10a exists and is *large*, i.e. the method is NOT restricted to
  nearly-orthogonal (easy) problems.
- Fully-on posterior correlation |corr(θ,α)| grows monotonically with ω (0.24 at
  ω=0.5, →0.9 as ω→1), always below the corr=ω diagonal: the K&O confounding
  quantification asked for in M5.
- Orthogonal limit (gate 3, proved + tested): at ω=0, counterterms change *nothing* —
  no variance cost and **no bias reduction**. Overlap is the only currency that buys
  bias reduction; M5 prices it.

## Pre-registered predictions — verdicts

| | Claim | Verdict |
|---|---|---|
| **P10a** (75%) | bias(Λ) monotone ↓ to 0 for in-span contamination; finite Λ window iff overlap below a threshold | **Mostly right.** Monotone-to-zero: exact for the bound γ·r(Λ) (theorem below) and observed for band schemes (ladder mildly non-monotone raw). Threshold exists: ω\*≈0.92. Caveat: real schemes sit above it, so the joint window needs γ ≲ 1. |
| **P10b** (60%) | ≥80% of inflation in 1–2 θ-directions | **Confirmed, stronger:** 91–97% in top-1, ≥99.97% in top-2, aligned with the predicted direction (median cos 0.9997). |
| **P10c** (50%) | certificate stays informative for partially-in-span contamination | **Split, with the mechanism identified.** Tracks well (slope 0.81–0.91) when contamination has modest signal-span overlap, regardless of counterterm-span fraction; nearly blind (0.09–0.11) when contamination mimics signal. Warning light needs γ ≳ 5.6 even in the good case. |

## Gate status (K-1)

**Not triggered.** K-1 fires if no window exists "except when S–C overlap ≈ 0". M5
shows windows exist up to ω\* = 0.92 — the premise survives its best-case test.
However: the honest report to the reconvene is that generic smooth-signal +
flexible-counterterm constructions land at ω = 0.976–0.9996 in their worst direction,
so for realistic geometries the *joint*-window pitch only covers γ ≲ 1, and the
correct product of the method is:

1. **Direction-resolved conservatism** — protected directions keep windows out to
   γ ~ 10²; degenerate directions are honestly widened (this is quantified, not
   hoped-for: M3 + per-component γ_max).
2. **A certificate with a declared blind spot** — informative exactly when
   contamination does not mimic signal, with ‖P_S̃ũ‖ the computable diagnostic.

Per PLAN, "P10a holds but P10c fails (partially)" → project lives as a robustness
method; the certificate half of the pitch must be weakened to the conditional form
above. Reconvene decision needed on that re-wording, not on survival.

## Theorem candidate (the paper-seed formal result)

**Proposition (exact bias–cutoff bound, linear-Gaussian case).**
Let d = Sθ + C(Λ)α + n, n ~ N(0,N), flat prior on θ, α ~ N(0,Σ_α(Λ)), truth
E[d] = Sθ\* + γu with ‖N^{-1/2}u‖ = 1. Write Φ = N^{-1/2}C Σ_α^{1/2},
M(Λ) = (I+ΦΦᵀ)^{-1}, F(Λ) = S̃ᵀMS̃ (marginal posterior precision of θ),
b(Λ,γ) = E[θ̂] − θ\*. Then:

1. b = γ F^{-1}S̃ᵀMũ (bias exactly linear in contamination SNR), and
   **‖b‖_F(Λ) ≤ γ · r(Λ)** with r(Λ)² = ũᵀM(Λ)ũ ∈ [0,1] — the bias, measured in
   posterior standard deviations, is bounded by the contamination SNR times the
   fraction of contamination NOT absorbed by the prior-weighted counterterm span.
2. **Monotonicity:** if every naturalness width σ_k(Λ) is non-increasing in Λ
   (any power counting), then r(Λ) is monotone non-increasing as Λ decreases, with
   limit r(0) = dist_{N^{-1/2}}(u, span C); r(0)=0 iff u lies in the span closure.
3. **Conservatism is never fake:** F(Λ) ⪯ F₀ (posterior only widens), and the
   precision loss F₀ − F has rank ≤ K, supported on the projection of the signal
   columns onto the weighted counterterm span — inflation is intrinsically localized.
4. **K&O identity:** if S̃ᵀC̃ = 0, then posterior mean, covariance, AND bias equal
   their no-counterterm values — orthogonal discrepancy channels are free but useless;
   bias reduction is bought only through overlap, at the price given by (3).

Proof: `notes/derivation.md` §§2–4 (Woodbury/SVD form, one projection identity, two
Loewner-order steps). Each clause is enforced by a green test.

## Reusable for Andreas's thesis Chapter 4

The exact-GLS machinery (`eftsbi/posterior.py`: stable whitened-SVD posterior for
arbitrary template sets + naturalness priors), the bias bound above, and the M5
"price of overlap" analysis apply verbatim to any linear nuisance-marginalization
problem (e.g. template marginalization in band-power likelihoods). The certificate
blind-spot decomposition (θ-share vs α-share of an injected systematic) is a
two-line diagnostic usable in any Gaussian pipeline.

## What stage-0 says about phase 1 (post-gate design consequences)

- Report posteriors per protected/conceded direction; the joint-ellipse story
  undersells the method and the joint window oversells it.
- The certificate must ship with its blind-spot number ‖P_S̃ũ‖ per systematic
  template family; for weak-lensing baryons (smooth suppression — exactly the blind
  case here) the certificate cannot be the primary safety claim.
- Counterterm design should minimize overlap with the signal span *in the survey
  metric* (the N^{-1} inner product), not in k-space intuition: the band scheme
  "looked" localized at high k but was 99.7% degenerate with tilt.
