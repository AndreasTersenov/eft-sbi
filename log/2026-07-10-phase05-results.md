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

(filled after the SLURM run — job 15620436)

## Updated belief

(after results)
