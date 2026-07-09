# Derivation — stage-0 posterior algebra

Conventions used by `eftsbi/` and `tests/`. Everything below is exact; every displayed
formula is either tested directly (gates 1–4) or is a two-line consequence of a tested
formula.

## 1. Model and conventions

Data vector `d ∈ R^n` on band scales `k_1 < … < k_n`:

    d = S θ + C(Λ) α + n_noise,   n_noise ~ N(0, N),  N diagonal, known.

- `S` (n×p): signal derivative matrix, θ = "cosmology", p = 2–3. Flat (improper) prior
  on θ; posterior proper iff S has full column rank.
- `C(Λ)` (n×K): counterterm templates; α ~ N(0, Σ_α(Λ)), Σ_α = diag(σ_1²(Λ), …) the
  naturalness prior. All Λ-dependence enters through the product C Σ_α^{1/2}.
- Truth: `d ~ N(S θ* + γ u, N)` with contamination shape `u` normalized to unit noise
  norm, ‖N^{-1/2}u‖ = 1, so **γ is the total SNR of the contamination in the data**.

**Whitening.** Tilde = `N^{-1/2}·`: `S̃ = N^{-1/2}S`, `ũ = N^{-1/2}u` (‖ũ‖=1), and

    Φ(Λ) = N^{-1/2} C Σ_α^{1/2}(Λ)   (n×K),    ã = Σ_α^{-1/2} α ~ N(0, I_K).

`ã` are the counterterm coefficients in **naturalness units** (prior-whitened); the PLAN's
"posterior on ‖α‖" is computed both as ‖ã‖ (naturalness violation) and as the data-space
discrepancy amplitude ‖N^{-1/2}Cα‖ = ‖Φã‖ (same σ-units as γ).

## 2. Joint posterior (θ, ã)

With flat θ prior, the joint posterior is Gaussian, `β = (θ, ã) | d ~ N(μ, A^{-1})`:

    A = [[ S̃ᵀS̃,  S̃ᵀΦ ],
         [ ΦᵀS̃,  ΦᵀΦ + I_K ]],       μ = A^{-1} [S̃ᵀ; Φᵀ] d̃  =:  W d̃.

Validated against a brute-force 4-D grid posterior (gate 1).

**Zero-contamination unbiasedness (gate 2).** For truth (θ*, α = 0):
E[μ] = A^{-1}XᵀX (θ*,0) = (θ*,0) − A^{-1} P (θ*,0) with X = [S̃ Φ],
P = blockdiag(0, I_K). Since P(θ*,0) = 0: **E[θ̂] = θ\*, E[μ_ã] = 0 exactly**, i.e. the
ã-block of W annihilates the signal columns, `W_ã S̃ = 0`.

**Orthogonality ⇒ decoupling (gate 3).** If S̃ᵀC̃ = 0 (counterterm span ⊥ signal
derivatives in the N^{-1} inner product — the inner product the likelihood actually
uses), then S̃ᵀΦ = 0, A is block diagonal, so Σ_θã = 0: zero θ–α posterior correlation.
Corollary (tested): the θ posterior (mean *and* covariance) then equals the
no-counterterm posterior — orthogonal counterterms neither cost variance **nor remove
bias**. Bias reduction is only ever bought through overlap. This is Kennedy–O'Hagan
confounding as an identity.

## 3. θ-marginal: Woodbury / SVD form

Marginalizing ã: `d̃ | θ ~ N(S̃θ, I + ΦΦᵀ)`. With the thin SVD `Φ = U diag(s) Vᵀ`:

    (I + ΦΦᵀ)^{-1} = I − U diag(w) Uᵀ =: M(Λ),    w_j = s_j²/(1+s_j²) ∈ [0,1).

    θ | d ~ N(θ̂, F^{-1}),   F = S̃ᵀ M S̃,   θ̂ = F^{-1} S̃ᵀ M d̃.

`w_j` is the **absorption weight** of prior-weighted template direction `U_j`: 0 = channel
off, →1 = direction fully handed to the discrepancy channel (projected out). This form is
numerically stable for σ → 0 and σ → ∞ alike. Consistency with the θθ-block of A^{-1}
(Schur complement) is a separate test.

**Limits (gate 4).**
- Λ → ∞: all σ_j → 0 ⇒ s → 0 ⇒ M → I: no-counterterm GLS posterior,
  F₀ = S̃ᵀS̃, full bias b₀ = γ F₀^{-1}S̃ᵀũ.
- Λ → 0: all σ_j → ∞ ⇒ w → 1 ⇒ M → I − P_Φ (orthogonal projector off the template
  span): the unstructured maximal-flexibility limit = α marginalized with a flat prior;
  all information in span(C̃) discarded.

## 4. Bias: exact expression, bound, monotonicity (theorem seed)

The estimator is linear in d, so averaging over noise at truth (θ*, γ):

    b(Λ, γ) := E[θ̂] − θ* = γ · F(Λ)^{-1} S̃ᵀ M(Λ) ũ.

Exactly linear in γ; b ≡ 0 at γ = 0 (gate 2). Define `ĥ = M^{1/2}S̃` (so F = ĥᵀĥ). Then

    bᵀ F b = γ² ‖P_ĥ M^{1/2} ũ‖²  ≤  γ² · ũᵀMũ  =  γ² r(Λ)²,

    **‖b(Λ,γ)‖_F ≤ γ · r(Λ)**,    r(Λ)² = ũᵀ(I + ΦΦᵀ)^{-1}ũ = 1 − Σ_j w_j ⟨U_j, ũ⟩².

Read: the Mahalanobis norm of the bias — bias measured in posterior standard deviations,
exactly the "is the bias significant" number — is bounded by the contamination SNR times
a computable **residual factor** r(Λ) ∈ [0,1]: the fraction of the contamination NOT
absorbed by the prior-weighted counterterm span.

**Monotonicity.** If every prior width σ_j(Λ) is non-increasing in Λ (power counting:
lowering the cutoff never shrinks a counterterm prior), then Φ(Λ)Φ(Λ)ᵀ is
Loewner-non-decreasing as Λ decreases, hence (I+ΦΦᵀ)^{-1} non-increasing, hence
**r(Λ) is monotone non-increasing as Λ ↓**, with limit
r(0) = dist(ũ, span C̃) (=0 iff contamination in the span closure). This is the
theorem candidate for P10a: the *bound* is monotone; the raw component-wise bias need
not be.

**Variance side.** M ⪯ I ⇒ F ⪯ F₀ ⇒ Σ_θ(Λ) = F^{-1} ⪰ F₀^{-1}: counterterms never
tighten θ. Precision loss F₀ − F = (UᵀS̃)ᵀ diag(w) (UᵀS̃) has rank ≤ K and is supported
on the projection of the signal columns onto the weighted template span — the algebraic
origin of *localized* conservatism (M3).

## 5. Certificate moments (M4)

Let `μ_ã(d) = W_ã d̃`. Under truth, `μ_ã ~ N(γ W_ã ũ, V)`, `V = W_ã W_ãᵀ` (the mean uses
W_ã S̃ = 0). Posterior-mean certificate statistics, for a matrix T (T = I: naturalness
units Q; T = Φ: data-space amplitude D):

    q_T(d) = ‖T μ_ã(d)‖² + tr(T Σ_ãã Tᵀ),

and with A_q = TᵀT, m̄ = γ W_ã ũ, standard Gaussian quadratic-form moments:

    E_n[q_T] = m̄ᵀA_q m̄ + tr(A_q V) + tr(T Σ_ãã Tᵀ),
    Var_n[q_T] = 2 tr(A_q V A_q V) + 4 m̄ᵀ A_q V A_q m̄.

Validated against Monte Carlo. Warning-light SNR: z(γ,Λ) = (E_γ[q] − E_0[q]) / √Var_0[q].

## 6. Geometry (M3, M5)

Overlap between signal and counterterm spans: canonical correlations
ρ_1 ≥ … (cosines of principal angles) between span(S̃) and span(C̃) in the whitened
metric — computed as singular values of Q_Sᵀ Q_C with orthonormal bases from QR. Overlap
summary ω = ρ_1. Gate 3 is ω = 0. M5 constructs template families with controlled ω and
maps window existence vs ω.
