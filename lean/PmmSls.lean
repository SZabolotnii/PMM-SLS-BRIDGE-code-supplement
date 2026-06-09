/-
  Machine-checked algebraic core for
  "Second-Order Least Squares as a Special Case of the Polynomial Maximization Method."

  Verifies, over the reals:
    * `g2_forms`       — the closed form g2 = 1 - gamma3^2/(2+gamma4) equals the
                         central-moment form 1 - c3^2/(c2(2 c2^2 + c4)).
                         (gamma3^2 = c3^2/c2^3, gamma4 = c4/c2^2.)
    * `g2_le_one`      — g2 <= 1 (PMM2/SLS never lose to OLS asymptotically).
    * `g2_eq_one_iff_symmetric` — g2 = 1 iff c3 = 0: under a SYMMETRIC error the
                         degree-2 gain vanishes, i.e. SLS reduces to OLS for the
                         slope. This is the formal content of the H2 boundary
                         (the reserve that PMM3, but not SLS, recovers).
    * `RE_chisq3`, `RE_gamma2` — the reference efficiency targets used in the
                         Monte Carlo (1/g2 = 1.8 and 1.667).
-/
import Mathlib.Tactic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.Notation

namespace PmmSls

variable (c2 c3 c4 : ℝ)

/-- g2 in standardized cumulants equals g2 in central moments. -/
theorem g2_forms (h2 : c2 > 0) (hden : 2 * c2 ^ 2 + c4 ≠ 0) :
    1 - (c3 ^ 2 / c2 ^ 3) / (2 + c4 / c2 ^ 2)
      = 1 - c3 ^ 2 / (c2 * (2 * c2 ^ 2 + c4)) := by
  have hc2 : c2 ≠ 0 := ne_of_gt h2
  have e : (2 : ℝ) + c4 / c2 ^ 2 = (2 * c2 ^ 2 + c4) / c2 ^ 2 := by field_simp
  have hden2 : (2 : ℝ) + c4 / c2 ^ 2 ≠ 0 := by
    rw [e]; exact div_ne_zero hden (pow_ne_zero 2 hc2)
  field_simp
  try ring

/-- The variance-reduction coefficient never exceeds 1 (no asymptotic loss). -/
theorem g2_le_one (h2 : c2 > 0) (hden : 2 * c2 ^ 2 + c4 > 0) :
    1 - c3 ^ 2 / (c2 * (2 * c2 ^ 2 + c4)) ≤ 1 := by
  have hpos : c3 ^ 2 / (c2 * (2 * c2 ^ 2 + c4)) ≥ 0 :=
    div_nonneg (sq_nonneg _) (le_of_lt (by positivity))
  linarith

/-- g2 = 1 exactly when the third central moment vanishes: under a symmetric
    error the degree-2 (SLS) gain is zero. -/
theorem g2_eq_one_iff_symmetric (h2 : c2 > 0) (hden : 2 * c2 ^ 2 + c4 > 0) :
    1 - c3 ^ 2 / (c2 * (2 * c2 ^ 2 + c4)) = 1 ↔ c3 = 0 := by
  have hd : c2 * (2 * c2 ^ 2 + c4) > 0 := by positivity
  constructor
  · intro h
    have : c3 ^ 2 / (c2 * (2 * c2 ^ 2 + c4)) = 0 := by linarith
    have : c3 ^ 2 = 0 := by
      rwa [div_eq_zero_iff, or_iff_left (ne_of_gt hd)] at this
    exact pow_eq_zero_iff (by norm_num) |>.mp this
  · intro h; rw [h]; simp

/-- Regression-slope efficiency. The ratio Var(SLS_slope)/Var(OLS_slope) equals
    `Δ / (c2 (μ4 − c2²))`, where `Δ = c2 μ4 − c2³ − c3²` is the (μ-independent)
    determinant of the conditional second-moment matrix. With the cumulant
    relation `c4 = μ4 − 3 c2²`, this collapses to g2 in central-moment form:
    `1 − c3²/(c2(2 c2² + c4))`. Hence the slope attains exactly the location
    efficiency, `RE_slope = 1/g2`, independently of the design (any `v_x > 0`). -/
theorem slope_RE_eq_g2 (c2 c3 mu4 : ℝ) (h2 : c2 > 0) (hden : mu4 - c2 ^ 2 ≠ 0) :
    (c2 * mu4 - c2 ^ 3 - c3 ^ 2) / (c2 * (mu4 - c2 ^ 2))
      = 1 - c3 ^ 2 / (c2 * (2 * c2 ^ 2 + (mu4 - 3 * c2 ^ 2))) := by
  have hc2 : c2 ≠ 0 := ne_of_gt h2
  have e : 2 * c2 ^ 2 + (mu4 - 3 * c2 ^ 2) = mu4 - c2 ^ 2 := by ring
  rw [e]
  field_simp
  try ring

/-!
## Finite-dimensional sandwich computation (raising the formalization level)

The asymptotic variance of the efficient (optimally weighted) degree-2 estimator
is `(E[Gᵢᵀ Σᵢ⁻¹ Gᵢ])⁻¹/N`, where, conditional on the design point `x` (writing
`mu = β0 + β1 x`),
  Σ(mu) = [[c2,            2 mu c2 + c3              ],
           [2 mu c2 + c3,  4 mu² c2 + 4 mu c3 + (μ4 − c2²)]]   (rho = (e, 2 mu e + e² − σ²))
and the slope column of the Jacobian is `x · g_{β0}` with `g_{β0} = (−1, −2 mu)`.
That the variance equals this matrix expression is standard M-estimation/GMM
theory (Wang–Leblanc; Hansen) and is NOT re-proved here. Everything FROM that
expression onward — in particular the two design cancellations that make the
slope efficiency design-invariant — is machine-checked below. -/

/-- The determinant of the conditional second-moment matrix `Σ(mu)` is independent
    of the design point `mu`: `det = Δ = c2 μ4 − c2³ − c3²`. (The `mu`, `mu²`
    terms cancel identically — this is what kills the design dependence.) -/
theorem det_cond_cov_mu_free (c2' c3' mu4 mu : ℝ) :
    c2' * (4 * mu ^ 2 * c2' + 4 * mu * c3' + (mu4 - c2' ^ 2)) - (2 * mu * c2' + c3') ^ 2
      = c2' * mu4 - c2' ^ 3 - c3' ^ 2 := by ring

/-- The numerator of the slope-information quadratic form
    `g_{β0}ᵀ adj(Σ) g_{β0} = Σ22 − 4 mu Σ12 + 4 mu² Σ11` is also `mu`-free,
    equal to `μ4 − c2²`. Hence `q = g_{β0}ᵀ Σ⁻¹ g_{β0} = (μ4 − c2²)/Δ` is constant
    across the design, and the slope information is `Var(x) · q`. -/
theorem slope_info_numerator_mu_free (c2' c3' mu4 mu : ℝ) :
    (4 * mu ^ 2 * c2' + 4 * mu * c3' + (mu4 - c2' ^ 2)) - 4 * mu * (2 * mu * c2' + c3')
        + 4 * mu ^ 2 * c2'
      = mu4 - c2' ^ 2 := by ring

/-- Assembled slope efficiency. The slope variance ratio Var(OLS)/Var(SLS)
    = c2(μ4−c2²)/Δ equals 1/g2 (its reciprocal is `slope_RE_eq_g2`); equivalently
    `g2 · RE = 1`. Combined with the two `mu`-free cancellations above, this is
    the full finite-dimensional content of `RE_slope = 1/g2`, design-invariant. -/
theorem g2_times_slope_RE_eq_one (c2 c3 mu4 : ℝ) (h2 : c2 > 0)
    (hΔ : c2 * mu4 - c2 ^ 3 - c3 ^ 2 ≠ 0) (hden : mu4 - c2 ^ 2 ≠ 0) :
    (1 - c3 ^ 2 / (c2 * (2 * c2 ^ 2 + (mu4 - 3 * c2 ^ 2))))
      * (c2 * (mu4 - c2 ^ 2) / (c2 * mu4 - c2 ^ 3 - c3 ^ 2)) = 1 := by
  rw [← slope_RE_eq_g2 c2 c3 mu4 h2 hden]
  rw [div_mul_div_comm, div_eq_one_iff_eq]
  · ring
  · exact mul_ne_zero (by positivity) hΔ

/-- Reference efficiency for chi^2(3): gamma3^2 = 8/3, gamma4 = 4, g2 = 5/9, 1/g2 = 9/5 = 1.8. -/
theorem RE_chisq3 : (1 : ℝ) / (1 - (8 / 3) / (2 + 4)) = 9 / 5 := by norm_num

/-- Reference efficiency for Gamma(2,1): gamma3^2 = 2, gamma4 = 3, g2 = 3/5, 1/g2 = 5/3 ≈ 1.667. -/
theorem RE_gamma2 : (1 : ℝ) / (1 - 2 / (2 + 3)) = 5 / 3 := by norm_num

/-!
## Degree-3 (asymmetric) variance-reduction coefficient

For `S = 3` the optimal coefficients solve `F₃ h = b` with `b = (1, 0, 3)` under
the σ=1 standardization (`m₁ = 0`, `m₂ = 1`, `m₃ = γ₃`, `m₄ = γ₄+3`,
`m₅ = γ₅+10γ₃`, `m₆ = γ₆+15γ₄+10γ₃²+15`). The centered correlation matrix
`(F₃)_{ij} = m_{i+j} − m_i m_j` is, in standardized cumulants,

  F₃ = !![ 1,        γ₃,        γ₄+3;
           γ₃,       γ₄+2,      γ₅+9γ₃;
           γ₄+3,     γ₅+9γ₃,    γ₆+15γ₄+9γ₃²+15 ],

and `g₃ = det F₃ / (bᵀ adj(F₃) b)`. The determinant (numerator) and the
quadratic form `bᵀ adj(F₃) b` (denominator) are the two closed polynomials
`g3num` and `g3den` below. The headline structural facts — that g₃ depends on
ALL of γ₃, γ₄, γ₅, γ₆ (unlike g₂, which uses only γ₃, γ₄), and that it collapses
to the published symmetric formula `1 − γ₄²/(6+9γ₄+γ₆)` when the odd cumulants
vanish — are machine-checked here. -/

/-- The g₃ numerator `det F₃` in closed standardized-cumulant form. -/
def g3num (γ₃ γ₄ γ₅ γ₆ : ℝ) : ℝ :=
  -9*γ₃^4 + 12*γ₃^2*γ₄ - γ₃^2*γ₆ - 24*γ₃^2 + 2*γ₃*γ₄*γ₅ - 12*γ₃*γ₅
  - γ₄^3 + 7*γ₄^2 + γ₄*γ₆ + 24*γ₄ - γ₅^2 + 2*γ₆ + 12

/-- The g₃ denominator `bᵀ adj(F₃) b` (b = (1,0,3)) in closed form. -/
def g3den (γ₃ γ₄ γ₅ γ₆ : ℝ) : ℝ :=
  9*γ₃^2*γ₄ - 18*γ₃^2 - 12*γ₃*γ₅ + 9*γ₄^2 + γ₄*γ₆ - γ₅^2 + 24*γ₄ + 2*γ₆ + 12

/-- The determinant of the explicit standardized 3×3 correlation matrix equals
    the closed polynomial `g3num`: the matrix → polynomial step, machine-checked. -/
theorem det_F3_eq_g3num (γ₃ γ₄ γ₅ γ₆ : ℝ) :
    Matrix.det !![(1:ℝ), γ₃, γ₄+3;
                  γ₃, γ₄+2, γ₅+9*γ₃;
                  γ₄+3, γ₅+9*γ₃, γ₆+15*γ₄+9*γ₃^2+15]
      = g3num γ₃ γ₄ γ₅ γ₆ := by
  simp only [Matrix.det_fin_three, g3num, Matrix.of_apply, Matrix.cons_val',
    Matrix.cons_val_zero, Matrix.cons_val_fin_one, Matrix.cons_val_one, Matrix.cons_val]
  ring

/-- The g₃ denominator `bᵀ adj(F₃) b` with `b = (1,0,3)`, machine-checked.
    By Cramer's rule `bᵀ adj(F₃) b = Σᵢ bᵢ · det(F₃ with column i replaced by b)`,
    so with `b = (1,0,3)` it equals `det(F₃ col₀←b) + 3·det(F₃ col₂←b)`. This
    reduces the denominator to determinants (each `det_fin_three`), grounding
    `g3den` against the matrix `F₃` — previously it was only verified by computer
    algebra. Together with `det_F3_eq_g3num` it machine-checks the full closed form
    `g₃ = det F₃ / (bᵀ adj(F₃) b) = g3num / g3den`. -/
theorem g3den_eq_cramer (γ₃ γ₄ γ₅ γ₆ : ℝ) :
    Matrix.det !![(1:ℝ), γ₃, γ₄+3;
                  (0:ℝ), γ₄+2, γ₅+9*γ₃;
                  (3:ℝ), γ₅+9*γ₃, γ₆+15*γ₄+9*γ₃^2+15]
    + 3 * Matrix.det !![(1:ℝ), γ₃, (1:ℝ);
                        γ₃, γ₄+2, (0:ℝ);
                        γ₄+3, γ₅+9*γ₃, (3:ℝ)]
      = g3den γ₃ γ₄ γ₅ γ₆ := by
  simp only [Matrix.det_fin_three, g3den, Matrix.of_apply, Matrix.cons_val',
    Matrix.cons_val_zero, Matrix.cons_val_fin_one, Matrix.cons_val_one, Matrix.cons_val]
  ring

/-- The variance *reduction* `1 − g₃ = (g3den − g3num)/g3den` has the explicit
    numerator below. In the symmetric case (γ₃ = γ₅ = 0) it reduces to
    `γ₄²(γ₄+2)`, the algebraic root of the symmetric collapse. -/
theorem g3_reduction_numerator (γ₃ γ₄ γ₅ γ₆ : ℝ) :
    g3den γ₃ γ₄ γ₅ γ₆ - g3num γ₃ γ₄ γ₅ γ₆
      = 9*γ₃^4 - 3*γ₃^2*γ₄ + γ₃^2*γ₆ + 6*γ₃^2 - 2*γ₃*γ₄*γ₅ + γ₄^3 + 2*γ₄^2 := by
  simp only [g3den, g3num]; ring

/-- g₃ genuinely depends on γ₅: the denominator `g3den` (hence the ratio g₃)
    moves by `−12γ₃ − 1` as γ₅ goes 0→1 (a 0→1 secant; `g3den` is quadratic in
    γ₅ through its `−γ₅²` term) — a formal witness that the degree-3 coefficient
    is NOT a function of (γ₃, γ₄) alone (contrast g₂). -/
theorem g3den_gamma5_sensitivity (γ₃ γ₄ γ₆ : ℝ) :
    g3den γ₃ γ₄ 1 γ₆ - g3den γ₃ γ₄ 0 γ₆ = -12 * γ₃ - 1 := by
  simp only [g3den]; ring

/-- g₃ genuinely depends on γ₆: the denominator `g3den` moves by `γ₄ + 2` as γ₆
    goes 0→1. Together with `g3den_gamma5_sensitivity` and the numerator's γ₅,γ₆
    terms (`det_F3_eq_g3num`), this pins g₃ as a function of all four cumulants. -/
theorem g3den_gamma6_sensitivity (γ₃ γ₄ γ₅ : ℝ) :
    g3den γ₃ γ₄ γ₅ 1 - g3den γ₃ γ₄ γ₅ 0 = γ₄ + 2 := by
  simp only [g3den]; ring

/-- Symmetric reduction: with no odd standardized cumulants (γ₃ = γ₅ = 0) the
    general degree-3 coefficient `g₃ = g3num/g3den` collapses exactly to the
    published symmetric formula `1 − γ₄²/(6+9γ₄+γ₆)`. The factor (γ₄+2) cancels. -/
theorem g3_symmetric_reduction (γ₄ γ₆ : ℝ)
    (h2 : γ₄ + 2 ≠ 0) (hden : 6 + 9 * γ₄ + γ₆ ≠ 0) :
    g3num 0 γ₄ 0 γ₆ / g3den 0 γ₄ 0 γ₆ = 1 - γ₄^2 / (6 + 9 * γ₄ + γ₆) := by
  have hfac : g3den 0 γ₄ 0 γ₆ = (γ₄ + 2) * (6 + 9 * γ₄ + γ₆) := by simp only [g3den]; ring
  have hd : g3den 0 γ₄ 0 γ₆ ≠ 0 := by rw [hfac]; exact mul_ne_zero h2 hden
  rw [hfac]
  simp only [g3num]
  field_simp
  ring

end PmmSls
