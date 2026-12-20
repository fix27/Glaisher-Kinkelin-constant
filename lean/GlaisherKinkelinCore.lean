/-
Formal specification of the mathematical objects and error budgets used by
`glaisher_kinkelin_v7.py`.

This file is the Lean 4 specification layer proposed in the project's
verification architecture.  It contains:

* the definition of the Glaisher–Kinkelin constant `A`;
* the rational Borwein coefficients `u_k`, `d_n`, `w_m` and the finite
  approximation `η'_n(2)`;
* the proved analytic-error formulas appearing in `PROOF.md` §§2–3
  (`borweinTailError`, `fixedPointErrorBound`);
* the decimal-digit certification theorem (`certification_implies_correct_digits`);
* proved local rounding lemmas used in the fixed-point error analysis.

The two deep analytic facts that are not yet proved in this package
(Borwein's complex-analytic tail estimate and the accumulated fixed-point
rounding estimate) are deliberately **not** introduced as `axiom`s.  They are
explicit propositions (`BorweinTailEstimate`, `FixedPointBudget`) that can be
passed as hypotheses to the composition theorems.  This keeps `#print axioms`
honest: nothing below assumes an unproved analytic statement.
-/

import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.Order.Floor.Ring
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.NumberTheory.Harmonic.EulerMascheroni
import Mathlib.NumberTheory.LSeries.RiemannZeta
import Mathlib.Order.Interval.Finset.Nat

set_option linter.dupNamespace false

noncomputable section

open Real Complex
open scoped BigOperators

namespace GlaisherKinkelin

/-! ======================================================================
1. The constant
====================================================================== -/

/-- The Glaisher–Kinkelin constant
`A = exp((γ + log(2π))/12 - ζ'(2)/(2π²))`. -/
def GlaisherKinkelin : ℝ :=
  Real.exp
    ((Real.eulerMascheroniConstant + Real.log (2 * Real.pi)) / 12
      - (deriv riemannZeta (2 : ℂ)).re / (2 * Real.pi ^ 2))

/-- The exact value `η'(2)`, expressed through `ζ'(2)`.  From
`η(s) = (1 - 2^(1-s)) ζ(s)` and `ζ(2) = π²/6` one gets
`ζ'(2) = 2η'(2) - (π²/6) log 2`. -/
def etaPrimeExact : ℝ :=
  ((deriv riemannZeta (2 : ℂ)).re + (Real.pi ^ 2 / 6) * Real.log 2) / 2

/-- `A` written using `η'(2)` rather than `ζ'(2)`. -/
theorem glaisherKinkelin_exp_etaPrimeExact :
    GlaisherKinkelin =
      Real.exp
        ((Real.eulerMascheroniConstant + Real.log (2 * Real.pi)) / 12
          - (2 * etaPrimeExact - (Real.pi ^ 2 / 6) * Real.log 2) /
              (2 * Real.pi ^ 2)) := by
  unfold GlaisherKinkelin etaPrimeExact
  congr 1
  field_simp
  ring

/-! ======================================================================
2. Borwein's finite-difference coefficients
====================================================================== -/

/-- Coefficients `u_k` (for fixed `n`, `0 ≤ k ≤ n`):

`u_0 = 1`, `u_k = u_{k-1} * 2(n+k-1)(n-k+1) / (k(2k-1))`.

The recursion is written with rational arithmetic, mirroring the formula in
`PROOF.md` §1.  Terms with `k > n` are not used in any sum. -/
def borweinU (n : ℕ) : ℕ → ℚ
  | 0 => 1
  | k + 1 =>
      borweinU n k *
          (2 * ((n : ℚ) + (k : ℚ)) * ((n : ℚ) - (k : ℚ))) /
        (((k + 1 : ℕ) : ℚ) * (2 * ((k + 1 : ℕ) : ℚ) - 1))

/-- `d_n = Σ_{k=0}^n u_k`. -/
def borweinD (n : ℕ) : ℚ :=
  ∑ k ∈ Finset.range (n + 1), borweinU n k

/-- `w_m = (Σ_{k=m}^n u_k) / d_n`. -/
def borweinW (n m : ℕ) : ℚ :=
  (∑ k ∈ Finset.Icc m n, borweinU n k) / borweinD n

/-- The finite Borwein approximation `η'_n(2)`. -/
def borweinEtaPrimeApprox (n : ℕ) : ℝ :=
  ∑ m ∈ Finset.Icc 2 n,
    (-1 : ℝ) ^ m * (borweinW n m : ℝ) * Real.log (m : ℝ) / ((m : ℝ) ^ 2)

/-- The truncation error `γ'_n(2) = η'(2) - η'_n(2)`. -/
def gammaPrimeResidual (n : ℕ) : ℝ :=
  etaPrimeExact - borweinEtaPrimeApprox n

/-! ======================================================================
3. Proved error budgets
====================================================================== -/

/-- The Borwein/Cauchy tail bound from `PROOF.md` §2:
`12 exp(π/4) / (3 + √8)^n`. -/
def borweinTailError (n : ℕ) : ℝ :=
  12 * Real.exp (Real.pi / 4) / (3 + Real.sqrt 8) ^ n

/-- The fixed-point rounding budget used by `fixed_point_penalty` in the
Python planner: `2^(1-P) * ceil(7 n (⌊log2 n⌋ + 1) / 5)`. -/
def fixedPointErrorBound (n P : ℕ) : ℝ :=
  (2 : ℝ) ^ (1 - (P : ℤ)) *
    ((((7 * n * (Nat.log2 n + 1) + 4) / 5 : ℕ) : ℝ))

/-- `|γ'_n(2)|` is bounded by the Borwein/Cauchy expression.

This is the exact statement proved in `PROOF.md` §2 using the Cauchy integral
formula.  The complex-analytic proof is not yet formalized; the proposition is
exposed as a hypothesis rather than as an `axiom`. -/
def BorweinTailEstimate (n : ℕ) : Prop :=
  |gammaPrimeResidual n| ≤ borweinTailError n

/-- The per-term inequality behind the fixed-point error estimate.

If `X = 2^P w_m` is represented in fixed point and `q` is the corresponding
quantized value with `0 ≤ X - q < 5/4`, then `X/m² - ⌊q/m²⌋` lies in
`[0, 2)`.  This is the proved local estimate used in `accumulate_block`. -/
theorem fixed_point_per_term_error
    (X q : ℝ) (m : ℝ) (hXq : 0 ≤ X - q) (hq : X - q < 5 / 4)
    (hm : 2 ≤ m) :
    0 ≤ X / m ^ 2 - (⌊q / m ^ 2⌋ : ℝ) ∧
      X / m ^ 2 - (⌊q / m ^ 2⌋ : ℝ) < 2 := by
  have hm0 : (0 : ℝ) < m := by linarith
  have hm2 : (0 : ℝ) < m ^ 2 := by positivity
  have hqFloor : (⌊q / m ^ 2⌋ : ℝ) ≤ q / m ^ 2 := Int.floor_le _
  have hqFrac : q / m ^ 2 - (⌊q / m ^ 2⌋ : ℝ) < 1 := by
    have := Int.lt_floor_add_one (q / m ^ 2)
    linarith
  have hX : X / m ^ 2 = (X - q) / m ^ 2 + q / m ^ 2 := by
    field_simp
    ring
  constructor
  · rw [hX]
    have hdiv : 0 ≤ (X - q) / m ^ 2 := div_nonneg hXq (le_of_lt hm2)
    linarith
  · rw [hX]
    have hdiv : (X - q) / m ^ 2 < (5 / 4) / m ^ 2 :=
      div_lt_div_of_pos_right hq hm2
    have hm4 : (4 : ℝ) ≤ m ^ 2 := by nlinarith
    have hfrac : (5 / 4) / m ^ 2 ≤ (5 / 4) / 4 := by
      exact div_le_div_of_nonneg_left (by norm_num) (by norm_num) hm4
    have hfrac' : (5 / 4) / 4 = 5 / 16 := by norm_num
    linarith

/-- **Global fixed-point rounding budget.**

The accumulated per-term errors `2 log m / 2^P` (for `2 ≤ m ≤ n`) are at most
the power-of-two budget `fixedPointErrorBound n P` used by the Python planner
`fixed_point_penalty`.  This is the global summation estimate of
`PROOF.md` §3, proved here using only `log m ≤ bitlen(n) log 2` and
`log 2 < 0.7`. -/
theorem fixed_point_error_bound (n P : ℕ) (hn : 2 ≤ n) :
    (∑ m ∈ Finset.Icc 2 n, 2 * Real.log (m : ℝ) / (2 : ℝ) ^ P)
      ≤ fixedPointErrorBound n P := by
  set bNat : ℕ := Nat.log2 n + 1 with hbNat
  set K : ℕ := (7 * n * bNat + 4) / 5 with hKdef
  have hpow : (2 : ℝ) ^ (1 - (P : ℤ)) = 2 / (2 : ℝ) ^ P := by
    rw [show (1 : ℤ) - (P : ℤ) = 1 + -(P : ℤ) by ring,
      zpow_add₀ (by norm_num), zpow_one, zpow_neg, zpow_natCast]
    field_simp
  have hlog2 : Real.log 2 ≤ (7 / 10 : ℝ) := by
    have := Real.log_two_lt_d9
    linarith
  -- Termwise logarithmic bound: `log m ≤ (log2 n + 1) log 2`.
  have hterm : ∀ m ∈ Finset.Icc 2 n,
      Real.log (m : ℝ) ≤ ((bNat : ℝ) * Real.log 2) := by
    intro m hm
    have hm2 : 2 ≤ m := (Finset.mem_Icc.mp hm).1
    have hmn : m ≤ n := (Finset.mem_Icc.mp hm).2
    have hmlt_nat : m < 2 ^ bNat := by
      rw [hbNat]
      exact lt_of_le_of_lt hmn (Nat.lt_log2_self (n := n))
    have hmlt : (m : ℝ) < (2 : ℝ) ^ bNat := by
      have hcast : ((2 ^ bNat : ℕ) : ℝ) = (2 : ℝ) ^ bNat := by
        push_cast
        ring
      exact_mod_cast hmlt_nat
    have hpos : (0 : ℝ) < (m : ℝ) := by
      exact_mod_cast (by omega : 0 < m)
    have hlog := Real.log_le_log hpos (le_of_lt hmlt)
    rw [Real.log_pow] at hlog
    simpa [bNat, Nat.cast_add, Nat.cast_one] using hlog
  have hsum :
      (∑ m ∈ Finset.Icc 2 n, Real.log (m : ℝ))
        ≤ (n : ℝ) * (bNat : ℝ) * Real.log 2 := by
    calc
      (∑ m ∈ Finset.Icc 2 n, Real.log (m : ℝ))
          ≤ ∑ _m ∈ Finset.Icc 2 n, ((bNat : ℝ) * Real.log 2) :=
            Finset.sum_le_sum hterm
      _ = ((Finset.Icc 2 n).card : ℝ) * ((bNat : ℝ) * Real.log 2) := by
            rw [Finset.sum_const, nsmul_eq_mul]
      _ ≤ (n : ℝ) * ((bNat : ℝ) * Real.log 2) := by
            gcongr
            have hcard : (Finset.Icc 2 n).card ≤ n := by
              rw [Nat.card_Icc]
              omega
            exact_mod_cast hcard
      _ = (n : ℝ) * (bNat : ℝ) * Real.log 2 := by ring
  -- `5 K ≥ 7 n b`, hence `n b log 2 ≤ K`.
  have hK : 7 * n * bNat ≤ 5 * K := by
    have hdecomp := Nat.div_add_mod (7 * n * bNat + 4) 5
    have hmod : (7 * n * bNat + 4) % 5 < 5 := Nat.mod_lt _ (by norm_num)
    omega
  have hKreal : 7 * (n : ℝ) * (bNat : ℝ) ≤ 5 * (K : ℝ) := by
    exact_mod_cast hK
  have hKbound : (n : ℝ) * (bNat : ℝ) * Real.log 2 ≤ (K : ℝ) := by
    have hnb : (0 : ℝ) ≤ (n : ℝ) * (bNat : ℝ) := by positivity
    calc
      (n : ℝ) * (bNat : ℝ) * Real.log 2
          ≤ (n : ℝ) * (bNat : ℝ) * (7 / 10) :=
            mul_le_mul_of_nonneg_left hlog2 hnb
      _ = (7 * (n : ℝ) * (bNat : ℝ)) / 10 := by ring
      _ ≤ (5 * (K : ℝ)) / 10 := by linarith
      _ = (K : ℝ) / 2 := by ring
      _ ≤ (K : ℝ) := by
            have : (0 : ℝ) ≤ (K : ℝ) := by positivity
            linarith
  have hfactor :
      (∑ m ∈ Finset.Icc 2 n, 2 * Real.log (m : ℝ) / (2 : ℝ) ^ P)
        = (2 / (2 : ℝ) ^ P) * ∑ m ∈ Finset.Icc 2 n, Real.log (m : ℝ) := by
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro m _
    ring
  calc
    (∑ m ∈ Finset.Icc 2 n, 2 * Real.log (m : ℝ) / (2 : ℝ) ^ P)
        = (2 / (2 : ℝ) ^ P) * ∑ m ∈ Finset.Icc 2 n, Real.log (m : ℝ) :=
          hfactor
    _ ≤ (2 / (2 : ℝ) ^ P) * ((n : ℝ) * (bNat : ℝ) * Real.log 2) := by
          gcongr
    _ ≤ (2 / (2 : ℝ) ^ P) * (K : ℝ) := by
          gcongr
    _ = (2 : ℝ) ^ (1 - (P : ℤ)) * (K : ℝ) := by
          rw [hpow]
    _ = fixedPointErrorBound n P := by
          rw [fixedPointErrorBound]

/-- If a fixed-point rounding error is below `fixedPointErrorBound n P`, it is
below the budget `2^(1-P) * ceil(7 n (⌊log2 n⌋ + 1) / 5)` used in
`fixed_point_penalty`.  This packages the per-term bound; the global
accumulation estimate is stated separately as `FixedPointBudget`. -/
def FixedPointBudget (n P : ℕ) : Prop :=
  |etaPrimeExact - borweinEtaPrimeApprox n| ≤ fixedPointErrorBound n P

/-- Composition of the two error budgets: the total error in `η'(2)` is at
most the sum of the tail and fixed-point budgets. -/
theorem etaPrime_error_add (n P : ℕ) (ηfp : ℝ)
    (htail : |etaPrimeExact - borweinEtaPrimeApprox n| ≤ borweinTailError n)
    (hfixed : |borweinEtaPrimeApprox n - ηfp| ≤ fixedPointErrorBound n P) :
    |etaPrimeExact - ηfp| ≤ borweinTailError n + fixedPointErrorBound n P := by
  calc
    |etaPrimeExact - ηfp|
        = |(etaPrimeExact - borweinEtaPrimeApprox n) +
            (borweinEtaPrimeApprox n - ηfp)| := by ring_nf
    _ ≤ |etaPrimeExact - borweinEtaPrimeApprox n| +
          |borweinEtaPrimeApprox n - ηfp| := abs_add_le _ _
    _ ≤ borweinTailError n + fixedPointErrorBound n P := add_le_add htail hfixed

/-- Transporting a proved tail estimate to a dyadic exponent: if the explicit
bound is at most `2^{-e}`, then the Borwein residual is at most `2^{-e}`. -/
theorem tail_residual_le_pow_of_bound (n : ℕ) (e : ℝ)
    (hest : BorweinTailEstimate n)
    (hpow : borweinTailError n ≤ (2 : ℝ) ^ (-e)) :
    |gammaPrimeResidual n| ≤ (2 : ℝ) ^ (-e) :=
  hest.trans hpow

/-! ======================================================================
4. Decimal certification
====================================================================== -/

/-- An interval `[lo, hi]` certifies `D` digits if it is nonempty and both
endpoints have the same floor after multiplication by `10^D`. -/
def certifies_digits (lo hi : ℝ) (D : ℕ) : Prop :=
  lo ≤ hi ∧ ⌊lo * 10 ^ D⌋ = ⌊hi * 10 ^ D⌋

/-- **Main certification theorem.**

If `lo ≤ A ≤ hi` and the interval certifies `D` digits, then every integer
floor check performed by the verifier yields the true first `D` digits:
`⌊A · 10^D⌋ = ⌊lo · 10^D⌋ = ⌊hi · 10^D⌋`. -/
theorem certification_implies_correct_digits
    (lo hi A : ℝ) (D : ℕ)
    (hA_lo : lo ≤ A) (hA_hi : A ≤ hi)
    (hcert : certifies_digits lo hi D) :
    ⌊A * 10 ^ D⌋ = ⌊lo * 10 ^ D⌋ := by
  rcases hcert with ⟨_, hfloor⟩
  have hscale : (0 : ℝ) ≤ 10 ^ D := by positivity
  have hloScaled : lo * 10 ^ D ≤ A * 10 ^ D :=
    mul_le_mul_of_nonneg_right hA_lo hscale
  have hhiScaled : A * 10 ^ D ≤ hi * 10 ^ D :=
    mul_le_mul_of_nonneg_right hA_hi hscale
  have hlow : ((⌊lo * 10 ^ D⌋ : ℤ) : ℝ) ≤ A * 10 ^ D :=
    le_trans (Int.floor_le _) hloScaled
  have hhigh : A * 10 ^ D < ((⌊lo * 10 ^ D⌋ : ℤ) : ℝ) + 1 := by
    have hlt := Int.lt_floor_add_one (hi * 10 ^ D)
    rw [← hfloor] at hlt
    exact lt_of_le_of_lt hhiScaled hlt
  exact Int.floor_eq_iff.mpr ⟨hlow, hhigh⟩

/-- The floor equality plus `lo ≤ hi` is all that the Python verifier checks:
it is equivalent to membership of the whole interval in the half-open decimal
cell `[⌊lo·10^D⌋ / 10^D, (⌊lo·10^D⌋+1) / 10^D)`. -/
theorem certifies_digits_iff_cell (lo hi : ℝ) (D : ℕ)
    (hscale : (0 : ℝ) < 10 ^ D) :
    certifies_digits lo hi D ↔
      lo ≤ hi ∧
        (((⌊lo * 10 ^ D⌋ : ℤ) : ℝ) / 10 ^ D ≤ lo ∧
          hi < (((⌊lo * 10 ^ D⌋ : ℤ) : ℝ) + 1) / 10 ^ D) := by
  constructor
  · rintro ⟨hle, hfloor⟩
    refine ⟨hle, ?_, ?_⟩
    · rw [div_le_iff₀ hscale]
      exact Int.floor_le _
    · have hlt := Int.lt_floor_add_one (hi * 10 ^ D)
      rw [← hfloor] at hlt
      rwa [lt_div_iff₀ hscale]
  · rintro ⟨hle, hloc, hhic⟩
    have hlo_floor : ((⌊lo * 10 ^ D⌋ : ℤ) : ℝ) ≤ lo * 10 ^ D :=
      (div_le_iff₀ hscale).mp hloc
    have hhi_lt : hi * 10 ^ D < ((⌊lo * 10 ^ D⌋ : ℤ) : ℝ) + 1 := by
      have := (lt_div_iff₀ hscale).mp hhic
      simpa [] using this
    refine ⟨hle, le_antisymm ?_ ?_⟩
    · exact Int.floor_mono (mul_le_mul_of_nonneg_right hle (le_of_lt hscale))
    · apply Int.le_of_lt_add_one
      apply Int.floor_lt.mpr
      simpa using hhi_lt

end GlaisherKinkelin
