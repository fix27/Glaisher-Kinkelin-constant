/-
Decimal-cell isolation for the Glaisher–Kinkelin interval certificate.

This file adapts the generic decimal-cell layer from the Golomb–Dickman Lean
package (`lean/GolombDickman28_Bridge.lean`, section D) to the dyadic interval
format used by `glaisher_kinkelin_v7.py`:

    A_lo = loInt / 2^S,   A_hi = hiInt / 2^S,
    floor(loInt * 10^D / 2^S) = floor(hiInt * 10^D / 2^S) = n.

The main theorem `dyadic_certificate_decimal_isolation` says that every
rational `x` in [A_lo, A_hi] then lies in the half-open decimal cell
[n / 10^D, (n+1) / 10^D).  This is the mathematical content of the integer
check performed by `verification/certificate.py`.

STATUS: NOT COMPILED as part of the 1,500,000-digit release.  The file
contains no unfinished proof placeholders and declares no axioms, but that is
not a substitute for a kernel check.  It does not formalize the analytic
Borwein/Cauchy bounds, Arb correctness, or a concrete million-digit integer
computation; the package's concrete target remains the earlier 1,100,000-digit
certificate (S = 3,654,186).  The current 1,500,000-digit certificate
(S = 4,982,958) is not covered; see README.md and OPEN_ITEMS.md.
-/

import Mathlib

namespace GlaisherKinkelin

/-- A scaled value is in the half-open decimal cell with integer label `n`. -/
def InDecimalCell (scale x : ℚ) (n : ℤ) : Prop :=
  (n : ℚ) ≤ scale * x ∧ scale * x < (n : ℚ) + 1

/-- Nat-indexed decimal cell, matching Python's nonnegative integer quotient. -/
def InNatDecimalCell (scale x : ℚ) (n : Nat) : Prop :=
  (n : ℚ) ≤ scale * x ∧ scale * x < (n : ℚ) + 1

theorem decimal_cell_unique
    (scale x : ℚ) (n m : ℤ)
    (hn : InDecimalCell scale x n)
    (hm : InDecimalCell scale x m) : n = m := by
  by_contra hne
  rcases lt_or_gt_of_ne hne with hnm | hmn
  · have hstep : n + 1 ≤ m := by omega
    have hstepQ : (n : ℚ) + 1 ≤ (m : ℚ) := by exact_mod_cast hstep
    change (n : ℚ) ≤ scale * x ∧ scale * x < (n : ℚ) + 1 at hn
    change (m : ℚ) ≤ scale * x ∧ scale * x < (m : ℚ) + 1 at hm
    linarith
  · have hstep : m + 1 ≤ n := by omega
    have hstepQ : (m : ℚ) + 1 ≤ (n : ℚ) := by exact_mod_cast hstep
    change (n : ℚ) ≤ scale * x ∧ scale * x < (n : ℚ) + 1 at hn
    change (m : ℚ) ≤ scale * x ∧ scale * x < (m : ℚ) + 1 at hm
    linarith

theorem nat_decimal_cell_unique
    (scale x : ℚ) (n m : Nat)
    (hn : InNatDecimalCell scale x n)
    (hm : InNatDecimalCell scale x m) : n = m := by
  by_contra hne
  rcases lt_or_gt_of_ne hne with hnm | hmn
  · have hstep : n + 1 ≤ m := by omega
    have hstepQ : (n : ℚ) + 1 ≤ (m : ℚ) := by exact_mod_cast hstep
    change (n : ℚ) ≤ scale * x ∧ scale * x < (n : ℚ) + 1 at hn
    change (m : ℚ) ≤ scale * x ∧ scale * x < (m : ℚ) + 1 at hm
    linarith
  · have hstep : m + 1 ≤ n := by omega
    have hstepQ : (m : ℚ) + 1 ≤ (n : ℚ) := by exact_mod_cast hstep
    change (n : ℚ) ≤ scale * x ∧ scale * x < (n : ℚ) + 1 at hn
    change (m : ℚ) ≤ scale * x ∧ scale * x < (m : ℚ) + 1 at hm
    linarith

/-- If both dyadic endpoints have the same integer quotient after scaling by
`10^D`, the whole certified interval misses the next decimal boundary. -/
lemma nat_division_decimal_cell
    (N d q : Nat) (hd : 0 < d) (hq : q = N / d) :
    (q : ℚ) ≤ (N : ℚ) / d ∧ (N : ℚ) / d < (q : ℚ) + 1 := by
  have hmod : N % d < d := Nat.mod_lt N hd
  have hdecomp : N % d + d * (N / d) = N := Nat.mod_add_div N d
  rw [← hq] at hdecomp
  have hmodQ : ((N % d : Nat) : ℚ) < (d : ℚ) := by exact_mod_cast hmod
  have hremQ : 0 ≤ ((N % d : Nat) : ℚ) := by positivity
  have hdecompQ : ((N % d : Nat) : ℚ) + (d : ℚ) * (q : ℚ) = (N : ℚ) := by
    exact_mod_cast hdecomp
  have hdQ : (0 : ℚ) < (d : ℚ) := by exact_mod_cast hd
  constructor
  · exact (le_div_iff₀ hdQ).2 (by nlinarith [hdecompQ, hremQ])
  · exact (div_lt_iff₀ hdQ).2 (by nlinarith [hdecompQ, hmodQ])

/-- Both integer floors of the two endpoints equal `n` iff every enclosed `x`
is in the Nat-indexed decimal cell `n`.  This mirrors the check in
`verification/certificate.py`: `(loInt * 10^D) >> S == (hiInt * 10^D) >> S`. -/
theorem dyadic_certificate_decimal_isolation
    (S D loInt hiInt n : Nat) (x : ℚ)
    (hfloor_lo : n = (loInt * 10 ^ D) / (2 ^ S))
    (hfloor_hi : n = (hiInt * 10 ^ D) / (2 ^ S))
    (hlo : (loInt : ℚ) / (2 ^ S) ≤ x)
    (hhi : x ≤ (hiInt : ℚ) / (2 ^ S)) :
    InNatDecimalCell (10 ^ D) x n := by
  have hden : 0 < 2 ^ S := by positivity
  have hlowCell := nat_division_decimal_cell
    (loInt * 10 ^ D) (2 ^ S) n hden hfloor_lo
  have hhighCell := nat_division_decimal_cell
    (hiInt * 10 ^ D) (2 ^ S) n hden hfloor_hi
  change (n : ℚ) ≤ (10 ^ D : ℚ) * x ∧
      (10 ^ D : ℚ) * x < (n : ℚ) + 1
  have hdenQ : (0 : ℚ) < (2 : ℚ) ^ S := by positivity
  have hloQ : (loInt : ℚ) ≤ x * ((2 : ℚ) ^ S) :=
    (div_le_iff₀ hdenQ).1 hlo
  have hhiQ : x * ((2 : ℚ) ^ S) ≤ (hiInt : ℚ) :=
    (le_div_iff₀ hdenQ).1 hhi
  have hscale_nonneg : 0 ≤ (10 ^ D : ℚ) := by positivity
  have hloScaled := mul_le_mul_of_nonneg_right hloQ hscale_nonneg
  have hhiScaled := mul_le_mul_of_nonneg_right hhiQ hscale_nonneg
  have hlow' : (n : ℚ) ≤
      (loInt : ℚ) * (10 ^ D : ℚ) / ((2 : ℚ) ^ S) := by
    simpa [Nat.cast_mul, Nat.cast_pow] using hlowCell.1
  have hhigh' :
      (hiInt : ℚ) * (10 ^ D : ℚ) / ((2 : ℚ) ^ S) < (n : ℚ) + 1 := by
    simpa [Nat.cast_mul, Nat.cast_pow] using hhighCell.2
  have hscaledLo :
      (loInt : ℚ) * (10 ^ D : ℚ) / ((2 : ℚ) ^ S) ≤
        (10 ^ D : ℚ) * x := by
    apply (div_le_iff₀ hdenQ).2
    nlinarith [hloScaled]
  have hscaledHi :
      (10 ^ D : ℚ) * x ≤
        (hiInt : ℚ) * (10 ^ D : ℚ) / ((2 : ℚ) ^ S) := by
    apply (le_div_iff₀ hdenQ).2
    nlinarith [hhiScaled]
  exact ⟨le_trans hlow' hscaledLo,
    lt_of_le_of_lt hscaledHi hhigh'⟩

/-- Cell membership passes from the two endpoints to any enclosed value. -/
theorem interval_isolates_nat_cell
    (D : Nat) (lo hi x : ℚ) (n : Nat)
    (hlo : InNatDecimalCell ((10 : ℚ) ^ D) lo n)
    (hhi : InNatDecimalCell ((10 : ℚ) ^ D) hi n)
    (hxlo : lo ≤ x) (hxhi : x ≤ hi) :
    InNatDecimalCell ((10 : ℚ) ^ D) x n := by
  rcases hlo with ⟨hlo1, _⟩
  rcases hhi with ⟨_, hhi2⟩
  have hscale : 0 ≤ (10 : ℚ) ^ D := by positivity
  have hA1 : ((10 : ℚ) ^ D) * lo ≤ ((10 : ℚ) ^ D) * x :=
    mul_le_mul_of_nonneg_left hxlo hscale
  have hA2 : ((10 : ℚ) ^ D) * x ≤ ((10 : ℚ) ^ D) * hi :=
    mul_le_mul_of_nonneg_left hxhi hscale
  exact ⟨le_trans hlo1 hA1, lt_of_le_of_lt hA2 hhi2⟩

end GlaisherKinkelin
