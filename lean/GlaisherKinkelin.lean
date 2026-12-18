/-
Umbrella module and the real-valued bridge between the dyadic certificate
format checked by `verification/certificate.py` and the certification theorem
in `GlaisherKinkelinCore.lean`.
-/

import GlaisherKinkelinCore
import GlaisherDecimalCell

noncomputable section

open Real
open scoped BigOperators

namespace GlaisherKinkelin

/-- Exact floor of `N / d` for positive `d`, expressed using the natural
division `N / d`. -/
lemma floor_nat_div_eq (N d n : ℕ) (hd : 0 < d) (hn : n = N / d) :
    ⌊(N : ℝ) / (d : ℝ)⌋ = (n : ℤ) := by
  have hmod : N % d < d := Nat.mod_lt N hd
  have hdecomp : N % d + d * n = N := by
    rw [hn]
    exact Nat.mod_add_div N d
  have hmodR : (0 : ℝ) ≤ ((N % d : ℕ) : ℝ) := by positivity
  have hmodLt : ((N % d : ℕ) : ℝ) < (d : ℝ) := by exact_mod_cast hmod
  have hdR : (0 : ℝ) < (d : ℝ) := by exact_mod_cast hd
  have hdecompR : ((N % d : ℕ) : ℝ) + (d : ℝ) * (n : ℝ) = (N : ℝ) := by
    exact_mod_cast hdecomp
  apply Int.floor_eq_iff.mpr
  constructor
  · rw [le_div_iff₀ hdR]
    push_cast
    nlinarith
  · rw [div_lt_iff₀ hdR]
    push_cast
    nlinarith

/-- The scaled dyadic floor check performed by the Python verifier:
if `n = loInt·10^D / 2^S = hiInt·10^D / 2^S` and `loInt ≤ hiInt`, then
the two real endpoints `loInt/2^S` and `hiInt/2^S` certify `D` digits. -/
theorem dyadic_certificate_certifies_digits
    (S D loInt hiInt n : ℕ)
    (hle : loInt ≤ hiInt)
    (hfloor_lo : n = (loInt * 10 ^ D) / (2 ^ S))
    (hfloor_hi : n = (hiInt * 10 ^ D) / (2 ^ S)) :
    certifies_digits
      ((loInt : ℝ) / (2 : ℝ) ^ S) ((hiInt : ℝ) / (2 : ℝ) ^ S) D := by
  have hden : (0 : ℕ) < 2 ^ S := by positivity
  have hscale : (0 : ℝ) < (2 : ℝ) ^ S := by positivity
  have hleR : ((loInt : ℝ) / (2 : ℝ) ^ S) ≤ ((hiInt : ℝ) / (2 : ℝ) ^ S) := by
    exact div_le_div_of_nonneg_right (by exact_mod_cast hle) (le_of_lt hscale)
  constructor
  · exact hleR
  · have hloScaled :
        ⌊((loInt : ℝ) / (2 : ℝ) ^ S) * (10 : ℝ) ^ D⌋ = (n : ℤ) := by
      have h := floor_nat_div_eq (loInt * 10 ^ D) (2 ^ S) n hden hfloor_lo
      have hEq : ((loInt * 10 ^ D : ℕ) : ℝ) / ((2 ^ S : ℕ) : ℝ) =
          ((loInt : ℝ) / (2 : ℝ) ^ S) * (10 : ℝ) ^ D := by
        push_cast
        ring
      rwa [hEq] at h
    have hhiScaled :
        ⌊((hiInt : ℝ) / (2 : ℝ) ^ S) * (10 : ℝ) ^ D⌋ = (n : ℤ) := by
      have h := floor_nat_div_eq (hiInt * 10 ^ D) (2 ^ S) n hden hfloor_hi
      have hEq : ((hiInt * 10 ^ D : ℕ) : ℝ) / ((2 ^ S : ℕ) : ℝ) =
          ((hiInt : ℝ) / (2 : ℝ) ^ S) * (10 : ℝ) ^ D := by
        push_cast
        ring
      rwa [hEq] at h
    rw [hloScaled, hhiScaled]

/-- End-to-end certificate theorem: if the exact rational endpoint theorem is
instantiated with the integers stored in a `glaisher_certificate_v1` file and
if the true constant is enclosed by those endpoints, then the digits returned
by `floor(10^D · A_lo) = floor(10^D · A_hi)` are the true first `D` digits. -/
theorem certified_digits_sound
    (S D loInt hiInt n : ℕ) (A : ℝ)
    (hle : loInt ≤ hiInt)
    (hfloor_lo : n = (loInt * 10 ^ D) / (2 ^ S))
    (hfloor_hi : n = (hiInt * 10 ^ D) / (2 ^ S))
    (hA_lo : (loInt : ℝ) / (2 : ℝ) ^ S ≤ A)
    (hA_hi : A ≤ (hiInt : ℝ) / (2 : ℝ) ^ S) :
    ⌊A * (10 : ℝ) ^ D⌋ = (n : ℤ) := by
  have hcert := dyadic_certificate_certifies_digits S D loInt hiInt n hle
    hfloor_lo hfloor_hi
  have hfloor := certification_implies_correct_digits
    ((loInt : ℝ) / (2 : ℝ) ^ S) ((hiInt : ℝ) / (2 : ℝ) ^ S) A D
    hA_lo hA_hi hcert
  have hloScaled :
      ⌊((loInt : ℝ) / (2 : ℝ) ^ S) * (10 : ℝ) ^ D⌋ = (n : ℤ) := by
    have hden : (0 : ℕ) < 2 ^ S := by positivity
    have h := floor_nat_div_eq (loInt * 10 ^ D) (2 ^ S) n hden hfloor_lo
    have hEq : ((loInt * 10 ^ D : ℕ) : ℝ) / ((2 ^ S : ℕ) : ℝ) =
        ((loInt : ℝ) / (2 : ℝ) ^ S) * (10 : ℝ) ^ D := by
      push_cast
      ring
    rwa [hEq] at h
  rw [hfloor, hloScaled]

end GlaisherKinkelin
