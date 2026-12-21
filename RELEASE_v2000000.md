# Release v2000000 — 2,000,000 certified decimal digits of the Glaisher–Kinkelin constant

Status: **INCOMPLETE audit**. The serialized interval, digits file, metadata,
digest, 109-digit OEIS prefix, and prefix agreement with the retained
1,500,000-digit canonical result pass the standard-library checks. The v7
planner also reproduces the recorded plan metadata, and the digit-pattern
analysis scripts/tests pass. A full independent Arb re-audit has **not** run.
This is an extension of a published computation, **not** a world-record or
priority claim.

- Repository: <https://github.com/fix27/Glaisher-Kinkelin-constant>
- Version / tag: `2000000` / `v2000000`
- Version DOI: [10.5281/zenodo.25486718](https://doi.org/10.5281/zenodo.25486718)
- Concept DOI (all versions): [10.5281/zenodo.25405079](https://doi.org/10.5281/zenodo.25405079)
- Zenodo record: <https://zenodo.org/records/25486718> (archived from GitHub
  release `v2000000`, commit `8eb7b8f`; later commits, including DOI-metadata
  commit `4846589` and digit-pattern analysis commit `6c9a0f0`, are in `main`
  and these release notes but are not in the archived Zenodo snapshot)
- Previous version DOI (1,500,000 digits): [10.5281/zenodo.25405080](https://doi.org/10.5281/zenodo.25405080)
- License: MIT, see `LICENSE`
- Paper: `paper/main-2000000.tex`; compiled PDF `result_gk_2000000.pdf`
- Canonical artifacts: `A_2000000_certified.txt`, `A_2000000_digits.txt`
- Archived run directory: `2000000/` (byte-identical copies of the canonical
  pair and a copy of the v7 producer)
- Retained previous result: `A_1500000_certified.txt`,
  `A_1500000_digits.txt` (1,500,000 digits, release `v1500000`)

## Result

$$
A=\exp\!\left(\frac{\gamma+\ln 2\pi}{12}-\frac{\zeta'(2)}{2\pi^2}\right)
=1.282427129100622636875342568869791727767688927325\ldots
$$

The certificate stores exact dyadic endpoints (scale $S = 6{,}643{,}921$)
such that

$$
\left\lfloor 10^{2000000} A_{\mathrm{lo}}\right\rfloor
=\left\lfloor 10^{2000000} A_{\mathrm{hi}}\right\rfloor
=\left\lfloor 10^{2000000} A\right\rfloor
$$

equals the integer in `A_2000000_digits.txt`. The interval width is
$558{,}083{,}846\cdot2^{-6{,}643{,}921}
=1.725351\ldots\times10^{-2{,}000{,}011}$, about 11 guard digits.

## Parameters of the archived run

| Parameter | Value |
|---|---|
| $D$ | 2,000,000 |
| Version / method | `glaisher_v7`; Borwein-eta-prime / Chebyshev-fast-doubling / Arb-fixed-precision |
| $n$ | 2,612,512 |
| `bits` / `P` / `work_prec` | 6,643,889 / 6,643,918 / 6,644,291 bits |
| Workers / FLINT threads | 12 / 1 |
| Memory budget | 48 GiB |
| Elapsed time | 205,286.531 s (≈57.02 h) |
| `tail_exp2` / `fixed_exp2` / `zeta_error_exp2` | −6,643,891 / −6,643,891 / −6,643,889 |
| `A_lo_exp2` / `A_hi_exp2` | −6,643,921 / −6,643,921 |
| `sha256_digits` | `34375b0564d5abeb597a9cca5a32a7e2f3a5db562e69d0a3c8ff3a1801addc4e` |

## Files and SHA-256 (canonical LF, no BOM)

```text
39b8eff1aae661a913abc0c204f91fd3402bda1d2812d79e2c5f6a26e4fda792  A_2000000_certified.txt
04dc055232e6bbe13e470218f7495269eb7c358687805a1f62a68d642af0b215  A_2000000_digits.txt
787edb50740e67bb9da99db00f2de879ce87b50588b74a0a1b76db1598d1df7b  A_2000000_digit_patterns.md
f4c08a9a696fa7c5e6d1b08193f0e86b31c531f1014d9f2b70c76c5db0f95108  glaisher_kinkelin_v7.py
654befd55f797f447b4a9de2a194d897ee1e67aa05bb5309e8094b09ecb89410  2000000/glaisher_kinkelin_v7.py
23a45c19caf018a53425bcc90af5372acba2b3a4a8c5a050dc3dbbd71ace8c14  scripts/analyze_digits.py
fa67521e2c5c591a17fa36a3d72cde2f08d6a665431ed9d18697f4b4c219545c  verification/test_analysis.py
```

`2000000/A_2000000_certified.txt` and `2000000/A_2000000_digits.txt` are
byte-identical to the corresponding root files (same hashes). The archived
producer copy differs from the current root producer only in two docstring
example lines (the root examples now use the 2,000,000-digit files); executable
code is unchanged. The full 40-entry hash list is in `SHA256SUMS.txt`. A hash
binds a name to bytes only; `verify_certificate.py --sha256-manifest` reports
`MATCH (manifest)` rather than an unconditional proof.

## Digit patterns and sequence cross-checks

`scripts/analyze_digits.py` verifies the certificate/digits pair, then produces
`A_2000000_digit_patterns.md` from the canonical 2,000,000-digit file:

- **A229193** (first occurrence of digits `n = 0..9`, initial `1` counted as
  position 1): `12, 1, 2, 18, 5, 22, 14, 7, 3, 10` — matches the quoted OEIS
  terms.
- **A225763** (Earls sequence): the first five terms match `7, 14, 2264,
  1179, 411556`; the report adds `n=6 -> 1551346` (first `666666` in the
  fractional digits). No occurrence was found for `n = 7..20` in the
  certified 2,000,000-digit prefix.
- **Forbidden strings**: `0123456789` and `9876543210` each have 0
  occurrences in all 2,000,000 fractional digits (also 0 in the first
  500,000).
- **Last new n-digit strings**: complete coverage of all `10^n` strings for
  `n = 1..5` ends at positions 22, 495, 8268, 100426, 1098342 (initial `1` at
  position 1), with last new strings `5`, `98`, `478`, `9192`, `11862`.
  **Correction to a quoted value:** the 3-digit string `478` first occurs at
  positions 8266–8268 and ends at **8268**, not 7233 (at 7233 the string ends
  `480` and starts `058`). For `n = 6`, coverage is incomplete in the prefix:
  864,368 of 1,000,000 strings seen.
- **A118420** (prime prefixes): all ten tested lengths `7, 10, 18, 64, 71,
  527, 1992, 5644, 8813, 19692` gave positive results. Primality is proved
  with `fmpz.is_prime` for `L <= 527`; `1992, 5644, 8813, 19692` are
  Baillie–PSW probable primes, **not** claimed as proved. An exhaustive BPSW
  scan `L = 1..1992` found no other prime prefixes (only `7, 10, 18, 64, 71,
  527, 1992`); BPSW is not a primality proof.
- **Digit frequencies** in `A_2000000_digit_counts.md` and the `10^1..10^6`
  columns of the patterns report were cross-checked independently for all
  cells, chi-square and p-values, maximum deviation and 2M entropy
  (`3.321924069775...` vs `log2 10 = 3.321928094887...`).

All pattern results are finite-prefix consistency checks: they confirm
occurrences found and report absences within the 2,000,000 digits, but do not
prove absence beyond that prefix. Normality of $A$ in base 10 remains open.

## Verification status

| Check | Status |
|---|---|
| strict ASCII/LF format and metadata consistency | PASS |
| dyadic floor identity and interval width (`verify_certificate.py`) | PASS |
| internal `sha256_digits` | PASS |
| OEIS A074962 prefix (109 digits) | PASS |
| first 1,500,000 digits match `A_1500000_digits.txt` | PASS |
| v7 `make_plan(2_000_000)` reproduces recorded plan metadata; `tail_exponent(n−1)` below target | PASS |
| canonical copies in `2000000/` byte-identical to root | PASS |
| `SHA256SUMS.txt` manifest (40 entries, including new analysis files) | PASS |
| `python verification/test_certificate.py` (18 tests; 16 pass, 2 historical skipped) | PASS |
| `python verification/test_analysis.py` (10 tests) | PASS |
| `python -m unittest discover -s verification -p "test_*.py"` (28 tests; 26 pass, 2 skipped) | PASS |
| `A_2000000_digit_patterns.md` reproduced by `scripts/analyze_digits.py`; pattern and digit-count-crossing tests | PASS |
| `glaisher_kinkelin_v7.py --self-test` | PASS (Python 3.15.2, python-flint 0.9.0) |
| full independent Arb re-audit of the 2,000,000-digit run | **NOT_RUN** |
| full v7 production recomputation of 2,000,000 digits | **NOT_RUN** |
| Lean concrete 2,000,000-digit certificate check | **NOT_RUN** (package compiled 19.12.2026 in Lean v4.36.0 / Mathlib v4.36.0; analytic tail estimate is an explicit hypothesis and the concrete certificate is not checked by the Lean kernel) |
| Zenodo DOI | **10.5281/zenodo.25486718** (version), **10.5281/zenodo.25405079** (concept); record 25486718 published 2026-12-21 |

The plan cross-check confirms that the recorded `bits`, `P`, `n`,
`work_prec`, `tail_exp2` and `fixed_exp2` agree with the v7 planner and that
the recorded term count is minimal for the target tail exponent. It does not
recompute the interval or prove $A_{\mathrm{lo}}\le A\le A_{\mathrm{hi}}$.
Normality of $A$ in base 10 remains open; digit statistics and digit-pattern
findings are descriptive consistency checks only.

## Reproduce

```bash
python verification/verify_certificate.py \
    --cert A_2000000_certified.txt \
    --digits-file A_2000000_digits.txt \
    --sha256-manifest SHA256SUMS.txt
python -m unittest discover -s verification -p "test_*.py"
python scripts/analyze_digits.py \
    --cert A_2000000_certified.txt \
    --digits-file A_2000000_digits.txt \
    --sha256-manifest SHA256SUMS.txt \
    --prime-scan-to 1992 \
    --out A_2000000_digit_patterns.md
python scripts/make_preview.py \
    --cert A_2000000_certified.txt \
    --digits-file A_2000000_digits.txt \
    --out A_2000000_preview.txt --count 1000
python glaisher_kinkelin_v7.py --self-test
```

Full production in v7 (not run for this release; expensive):

```bash
python glaisher_kinkelin_v7.py 2000000 --out-prefix A_2000000
```

See `README.md`, `PROOF.md`, `verification/README.md`, `CHANGELOG.md`,
`A_2000000_digit_counts.md`, `A_2000000_digit_patterns.md`, and
`paper/main-2000000.tex` for details.
