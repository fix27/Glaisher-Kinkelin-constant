# Changelog

All notable changes to the certified Glaisher–Kinkelin results are recorded
in this file. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/); the project uses
numeric release versions matching the certified digit count
(tags `v1500000` and `v2000000`).

## [Unreleased]

### Added

- `scripts/analyze_digits.py`: reproducible analysis of the certified digits
  file covering A229193 (first occurrences), A225763 (Earls sequence, with
  new term `n=6 -> 1551346`, extending the 5 OEIS b-file terms), A118420
  (prime-prefix lengths), the forbidden strings `0123456789` and
  `9876543210`, the last new `n`-digit strings, and prefix digit frequencies.
  It verifies the certificate/digits pair, accepts `--sha256-manifest`, has a
  `--no-primes` stdlib-only mode, and can run a bounded exhaustive BPSW scan
  for A118420.
- `A_2000000_digit_patterns.md`: report generated from the canonical
  2,000,000-digit file. It records:
  - A229193 matches `12, 1, 2, 18, 5, 22, 14, 7, 3, 10`;
  - `0123456789` and `9876543210` have 0 occurrences in all 2,000,000
    fractional digits;
  - complete coverage of all `n`-digit strings for `n = 1..5` ends at
    positions 22, 495, 8268, 100426, 1098342 (with initial `1` counted as
    position 1); the last new strings are `5`, `98`, `478`, `9192`, `11862`;
  - **correction to the quoted claim:** the last new 3-digit string `478`
    first occurs at positions 8266–8268 and ends at **8268**, not 7233 (at
    position 7233 the digits end `480` and start `058`). The other quoted
    pairs (22/`5`, 495/`98`, 100426/`9192`) match;
  - A118420: all ten lengths `7, 10, 18, 64, 71, 527, 1992, 5644, 8813,
    19692` gave positive results; primality is proved with
    `fmpz.is_prime` for `L <= 527`, while `1992, 5644, 8813, 19692` are
    Baillie-PSW probable primes (not claimed as proved). An exhaustive BPSW
    scan for `L = 1..1992` found no other prime prefixes.
- `verification/test_analysis.py`: 10 tests for the analysis helpers and the
  canonical results, including independent checks of every count column in
  `A_2000000_digit_counts.md` (`10^1..10^6`, 1,500,000, 2,000,000), its
  chi-square/p values, and the A118420 scan to 1992.

### Changed

- Clarified the `KNOWN_PREFIX` comment in `verification/certificate.py`
  (109 digits after the decimal point, matching the stored prefix and the
  verifier output).
- Updated the example/docstring commands in `glaisher_kinkelin_v7.py` and
  `verification/verify_certificate.py` from the 1,500,000-digit release to the
  current 2,000,000-digit canonical files.
- `README.md` and `verification/README.md` now document the new analysis
  script/report and the 10 analysis tests; the combined test discovery has
  28 tests (26 pass, 2 historical 1.1M tests skipped).
- `A_2000000_digit_patterns.md` (and `scripts/analyze_digits.py` default)
  reports digit frequencies for the first `10^n` fractional digits with
  `n = 1..6` (including `10^6`), not only `n = 1..5`; tests cover the added
  `10^6` column.
- `SHA256SUMS.txt` refreshed for the new files and the modified
  documentation/code.
- `RELEASE_v2000000.md` and the GitHub release notes for `v2000000` updated
  in place to cover `A_2000000_digit_patterns.md`, `scripts/analyze_digits.py`,
  `verification/test_analysis.py`, the current 40-entry manifest and progress
  table, the corrected root `glaisher_kinkelin_v7.py` hash
  (`f4c08a9a...`, docstring examples only), and the 28-test combined suite.
  The tag `v2000000` and Zenodo snapshot remain at `8eb7b8f`; post-archive
  commits are available on `main` and described in the release notes.
- `paper/main-2000000.tex` and `result_gk_2000000.pdf` briefly document the
  digit-pattern/sequence findings, the 28-test suite and the post-archive
  status; root producer hash and test counts were refreshed.

### Verification

- `python -m unittest discover -s verification -p "test_*.py"`: 28 tests,
  26 pass, 2 skipped (missing historical 1.1M root files only).
- `python verification/test_certificate.py`: 18 tests, 16 pass, 2 skipped;
  `python verification/test_analysis.py`: 10 tests, all pass.
- `python glaisher_kinkelin_v7.py --self-test`: passes (Python 3.14.6,
  `python-flint` 0.9.0).
- `python verification/verify_certificate.py --cert A_2000000_certified.txt
  --digits-file A_2000000_digits.txt --sha256-manifest SHA256SUMS.txt`:
  serialized interval/files/109-digit OEIS prefix and manifest hashes pass
  (exit 0); independent full Arb re-audit remains **NOT_RUN**, so the overall
  audit status remains **INCOMPLETE**, not `PASS`.
- Independent recomputation verified every cell of
  `A_2000000_digit_counts.md` (counts, chi-square, p-values, maximum
  deviation, 2M entropy `3.321924069775...` vs `log2 10`); no discrepancies
  found in that table.
- `python scripts/analyze_digits.py --cert A_2000000_certified.txt
  --digits-file A_2000000_digits.txt --sha256-manifest SHA256SUMS.txt
  --prime-scan-to 1992` reproduces the committed patterns report; the
  GitHub release body is refreshed with `gh release edit v2000000
  --notes-file RELEASE_v2000000.md` (no new release or tag).

## [2000000] - 2026-12-21

### Added

- Canonical `glaisher_certificate_v1` artifacts in the repository root for
  the 2,000,000-digit result:
  - `A_2000000_certified.txt` (3,322,502 bytes; SHA-256
    `39b8eff1aae661a913abc0c204f91fd3402bda1d2812d79e2c5f6a26e4fda792`),
  - `A_2000000_digits.txt` (`1.` + 2,000,000 digits + LF, 2,000,003 bytes;
    SHA-256
    `04dc055232e6bbe13e470218f7495269eb7c358687805a1f62a68d642af0b215`).
  Both were written directly by `glaisher_v7` in archived run `2000000/`
  (12 processes, one FLINT thread per process, 48 GiB memory budget,
  205,286.531 s; `n = 2,612,512`, `bits = 6,643,889`, `P = 6,643,918`,
  `work_prec = 6,644,291`, `S = 6,643,921`). The copies in `2000000/` are
  byte-identical to the root files.
- `A_2000000_preview.txt`: first and last 1000 digits with metadata and
  hashes.
- `A_2000000_digit_counts.md`: exact digit frequencies in prefixes up to
  2,000,000 digits, descriptive chi-square statistics, entropy, and
  provenance, including the retained 1,500,000-digit prefix columns.
- `paper/main-2000000.tex` and the compiled `result_gk_2000000.pdf`
  (pdfLaTeX/MiKTeX): method, error budget, certificate checks, plan
  cross-check, hashes, digit statistics, reproducibility, and audit limits.
- `RELEASE_v2000000.md`: release notes and verification table.
- Lean modules `lean/GlaisherKinkelinCore.lean`,
  `lean/GlaisherKinkelin.lean`, `lean/GlaisherDecimalCell.lean`: Lean 4.36
  specification, proved fixed-point bounds, certification theorem, and
  real-valued dyadic bridge (added 2026-12-19; compiled in Lean v4.36.0 /
  Mathlib v4.36.0).
- Zenodo archival DOI for the previous release `v1500000-zenodo` (commit
  `d7626e0`): version DOI
  [10.5281/zenodo.25405080](https://doi.org/10.5281/zenodo.25405080), concept
  DOI [10.5281/zenodo.25405079](https://doi.org/10.5281/zenodo.25405079),
  record <https://zenodo.org/records/25405080> (added 2026-12-19).

### Changed

- `README.md`, `PROOF.md`, `verification/README.md`,
  `CITATION.cff`, and `.zenodo.json` now document the 2,000,000-digit
  result, its parameters and limits, while retaining the previous
  1,500,000-digit canonical artifacts and release notes.
- `verification/test_certificate.py` now has 18 tests (16 pass, 2 historical
  tests skipped because the root 1,100,000-digit files were removed). Added
  checks for the canonical 2,000,000-digit pair and for its first 1,500,000
  digits matching `A_1500000_digits.txt`.
- `lean/lakefile.toml` builds the `GlaisherKinkelin` library with the new
  modules; `lean/lake-manifest.json` records the fetched Mathlib `v4.36.0`
  dependency graph. `lean/README.md`, `lean/OPEN_ITEMS.md`, root `README.md`,
  and `PROOF.md` document the successful Lean 4.36 / Mathlib 4.36 build and
  the remaining unformalized analytic obligations.
- `.gitattributes` and `.gitignore` comments now mention the `2000000/`
  archived run directory and its canonical artifacts.
- `SHA256SUMS.txt` refreshed for the new canonical artifacts, preview, digit
  counts, paper, release notes, changed documentation, scripts, verification
  code, configuration, and Lean files.

### Verification

- Serialized interval, digits file, metadata consistency, internal
  `sha256_digits`, 109-digit OEIS A074962 prefix, and the first 1,500,000
  digits matching the retained canonical `A_1500000_digits.txt`: **PASS**.
- Interval width: `1.725351 × 10^-2000011` (11 guard digits); scale
  `S = 6,643,921`; `W = 558,083,846`; required bits `6,643,889`; fixed-point
  scale `P = 6,643,918`; working precision `6,644,291`; `n = 2,612,512`;
  12 processes / 1 FLINT thread; 48 GiB budget; elapsed `205,286.531 s`
  (≈57.02 h).
- v7 planner cross-check: `make_plan(2_000_000)` reproduces the recorded
  `bits`, `P`, `n`, `work_prec`, `tail_exp2` and `fixed_exp2`, and
  `tail_exponent(n−1)` is below the target; metadata consistency only, not
  an interval recomputation: **PASS**.
- `python verification/test_certificate.py`: 18 tests, 16 pass, 2 skipped.
- `python glaisher_kinkelin_v7.py --self-test`: passes (Python 3.15.2,
  `python-flint` 0.9.0).
- `python -m py_compile` on `glaisher_kinkelin_v7.py` and the verification
  and script files: passes.
- Independent full Arb re-audit of the 2,000,000-digit run: **NOT_RUN**.
- Full production recomputation of 2,000,000 digits in v7: **NOT_RUN**
  (the recorded run is the source of the result).
- Concrete 2,000,000-digit check by Lean: **NOT_RUN** (package compiled
  2026-12-19 in Lean v4.36.0 / Mathlib v4.36.0; analytic tail estimate is an
  explicit hypothesis and the concrete certificate is not checked).
- Overall release status: **INCOMPLETE**, not `PASS`.
- Zenodo DOI: **10.5281/zenodo.25486718** (version, record 25486718,
  archived from GitHub release `v2000000` at commit `8eb7b8f`); concept
  `10.5281/zenodo.25405079`; previous version `10.5281/zenodo.25405080`.
- Post-archival metadata update: `CITATION.cff`, `.zenodo.json`,
  `README.md`, `RELEASE_v2000000.md`, `paper/main-2000000.tex`,
  `result_gk_2000000.pdf` and `SHA256SUMS.txt` record the assigned version
  DOI; this later commit is not part of the archived snapshot.

## [1500000] - 2026-12-18

### Added

- Canonical `glaisher_certificate_v1` artifacts in the repository root:
  - `A_1500000_certified.txt` (2,492,020 bytes; SHA-256
    `80e4e87734f9b3c837e8044c200c2dbf7c10f46be383aefe956237e6791332d4`),
  - `A_1500000_digits.txt` (`1.` + 1,500,000 digits + LF, 1,500,003 bytes;
    SHA-256
    `4c3df3f2f8aef3f9342c4c99640d5c58f1482658f732844fb9106df8748ec992`).
  Both were split without changing the digits from the archived combined
  `glaisher_v6` output `1500000/A_1500000.txt` (SHA-256
  `30a81f5e3ca4d388a984d6c2bf4326b9991605210064df3dc10ec55071284241`).
- `scripts/split_v6_output.py`: testable converter from the combined
  `glaisher_v6` format to canonical `_certified.txt` + `_digits.txt`, with
  strict ASCII/LF, digest and verifier checks before writing.
- `scripts/make_preview.py` and `A_1500000_preview.txt`: first and last 1000
  digits with metadata and hashes.
- `A_1500000_digit_counts.md`: exact digit frequencies in prefixes up to
  1,500,000 digits, descriptive χ² statistics, entropy, and provenance.
- `paper/main-1500000.tex` and the compiled `result_gk_1500000.pdf`
  (5 pages, pdfLaTeX/MiKTeX): method, error budget, certificate checks,
  hashes, digit statistics, reproducibility, and audit limits.
- `RELEASE_v1500000.md`: release notes and verification table.
- `CHANGELOG.md`: this file.

### Changed

- `README.md` now documents the 1,500,000-digit result, canonical files,
  converter, preview, paper, and current test/self-test results; the
  1,100,000-digit result remains as the previous artifact.
- `verification/README.md` documents verification of the 1,500,000-digit
  pair, the converter, preview generator, and the limits of the check.
- `verification/test_certificate.py` now has 16 tests, adding checks for the
  1,500,000-digit canonical values, prefix agreement with the 1,100,000-digit
  file, byte-identical split of the legacy combined output, converter
  success/failure cases, and preview generation.
- `.zenodo.json` and `CITATION.cff` now describe the 1,500,000-digit release;
  the archival DOI was added afterwards (see `[Unreleased]`).
- `PROOF.md` now names both archived `glaisher_v6` runs (`1100000v2/` and
  `1500000/`).
- `lean/README.md`, `lean/OPEN_ITEMS.md`, and
  `lean/GlaisherDecimalCell.lean` now state explicitly that the package was
  not compiled for this release, targets the earlier 1,100,000-digit
  certificate (`S = 3,654,186`), and does not cover the 1,500,000-digit
  certificate (`S = 4,982,958`).
- `glaisher_kinkelin_v7.py` docstring examples now use 1,500,000 digits;
  the mathematics is unchanged from v6.
- `SHA256SUMS.txt` regenerated last over the canonical artifacts, scripts,
  paper source/PDF, and documentation.

### Verification

- Serialized interval, digits file, metadata consistency, internal
  `sha256_digits`, 109-digit OEIS A074962 prefix, and the first 1,100,000
  digits matching the earlier canonical file: **PASS**.
- Interval width: `1.669535 × 10^-1500011` (11 guard digits); scale
  `S = 4,982,958`; minimal required bits `4,982,925`; working precision
  `4,983,265`; `n = 1,959,388`; 12 processes; 40 GiB budget; elapsed
  `106,937.504 s`.
- `python verification/test_certificate.py`: 16 tests pass.
- `python glaisher_kinkelin_v7.py --self-test`: passes (Python 3.15.2,
  `python-flint` 0.9.0).
- `python -m py_compile` on `glaisher_kinkelin_v7.py`,
  `1500000/Glaisher-Kinkelin_v6.py`, and the new scripts: passes.
- Independent full Arb re-audit of the 1,500,000-digit run: **NOT_RUN**.
- Full production recomputation of 1,500,000 digits in v7: **NOT_RUN**
  (the archived v6 run is the source of the result).
- Lean package compilation and concrete 1,500,000-digit formalization:
  **NOT_RUN** (targets the earlier 1,100,000-digit certificate).
- Overall release status: **INCOMPLETE**, not `PASS`.
- Archival DOI: **10.5281/zenodo.25405080** (version), **10.5281/zenodo.25405079**
  (concept); assigned on 2026-12-19 via GitHub release `v1500000-zenodo`.

## Earlier results

- `[1100000]` — 1,100,000-digit canonical certificate
  (`A_1100000_certified.txt`, `A_1100000_digits.txt`, `S = 3,654,186`),
  archived `glaisher_v6` runs in `1100000/` and `1100000v2/`, digit counts,
  Lean skeleton, and initial verifier/test suite.
