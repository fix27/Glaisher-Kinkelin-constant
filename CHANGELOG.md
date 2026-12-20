# Changelog

All notable changes to the certified Glaisher–Kinkelin results are recorded
in this file. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/); the project uses
numeric release versions matching the certified digit count
(tag `v1500000`).

## [Unreleased]

### Added

- `lean/GlaisherKinkelinCore.lean`: Lean 4.36 specification of the
  Glaisher–Kinkelin constant, Borwein coefficients `u_k`/`d_n`/`w_m`,
  analytic error budgets, proved local and summed fixed-point bounds, and
  the main decimal certification theorem
  `certification_implies_correct_digits`.
- `lean/GlaisherKinkelin.lean`: umbrella module and real-valued bridge
  `certified_digits_sound` from exact dyadic certificate floors to the
  certification theorem.
- Zenodo archival DOI for release `v1500000-zenodo` (commit `d7626e0`):
  version DOI [10.5281/zenodo.25405080](https://doi.org/10.5281/zenodo.25405080),
  concept DOI [10.5281/zenodo.25405079](https://doi.org/10.5281/zenodo.25405079),
  record <https://zenodo.org/records/25405080>. `CITATION.cff`,
  `.zenodo.json`, `README.md`, and `RELEASE_v1500000.md` updated.

### Changed

- `lean/lakefile.toml` now builds the `GlaisherKinkelin` library with the
  new modules; `lean/lake-manifest.json` records the fetched Mathlib
  `v4.36.0` dependency graph.
- `lean/README.md`, `lean/OPEN_ITEMS.md`, root `README.md`, and `PROOF.md`
  document the successful Lean 4.36 / Mathlib 4.36 build and the remaining
  unformalized analytic obligations.
- `SHA256SUMS.txt` refreshed for the changed documentation and Lake files,
  and now also lists the new Lean modules.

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
