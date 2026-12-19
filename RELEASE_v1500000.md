# Release v1500000 — 1,500,000 certified decimal digits of the Glaisher–Kinkelin constant

Status: **release candidate / INCOMPLETE**. The serialized interval, digits
file, metadata, digest, 109-digit OEIS prefix, and prefix agreement with the
earlier 1,100,000-digit result pass the standard-library checks. A full
independent Arb re-audit has **not** run. This is an extension of a published
computation, **not** a world-record or priority claim.

- Repository: <https://github.com/fix27/Glaisher-Kinkelin-constant>
- Version / tag: `1500000` / `v1500000`
- Version DOI: [10.5281/zenodo.25405080](https://doi.org/10.5281/zenodo.25405080)
- Concept DOI (all versions): [10.5281/zenodo.25405079](https://doi.org/10.5281/zenodo.25405079)
- Zenodo record: <https://zenodo.org/records/25405080> (archived from GitHub release `v1500000-zenodo`, commit `d7626e0`; later Lean commits are not in this snapshot)
- License: MIT, see `LICENSE`
- Paper: `paper/main-1500000.tex`; compiled PDF `result_gk_1500000.pdf`
- Canonical artifacts: `A_1500000_certified.txt`, `A_1500000_digits.txt`
- Legacy provenance: `1500000/A_1500000.txt`,
  `1500000/Glaisher-Kinkelin_v6.py`

## Result

$$
A=\exp\!\left(\frac{\gamma+\ln 2\pi}{12}-\frac{\zeta'(2)}{2\pi^2}\right)
=1.282427129100622636875342568869791727767688927325\ldots
$$

The certificate stores exact dyadic endpoints (scale $S = 4{,}982{,}958$)
such that

$$
\left\lfloor 10^{1500000} A_{\mathrm{lo}}\right\rfloor
=\left\lfloor 10^{1500000} A_{\mathrm{hi}}\right\rfloor
=\left\lfloor 10^{1500000} A\right\rfloor
$$

equals the integer in `A_1500000_digits.txt`. The interval width is
$1{,}116{,}167{,}692\cdot2^{-4{,}982{,}958}
=1.669535\ldots\times10^{-1{,}500{,}011}$, about 11 guard digits.

## Parameters of the archived run

| Parameter | Value |
|---|---|
| $D$ | 1,500,000 |
| Version / method | `glaisher_v6`; Borwein-eta-prime / Chebyshev-fast-doubling / Arb-fixed-precision |
| $n$ | 1,959,388 |
| `bits` / `P` / `work_prec` | 4,982,925 / 4,982,953 / 4,983,265 bits |
| Workers / FLINT threads | 12 / 1 |
| Memory budget | 40 GiB |
| Elapsed time | 106,937.504 s (≈29.70 h) |
| `tail_exp2` / `fixed_exp2` / `zeta_error_exp2` | −4,982,927 / −4,982,927 / −4,982,925 |
| `A_lo_exp2` / `A_hi_exp2` | −4,982,958 / −4,982,958 |
| `sha256_digits` | `c3c4012837ea049302cbc6491f35c49ec97778bae03918c153534c4d1f6e83ef` |

## Files and SHA-256 (canonical LF, no BOM)

```text
80e4e87734f9b3c837e8044c200c2dbf7c10f46be383aefe956237e6791332d4  A_1500000_certified.txt
4c3df3f2f8aef3f9342c4c99640d5c58f1482658f732844fb9106df8748ec992  A_1500000_digits.txt
30a81f5e3ca4d388a984d6c2bf4326b9991605210064df3dc10ec55071284241  1500000/A_1500000.txt
67332cbd2e8bf0a4a6dfa9c53705ac6d5f2c0a6492b43f6b164851232dc0bc63  1500000/Glaisher-Kinkelin_v6.py
```

The full hash list is in `SHA256SUMS.txt`. A hash binds a name to bytes only;
`verify_certificate.py --sha256-manifest` reports `MATCH (manifest)` rather
than an unconditional proof.

## Verification status

| Check | Status |
|---|---|
| strict ASCII/LF format and metadata consistency | PASS |
| dyadic floor identity and interval width (`verify_certificate.py`) | PASS |
| internal `sha256_digits` | PASS |
| OEIS A074962 prefix (109 digits) | PASS |
| first 1,100,000 digits match `A_1100000_digits.txt` | PASS |
| legacy split reproduces canonical 1,500,000-digit files byte-for-byte | PASS |
| `verification/test_certificate.py` (16 tests) | PASS |
| `glaisher_kinkelin_v7.py --self-test` | PASS (Python 3.15.2, python-flint 0.9.0) |
| full independent Arb re-audit of the 1,500,000-digit run | **NOT_RUN** |
| full v7 production recomputation of 1,500,000 digits | **NOT_RUN** |
| Lean package compilation / 1,500,000-digit concrete formalization | **NOT_RUN** (package targets the earlier 1,100,000-digit certificate) |
| Zenodo DOI | **10.5281/zenodo.25405080** (version), **10.5281/zenodo.25405079** (concept); record published 2026-12-19 |

Normality of $A$ in base 10 remains open; digit statistics are descriptive
consistency checks only.

## Reproduce

```bash
python verification/verify_certificate.py \
    --cert A_1500000_certified.txt \
    --digits-file A_1500000_digits.txt \
    --sha256-manifest SHA256SUMS.txt
python verification/test_certificate.py
python scripts/split_v6_output.py \
    --input 1500000/A_1500000.txt --prefix A_1500000 --out-dir .
python scripts/make_preview.py \
    --cert A_1500000_certified.txt \
    --digits-file A_1500000_digits.txt \
    --out A_1500000_preview.txt --count 1000
python glaisher_kinkelin_v7.py --self-test
```

Full production in v7 (not run for this release):

```bash
python glaisher_kinkelin_v7.py 1500000 --out-prefix A_1500000
```

See `README.md`, `PROOF.md`, `verification/README.md`, `CHANGELOG.md`, and
`paper/main-1500000.tex` for details.
