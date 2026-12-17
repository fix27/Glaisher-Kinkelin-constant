#!/usr/bin/env python3
"""Pure-standard-library verification core for Glaisher-Kinkelin certificates.

Canonical certificate format (`glaisher_certificate_v1`)::

    # format=glaisher_certificate_v1
    # digits_after_decimal=<D>
    # version=<producer version>
    # method=<method identifier>
    # bits=<required precision of zeta'(2), in bits>
    # P=<fixed-point scale, in bits>
    # n=<Borwein series terms>
    # work_prec=<working Arb precision, in bits>
    # workers=<processes>
    # flint_threads_per_process=<threads>
    # memory_budget_gib=<float>
    # elapsed_seconds=<float>
    # A_lo_man16=<lower endpoint mantissa, lowercase hex>
    # A_lo_exp2=<lower endpoint binary exponent>
    # A_hi_man16=<upper endpoint mantissa, lowercase hex>
    # A_hi_exp2=<upper endpoint binary exponent>
    # tail_exp2=-<tail exponent>
    # fixed_exp2=-<fixed-point exponent>
    # zeta_error_exp2=-<zeta error exponent>
    # sha256_digits=<sha256 of "1." + fractional digits>

The interval endpoints are the exact dyadic rationals

    A_lo = A_lo_man16 * 2**A_lo_exp2,
    A_hi = A_hi_man16 * 2**A_hi_exp2.

The digits file contains exactly one line, ``1.<D digits>\\n``, in ASCII with
LF line endings.  All checks below use only the Python standard library and
exact integer arithmetic:

  * the files are plain ASCII with LF endings, no BOM and no CR;
  * the certificate schema, version metadata and error budget are internally
    consistent;
  * 0 < A_lo < A_hi;
  * floor(10**D * A_lo) == floor(10**D * A_hi);
  * that common integer equals the digits file and equals floor(10**D * A);
  * the interval lies in one decimal cell:
    (A_hi - A_lo) * 10**D < 1;
  * sha256("1." + digits) equals the certificate's `sha256_digits`;
  * the available prefix agrees with OEIS A074962.

Scope and limitation: these checks establish consistency between the stored
interval, the stored digits and the stored digest.  They do **not** verify that
A_lo <= A <= A_hi; that enclosure is the output of the producing Arb run and
of the mathematical proof in PROOF.md.  A passing check is therefore not an
independent Arb audit, and hashes without an external trusted reference are
reported as computed/unverified rather than as a proof of provenance.
"""

from __future__ import annotations

import hashlib
import math
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any

# Python 3.11+ limits decimal int<->str conversions to 4300 digits by default.
# This verifier deliberately handles D-digit integers; it never parses
# untrusted non-ASCII text, and all files are size-checked by the caller.
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

SCHEMA = "glaisher_certificate_v1"

# Exact upper bound log2(10) < 3.321928094887363 = LOG2_10_NUM / 10**15.
LOG2_10_NUM = 3_321_928_094_887_363
LOG2_10_DEN = 10**15
DIGIT_GUARD_BITS = 32

# First 110 digits after the decimal point of A (OEIS A074962).
KNOWN_PREFIX = (
    "2824271291006226368753425688697917277676889273250011920637400217"
    "404063088588264611297364919582023743942064612"
)

INT_KEYS = (
    "digits_after_decimal",
    "bits",
    "P",
    "n",
    "work_prec",
    "workers",
    "flint_threads_per_process",
    "A_lo_exp2",
    "A_hi_exp2",
    "tail_exp2",
    "fixed_exp2",
    "zeta_error_exp2",
)
STR_KEYS = ("format", "version", "method", "A_lo_man16", "A_hi_man16", "sha256_digits")
FLOAT_KEYS = ("memory_budget_gib", "elapsed_seconds")
REQUIRED_KEYS = frozenset(INT_KEYS + STR_KEYS + FLOAT_KEYS)

_LINE_RE = re.compile(r"^# ([A-Za-z0-9_]+)=(.*)$")
_HEX_RE = re.compile(r"^[0-9a-f]+$")
_SHA_RE = re.compile(r"^[0-9a-f]{64}$")
_INT_RE = re.compile(r"^-?[0-9]+$")
_PATH_COMMENT_RE = re.compile(r"^\s*#")


class CheckError(Exception):
    """A certificate, digits file or checksum check failed."""


@dataclass(frozen=True)
class Certificate:
    format: str
    digits: int
    version: str
    method: str
    bits: int
    precision: int
    terms: int
    work_prec: int
    workers: int
    flint_threads: int
    memory_budget_gib: float
    elapsed_seconds: float
    lo_man: int
    lo_exp: int
    hi_man: int
    hi_exp: int
    tail_exp2: int
    fixed_exp2: int
    zeta_error_exp2: int
    sha256_digits: str


def fail(message: str) -> None:
    raise CheckError(message)


def read_ascii_lf_bytes(data: bytes, label: str) -> str:
    """Decode strict ASCII/LF text; reject BOM, CR, NUL and missing final LF."""
    if data.startswith(b"\xef\xbb\xbf"):
        fail(f"{label}: UTF-8 BOM is not allowed")
    if b"\r" in data:
        fail(f"{label}: CR bytes found; canonical LF line endings are required")
    if b"\x00" in data:
        fail(f"{label}: NUL byte found")
    if not data:
        fail(f"{label}: empty file")
    if not data.endswith(b"\n"):
        fail(f"{label}: final LF is required")
    try:
        text = data.decode("ascii")
    except UnicodeDecodeError as exc:
        fail(f"{label}: non-ASCII byte at offset {exc.start}")
    return text


def required_bits(digits: int) -> int:
    """Lower bound on `bits` used by the v6/v7 planner."""
    ceil_log2 = -(-digits * LOG2_10_NUM // LOG2_10_DEN)
    return ceil_log2 + DIGIT_GUARD_BITS


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def parse_certificate_bytes(data: bytes, label: str = "certificate") -> Certificate:
    text = read_ascii_lf_bytes(data, label)
    fields: dict[str, str] = {}
    for lineno, line in enumerate(text.splitlines(), 1):
        match = _LINE_RE.match(line)
        if match is None:
            fail(f"{label}:{lineno}: expected '# key=value', got {line!r}")
        key, value = match.group(1), match.group(2)
        if key in fields:
            fail(f"{label}:{lineno}: duplicate key {key!r}")
        if key not in REQUIRED_KEYS:
            fail(f"{label}:{lineno}: unknown key {key!r}")
        fields[key] = value

    missing = sorted(REQUIRED_KEYS - fields.keys())
    if missing:
        fail(f"{label}: missing required keys: {', '.join(missing)}")

    if fields["format"] != SCHEMA:
        fail(f"{label}: unsupported format {fields['format']!r}; expected {SCHEMA!r}")

    def parse_int(key: str) -> int:
        value = fields[key]
        if not _INT_RE.match(value):
            fail(f"{label}: {key} is not an integer: {value!r}")
        return int(value)

    def parse_float(key: str) -> float:
        try:
            value = float(fields[key])
        except ValueError:
            fail(f"{label}: {key} is not a finite number: {fields[key]!r}")
        if not math.isfinite(value):
            fail(f"{label}: {key} must be finite")
        return value

    values: dict[str, Any] = {}
    for key in INT_KEYS:
        values[key] = parse_int(key)
    for key in FLOAT_KEYS:
        values[key] = parse_float(key)
    for key in ("version", "method"):
        if not fields[key].strip():
            fail(f"{label}: {key} must not be empty")
        values[key] = fields[key].strip()
    for key in ("A_lo_man16", "A_hi_man16"):
        raw = fields[key]
        if not _HEX_RE.match(raw):
            fail(f"{label}: {key} must be lowercase hex without prefix: {raw[:32]!r}")
        values[key] = int(raw, 16)
    digest = fields["sha256_digits"]
    if not _SHA_RE.match(digest):
        fail(f"{label}: sha256_digits must be 64 lowercase hex characters")

    cert = Certificate(
        format=SCHEMA,
        digits=values["digits_after_decimal"],
        version=values["version"],
        method=values["method"],
        bits=values["bits"],
        precision=values["P"],
        terms=values["n"],
        work_prec=values["work_prec"],
        workers=values["workers"],
        flint_threads=values["flint_threads_per_process"],
        memory_budget_gib=values["memory_budget_gib"],
        elapsed_seconds=values["elapsed_seconds"],
        lo_man=values["A_lo_man16"],
        lo_exp=values["A_lo_exp2"],
        hi_man=values["A_hi_man16"],
        hi_exp=values["A_hi_exp2"],
        tail_exp2=values["tail_exp2"],
        fixed_exp2=values["fixed_exp2"],
        zeta_error_exp2=values["zeta_error_exp2"],
        sha256_digits=digest,
    )
    validate_certificate_metadata(cert, label)
    return cert


def validate_certificate_metadata(cert: Certificate, label: str = "certificate") -> None:
    if cert.digits < 1:
        fail(f"{label}: digits_after_decimal must be positive")
    if cert.bits < required_bits(cert.digits):
        fail(
            f"{label}: bits={cert.bits} is below the planner minimum "
            f"{required_bits(cert.digits)} for D={cert.digits}"
        )
    if cert.precision < cert.bits:
        fail(f"{label}: P={cert.precision} must be at least bits={cert.bits}")
    if cert.work_prec <= cert.precision:
        fail(f"{label}: work_prec={cert.work_prec} must exceed P={cert.precision}")
    if cert.terms < 1:
        fail(f"{label}: n must be positive")
    if cert.workers < 1 or cert.flint_threads < 1:
        fail(f"{label}: workers and flint_threads_per_process must be positive")
    if cert.memory_budget_gib <= 0.0:
        fail(f"{label}: memory_budget_gib must be positive")
    if cert.elapsed_seconds < 0.0:
        fail(f"{label}: elapsed_seconds must be nonnegative")
    if cert.lo_man <= 0 or cert.hi_man <= 0:
        fail(f"{label}: interval endpoint mantissas must be positive")
    if cert.tail_exp2 > -(cert.bits + 2):
        fail(f"{label}: tail_exp2={cert.tail_exp2} is too small for bits={cert.bits}")
    if cert.fixed_exp2 > -(cert.bits + 2):
        fail(f"{label}: fixed_exp2={cert.fixed_exp2} is too small for bits={cert.bits}")
    expected_zeta = max(cert.tail_exp2, cert.fixed_exp2) + 2
    if cert.zeta_error_exp2 != expected_zeta:
        fail(
            f"{label}: zeta_error_exp2={cert.zeta_error_exp2} does not match "
            f"max(tail_exp2, fixed_exp2)+2={expected_zeta}"
        )
    if cert.zeta_error_exp2 > -cert.bits:
        fail(f"{label}: zeta_error_exp2={cert.zeta_error_exp2} exceeds the bits budget")


def parse_certificate(path: str | Path) -> Certificate:
    path = Path(path)
    return parse_certificate_bytes(path.read_bytes(), str(path))


def _width_ge_pow10(W: int, S: int, k: int) -> bool:
    """Return W / 2**S >= 10**(-k) exactly."""
    if k >= 0:
        return (W * 10**k) >= (1 << S)
    return W >= ((1 << S) * 10 ** (-k))


def width_report(W: int, S: int, digits: int) -> tuple[str, int, int]:
    """Return (mantissa string, decimal exponent, guard digits) for W/2**S.

    Finds the unique integer k with 10**(-k) <= W/2**S < 10**(-(k-1)).
    The returned decimal exponent is -k and guard_digits is k - digits.
    """
    if W <= 0:
        fail("interval width is not positive")
    log10_width = math.log10(W) - S * math.log10(2.0)
    if not math.isfinite(log10_width):
        fail("cannot estimate interval width")
    k = math.ceil(-log10_width - 1e-12)
    while not _width_ge_pow10(W, S, k):
        k -= 1
    while _width_ge_pow10(W, S, k - 1):
        k += 1

    # Six decimal places of the mantissa in [1, 10), using exact integers.
    scale6 = 10**6
    if k >= 0:
        mant_scaled = (W * 10**k * scale6) >> S
    else:
        mant_scaled = (W * scale6) // ((1 << S) * 10 ** (-k))
    mantissa = f"{mant_scaled // scale6}.{mant_scaled % scale6:06d}"
    return mantissa, -k, k - digits


def parse_sha256_manifest(path: str | Path) -> dict[str, str]:
    """Parse a sha256sum-style manifest; ignore comments and blank lines."""
    path = Path(path)
    try:
        text = path.read_text(encoding="utf-8")
    except OSError as exc:
        fail(f"cannot read SHA-256 manifest {path}: {exc}")
    entries: dict[str, str] = {}
    for lineno, raw in enumerate(text.splitlines(), 1):
        if not raw.strip() or _PATH_COMMENT_RE.match(raw):
            continue
        match = re.match(r"^([0-9a-fA-F]{64})\s+\*?(.+?)\s*$", raw)
        if match is None:
            fail(f"{path}:{lineno}: malformed manifest line")
        digest, name = match.group(1).lower(), match.group(2)
        if name in entries:
            fail(f"{path}:{lineno}: duplicate manifest entry for {name!r}")
        entries[name] = digest
    return entries


def _lookup_reference(path: Path, references: dict[str, str]) -> tuple[str, str] | None:
    candidates = [str(path), path.as_posix(), path.name]
    for key in candidates:
        if key in references:
            return key, references[key]
    return None


def fingerprint(
    path: str | Path,
    references: dict[str, str] | None = None,
) -> dict[str, Any]:
    path = Path(path)
    digest = sha256_file(path)
    entry: dict[str, Any] = {"sha256": digest, "status": "UNVERIFIED"}
    if references:
        reference = _lookup_reference(path, references)
        if reference is not None:
            key, expected = reference
            if digest != expected:
                fail(
                    f"{path}: SHA-256 mismatch: computed {digest}, "
                    f"reference {expected} ({key})"
                )
            entry.update(status="MATCH", source=key)
    return entry


def verify(
    cert_path: str | Path,
    digits_path: str | Path,
    pinned: dict[str, str] | None = None,
    manifest: dict[str, str] | None = None,
) -> dict[str, Any]:
    """Verify one certificate and its standalone digits file."""
    cert_path = Path(cert_path)
    digits_path = Path(digits_path)

    references: dict[str, str] = {}
    if manifest:
        references.update(manifest)
    if pinned:
        for key, value in pinned.items():
            normalized = value.strip().lower()
            if not _SHA_RE.match(normalized):
                fail(f"invalid pinned SHA-256 for {key!r}: {value!r}")
            references[key] = normalized
            references[Path(key).name] = normalized

    cert_entry = fingerprint(cert_path, references)
    cert = parse_certificate(cert_path)

    if cert.digits > 1_000_000_000:
        fail(f"{cert_path}: refusing unreasonable digit count {cert.digits}")
    digits_entry = fingerprint(digits_path, references)
    digits_text = read_ascii_lf_bytes(digits_path.read_bytes(), str(digits_path))
    body = digits_text[:-1]
    expected_len = 2 + cert.digits  # "1." + D digits
    if len(body) != expected_len:
        fail(
            f"{digits_path}: line length {len(body)} does not equal 2 + D "
            f"= {expected_len}"
        )
    if not body.startswith("1."):
        fail(f"{digits_path}: expected the value to start with '1.'")
    frac = body[2:]
    if not frac.isdigit():
        fail(f"{digits_path}: fractional part contains non-digit characters")

    # Decode both dyadic endpoints to the same nonnegative binary scale S.
    S = max(0, -cert.lo_exp, -cert.hi_exp)
    lo_int = cert.lo_man << (cert.lo_exp + S)
    hi_int = cert.hi_man << (cert.hi_exp + S)
    if not (0 < lo_int < hi_int):
        fail("certificate endpoints do not satisfy 0 < A_lo < A_hi")
    W = hi_int - lo_int

    pow10 = 10**cert.digits
    floor_lo = (lo_int * pow10) >> S
    floor_hi = (hi_int * pow10) >> S
    if floor_lo != floor_hi:
        fail(
            "interval crosses a decimal cell: floor(10^D*A_lo) != "
            "floor(10^D*A_hi)"
        )
    if W * pow10 >= (1 << S):
        fail("interval width is not below 1 unit in the D-th decimal place")

    stored_value = int(body.replace(".", ""))
    if stored_value != floor_lo:
        fail(
            "digits file value does not equal floor(10^D*A_lo) "
            "= floor(10^D*A_hi)"
        )
    if len(str(stored_value)) != cert.digits + 1:
        fail("common floor does not have D+1 decimal digits")

    computed_digest = hashlib.sha256(body.encode("ascii")).hexdigest()
    if computed_digest != cert.sha256_digits:
        fail(
            "sha256_digits mismatch: digits file gives "
            f"{computed_digest}, certificate records {cert.sha256_digits}"
        )

    prefix_len = min(cert.digits, len(KNOWN_PREFIX))
    if frac[:prefix_len] != KNOWN_PREFIX[:prefix_len]:
        fail("digits prefix does not match OEIS A074962")
    if not body.startswith("1." + KNOWN_PREFIX[:prefix_len]):
        fail("digits integer part does not match OEIS A074962 prefix")

    mantissa, decimal_exponent, guard_digits = width_report(W, S, cert.digits)
    sha_report = {"certificate": cert_entry, "digits": digits_entry}
    sha_verified = all(entry["status"] == "MATCH" for entry in sha_report.values())

    return {
        "digits": cert.digits,
        "version": cert.version,
        "scale_bits": S,
        "width_mantissa": mantissa,
        "width_exponent": decimal_exponent,
        "guard_digits": guard_digits,
        "oeis_prefix_digits": prefix_len,
        "sha256_digits": computed_digest,
        "sha256": sha_report,
        "sha256_verified": sha_verified,
    }
