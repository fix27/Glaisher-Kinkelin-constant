#!/usr/bin/env python3
"""Convert a combined glaisher_v6 result into canonical v1 files.

Input (legacy combined v6 format):
    A = 1.<D digits>
    # digits_after_decimal=<D>
    # version=<version>
    # method=<method>
    # bits=<bits> P=<P> n=<n> work_prec=<work_prec>
    # workers=<workers> flint_threads_per_process=<threads> memory_budget_gib=<mem>
    # elapsed_seconds=<seconds>
    # A_lo_man16=<hex>
    # A_lo_exp2=<exp>
    # A_hi_man16=<hex>
    # A_hi_exp2=<exp>
    # tail_exp2=<exp>
    # fixed_exp2=<exp>
    # zeta_error_exp2=<exp>
    # sha256_digits=<hex>

Output (canonical glaisher_certificate_v1):
    <prefix>_certified.txt
    <prefix>_digits.txt

The digit string is transferred unchanged.  The conversion is verified in a
temporary directory with the same standard-library checker before any output
file is written.

Usage:
    python scripts/split_v6_output.py \
        --input 1500000/A_1500000.txt --prefix A_1500000 --out-dir .
"""

from __future__ import annotations

import argparse
import hashlib
import os
import re
import sys
import tempfile
from pathlib import Path
from typing import Any

_ROOT = Path(__file__).resolve().parent.parent
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from verification.certificate import (  # noqa: E402
    CheckError,
    parse_certificate_bytes,
    verify,
)

SCHEMA = "glaisher_certificate_v1"

_VALUE_RE = re.compile(r"^A = (1\.[0-9]+)$")
_META_RE = re.compile(r"^# ([A-Za-z0-9_]+)=(.*)$")
_BITS_RE = re.compile(r"^([0-9]+) P=([0-9]+) n=([0-9]+) work_prec=([0-9]+)$")
_WORKERS_RE = re.compile(
    r"^([0-9]+) flint_threads_per_process=([0-9]+) "
    r"memory_budget_gib=([0-9]+(?:\.[0-9]+)?)$"
)
_FLOAT_RE = re.compile(r"^[0-9]+(?:\.[0-9]+)?$")

# Raw keys that exist in the combined v6 format.  The values of ``bits`` and
# ``workers`` are packed and are split by the regexes above.
_RAW_KEYS = frozenset(
    {
        "digits_after_decimal",
        "version",
        "method",
        "bits",
        "workers",
        "elapsed_seconds",
        "A_lo_man16",
        "A_lo_exp2",
        "A_hi_man16",
        "A_hi_exp2",
        "tail_exp2",
        "fixed_exp2",
        "zeta_error_exp2",
        "sha256_digits",
    }
)


class SplitError(Exception):
    """The combined v6 file is malformed or fails verification."""


def _parse_ascii_lf(data: bytes, label: str) -> str:
    if data.startswith(b"\xef\xbb\xbf"):
        raise SplitError(f"{label}: UTF-8 BOM is not allowed")
    if b"\r" in data:
        raise SplitError(f"{label}: CR bytes found; LF line endings are required")
    if b"\x00" in data:
        raise SplitError(f"{label}: NUL byte found")
    if not data:
        raise SplitError(f"{label}: empty file")
    if not data.endswith(b"\n"):
        raise SplitError(f"{label}: final LF is required")
    try:
        return data.decode("ascii")
    except UnicodeDecodeError as exc:
        raise SplitError(f"{label}: non-ASCII byte at offset {exc.start}") from exc


def split_v6_bytes(
    data: bytes, label: str = "v6 result"
) -> tuple[bytes, bytes, dict[str, Any]]:
    """Return ``(certificate_bytes, digits_bytes, verify_report)``.

    The returned bytes use ASCII and LF.  The pair is checked with
    :func:`verification.certificate.verify` before it is returned.
    """
    text = _parse_ascii_lf(data, label)
    lines = text[:-1].split("\n")
    if len(lines) < 2:
        raise SplitError(f"{label}: expected a value line followed by metadata")

    value_match = _VALUE_RE.fullmatch(lines[0])
    if value_match is None:
        raise SplitError(f"{label}: first line must be 'A = 1.<digits>'")
    body = value_match.group(1)  # "1." + D digits
    fraction = body[2:]
    if not fraction.isdigit():
        raise SplitError(f"{label}: fractional part contains non-digit characters")

    raw: dict[str, str] = {}
    for lineno, line in enumerate(lines[1:], start=2):
        match = _META_RE.fullmatch(line)
        if match is None:
            raise SplitError(f"{label}:{lineno}: expected '# key=value'")
        key, value = match.group(1), match.group(2)
        if key in raw:
            raise SplitError(f"{label}:{lineno}: duplicate metadata key {key!r}")
        if key not in _RAW_KEYS:
            raise SplitError(f"{label}:{lineno}: unknown metadata key {key!r}")
        raw[key] = value

    missing = sorted(_RAW_KEYS - raw.keys())
    if missing:
        raise SplitError(f"{label}: missing metadata keys: {', '.join(missing)}")

    bits_match = _BITS_RE.fullmatch(raw["bits"])
    if bits_match is None:
        raise SplitError(f"{label}: malformed 'bits' line: {raw['bits']!r}")
    bits, precision, terms, work_prec = (int(x) for x in bits_match.groups())

    workers_match = _WORKERS_RE.fullmatch(raw["workers"])
    if workers_match is None:
        raise SplitError(f"{label}: malformed 'workers' line: {raw['workers']!r}")
    workers, threads = int(workers_match.group(1)), int(workers_match.group(2))
    memory_gib = float(workers_match.group(3))

    for key in ("elapsed_seconds",):
        if not _FLOAT_RE.fullmatch(raw[key]):
            raise SplitError(f"{label}: {key} is not a finite number: {raw[key]!r}")
    if not re.fullmatch(r"[0-9a-f]{64}", raw["sha256_digits"]):
        raise SplitError(
            f"{label}: sha256_digits must have 64 lowercase hex characters"
        )
    for key in ("A_lo_man16", "A_hi_man16"):
        if not re.fullmatch(r"[0-9a-f]+", raw[key]):
            raise SplitError(f"{label}: {key} must be lowercase hex")

    try:
        digits_count = int(raw["digits_after_decimal"])
    except ValueError as exc:
        raise SplitError(f"{label}: digits_after_decimal is not an integer") from exc
    if len(fraction) != digits_count:
        raise SplitError(
            f"{label}: digit string has length {len(fraction)}, "
            f"but digits_after_decimal={digits_count}"
        )

    computed_digest = hashlib.sha256(body.encode("ascii")).hexdigest()
    if computed_digest != raw["sha256_digits"]:
        raise SplitError(
            f"{label}: sha256_digits mismatch: digits give {computed_digest}, "
            f"metadata records {raw['sha256_digits']}"
        )

    cert_lines = [
        f"# format={SCHEMA}",
        f"# digits_after_decimal={digits_count}",
        f"# version={raw['version']}",
        f"# method={raw['method']}",
        f"# bits={bits}",
        f"# P={precision}",
        f"# n={terms}",
        f"# work_prec={work_prec}",
        f"# workers={workers}",
        f"# flint_threads_per_process={threads}",
        f"# memory_budget_gib={memory_gib:.3f}",
        f"# elapsed_seconds={float(raw['elapsed_seconds']):.3f}",
        f"# A_lo_man16={raw['A_lo_man16']}",
        f"# A_lo_exp2={raw['A_lo_exp2']}",
        f"# A_hi_man16={raw['A_hi_man16']}",
        f"# A_hi_exp2={raw['A_hi_exp2']}",
        f"# tail_exp2={raw['tail_exp2']}",
        f"# fixed_exp2={raw['fixed_exp2']}",
        f"# zeta_error_exp2={raw['zeta_error_exp2']}",
        f"# sha256_digits={computed_digest}",
    ]
    cert_bytes = ("\n".join(cert_lines) + "\n").encode("ascii")
    digits_bytes = (body + "\n").encode("ascii")

    try:
        parse_certificate_bytes(cert_bytes, "converted certificate")
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            cert_path = tmp_dir / f"A_{digits_count}_certified.txt"
            digits_path = tmp_dir / f"A_{digits_count}_digits.txt"
            cert_path.write_bytes(cert_bytes)
            digits_path.write_bytes(digits_bytes)
            report = verify(cert_path, digits_path)
    except CheckError as exc:
        raise SplitError(f"{label}: converted pair failed verification: {exc}") from exc

    return cert_bytes, digits_bytes, report


def _atomic_write(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    try:
        with open(temporary, "wb") as stream:
            stream.write(data)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
    finally:
        if temporary.exists():
            temporary.unlink()


def _validate_prefix(prefix: str) -> str:
    if not prefix or prefix in {".", ".."}:
        raise SplitError("output prefix must not be empty or '.'/'..'")
    if Path(prefix).name != prefix or "/" in prefix or "\\" in prefix:
        raise SplitError("output prefix must be a plain file name prefix")
    if any(ch.isspace() for ch in prefix):
        raise SplitError("output prefix must not contain whitespace")
    return prefix


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Convert a combined glaisher_v6 result into canonical "
        "glaisher_certificate_v1 certificate and digits files."
    )
    parser.add_argument("--input", type=Path, required=True, help="combined v6 result file")
    parser.add_argument(
        "--prefix",
        default=None,
        help="output file prefix (default: A_<digits_after_decimal>)",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("."),
        help="directory for output files (default: current directory)",
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="convert and verify in memory, do not write files",
    )
    args = parser.parse_args(argv)

    try:
        cert_bytes, digits_bytes, report = split_v6_bytes(
            args.input.read_bytes(), str(args.input)
        )
        prefix = _validate_prefix(args.prefix or f"A_{report['digits']}")
    except (OSError, SplitError) as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        return 1

    cert_name = f"{prefix}_certified.txt"
    digits_name = f"{prefix}_digits.txt"
    if args.check:
        print(
            f"OK (check only): {report['digits']} digits, "
            f"width {report['width_mantissa']} x 10^{report['width_exponent']} "
            f"({report['guard_digits']} guard digits)"
        )
        print(f"  would write {args.out_dir / cert_name} ({len(cert_bytes)} bytes)")
        print(f"  would write {args.out_dir / digits_name} ({len(digits_bytes)} bytes)")
        return 0

    cert_path = args.out_dir / cert_name
    digits_path = args.out_dir / digits_name
    try:
        _atomic_write(digits_path, digits_bytes)
        _atomic_write(cert_path, cert_bytes)
    except OSError as exc:
        print(f"FAIL: cannot write output files: {exc}", file=sys.stderr)
        return 1

    print(f"wrote {digits_path} ({len(digits_bytes)} bytes)")
    print(
        f"  sha256 {hashlib.sha256(digits_bytes).hexdigest()}  {digits_path.name}"
    )
    print(f"wrote {cert_path} ({len(cert_bytes)} bytes)")
    print(
        f"  sha256 {hashlib.sha256(cert_bytes).hexdigest()}  {cert_path.name}"
    )
    print(
        f"OK: {report['digits']} digits interval-consistent with certificate; "
        f"width {report['width_mantissa']} x 10^{report['width_exponent']} "
        f"({report['guard_digits']} guard digits)"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
