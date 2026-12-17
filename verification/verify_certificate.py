#!/usr/bin/env python3
"""Verify a Glaisher-Kinkelin interval certificate and its digits file.

Usage:
    python verification/verify_certificate.py \
        --cert A_1100000_certified.txt \
        --digits-file A_1100000_digits.txt \
        --sha256-manifest SHA256SUMS.txt

The verifier uses only the Python standard library and exact integer
arithmetic.  It checks the stored dyadic interval, the digits file, the
internal digest, the OEIS A074962 prefix, and optional pinned hashes.  It does
not re-run Arb and does not prove by itself that the stored interval encloses
the constant; see verification/README.md and PROOF.md.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

# Allow both `python verification/verify_certificate.py` and module-style runs.
_HERE = Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

from certificate import (  # noqa: E402
    CheckError,
    parse_sha256_manifest,
    verify,
)


def _configure_stdio() -> None:
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8")
        except (AttributeError, ValueError):
            pass


def main(argv: list[str] | None = None) -> int:
    _configure_stdio()
    parser = argparse.ArgumentParser(
        description="Verify a Glaisher-Kinkelin interval certificate "
        "(standard library only)."
    )
    parser.add_argument("--cert", type=Path, required=True, help="certificate file")
    parser.add_argument(
        "--digits-file",
        type=Path,
        default=None,
        help="standalone digits file (default: replace _certified with _digits)",
    )
    parser.add_argument(
        "--sha256",
        action="append",
        default=[],
        metavar="NAME=HEX",
        help="pinned SHA-256 for an input file name (repeatable)",
    )
    parser.add_argument(
        "--sha256-manifest",
        type=Path,
        default=None,
        help="sha256sum-style manifest used as the trusted reference",
    )
    parser.add_argument("--json", type=Path, default=None, help="write a JSON report")
    parser.add_argument("--quiet", action="store_true", help="print only the verdict")
    args = parser.parse_args(argv)

    pinned: dict[str, str] = {}
    for item in args.sha256:
        if "=" not in item:
            print(f"FAIL: --sha256 expects NAME=HEX, got {item!r}", file=sys.stderr)
            return 2
        name, value = item.split("=", 1)
        pinned[name] = value.strip().lower()

    manifest: dict[str, str] = {}
    if args.sha256_manifest is not None:
        try:
            manifest = parse_sha256_manifest(args.sha256_manifest)
        except CheckError as exc:
            print(f"FAIL: {exc}", file=sys.stderr)
            return 2
        if not manifest:
            print(
                f"FAIL: {args.sha256_manifest}: manifest has no entries",
                file=sys.stderr,
            )
            return 2

    cert_path = args.cert
    digits_path = args.digits_file
    if digits_path is None:
        candidate = cert_path.with_name(
            cert_path.name.replace("_certified", "_digits")
        )
        if candidate == cert_path:
            print(
                "FAIL: cannot infer digits file name; pass --digits-file",
                file=sys.stderr,
            )
            return 2
        digits_path = candidate

    try:
        report = verify(cert_path, digits_path, pinned, manifest)
    except (CheckError, OSError) as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        return 1

    if not args.quiet:
        print(
            f"OK: {report['digits']} digits interval-consistent with certificate"
        )
        print(f"  certificate: {cert_path}")
        print(f"  digits file: {digits_path}")
        print(
            f"  scale S: {report['scale_bits']} "
            "(interval endpoints are integers divided by 2^S)"
        )
        print(
            f"  width: {report['width_mantissa']} x 10^{report['width_exponent']}"
            f" ({report['guard_digits']} guard digits)"
        )
        print("  floor(10^D*A_lo) == floor(10^D*A_hi) == digits: OK")
        print(
            f"  sha256(digits) == certificate sha256_digits: OK "
            f"({report['sha256_digits']})"
        )
        print(
            f"  OEIS A074962 prefix: OK ({report['oeis_prefix_digits']} digits)"
        )
        print("  SHA-256:")
        for role, entry in report["sha256"].items():
            path = cert_path if role == "certificate" else digits_path
            if entry["status"] == "MATCH":
                note = f"MATCH ({entry['source']})"
            else:
                note = "computed, UNVERIFIED (no trusted reference)"
            print(f"    {entry['sha256']}  {path.name}  {note}")
        if not report["sha256_verified"]:
            print(
                "  note: file hashes were computed but not compared with a "
                "trusted reference;"
            )
            print("        pass --sha256-manifest or --sha256 to pin them")
        print(
            "  note: this checks the serialized interval and files; it does "
            "not re-run Arb."
        )

    if args.json is not None:
        args.json.write_text(
            json.dumps(report, indent=2, ensure_ascii=True) + "\n",
            encoding="ascii",
            newline="\n",
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
