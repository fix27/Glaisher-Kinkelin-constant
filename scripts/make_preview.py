#!/usr/bin/env python3
"""Create a small human-readable preview of a canonical Glaisher-Kinkelin pair.

The preview contains metadata, interval width, hashes, and the first and last
N decimal digits (default N=1000).  Line breaks inside the digit blocks are
for readability only; the canonical digit string is the separate digits file.

Usage:
    python scripts/make_preview.py \
        --cert A_1500000_certified.txt \
        --digits-file A_1500000_digits.txt \
        --out A_1500000_preview.txt --count 1000
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

_ROOT = Path(__file__).resolve().parent.parent
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from verification.certificate import (  # noqa: E402
    CheckError,
    parse_certificate,
    read_ascii_lf_bytes,
    sha256_file,
    verify,
)


def _wrap(block: str, width: int = 100) -> str:
    return "\n".join(block[i : i + width] for i in range(0, len(block), width))


def make_preview_text(cert_path: Path, digits_path: Path, count: int = 1000) -> str:
    """Validate the pair and return ASCII/LF preview text."""
    report = verify(cert_path, digits_path)
    cert = parse_certificate(cert_path)
    digits_text = read_ascii_lf_bytes(digits_path.read_bytes(), str(digits_path))
    body = digits_text[:-1]
    fraction = body[2:]
    if count < 1:
        raise ValueError("--count must be positive")
    if count > len(fraction):
        raise ValueError(
            f"--count={count} exceeds the number of fractional digits ({len(fraction)})"
        )

    first = fraction[:count]
    last = fraction[-count:]
    cert_sha = sha256_file(cert_path)
    digits_sha = sha256_file(digits_path)

    lines = [
        "Glaisher-Kinkelin constant A (OEIS A074962): canonical preview",
        f"digits_after_decimal={cert.digits}",
        f"version={cert.version}",
        f"scale_bits={report['scale_bits']}",
        f"interval_width={report['width_mantissa']} x 10^{report['width_exponent']} "
        f"({report['guard_digits']} guard digits)",
        f"sha256_digits={report['sha256_digits']}",
        f"certificate_file={cert_path.name}",
        f"certificate_sha256={cert_sha}",
        f"digits_file={digits_path.name}",
        f"digits_sha256={digits_sha}",
        f"preview_count={count}",
        "",
        "Line breaks inside the digit blocks are for readability only and are not",
        'part of the digit string. The full digit string is "1." followed by',
        f"{cert.digits} digits in {digits_path.name}.",
        "",
        f"FIRST {count} DIGITS (after the decimal point):",
        _wrap(first),
        "",
        f"LAST {count} DIGITS (after the decimal point):",
        _wrap(last),
        "",
    ]
    return "\n".join(lines)


def _atomic_write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    try:
        with open(temporary, "wb") as stream:
            stream.write(text.encode("ascii"))
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
    finally:
        if temporary.exists():
            temporary.unlink()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Create a preview (first/last N digits + metadata) of a "
        "canonical Glaisher-Kinkelin certificate and digits pair."
    )
    parser.add_argument("--cert", type=Path, required=True, help="canonical certificate file")
    parser.add_argument(
        "--digits-file",
        type=Path,
        default=None,
        help="canonical digits file (default: replace _certified with _digits)",
    )
    parser.add_argument("--out", type=Path, required=True, help="output preview file")
    parser.add_argument(
        "--count",
        type=int,
        default=1000,
        help="number of first and last decimal digits to include (default: 1000)",
    )
    args = parser.parse_args(argv)

    digits_path = args.digits_file
    if digits_path is None:
        if "_certified" not in args.cert.name:
            print(
                "FAIL: cannot infer digits file name; pass --digits-file",
                file=sys.stderr,
            )
            return 2
        digits_path = args.cert.with_name(args.cert.name.replace("_certified", "_digits"))

    try:
        preview = make_preview_text(args.cert, digits_path, args.count)
        _atomic_write(args.out, preview)
    except (CheckError, OSError, ValueError) as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        return 1

    print(f"wrote {args.out} ({args.out.stat().st_size} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
