#!/usr/bin/env python3
"""Unit tests for the pure-stdlib Glaisher-Kinkelin certificate verifier."""

from __future__ import annotations

import hashlib
import sys
import tempfile
import unittest
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

import certificate  # noqa: E402
from certificate import (  # noqa: E402
    KNOWN_PREFIX,
    CheckError,
    parse_certificate,
    parse_sha256_manifest,
    required_bits,
    verify,
)


def _certificate_text(fields: dict[str, str]) -> bytes:
    order = [
        "format",
        "digits_after_decimal",
        "version",
        "method",
        "bits",
        "P",
        "n",
        "work_prec",
        "workers",
        "flint_threads_per_process",
        "memory_budget_gib",
        "elapsed_seconds",
        "A_lo_man16",
        "A_lo_exp2",
        "A_hi_man16",
        "A_hi_exp2",
        "tail_exp2",
        "fixed_exp2",
        "zeta_error_exp2",
        "sha256_digits",
    ]
    return ("\n".join(f"# {key}={fields[key]}" for key in order) + "\n").encode(
        "ascii"
    )


def make_small_case(directory: Path, digits: int = 10) -> tuple[Path, Path, dict]:
    """Create a tiny valid certificate and digits file using known digits."""
    frac = KNOWN_PREFIX[:digits]
    body = "1." + frac
    value = int(body.replace(".", ""))
    bits = required_bits(digits)
    scale_bits = 40
    scale = 2**scale_bits
    cell_lo = (value * scale) // 10**digits
    cell_hi = ((value + 1) * scale) // 10**digits
    if cell_hi - cell_lo < 3:
        raise AssertionError("test cell too narrow for scale_bits=40")
    lo_int = cell_lo + 1
    hi_int = min(cell_hi - 1, lo_int + 2)
    assert (lo_int * 10**digits) >> scale_bits == value
    assert (hi_int * 10**digits) >> scale_bits == value

    fields = {
        "format": certificate.SCHEMA,
        "digits_after_decimal": str(digits),
        "version": "test_v1",
        "method": "unit-test",
        "bits": str(bits),
        "P": str(bits + 8),
        "n": "100",
        "work_prec": str(bits + 64),
        "workers": "1",
        "flint_threads_per_process": "1",
        "memory_budget_gib": "1.000",
        "elapsed_seconds": "0.001",
        "A_lo_man16": format(lo_int, "x"),
        "A_lo_exp2": str(-scale_bits),
        "A_hi_man16": format(hi_int, "x"),
        "A_hi_exp2": str(-scale_bits),
        "tail_exp2": str(-(bits + 2)),
        "fixed_exp2": str(-(bits + 3)),
        "zeta_error_exp2": str(-bits),
        "sha256_digits": hashlib.sha256(body.encode("ascii")).hexdigest(),
    }
    cert_path = directory / f"A_{digits}_certified.txt"
    digits_path = directory / f"A_{digits}_digits.txt"
    cert_path.write_bytes(_certificate_text(fields))
    digits_path.write_bytes((body + "\n").encode("ascii"))
    return cert_path, digits_path, fields


class CertificateTests(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_valid_small_certificate(self) -> None:
        cert_path, digits_path, _ = make_small_case(self.tmp)
        report = verify(cert_path, digits_path)
        self.assertEqual(report["digits"], 10)
        self.assertEqual(report["scale_bits"], 40)
        self.assertEqual(report["oeis_prefix_digits"], 10)
        self.assertFalse(report["sha256_verified"])
        self.assertEqual(report["sha256"]["certificate"]["status"], "UNVERIFIED")
        self.assertEqual(report["sha256"]["digits"]["status"], "UNVERIFIED")

    def test_wrong_digit_is_rejected(self) -> None:
        cert_path, digits_path, _ = make_small_case(self.tmp)
        body = digits_path.read_text(encoding="ascii")
        wrong = body[:-2] + ("0" if body[-2] != "0" else "1") + "\n"
        digits_path.write_bytes(wrong.encode("ascii"))
        with self.assertRaisesRegex(CheckError, "digits file value|sha256_digits"):
            verify(cert_path, digits_path)

    def test_wrong_digest_is_rejected(self) -> None:
        cert_path, digits_path, fields = make_small_case(self.tmp)
        fields["sha256_digits"] = "0" * 64
        cert_path.write_bytes(_certificate_text(fields))
        with self.assertRaisesRegex(CheckError, "sha256_digits mismatch"):
            verify(cert_path, digits_path)

    def test_crlf_is_rejected(self) -> None:
        cert_path, digits_path, _ = make_small_case(self.tmp)
        digits_path.write_bytes(digits_path.read_bytes().replace(b"\n", b"\r\n"))
        with self.assertRaisesRegex(CheckError, "CR bytes"):
            verify(cert_path, digits_path)

    def test_interval_crossing_decimal_cell_is_rejected(self) -> None:
        cert_path, digits_path, fields = make_small_case(self.tmp)
        digits = int(fields["digits_after_decimal"])
        value = int(("1." + KNOWN_PREFIX[:digits]).replace(".", ""))
        scale_bits = 40
        scale = 2**scale_bits
        # Smallest dyadic grid point at or above the next decimal cell.
        boundary = -(-(value + 1) * scale // 10**digits)
        self.assertNotEqual((boundary - 1) * 10**digits >> scale_bits,
                            boundary * 10**digits >> scale_bits)
        fields["A_lo_man16"] = format(boundary - 1, "x")
        fields["A_hi_man16"] = format(boundary, "x")
        fields["A_lo_exp2"] = str(-scale_bits)
        fields["A_hi_exp2"] = str(-scale_bits)
        cert_path.write_bytes(_certificate_text(fields))
        with self.assertRaisesRegex(CheckError, "crosses a decimal cell"):
            verify(cert_path, digits_path)

    def test_inconsistent_metadata_is_rejected(self) -> None:
        cert_path, _, fields = make_small_case(self.tmp)
        fields["zeta_error_exp2"] = "-1"
        cert_path.write_bytes(_certificate_text(fields))
        with self.assertRaisesRegex(CheckError, "zeta_error_exp2"):
            parse_certificate(cert_path)

    def test_uppercase_hex_and_unknown_key_are_rejected(self) -> None:
        cert_path, _, fields = make_small_case(self.tmp)
        fields["A_lo_man16"] = fields["A_lo_man16"].upper() + "A"
        cert_path.write_bytes(_certificate_text(fields))
        with self.assertRaisesRegex(CheckError, "lowercase hex"):
            parse_certificate(cert_path)

        cert_path, _, fields = make_small_case(self.tmp)
        text = _certificate_text(fields).decode("ascii") + "# extra=1\n"
        cert_path.write_bytes(text.encode("ascii"))
        with self.assertRaisesRegex(CheckError, "unknown key"):
            parse_certificate(cert_path)

    def test_sha256_pins_and_manifest(self) -> None:
        cert_path, digits_path, _ = make_small_case(self.tmp)
        cert_sha = hashlib.sha256(cert_path.read_bytes()).hexdigest()
        digits_sha = hashlib.sha256(digits_path.read_bytes()).hexdigest()
        manifest = self.tmp / "SHA256SUMS.txt"
        manifest.write_bytes(
            (
                "# test manifest\n"
                f"{cert_sha}  {cert_path.name}\n"
                f"{digits_sha} *{digits_path.name}\n"
            ).encode("ascii")
        )
        parsed = parse_sha256_manifest(manifest)
        self.assertEqual(parsed[cert_path.name], cert_sha)
        report = verify(cert_path, digits_path, manifest=parsed)
        self.assertTrue(report["sha256_verified"])
        self.assertEqual(report["sha256"]["certificate"]["status"], "MATCH")
        self.assertEqual(report["sha256"]["digits"]["status"], "MATCH")

        bad_pin = {digits_path.name: "0" * 64}
        with self.assertRaisesRegex(CheckError, "SHA-256 mismatch"):
            verify(cert_path, digits_path, pinned=bad_pin)

    def test_canonical_artifact_if_present(self) -> None:
        cert_path = _ROOT / "A_1100000_certified.txt"
        digits_path = _ROOT / "A_1100000_digits.txt"
        if not cert_path.is_file() or not digits_path.is_file():
            self.skipTest("canonical 1,100,000-digit artifact is not present")
        report = verify(cert_path, digits_path)
        self.assertEqual(report["digits"], 1_100_000)
        self.assertEqual(report["scale_bits"], 3_654_186)
        self.assertEqual(report["guard_digits"], 11)
        self.assertEqual(
            report["sha256_digits"],
            "1c70c26183f2075fd276e1fb215071cfef7d874d5cd44355c3410c83a3ca962d",
        )


if __name__ == "__main__":
    unittest.main(verbosity=2)
