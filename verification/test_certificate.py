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
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

import certificate  # noqa: E402
from certificate import (  # noqa: E402
    KNOWN_PREFIX,
    CheckError,
    parse_certificate,
    parse_sha256_manifest,
    required_bits,
    sha256_file,
    verify,
)
from scripts import make_preview, split_v6_output  # noqa: E402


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


def _v6_text(fields: dict[str, str]) -> bytes:
    """Build a combined glaisher_v6 result from canonical field values."""
    digits = int(fields["digits_after_decimal"])
    lines = [
        "A = 1." + KNOWN_PREFIX[:digits],
        f"# digits_after_decimal={digits}",
        f"# version={fields['version']}",
        f"# method={fields['method']}",
        f"# bits={fields['bits']} P={fields['P']} n={fields['n']} "
        f"work_prec={fields['work_prec']}",
        f"# workers={fields['workers']} "
        f"flint_threads_per_process={fields['flint_threads_per_process']} "
        f"memory_budget_gib={fields['memory_budget_gib']}",
        f"# elapsed_seconds={fields['elapsed_seconds']}",
        f"# A_lo_man16={fields['A_lo_man16']}",
        f"# A_lo_exp2={fields['A_lo_exp2']}",
        f"# A_hi_man16={fields['A_hi_man16']}",
        f"# A_hi_exp2={fields['A_hi_exp2']}",
        f"# tail_exp2={fields['tail_exp2']}",
        f"# fixed_exp2={fields['fixed_exp2']}",
        f"# zeta_error_exp2={fields['zeta_error_exp2']}",
        f"# sha256_digits={fields['sha256_digits']}",
    ]
    return ("\n".join(lines) + "\n").encode("ascii")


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

    def test_canonical_1500000_artifact_if_present(self) -> None:
        cert_path = _ROOT / "A_1500000_certified.txt"
        digits_path = _ROOT / "A_1500000_digits.txt"
        if not cert_path.is_file() or not digits_path.is_file():
            self.skipTest("canonical 1,500,000-digit artifact is not present")
        report = verify(cert_path, digits_path)
        self.assertEqual(report["digits"], 1_500_000)
        self.assertEqual(report["scale_bits"], 4_982_958)
        self.assertEqual(report["guard_digits"], 11)
        self.assertEqual(
            report["sha256_digits"],
            "c3c4012837ea049302cbc6491f35c49ec97778bae03918c153534c4d1f6e83ef",
        )

    def test_1500000_prefix_matches_1100000_if_present(self) -> None:
        digits_15 = _ROOT / "A_1500000_digits.txt"
        digits_11 = _ROOT / "A_1100000_digits.txt"
        if not digits_15.is_file() or not digits_11.is_file():
            self.skipTest("canonical digit files are not present")
        body_15 = digits_15.read_text(encoding="ascii").rstrip("\n")
        body_11 = digits_11.read_text(encoding="ascii").rstrip("\n")
        self.assertEqual(len(body_15), 2 + 1_500_000)
        self.assertEqual(len(body_11), 2 + 1_100_000)
        self.assertEqual(body_15[: len(body_11)], body_11)

    def test_1500000_legacy_split_matches_canonical_if_present(self) -> None:
        legacy = _ROOT / "1500000" / "A_1500000.txt"
        cert_path = _ROOT / "A_1500000_certified.txt"
        digits_path = _ROOT / "A_1500000_digits.txt"
        if not (legacy.is_file() and cert_path.is_file() and digits_path.is_file()):
            self.skipTest("1,500,000-digit artifacts are not present")
        self.assertEqual(
            sha256_file(legacy),
            "30a81f5e3ca4d388a984d6c2bf4326b9991605210064df3dc10ec55071284241",
        )
        cert_bytes, digits_bytes, report = split_v6_output.split_v6_bytes(
            legacy.read_bytes(), str(legacy)
        )
        self.assertEqual(cert_bytes, cert_path.read_bytes())
        self.assertEqual(digits_bytes, digits_path.read_bytes())
        self.assertEqual(report["digits"], 1_500_000)
        self.assertEqual(report["guard_digits"], 11)

    def test_canonical_2000000_artifact_if_present(self) -> None:
        cert_path = _ROOT / "A_2000000_certified.txt"
        digits_path = _ROOT / "A_2000000_digits.txt"
        if not cert_path.is_file() or not digits_path.is_file():
            self.skipTest("canonical 2,000,000-digit artifact is not present")
        report = verify(cert_path, digits_path)
        self.assertEqual(report["digits"], 2_000_000)
        self.assertEqual(report["version"], "glaisher_v7")
        self.assertEqual(report["scale_bits"], 6_643_921)
        self.assertEqual(report["guard_digits"], 11)
        self.assertEqual(report["width_mantissa"], "1.725351")
        self.assertEqual(report["width_exponent"], -2_000_011)
        self.assertEqual(
            report["sha256_digits"],
            "34375b0564d5abeb597a9cca5a32a7e2f3a5db562e69d0a3c8ff3a1801addc4e",
        )

    def test_2000000_prefix_matches_1500000_if_present(self) -> None:
        digits_20 = _ROOT / "A_2000000_digits.txt"
        digits_15 = _ROOT / "A_1500000_digits.txt"
        if not digits_20.is_file() or not digits_15.is_file():
            self.skipTest("canonical 1,500,000 or 2,000,000 digit files are not present")
        body_20 = digits_20.read_text(encoding="ascii").rstrip("\n")
        body_15 = digits_15.read_text(encoding="ascii").rstrip("\n")
        self.assertEqual(len(body_20), 2 + 2_000_000)
        self.assertEqual(len(body_15), 2 + 1_500_000)
        self.assertEqual(body_20[: len(body_15)], body_15)

    def test_split_v6_matches_canonical_small_case(self) -> None:
        cert_path, digits_path, fields = make_small_case(self.tmp)
        cert_bytes, digits_bytes, report = split_v6_output.split_v6_bytes(
            _v6_text(fields), "small v6"
        )
        self.assertEqual(cert_bytes, cert_path.read_bytes())
        self.assertEqual(digits_bytes, digits_path.read_bytes())
        self.assertEqual(report["digits"], 10)
        self.assertEqual(report["guard_digits"], 2)

    def test_split_v6_rejects_bad_digest(self) -> None:
        _, _, fields = make_small_case(self.tmp)
        original = fields["sha256_digits"].encode("ascii")
        bad = _v6_text(fields).replace(original, b"0" * 64)
        with self.assertRaisesRegex(split_v6_output.SplitError, "sha256_digits mismatch"):
            split_v6_output.split_v6_bytes(bad, "bad digest")

    def test_split_v6_rejects_crlf(self) -> None:
        _, _, fields = make_small_case(self.tmp)
        bad = _v6_text(fields).replace(b"\n", b"\r\n")
        with self.assertRaisesRegex(split_v6_output.SplitError, "CR bytes"):
            split_v6_output.split_v6_bytes(bad, "crlf")

    def test_make_preview_contains_edges_and_metadata(self) -> None:
        cert_path, digits_path, _ = make_small_case(self.tmp)
        preview = make_preview.make_preview_text(cert_path, digits_path, count=5)
        self.assertIn("digits_after_decimal=10", preview)
        self.assertIn("preview_count=5", preview)
        self.assertIn("FIRST 5 DIGITS", preview)
        self.assertIn("LAST 5 DIGITS", preview)
        self.assertIn(KNOWN_PREFIX[:5], preview)
        self.assertIn(KNOWN_PREFIX[5:10], preview)
        self.assertTrue(preview.endswith("\n"))


if __name__ == "__main__":
    unittest.main(verbosity=2)
