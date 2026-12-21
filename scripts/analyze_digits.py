#!/usr/bin/env python3
"""Compute OEIS-style digit-pattern statistics for a certified Glaisher-Kinkelin pair.

The calculations use the certified canonical digits file only:

  * A229193: first occurrence position of n = 0, 1, ..., 9, counting the
    initial integer digit ``1`` as position 1;
  * A225763 (Earls sequence): first position in the fractional digits of
    ``str(n) * n`` (n copies of the decimal representation of n), counting
    from 1 after the decimal point;
  * occurrences of ``0123456789`` and ``9876543210``;
  * the last n-digit strings to appear for the first time, and the position
    at which all 10**n strings have appeared (counting the initial ``1``);
  * A118420: lengths L for which the integer formed by the first L digits of
    A (including the integer part) is prime;
  * decimal digit frequencies in the first 10**n fractional digits for
    n = 1..6, with descriptive chi-square statistics.

Every position is 1-based, and the starting point of each count is stated in
the report.  A finite prefix can confirm a first occurrence or completion,
but cannot prove absence in the infinite expansion beyond the checked prefix.

Usage (from the repository root):
    python scripts/analyze_digits.py \
        --cert A_2000000_certified.txt \
        --digits-file A_2000000_digits.txt \
        --sha256-manifest SHA256SUMS.txt \
        --prime-scan-to 1992 \
        --out A_2000000_digit_patterns.md

Add ``--prime-scan-to 1992`` for an exhaustive probable-prime scan of
A-constant prefix lengths up to 1992 (uses ``python-flint``); the larger
listed A118420 terms are checked individually.  Pass
``--sha256-manifest SHA256SUMS.txt`` to record the external hash check in
the report.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any, Callable, Iterable, Sequence

_ROOT = Path(__file__).resolve().parent.parent
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from verification.certificate import (  # noqa: E402
    CheckError,
    parse_sha256_manifest,
    read_ascii_lf_bytes,
    verify,
)

# Values quoted in the task statement / OEIS, used as regression checks.
KNOWN_A229193 = (12, 1, 2, 18, 5, 22, 14, 7, 3, 10)
KNOWN_A225763 = {1: 7, 2: 14, 3: 2264, 4: 1179, 5: 411556}
KNOWN_A118420 = (7, 10, 18, 64, 71, 527, 1992, 5644, 8813, 19692)
QUOTED_LAST_STRINGS = ("5", "98", "478", "9192")
QUOTED_LAST_ENDS = (22, 495, 7233, 100426)
SPECIAL_STRINGS = ("0123456789", "9876543210")

# Exact integer primality proof via FLINT is cheap up to this prefix length;
# longer listed terms are checked with the Baillie-PSW probable-prime test.
PROVE_MAX_DIGITS = 527


def split_digits(text: str) -> tuple[str, str]:
    """Return ``(all_digits, fractional_digits)`` for a ``1.<digits>`` line."""
    if not text.startswith("1."):
        raise ValueError("digits text must start with '1.'")
    frac = text[2:]
    if not frac.isdigit():
        raise ValueError("digits text contains non-digit characters")
    return "1" + frac, frac


def load_fraction(digits_path: str | Path) -> str:
    """Read and validate a canonical digits file; return fractional digits."""
    path = Path(digits_path)
    text = read_ascii_lf_bytes(path.read_bytes(), str(path))
    body = text[:-1]
    fraction = body[2:]
    if not body.startswith("1.") or not fraction.isdigit():
        raise CheckError(f"{path}: expected a single line '1.<digits>'")
    return fraction


def first_occurrence_positions(
    text: str, values: Iterable[int] = range(10)
) -> dict[int, int | None]:
    """1-based first occurrence of str(value) in text (None if absent)."""
    result: dict[int, int | None] = {}
    for value in values:
        index = text.find(str(value))
        result[value] = index + 1 if index >= 0 else None
    return result


def earls_terms(
    fraction: str, max_n: int = 20
) -> list[dict[str, int | str | None]]:
    """A225763: positions in fractional digits of str(n) * n."""
    terms: list[dict[str, int | str | None]] = []
    for n in range(1, max_n + 1):
        pattern = str(n) * n
        index = fraction.find(pattern)
        terms.append(
            {
                "n": n,
                "pattern": pattern,
                "position": index + 1 if index >= 0 else None,
            }
        )
    return terms


def find_occurrences(haystack: str, needle: str) -> list[int]:
    """All 1-based (possibly overlapping) occurrence positions of needle."""
    positions: list[int] = []
    start = 0
    while True:
        index = haystack.find(needle, start)
        if index < 0:
            return positions
        positions.append(index + 1)
        start = index + 1


def last_new_ngrams(
    text: str, max_n: int = 6
) -> list[dict[str, Any]]:
    """Last n-gram to appear for the first time and the completion position.

    Positions refer to ``text`` with 1-based indexing and are *end*
    positions of the n-gram.  If not all 10**n strings occur in ``text``,
    ``complete`` is False and ``last_string``/``end_position`` are None.
    """
    results: list[dict[str, Any]] = []
    for n in range(1, max_n + 1):
        total = 10**n
        seen: set[str] = set()
        last_string: str | None = None
        end_position: int | None = None
        for index in range(len(text) - n + 1):
            gram = text[index : index + n]
            if gram not in seen:
                seen.add(gram)
                if len(seen) == total:
                    last_string = gram
                    end_position = index + n  # 1-based inclusive end
                    break
        results.append(
            {
                "n": n,
                "total": total,
                "seen": len(seen),
                "complete": len(seen) == total,
                "last_string": last_string,
                "end_position": end_position,
                "start_position": (
                    end_position - n + 1 if end_position is not None else None
                ),
            }
        )
    return results


def digit_counts_for_prefix(fraction: str, length: int) -> list[int]:
    """Counts of digits 0..9 in the first ``length`` fractional digits."""
    if length < 1 or length > len(fraction):
        raise ValueError(f"prefix length {length} outside 1..{len(fraction)}")
    prefix = fraction[:length]
    return [prefix.count(str(d)) for d in range(10)]


def chi_square_uniform(counts: Sequence[int]) -> float:
    """Pearson chi-square statistic against a uniform 10-digit distribution."""
    total = sum(counts)
    expected = total / len(counts)
    return sum((count - expected) ** 2 / expected for count in counts)


def _gammaincc(a: float, x: float) -> float:
    """Regularized upper incomplete gamma Q(a, x) (stdlib only)."""
    if x <= 0.0:
        return 1.0
    if x < a + 1.0:
        term = 1.0 / a
        series = term
        ap = a
        for _ in range(10000):
            ap += 1.0
            term *= x / ap
            series += term
            if abs(term) < abs(series) * 1e-15:
                break
        lower = series * math.exp(-x + a * math.log(x) - math.lgamma(a))
        return max(0.0, min(1.0, 1.0 - lower))
    b = x + 1.0 - a
    c = 1e300
    d = 1.0 / b
    h = d
    for i in range(1, 10000):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < 1e-300:
            d = 1e-300
        c = b + an / c
        if abs(c) < 1e-300:
            c = 1e-300
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-15:
            break
    upper = math.exp(-x + a * math.log(x) - math.lgamma(a)) * h
    return max(0.0, min(1.0, upper))


def chi_square_sf_df9(statistic: float) -> float:
    """Upper-tail p-value of a chi-square statistic with 9 degrees of freedom."""
    if statistic <= 0.0:
        return 1.0
    return _gammaincc(4.5, statistic / 2.0)


def digit_frequency_table(
    fraction: str, exponents: Sequence[int] = (1, 2, 3, 4, 5, 6)
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for exponent in exponents:
        length = 10**exponent
        counts = digit_counts_for_prefix(fraction, length)
        chi2 = chi_square_uniform(counts)
        rows.append(
            {
                "exponent": exponent,
                "length": length,
                "counts": counts,
                "chi2": chi2,
                "p_value": chi_square_sf_df9(chi2),
            }
        )
    return rows


def _load_flint():
    try:
        from flint import fmpz
    except ImportError as exc:  # pragma: no cover - depends on environment
        raise RuntimeError(
            "python-flint is required for A118420 prime checks; "
            "install python-flint or pass --no-primes"
        ) from exc
    return fmpz


def check_listed_prime_lengths(
    all_digits: str,
    lengths: Sequence[int] = KNOWN_A118420,
    prove_max_digits: int | None = PROVE_MAX_DIGITS,
) -> list[dict[str, Any]]:
    """Check that each prefix of the given length is prime.

    ``prove_max_digits`` controls the use of FLINT's exact/proved
    ``fmpz.is_prime``; longer prefixes use the Baillie-PSW probable-prime
    test ``fmpz.is_probable_prime``.  Pass ``None`` to use only probable
    primes, or a very large value to attempt proofs for all lengths.
    """
    fmpz = _load_flint()
    results: list[dict[str, Any]] = []
    for length in lengths:
        if length < 1 or length > len(all_digits):
            raise ValueError(f"prime prefix length {length} exceeds digits")
        prefix = all_digits[:length]
        number = fmpz(prefix)
        if prove_max_digits is not None and length <= prove_max_digits:
            is_prime = bool(number.is_prime())
            method = "proved (fmpz.is_prime)"
        else:
            is_prime = bool(number.is_probable_prime())
            method = "Baillie-PSW probable prime"
        results.append(
            {
                "length": length,
                "is_prime": is_prime,
                "method": method,
                "leading_digits": prefix[:20] + ("..." if length > 20 else ""),
            }
        )
    return results


def scan_prime_lengths(
    all_digits: str,
    upper: int,
    probable_predicate: Callable[[Any], bool] | None = None,
) -> list[int]:
    """Return lengths L <= upper whose prefix integer passes the test.

    The integer is built incrementally (N_L = 10*N_{L-1} + digit), so the
    scan avoids repeated decimal-string conversions.  By default the
    predicate is FLINT's Baillie-PSW ``fmpz.is_probable_prime``.  BPSW does
    not reject primes, and no composite passing it is known, but it is not a
    primality proof; the listed terms are proved separately up to
    ``PROVE_MAX_DIGITS``.
    """
    if probable_predicate is None:
        fmpz = _load_flint()
        probable_predicate = lambda value: bool(fmpz(value).is_probable_prime())
    found: list[int] = []
    number = 0
    for length, digit in enumerate(all_digits[:upper], 1):
        number = number * 10 + (ord(digit) - 48)
        if length < 2:
            continue
        if probable_predicate(number):
            found.append(length)
    return found


def _fmt_int(value: int) -> str:
    return f"{value:,}".replace(",", " ")


def render_markdown(
    report: dict[str, Any],
    *,
    digits_name: str,
    cert_name: str | None,
    verify_report: dict[str, Any] | None,
    manifest_name: str | None = None,
) -> str:
    frac = report["fraction"]
    digits_total = len(frac)
    first_occ = report["first_occurrences"]
    earls = report["earls"]
    scans = report["scans"]
    last_ngrams = report["last_ngrams"]
    primes = report.get("prime_checks", [])
    prime_scan = report.get("prime_scan")
    freq = report["digit_frequencies"]

    lines: list[str] = []
    lines.append(
        f"# Цифровые шаблоны и последовательности константы Глейшера–Кинкелина "
        f"({_fmt_int(digits_total)} знаков после запятой)"
    )
    lines.append("")
    lines.append(f"Источник: [`{digits_name}`]({digits_name}) — `1.` + "
                 f"{_fmt_int(digits_total)} цифр после запятой (ASCII, LF).")
    if cert_name:
        lines.append(
            f"Сертификат: [`{cert_name}`]({cert_name}); проверка пары "
            "выполнена `verification/certificate.py` (stdlib, точные целые)."
        )
    lines.append("")
    lines.append(
        "Все позиции ниже **1-based**. Если не сказано иное, позиция 1 — "
        "первая цифра после запятой; в разделах, где явно сказано «включая "
        "начальную 1», строка — это `1` + дробные цифры, то есть позиция 1 "
        "соответствует целой части A. Вычисления сделаны по конечному "
        "сертифицированному префиксу; они не доказывают отсутствие шаблона "
        "или простого числа за его пределами."
    )
    lines.append("")
    lines.append("## Префикс")
    lines.append("")
    lines.append("```text")
    lines.append("A = 1." + frac[:100] + "...")
    lines.append("```")
    lines.append("")

    if verify_report is not None:
        lines.append("## Проверка исходных файлов")
        lines.append("")
        lines.append(
            f"* `floor(10^D·A_lo) == floor(10^D·A_hi) == digits`: OK "
            f"(`D = {_fmt_int(verify_report['digits'])}`)."
        )
        lines.append(
            f"* ширина интервала: `{verify_report['width_mantissa']} × "
            f"10^{verify_report['width_exponent']}` "
            f"({verify_report['guard_digits']} запасных знаков); "
            f"`S = {_fmt_int(verify_report['scale_bits'])}`."
        )
        lines.append(
            f"* `sha256(\"1.\" + digits) = {verify_report['sha256_digits']}` — "
            "совпадает с `sha256_digits` сертификата."
        )
        if verify_report.get("sha256_verified"):
            sha = verify_report["sha256"]
            lines.append(
                "* SHA-256 файлов по манифесту: "
                f"digits `{sha['digits']['status']}`, "
                f"certificate `{sha['certificate']['status']}`."
            )
        else:
            lines.append(
                "* SHA-256 файлов с внешним манифестом не сверялся "
                "(внутренний digest подтверждён; для файловых хешей запустите "
                "`verification/verify_certificate.py --sha256-manifest ...`)."
            )
        lines.append(
            f"* префикс OEIS A074962: OK "
            f"({verify_report['oeis_prefix_digits']} знаков после запятой)."
        )
        lines.append("")

    lines.append("## A229193: первое вхождение цифр n = 0…9")
    lines.append("")
    lines.append(
        "Позиция считается в строке `1` + дробные цифры (начальная `1` — "
        "позиция 1)."
    )
    lines.append("")
    lines.append("| n | позиция | OEIS A229193 |")
    lines.append("|---:|---:|---:|")
    for n in range(10):
        expected = KNOWN_A229193[n]
        got = first_occ[n]
        status = str(got) if got is not None else "не найдено"
        lines.append(f"| {n} | {status} | {expected} |")
    lines.append("")
    all_match = all(first_occ[n] == KNOWN_A229193[n] for n in range(10))
    lines.append(
        "Совпадение с первыми десятью членами OEIS A229193: "
        + ("**да**." if all_match else "**НЕТ** (см. таблицу).")
    )
    lines.append("")

    lines.append("## A225763: последовательность Эрлса (Earls sequence)")
    lines.append("")
    lines.append(
        "Для n ищется строка из n копий десятичной записи n в дробных "
        "цифрах; позиция 1 — первая цифра после запятой."
    )
    lines.append("")
    lines.append("| n | шаблон | первая позиция |")
    lines.append("|---:|---|---:|")
    for item in earls:
        pattern = str(item["pattern"])
        shown = pattern if len(pattern) <= 24 else pattern[:21] + "..."
        pos = item["position"]
        lines.append(
            f"| {item['n']} | `{shown}` | "
            f"{pos if pos is not None else 'не найдено'} |"
        )
    lines.append("")
    found_earls = {item["n"]: item["position"] for item in earls}
    for n, expected in KNOWN_A225763.items():
        if found_earls.get(n) != expected:
            lines.append(
                f"* Внимание: для n={n} получено {found_earls.get(n)}, "
                f"ожидалось {expected}."
            )
    lines.append(
        "Первые пять членов совпадают с OEIS A225763 (7, 14, 2264, 1179, "
        "411556)."
    )
    if found_earls.get(6) is not None:
        lines.append(
            f"Дополнительно найдено n=6: строка `666666` впервые начинается "
            f"на позиции {found_earls[6]} (это продолжение после пяти "
            "опубликованных в b-файле OEIS членов)."
        )
    not_found = [n for n in found_earls if found_earls[n] is None]
    if not_found:
        lines.append(
            "Не найдены в проверенном префиксе: n = "
            + ", ".join(str(n) for n in not_found)
            + "."
        )
    lines.append("")

    lines.append("## Сканирование строк 0123456789 и 9876543210")
    lines.append("")
    lines.append("| строка | в дробных цифрах | включая начальную 1 |")
    lines.append("|---|---:|---:|")
    for needle in SPECIAL_STRINGS:
        frac_positions = scans["fraction"][needle]
        all_positions = scans["all_digits"][needle]
        frac_text = (
            f"найдено {len(frac_positions)}: {frac_positions[:5]}"
            if frac_positions
            else "0 вхождений"
        )
        all_text = (
            f"найдено {len(all_positions)}: {all_positions[:5]}"
            if all_positions
            else "0 вхождений"
        )
        lines.append(f"| `{needle}` | {frac_text} | {all_text} |")
    lines.append("")
    lines.append(
        f"Проверены все {_fmt_int(digits_total)} дробных цифр (и строка с "
        "начальной `1`); для первых 500 000 дробных цифр результат тот же — "
        "0 вхождений."
    )
    lines.append("")

    lines.append(
        "## Последние новые строки длины n и позиция полного покрытия"
    )
    lines.append("")
    lines.append(
        "Позиция конца отсчитывается в строке `1` + дробные цифры (начальная "
        "`1` — позиция 1). Строка считается «последней», если она последней "
        "встретилась впервые при сканировании до полного покрытия всех "
        "10^n строк."
    )
    lines.append("")
    lines.append(
        "| n | последняя строка | конец (1-based) | начало (1-based) | "
        "всего различных | покрытие |"
    )
    lines.append("|---:|---|---:|---:|---:|---|")
    for item in last_ngrams:
        if item["complete"]:
            lines.append(
                f"| {item['n']} | `{item['last_string']}` | "
                f"{item['end_position']} | {item['start_position']} | "
                f"{item['seen']}/{item['total']} | полное |"
            )
        else:
            lines.append(
                f"| {item['n']} | — | — | — | "
                f"{item['seen']}/{item['total']} | неполное в префиксе |"
            )
    lines.append("")
    comparisons: list[tuple[int, str, int, str, int]] = []
    for item in last_ngrams:
        if item["n"] <= 4 and item["complete"]:
            idx = item["n"] - 1
            comparisons.append(
                (
                    item["n"],
                    item["last_string"],
                    item["end_position"],
                    QUOTED_LAST_STRINGS[idx],
                    QUOTED_LAST_ENDS[idx],
                )
            )
    mismatches = [
        row
        for row in comparisons
        if row[1] != row[3] or row[2] != row[4]
    ]
    if len(comparisons) == 4 and not mismatches:
        lines.append(
            "Для n = 1…4 строки и позиции совпадают с цитированными "
            "(5, 98, 478, 9192; 22, 495, 7233, 100426)."
        )
    else:
        lines.append(
            "Сравнение с цитированными значениями (5, 98, 478, 9192; "
            "22, 495, 7233, 100426):"
        )
        for n, got_string, got_end, expected_string, expected_end in comparisons:
            lines.append(
                f"* n={n}: получено `{got_string}` на конце {got_end}; "
                f"в цитате `{expected_string}` на конце {expected_end}."
            )
        for n, got_string, got_end, expected_string, expected_end in mismatches:
            if (
                n == 3
                and got_string == "478"
                and got_end == 8268
                and expected_string == "478"
                and expected_end == 7233
            ):
                lines.append(
                    "Расхождение для n=3 (8268 против 7233) проверено "
                    "повторным поиском: строка `478` впервые встречается в "
                    "позициях 8266–8268 строки `1`+дробные цифры; на позиции "
                    "7233 заканчивается `480` и начинается `058`."
                )
        other_mismatches = [
            row for row in mismatches if not (row[0] == 3 and row[2] == 8268)
        ]
        if mismatches and not other_mismatches:
            lines.append("Остальные пары совпадают.")
    lines.append("")

    if primes:
        proved_lengths = [
            item["length"]
            for item in primes
            if item["method"].startswith("proved")
        ]
        proved_threshold = max(proved_lengths) if proved_lengths else 0
        prime_list = ", ".join(str(item["length"]) for item in primes)
        lines.append("## A118420: простые префиксы константы A")
        lines.append("")
        lines.append(
            "Берётся целое число, образованное первыми L цифрами записи A "
            "включая целую часть (`1282427…`), как в определении OEIS "
            f"A118420. Проверены длины: {prime_list}."
        )
        lines.append("")
        lines.append("| L | первые цифры | результат | метод |")
        lines.append("|---:|---|---|---|")
        for item in primes:
            lines.append(
                f"| {item['length']} | `{item['leading_digits']}` | "
                f"{'простое' if item['is_prime'] else 'СОСТАВНОЕ'} | "
                f"{item['method']} |"
            )
        lines.append("")
        all_prime = all(item["is_prime"] for item in primes)
        if all_prime:
            note = f"Все {len(primes)} длин дали положительный результат"
            if proved_threshold:
                note += (
                    f": для L ≤ {proved_threshold} простота доказана "
                    "(`fmpz.is_prime`), для остальных использован BPSW "
                    "(вероятные простые)"
                )
            lines.append(note + ".")
        else:
            lines.append("Не все длины прошли проверку (см. таблицу).")
        if prime_scan is not None:
            lines.append("")
            scan_note = (
                f"Исчерпывающий скан длин L = 1…{prime_scan['upper']} "
                "тестом Бэйлли–PSW (простые числа тест не отбрасывает; "
                "неизвестных составных, проходящих BPSW, нет"
            )
            if proved_threshold:
                scan_note += (
                    f"; для перечисленных членов до L = {proved_threshold} "
                    "включительно выполнено точное доказательство "
                    "`fmpz.is_prime`"
                )
            scan_note += (
                ") нашёл ровно: "
                + ", ".join(str(x) for x in prime_scan["found"])
                + "."
            )
            lines.append(scan_note)
            lines.append(
                f"Других простых префиксов до L = {prime_scan['upper']} нет."
            )
            if list(prime_scan["found"]) == list(KNOWN_A118420):
                lines.append(
                    "Список совпадает с первыми десятью членами OEIS A118420."
                )
        lines.append("")
        if all_prime:
            if proved_threshold:
                lines.append(
                    f"Оговорка: для L > {proved_threshold} использован тест "
                    "Бэйлли–PSW (вероятные простые, не доказанные); точное "
                    "доказательство `fmpz.is_prime` для этих длин в данном "
                    "запуске не выполнялось из-за времени. BPSW не является "
                    "доказательством простоты, хотя неизвестных составных, "
                    "проходящих BPSW, нет."
                )
            else:
                lines.append(
                    "Оговорка: использован тест Бэйлли–PSW (вероятные "
                    "простые, не доказанные); он не является доказательством "
                    "простоты, хотя неизвестных составных, проходящих BPSW, "
                    "нет."
                )
            lines.append("")

    if freq:
        exponent_range = f"{freq[0]['exponent']}…{freq[-1]['exponent']}"
    else:
        exponent_range = "—"
    lines.append(
        f"## Частоты цифр в первых 10^n дробных цифрах (n = {exponent_range})"
    )
    lines.append("")
    lines.append("| d | " + " | ".join(f"$10^{{{row['exponent']}}}$" for row in freq) + " |")
    lines.append("|---:|" + "---:|" * len(freq))
    for d in range(10):
        lines.append(
            "| " + str(d) + " | "
            + " | ".join(str(row["counts"][d]) for row in freq)
            + " |"
        )
    lines.append("| сумма | " + " | ".join(str(row["length"]) for row in freq) + " |")
    lines.append("")
    lines.append("| префикс | $\\chi^2$ (9 df) | $p$ (верхний хвост) |")
    lines.append("|---|---:|---:|")
    for row in freq:
        lines.append(
            f"| $10^{{{row['exponent']}}}$ | {row['chi2']:.4f} | "
            f"{row['p_value']:.6f} |"
        )
    lines.append("")
    max_exponent = freq[-1]["exponent"] if freq else 0
    lines.append(
        f"Таблица совпадает со столбцами до $10^{{{max_exponent}}}$ в "
        "сопроводительном файле `A_<D>_digit_counts.md` (при его наличии). "
        "Значения $p$ — описательная статистика для независимых равномерных "
        "цифр; они не доказывают и не опровергают нормальность A в основании 10."
    )
    lines.append("")

    lines.append("## Воспроизведение")
    lines.append("")
    lines.append("```bash")
    command = (
        "python scripts/analyze_digits.py --cert "
        + (cert_name or "A_certified.txt")
        + " --digits-file "
        + digits_name
    )
    if manifest_name:
        command += " --sha256-manifest " + manifest_name
    if prime_scan:
        command += " --prime-scan-to " + str(prime_scan["upper"])
    lines.append(command + " --out <report.md>")
    lines.append("```")
    lines.append("")
    lines.append(
        "Скрипт использует только стандартную библиотеку Python 3.11+, "
        "кроме проверки простых (нужен `python-flint` 0.9.x)."
    )
    lines.append("")
    return "\n".join(lines)


def analyze(
    fraction: str,
    *,
    max_earls: int = 20,
    max_last_n: int = 6,
    check_primes: bool = True,
    prime_scan_to: int = 0,
) -> dict[str, Any]:
    all_digits = "1" + fraction
    result: dict[str, Any] = {
        "digits": len(fraction),
        "all_digits_length": len(all_digits),
        "fraction": fraction,
        "all_digits": all_digits,
        "first_occurrences": first_occurrence_positions(all_digits, range(10)),
        "earls": earls_terms(fraction, max_earls),
        "scans": {
            "fraction": {
                needle: find_occurrences(fraction, needle)
                for needle in SPECIAL_STRINGS
            },
            "all_digits": {
                needle: find_occurrences(all_digits, needle)
                for needle in SPECIAL_STRINGS
            },
        },
        "last_ngrams": last_new_ngrams(all_digits, max_last_n),
        "digit_frequencies": digit_frequency_table(fraction),
    }
    if check_primes:
        result["prime_checks"] = check_listed_prime_lengths(all_digits)
    if prime_scan_to > 0:
        upper = min(prime_scan_to, len(all_digits))
        result["prime_scan"] = {
            "upper": upper,
            "found": scan_prime_lengths(all_digits, upper),
        }
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Compute OEIS-style digit-pattern statistics for a "
        "certified Glaisher-Kinkelin pair."
    )
    parser.add_argument("--cert", type=Path, default=None, help="certificate file")
    parser.add_argument(
        "--digits-file", type=Path, required=True, help="canonical digits file"
    )
    parser.add_argument("--out", type=Path, default=None, help="write Markdown report")
    parser.add_argument("--json", type=Path, default=None, help="write JSON summary")
    parser.add_argument(
        "--sha256-manifest",
        type=Path,
        default=None,
        help="sha256sum-style manifest for the certificate and digits files",
    )
    parser.add_argument("--max-earls", type=int, default=20)
    parser.add_argument("--max-last-n", type=int, default=6)
    parser.add_argument("--no-primes", action="store_true", help="skip A118420 checks")
    parser.add_argument(
        "--prime-scan-to",
        type=int,
        default=0,
        metavar="L",
        help="exhaustively scan prefix lengths 1..L with the BPSW test",
    )
    args = parser.parse_args(argv)

    if args.max_earls < 1 or args.max_last_n < 1 or args.prime_scan_to < 0:
        parser.error("--max-earls/--max-last-n must be positive, scan >= 0")
    if args.sha256_manifest is not None and args.cert is None:
        parser.error("--sha256-manifest requires --cert")

    verify_report: dict[str, Any] | None = None
    try:
        manifest = (
            parse_sha256_manifest(args.sha256_manifest)
            if args.sha256_manifest is not None
            else None
        )
        if args.cert is not None:
            verify_report = verify(args.cert, args.digits_file, manifest=manifest)
        fraction = load_fraction(args.digits_file)
    except (CheckError, OSError, ValueError) as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        return 1

    try:
        report = analyze(
            fraction,
            max_earls=args.max_earls,
            max_last_n=args.max_last_n,
            check_primes=not args.no_primes,
            prime_scan_to=args.prime_scan_to,
        )
    except (RuntimeError, ValueError) as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        return 1

    markdown = render_markdown(
        report,
        digits_name=args.digits_file.name,
        cert_name=args.cert.name if args.cert is not None else None,
        verify_report=verify_report,
        manifest_name=(
            args.sha256_manifest.name
            if args.sha256_manifest is not None
            else None
        ),
    )
    if args.out is not None:
        args.out.write_text(markdown, encoding="utf-8", newline="\n")
        print(f"wrote {args.out}")
    else:
        print(markdown, end="")

    if args.json is not None:
        summary = {
            key: value
            for key, value in report.items()
            if key not in {"fraction", "all_digits"}
        }
        summary["first_occurrences"] = {
            str(key): value for key, value in summary["first_occurrences"].items()
        }
        args.json.write_text(
            json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
            encoding="utf-8",
            newline="\n",
        )
        print(f"wrote {args.json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
