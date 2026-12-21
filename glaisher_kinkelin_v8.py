#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Строгое интервальное вычисление постоянной Глейшера—Кинкелина A (v8).

    v8: если полная таблица коэффициентов помещается в RAM, хвостовая
    рекуррентность считается один раз для всех простых, после чего точные
    целые коэффициенты сериализуются в общую память и логарифмы суммируются
    параллельно. При недостатке памяти автоматически используется блочный
    режим v7. Математические формулы и интервальные оценки не изменены.

Зависимость: python-flint 0.9.x (модуль flint).  Необязательно: psutil
(только для более точного определения свободной памяти).

Использование (все ресурсы подбираются автоматически):
    python glaisher_kinkelin_v8.py 100000
    python glaisher_kinkelin_v8.py 2000000 --out-prefix A_2000000
    python glaisher_kinkelin_v8.py --self-test

Необязательные переопределения авто-режима:
    --workers N      число процессов (по умолчанию: число ядер CPU)
    --memory-gb X    ОБЩИЙ бюджет RAM на все процессы (по умолчанию: 80% свободной)
    --out-prefix P   префикс выходных файлов (по умолчанию A_<digits>)

v8 сохраняет математические формулы и доказанные оценки v7. Оптимизировано
планирование памяти и исполнение коэффициентной суммы. Формат результата:
два канонических ASCII/LF-файла (соглашение проекта Golomb–Dickman):

    <prefix>_certified.txt — интервальный сертификат: версия, параметры
                             плана, точные dyadic-границы A_lo, A_hi,
                             доказанные бюджеты ошибок и SHA-256 цифр;
    <prefix>_digits.txt     — одна строка `1.<D цифр>`.

Проверка без python-flint:
    python verification/verify_certificate.py \
        --cert A_2000000_certified.txt --digits-file A_2000000_digits.txt \
        --sha256-manifest SHA256SUMS.txt

=============================== МАТЕМАТИКА ===================================

  A = exp( (γ + ln 2π)/12 − ζ'(2) / (2π²) ),
  ζ'(2) = 2·η'(2) − (π²/6)·ln 2          (η — функция Дирихле, η(s)=(1−2^(1−s))ζ(s)).

Производную η'(2) считаем по формуле Борвейна (с оценкой остатка |γ'_n(2)|):

  η'_n(2) = Σ_{m=2..n} (−1)^m · w_m · ln(m) / m²,
  w_m     = (Σ_{k=m..n} u_k) / d_n,      d_n = Σ_{k=0..n} u_k = T_n(3),
  u_0 = 1,  u_k = u_{k−1} · 2(n+k−1)(n−k+1) / (k(2k−1)).

Граница остатка (теорема Борвейна; см. также Fungrim e37535).  Для n ≥ 1
и Re s ≥ 1/2 (s ≠ 1), где d(k) = Σ_{i=0}^k u_i — частичная сумма,
а d(n) = d_n = Σ_{i=0}^n u_i, имеем

  γ_n(s) := η(s) − (1/d_n) Σ_{k=0}^{n−1} (−1)^k (d_n − d(k)) / (k+1)^s,
  |γ_n(s)| ≤ 3·(1 + 2|Im s|)·exp(π|Im s|/2) / (3+√8)^n.

(Подстановка m=k+1 даёт в точности w_m = (d_n−d_{m−1})/d_n.)
Дифференцируя по s в s=2 по интегральной формуле Коши на окружности
|s−2| = ρ = 1/2 (на ней Re s ≥ 3/2 > 1/2 и |Im s| ≤ 1/2):

  |γ'_n(2)| = |(1/(2πi)) ∮ γ_n(s)/(s−2)² ds| ≤ (1/ρ)·max_{|s−2|=ρ}|γ_n(s)|.

Функция (1+2t)exp(πt/2) возрастает при t ≥ 0, поэтому при |Im s| ≤ 1/2
max |γ_n(s)| ≤ 3·(1+1)·exp(π/4)/(3+√8)^n = 6·exp(π/4)/(3+√8)^n.
С множителем 1/ρ = 2 получаем

  |γ'_n(2)| ≤ 12·exp(π/4)·(3+√8)^(-n).

Это и есть константа в tail_exponent().

Так как ln m = Σ_{p^e ‖ m} e·ln p, сумму собираем по ПРОСТЫМ:

  η'_n(2) = Σ_{p ≤ n} T_p · ln p,   T_p = Σ_{m: p | m} v_p(m) · (−1)^m · w_m / m².

Это даёт π(n) логарифмов вместо n.  Коэффициенты T_p хранятся как целые
числа в масштабе 2^P (фиксированная точка).

============================== КАК УСТРОЕН КОД ===============================

  1. План (make_plan): по числу цифр автоматически подбираются n (число
     членов) и P (масштаб фикс. точки) из доказанных оценок остатка Борвейна
     и ошибки фиксированной точки; рабочая точность Arb выбирается с большим
     запасом, а достаточность её радиуса проверяется в рантайме
     (radius_at_most_pow2 в accumulate_block), а не предполагается.
  2. d_n = T_n(3) считается точно, быстрым удвоением Чебышёва.
  3. Простые ≤ n хранятся компактно (array('I')). Планировщик оценивает RAM.
     Если хватает места, все T_p вычисляются одним обратным проходом m=n…1;
     иначе используется блочный режим, ограниченный бюджетом RAM.
  4. В однопроходном режиме точные fmpz-коэффициенты кодируются без округления
     в общей памяти, затем процессы параллельно считают Σ T_p·ln p.
     В блочном режиме каждый процесс считает свой блок и его логарифмы.
     SPF разделяется между процессами через shared memory, а не копируется.
  5. Итог собирается в Arb-шар, из его точных границ берутся цифры.
  6. Результат пишется двумя файлами: сертификатом с dyadic-границами и
     отдельным файлом цифр; целостность связывает sha256_digits.

Все шаги, влияющие на доказательство включения, выполняются либо точно на
целых числах, либо интервально через Arb.  Число цифр сертифицируется только
тогда, когда обе границы итогового шара дают одинаковое округление вниз.
"""

from __future__ import annotations

import argparse
import atexit
import gc
import hashlib
import math
import multiprocessing as mp
import os
import sys
import time
from array import array
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import shared_memory
from dataclasses import dataclass
from itertools import compress

try:
    from flint import arb, ctx, fmpz
except ImportError as exc:
    raise SystemExit(
        "Не найден python-flint. Установите:\n"
        "    python -m pip install python-flint\n"
        "Рекомендуется python-flint 0.9.x."
    ) from exc

# Строки длиной в миллионы цифр: снимаем ограничение Python на int<->str.
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

VERSION = "glaisher_v8"
CERTIFICATE_FORMAT = "glaisher_certificate_v1"

# --------------------------------------------------------------------------
# Константы
# --------------------------------------------------------------------------

# Рациональные ВЕРХНИЕ оценки логарифмов (для целочисленных границ):
#   log2(10)     = 3.32192809488736234... < 3.321928094887363
#   log2(3+√8)   = 2.54310608...          < 2.5432
LOG2_10_UP = (3_321_928_094_887_363, 10**15)
LOG2_BASE_UP = (25_432, 10_000)

# Запас бит сверх ceil(D·log2 10): вероятность «неудачной границы цифры» ~2^-32.
# Если всё же не повезло, compute() повторяется с +64 битами (см. main()).
DIGIT_GUARD_BITS = 32
RETRY_EXTRA_BITS = 64
MAX_ATTEMPTS = 4

# Запас рабочей точности Arb сверх P. Эвристически радиус накопленной суммы
# растёт примерно как 5·n·2^-w, а нужно ≤ 2^-(P+4); но это только ориентир для
# выбора w, а не доказательство.  Берём +128 с большим запасом; фактический
# инвариант rad(W_m) ≤ 2^-(P+4) проверяется в accumulate_block() на каждом
# прогоне через radius_at_most_pow2(), и при нарушении расчёт останавливается.
WORK_GUARD_BITS = 128

# Минимальное n (чтобы у любого блока были простые и формулы были невырожденными).
MIN_TERMS = 8

# Ниже этого числа цифр процессы запускать невыгодно: spawn дороже расчёта.
PARALLEL_MIN_DIGITS = 5000

# Какую долю свободной RAM берём, и какая её часть идёт под таблицы T_p
# (остальное — решето, временные объекты Python/FLINT).
MEMORY_SHARE_OF_FREE = 0.80
TABLE_SHARE = 0.75
FALLBACK_MEMORY_BYTES = 4 << 30

PROGRESS_INTERVAL_SECONDS = 30.0
# Как часто (по m) в горячем цикле проверять радиус шара и время: 2^12 шагов.
CHECK_MASK = (1 << 12) - 1

# Первые знаки A (OEIS A074962) для быстрой самопроверки результата.
OEIS_PREFIX = (
    "1.2824271291006226368753425688697917277676889273250011920637400217"
    "404063088588264611297364919582023743942064612"
)

ZERO = fmpz(0)


def say(*parts) -> None:
    """print с немедленным сбросом буфера (важно для длинных расчётов и логов)."""
    print(*parts, flush=True)


def fmt_time(seconds: float) -> str:
    """Человекочитаемая длительность: с / мин / ч."""
    if seconds < 90:
        return f"{seconds:.1f} с"
    if seconds < 5400:
        return f"{seconds / 60:.1f} мин"
    return f"{seconds / 3600:.2f} ч"


# ==========================================================================
# 1. Ресурсы: автоматическое определение CPU и RAM
# ==========================================================================

def cpu_count() -> int:
    """Число доступных процессу ядер (учитывает affinity/cgroup-ограничения Linux)."""
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except AttributeError:  # Windows / macOS
        return max(1, os.cpu_count() or 1)


def _read_int(path: str):
    """Читает целое из файла (cgroup); None, если файла нет или там «max»."""
    try:
        with open(path, encoding="ascii") as stream:
            text = stream.read().strip()
        return int(text) if text.isdigit() else None
    except OSError:
        return None


def available_memory_bytes() -> int:
    """Оценка свободной оперативной памяти в байтах (без обязательных зависимостей).

    Порядок источников: psutil → /proc/meminfo (Linux) → WinAPI (Windows) →
    половина физической памяти (прочие ОС).  Дополнительно учитывается
    лимит контейнера (cgroup v2/v1).  При полной неудаче — 4 ГиБ.
    """
    available = None
    try:
        import psutil  # необязательная зависимость
        available = int(psutil.virtual_memory().available)
    except Exception:
        pass

    if available is None and sys.platform.startswith("linux"):
        try:
            with open("/proc/meminfo", encoding="ascii") as stream:
                for line in stream:
                    if line.startswith("MemAvailable:"):
                        available = int(line.split()[1]) * 1024  # kB -> байты
                        break
        except (OSError, ValueError):
            pass

    if available is None and sys.platform == "win32":
        try:
            import ctypes

            class _MemoryStatus(ctypes.Structure):
                _fields_ = [
                    ("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong),
                    ("ullTotalPhys", ctypes.c_ulonglong),
                    ("ullAvailPhys", ctypes.c_ulonglong),
                    ("ullTotalPageFile", ctypes.c_ulonglong),
                    ("ullAvailPageFile", ctypes.c_ulonglong),
                    ("ullTotalVirtual", ctypes.c_ulonglong),
                    ("ullAvailVirtual", ctypes.c_ulonglong),
                    ("sullAvailExtendedVirtual", ctypes.c_ulonglong),
                ]

            status = _MemoryStatus()
            status.dwLength = ctypes.sizeof(_MemoryStatus)
            if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status)):
                available = int(status.ullAvailPhys)
        except Exception:
            pass

    if available is None and hasattr(os, "sysconf"):
        try:  # macOS и прочие: свободную не узнать, берём половину физической
            available = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") // 2
        except (ValueError, OSError):
            pass

    # В контейнерах нужен остаток лимита, а не сам лимит: старый расчёт
    # мог считать уже занятую память свободной и завышать RAM-бюджет.
    cgroup_pairs = (
        ("/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory.current"),
        ("/sys/fs/cgroup/memory/memory.limit_in_bytes",
         "/sys/fs/cgroup/memory/memory.usage_in_bytes"),
    )
    for limit_path, usage_path in cgroup_pairs:
        limit = _read_int(limit_path)
        usage = _read_int(usage_path)
        if limit is not None and limit < (1 << 60):
            remaining = max(0, limit - (usage or 0))
            available = remaining if available is None else min(available, remaining)
            break

    return available if available is not None else FALLBACK_MEMORY_BYTES


@dataclass(frozen=True)
class Resources:
    """Выбранные ресурсы запуска (всё определяется автоматически)."""
    workers: int          # число процессов-вычислителей
    threads: int          # потоков FLINT на один процесс
    memory_bytes: int     # ОБЩИЙ бюджет RAM на все процессы


def choose_resources(digits: int, workers: int | None = None,
                     memory_gb: float | None = None) -> Resources:
    """Подбирает процессы/потоки/память; явные аргументы переопределяют авто-режим.

    * Узкое место при больших D — сумма Σ T_p·ln p (π(n) логарифмов по P бит);
      она делится по блокам между процессами почти без потерь, поэтому
      процессов берём столько, сколько ядер.
    * Потоки FLINT = ядра/процессы, чтобы суммарно не превысить число ядер.
    * Память: 80% свободной (или значение --memory-gb), делится между процессами.
    """
    cpus = cpu_count()
    if workers is None:
        workers = cpus if digits >= PARALLEL_MIN_DIGITS else 1
    if memory_gb is not None:
        memory_bytes = int(memory_gb * (1 << 30))
    else:
        memory_bytes = int(available_memory_bytes() * MEMORY_SHARE_OF_FREE)
    return Resources(workers=workers, threads=max(1, cpus // workers),
                     memory_bytes=memory_bytes)


# ==========================================================================
# 2. План вычисления: доказанный бюджет ошибки и автоподбор параметров
# ==========================================================================

@dataclass(frozen=True)
class Plan:
    """Все числовые параметры расчёта в одном месте (передаётся между функциями).

    Гарантия: для 2(tail+fixed) ≤ 2^-bits достаточно min(tail_exp, fixed_exp) ≥ bits+2,
    что make_plan и обеспечивает.
    """
    digits: int        # сколько цифр после запятой сертифицируем
    bits: int          # требуемая точность ζ'(2): ошибка ≤ 2^-bits
    n: int             # число членов формулы Борвейна
    precision: int     # P: коэффициенты T_p — целые в масштабе 2^P
    work_prec: int     # рабочая точность Arb (мантисса шаров), > P
    tail_exp: int      # |γ'_n(2)| < 2^-tail_exp   (остаток ряда Борвейна)
    fixed_exp: int     # ошибка фикс. точки < 2^-fixed_exp (в единицах η')

    @property
    def radius_bits(self) -> int:
        """Радиус шара w_m обязан быть ≤ 2^-radius_bits (см. accumulate_block)."""
        return self.precision + 4

    @property
    def zeta_error_exp(self) -> int:
        """Аналитическая ошибка: |ζ'(2)−ζ'_n(2)| ≤ 2·(2^-tail + 2^-fixed)
        ≤ 2^-zeta_error_exp.  Округления Arb в raw_sum сюда не входят —
        они уже содержатся в самом шаре raw_sum и проверяются в decimal_digits.
        """
        return min(self.tail_exp, self.fixed_exp) - 2


def required_bits(digits: int) -> int:
    """ceil(digits·log2(10)) (с верхней оценкой log2 10) плюс запас на границы цифр."""
    num, den = LOG2_10_UP
    return -(-digits * num // den) + DIGIT_GUARD_BITS


def tail_exponent(n: int) -> int:
    """Целое e, для которого доказано |γ'_n(2)| ≤ 2^-e.

    Доказательство константы.  По теореме Борвейна (P. Borwein, An efficient
    algorithm for the Riemann zeta function, CMS Conf. Proc. 27 (2000), 29–34;
    формулировка Fungrim e37535) для n ≥ 1 и Re s ≥ 1/2, s ≠ 1:
        |γ_n(s)| ≤ 3·(1+2|Im s|)·exp(π|Im s|/2)/(3+√8)^n,
    где γ_n(s) = η(s) − (1/d_n)Σ_{k=0}^{n−1}(−1)^k(d_n−d(k))/(k+1)^s.
    На окружности |s−2| = ρ = 1/2 имеем Re s ≥ 3/2 и |Im s| ≤ 1/2.
    Функция (1+2t)exp(πt/2) возрастает при t ≥ 0, откуда
        max_{|s−2|=1/2} |γ_n(s)| ≤ 6·exp(π/4)/(3+√8)^n.
    По интегральной формуле Коши для производной (γ_n аналитична):
        |γ'_n(2)| = |(1/(2πi))∮ γ_n(s)/(s−2)² ds|
                   ≤ (1/ρ)·max|γ_n(s)| = 2·6·exp(π/4)/(3+√8)^n
                   = 12·exp(π/4)·(3+√8)^(-n).
    Правая часть считается интервально (Arb, 128 бит): neg_log2 содержит
    точное значение −log2(12·exp(π/4)·(3+√8)^(-n)); lower() ≤ точного
    значения, а сдвиг >> округляет вниз, поэтому e ≤ −log2(правой части)
    и, значит, 2^-e ≥ правая часть ≥ |γ'_n(2)|.
    """
    old_prec = int(ctx.prec)
    try:
        ctx.prec = 128
        base = 3 + arb(8).sqrt()
        constant = 12 * (arb.pi() / 4).exp()
        neg_log2 = (n * base.log() - constant.log()) / arb.const_log2()
        man, exp = neg_log2.lower().man_exp()
        man, exp = int(man), int(exp)
        return man << exp if exp >= 0 else man >> -exp  # >> округляет вниз
    finally:
        ctx.prec = old_prec


def minimal_terms(target_exp: int) -> int:
    """Минимальное n ≥ MIN_TERMS, для которого tail_exponent(n) ≥ target_exp.

    Старт — оценка в float, затем точная доводка по tail_exponent (±несколько
    шагов).  Доказательность не опирается на монотонность округлённого
    tail_exponent: первый цикл увеличивает n до выполнения условия, а второй
    уменьшает n только если tail_exponent(n−1) ≥ target_exp, поэтому у
    итогового n всегда tail_exponent(n) ≥ target_exp.  Монотонность нужна
    лишь для того, чтобы это n было минимальным.
    """
    base_log2 = math.log2(3.0 + math.sqrt(8.0))
    const_log2 = math.log2(12.0) + math.pi / 4.0 / math.log(2.0)
    n = max(MIN_TERMS, math.ceil((target_exp + const_log2) / base_log2))
    while tail_exponent(n) < target_exp:
        n += 1
    while n > MIN_TERMS and tail_exponent(n - 1) >= target_exp:
        n -= 1
    return n


def fixed_point_penalty(n: int) -> int:
    """Сколько бит P «съедает» накопленная ошибка округлений фикс. точки.

    Для пары (m, p) ошибка округления в масштабе 2^P равна
        v_p(m)·(X_m/m² − ⌊q_m/m²⌋) < 2·v_p(m),
    поскольку 0 ≤ X_m/m² − ⌊q_m/m²⌋ < 2 (см. accumulate_block).  При
    суммировании с весом ln p вклад члена m равен
        Σ_{p | m} ln p · 2·v_p(m) = 2·ln m
    (множитель v_p(m) в докстринге прежней версии был скрыт, но в коде он
    учитывается как exponent).  Поэтому ошибка η' после деления на 2^P:
        E_fp < 2·2^-P · Σ_{m=2..n} ln m
             ≤ 2·2^-P · n·ln n
             < 2^-P · 1.4·n·bitlen(n)
    (так как ln n < bitlen(n)·ln 2 < 0.7·bitlen(n)).  Для
    K = ceil(1.4·n·bitlen(n)) = (7·n·bitlen(n)+4)//5 имеем K < 2^bitlen(K),
    значит E_fp < 2^-(P − bitlen(K)).  Возвращается bitlen(K).
    """
    bound = (7 * n * n.bit_length() + 4) // 5   # ceil(1.4·n·bitlen(n))
    return bound.bit_length()


def make_plan(digits: int, attempt: int = 0) -> Plan:
    """Подбирает n и P из доказанных оценок; work_prec — с запасом и проверкой.

    n выбирается по доказанной границе остатка Борвейна (tail_exponent),
    P — по доказанной оценке ошибки фиксированной точки
    (fixed_point_penalty).  Рабочая точность work_prec выбирается
    эвристически с большим запасом WORK_GUARD_BITS; её достаточность
    (rad ≤ 2^-(P+4)) НЕ выводится из формулы, а проверяется в рантайме
    в accumulate_block() через radius_at_most_pow2().

    attempt > 0 добавляет по 64 бита на каждую повторную попытку (если цифры
    на границе интервала не удалось зафиксировать).
    """
    bits = required_bits(digits) + RETRY_EXTRA_BITS * attempt
    margin = bits + 2                          # min(tail_exp, fixed_exp) ≥ bits+2

    n = minimal_terms(margin)                  # остаток ряда: 2^-tail_exp ≤ 2^-margin
    tail_exp = tail_exponent(n)

    penalty = fixed_point_penalty(n)
    precision = margin + penalty               # ошибка фикс. точки < 2^-margin
    fixed_exp = precision - penalty

    # d_n = ((3+√8)^n + (3−√8)^n)/2 < (3+√8)^n  =>  bitlen(d_n) ≤ n·log2(3+√8) + 1.
    num, den = LOG2_BASE_UP
    dn_bits_max = n * num // den + 1
    # Рабочая точность: должна точно вмещать d_n и давать радиус ≤ 2^-(P+4).
    work_prec = max(precision, dn_bits_max) + n.bit_length() + WORK_GUARD_BITS

    return Plan(digits=digits, bits=bits, n=n, precision=precision,
                work_prec=work_prec, tail_exp=tail_exp, fixed_exp=fixed_exp)


# ==========================================================================
# 3. Точная целочисленная часть: d_n и решето
# ==========================================================================

def chebyshev_t3(n: int):
    """Точно возвращает T_n(3) = d_n быстрым удвоением Чебышёва.

    Из явной формулы Чебышёва
        T_n(x) = n·Σ_{k=0..n} (−2)^k (n+k−1)! / ((n−k)! (2k)!) · (1−x)^k
    при x=3 получается T_n(3) = Σ_k n(n+k−1)!·4^k/((n−k)!(2k)!) = d_n — сумма
    весов Борвейна u_k.  Точные тождества удвоения:
        T_2k = 2·T_k² − 1,     T_2k+1 = 2·T_k·T_k+1 − 3.
    Держим пару (a, b) = (T_k(3), T_k+1(3)) и идём по битам n сверху вниз.
    """
    a, b = fmpz(1), fmpz(3)                    # T_0(3), T_1(3)
    for bit in bin(n)[2:]:
        even = 2 * a * a - 1                   # T_2k
        odd = 2 * a * b - 3                    # T_2k+1
        if bit == "0":
            a, b = even, odd
        else:
            a, b = odd, 2 * b * b - 1          # (T_2k+1, T_2k+2)
    return a


def sieve(n: int):
    """Возвращает (spf, primes): SPF-массив и компактный array('I') простых.

    Всё на срезах bytearray/array (скорость C):
      * простые — классическое решето Эратосфена;
      * spf[x] = x по умолчанию; затем для простых p ≤ √n В УБЫВАЮЩЕМ порядке
        записываем p в spf[p², p²+p, …]: меньший простой перезаписывает больший,
        поэтому у составного x остаётся наименьший простой делитель.
    Память spf — 4 байта на число (array 'I'); для n ≥ 2^32 нужно 64-бит решето.
    """
    if n >= 2 ** 32:
        raise ValueError("Для n >= 2**32 требуется 64-битное SPF-решето")
    is_prime = bytearray([1]) * (n + 1)
    is_prime[0:2] = b"\x00\x00"
    root = math.isqrt(n)
    small_primes = []
    for p in range(2, root + 1):
        if is_prime[p]:
            small_primes.append(p)
            is_prime[p * p::p] = bytes(len(range(p * p, n + 1, p)))

    spf = array("I", range(n + 1))
    if spf.itemsize != 4:
        raise RuntimeError("array('I') на этой платформе не 32-битный")
    for p in reversed(small_primes):
        spf[p * p::p] = array("I", [p]) * len(range(p * p, n + 1, p))
    # array('I') вместо list[int]: примерно в 8–10 раз меньше RAM на больших n.
    primes = array("I", compress(range(n + 1), is_prime))
    return spf, primes


# ==========================================================================
# 4. Мелкие точные операции над Arb-шарами (без Fraction и gcd в горячих циклах)
# ==========================================================================

def floor_scaled_lower(ball, scale_bits: int):
    """floor(2^scale_bits · lower(ball)) — точное целое (fmpz).

    ВАЖНО: arb.lower() округляет границу ВНАРУЖУ до ctx.prec бит, т.е. даёт
    число ≤ mid − rad, отличающееся от него не более чем на 2^(1−w).  Это
    учтено в оценке ошибки (см. accumulate_block).
    """
    man, exp = ball.lower().man_exp()
    shift = int(exp) + scale_bits
    return man << shift if shift >= 0 else man >> -shift   # >> на fmpz — это floor


def radius_at_most_pow2(ball, bits: int) -> bool:
    """Точная проверка rad(ball) ≤ 2^-bits на МАЛЫХ целых.

    Радиус Arb — 30-битная «mag» (округлена вверх), поэтому rad = man·2^exp
    с маленькой man, и rad ≤ 2^-bits  ⇔  man ≤ 2^k, k = −bits−exp
    ⇔ bitlen(man−1) ≤ k.  (Старый вариант через Fraction с P-битным знаменателем
    вызывал gcd от P-битных чисел на каждом шаге — это было ~85% времени.)
    """
    man, exp = ball.rad().man_exp()
    man = int(man)
    if man == 0:
        return True
    return (man - 1).bit_length() <= -bits - int(exp)


def ball_to_ints(ball):
    """Точное (mid_man, mid_exp, rad_man, rad_exp) — компактная запись для передачи между процессами."""
    mid_man, mid_exp = ball.mid().man_exp()
    rad_man, rad_exp = ball.rad().man_exp()
    return int(mid_man), int(mid_exp), int(rad_man), int(rad_exp)


def ints_to_ball(packed):
    """Обратное к ball_to_ints.  Шар может чуть расшириться (радиус округляется
    вверх) — включение истинного значения при этом сохраняется."""
    mid_man, mid_exp, rad_man, rad_exp = packed
    return arb((mid_man, mid_exp), (rad_man, rad_exp))


# ==========================================================================
# 5. Ядро: коэффициенты T_p блока простых и сумма Σ T_p·ln p
# ==========================================================================

class Progress:
    """Редкая строка о ходе длинной стадии (процент, прошедшее и оставшееся время).

    Не влияет на вычисления: только читает счётчик и часы.
    """
    __slots__ = ("label", "total", "interval", "started", "last")

    def __init__(self, label: str, total: int,
                 interval: float = PROGRESS_INTERVAL_SECONDS):
        self.label = label
        self.total = max(1, int(total))
        self.interval = interval
        self.started = self.last = time.perf_counter()

    def tick(self, done: int) -> None:
        now = time.perf_counter()
        if now - self.last < self.interval:
            return
        self.last = now
        done = min(max(0, int(done)), self.total)
        elapsed = now - self.started
        eta = fmt_time(elapsed * (self.total - done) / done) if done else "?"
        say(f"        {self.label}: {done:,}/{self.total:,} "
            f"({100.0 * done / self.total:.1f}%), прошло {fmt_time(elapsed)}, "
            f"осталось ~{eta}")


def mark_multiples(n: int, block, all_primes: bool = False) -> bytearray:
    """Маска m ≤ n, у которых есть хотя бы один простой делитель из блока.

    Для полного набора простых каждый m ≥ 2 заведомо активен; в этом случае
    создаём маску одним C-level заполнением, не проходя срезами по всем p.
    """
    if all_primes:
        active = bytearray(b"\x01") * (n + 1)
        active[0:2] = b"\x00\x00"
        return active
    active = bytearray(n + 1)
    ones = memoryview(b"\x01" * (n // block[0] + 1))   # самый длинный срез — у меньшего p
    for p in block:
        active[p::p] = ones[:n // p]                   # кратные p: p, 2p, …, (n//p)·p
    return active


def accumulate_block(plan: Plan, dn, spf, block,
                     progress: Progress | None = None,
                     all_primes: bool = False) -> list:
    """Целые коэффициенты T_p (в масштабе 2^P) для всех простых p из block.

        T_p = Σ_{m ≤ n, p | m} v_p(m) · (−1)^m · ⌊q_m / m²⌋,
        q_m = ⌊2^P · lower(W_m)⌋,    W_m ∋ w_m = Σ_{k=m..n} u_k / d_n.

    ОДИН ОБРАТНЫЙ проход m = n…1.  Хвостовые суммы W_m считаются прямо
    (все слагаемые положительны, вычитания 1 − partial нет):
        term_n = u_n/d_n = 2^(2n−1)/d_n   (u_n = 4^n/2 — точная степень двойки),
        term_{m−1} = term_m · m(2m−1) / (2(n+m−1)(n−m+1)),
        W_m = W_{m+1} + term_m.
    Мантисса шаров всё время work_prec бит — числа не раздуваются.  Проход
    естественно заканчивается проверкой: W_1 + 1/d_n обязан содержать 1
    (так как Σ_{k=0..n} u_k = d_n) — это сквозной контроль всей рекуррентности.

    Оценка ошибки.  Пусть rad(W_m) ≤ 2^-(P+4).  Радиус шара монотонно растёт
    при суммировании положительных членов, т.е. при убывании m, поэтому
    достаточно проверить его в конце прохода (проверяем ещё и периодически —
    чтобы не терять часы работы при неудаче).  Тогда для X_m = 2^P·w_m
        0 ≤ X_m − q_m < 2^P·(2·rad + 2^(1−w)) + 1 < 1/8 + 2^-127 + 1 < 5/4,
    (2^(1−w) — внешнее округление lower() до w бит, w = work_prec ≥ P+128),
    откуда для m ≥ 2:  0 ≤ X_m/m² − ⌊q_m/m²⌋ < (5/4)/4 + 1 < 2.
    Именно эта оценка «2 единицы 2^-P на член» заложена в fixed_point_penalty().
    """
    n, P = plan.n, plan.precision
    radius_bits = plan.radius_bits

    last = block[-1]                                # блок — подряд идущие простые
    if all_primes:
        # Прямое индексирование быстрее dict.get() и компактнее словаря,
        # когда в таблице присутствуют все простые до n.
        slot = array("I", [0]) * (n + 1)
        for i, p in enumerate(block):
            slot[p] = i + 1
    else:
        slot = {p: i for i, p in enumerate(block)}  # простое -> номер в таблице
    active = mark_multiples(n, block, all_primes=all_primes)
    coefficients = [ZERO] * len(block)              # fmpz неизменяемы: общий ZERO безопасен

    term = arb((1, 2 * n - 1)) / arb(dn)            # u_n / d_n
    tail = arb(0)                                   # W_{m+1}; к началу шага m + term_m = W_m

    for m in range(n, 0, -1):
        tail += term                                # теперь tail = W_m

        if m > 1 and (all_primes or active[m]):
            q = floor_scaled_lower(tail, P)
            if q <= 0:
                raise ArithmeticError("Нижняя граница веса неположительна: потеряна точность")
            magnitude = q // (m * m)

            # Раскладываем m на простые по SPF (наименьший простой — первым).
            x = m
            while x > 1:
                p = spf[x]
                if p > last:                        # остальные множители ещё больше
                    break
                x //= p
                exponent = 1
                while spf[x] == p:
                    x //= p
                    exponent += 1
                if all_primes:
                    idx = slot[p] - 1
                else:
                    idx = slot.get(p)
                if all_primes or idx is not None:   # p лежит в текущем блоке
                    value = magnitude if exponent == 1 else magnitude * exponent
                    if m & 1:                       # знак (−1)^m
                        coefficients[idx] -= value
                    else:
                        coefficients[idx] += value

        if m > 1:
            # Оба операнда — точные целые; Arb округляет наружу на каждой операции.
            term = term * (m * (2 * m - 1)) / (2 * (n + m - 1) * (n - m + 1))

        if not (m & CHECK_MASK):                    # редкие проверки: радиус и прогресс
            if not radius_at_most_pow2(tail, radius_bits):
                raise ArithmeticError("Радиус шара превысил 2^-(P+4): увеличьте рабочую точность")
            if progress is not None:
                progress.tick(n - m)

    if not radius_at_most_pow2(tail, radius_bits):
        raise ArithmeticError("Итоговый радиус шара превысил 2^-(P+4)")
    if not (tail + arb(1) / arb(dn)).contains(1):
        raise ArithmeticError("Нарушено тождество Σ u_k = d_n: ошибка в рекуррентности")
    return coefficients


def sum_block(coefficients: list, block: list[int],
              progress: Progress | None = None):
    """Интервальная сумма Σ T_p·ln p по блоку (Arb учитывает все округления).

    Округления при суммировании π(n) логарифмов (и при слиянии блоков в
    sum_over_blocks) уже входят в возвращаемый Arb-шар.  Они не входят в
    аналитический бюджет tail_exp/fixed_exp/zeta_error_exp, а покрываются
    финальной проверкой границ шара в decimal_digits().
    """
    subtotal = arb(0)
    for index, (p, coefficient) in enumerate(zip(block, coefficients), 1):
        if coefficient:
            subtotal += arb(coefficient) * arb(p).log()   # arb(fmpz): без копии через int
        if progress is not None:
            progress.tick(index)
    return subtotal


def release_memory() -> None:
    """Возвращает память системе: сборка мусора и сброс кэшей FLINT."""
    gc.collect()
    ctx.cleanup()


class BlockWorker:
    """Вычислитель блоков: ОДИН и тот же код для процесса-родителя и дочерних процессов.

    Хранит неизменные данные расчёта (план, d_n, решето), чтобы не передавать
    их с каждой задачей.
    """

    def __init__(self, plan: Plan, dn_int: int, spf, threads: int):
        ctx.prec = plan.work_prec
        ctx.threads = threads
        self.plan = plan
        self.dn = fmpz(dn_int)
        self.spf = spf
        if int(self.dn.bit_length()) >= plan.work_prec:
            raise ArithmeticError("Рабочая точность не вмещает d_n точно")

    def run(self, task):
        """task = (номер блока, всего блоков, простые блока) -> компактный результат."""
        index, total, block = task
        label = f"блок {index}/{total}"

        started = time.perf_counter()
        coefficients = accumulate_block(
            self.plan, self.dn, self.spf, block,
            Progress(f"{label}, коэффициенты", self.plan.n))
        acc_seconds = time.perf_counter() - started

        started = time.perf_counter()
        subtotal = sum_block(coefficients, block,
                             Progress(f"{label}, логарифмы", len(block)))
        sum_seconds = time.perf_counter() - started

        packed = ball_to_ints(subtotal)     # Arb-объекты между процессами не передаём
        del coefficients, subtotal
        release_memory()
        return index, packed, acc_seconds, sum_seconds


# Экземпляр BlockWorker в дочернем процессе (создаётся initializer'ом пула).
_WORKER: BlockWorker | None = None
_WORKER_SHM = None
_WORKER_SPF_VIEW = None


def _close_worker_spf_shared_memory() -> None:
    global _WORKER_SHM, _WORKER_SPF_VIEW
    if _WORKER_SPF_VIEW is not None:
        try:
            _WORKER_SPF_VIEW.release()
        except Exception:
            pass
        _WORKER_SPF_VIEW = None
    if _WORKER_SHM is not None:
        try:
            _WORKER_SHM.close()
        except Exception:
            pass
        _WORKER_SHM = None


def _init_worker(plan: Plan, dn_int: int, spf, threads: int,
                 shared_spf_name: str | None = None, spf_length: int = 0) -> None:
    global _WORKER, _WORKER_SHM, _WORKER_SPF_VIEW
    if shared_spf_name is not None:
        # SPF доступен только для чтения; все spawn-процессы используют одну
        # физическую копию массива вместо сериализации 4*n байт в каждый процесс.
        _WORKER_SHM = shared_memory.SharedMemory(name=shared_spf_name)
        _WORKER_SPF_VIEW = _WORKER_SHM.buf.cast("I")[:spf_length]
        worker_spf = _WORKER_SPF_VIEW
    else:
        worker_spf = spf
    _WORKER = BlockWorker(plan, dn_int, worker_spf, threads)
    if shared_spf_name is not None:
        atexit.register(_close_worker_spf_shared_memory)


def _run_task(task):
    if _WORKER is None:
        raise RuntimeError("Рабочий процесс не инициализирован")
    return _WORKER.run(task)


# ==========================================================================
# 6. Разбиение простых на блоки и запуск (последовательно / в процессах)
# ==========================================================================

def bytes_per_coefficient(precision: int) -> int:
    """Консервативная оценка памяти одного коэффициента T_p (fmpz) в списке.

    T_p ≈ P бит; +20% и 256 байт — заголовки Python/FLINT и фрагментация.
    """
    return ((precision + 32 + 7) // 8) * 6 // 5 + 256


def split_into_blocks(primes: list[int], plan: Plan, res: Resources):
    """Делит простые на подряд идущие блоки РАВНОЙ длины.

    Размер блока ограничен памятью: на процесс приходится
    (бюджет · TABLE_SHARE / процессы) байт под таблицу T_p.  Число блоков
    округляется вверх до кратного числу процессов, чтобы все ядра были
    заняты поровну (даже когда вся таблица помещается в память).
    Возвращает (блоки, число процессов, ёмкость блока).
    """
    count = len(primes)
    workers = max(1, min(res.workers, count))
    per_coefficient = bytes_per_coefficient(plan.precision)
    capacity = max(1, int(res.memory_bytes * TABLE_SHARE) // (workers * per_coefficient))

    num_blocks = -(-count // capacity)
    if workers > 1:
        num_blocks = -(-num_blocks // workers) * workers
    num_blocks = min(num_blocks, count)
    size = -(-count // num_blocks)
    blocks = [primes[i:i + size] for i in range(0, count, size)]
    return blocks, min(workers, len(blocks)), size


def sum_over_blocks(plan: Plan, dn, spf, blocks, workers: int, threads: int):
    """Складывает интервальные суммы блоков в фиксированном порядке.

    В spawn-процессах SPF передаётся через общую память: это сохраняет
    неизменность массива и не создаёт отдельную копию 4*n байт на процесс.
    Если shared memory недоступна, остаётся прежняя передача массива.
    """
    tasks = [(i, len(blocks), block) for i, block in enumerate(blocks, 1)]
    started = time.perf_counter()
    executor = None
    spf_shm = None
    worker = None
    try:
        if workers > 1:
            say(f"      процессов: {workers}, потоков FLINT на процесс: {threads}")
            init_spf = spf
            shared_name = None
            try:
                spf_shm = shared_memory.SharedMemory(create=True, size=len(spf) * spf.itemsize)
                source = memoryview(spf).cast("B")
                try:
                    spf_shm.buf[:] = source
                finally:
                    source.release()
                shared_name = spf_shm.name
                init_spf = None
                say(f"      SPF: общая память ({len(spf) * spf.itemsize / (1 << 20):.1f} МиБ, без копий на процесс)")
            except (OSError, MemoryError) as exc:
                if spf_shm is not None:
                    try:
                        spf_shm.close()
                        spf_shm.unlink()
                    except Exception:
                        pass
                    spf_shm = None
                say(f"      shared SPF недоступен ({exc}); используется передача массива процессам")
            executor = ProcessPoolExecutor(
                max_workers=workers, mp_context=mp.get_context("spawn"),
                initializer=_init_worker,
                initargs=(plan, int(dn), init_spf, threads, shared_name,
                          len(spf) if shared_name is not None else 0))
            results = executor.map(_run_task, tasks, chunksize=1)
        else:
            worker = BlockWorker(plan, int(dn), spf, threads)
            results = map(worker.run, tasks)

        raw_sum = arb(0)
        for index, packed, acc_seconds, sum_seconds in results:
            raw_sum += ints_to_ball(packed)
            block = blocks[index - 1]
            say(f"      блок {index}/{len(blocks)} готов "
                f"(p={block[0]:,}..{block[-1]:,}): коэффициенты {fmt_time(acc_seconds)}, "
                f"логарифмы {fmt_time(sum_seconds)}")
    finally:
        if executor is not None:
            executor.shutdown(wait=True, cancel_futures=True)
        if worker is not None:
            # В однопроцессном режиме worker использует только родительский SPF.
            del worker
        if spf_shm is not None:
            spf_shm.close()
            spf_shm.unlink()
    say(f"      все блоки за {fmt_time(time.perf_counter() - started)}")
    return raw_sum


# --------------------------------------------------------------------------
# Однопроходный режим: одна таблица коэффициентов + параллельные логарифмы
# --------------------------------------------------------------------------

SINGLE_PASS_SHARE = 0.60
SINGLE_PASS_WORKER_OVERHEAD = 64 << 20


def single_pass_fits_memory(plan: Plan, prime_count: int, res: Resources) -> tuple[bool, int, int]:
    """Проверяет, поместятся ли коэффициенты и их shared-memory копия.

    Коэффициенты сначала живут как fmpz, затем кодируются в фиксированную
    ширину signed little-endian. Оценка включает оба представления,
    n-байтовую маску, служебный запас и базовую память процессов.
    В сомнительном случае выбирается безопасный блочный алгоритм.
    """
    if res.workers <= 1 or prime_count < max(32, 4 * res.workers):
        return False, 0, 0
    estimated_bits = plan.precision + 32
    width = max(1, (estimated_bits + 7) // 8)
    coefficient_bytes = prime_count * bytes_per_coefficient(plan.precision)
    shared_bytes = prime_count * width
    # SPF (4 bytes/item), direct prime->slot map (4 bytes/item), active mask,
    # compact prime array and process baselines. Deliberately conservative.
    # 8*prime_count учитывает основной массив primes и его предварительные
    # блочные срезы, которые нужны только на случай аварийного fallback.
    overhead = 10 * (plan.n + 1) + 8 * prime_count + res.workers * SINGLE_PASS_WORKER_OVERHEAD + (256 << 20)
    estimated_peak = coefficient_bytes + shared_bytes + overhead
    return estimated_peak <= int(res.memory_bytes * SINGLE_PASS_SHARE), width, estimated_peak


def _encode_coefficients_shared(coefficients: list, max_width: int | None = None):
    """Копирует точные fmpz в общую память с signed-шириной без потери бит.

    max_width — ширина, заложенная в планировщике памяти. Если коэффициент
    неожиданно шире неё, не нарушаем RAM-бюджет: сообщаем MemoryError и
    вызывающий код безопасно переходит на блочную схему.
    """
    max_bits = max((int(c).bit_length() for c in coefficients), default=0)
    width = max(1, (max_bits + 1 + 7) // 8)
    if max_width is not None and width > max_width:
        raise MemoryError(
            f"коэффициент требует {width} байт, оценка планировщика — {max_width} байт")
    shm = shared_memory.SharedMemory(create=True, size=max(1, len(coefficients) * width))
    view = shm.buf
    try:
        for i, coefficient in enumerate(coefficients):
            value = int(coefficient)
            start = i * width
            view[start:start + width] = value.to_bytes(width, byteorder="little", signed=True)
        return shm, width
    except BaseException:
        view.release()
        shm.close()
        shm.unlink()
        raise


class SharedLogWorker:
    """Суммирует T_p*ln(p), читая точные коэффициенты из shared memory."""

    def __init__(self, plan: Plan, shm_name: str, width: int, threads: int):
        ctx.prec = plan.work_prec
        ctx.threads = threads
        self.plan = plan
        self.shm = shared_memory.SharedMemory(name=shm_name)
        self.view = self.shm.buf
        self.width = width

    def close(self) -> None:
        try:
            self.view.release()
        except Exception:
            pass
        self.shm.close()

    def run(self, task):
        index, total, start_index, block = task
        subtotal = arb(0)
        started = time.perf_counter()
        progress = Progress(f"логарифмы {index}/{total}", len(block))
        width = self.width
        view = self.view
        for offset, p in enumerate(block):
            pos = (start_index + offset) * width
            coefficient = int.from_bytes(view[pos:pos + width], "little", signed=True)
            if coefficient:
                subtotal += arb(coefficient) * arb(p).log()
            progress.tick(offset + 1)
        elapsed = time.perf_counter() - started
        return index, ball_to_ints(subtotal), elapsed


_LOG_WORKER: SharedLogWorker | None = None


def _close_log_worker_shared_memory() -> None:
    global _LOG_WORKER
    if _LOG_WORKER is not None:
        try:
            _LOG_WORKER.close()
        except Exception:
            pass
        _LOG_WORKER = None


def _init_log_worker(plan: Plan, shm_name: str, width: int, threads: int) -> None:
    global _LOG_WORKER
    _LOG_WORKER = SharedLogWorker(plan, shm_name, width, threads)
    atexit.register(_close_log_worker_shared_memory)


def _run_log_task(task):
    if _LOG_WORKER is None:
        raise RuntimeError("Логарифмический worker не инициализирован")
    return _LOG_WORKER.run(task)


def sum_shared_coefficients(plan: Plan, primes, coefficients: list,
                             workers: int, threads: int,
                             max_width: int | None = None):
    """Параллельно суммирует логи после единственного прохода по m.

    В общую память передаются только точные целые коэффициенты, а не Arb-
    объекты. Каждый процесс читает непересекающийся диапазон коэффициентов.
    """
    shm, width = _encode_coefficients_shared(coefficients, max_width=max_width)
    try:
        # После точного копирования fmpz уже не нужны: освобождаем таблицу до
        # дорогой стадии логарифмов, оставляя только один компактный shared-буфер.
        coefficients.clear()
        release_memory()
        count = len(primes)
        workers = max(1, min(workers, count))
        chunk_size = -(-count // workers)
        blocks = []
        for start in range(0, count, chunk_size):
            blocks.append((start, primes[start:start + chunk_size]))
        tasks = [(i, len(blocks), start, block)
                 for i, (start, block) in enumerate(blocks, 1)]

        say(f"      общая таблица: {count:,} точных коэффициентов, {width:,} байт/коэффициент")
        say(f"      параллельное суммирование логарифмов: {len(blocks)} процессов")
        started = time.perf_counter()
        executor = None
        if len(blocks) > 1:
            executor = ProcessPoolExecutor(
                max_workers=len(blocks), mp_context=mp.get_context("spawn"),
                initializer=_init_log_worker,
                initargs=(plan, shm.name, width, threads))
            results = executor.map(_run_log_task, tasks, chunksize=1)
        else:
            worker = SharedLogWorker(plan, shm.name, width, threads)
            results = map(worker.run, tasks)

        raw_sum = arb(0)
        try:
            for index, packed, elapsed in results:
                raw_sum += ints_to_ball(packed)
                block = blocks[index - 1][1]
                say(f"      лог-блок {index}/{len(blocks)} готов "
                    f"(p={block[0]:,}..{block[-1]:,}): {fmt_time(elapsed)}")
        finally:
            if executor is not None:
                executor.shutdown(wait=True, cancel_futures=True)
            elif 'worker' in locals():
                worker.close()
        say(f"      все логарифмы за {fmt_time(time.perf_counter() - started)}")
        return raw_sum
    finally:
        shm.close()
        shm.unlink()


# ==========================================================================
# 7. Сборка результата и вывод
# ==========================================================================

def assemble_constant(plan: Plan, raw_sum):
    """Строит шар для A из raw_sum = Σ T_p·ln p (в масштабе 2^P).

    η' = raw_sum·2^-P  ±  (tail + fixed)          — добавляем доказанную ошибку
    ζ'(2) = 2η' − (π²/6)·ln 2
    ln A  = (γ + ln 2π)/12 − ζ'(2)/(2π²),   A = exp(ln A)

    raw_sum — Arb-шар, уже содержащий все округления sum_block и слияния
    блоков; добавленные радиусы 2^-tail_exp и 2^-fixed_exp покрывают
    аналитические ошибки (остаток Борвейна и фиксированную точку).
    Итоговый шар A включает также округления exp/pi/log2, а decimal_digits
    сертифицирует цифры только при совпадении floor нижней и верхней границ.
    """
    eta = raw_sum * arb((1, -plan.precision))
    eta += arb(0, (1, -plan.tail_exp)) + arb(0, (1, -plan.fixed_exp))

    pi, log2 = arb.pi(), arb.const_log2()
    zeta2_prime = 2 * eta - (pi * pi / 6) * log2
    ln_two_pi = log2 + pi.log()
    ln_a = (arb.const_euler() + ln_two_pi) / 12 - zeta2_prime / (2 * pi * pi)
    return ln_a.exp()


def _floor_scaled_pow10(endpoint, digits: int) -> int:
    """floor(endpoint · 10^digits) для положительной границы шара — точно, через fmpz."""
    man, exp = endpoint.man_exp()
    if man <= 0:
        raise ArithmeticError("Ожидалась положительная граница интервала")
    scaled = man * fmpz(10) ** digits
    return scaled << int(exp) if exp >= 0 else scaled >> -int(exp)


def decimal_digits(ball, digits: int):
    """Строка из digits+1 цифр (целая часть + digits знаков) или None.

    Цифры сертифицированы, только если floor(10^D·lo) == floor(10^D·hi).
    (arb.str() для длинных значений уходит в научную запись, поэтому цифры
    берутся точной целочисленной арифметикой по dyadic-границам.)
    """
    lower = _floor_scaled_pow10(ball.lower(), digits)
    upper = _floor_scaled_pow10(ball.upper(), digits)
    if lower != upper:
        return None
    return str(lower)


def endpoint_hex(endpoint):
    """(мантисса в hex, показатель 2) точной границы — для записи в файл."""
    man, exp = endpoint.man_exp()
    return format(int(man), "x"), int(exp)


@dataclass
class Result:
    text: str       # «1.2824…» — все сертифицированные цифры
    digest: str     # SHA-256 текста
    ball: object    # итоговый Arb-шар
    plan: Plan
    resources: Resources
    workers: int    # реально использованное число процессов
    elapsed: float
    execution_mode: str


def compute(digits: int, res: Resources, attempt: int = 0) -> Result | None:
    """Один полный расчёт.  None — если интервал не фиксирует все цифры."""
    t0 = time.perf_counter()
    plan = make_plan(digits, attempt)
    ctx.prec = plan.work_prec
    ctx.threads = res.threads

    say(f"D={digits:,}  n={plan.n:,}  P={plan.precision:,} бит  "
        f"рабочая точность={plan.work_prec:,} бит")
    say(f"Бюджет ошибки: хвост<2^-{plan.tail_exp}, фикс.точка<2^-{plan.fixed_exp}, "
        f"ζ'(2) с ошибкой ≤ 2^-{plan.zeta_error_exp} (нужно ≤ 2^-{plan.bits})")

    say("[1/4] Точное вычисление d_n = T_n(3) быстрым удвоением...")
    t = time.perf_counter()
    dn = chebyshev_t3(plan.n)
    say(f"      готово за {fmt_time(time.perf_counter() - t)}; d_n: {int(dn.bit_length()):,} бит")

    say("[2/4] Решето и разбиение простых на блоки...")
    t = time.perf_counter()
    spf, primes = sieve(plan.n)
    blocks, workers, capacity = split_into_blocks(primes, plan, res)
    table_gib = capacity * bytes_per_coefficient(plan.precision) / (1 << 30)
    say(f"      {len(primes):,} простых → предварительный план: {len(blocks)} блок(ов) "
        f"по ≤{capacity:,}; таблица ≤{table_gib:.2f} ГиБ/процесс, процессов {workers}; "
        f"RAM-бюджет {res.memory_bytes / (1 << 30):.1f} ГиБ; "
        f"решето за {fmt_time(time.perf_counter() - t)}")
    can_single, shared_width, estimated_peak = single_pass_fits_memory(
        plan, len(primes), Resources(workers, res.threads, res.memory_bytes))
    if can_single:
        execution_mode = "single-pass + shared-memory parallel logs"
        say("[3/4] Однопроходный расчёт всех T_p + параллельные логарифмы...")
        say(f"      оценка пикового RAM: {estimated_peak / (1 << 30):.2f} ГиБ "
            f"(лимит однопроходного режима {SINGLE_PASS_SHARE * res.memory_bytes / (1 << 30):.2f} ГиБ)")
        started = time.perf_counter()
        coefficients = accumulate_block(
            plan, dn, spf, primes,
            Progress("все коэффициенты T_p", plan.n), all_primes=True)
        say(f"      единый проход по m завершён за {fmt_time(time.perf_counter() - started)}")
        # Shared-memory копия создаётся до освобождения коэффициентов; если
        # выделение памяти не удастся, безопасно вернёмся к блочному алгоритму.
        try:
            raw_sum = sum_shared_coefficients(plan, primes, coefficients,
                                              workers, res.threads,
                                              max_width=shared_width)
        except (OSError, MemoryError) as exc:
            say(f"      общая память недоступна ({exc}); переход к блочному режиму")
            del coefficients
            release_memory()
            raw_sum = sum_over_blocks(plan, dn, spf, blocks, workers, res.threads)
            execution_mode = "blocked fallback after shared-memory allocation failure"
        else:
            del coefficients
        del spf, primes, blocks
    else:
        execution_mode = "memory-bounded blocked"
        if len(blocks) > 4 * workers:
            say("      ВНИМАНИЕ: много блоков (каждый — полный проход по n); "
                "больше RAM (--memory-gb) может заметно ускорить расчёт.")
        say("[3/4] Коэффициенты T_p и сумма Σ T_p·ln p по блокам...")
        raw_sum = sum_over_blocks(plan, dn, spf, blocks, workers, res.threads)
        del spf, primes, blocks
    release_memory()
    ctx.prec = plan.work_prec            # вернуть точность после работы блоков
    ctx.threads = res.threads

    say("[4/4] Итоговое интервальное значение A...")
    ball = assemble_constant(plan, raw_sum)
    text_digits = decimal_digits(ball, digits)
    if text_digits is None:
        return None
    text = text_digits[0] + "." + text_digits[1:]
    return Result(text=text, digest=hashlib.sha256(text.encode("ascii")).hexdigest(),
                  ball=ball, plan=plan, resources=res, workers=workers,
                  elapsed=time.perf_counter() - t0, execution_mode=execution_mode)


def certificate_bytes(result: Result) -> bytes:
    """Канонический сертификат `glaisher_certificate_v1` (ASCII, LF)."""
    plan = result.plan
    lo_man, lo_exp = endpoint_hex(result.ball.lower())
    hi_man, hi_exp = endpoint_hex(result.ball.upper())
    lines = [
        f"# format={CERTIFICATE_FORMAT}",
        f"# digits_after_decimal={plan.digits}",
        f"# version={VERSION}",
        "# method=Borwein-eta-prime / Chebyshev-fast-doubling / Arb-fixed-precision",
        f"# bits={plan.bits}",
        f"# P={plan.precision}",
        f"# n={plan.n}",
        f"# work_prec={plan.work_prec}",
        f"# workers={result.workers}",
        f"# flint_threads_per_process={result.resources.threads}",
        f"# memory_budget_gib={result.resources.memory_bytes / (1 << 30):.3f}",
        f"# elapsed_seconds={result.elapsed:.3f}",
        f"# A_lo_man16={lo_man}",
        f"# A_lo_exp2={lo_exp}",
        f"# A_hi_man16={hi_man}",
        f"# A_hi_exp2={hi_exp}",
        # Доказанные оценки: |γ'_n| < 2^-tail_exp; ошибка фикс. точки < 2^-fixed_exp;
        # ошибка ζ'(2) ≤ 2·(tail+fixed) ≤ 2^-zeta_error_exp.
        f"# tail_exp2=-{plan.tail_exp}",
        f"# fixed_exp2=-{plan.fixed_exp}",
        f"# zeta_error_exp2=-{plan.zeta_error_exp}",
        f"# sha256_digits={result.digest}",
    ]
    return ("\n".join(lines) + "\n").encode("ascii")


def digits_bytes(result: Result) -> bytes:
    """Отдельный файл цифр: одна строка `1.<D цифр>` с LF."""
    return (result.text + "\n").encode("ascii")


def _write_atomic(path: str, data: bytes) -> None:
    """Атомарная запись байтов через .tmp + os.replace."""
    temporary = path + ".tmp"
    try:
        with open(temporary, "wb") as stream:
            stream.write(data)
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            try:
                os.unlink(temporary)
            except OSError:
                pass


def write_result(result: Result, prefix: str) -> tuple[str, str]:
    """Пишет пару файлов `<prefix>_certified.txt` и `<prefix>_digits.txt`.

    Сначала заменяется файл цифр, затем сертификат: сертификат содержит
    SHA-256 цифр и является «коммитом» пары.  Каждая запись атомарна; если
    процесс прерван между двумя os.replace, проверяющий увидит несовпадение
    sha256_digits и отклонит пару.
    """
    cert_path = prefix + "_certified.txt"
    digits_path = prefix + "_digits.txt"
    _write_atomic(digits_path, digits_bytes(result))
    _write_atomic(cert_path, certificate_bytes(result))
    return cert_path, digits_path


def report(result: Result, cert_path: str, digits_path: str) -> None:
    """Итоговая сводка в консоль."""
    digits = result.plan.digits
    digit_string = result.text.replace(".", "")
    known = OEIS_PREFIX.replace(".", "")
    prefix_len = min(len(known), len(digit_string))
    prefix_ok = known[:prefix_len] == digit_string[:prefix_len]
    say(f"Сертифицировано цифр после запятой: {digits:,}")
    say(f"A = {digit_string[0]}.{digit_string[1:61]}...{digit_string[-40:]}")
    say(f"OEIS-префикс ({max(0, prefix_len - 1)} знаков): {prefix_ok}")
    say(f"SHA-256: {result.digest}")
    say(f"Сертификат: {cert_path}")
    say(f"Цифры: {digits_path}")
    say(f"Схема вычисления: {result.execution_mode}")
    say(f"Общее время: {fmt_time(result.elapsed)}")


# ==========================================================================
# 8. Самопроверка (малые n: точная арифметика на Fraction против боевого кода)
# ==========================================================================

def _exact_weights(n: int):
    """Точные u_k, d_n и веса w_m = Σ_{k≥m} u_k / d_n (Fraction) — эталон для тестов."""
    u = [1]
    for k in range(1, n + 1):
        product = u[-1] * 2 * (n + k - 1) * (n - k + 1)
        if product % (k * (2 * k - 1)):
            raise AssertionError("Рекуррентность u_k не даёт целых чисел")
        u.append(product // (k * (2 * k - 1)))
    from fractions import Fraction
    d = sum(u)
    return d, {m: Fraction(sum(u[m:]), d) for m in range(1, n + 1)}


def _test_plan(n: int, precision: int = 96) -> Plan:
    """Маленький ручной план для тестов ядра (бюджет ошибки здесь не проверяется)."""
    work = max(precision, 3 * n) + n.bit_length() + WORK_GUARD_BITS
    return Plan(digits=0, bits=0, n=n, precision=precision, work_prec=work,
                tail_exp=0, fixed_exp=0)


def self_test() -> None:
    """Быстрые проверки: d_n, решето, помощники, ядро блока, план, E2E и процессы."""
    from fractions import Fraction
    import random
    old_prec, old_threads = int(ctx.prec), int(ctx.threads)
    try:
        # --- d_n: быстрое удвоение против точной суммы u_k -----------------------
        for n in range(1, 31):
            if int(chebyshev_t3(n)) != _exact_weights(n)[0]:
                raise AssertionError(f"d_n != T_n(3) при n={n}")

        # --- решето: простые и SPF против пробных делений ---------------------------
        for n in (2, 3, 10, 97, 1000, 12345):
            spf, primes = sieve(n)
            naive = [x for x in range(2, n + 1)
                     if all(x % d for d in range(2, math.isqrt(x) + 1))]
            if list(primes) != naive:
                raise AssertionError(f"Список простых неверен при n={n}")
            for x in range(2, min(n, 3000) + 1):
                least = next(d for d in range(2, x + 1) if x % d == 0)
                if spf[x] != least:
                    raise AssertionError(f"spf[{x}] неверен")

        # --- помощники: точные сравнения против Fraction ------------------------------
        ctx.prec = 300
        rng = random.Random(1)
        for _ in range(200):
            x = arb(rng.randrange(1, 10 ** 9)) / arb(rng.randrange(10 ** 9, 10 ** 12))
            x += arb(0, (rng.randrange(1, 1 << 29), -rng.randrange(60, 400)))
            P = rng.randrange(40, 200)
            lo = x.lower()
            lo_man, lo_exp = lo.man_exp()
            exact_lo = Fraction(int(lo_man)) * Fraction(2) ** int(lo_exp)
            if int(floor_scaled_lower(x, P)) != math.floor(exact_lo * 2 ** P):
                raise AssertionError("floor_scaled_lower")
            r_man, r_exp = x.rad().man_exp()
            rad = Fraction(int(r_man)) * Fraction(2) ** int(r_exp)
            for bits in (50, 120, 250, 399):
                if radius_at_most_pow2(x, bits) != (rad <= Fraction(1, 2 ** bits)):
                    raise AssertionError("radius_at_most_pow2")
            back = ints_to_ball(ball_to_ints(x))
            if not back.contains(x):
                raise AssertionError("Передача шара между процессами теряет включение")

        # --- ядро: коэффициенты T_p против точных Fraction -----------------------------
        for n in range(2, 31):
            plan = _test_plan(n)
            ctx.prec = plan.work_prec
            dn = chebyshev_t3(n)
            spf, primes = sieve(n)
            coefficients = accumulate_block(plan, dn, spf, primes)
            all_coefficients = accumulate_block(plan, dn, spf, primes, all_primes=True)
            if [int(c) for c in all_coefficients] != [int(c) for c in coefficients]:
                raise AssertionError(f"Однопроходные T_p отличаются от блочного режима при n={n}")
            # Проверяем точную signed-сериализацию для межпроцессной передачи.
            shm_test, width_test = _encode_coefficients_shared(all_coefficients)
            try:
                for i, value in enumerate(all_coefficients):
                    start = i * width_test
                    recovered = int.from_bytes(shm_test.buf[start:start + width_test],
                                               "little", signed=True)
                    if recovered != int(value):
                        raise AssertionError("Потеря точности при передаче T_p через shared memory")
            finally:
                shm_test.close()
                shm_test.unlink()
            # Shared-memory worker должен дать тот же Arb-шар, что и обычный sum_block.
            if n == 30:
                ref_sum = sum_block(all_coefficients, primes)
                shm_sum, width_sum = _encode_coefficients_shared(all_coefficients)
                test_worker = SharedLogWorker(plan, shm_sum.name, width_sum, 1)
                try:
                    _, packed_sum, _ = test_worker.run((1, 1, 0, primes))
                finally:
                    test_worker.close()
                    shm_sum.close()
                    shm_sum.unlink()
                if packed_sum != ball_to_ints(ref_sum):
                    raise AssertionError("Shared-memory log-sum отличается от sum_block")
            _, weights = _exact_weights(n)
            for p, got in zip(primes, coefficients):
                exact = Fraction(0)
                count = 0                       # Σ v_p(m): граница ошибки 2·count
                for m in range(p, n + 1, p):
                    v, x = 0, m
                    while x % p == 0:
                        x //= p
                        v += 1
                    exact += v * (-1) ** m * weights[m] * 2 ** plan.precision / (m * m)
                    count += v
                if not abs(exact - int(got)) < 2 * count:
                    raise AssertionError(f"T_{p} неверен: n={n}, ошибка {exact - int(got)}")
            # блок в «середине» списка простых даёт те же коэффициенты, что и целый список
            if len(primes) >= 4:
                part = accumulate_block(plan, dn, spf, primes[1:-1])
                if [int(c) for c in part] != [int(c) for c in coefficients[1:-1]]:
                    raise AssertionError("Коэффициенты блока зависят от разбиения")

        # --- план: независимая проверка доказанного бюджета ------------------------------
        for digits in (1, 10, 100, 1000, 12345, 10 ** 6, 10 ** 8):
            plan = make_plan(digits)
            ctx.prec = 256
            bound = 12 * (arb.pi() / 4).exp() * (3 + arb(8).sqrt()) ** (-plan.n)
            if not bound * arb((1, plan.tail_exp)) <= 1:
                raise AssertionError(f"tail_exp слишком оптимистичен, D={digits}")
            fixed_cap = Fraction(7, 5) * plan.n * plan.n.bit_length()
            if not Fraction(2) ** (plan.precision - plan.fixed_exp) > fixed_cap:
                raise AssertionError(f"fixed_exp слишком оптимистичен, D={digits}")
            if plan.zeta_error_exp < plan.bits:
                raise AssertionError(f"Бюджет ошибки не укладывается, D={digits}")
            if plan.work_prec <= plan.n * 2.5432 + 1:
                raise AssertionError("Рабочая точность не вмещает d_n")

        # --- сквозные тесты: цифры против эталонов; блоки и процессы -----------------------
        known = OEIS_PREFIX.replace(".", "")
        for digits in (20, 200, 1500):
            result = compute_quiet(digits, Resources(1, 1, 1 << 30))
            flat = result.text.replace(".", "")
            if flat[:len(known)] != known[:len(flat)]:
                raise AssertionError(f"Префикс OEIS не совпал, D={digits}")
            # Независимый эталон: константа Глейшера из самого Arb (своя реализация).
            ctx.prec = required_bits(digits) + 64
            reference = arb.const_glaisher()
            if (_floor_scaled_pow10(reference.lower(), digits) != int(flat)
                    or _floor_scaled_pow10(reference.upper(), digits) != int(flat)):
                raise AssertionError(f"Не совпало с arb.const_glaisher, D={digits}")

        tiny = Resources(1, 1, 6000)            # крошечная память → много блоков, один процесс
        if compute_quiet(300, tiny).text != compute_quiet(300, Resources(1, 1, 1 << 30)).text:
            raise AssertionError("Многоблочный расчёт отличается от одноблочного")
        parallel = compute_quiet(300, Resources(2, 1, 6000))   # два процесса, память ограничена
        serial_small = compute_quiet(300, Resources(1, 1, 1 << 30))
        if parallel.text != serial_small.text:
            raise AssertionError("Параллельный блочный расчёт отличается от последовательного")
        shared_parallel = compute_quiet(300, Resources(2, 1, 1 << 30))
        if shared_parallel.text != serial_small.text:
            raise AssertionError("Однопроходный shared-memory расчёт отличается от последовательного")
        say("SELFTEST OK: d_n, решето, помощники, коэффициенты T_p, бюджет ошибки, "
            "цифры против OEIS/arb.const_glaisher, блоки и процессы")
    finally:
        ctx.prec, ctx.threads = old_prec, old_threads


def compute_quiet(digits: int, res: Resources) -> Result:
    """compute() без вывода (для тестов); при невезении повторяет с запасом бит."""
    import contextlib
    import io
    for attempt in range(MAX_ATTEMPTS):
        with contextlib.redirect_stdout(io.StringIO()):
            result = compute(digits, res, attempt)
        if result is not None:
            return result
    raise AssertionError("Не удалось сертифицировать цифры в тесте")


# ==========================================================================
# 9. Командная строка
# ==========================================================================

def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Строгое интервальное вычисление постоянной Глейшера—Кинкелина "
                    "(все параметры подбираются автоматически)")
    parser.add_argument("digits", nargs="?", type=int,
                        help="число цифр после запятой")
    parser.add_argument("--workers", type=int, default=None,
                        help="число процессов (по умолчанию: число ядер CPU)")
    parser.add_argument("--memory-gb", type=float, default=None,
                        help="ОБЩИЙ бюджет RAM в ГиБ на все процессы "
                             "(по умолчанию: 80%% свободной памяти)")
    parser.add_argument("--out-prefix", default=None,
                        help="префикс выходных файлов; по умолчанию A_<digits> "
                             "(создаются <prefix>_certified.txt и <prefix>_digits.txt)")
    parser.add_argument("--self-test", action="store_true",
                        help="выполнить самопроверку и завершиться")
    args = parser.parse_args(argv)

    if args.self_test:
        self_test()
        return 0
    if args.digits is None or args.digits < 1:
        parser.error("укажите положительное число digits или --self-test")
    if args.workers is not None and args.workers < 1:
        parser.error("--workers должен быть не меньше 1")
    if args.memory_gb is not None and args.memory_gb <= 0:
        parser.error("--memory-gb должен быть положительным")

    res = choose_resources(args.digits, args.workers, args.memory_gb)
    prefix = args.out_prefix or f"A_{args.digits}"
    for attempt in range(MAX_ATTEMPTS):
        if attempt:
            say(f"Интервал пока не фиксирует все цифры; повтор с запасом +{RETRY_EXTRA_BITS * attempt} бит.")
        result = compute(args.digits, res, attempt)
        if result is not None:
            cert_path, digits_path = write_result(result, prefix)
            report(result, cert_path, digits_path)
            return 0

    print("НЕ СЕРТИФИЦИРОВАНО: интервальные границы не подтвердили все цифры. "
          "Новый результат не записан; существующий файл не изменён.",
          file=sys.stderr)
    return 2


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except KeyboardInterrupt:
        print("\nОстановлено пользователем.", file=sys.stderr)
        raise SystemExit(130)
