# Постоянная Глейшера–Кинкелина: 2 000 000 десятичных знаков

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25486718.svg)](https://doi.org/10.5281/zenodo.25486718)

Постоянная Глейшера–Кинкелина задаётся формулой

$$
A=\exp\!\left(\frac{\gamma+\ln 2\pi}{12}-\frac{\zeta'(2)}{2\pi^2}\right)
=1.282427129100622636875342568869791727767688927325\ldots
$$

([OEIS A074962](https://oeis.org/A074962)). В репозитории лежит
интервальный сертификат первых **2 000 000** знаков после запятой,
вычисленных по формуле Борвейна для $\eta'(2)$ с доказанными оценками
остатка и ошибки фиксированной точки.

Автор расчётов, кода и сертификата: **Поздняков Константин Николаевич**
(Konstantin N. Pozdnyakov), Сургут, ХМАО — Югра, Россия,
[fix@inbox.ru](mailto:fix@inbox.ru).

## Текущий результат: 2 000 000 знаков

| Артефакт | Файл |
|---|---|
| Сертификат (`glaisher_certificate_v1`) | [`A_2000000_certified.txt`](A_2000000_certified.txt) |
| Цифры, одной строкой | [`A_2000000_digits.txt`](A_2000000_digits.txt) |
| Превью: первые/последние 1000 цифр | [`A_2000000_preview.txt`](A_2000000_preview.txt) |
| Частоты цифр и происхождение | [`A_2000000_digit_counts.md`](A_2000000_digit_counts.md) |
| Цифровые шаблоны и последовательности | [`A_2000000_digit_patterns.md`](A_2000000_digit_patterns.md) |
| Доказательная схема | [`PROOF.md`](PROOF.md) |
| Проверка без `python-flint` | [`verification/`](verification/README.md) |
| Анализ шаблонов и последовательностей | [`scripts/analyze_digits.py`](scripts/analyze_digits.py) |
| Генератор превью | [`scripts/make_preview.py`](scripts/make_preview.py) |
| Конвертер объединённого v6-вывода (для 1.5M) | [`scripts/split_v6_output.py`](scripts/split_v6_output.py) |
| Генератор с раздельными файлами | [`glaisher_kinkelin_v7.py`](glaisher_kinkelin_v7.py) |
| Архивный каталог запуска 2M | [`2000000/`](2000000/) |
| Предыдущий результат 1.5M | [`A_1500000_certified.txt`](A_1500000_certified.txt), [`A_1500000_digits.txt`](A_1500000_digits.txt), [`RELEASE_v1500000.md`](RELEASE_v1500000.md) |
| Lean-пакет шага сертификации | [`lean/`](lean/README.md) |
| Статья | [`paper/main-2000000.tex`](paper/main-2000000.tex), [`result_gk_2000000.pdf`](result_gk_2000000.pdf) |
| Архив Zenodo (DOI версии) | [10.5281/zenodo.25486718](https://doi.org/10.5281/zenodo.25486718), [record 25486718](https://zenodo.org/records/25486718) |
| Архив Zenodo предыдущей версии (1.5M) | [10.5281/zenodo.25405080](https://doi.org/10.5281/zenodo.25405080) |
| Concept DOI (все версии) | [10.5281/zenodo.25405079](https://doi.org/10.5281/zenodo.25405079) |
| История версий | [`CHANGELOG.md`](CHANGELOG.md) |
| Release notes v2000000 | [`RELEASE_v2000000.md`](RELEASE_v2000000.md) |
| Хеши канонических файлов | [`SHA256SUMS.txt`](SHA256SUMS.txt) |

Текущий результат получен напрямую `glaisher_v7` (архивный запуск
[`2000000/`](2000000/)), который пишет раздельные сертификат
`A_2000000_certified.txt` и файл цифр `A_2000000_digits.txt` (ASCII, LF).
В корне и в `2000000/` лежат побайтово совпадающие копии канонической пары.
Параметры запуска:

| Параметр | Значение |
|---|---|
| $D$ (знаков после запятой) | 2 000 000 |
| Версия вычислителя | `glaisher_v7` |
| Процессов / потоков FLINT | 12 / 1 |
| Бюджет RAM | 48 ГиБ |
| Время | 205 286.531 с (≈57.02 ч) |
| $n$ (членов формулы Борвейна) | 2 612 512 |
| $P$ (масштаб фиксированной точки) | 6 643 918 бит |
| `bits` / `work_prec` | 6 643 889 / 6 644 291 бит |
| `tail_exp2` / `fixed_exp2` / `zeta_error_exp2` | −6 643 891 / −6 643 891 / −6 643 889 |
| Показатель границ `A_lo`, `A_hi` | −6 643 921 (`S = 6 643 921`) |
| Ширина интервала | $1.725351\times10^{-2000011}$ (≈11 запасных знаков) |

Предыдущий результат на 1 500 000 знаков остаётся в корне
([`A_1500000_certified.txt`](A_1500000_certified.txt),
[`A_1500000_digits.txt`](A_1500000_digits.txt),
[`RELEASE_v1500000.md`](RELEASE_v1500000.md)). Он был получен `glaisher_v6`
в архивном запуске [`1500000/`](1500000/) (12 процессов, 40 ГиБ, 106 937.504 с,
$n=1{,}959{,}388$, $P=4{,}982{,}953$ бит, ширина
$1.669535\times10^{-1500011}$) и разделён скриптом
[`scripts/split_v6_output.py`](scripts/split_v6_output.py) без изменения
цифр. Первые 1 500 000 цифр текущего результата побайтово совпадают с этим
каноническим файлом.

## Сертификат и проверка

Сертификат хранит две точные dyadic-границы

```text
A_lo = A_lo_man16 * 2**A_lo_exp2
A_hi = A_hi_man16 * 2**A_hi_exp2
```

и `sha256_digits` — SHA-256 строки `1.<D цифр>` без перевода строки.
Проверяющий код убеждается, что обе границы после умножения на $10^D$
округлены вниз к одному и тому же целому, что это целое совпадает с файлом
цифр и что ширина интервала меньше $10^{-D}$:

$$
\left\lfloor 10^{D}A_{\mathrm{lo}}\right\rfloor
=\left\lfloor 10^{D}A_{\mathrm{hi}}\right\rfloor
=\left\lfloor 10^{D}A\right\rfloor .
$$

Проверка использует только стандартную библиотеку Python 3.11+ и точные
целые числа; `python-flint` для неё не нужен. Из корня репозитория:

```bash
python verification/verify_certificate.py \
    --cert A_2000000_certified.txt \
    --digits-file A_2000000_digits.txt \
    --sha256-manifest SHA256SUMS.txt
```

Ожидается `OK: 2000000 digits interval-consistent with certificate`, строка
`width: 1.725351 x 10^-2000011 (11 guard digits)`, совпадение
`sha256_digits`, `OEIS A074962 prefix: OK (109 digits)` и `MATCH` для обоих
файлов. Подробности формата и ограничений — в
[`verification/README.md`](verification/README.md).

Пересобрать превью текущего результата можно так:

```bash
python scripts/make_preview.py \
    --cert A_2000000_certified.txt \
    --digits-file A_2000000_digits.txt \
    --out A_2000000_preview.txt --count 1000
```

## Статус проверки

- Проверка сериализованного интервала, файла цифр, метаданных,
  `sha256_digits`, 109-значного префикса OEIS и совпадения первых 1 500 000
  цифр с каноническим `A_1500000_digits.txt` — **PASS**.
- Планировщик v7 `make_plan(2_000_000)` воспроизводит записанные в
  сертификате `bits`, `P`, `n`, `work_prec`, `tail_exp2` и `fixed_exp2`;
  `tail_exponent(n−1)` ниже целевого порога. Это проверка согласованности
  метаданных плана, а не независимый пересчёт интервала.
- Независимый полный Arb-пересчёт/аудит — **NOT_RUN**: проверка включения
  $A_{\mathrm{lo}}\le A\le A_{\mathrm{hi}}$ требует повторного запуска
  вычислителя. Итоговый статус — **INCOMPLETE**, а не `PASS`.
- `verification/verify_certificate.py` проверяет согласованность
  **сохранённого** интервала; он не доказывает, что этот интервал содержит
  $A$, и не заменяет `PROOF.md` или Arb-пересчёт.
- `verification/test_certificate.py`: 18 тестов, 16 проходят, 2 исторических
  теста пропущены (удалённые корневые файлы на 1 100 000 знаков). Добавлены
  проверки канонической пары на 2 000 000 знаков и её префикса на 1 500 000
  знаков. `verification/test_analysis.py`: 10 тестов, все проходят (шаблоны,
  A225763, A118420, сверка всех столбцов `A_2000000_digit_counts.md`).
  Совместный `unittest discover`: 28 тестов, 26 проходят, 2 skipped.
- Цифровые шаблоны и последовательности проверены по каноническому файлу:
  A229193 совпадает; у A225763 подтверждены первые пять членов и найдено
  продолжение `n=6 → 1551346`; строки `0123456789` и `9876543210` в первых
  2 000 000 дробных цифр не встречаются; полное покрытие всех строк длины
  `n ≤ 5` достигается на позициях 22, 495, 8268, 100426, 1098342.
  **Расхождение с цитированным значением:** последняя новая 3-значная строка
  `478` впервые встречается в позициях 8266–8268, то есть заканчивается на
  8268, а не на 7233 (на 7233 заканчивается `480` и начинается `058`).
  Для A118420 все десять длин дали вероятные простые (до L=527 — доказано
  `fmpz.is_prime`), исчерпывающий скан до L=1992 других простых префиксов
  не нашёл.
- `glaisher_kinkelin_v7.py` прошёл `python -m py_compile` и
  `python glaisher_kinkelin_v7.py --self-test` (Python 3.15.2,
  `python-flint` 0.9.0). Математика v7 совпадает с v6; изменён только формат
  записи результата.
- Lean-пакет в [`lean/`](lean/README.md) **скомпилирован** 19.12.2026 в
  Lean `v4.36.0` / Mathlib `v4.36.0` (`lake build` проходит). Он содержит
  формальную спецификацию алгоритма Борвейна, доказанные оценки
  фиксированной точки и теорему сертификации цифр, но по-прежнему не
  формализует аналитическую оценку хвоста Борвейна/Коши, не проверяет
  конкретный сертификат на 2 000 000 знаков и оставляет аналитическую
  оценку явной гипотезой `BorweinTailEstimate`.

## Воспроизведение

Зависимости: Python 3.11+, `python-flint` 0.9.x (модуль `flint`);
`psutil` необязателен и нужен только для более точной оценки свободной RAM.
Процессы, потоки и бюджет памяти подбираются автоматически; параметры можно
переопределить через `--workers`, `--memory-gb`.

```bash
python glaisher_kinkelin_v7.py --self-test
python glaisher_kinkelin_v7.py 2000000 --out-prefix A_2000000
```

v7 пишет `<prefix>_certified.txt` и `<prefix>_digits.txt` (ASCII, LF)
атомарно через `.tmp` + `os.replace`. Записанный запуск на 2 000 000 знаков
использовал 12 процессов, один поток FLINT на процесс, 48 ГиБ бюджета RAM и
около 57.0 часов; на другой машине время и число процессов будут другими.
Полный производственный пересчёт 2 000 000 знаков в рамках проверки релиза
не запускался. Старый объединённый формат `A = ...` от v6 сохранён в
`1500000/A_1500000.txt` вместе со скриптом
`1500000/Glaisher-Kinkelin_v6.py` как источник канонического разбиения
предыдущей версии.

## Доказательство и формализация

[`PROOF.md`](PROOF.md) выводит оценку остатка Борвейна, константу
$12e^{\pi/4}$ для производной по формуле Коши, ошибку фиксированной точки и
условие сертификации цифр. В [`lean/`](lean/README.md) формально определены
постоянная, коэффициенты Борвейна и бюджеты ошибок; доказаны главная теорема
сертификации `certification_implies_correct_digits`, вещественный мост от
dyadic-границ `certified_digits_sound`, локальная оценка фиксированной точки
и глобальная суммовая оценка `fixed_point_error_bound`; общая лемма о
десятичной ячейке сохранена в `GlaisherDecimalCell.lean`. Аналитическая
оценка хвоста (`BorweinTailEstimate`) и тождество Чебышёва пока не
формализованы, конкретные 2 000 000 знаков ядром Lean не проверяются.
Открытые пункты — в [`lean/OPEN_ITEMS.md`](lean/OPEN_ITEMS.md).

## Файлы и происхождение

- `A_2000000_certified.txt`, `A_2000000_digits.txt` — канонические
  раздельные артефакты текущего результата 2 000 000 знаков.
- `2000000/` — архивный каталог запуска `glaisher_v7`: копии канонической
  пары (побайтово совпадают с корневыми) и копия `glaisher_kinkelin_v7.py`
  (отличается от корневого файла только примерами в docstring).
- `A_2000000_preview.txt` — первые и последние 1000 цифр с метаданными и
  хешами; не заменяет канонический файл цифр.
- `A_2000000_digit_counts.md` — статистика частот по каноническому файлу
  цифр и проверки хешей.
- `A_2000000_digit_patterns.md` — отчёт по A229193, A225763, A118420,
  запрещённым строкам, последним новым строкам длины `n` и частотам цифр;
  все значения воспроизводятся скриптом `scripts/analyze_digits.py` (для
  проверки простых нужен `python-flint`, режим `--no-primes` — только
  стандартная библиотека).
- `verification/test_analysis.py` — тесты анализа цифровых шаблонов,
  включая сверку всех столбцов таблицы частот для 2 000 000 цифр.
- `A_1500000_certified.txt`, `A_1500000_digits.txt`,
  `A_1500000_preview.txt`, `A_1500000_digit_counts.md` — сохранённые
  канонические артефакты предыдущей версии 1 500 000 знаков.
- `1500000/A_1500000.txt` и `1500000/Glaisher-Kinkelin_v6.py` — архивный
  объединённый результат и исходник запуска v6; сохранены как происхождение.
- `1100000/` и `1100000v2/` — архивные каталоги результата на 1 100 000
  знаков; его корневые канонические файлы удалены при чистке репозитория,
  а первые 1 100 000 цифр текущего результата совпадают с прежним
  сертифицированным префиксом (через `A_1500000_digits.txt`).
- `glaisher_kinkelin_v7.py` — импортируемое snake_case-имя, раздельный
  вывод, та же математика v6.
- `scripts/split_v6_output.py` и `scripts/make_preview.py` — конвертер
  архивного v6-вывода и генератор превью; `scripts/analyze_digits.py` —
  генератор отчёта `A_2000000_digit_patterns.md`.
- `.gitattributes` фиксирует LF для канонических текстов (включая
  сертификаты, цифры, Python, Markdown, Lean и JSON); `.gitignore`
  ограничен Python/временными файлами и не скрывает опубликованные
  артефакты.
- `CITATION.cff` и `.zenodo.json` описывают версию 2 000 000 знаков.
  Архивный DOI текущей версии `v2000000` —
  `10.5281/zenodo.25486718` (Zenodo record 25486718), DOI предыдущей
  версии `v1500000` — `10.5281/zenodo.25405080`, concept DOI —
  `10.5281/zenodo.25405079`. Zenodo архивировал релиз `v2000000` из
  коммита `8eb7b8f` (тег `v2000000`); последующие коммиты — добавление DOI
  в документацию `4846589`, анализ шаблонов `6c9a0f0` и обновление
  release notes/статьи/манифеста — в архивный снимок не входят, но доступны
  в `main` и в актуальных заметках GitHub-релиза.

## Зависимости и ограничения

Доказательство включения условно опирается на корректность интервальной
арифметики [Arb](https://arblib.org/) (`python-flint`), теорему Борвейна и
формулу Коши для производной, а также на точную целочисленную арифметику
Python. Это не проверка в proof assistant. Хеши связывают имена файлов с
байтами, но без независимого доверенного источника ничего не доказывают.
Нормальность или иррациональность константы здесь не исследуются.

Лицензия: [MIT](LICENSE) © 2026 Поздняков Константин.

<details>
<summary><b>English summary</b></summary>

This repository contains an interval certificate for the first **2,000,000
decimal digits** of the Glaisher–Kinkelin constant
$A=\exp((\gamma+\ln 2\pi)/12-\zeta'(2)/(2\pi^2))$ (OEIS A074962), produced
directly by `glaisher_v7` (archived run `2000000/`: 12 processes, one FLINT
thread each, 48 GiB memory budget, 205,286.531 s, $n=2{,}612{,}512$,
$P=6{,}643{,}918$ bits, working precision $6{,}644{,}291$ bits). The
canonical files are `A_2000000_certified.txt` (dyadic endpoints, metadata,
digest) and `A_2000000_digits.txt` (`1.` + 2,000,000 digits, LF). The
interval width is $1.725351\times10^{-2000011}$ (about 11 guard digits).
The first 1,500,000 digits are byte-identical to the retained previous
canonical file `A_1500000_digits.txt`.

`A_2000000_digit_patterns.md` (generated by `scripts/analyze_digits.py`)
records the OEIS-style digit-pattern analysis: first occurrences (A229193),
the Earls sequence (A225763, extended with $n=6 \to 1551346$), prime-prefix
lengths (A118420; proved up to $L=527$, Baillie-PSW probable primes above
that, exhaustive BPSW scan to $L=1992$), forbidden strings, last new $n$-grams
and digit frequencies. It also documents a discrepancy in the quoted n=3
last-string position: `478` ends at position 8268, not 7233.

The pure-stdlib verifier `verification/verify_certificate.py` checks ASCII/LF
format, metadata consistency, $0<A_{\mathrm{lo}}<A_{\mathrm{hi}}$,
$\lfloor10^D A_{\mathrm{lo}}\rfloor=\lfloor10^D A_{\mathrm{hi}}\rfloor=$
the digits file, width below one decimal cell, the internal
`sha256_digits`, the 109-digit OEIS prefix, and optional pinned SHA-256
values. The v7 planner `make_plan(2_000_000)` also reproduces the recorded
`bits`, `P`, `n`, `work_prec`, `tail_exp2` and `fixed_exp2`, and
`tail_exponent(n-1)` is below target. These are consistency checks of the
serialized interval, metadata and files, **not** an independent Arb
re-audit. A full independent Arb re-audit is `NOT_RUN`, so the overall
status is `INCOMPLETE`, not `PASS`.

`glaisher_kinkelin_v7.py` keeps the v6 mathematics and writes the split
files. The Lean 4 / Mathlib package in `lean/` compiles with Lean `v4.36.0`
and Mathlib `v4.36.0`; it formalizes the Borwein coefficients and error
budgets, the decimal-cell isolation lemma, the main certification theorem
`certification_implies_correct_digits`, and the dyadic bridge
`certified_digits_sound`. The analytic Borwein/Cauchy tail estimate and the
Chebyshev identity remain unformalized (the former is an explicit hypothesis
`BorweinTailEstimate`), and the concrete 2,000,000-digit certificate is not
checked by the Lean kernel. The version DOI for this release (2,000,000
digits) is 10.5281/zenodo.25486718 (Zenodo record 25486718, archived from
tag `v2000000` / commit `8eb7b8f`; later DOI-metadata and digit-pattern
analysis commits are in `main` and these release notes but not in that
Zenodo snapshot); the previous version DOI (1,500,000 digits) is
10.5281/zenodo.25405080 and the concept DOI is 10.5281/zenodo.25405079.
License: MIT.

</details>
