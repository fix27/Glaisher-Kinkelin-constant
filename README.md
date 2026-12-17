# Постоянная Глейшера–Кинкелина: 1 100 000 десятичных знаков

Постоянная Глейшера–Кинкелина задаётся формулой

$$
A=\exp\!\left(\frac{\gamma+\ln 2\pi}{12}-\frac{\zeta'(2)}{2\pi^2}\right)
=1.282427129100622636875342568869791727767688927325\ldots
$$

([OEIS A074962](https://oeis.org/A074962)). В репозитории лежит
интервальный сертификат первых **1 100 000** знаков после запятой,
вычисленных по формуле Борвейна для $\eta'(2)$ с доказанными оценками
остатка и ошибки фиксированной точки.

Автор расчётов, кода и сертификата: **Поздняков Константин Николаевич**
(Konstantin N. Pozdnyakov), Сургут, ХМАО — Югра, Россия,
[fix@inbox.ru](mailto:fix@inbox.ru).

## Текущий результат: 1 100 000 знаков

| Артефакт | Файл |
|---|---|
| Сертификат (`glaisher_certificate_v1`) | [`A_1100000_certified.txt`](A_1100000_certified.txt) |
| Цифры, одной строкой | [`A_1100000_digits.txt`](A_1100000_digits.txt) |
| Частоты цифр и происхождение | [`A_1100000_digit_counts.md`](A_1100000_digit_counts.md) |
| Доказательная схема | [`PROOF.md`](PROOF.md) |
| Проверка без `python-flint` | [`verification/`](verification/README.md) |
| Генератор с раздельными файлами | [`glaisher_kinkelin_v7.py`](glaisher_kinkelin_v7.py) |
| Lean-набросок шага сертификации | [`lean/`](lean/README.md) |
| Хеши канонических файлов | [`SHA256SUMS.txt`](SHA256SUMS.txt) |

Канонический результат получен `glaisher_v6` (архивный запуск
[`1100000v2/`](1100000v2/)) и разделён на сертификат и файл цифр по
соглашению, принятому в проекте Golomb–Dickman. Параметры запуска:

| Параметр | Значение |
|---|---|
| $D$ (знаков после запятой) | 1 100 000 |
| Версия вычислителя | `glaisher_v6` |
| Процессов / потоков FLINT | 6 / 1 |
| Бюджет RAM | 20 ГиБ |
| Время | 79 375.415 с (≈22.05 ч) |
| $n$ (членов формулы Борвейна) | 1 436 889 |
| $P$ (масштаб фиксированной точки) | 3 654 181 бит |
| `bits` / `work_prec` | 3 654 153 / 3 654 446 бит |
| `tail_exp2` / `fixed_exp2` / `zeta_error_exp2` | −3 654 157 / −3 654 155 / −3 654 153 |
| Показатель границ `A_lo`, `A_hi` | −3 654 186 (`S = 3 654 186`) |
| Ширина интервала | $1.769595\times10^{-1100011}$ (≈11 запасных знаков) |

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
    --cert A_1100000_certified.txt \
    --digits-file A_1100000_digits.txt \
    --sha256-manifest SHA256SUMS.txt
```

Ожидается `OK: 1100000 digits interval-consistent with certificate`, строка
`width: 1.769595 x 10^-1100011 (11 guard digits)`, совпадение
`sha256_digits`, `OEIS A074962 prefix: OK (109 digits)` и `MATCH` для обоих
файлов. Подробности формата и ограничений — в
[`verification/README.md`](verification/README.md).

## Статус проверки

- Проверка сериализованного интервала, файла цифр, `sha256_digits` и
  109-значного префикса OEIS — **PASS**.
- Независимый полный Arb-пересчёт/аудит — **NOT_RUN**: промежуточные
  интервалы узлов/блоков в v6 не сохранялись, а проверка включения
  $A_{\mathrm{lo}}\le A\le A_{\mathrm{hi}}$ требует повторного запуска
  вычислителя. Итоговый статус — **INCOMPLETE**, а не `PASS`.
- `verification/verify_certificate.py` проверяет согласованность
  **сохранённого** интервала; он не доказывает, что этот интервал содержит
  $A$, и не заменяет `PROOF.md` или Arb-пересчёт.
- `glaisher_kinkelin_v7.py` прошёл `python -m py_compile`. Его
  `--self-test` и боевой расчёт требуют `python-flint`; в среде подготовки
  документации модуль `flint` не загрузился (DLL заблокирована политикой
  приложений), поэтому `--self-test` v7 здесь **NOT_RUN**. Математика v7
  совпадает с v6; изменён только формат записи результата.
- Lean-пакет в [`lean/`](lean/README.md) **не скомпилирован**: `lean`/`lake`
  в среде подготовки отсутствуют. Файл не содержит `sorry`/`axiom`, но это
  не заменяет проверку ядром.

## Воспроизведение

Зависимости: Python 3.11+, `python-flint` 0.9.x (модуль `flint`);
`psutil` необязателен и нужен только для более точной оценки свободной RAM.
Процессы, потоки и бюджет памяти подбираются автоматически; параметры можно
переопределить через `--workers`, `--memory-gb`.

```bash
python glaisher_kinkelin_v7.py --self-test
python glaisher_kinkelin_v7.py 1100000 --out-prefix A_1100000
```

v7 пишет `<prefix>_certified.txt` и `<prefix>_digits.txt` (ASCII, LF)
атомарно через `.tmp` + `os.replace`. Для 1 100 000 знаков в архивном запуске
v6 использовались 20 ГиБ бюджета RAM и около 22 часов; на другой машине
время и число процессов будут другими. Старый объединённый формат
`A = ...` от v6 сохранён в `1100000v2/A_1100000.txt` как источник
канонического разбиения; канонические файлы в корне получены из его
метаданных и строки цифр без изменения вычисленных значений.

## Доказательство и формализация

[`PROOF.md`](PROOF.md) выводит оценку остатка Борвейна, константу
$12e^{\pi/4}$ для производной по формуле Коши, ошибку фиксированной точки и
условие сертификации цифр. В [`lean/`](lean/README.md) вынесена общая лемма
о невозможности пересечь десятичную ячейку при совпадении floor у dyadic-
границ (адаптирована из раздела D Lean-пакета Golomb–Dickman); она **не**
формализует аналитическую часть и не проверяет конкретные 1 100 000 знаков.
Открытые пункты — в [`lean/OPEN_ITEMS.md`](lean/OPEN_ITEMS.md).

## Файлы и происхождение

- `A_1100000_certified.txt`, `A_1100000_digits.txt` — канонические
  раздельные артефакты (`_certified` + `_digits`).
- `glaisher_kinkelin_v7.py` — импортируемое snake_case-имя, раздельный
  вывод, та же математика v6. Старые
  `1100000/Glaisher-Kinkelin_v6.py` и
  `1100000v2/Glaisher-Kinkelin_v6.py` сохранены как архив (имя с дефисами
  неудобно для `import`).
- `A_1100000.txt`, `1100000/A_1100000.txt`, `1100000v2/A_1100000.txt` —
  исторические объединённые файлы v6; не удалены, чтобы не терять
  происхождение.
- `A_1100000_digit_counts.md` — статистика частот по каноническому файлу
  цифр и проверки хешей.
- `.gitattributes` фиксирует LF для канонических текстов (включая
  сертификаты, цифры, Python, Markdown, Lean и JSON); `.gitignore`
  ограничен Python/временными файлами и не скрывает опубликованные
  артефакты.
- `CITATION.cff` и `.zenodo.json` подготовлены без DOI: архивного DOI у
  этого репозитория пока нет, выдумывать его нельзя.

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

This repository contains an interval certificate for the first **1,100,000
decimal digits** of the Glaisher–Kinkelin constant
$A=\exp((\gamma+\ln 2\pi)/12-\zeta'(2)/(2\pi^2))$ (OEIS A074962), produced
by `glaisher_v6` (archived run `1100000v2`: 6 processes, 20 GiB memory
budget, 79,375.415 s, $n=1{,}436{,}889$, $P=3{,}654{,}181$ bits). The
canonical files are `A_1100000_certified.txt` (dyadic endpoints, metadata,
digest) and `A_1100000_digits.txt` (`1.` + 1,100,000 digits, LF). The
interval width is $1.769595\times10^{-1100011}$ (about 11 guard digits).

The pure-stdlib verifier `verification/verify_certificate.py` checks ASCII/LF
format, metadata consistency, $0<A_{\mathrm{lo}}<A_{\mathrm{hi}}$,
$\lfloor10^D A_{\mathrm{lo}}\rfloor=\lfloor10^D A_{\mathrm{hi}}\rfloor=$
the digits file, width below one decimal cell, the internal
`sha256_digits`, the 109-digit OEIS prefix, and optional pinned SHA-256
values. This is a consistency check of the serialized interval and files,
**not** an independent Arb re-audit. A full Arb re-audit is `NOT_RUN`, so the
overall status is `INCOMPLETE`, not `PASS`.

`glaisher_kinkelin_v7.py` keeps the v6 mathematics and writes the split
files. A Lean 4 / Mathlib skeleton in `lean/` adapts the generic decimal-cell
isolation lemma from the Golomb–Dickman project; it was not compiled here
(no Lean/Lake toolchain) and does not formalize the analytic bounds or the
concrete integer computation. Citation metadata (`CITATION.cff`,
`.zenodo.json`) intentionally contains no DOI. License: MIT.

</details>
