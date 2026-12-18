# Glaisher–Kinkelin: Lean 4 / Mathlib

Небольшой формальный слой для шага сертификации цифр в
`verification/certificate.py`. Он адаптирует общие леммы о десятичной ячейке
из раздела D файла `lean/GolombDickman28_Bridge.lean` проекта Golomb–Dickman
(там они сформулированы для общих рациональных границ).

## Что доказывается

Файл [`GlaisherDecimalCell.lean`](GlaisherDecimalCell.lean) определяет
предикаты `InDecimalCell` и `InNatDecimalCell` и доказывает:

* `decimal_cell_unique`, `nat_decimal_cell_unique` — единственность метки
  полуоткрытой десятичной ячейки;
* `nat_division_decimal_cell` — связь целочисленного деления `N / d` с
  рациональной ячейкой `[q/d, (q+1)/d)`;
* `dyadic_certificate_decimal_isolation` — если
  `floor(loInt * 10^D / 2^S) = floor(hiInt * 10^D / 2^S) = n`, то любое
  рациональное `x` из `[loInt/2^S, hiInt/2^S]` лежит в
  `[n/10^D, (n+1)/10^D)`;
* `interval_isolates_nat_cell` — перенос членства в ячейке с концов на
  внутреннюю точку.

Это ровно та логика, которую проверяет `verification/certificate.py`:
`floor(10^D * A_lo) == floor(10^D * A_hi) == digits`. Файл не содержит
`sorry` и не объявляет `axiom`, но см. статус ниже.

## Статус проверки

**Пакет не скомпилирован.** В среде, где он готовился, не было исполняемых
файлов `lean` и `lake`. Наличие или отсутствие `sorry` не заменяет проверку
ядра Lean. Для сборки:

```bash
cd lean
lake update
lake build
lake env lean GlaisherDecimalCell.lean
```

Целевая версия — Lean `v4.36.0`, Mathlib `v4.36.0` (как в проекте
Golomb–Dickman). `lake-manifest.json` намеренно не выдумывался: его создаст
`lake update` после реальной загрузки зависимостей.

## Чего здесь нет

* Аналитические оценки `PROOF.md` (остаток Борвейна, производная по формуле
  Коши, ошибка фиксированной точки) не формализованы.
* Корректность `python-flint`/Arb и CPython не входит в ядро Lean.
* Конкретное 1 100 000-значное целочисленное сравнение (и текущее
  1 500 000-значное) не проверяется `native_decide` или `decide`; файл даёт
  общую лемму, а не машинную проверку всего сертификата.

Открытые пункты перечислены в [`OPEN_ITEMS.md`](OPEN_ITEMS.md).
