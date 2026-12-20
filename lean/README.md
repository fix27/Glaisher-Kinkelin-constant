# Glaisher–Kinkelin: Lean 4 / Mathlib

Формальный слой спецификации и сертификации для вычисления постоянной
Глейшера–Кинкелина в `glaisher_kinkelin_v7.py`.

## Файлы

* [`GlaisherKinkelinCore.lean`](GlaisherKinkelinCore.lean) — математическое
  ядро: определение постоянной, коэффициенты Борвейна `u_k`, `d_n`, `w_m`,
  приближение `η'_n(2)`, бюджеты ошибок и главная теорема сертификации
  цифр.
* [`GlaisherKinkelin.lean`](GlaisherKinkelin.lean) — умбрелла-модуль и
  вещественный мост от точных dyadic-границ из `A_<D>_certified.txt` к
  теореме сертификации.
* [`GlaisherDecimalCell.lean`](GlaisherDecimalCell.lean) — прежний общий
  слой о десятичных ячейках (адаптирован из раздела D пакета
  Golomb–Dickman): единственность ячейки и изоляция интервала.

## Что доказано

В `GlaisherKinkelinCore.lean` определены:

* `GlaisherKinkelin : ℝ` как
  `exp((γ + log(2π))/12 - ζ'(2)/(2π²))` через `riemannZeta` из Mathlib;
* `etaPrimeExact : ℝ` через `ζ'(2)` и `ζ(2) = π²/6`;
* `borweinU`, `borweinD`, `borweinW`, `borweinEtaPrimeApprox` и
  `gammaPrimeResidual` — точные аналоги формул из `PROOF.md` §1;
* `borweinTailError n = 12 exp(π/4) / (3 + √8)^n` и
  `fixedPointErrorBound n P = 2^(1-P) ceil(7 n (⌊log2 n⌋ + 1) / 5)`;
* `certifies_digits lo hi D := lo ≤ hi ∧ ⌊lo·10^D⌋ = ⌊hi·10^D⌋`.

Доказаны (без `sorry` и без собственных `axiom`):

* `glaisherKinkelin_exp_etaPrimeExact` — эквивалентная запись `A` через
  `η'(2)`;
* `fixed_point_per_term_error` — локальная оценка ошибки фиксированной точки
  на одном члене: из `0 ≤ X - q < 5/4` и `m ≥ 2` следует
  `0 ≤ X/m² - ⌊q/m²⌋ < 2`;
* `fixed_point_error_bound` — глобальная оценка суммы
  `Σ_{m=2}^n 2 log m / 2^P ≤ fixedPointErrorBound n P` (оценка ошибки
  фиксированной точки из `PROOF.md` §3);
* `etaPrime_error_add` — сложение бюджета хвоста и бюджета фиксированной
  точки;
* `tail_residual_le_pow_of_bound` — перевод оценки хвоста в оценку
  `2^{-e}`;
* `certification_implies_correct_digits` — **главная теорема**: если
  `lo ≤ A ≤ hi` и `certifies_digits lo hi D`, то
  `⌊A·10^D⌋ = ⌊lo·10^D⌋ = ⌊hi·10^D⌋`;
* `certifies_digits_iff_cell` — эквивалентность проверки floor попаданию
  всего интервала в одну полуоткрытую десятичную ячейку;
* `floor_nat_div_eq`, `dyadic_certificate_certifies_digits`,
  `certified_digits_sound` — мост от точной целочисленной проверки
  `n = loInt·10^D / 2^S = hiInt·10^D / 2^S` (формат сертификата) к
  вещественной теореме сертификации.

## Статус проверки

Пакет **скомпилирован** 19.12.2026 в Lean `v4.36.0` с Mathlib `v4.36.0`:

```bash
cd lean
lake update
lake build
```

`lake build` завершается успешно (единственные сообщения — предупреждения
Lean 4.36 о модульной системе импорта Mathlib, не ошибки). Проверка
`#print axioms` для главных теорем показывает только стандартные
`propext`, `Classical.choice`, `Quot.sound`; `sorryAx` отсутствует.

## Что не формализовано

* **`BorweinTailEstimate n`** — содержательная аналитическая оценка
  `|γ'_n(2)| ≤ 12 exp(π/4)/(3+√8)^n` из `PROOF.md` §2 (теорема Борвейна и
  интегральная формула Коши). В Lean она объявлена как `def ... : Prop` и
  передаётся в теоремы как гипотеза; это не `axiom` и не доказано.
* **Тождество Чебышёва** `d_n = T_n(3)` и тождество `w_m` не формализованы;
  в Python они проверяются точной целочисленной арифметикой.
* **Полная оценка фиксированной точки для алгоритма `accumulate_block`**
  не формализована: доказаны локальная оценка на член и суммовая оценка
  бюджета, но не разложение по простым `Σ_{p|m} ln p · v_p(m)` и не
  корректность рекурсии шаров Arb.
* **Корректность Arb/python-flint, парсера сертификата и целочисленной
  арифметики CPython** не входит в ядро Lean.
* **Конкретный сертификат на 1 500 000 знаков** (`S = 4 982 958`,
  `D = 1 500 000`) не проверяется `native_decide` или `decide`; мост
  `certified_digits_sound` параметрический, как и прежде.

Открытые пункты и план работ — в [`OPEN_ITEMS.md`](OPEN_ITEMS.md).
