# Мягкое алгебраическое декодирование кодов Рида — Соломона с энергетической фильтрацией кратностей в ДКМВ-модемах с $M$-FSK
# Soft-Decision Algebraic Decoding of Reed–Solomon Codes with Energy-Gated Multiplicity Assignment for $M$-FSK HF Modems

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25538352.svg)](https://doi.org/10.5281/zenodo.25538352)

[**Русская версия**](#описание-проекта-ru) | [**English Version**](#overview-en)

---

## Описание проекта (RU)

В репозитории размещён самодостаточный программный комплекс на языке MATLAB, реализующий алгоритмы и вычислительные эксперименты к статье:

> **А. А. Малютин, М. Д. Портниченко, А. Н. Зюзин**, *«Мягкое алгебраическое декодирование кодов Рида — Соломона с энергетической фильтрацией кратностей в ДКМВ-модемах с $M$-FSK»* (АО НВП «ПРОТЕК», г. Воронеж).

Программный комплекс не требует специализированных пакетов расширения (Communications Toolbox и др.): вся арифметика конечного поля $\mathrm{GF}(q)$, кодер Рида — Соломона, жёсткий декодер Берлекэмпа — Месси (BDD), алгоритмы Чейза-II и низкосложного декодирования Чейза (LCC), двумерная интерполяция Кёттера — Варди (KV) и рекурсивная факторизация Ротха — Рукаенштайна реализованы в чистом коде MATLAB (`src/rslib.m`).

### Назначение и основные результаты

Низкоскоростные режимы ДКМВ-модемов на основе некогерентной ортогональной манипуляции $M$-FSK ($M=16, 32$) с внешним кодом Рида — Соломона над полем $\mathrm{GF}(M)$ сохраняются в современной аппаратуре для обеспечения обратной совместимости по эфиру с парком радиостанций 1990–2000-х годов. Модернизация приёмного тракта путём перехода от жёсткого декодирования к мягкому алгебраическому декодированию Кёттера — Варди сталкивается с проблемой деградации в каналах с импульсными помехами: построчная нормировка апостериорных вероятностей на выходе демодулятора ($\sum_a \pi_{i,a} = 1$) скрывает аномальную мощность импульсного выброса и приводит к назначению максимальной кратности $m_{\max}$ ложным гипотезам (проигрыш $0{,}58$ дБ к жёсткому декодеру при малых ОСШ).

В пакете реализовано адаптивное правило назначения кратностей по нормированным энергетическим статистикам символа $e_i$ (по строке) и частотного тона $\vartheta_a$ (по столбцу матрицы квадратов огибающих $r_{i,a}^2$):

$$e_i = \frac{n \sum_{a} r_{i,a}^2}{\sum_{i,a} r_{i,a}^2}, \qquad \vartheta_a = \frac{\frac{1}{n}\sum_i r_{i,a}^2}{\frac{1}{nq}\sum_{i,a} r_{i,a}^2},$$

$$g_i = \frac{1}{1 + \exp\big(\kappa (e_i - \varepsilon)\big)}, \qquad \tilde{m}_{i,a} = \mathrm{clip}\!\left(\lfloor \gamma \pi_{i,a} g_i + \alpha \rho_{i,a} + \beta \rfloor,\, 0,\, m_{\max}\right).$$

* В позициях с $e_i > \varepsilon$ ($g_i < 1/2$) поражённый импульсной помехой символ переводится в стирание ($m_{\mathrm{fl}}=0$) или единичную кратность ($m_{\mathrm{fl}}=1$), что расширяет число исправляемых поражений с $t=8$ до $n-k=16$ для $\mathrm{RS}(31,15)$ и снижает вероятность отказа кадра ($\mathrm{FER}$) в **$2{,}5\text{--}55$ раз** при времени декодирования $30\text{--}48$ мс (менее $15\%$ длительности кадра в эфире $331$ мс).
* В частотных каналах с $\vartheta_a > \vartheta_{\mathrm{thr}}$ кратность поражённого узкополосной помехой тона ограничивается единицей, что снижает $\mathrm{FER}$ до **$3{,}9$ раза** при мощном тональном нажатии ($\mathrm{JSR}=-3$ дБ).

### Структура репозитория

```text
.
├── reproduce_all.m          # Мастер-скрипт проверки и воспроизведения всех таблиц статьи
├── CITATION.cff             # Метаданные для библиографической ссылки
├── LICENSE                  # Лицензия MIT
├── src/                     # Ядро алгоритмов декодирования и моделей канала
│   ├── rslib.m              # Арифметика GF(q), кодер РС, BDD, Чейз-II/LCC, интерполяция КВ, факторизация Ротха–Рукаенштайна
│   ├── rs_feats.m           # Вычисление нормированных статистик энергии символа e_i и тона \vartheta_a
│   ├── rs_mas.m             # Правило назначения кратностей с энергетическим фильтром
│   ├── rs_unfold.m          # Одношаговый и многошаговый (итеративный) контур декодирования
│   ├── rs_channels.m        # Генератор каналов C1 (АБГШ), C2/C2b (импульсная/пачечная помеха), C3 (узкополосная), C4/C4b (Ваттерсон)
│   ├── pi_from_r2.m         # Некогерентный мягкий демодулятор M-FSK (через масштабированную функцию Бесселя I_0)
│   ├── rs_eval.m            # Драйвер парного испытания декодеров на общих реализациях канала
│   ├── rs_gf_matvec.m       # Матрично-векторное умножение в поле GF(q)
│   ├── rs_inv_eval_matrix.m # Обращение матрицы вычисления информационного полинома
│   └── rs_getf.m            # Чтение параметров структур конфигурации
├── experiments/             # Скрипты вычислительных экспериментов (таблицы 2–7 и рисунки 1–2)
│   ├── rate_gain_check.m    # Таблица 2: аналитические границы HD и LIST при различных кодовых скоростях
│   ├── run_hi.m             # Подраздел 4.3 и рис. 1: выборка большого объёма в канале с АБГШ для RS(31,15)
│   ├── plot_rs31b.m         # Построение рис. 1 (кривые FER в АБГШ)
│   ├── run_ch.m             # Подраздел 4.4 и рис. 2: негауссовские сценарии C2, C2b, C3, C4, C4b
│   ├── summ_ch.m            # Сводка энергетических выигрышей по сценариям C1–C4b
│   ├── run_fx.m             # Таблица 3: сопоставление декодеров при равном среднем процессорном времени
│   ├── run_train3.m         # Таблица 4: настройка и проверка энергетического фильтра в сценариях C2–C4
│   ├── probe_nbi.m          # Исследование порога фильтрации тона \vartheta_thr при JSR = -9...-3 дБ
│   ├── run_gate2.m          # Проверка многошаговых режимов (T = 1, 2, 3) с энергетическим фильтром
│   ├── run_hi19.m           # Таблица 5: код RS(31,19) в канале с АБГШ
│   ├── run_fx19.m           # Подраздел 4.7: сопоставление по времени для кода RS(31,19)
│   ├── run_gate19.m         # Таблица 6: энергетический фильтр для кода RS(31,19)
│   └── run_mm.m             # Таблица 7: робастность фильтра к рассогласованию параметров помехи (фазы 0, A–E)
└── results/                 # Предвычисленные .mat-файлы всех прогонов для мгновенной сверки таблиц
```

### Быстрый старт в MATLAB

Откройте MATLAB в корневой папке репозитория и выполните одну из команд:

1. **Мгновенный вывод сводных таблиц статьи по предвычисленным данным (`results/*.mat`):**
   ```matlab
   reproduce_all('tables')
   ```
2. **Контрольный прогон в реальном времени (~1–2 минуты) на трех характерных сценариях (C1 АБГШ, C2 импульсная помеха, C3 узкополосная помеха) + вывод таблиц:**
   ```matlab
   reproduce_all('verify')
   ```
3. **Полный пересчёт всех таблиц и кривых с нуля:**
   ```matlab
   reproduce_all('full')
   ```

Все сравнения декодеров выполняются по парному плану на **одних и тех же реализациях канала** (при фиксированных зернах генератора случайных чисел `rng`), что обеспечивает точную воспроизводимость результатов.

---

## Overview (EN)

This repository provides a self-contained MATLAB simulation suite accompanying the paper:

> **A. A. Malyutin, M. D. Portnichenko, A. N. Zyuzin**, *"Soft-Decision Algebraic Decoding of Reed–Solomon Codes with Energy-Gated Multiplicity Assignment for $M$-FSK HF Modems"* (JSC NVP "PROTEK", Voronezh, Russia).

No external toolboxes (such as the Communications Toolbox) are required: finite-field arithmetic over $\mathrm{GF}(q)$, Reed–Solomon encoding, Berlekamp–Massey bounded distance decoding (BDD), Chase-II and Low-Complexity Chase (LCC) decoding, Koetter–Vardy (KV) bivariate polynomial interpolation, and Roth–Ruckenstein root factorization are implemented from scratch in pure MATLAB (`src/rslib.m`).

### Key Features

* **Legacy HF Waveform Compatibility:** Evaluates noncoherent $32$-FSK with outer $\mathrm{RS}(31,15)$ and $\mathrm{RS}(31,19)$ codes over $\mathrm{GF}(32)$ in standard $3$ kHz HF channels ($93.75$ Bd, $331$ ms frame duration).
* **Sign Reversal of Standard KV under Impulsive Noise:** Demonstrates that replacing legacy BDD with classical KV soft decoding in low-SNR impulsive channels causes a $0.58$ dB loss because row-wise probability normalization ($\sum_a \pi_{i,a}=1$) masks anomalous impulse energy and assigns maximum multiplicity $m_{\max}$ to spurious symbols.
* **Energy-Gated Multiplicity Assignment:** Introduces parameter-free frame-normalized symbol energy $e_i$ and tone energy $\vartheta_a$ statistics into the multiplicity assignment rule, converting impulse-corrupted symbols into erasures and reducing the Frame Error Rate ($\mathrm{FER}$) by **$2.5\times$ to $55\times$** at a runtime of $30\text{--}48$ ms per frame ($<15\%$ of the $331$ ms frame duration).
* **Equal-Runtime Benchmarks & Mismatch Robustness:** Compares BDD, Chase-II, LCC, single-pass KV, and multi-pass iterative KV across AWGN (C1), memoryless and burst impulsive noise (C2, C2b), narrowband tone jamming (C3), and two-ray Watterson fading channels (C4, C4b, ITU-R F.1487).

### Quick Start

Run in MATLAB from the repository root:

```matlab
reproduce_all('tables')   % Print precomputed paper tables from results/*.mat immediately
reproduce_all('verify')   % Run a 1-2 minute live verification on C1, C2, C3 + print tables
reproduce_all('full')     % Re-run all Monte Carlo simulations from scratch
```
