# Experiment 16: checks and corrections for the prime-sum paper

Date: 3 December 2026. Purpose: repair the points of the referee report on `writeup/paperB_primes.tex`
that concern the prime sums (items M1-M9, M17, M18, S1-S5), with error bars and with every number
coming from a saved script. The paper written from these results is `writeup/paperB1_primesums.tex`.

## How to reproduce

All commands from the project folder, with `PYTHONPATH=src:experiments`. At most 5 threads were used.

| step | script | output | time |
|---|---|---|---|
| zeros | `exp16_zeros.py 1e6 10000`, `exp16_zeros.py 1e10 2000` | `zeros_*.npy` (python-flint, radius checked) | 3 + 6 min |
| prime sums, new windows | `results/exp16/run_windows.sh` (calls `exp16_window.py`) | `window_1e6_a.npz` (X = 1e4, 1e6), `window_1e6_b.npz` (X = 1e8), `window_1e10.npz` | 20 min |
| explicit formula, zeros 1-2000 and 10^4-11000 | `exp16_explicit.py` | `explicit_<window>.npz`, `explicit.log` | 10 min |
| random matrices, analysis | `results/exp16/run_analysis.sh` (`exp16_rmt.py 240 4`, `exp16_collapse.py`, `exp16_shapes.py`, `exp16_pole.py`, `exp16_lfun.py`) | `rmt.json`, `collapse.json`, `shapes.json`, `pole.json`, `lfunctions.json` and the `.log` files with the full tables | 10 min |
| figures | `exp16_figures.py` | `fig_collapse.png`, `fig_limit.png`, `fig_pole.png`, `fig_shapes.png`, `fig_lfunctions.png` | 1 min |
| comparison with experiment 13 | `exp16_formula_table.py` | `formula_table.json`, `formula_table.log` (our simulation, the simulation of experiment 13, the linear formula, the close-pair correction, the limit) | 1 s |
| check of the closed form | `exp16_formula_check.py` | `formula_check.json`, `formula_check.log` (closed form of the paper against quadrature of the general formula, 30 digits; pair formula for u >= 1; expansion; limit) | 1 min |

Shared code: `experiments/exp16_common.py` (fast prime sums by rotation, crossing finder, band-limit
recipe, block bootstrap). The new prime-sum code was checked against the stored estimates of
experiment 6 (1000 zeros at zero 10^6: largest difference 7e-6 of a gap).

## Definitions used everywhere

- Error of a zero = (estimate - true zero) / (2 pi / ln(t / 2 pi)); "rms" over the zeros of a window.
- Zero number k is where theta(t)/pi + 1 + S_X(t) passes k - 1/2 going up. Of the crossings within
  1.5 gaps of the true zero the middle one is taken (never more than one crossing in the new data).
- u for a sharp cut: ln(X*) / ln(t / 2 pi), X* = geometric mean of the largest prime power <= X and the
  next prime power. Reason: the sharp sum is the same for every cut-off between these two numbers,
  so the cut-off is only defined up to this interval. Experiment 6 used the lower end. The choice
  matters only for X below about 100 (X = 13: u changes by 4%, the prediction by 2 to 4%).
- Error bars: block bootstrap over consecutive zeros (blocks of 25, 400 resamplings; blocks of 5 to 400
  give the same error bar). They agree with the scatter between independent random-matrix samples of
  the same size (2.2% for 1400 levels at u = 1).
- Random-matrix prediction: 240 samples of 2000 unfolded GUE levels (seeds 5001-5240), sample treated
  as periodic, outer 15% dropped, staircase filtered at the exact u, crossing of k - 1/2 found on a
  grid with at least 24 points per cycle of the fastest wave and cubic interpolation. Statistical
  error of the prediction 0.15% (u <= 3). It agrees with the larger simulations of experiment 13
  within 0.7%.

## Results

### 1. The one-variable law (items M1, M2, S1)

Measured error / random-matrix prediction, sharp cut (full tables in `collapse.log`):

| window | zeros | u between 0.3 and 0.7 | 0.7 and 1.5 | 1.5 and 2.3 |
|---|---|---|---|---|
| zero 10^4 | 1000 | 0.94-0.97, mean 0.960 +- 0.010 | 0.94-1.02, mean 0.971 +- 0.008 | 0.94-1.01, mean 0.969 +- 0.010 |
| zero 10^5 | 1000 | 0.97-1.00 | 0.95-1.05 | 0.94-0.97 |
| zero 10^6 | 10000 (new) | 0.97-1.00, mean 0.987 +- 0.004 | 0.985-1.036, mean 1.004 +- 0.003 | 0.976 +- 0.008 (u = 1.61) |
| zero 10^8 | 1000 | 1.00-1.04 | 1.00-1.03 | - |
| zero 10^10 | 2000 (new) | 0.96-1.03, mean 0.986 +- 0.008 | 0.96-1.01 | - |

- Single points have errors of 2 to 3.5% (1000 zeros), 1.5 to 2.5% (2000 zeros), 0.7 to 1.1% (10000 zeros).
- The old sample of 500 zeros at 10^10 gave 0.90 to 0.96; the new sample of 2000 zeros gives 0.96 to
  1.03. The old "10% deficit at 10^10" was mostly a sampling fluctuation (the first 500 zeros have a
  smaller error than the next 1500; both codes agree on these 500 zeros).
- The large sample shows small real deviations: +3.6 +- 0.8% at u = 1.05, -2.4 +- 0.8% at u = 1.61.
  A bump of 2 to 5% just around u = 1 is seen in every window, and is larger at low heights.
- Below u = 0.3 (cut-offs with very few primes) the prime sum is up to 9% better than random matrices
  (ratios 0.908 to 1.004, weighted mean 0.948 +- 0.004 in the windows of 1000 zeros). The uncertainty of
  u is of the same size there (X = 13: the ratio moves by -+4% between the two ends of the interval).
- Zeros 1 to 2000 (u assigned to every zero, bins of u; pole term removed exactly): 0.89 to 0.93 for
  u < 0.6; 0.95 to 1.05 for 0.6 < u < 1.5; 0.905 to 0.976 for 1.5 < u < 3; 0.862 +- 0.015 for
  3 < u < 4 (zeros 101-1000); 0.80 +- 0.03 for 4 < u < 6 (zeros 1-100). So low zeros are located
  up to 20% better than the random-matrix prediction.
- u = 1 is reached only up to the window at zero 10^8 and u = 1.5 only up to zero 10^6; at zero 10^10
  the largest u is 0.92 (X = 10^8).

### 2. Prime sum against the same band limit on the true zeros (items M4, M5)

- Windows from 10^4 up (periodic recipe on the window, same central 70% of zeros): the ratio of the
  rms errors is, for u >= 0.3, 1.000 within 0.3% in the two new windows (0.9977 to 1.0009) and within
  1.1% in the others (0.994 to 1.010); the zero-by-zero correlation is at least 0.998 in the new
  windows and at least 0.977 in the others. The old ratios (0.83 to 1.09 in the old paper, 0.93 to
  1.20 in F6.17) came from comparing different sets of zeros and from putting the cut exactly on a
  prime power.
- Zeros 1 to 2000 and 10^4 to 11000 (exact explicit formula with 100000 zeros, no periodic window):
  the formula with the pole term reproduces every stored prime-sum estimate of zeros 101-2000 and
  10^4-11000 to 2.6e-4 of a gap or better (rms difference at most 9e-5). For zeros 1-100 the same
  holds outside the breakdown region (there the prime sum has several crossings).

### 3. Sharp cut against Euler product (item M3)

rms(Euler)/rms(sharp) - 1: -2 to -7% for X <= 7 from zero 10^4 up; about -2% (-1.4 to -2.4%, 2 to 3
standard errors) for X = 11 to 20 from zero 10^5 up; within -1.3 to +0.9% for X >= 30 from zero 10^4 up,
within +-0.4% for X >= 10^5.
Zeros 1-100: up to +10% (X = 200, 500). Full table at the end of `collapse.log`.

### 4. Shape test (items M5, M6, M7)

Direct predictions at the exact u_max, all zeros of the window, rms and median (`shapes.log`).

| window, X | u_max | best a measured | best a predicted | rms(best)/rms(sharp) measured | predicted | measured/predicted over all a |
|---|---|---|---|---|---|---|
| 10^6 (10000 zeros), 10^4 | 0.80 | 0.5 | 0.5 | 0.935 +- 0.011 | 0.946 +- 0.002 | 0.969-1.005 |
| 10^6, 10^6 | 1.20 | 0.25 | 0.25 | 0.863 +- 0.017 | 0.883 +- 0.003 | 0.956-1.006 |
| 10^6, 10^8 | 1.61 | 0.25 | 0.25 | 0.811 +- 0.022 | 0.826 +- 0.004 | 0.955-0.982 |
| 10^10 (2000 zeros), 10^4 | 0.46 | 1 | 1 | - | - | 0.977-1.004 |
| 10^10, 10^6 | 0.69 | 0.75 | 0.75 | 0.973 +- 0.017 | 0.989 +- 0.001 | 0.959-0.984 |
| 10^10, 10^7 | 0.80 | 0.5 | 0.5 | 0.952 +- 0.027 | 0.946 +- 0.002 | 0.962-0.979 |
| 10^10, 10^8 | 0.92 | 0.375 | 0.375 | 0.875 +- 0.030 | 0.912 +- 0.002 | 0.969-1.009 |

- The predicted best shape is the measured best shape in all seven cases. The neighbours of the best
  shape differ from it by 1 to 2 standard errors, so "best" is determined to about +-0.125 in a.
- The triangle (a = 0) is 51 to 76% worse than the sharp cut (predicted 56 to 74%).
- Medians of |error| agree with the random-matrix medians within 0.935 to 1.02. rms / median is 1.4
  for the sharp cut and up to 4.6 for a = 0.125 at u_max = 1.2: tapers have heavy tails.
- The triangle is systematically 3 to 4.5% better than predicted in the 10^6 window (3 to 4 standard errors).

### 5. Large-u limit (item M9)

rms error times u^2, GUE, 240 samples of 2000 levels: 0.0421 (u = 2), 0.0437 (4), 0.0448 (8),
0.0453 +- 0.00015 (16). The limit 1/(4 sqrt(3) pi) = 0.04594 is approached from below; as a fraction
of the limit the simulation gives 0.916 +- 0.002, 0.951 +- 0.002, 0.976 +- 0.002, 0.986 +- 0.003.
The formula of experiment 13 (linear formula times sqrt(1 - 0.0532/u)) gives 0.917, 0.955, 0.977,
0.988 (`formula_check.log`); it agrees with our simulation within 0.9% for 1 <= u <= 16, and the
simulation of experiment 13 agrees with ours within 0.7% (`formula_table.log`). The true zeros 1 to
2000 (pole term removed) follow the same 1/u^2 law up to u = 6 but 2 to 20% lower (`fig_limit.png`).

### 6. Pole term (items M17, S3, S4)

- The sharp sum equals the band-limited staircase of the zeros minus P = (1/pi) Im E1((-1/2 + it) ln X).
  The shift of each zero is P / m(u), m = 2u for u >= 1 (mean slope). Measured against this: rms ratio
  0.98 to 1.17 (0.98 to 1.06 for X >= 500), zero-by-zero correlation 0.92 to 0.99 (zeros 1-2000 and
  10^4-11000, every X below the breakdown with a predicted rms shift above 2e-4 of a gap).
- Breakdown point: the rms pole shift equals the large-u random-matrix error at
  X_b(t) = (t ln(t / 2 pi))^2 / 6. Binned by X / X_b, the ratio (prime sum) / (pole term removed) is
  1.05, 1.14, 1.32, 1.83, 3.1 at X / X_b = 0.06, 0.18, 0.56, 1.8, 5.6; the simple estimate
  sqrt(1 + X / X_b) gives 1.03, 1.09, 1.25, 1.67, 2.6. Window minima: X = 10^4, 10^6, >= 10^7 for
  zeros 1-100, 101-1000, 1001-2000; X_b at the geometric mean height: 2.2e4, 2.4e6, 2.1e7.
- Gonek's taper has its own pole term, (1/pi) Im F2((s - 1) ln X) in Gonek's notation. It matters
  only for the lowest zeros at the largest X: first zero at X = 3162: error -1.26e-3 of a gap without
  it, -2.4e-6 with it; rms over zeros 1-100: 0.00030 -> 0.00025. No visible change above zero 100.
- LeClair's rule (his Eq. 36) is derived from the pole term: his line before Eq. 36 is
  sqrt(p_N) cos(t ln p_N) / (pi t ln p_N), which is the leading term of P, and Eq. 36 follows by putting
  N at its largest allowed value t^2 and dividing by the slope of the smooth count. For N much below
  t^2 the pole part is far smaller than Eq. 36 and the error is the band-limit error, which the rule
  does not contain. Data: correlation with the rule 0.0 +- 0.1 everywhere except near X_b
  (0.60 and 0.85 for zeros 101-1000 at X = 10^6, 10^7; 0.62 for zeros 1001-2000 at 10^7; 0.53 for zeros
  1-100 at 10^4).

### 7. Dirichlet L-functions, data of experiment 6e with error bars (item S5)

Per bin of u the error bar of the ratio is 2 to 4%. For 0.6 < u < 2.6: zeta (zeros 31-483) 0.91-1.07,
character mod 3: 0.85-1.09, mod 4: 0.88-1.14, mod 5: 0.875-1.12; weighted means 0.974, 0.953, 0.958,
0.953. The bump at u = 0.9 to 1.0 is significant and common to all four (1.07 +- 0.035, 1.09 +- 0.03,
1.14 +- 0.04, 1.12 +- 0.03), and so is the deficit of 7 to 22% below u = 0.6 and of 5 to 13% for
1.5 < u < 2.3. The three characters (heights 65 to 790) behave like zeta at the same heights
(104 to 790); the deviations from random matrices are of the
size seen for zeta zeros 101-1000. One outlier: character mod 3 at u = 1.22: 0.850 +- 0.021.

### 8. Gonek's taper in the stored windows (direct predictions)

Measured / predicted rms error, u_max >= 0.3 (`collapse.json`, rows with cut "gonek"): 0.97 to 1.05 at
zero 10^6 and 10^8, 0.93 to 1.00 at zero 10^5, 0.88 to 0.97 at zero 10^4 (falling with u_max, 0.88 +- 0.03
at u_max = 2.2), 0.89 to 0.98 for the old 500 zeros at zero 10^10. Single points: 2 to 4.5%.

## Prior work: what was checked and how

- Checked on Crossref (bibliographic data): Montgomery 1973, Odlyzko 1987, Berry 1985, Berry 1988,
  Berry-Keating 1990, Aurich-Steiner 1992, Bogomolny-Keating 1996, Goldston 1987, Shirai-Takahashi 2003.
  Selberg 1946 is not on Crossref (volume and pages from second-hand sources, MR 0020594).
- Read in the text (arXiv versions): LeClair, Eq. (35) and (36) and the lines before them; Gonek 2012,
  Eq. (9), Theorem 3.1, the bound on F_2 and Eq. (54) (his modified product P*_X contains the pole
  factor exp(-F_2((s-1) log X)), and Eq. (54) is the staircase with smoothed steps); Ghosh 2022, Eq. (7)
  ("slope around gamma_0 x delta = -Im sum F_2(i(gamma_0 - gamma) log X)") and the fitted slope
  -0.6 + 3.1 log(t/2 pi), where the mean-slope formula of experiment 13 gives exactly 3.
- Not read (second-hand only): Goldston 1987, Chan 2006, Heap 2026, Hughes-Rudnick 2002, Main et al. 1998,
  Bogomolny et al. 2006, Forrester-Mays 2015, Rodgers 2013, Carneiro-Chandee-Milinovich 2013. These nine
  entries and their description come from `writeup/novelty_exp13.md`.
- Entries appended to `writeup/refs.bib` by this experiment: Montgomery1973, Odlyzko1987, Selberg1946,
  Berry1985, BerryKeating1990, AurichSteiner1992, BogomolnyKeating1996, ShiraiTakahashi2003, and the nine
  entries taken from `writeup/novelty_exp13.md`.

## A bug found and fixed on the way

The first version of `exp16_common.zero_errors` took the grid step as t[1] - t[0]. At t = 3.3e9 this
difference is rounded to five digits, and the estimates drifted by up to 0.1 gap along the window.
Fixed (step = (t[-1] - t[0]) / (n - 1)); the files in this folder were all made after the fix. The
stored results of experiment 6 are not affected (they interpolate on the grid values themselves).

## Limits

- Random-matrix predictions are for GUE in the large-matrix limit; real zeros at finite height differ
  from it by a few per cent, and this is what the ratios above measure.
- Zeros near 10^10 are computed in double precision from 96-bit values; phases t ln n are accurate to
  1e-5 there.
- The explicit-formula check uses 100000 zeros; for X >= 10^6 the truncated zero sum does not resolve
  single prime powers at X (relative width 1.3e-5), which limits that check to about 1e-4 of a gap.
- The bootstrap treats a window as stationary. Windows of 1000 zeros have rms errors that scatter by
  2 to 3% from window to window.

## State on 4 December 2026 and open items

- The paper `writeup/paperB1_primesums.tex` compiles (20 pages). It uses experiment 13 (formula, limit,
  simulation B, optimised weight, hold-out, low zeros) and the literature search `writeup/novelty_exp13.md`.
- Open in the paper: the line `%%EXP15-PENDING%%` in the section on Dirichlet L-functions (experiment 15
  was not finished; nothing from it is used), and one `%%CHECK` comment in the introduction that lists the
  papers cited from second-hand descriptions.
- CHECK notes that print in the reference list: Selberg 1946 (volume and pages), Heap 2026 (volume and
  pages), Shirai-Takahashi 2003 (statement not re-read), Connes-Consani-Moscovici (editors; existing entry).
- Not done: the Euler product and Gonek's taper on the new large samples; a proof of the sharp-cut
  explicit formula with error terms; any test of the optimised weight beyond the hold-out of experiment 13.
- The text for the lab log (corrections to the sections of experiments 6, 6c, 6d, 6e and a new section
  "Experiment 16") could not be saved as `FINDINGS_section.md` in this folder: the tool refused the file.
  It was handed over in the final report instead.
