# Experiment 8b: the formula search for primes, done again with fair rules and controls

Dates: 3 and 4 December 2026. This redoes Experiment 8 after the review of Note C (items M1 to M6, S2, S4, S5, S8).
The old files in `results/exp8` were not changed.

## What the question is

For each zero we know its shift d from the smooth position, in units of gaps. The truth is a sum of waves, one per
prime power, with frequency ln p^m and amplitude 1/(pi m p^(m/2)). There are 47 such waves with frequency below 5.
How many of them does a formula search (symbolic regression, tool PySR 2.7.3) find from the first 100 or 1000 zeros,
how many waves does it report that are not there, and how does that compare with classical fits on the same points?

Sign: d_n = +S(gamma_n), with S(t) ~ - sum sin(t m ln p) / (pi m p^(m/2)). The old note had the opposite sign.

## The rules (the same for every run and every method; in `experiments/exp8b_common.py`)

- Hold-out: a fixed random quarter of the points is never shown to the search (`default_rng(2026 + N)`).
- Selection: of the formulas a run returns (one per size), take the one with the smallest squared error on the
  held-out quarter (the simplest one on ties).
- Reading: expand the formula so that products of sines become sums of waves (sympy `expand` + `TR8`), add up the
  amplitude per frequency, count a wave if its amplitude is at least 0.003 gaps.
- Matching: a wave is "prime power p^m" if its frequency is within a quarter of the frequency resolution of ln p^m
  (resolution 2 pi / range of t: 0.0283 for 100 zeros, 0.0045 for 1000). Other counted waves are "other waves"
  (false). Waves slower than a quarter resolution are "slow" (a trend). Terms that are not waves are listed apart.
- Chance that a random frequency passes the matching rule: 6% (100 zeros) and 1% (1000 zeros) between 0.5 and 2.6;
  13% and 2% between 0.05 and 5.
- Formulas with exp, log, division cannot be expanded; they are read from their spectrum on a fine grid.

Added after the first results (said so in the note): the "slow" class (it changes no prime-power count), and the
control "fake waves at random-matrix levels".

## Scripts

| script | what it does | output |
|---|---|---|
| `experiments/exp8b_common.py` | data sets, hold-out, selection, reading, matching | used by all |
| `experiments/exp8b_runs.py WORKER 3` | job queue for PySR, 3 threads per worker, caches each run | `runs/*.json` |
| `experiments/exp8b_baselines.py PART...` | classical parts: `reread`, `fourier`, `elsewhere`, `gue`, `greedy`, `greedy_splits`, `fake_leak`, `residual` | the `*.json` below |
| `experiments/exp8b_analysis.py` | reads all runs | `summary.json`, `tables.md`, figures |
| `experiments/exp8b_figures.py` | the three figures | `fig1_spectrum.png`, `fig2_size_time.png`, `fig3_residual.png` |
| `experiments/exp8b_tables.py` | LaTeX rows for the note and the numbers quoted in it | `tex/table_*.tex`, `numbers.json` |

Environment for every command: `JULIA_DEPOT_PATH=$PWD/.venv/julia_depot PYTHONPATH=$PWD/src`, run from
`experiments/` with `../.venv/bin/python`.

Files: `runs/` (118 runs), `logs/`, `summary.json`, `tables.md` (every run on one line), `numbers.json`,
`exp8_reread.json`, `fourier.json`, `elsewhere_peaks.json`, `gue_peak_check.json`, `greedy.json`,
`greedy_splits.json`, `fake_leak.json`, `residual_fourier.json`, four stored spectra (`spectrum_*.npz`).

## Settings of the formula search

PySR 2.7.3, 24 populations of 40, operators +, x, sin (no sine inside a sine), multithreading with 3 threads, stop
after a fixed time. No fixed random state (runs with threads are not reproducible), so runs are "repeats".
At most two runs at a time (6 threads in total). The machine was busy (load 17 to 83), so the same time on the clock
is not the same amount of search. Processor time per run: 190 to 400 s for 180 s runs, 630 to 1120 s for 600 s runs,
about 3780 s for 1800 s runs, about 3900 s for the 10-round runs. Seven early runs (three zeta runs at 180 s, four
noise-control runs) have no record; the process table showed about 250 s. All 118 runs: 11.1 hours on the clock,
20.0 hours of processor time.

## Results

### 1. Old formulas read again with the new reading (no new runs; `exp8_reread.json`)

- Zeta, 100 zeros, seed 1: the old table said 5, 7 and two wrong frequencies. Expanded, the formula has 2, 3, 5, 7
  and no wrong frequency.
- Old noise control, 100 points: seed 0 has 5 and 29 and 7 other waves (old table: none, 4 other); seed 1 has no
  prime power and 20 other waves (old: 4 other).
- Random-matrix rows: more slow waves than listed before; no prime power, as before.
- All other rows: unchanged.

### 2. Classical baselines (`fourier.json`, `greedy.json`, `greedy_splits.json`, `elsewhere_peaks.json`)

Found prime powers (+ other waves):

| method | 100 zeros | 1000 zeros | 10,000 zeros |
|---|---|---|---|
| Fourier transform of the zero counts, smooth count taken off | 5 (+0) | 41 (+0) | 47 (+0) |
| the same, smooth count not taken off (as in Experiment 8) | 5 (+1) | 41 (+1) | 47 (+0) |
| Fourier transform of the samples | 1 (+0) | 8 (+34) | 42 (+275) |
| greedy least-squares fit of waves, same hold-out rule | 5 (+0) | 41 (+0) | not run |

- The one false peak of Experiment 8 at 1000 zeros (frequency 0.052) is the smooth count; it goes away when the
  smooth count is taken off. Same at 100 zeros (frequency 0.068).
- Missed at 1000 zeros: Fourier 81, 103, 109, 125, 128, 139; greedy 32, 64, 81, 121, 125, 128.
- Greedy fit, ten other hold-out quarters: 39 to 41 prime powers and 0 to 3 other waves (1000 zeros); 4 to 12 and
  0 to 7 (100 zeros). Time: 0.3 s (100 zeros), 50 s (1000 zeros), one core.
- Floor: counts for 1000 zeros and more are the same for any floor from 0.001 to 0.004. With "6 times the median"
  alone there are 12 false peaks (1000 zeros) and 381 (10,000 zeros).
- At a threshold of 2% of the variance the transform of the counts shows 5, 14 and 11 prime powers.
- The peaks "elsewhere" in the transform of the samples are sums and differences of prime frequencies: 30 of 34
  (1000 zeros) are at ln of an integer that is not a prime power (chance share 4.5%); for 100,000 zeros 488 of 611 are
  at ln of an integer or of a fraction with denominator 2, 3, 5, 7 (chance share 1.7%). Three pure waves sampled at
  the zeros give the same kind of peaks (27 at 1000 zeros).
- Least-squares amplitudes at the zeros are below theory: 0.220 against 0.225 (p = 2), 0.129 against 0.142 (p = 5),
  0.076 against 0.096 (p = 11).
- Random-matrix levels, transform of the counts (script now stored, part `gue`): 29, 33, 36 peaks, all below
  frequency 0.62, none at a prime power (floor 0.033 = 6 times the median). With the floor 0.003: 865, 859, 837 peaks,
  of which 4, 1, 2 at prime powers; 2.6 expected by chance.

### 3. Formula search at size 30 and 180 s, with controls (`tables.md` part A)

| data | 100 points | 1000 points | greedy fit |
|---|---|---|---|
| planted wave ln 2 | found, 2 of 2 | found, 2 of 2 | found |
| planted waves ln 2, ln 3, ln 5 | all three, 2 of 2 | all three, 2 of 2 | found |
| the same + noise of the right size (0.098 / 0.144) | all three, 2 of 2 | all three, 2 of 2 (one run adds 3 other waves) | all three |
| the same + noise 3 to 5 times too strong (0.448 / 0.475) | "3" ; nothing | all three ; only "2" | nothing (+1 other) ; all three |
| fake primes: 15 waves at ln(p + 1/2) | 3 fake, 0 true (both runs) | 3 fake and one false "2" ; 4 fake, 0 true | 15 fake, 0 true |
| fake primes sampled at random-matrix levels | 4 fake, 0 true, 2 other (both runs) | 3 or 4 fake, 0 true | 6 / 15 fake, 0 true |
| zeta zeros | 2, 3, 5, 7 in 5 of 5 runs, 0 other | 3 or 4 prime powers (2, 3 always; 5 in four; 4 in two), 0 to 2 other | 2,3,4,5,7 ; 41 |
| random-matrix levels (5 samples x 2 runs, trend removed) | none in 10 of 10 (0 to 9 slow other waves) | none in 10 of 10 (1 to 11) | none in 9 of 10; one chance match "128" |

Held-out share explained, zeta: 0.81 to 0.84 (100 zeros; greedy 0.84), 0.54 to 0.71 (1000 zeros; greedy 0.96).

The false "2" in the fake-prime control (frequency 0.69310, amplitude 0.044) is not chance (`fake_leak.json`).
Over the zeros, two waves sin(at) and sin(bt) are not independent when a + b is ln of a prime power.
ln(p + 1/2) + ln 2 = ln(2p + 1), and 2p + 1 is prime for p = 2, 3, 5. Checks: a single fake wave fitted with a wave at
ln 2 gives amplitude 0.028, 0.027, 0.020 for p = 2, 3, 5; 0.005 to 0.013 for the other p with 2p + 1 a prime power;
at most 0.004 for the rest. With the three strongest fake waves in the model a wave at ln 2 has amplitude 0.043 and
lowers the held-out error from 0.0360 to 0.0343; waves at ln 1.9, ln 2.1, ln 3 change it by 1% or less. At
random-matrix levels the wave at ln 2 has amplitude 0.006 and does not help.

### 4. Larger formulas and longer runs, first 1000 zeros (`tables.md` part B, `fig2_size_time.png`)

| size limit | seconds | processor s (median) | runs | prime powers per run | other waves per run | found in any run |
|---|---|---|---|---|---|---|
| 30 | 180 | 280 | 5 | 3,3,3,3,4 | 1,2,0,0,0 | 2,3,4,5 |
| 30 | 600 | 970 | 5 | 3,4,5,3,4 | 2,0,0,2,0 | 2,3,4,5,7,11 |
| 30 | 1800 | 3780 | 2 | 5,5 | 0,0 | 2,3,4,5,7,11 |
| 60 | 180 | 290 | 5 | 4,5,6,4,3 | 1,0,0,0,6 | 2,3,4,5,7,11 |
| 60 | 600 | 960 | 5 | 3,5,4,5,7 | 4,0,4,4,2 | 2,3,4,5,7,11,13 |
| 60 | 1800 | 3770 | 2 | 5,8 | 4,1 | 2,3,4,5,7,11,13,19 |
| 100 | 180 | 300 | 5 | 3,3,5,3,2 | 8,9,20,7,10 | 2,3,4,5,11 |
| 100 | 600 | 950 | 5 | 3,6,7,4,5 | 12,11,0,15,2 | 2,3,4,5,7,11,13,19 |
| 100 | 1800 | 3790 | 2 | 5,5 | 12,2 | 2,3,4,5,7,8 |
| 30, wide operators | 180 | 400 | 3 | 5,3,5 | 4,13,19 | 2,3,4,5,8,125 (125: likely chance) |
| 60, wide operators | 180 | 390 | 3 | 5,2,3 | 6,3,3 | 2,3,4,5,8 |

- A formula of size 30 holds at most 5 waves (5k + 1 symbols for k waves with one common factor), size 60 at most
  11, size 100 at most 19. Size 30 reaches its ceiling in the long runs. Sizes 60 and 100 never do.
- Other selection rules (most accurate formula; simplest within 2% of the best held-out error) change single
  counts by at most 2 and no median (`summary.json`, keys `most_accurate_counts`,
  `two_percent_rule_counts`).
- Amplitudes are rough (0.36 to 1.2 times theory at size 30) because formulas give several waves the same factor.
- Ten formulas in a row (fit, subtract, fit again; 10 rounds of 180 s at size 30; about 3900 processor seconds):
  22 prime powers in both runs (2,3,4,5,7,8,9,11,13,17,19,23,29,31,37,41,43,47,53,59,67 and 71 or 79), with 9 and
  10 other waves (2 and 3 of them within one resolution of a prime power); held-out share 0.928 and 0.925.

### 5. Two-stage search (`tables.md` part E)

Table of the 47 peaks of the Fourier transform of 100,000 zeros with frequency w, power m, amplitude; 11 peaks held
out; operators +, x, /, exp, log, sqrt; size at most 15; 90 s; 5 runs. All five return 0.3183 exp(-w/2) / m with
small extra terms; largest difference from the true law on the 47 peaks 2.7 to 4.3 parts in 10,000; leading
constants 0.31826 to 0.31836 (1/pi = 0.31831). Two of the five formulas have a pole between two peaks (near w = 1.80).
Their held-out error (3.9 to 4.2e-6) is below that of the true law (5.9e-6): the extra terms fit the small errors of
the peaks. Primes only (34 peaks, 2 runs): 0.3182 exp(-w/2) with an extra term of relative size 1e-4.
The peaks were found, matched and labelled with m by us.

### 6. What is left after the primes (first 2000 zeros; `tables.md` part D, `residual_fourier.json`, `fig3_residual.png`)

Search on odd-numbered zeros, even-numbered held out. Share of variance explained, in per cent:

| data | runs | most accurate formula, search points | same formula, held out | chosen formula, held out | greedy fit, held out |
|---|---|---|---|---|---|
| real remainder | 3 | 6.7 to 7.2 | -12.3 to -3.4 | 0.0 to 0.1 | 0.0 |
| shuffled (10 shuffles) | 10 | 3.2 to 6.5 | -9.9 to -5.2 | 0.0 to 0.2 | 0.0 |
| shuffled + wave 0.0013 at frequency 0.9 | 2 | 8.8 to 10.1 | 1.8 to 2.5 | 5.8 (wave found, 2 of 2) | 5.8 |
| shuffled + wave 0.0026 | 2 | 21.8 to 22.0 | 15.1 to 15.6 | 17.7 to 18.3 (2 of 2) | 17.8 |
| shuffled + wave 0.0052 | 1 | 49.4 | 43.2 | 44.6 (1 of 1) | 44.6 |

- Periodogram of all 2000 points: largest amplitude 0.00057 (real) against 0.00056 (median of 200 shuffles); 37% of
  the shuffles have a larger peak. A planted wave of 0.0008 is above all 200 shuffles.
- The remainder is not white noise: neighbouring values have correlation -0.49 (shuffles within +-0.045), the same
  in each quarter (-0.46 to -0.52) and for five cut-offs of the prime sum (X = 13 to 3162: -0.49 to -0.52). The rms
  grows from 0.0032 (first half) to 0.0048 (second half). So this is a property of the cut prime sum. A search for a
  formula in t cannot see it.

## Checks made

- The reading of formulas was tested on products of sines, nested terms and chirps. Of the 91 direct runs, 85
  formulas (operators +, x, sin) were expanded exactly ("ok") and the 6 wide-operator formulas were read by
  spectrum. The other 27 runs are the 2 ten-round runs, 18 residual runs and 7 two-stage runs.
- The new Fourier and random-matrix numbers agree with the stored numbers of Experiment 8 (`experiment8_stored` in
  `fourier.json`; 29, 33, 36 peaks).
- The false low-frequency peaks equal the transform of the smooth count (1.3946 against 1.3946 at w = 0.05, 100 zeros).
- The two-stage targets are not centred; the residual targets are divided by their rms (0.0041) so the search works
  with numbers near 1.
- All three figures were looked at after the last change.

## What was not done

- Two very long runs (6000 s, sizes 60 and 100) were queued and not run; they are skipped unless `--long` is given.
- The 1800 s setting has 2 runs per size, not 5.
- No formula search on 10,000 zeros. No second tool (pyoperon could not be installed in Experiment 8).
- One fixed hold-out quarter for all formula-search runs (the greedy fit was also tried on ten other quarters).
- Seven runs have no record of processor time.
- Short single-thread analysis jobs ran next to the two workers a few times, so the 6-thread limit was passed by
  one thread for some minutes.
- Larger search budgets (many more populations, hours per run) were not tried.

## References one could add to `writeup/refs.bib` (not added; details must be checked by a person)

- A. M. Odlyzko, "On the distribution of spacings between zeros of the zeta function", Math. Comp. 48 (1987).
- H. L. Montgomery, "The pair correlation of zeros of the zeta function" (1973).
- Lomb (1976) and Scargle (1982) for the least-squares periodogram of unevenly spaced samples.
- A benchmark of symbolic regression (for example La Cava et al., 2021) and one paper on machine learning for
  discovery in pure mathematics (for example Davies et al., Nature 2021).
