# Sources of the numbers in `writeup/noteE_waves.tex`

State of the project log when this table was made: `FINDINGS.md` up to entry F33.58 (25 December 2026, 11:18), with its note of 11:24 on F33.50. Three registered tests (Table 2, rows 31 to 33) were still running; no value of them was read for the note or for this table. The check of the bends at a second matrix size (`E/bends_size_check.txt`) had one finished window (zeta near 5); only that window was read.

How to read the table.

- "Log" is the entry of `FINDINGS.md`. "File" is the stored result. `E/` stands for `results/exp33/`, `T/` for `results/exp33_theory/`. All paths are relative to the project root.
- Flags in the last column:
  - **file**: the number is printed in the named file (rounded in the note).
  - **recount**: a count, a minimum or a maximum that the writer of the note took over the rows of the named file(s).
  - **arith**: small arithmetic by the writer from numbers of the named file(s) or of the log.
  - **log only**: the number is in the log entry; no stored result file with it was found.
  - **git**: read from `git log` (read-only); not in the log text.
  - **helper**: from a helper's report, not from a result file of the project.
  - **note D**: from `writeup/noteD_factor_law.tex`.
- Where the log and a file disagree, the note uses the file; the disagreement is named in the last column.
- Names: the measure that the log calls D(m) in F33.45, F33.53 and F33.58 is called B(m) in the note, because D is the curvature there. Euler's function is written E in the note.
- The phases, sizes and shares of one family are always in the same pair of files (`E/char_waves_<name>.txt` for shares and peaks, `E/phase_law_<name>.txt` and `.json` for phases and sizes). Names: chi3, chi4, chi7, chi8m (odd mod 8), chi5, chi8p (even mod 8), chi12.

## Summary, status box, Section 1

| Place | Numbers | Log | File | Flag |
|---|---|---|---|---|
| Summary | 113 cut-offs, c = 4 to 12 | F33.2, F33.8, F33.21 | `E/limits.txt` | file |
| Summary | seven characters, d = 4 to 9; four also d = 1 to 4 | F33.11 to F33.34, F33.33, F33.38, F33.52 | `E/char_waves/*.json`, `E/char_small/chi4.json`, `chi3.json`, `chi5.json`, `chi7.json` | file |
| Summary, Section 1 | zeta at one matrix size up to c = 14: 31 new cut-offs above 12 (without 13); 148 cut-offs when rows 21, 25, 28 were read; 160 since | F33.27, F33.46, F33.54(c) | `E/ahead_12_14.txt` (148 points, 31 new), `E/formula3_one_size.txt` (160 points) | file |
| Summary | root mean square of the waves 0.04 to 0.11 on the main scans | F33.11 to F33.34 | `E/char_waves_*.txt` (0.039 to 0.112) | recount. On the small scans it is 0.090 (chi3) and 0.155 (chi7), `E/char_small_chi3_formulas.txt`, `_chi7` |
| Summary, Section 5 | 33 phases; 25 within 0.065; 29 within 0.125 | F33.20, F33.25, F33.26, F33.30 to F33.34 | `E/phase_law_*.json`, `E/phase_checks.txt`, `E/all_integers_measure6_zeta_chi7_chi5.txt` | recount (Table 3) |
| Summary, Finding 2(a) | sizes 0.59 to 0.75 (main waves); 0.41 to 0.73 (20 weaker); 0.16 to 0.44 (5 tiny, below 0.2% share) | same | same files | recount; n = 4 and n = 9 are the JSON `size_ratio` divided by 2, because the JSON uses the first-order weight |
| Summary | size formula within about 20% | F33.42 | `E/kappa_check.txt` and Table 3 | arith (measured / formula 0.96 to 1.21) |
| Summary, status box | the size formula missed its band in the one registered test decided so far | F33.43, F33.46 | `E/size_ahead_new.txt` | file (row 28 below) |
| Summary, Section 4 | 46 decided: 34 held (two of them, rows 29 and 30, by rules judged badly made), 5 failed, 4 weak, 3 without such a verdict (row 28: a choice between two size formulas; row 15: not judged; row 1: set aside); 5 pending (rows 31(1), 31(2), 31(3), 32, 33) | rows of Table 2 | outcome files of the rows | recount |
| Summary | bends: steps of 1/64, one matrix size; the last 0.2 before a prime cut-off; not before 6 (zeta) and 15 (chi4) | F33.48, F33.53, F33.56 | see Section 8 below | file, recount |
| 1, Certified | 1024, 576 to 896, 256 bits | F33.2, F33.11, F33.33 | `E/char_waves/*.json` (bits), `experiments/exp33z_char_small.py` | file |
| 1, infinite matrix | N_1 = 16.5, 32.0, 209.6, 332.8 (c = 4, 5, 10, 12); z = 2.4, 3.5, 4.7; 306 matrices; 47 cut-offs with two sizes | F33.2, F33.8, F33.21 | `E/limits.txt` | file; 306 and 47 are recounts |
| 1, infinite matrix | curve measured at c = 5 and 8 | F32.21 | note D, Section 10 | note D |
| 1, infinite matrix | second scan: 89 cut-offs, sizes 80, 120, 180 | F33.9, F33.15 | `E/small_cutoffs.txt` | file |
| 1, error | 1.1% to 3.9%; 0.01 to 0.04 in ln eps; 0.15% in rho | F33.8 | `E/limit_check.txt` | file |
| 1, error | 0.004 in eta_1 | F33.8 | | log only |
| 1, one size | rms 0.075 | F33.11 | `E/char_waves_chi3.txt` (first line) | file |
| 1, one size | correlation 0.989; peaks 1.51, 0.79, 2.64, 2.10 at one matrix size | F33.11 | | log only (the peaks for an infinite matrix are in `E/frequency_law.txt`) |
| 1, characters | 81 cut-offs, c = 12 to 108, N = 93 to 933 | F33.11 to F33.34 | `E/char_waves/*.json` | recount |
| 1, characters | small scans of chi4 and later of chi3, chi5, chi7: 97 cut-offs each (d = 1 to 4), sizes 120 and 180 | F33.33, F33.36, F33.38, F33.52 | `E/char_small/chi4.json`, `chi3.json`, `chi5.json`, `chi7.json`; `E/char_small_chi4_formulas.txt`, `E/char_small_chi3_formulas.txt`, `_chi5`, `_chi7` | file |
| 1, characters | the two sizes in the three later scans: correlations of row 26 within 0.005, phases of the wave of 2 within 0.003 | F33.52 | `E/char_small_chi3_formulas.txt`, `_chi5`, `_chi7` | recount. The log says that the two sizes agree to 0.003 in every number; for chi7 the correlations differ by 0.005 (0.871 / 0.876 and 0.896 / 0.901), the size by 0.01 and the share by one point |
| 1, measuring | resolution 0.17 and 0.2 | F33.23 | | arith (1 / length of the scan) |
| 1, registered | "within four minutes" in rows 4, 12, 16, 22, 24 | | commit times | git |
| 1, registered | rows 25, 28, 29: the runs were under way or done when the prediction was committed; not read | F33.37, F33.43, F33.44 | | log only |

## Section 2 (earlier work)

| Place | Numbers | Log | File | Flag |
|---|---|---|---|---|
| Table 1, what the first two searches gave | all quotations, lemma and remark numbers, dates, the eleven values of ACL, 22%, 42%, 48 sign changes, (2, 2.27) | F33.13, F33.28 | `writeup/lit_check_exp33.md` | helper; not read by us |
| Table 1, Chekmachev | Theorem 1.2 (slope -2 beta^2, no jump); Theorem 8.14 (logarithmic cusp to the right); Remark 8.15; Appendix A.2: 0.01 to the left, 0.03 to the right; a dip to the right of 8 and 9, not of 6; c = 7.07 | F33.56 | `writeup/lit_check_exp33_bends.md` | helper; not read by us. F33.13 writes the slope with respect to ln c, the third report with respect to its own variable a; the note does not name the variable |
| Table 1, Carachalios and Fox; ACL; Mori; Connes and Consani | "the term is only bounded"; "upper bounds, not converged"; version 4 of Mori has the same sentences as version 2; Sections 2.2 to 2.4 with the primes 2, 3, 4, 5, 7 | F33.56 | `writeup/lit_check_exp33_bends.md` | helper; not read by us |
| Table 1, Luekens | Sections 8.1 and 8.3, Appendix B; grid 0.1; primes 23, 29, 31, 37; two controls (21.0 and 34.5); the quotation | F33.56 | `writeup/lit_check_exp33_bends.md` | helper; not read by us |
| Table 1, Groskin, Montgomery, rStation 67, Kim et al. | August 2026; Theorem 2.4; 27 October; the three quotations | F33.56 | `writeup/lit_check_exp33_bends.md` | helper; not read by us. Given names and titles of three of these records are not in our files (see the notes in `writeup/noteE_refs.bib`) |
| What was not found | 80 to 85%; about 35 of some 300 records | F33.28 | `writeup/lit_check_exp33.md` | helper |
| What was not found | a bend below a prime power, its shape, its sign and its absence where chi(p) = 0; the rule with Ramanujan's sum; a law for the sizes; the limits of the third search | F33.56 | `writeup/lit_check_exp33_bends.md` | helper |

## Section 3 (the law)

| Place | Numbers | Log | File | Flag |
|---|---|---|---|---|
| Finding 1 | rho from 5.94 to 9.59; eta_1 from 0.28 to 1.08 | F33.2, F33.22 | `E/limits.txt` | recount (minimum and maximum over the 113 rows). F33.2 and F33.3 write 5.95 for the minimum; the file has 5.9447 |
| after (2) | kappa = 9, 3, 1; C = 7/8, 1/8, -1/8 | F29.7, F33.19 | note D, Appendix F.3 | note D |
| after (2) | r_0 is 0.04 to 0.08 cycles | F33.19 | | arith from the formula at the cut-offs of the tests |
| Finding 2(a) | 0.35 to 0.66 at d = 1 to 4 | F33.36 | `E/char_small_chi4_n3.txt`, `E/char_small_chi4_n5.txt`, `E/char_small_chi4_above_1_2.25.txt` | file (0.66, 0.54, 0.52, 0.47, 0.40, 0.40, 0.48; 0.35 is the log's lower end) |
| Finding 2(a) | 0.57, 0.65, 0.84 (wave of 2 in chi3, chi5, chi7 at d = 1 to 4, size 180) | F33.52 | `E/char_small_chi3_formulas.txt`, `_chi5`, `_chi7` | file |
| Finding 2(b) | 1.5: 50% (zeta), 73% (chi3), 0.0%, 1.7%, 1.4%, 1.3% | F33.7, F33.16, F33.18, F33.25, F33.32, F33.34 | `E/frequency_law.txt`, `E/char_waves_chi3.txt`, `_chi4`, `_chi8m`, `_chi8p`, `_chi12` | file |
| Finding 2(b) | 2.667: 34%, 35%, 19%; 0.2%, 0.6% | F33.16, F33.32, F33.34, F33.18, F33.25 | `E/char_waves_chi4.txt`, `_chi8m`, `_chi8p`, `_chi3`, `_chi12` | file |
| Finding 2(c) | the two fitted pairs with m = 4 do not follow the sign rule | F33.54(a) | `E/pair_phases_characters.txt` (5/4 and 7/4 in chi3: 0.466 and 0.427 cycles off) | file |
| Finding 2(d) | 0.61 to 0.88 | F33.22 to F33.34 | `E/wave_formula_outcome_*.txt`, `E/wave_formula_insample.txt` | recount (0.611 to 0.878) |
| Figure 1 | rms 0.33; +0.665; 0.41 against 0.53 | F33.10, F33.22 | `E/extrapolate.txt` | file |
| Figure 2 | ranges and frequencies | F33.7, F33.16, F33.18, F33.25 | `E/fig_wave_spectrum_characters.png`, `E/char_waves_*.txt` | file |
| History (iv) | K = 0.70; n up to 16; nu at least 0.4 | F33.19, F33.21 | `E/wave_formula_prediction_zeta.txt` | file |
| History (v) | sizes at n = 4: 0.42 to 0.58 (weight n^(-1/2)); 0.85 to 1.17 (first-order weight) | F33.20, F33.26, F33.30, F33.31 | `E/phase_law_zeta_chi3_chi4.json`, `E/phase_law_chi7.json`, `E/phase_law_chi5.json` | file (larger values), arith (halved) |
| History (vi) | on 12 < c <= 14: formula 2 has 0.563, formula 1 0.838 | F33.46 | `E/all_integers_outcome_zeta12_14.txt`, `E/ahead_12_14.txt` | file. The first file prints "REGISTERED" for formula 2; formula 2 was never registered |
| History (vi) | 0.816 against 0.878; 0.096 against 0.075 (and chi3, chi4, chi7, chi12) | F33.30 | `E/all_integers_insample.txt` | file. The log says "formula 2 is NOT better"; by correlation it is worse in two families, better in two, equal in one |

## Section 4, Table 2

Registration times are commit times from `git log`; the hashes f9ff9cd, 3df431e, 9a22354, 46bf6e9, fe84bf1, 66700f6, a6e021d, 43a6fba, 441a890, dd3d3cb, 1eae6e6, 22332cb, af670d1, d17e59b, 4ea5901, eb3b669, 11e194a, 4150ede, 46e74a8 are from `git log` (flag git). The prediction files of rows 29, 30 and 31 are in those commits (`E/chirp_prediction.json` in 4ea5901, `E/char_bends_prediction_chi4.json` in eb3b669, `E/ahead_14_16_prediction.json` in 11e194a). Three times in the log text differ by one minute from the commits (06:45 / 06:44; 06:54 / 06:53; 07:11 / 07:12).

| Row | Numbers | Log | File | Flag |
|---|---|---|---|---|
| 1 | 0.45, 0.55; 0.740, 0.462, 0.589 | F33.1, F33.2 | `E/limits.txt` | file; "failed by the letter at c = 11" is the writer's reading |
| 2 | 2 ln n: 1.386, 2.197, 2.773, 3.219; limit 0.15; peaks 1.51 / 1.54 and 0.80 | F33.2, F33.3 | `E/cutoff_wave.txt` | the file now holds a rerun on c = 4 to 10; the numbers of the first 57-point run are log only |
| 3 | thresholds 0.6, 0.55, 0.4; +0.464, +0.517; 7.5625 | F33.4, F33.7 | `E/zero_model_prediction_7p5_10.json`, `E/zero_model_7p5_10.txt` | file |
| 4 | 60%, 40%; windows 1.44 to 1.56 and 0.77 to 0.89; 66.0%, 75.0%; peaks 1.51, 0.78; 3.9%; 49.5% | F33.6, F33.7 | `E/frequency_law.txt`, `E/frequency_law.json` | file |
| 5 | 0.0119, 0.0170, ratio 0.70; 77.3%; best 1.56; 74% (95th percentile) | F33.9, F33.15 | `E/small_cutoffs.txt` | file |
| 6 | 10.125 to 11.875; 0.6, 0.3; +0.665; +0.641; 0.148 against 0.142 | F33.10, F33.22 | `E/extrapolate.txt` | file. The log does not mention that the error of eta_1 is as large as the deviation |
| 7 | 10%, 50%; 0.0%; 2.67 (34%), 1.09 (22%) | F33.11, F33.16 | `E/char_waves_chi4.txt` | file |
| 8 | 30%; 0.70 to 0.90; 10%; 73.3%; 10.3% at 0.72 | F33.11, F33.18 | `E/char_waves_chi3.txt` | file |
| 9 | 0.78, 0.75, 0.8333; sizes 0.66, 0.68 | F33.12, F33.18, F33.25 | `E/second_wave.txt` | file |
| 10 | 0.6, 0.3; +0.945; errors 0.044 and 0.127 | F33.14, F33.22 | `E/delta_slope.txt` | file |
| 11 | 10%; 0.03; 1.3%, 0.6%; 0.0392; 0.72 (law 0.686); 0.039 | F33.17, F33.25 | `E/char_waves_chi12.txt` | file |
| 12 | 0.410, 0.350; 0.125, 0.25; 0.394 (0.016 off), 0.311 (0.039 off) | F33.19, F33.20 | `E/phase_law_prediction.json`, `E/phase_law_zeta_chi3_chi4.txt` | file |
| 13 | 30%; 0.920; 0.5 to 1.0; 29.8%; 0.928 (0.007 off); 0.59 | F33.19, F33.26 | `E/char_waves_chi7.txt`, `E/phase_law_chi7.txt` | file. The last line of `E/char_waves_chi7.txt` prints a verdict with the limits of chi3; not used |
| 14 | 10%; 0.857; 1.7%; 0.820 (0.037 off); 0.71 | F33.19, F33.32 | `E/char_waves_chi8m.txt`, `E/phase_law_chi8m.txt` | file. Same remark on the last line of `E/char_waves_chi8m.txt` (the log says so) |
| 14 | difference to chi4: 0.509 measured, 0.507 by the formula | F33.32 | | arith (0.820 - 0.311; 0.857 - 0.350) |
| 15 | 0.491; 15%; 6.6%; 0.462 (0.029 off); 0.71 | F33.19, F33.25 | `E/phase_law_chi12.txt` | file. The file prints "HELD"; by the 15% rule the test was not judged |
| 16 | 0.7, 0.4; 0.696; 0.878 | F33.21, F33.22 | `E/wave_formula_prediction_zeta.json`, `E/wave_formula_outcome_zeta.txt` | file |
| 17 | 0.611 | F33.21, F33.26 | `E/wave_formula_outcome_chi7.txt` | file |
| 18 | 0.5, 0.25; 0.804 (0.268); 0.736 (0.588) | F33.21, F33.25, F33.32 | `E/wave_formula_outcome_chi12.txt`, `E/wave_formula_outcome_chi8m.txt` | file |
| 19 | 30%; 0.519; 0.06, 0.125; 30.5%; 0.490 (0.029 off); 0.74; 0.705 | F33.24, F33.31 | `E/char_waves_chi5.txt`, `E/phase_law_chi5.txt`, `E/wave_formula_outcome_chi5.txt` | file. Last line of `E/char_waves_chi5.txt`: limits of chi3, not used |
| 20 | 10%; 0.504; 1.4%; 0.479 (0.026 off); 0.75; 0.721 (0.446) | F33.24, F33.34 | `E/char_waves_chi8p.txt`, `E/phase_law_chi8p.txt`, `E/wave_formula_outcome_chi8p.txt` | file. Last line of `E/char_waves_chi8p.txt`: not used (the log says so) |
| 21 | 0.7, 0.4; c = 4 to 14; 0.838 on the 31 new cut-offs; single waves only 0.544; all 148 cut-offs 0.845; root mean square 0.074 against 0.064 | F33.27, F33.46 | `E/ahead_12_14_prediction.json`, `E/ahead_12_14.txt` | file |
| 22 | 5.8333; 0.174, 0.286, 0.980; 0.125, 0.3 to 1.2, 0.25; 0.141 (0.033), 0.43; 0.930 (0.050), 0.51; 0.135 (0.150), 0.65 | F33.29, F33.30 | `E/all_integers_prediction6.json`, `E/all_integers_measure6_zeta_chi7_chi5.txt` | file |
| 23 | 0.335, 0.0917; 0.784, 0.0311; 0.125, 0.3, 0.15; 74%; 0.349 (0.015), 0.66; 0.769 (0.015), 0.54; 0.347, 0.763 | F33.33, F33.36 | `E/char_small_prediction_chi4_n3.json`, `_n5.json`, `E/char_small_chi4_n3.txt`, `E/char_small_chi4_n5.txt` | file |
| 24 | 0.743, 0.236, 0.731; 0.742 (0.001), 0.344 (0.109), 0.748 (0.017); 0.40, 0.40, 0.48; 0.006, 0.006, 0.049; 41 cut-offs | F33.35, F33.36 | `E/char_small_prediction_chi4_above.txt`, `E/char_small_chi4_above_1_2.25.txt` | file; "1 case in 16" is the log's (it assumes independent, uniform phases) |
| 25 | 0.7, 0.4; 0.890; all 148 cut-offs 0.886; root mean square 0.067 against 0.064 | F33.37, F33.46 | `E/ahead_12_14.txt` | file (outcome), log only (the rule) |
| 26 | 0.389, 0.500, 0.906; 0.06, 0.125; 0.7, 0.4; measured 0.402, 0.509, 0.867 (0.013, 0.009, 0.038 off); shares 80%, 63%, 58%; formula 3: 0.936, 0.870, 0.901; formula 1: 0.798, 0.782, 0.876; sizes 0.57, 0.65, 0.84; size 120 within 0.005 | F33.38, F33.52 | `E/char_small_chi3_formulas.txt`, `_chi5`, `_chi7` | file (outcome, and the law's phases, which the files print); log only (the rule; there is no prediction file). The log's "agree to 0.003 in every number" does not hold for chi7 (see Section 1 above) |
| 27 | step 1/64, size 240; one third, two thirds; J = -119.3, +1.7, +86.3; R = +99.6, -5.5, -45.5; 0.02 and 0.12 | F33.41, F33.48 | `E/bends.json` (87 runs), `E/bends.txt` | recount: J and R are not printed in a text file; the writer recomputed them from the values of ln eps in `E/bends.json` (-119.28, +1.67, +86.26; +99.58, -5.46, -45.54), and they agree with the log. 0.02 = 1.67 / 86.26 and 0.12 = 5.46 / 45.54, arith. The rule is log only |
| 27 | "seen later": J depends on the matrix size | F33.56 | `E/bends_size_check.txt` | file (Section 8 below) |
| 28 | 0.574; 0.79; 0.47 to 0.67; 0.69 to 0.89; size 0.76, phase 0.010 off; 0.575; missed by 0.09; wave of 3: 0.44 (0.68 on c = 10 to 12); wave of 4: 0.11 off | F33.43, F33.46 | `E/kappa_check.txt` and `T/tw12_size_vs_cutoff.txt` (0.574 to 0.575); outcome `E/size_ahead_new.txt` | file; 0.79 = 6.5 / (6.5 + 1.74), arith; 0.09 = 0.76 - 0.67, arith. The registration has 0.574, the outcome file and F33.46 have 0.575 |
| 29 | n = 2 to 600; 0.7, 0.4; 0.973, 0.794, 0.916; other weights 0.83 to 0.95; sizes 0.37, 0.10, 0.39 below m and 0.37, 0.12, 0.51 on the whole window | F33.44, F33.48 | `E/chirp_prediction.json`, `E/chirp_outcome.txt` (correlations; whole-window sizes), `E/bend_weights.txt` (sizes below m; other weights) | file (prediction and outcome), log only (the rule). F33.48 writes "0.37, 0.12, 0.39 with single waves alone", which mixes the two windows |
| 30 | +24.7, +0.4, -30.2, +35.4, +0.4, -33.5; size 200; 1 in 16 | F33.45 | `E/char_bends_prediction_chi4.json` | arith (the six values recomputed from the file by the rule of the log; they agree with the log) |
| 30 | B = +3.8, +0.4, -13.2, +16.4, -0.2, -1.8; 0.19 and 0.11; 1.05; 0.05, 0.44, 0.46, 0.15 | F33.53 | `E/char_bends.json` (the 174 runs of chi4), `E/char_bends_chi4.txt` | recount: the six values are not printed in a text file; recomputed from `E/char_bends.json` (3.760, 0.350, -13.156, 16.356, -0.191, -1.815), they agree with the log. Ratios to the law and 1.05 = 3 x 0.350 are arith. F33.53 says that the rule would have passed any negative value at 15 larger than 0.6; 0.6 (3 x 0.191 = 0.57) is the limit of the "failed" rule; "held" needed more than 1.05 |
| 31 | 24 new cut-offs, c = 14.0625 to 15.5; limits of row 21; window 13.5 to 15.5; 0.81 and 0.58; bands 0.71 to 0.91 and 0.48 to 0.68 | F33.50 | `E/ahead_14_16_prediction.json` (the two formulas on the new cut-offs) | log only (the rule and the two sizes); outcome pending. The log's note of 11:24 says the scan was restarted from c = 14.5 with one process per cut-off |
| 32 | m = 8 to 12; sizes 290, 390, 510, 650, 810; S = 218.9, 7.1, 131.8 at 5, 6, 7; factor 3 | F33.51 | `E/bends.json` | log only (the rule); outcome pending. S(6) = 7.13 from the stored runs; the log has 7.2 (the sum of the rounded values 1.7 and 5.5); the note uses 7.1 |
| 33 | m = 4, 5, 7, 8, 10, 11, 13, 14; size 200; +52.3, -58.6, +62.0, -60.9, +56.2, -49.2, +34.3, -29.7; 0.25; one third, two thirds | F33.58 | `E/char_bends_prediction_chi3.json` | arith (the eight values recomputed from the file by the rule of the log; they agree with the log); log only (the rule); outcome pending |
| The count | 46; 34; 5; 4; 1; 1; 1; two of the 34; five not decided | rows 1 to 33 | | recount |
| How to read it | 0.3 points; 0.2 points; a third of the limit; factor two; 73%; nine phases within 0.04 | rows 8, 13, 11, 5, 8; rows 12, 13(b), 14(b), 19(b), 20(b), 26(1) | files of those rows | arith, recount |
| How to read it | formula 1: five times at its threshold (three with the threshold 0.5), weak twice; formula 3: four of four | rows 16 to 21; rows 25, 26(2) | files of those rows | recount. F33.46 counts the passes of formula 1 without the remark on the lower threshold |

## Table 3 and Section 5

| Place | Numbers | Log | File | Flag |
|---|---|---|---|---|
| Table 3, zeta, one size | phases -0.019, -0.024, -0.009, -0.051; sizes 0.65, 0.48, 0.42, 0.41 | F33.20 | `E/phase_law_zeta_chi3_chi4.txt`, `.json` | file (n = 4: halved) |
| Table 3, zeta, infinite matrix | -0.005, -0.003, -0.001, -0.018; n = 6: -0.033, 0.43 | F33.23, F33.30 | `E/phase_checks.txt`, `E/all_integers_measure6_zeta_chi7_chi5.txt` | file |
| Table 3, chi3, chi4 | all entries | F33.20 | `E/phase_law_zeta_chi3_chi4.txt`, `.json` | file (n = 4 and n = 9: halved). F33.20 says that all 11 phases are within 0.065; chi4 at n = 9 is 0.129 off. F33.20 gives the sizes as 0.4 to 0.9; chi3 at n = 7 is 0.30 |
| Table 3, chi7 | all entries; n = 6: -0.150, 0.65 | F33.26, F33.30 | `E/phase_law_chi7.txt`, `.json`, `E/all_integers_measure6_zeta_chi7_chi5.txt` | file |
| Table 3, chi8m | -0.037, -0.063, -0.057, -0.140; 0.71, 0.52, 0.43, 0.44 | F33.32 | `E/phase_law_chi8m.txt`, `.json` | file |
| Table 3, chi5 | all entries; n = 6: -0.050, 0.51 | F33.31, F33.30 | `E/phase_law_chi5.txt`, `.json`, `E/all_integers_measure6_zeta_chi7_chi5.txt` | file. F33.31 does not mention n = 7 (0.164 off, size 0.16) |
| Table 3, chi8p | -0.026, -0.083, -0.058, -0.073; 0.75, 0.68, 0.72, 0.29 | F33.34 | `E/phase_law_chi8p.txt`, `.json` | file |
| Table 3, chi12 | -0.029, -0.087; 0.71, 0.73 | F33.25 | `E/phase_law_chi12.txt`, `.json` | file |
| Table 3, caption | 13 cases of 100 | | | arith (2 x 0.065) |
| Figure 3 | 0.696; rms 0.057 / 0.046, 0.056 / 0.047, 0.086 / 0.112, 0.048 / 0.066 | F33.22, F33.31, F33.32, F33.34 | `E/wave_formula_outcome_zeta.txt`, `E/wave_formula_insample.txt`, `E/wave_formula_outcome_chi8m.txt`, `_chi5.txt`, `_chi8p.txt`; picture `E/fig_wave_formula.png` | file |
| Frequencies | 1.506, 0.778; 1.503, 0.792 | F33.7 | | log only |
| Frequencies | peaks of zeta 2.09, 2.64, 1.04, 1.90; 0.4% | F33.7 | `E/frequency_law.txt` | file |
| Frequencies | peaks of the characters; unassigned peaks with their shares | F33.16, F33.18, F33.25, F33.26, F33.31, F33.32, F33.34 | `E/char_waves_*.txt` | file |
| Frequencies | chi8m: 45.6% and 58.6% | F33.32 | `E/joint_fit_chi8m.txt` | file |
| Phases | shares 0.15%, 0.17%, 0.01% | F33.20, F33.32, F33.31 | `E/phase_law_*.json` | file |
| Phases | shifts 0.109 / 0.096; 0.154 / 0.168; 0.510 / 0.534; 0.507 / 0.509 | F33.26, F33.31, F33.32, F33.34 | phase files of rows 12, 13, 14, 19, 20 | arith (differences of registered and of measured phases). The log gives 0.10 for the first shift; the registered phases give 0.519 - 0.410 = 0.109 |
| Phases | 0.001 to 0.018 for an infinite matrix | F33.23 | `E/phase_checks.txt` | file |
| Sizes | 0.200, 0.183, 0.232; 0.196, 0.209 | F33.23 | `E/size_and_small.txt` | file |
| Sizes | chi4, n = 3: 0.70, 0.66, 0.52; n = 5: 0.66, 0.54, 0.47 | F33.20, F33.36 | `E/phase_law_zeta_chi3_chi4.json`, `E/char_small_chi4_n3.txt`, `_n5.txt`, `_above_1_2.25.txt` | file |
| Sizes | 0.31 (4 values), 0.77 (2 values), 0.26 to 0.81; 1.74; 0.105; 0.147 | F33.37 | `E/size_trend.txt` | file |
| Sizes | formula 3: higher by 0.001 to 0.051; up to 27% too large | F33.37 | `E/formula3_insample.txt` | arith (column "3, pairs*" minus column "form. 1"; rms ratio 1.27). With the first rule for pairs formula 3 is lower than formula 1 for zeta and chi12; the log reports the better rule only and says so |
| Sizes | formula 3 in its registered tests: 0.890; 0.936, 0.870, 0.901; formula 1 there: 0.838, 0.798, 0.782, 0.876; 0.76 against 0.79 | F33.46, F33.52 | files of rows 21, 25, 26, 28 | file |
| Sizes, caution | wave of 3: 0.44 against 0.71 from the curve, 0.68 on c = 10 to 12; wave of 4: 0.11 off; 3 to 7.5 swings; seven fitted frequencies; up to 0.26 from one window to the next | F33.46 | `E/size_ahead_new.txt` | file; arith: 0.71 = t / (t + 1.74) with t = 13 / 3; swings = 2 x (1.5, 2.667, 3.75). Recount over the five windows of the file: the waves of 2 to 5 move by 0.01 to 0.26 between neighbouring windows (largest: the wave of 4, 0.45 to 0.71; the wave of 3, 0.68 to 0.44). The log says "about 0.1 to 0.2" and "3 to 7 swings" |
| Sizes, wave of 6 | 0.2 to 0.5%; 0.05 to 0.23, 0.12 to 0.31, 0.10 to 0.46 | F33.30 | `E/all_integers_measure6_zeta_chi7_chi5.txt` | file |
| Pair waves | zeta 3/2, 5/3; chi4 5/3; chi3 5/2 with shares | F33.20, F33.23 | `E/phase_checks.txt`, `E/phase_law_zeta_chi3_chi4.txt` | file |
| Pair waves | chi12 7/5; chi7 3/2; chi5 3/2; chi8m 5/3; chi8p 7/5; 9/7, 13/7, 11/7, 4/3, 5/4, 7/4 with their distances and shares | F33.25, F33.26, F33.31, F33.32, F33.34, F33.54(a) | `E/pair_phases_characters.txt` | file (stored since F33.54) |
| Pair waves | 34 pair waves; 16 within 0.065; 27 within 0.125; seven others | same | `E/phase_checks.txt` (10 pairs), `E/pair_phases_characters.txt` (29 pairs; 5 are in both) | recount over the two files. An earlier draft had "15 of 29" and "25", counted over the log entries. The stored file has six pairs that the log entries do not have (chi7 5/3: 0.094; chi8m 11/7: 0.042; chi8p 11/7: 0.175; chi3 7/2: 0.113, 5/4: 0.466, 7/4: 0.427) and lacks one that the log has (chi12 13/11: 0.122) |
| Pair waves | x* = 1.03, 1.04 | | | arith ((r + 1/r)/2) |
| Pair waves | 0.804, 0.721; 0.268, 0.446 | F33.25, F33.34 | `E/wave_formula_outcome_chi12.txt`, `_chi8p.txt` | file |

## Section 6

| Place | Numbers | Log | File | Flag |
|---|---|---|---|---|
| Defect 1 | +0.464, +0.517 | F33.7 | `E/zero_model_7p5_10.txt` | file |
| Defect 1 | 23%, 53%; 0.14, 0.64; 1864 zeros | F33.6 | `E/zero_weights.txt` | file |
| Defect 2 | 0.008, 0.082, 0.065, 0.033; 0.84, 0.15, 1.45, 0.44; 0.003, 0.001 | not in the log | `E/phase_checks.txt`, part (c) | file |
| Defect 3 | 1.08, 0.81, 0.38 against 0.68, 0.62, 0.79 | F33.42 | `T/tw12_size_vs_cutoff.txt` | file (helper's script, re-run by the coordinator) |
| Defect 4 | 0.35 (27%), 0.46 (26%) | F33.26, F33.31 | `E/char_waves_chi7.txt`, `E/char_waves_chi5.txt` | file |
| Defect 4 | end wave "nearly as strong" (0.44 against 0.53) | F33.42 | `writeup/phase3_waves.md`, 1.5; `T/tw1_integral_check.txt` | helper |
| Defect 5 | 0.24 of a spacing | F33.6 | `E/which_primes.txt` (0.239) | file |
| Defect 6 | 1.5 to 1.9 times | F29.7 | note D, Appendix F.3 | note D |
| 6.1, known | Remark 10.2(b), Lemma 5.7 | F33.28 | `writeup/lit_check_exp33.md` | helper; not read by us |
| 6.1 | K = 0.7041 | F33.28, F33.42 | `E/kappa_check.txt`, `T/tw4_norm_k.txt` | file |
| 6.1 | twelve scripts, two re-run, ten not | F33.42 | `T/` (tw1 to tw12) | file list |
| 6.1 (a) | 0.005 cycles | F33.42 | `writeup/phase3_waves.md`, 1.4; `T/tw1_integral_check.txt` | helper |
| 6.1 (b) | 0.87 (chi4), 0.94 (chi12) | | `writeup/phase3_waves.md`, 3.5 | helper; checked by the writer by hand to two digits |
| 6.1 (c) | formula (7) | F33.42 | `writeup/phase3_waves.md`, 3.3; `experiments/exp33zf_kappa_check.py` | helper; not checked line by line |
| 6.1 (c) | 0.55 to 0.74; measured / formula 0.96 to 1.21 | F33.42 | `E/kappa_check.txt`, Table 3 | arith. The log gives 0.69 and 0.71 as measured sizes of chi3 and chi4; the files give 0.68 and 0.70 |
| 6.1 (c) | 0.35 to 0.44 against 0.30 to 0.48 | F33.42 | `writeup/phase3_waves.md`, 3.5; `T/tw9_kappa_small.txt` | helper |
| 6.1 (c) | row 28: size 0.76; formula 0.575, band 0.47 to 0.67; curve 0.79 | F33.43, F33.46 | as row 28 | file |
| 6.1 (c) | 0.525, 0.546, 0.559, 0.568, 0.575 against 0.61, 0.62, 0.66, 0.75, 0.76 | F33.42, F33.43, F33.46 | `E/size_ahead_new.txt` | file. The older file `E/size_ahead_old.txt` (17 points on c = 10 to 12) had 0.78 where the new one (21 points) has 0.75; the note uses the new file |
| 6.1 (c) | wave of 5: 0.43, 0.49 against 0.26, 0.27 | F33.35, F33.42 | `writeup/phase3_waves.md`, 3.5; `E/which_cutoff_enter5.txt` | file for 0.26, 0.27 (the log and the report write 0.25) |
| 6.1 (c) | 9, 11, 13 in chi4: 0.55 against 0.40 to 0.48 | F33.36, F33.42 | `E/kappa_check.txt`, `E/char_small_chi4_above_1_2.25.txt` | file |
| 6.1 (d) | ten digits at c = 1.5 to 2; not positive at 2.125 | F33.40 | `E/no_primes.txt` | file |
| 6.1 (e) | 0.985 to 1.000 | F33.42 | `T/tw11_duality.txt` | file (helper's script, re-run by the coordinator) |
| 6.1 (f) | 13 times too small; about twice too strong | F33.42 | `writeup/phase3_waves.md`, 3.6 and 4.3 | helper |

## Section 8 (bends below whole-number cut-offs)

All of this is at one matrix size. "Curvature" is the second difference of ln eps with the step 1/64, times 64^2. The files print it rounded to whole numbers; values with one decimal are recounts from the stored runs.

| Place | Numbers | Log | File | Flag |
|---|---|---|---|---|
| Opening | zeta: m = 5, 6, 7, size 240, 87 runs; chi4: m = 5, 6, 7, 13, 14, 15, size 200, 174 runs; summed law over n = 2 to 600 | F33.41, F33.44, F33.45, F33.48, F33.53 | `E/bends.json`, `E/char_bends.json`, `E/chirp_prediction.json`, `E/char_bends_prediction_chi4.json` | recount (runs; every run is marked simple and even); file |
| Opening | "sharp bend": the last 0.2 before m | F33.56 | | a definition of the note; the correlations below are taken on the 17 steps below m (0.27) |
| What is known | all statements | F33.56 | `writeup/lit_check_exp33_bends.md` | helper; not read by us |
| Finding 4(a) | R = +99.6, -45.5 | F33.48 | `E/bends.json` | recount (see row 27) |
| Finding 4(a) | chi4: the curvature reaches +7, -19, +17 in the last step before 5, 7, 13 | F33.53 | `E/char_bends.json` | recount (6.6, -18.7, 17.2) |
| Finding 4(a) | correlations 0.973, 0.916 (zeta); 0.988, 0.955 (chi4) | F33.48, F33.53 | `E/chirp_outcome.txt`, `E/char_bends_chi4.txt` | file |
| Finding 4(a) | sizes 0.37, 0.39 (0.51 on the whole window); 0.44, 0.46; 0.15 at 5 in chi4 | F33.48, F33.53 | `E/bend_weights.txt`, `E/chirp_outcome.txt`; `E/char_bends.json` with `E/char_bends_prediction_chi4.json` | file (zeta); arith (chi4: measured B over the law's B: 13.156 / 30.2, 16.356 / 35.4, 3.760 / 24.7). F33.53 lists 5 in chi4 with "the shape the summed law gives and 0.4 to 0.5 of its size"; the size there is 0.15 and the file's correlation is -0.885 |
| Finding 4(b) | curvature below 0.9 in size at 6 and 14 in chi4 | F33.53 | `E/char_bends.json` | recount (largest 0.56 and 0.85 over the two windows) |
| Finding 4(c) | zeta at 6: R = -5.5; 0.794; 0.10; law -143, -223, +230; curve -2, -8, +13 | F33.48 | `E/bends.json`, `E/chirp_outcome.txt`, `E/bend_weights.txt` | recount (R); file |
| Finding 4(c) | chi4 at 15: from +1 to -1; 0.05 | F33.53 | `E/char_bends.json`, `E/char_bends_prediction_chi4.json` | recount (largest curvature 1.15); arith (1.815 / 33.5) |
| Finding 4(d) | J = -119.3, +1.7, +86.3 | F33.48 | `E/bends.json` | recount (see row 27) |
| Finding 4(d) | chi4 at 5, 7, 13: -27, +47, -42; zeta at 7: +3, -80, +90 | F33.53, F33.48 | `E/char_bends.json` (-26.7, 46.8, -42.3); `E/chirp_outcome.txt` | recount; file |
| Finding 4(d) | sizes 160 and 240 near 5: at most 9.6 apart on the twelve steps below 5, where they reach 101.8; the six values of the last three steps; up to 72.6 apart at 5 and above; the six values there | F33.56 | `E/bends_size_check.txt` | file (72.632; the two rows of values); arith (9.6 = 101.8 - 92.2). The log and the coordinator write "within 5 to 10%"; one step differs by 10.3% (-39.9 against -35.8) and one near a zero by more (2.2 against 3.9) |
| Finding 4(d) | pending mark: the other windows | F33.56 | `E/bends_size_check.txt` | not complete when read (chi4 at 13: 28 of 29 runs; the others 0 of 29) |
| Figure 4 | factors 0.4 and 0.45; grey zone; 0.15 | F33.54(d), F33.56 | `E/fig_bends.png`, `experiments/exp33zo_fig_bends.py` | file (the factors are set in the script); the heading inside the picture is cut off in the note |
| No sum of single waves | 0.37, 0.10, 0.39; 0.84, 0.22, 0.81; 0.50, 0.13, 0.45; "about four times" | F33.48 | `E/bend_weights.txt` (columns all, pp, low) | file; arith (0.37 / 0.10, 0.84 / 0.22, 0.50 / 0.13 and the same with 7: 3.5 to 3.9) |
| No sum of single waves | correlations 0.79 to 0.97; 0.84 to 0.95; 0.83 to 0.89 | F33.48 | `E/bend_weights.txt` | file |
| No sum of single waves | near 2, 3, 4: 0.91 to 0.96 at 0.18 to 0.34 of the size; 0.96 to 0.97; 0.26, 0.48 against 0.98 to 1.00 | F33.44 | `E/chirp_stored.txt`, `E/chirp_primes_vs_all.txt` | file |
| Remark | without the term of 5, size 240: odd block negative from 5 + 2/64, even block from 5 + 5/64 | F33.55 | `E/without_p_5.txt` | file. The log writes "about 5.02" and "about 5.07"; the first negative values in the file are at 5.031 and 5.078 |
| (1) | k = 5, 6, 7; m = 2, 3, 5, 6, 7, 10; 18 ratios within 0.010 | F33.49 | `E/ramanujan.txt`, part 1 | file; recount (largest distance 0.010, at m = 7, k = 7) |
| (2) | Hardy's identity; partial sums to m = 200 000 within 0.0003 | F33.49 | | arith by the writer (1.2877, -0.0001, 1.6676 against 1.2876, 0, 1.6679 for k = 5, 6, 7). The reference (Hardy, 1921) is from the log; it is not in our files and was not read |
| (2) | squarefree m up to 30; +12, +12, +28 against -2, -8, +13; 0.38, 1.49, 0.21 | F33.49 | `E/ramanujan.txt`, part 2 | file. The log quotes only the curvatures at 6 |
| (3) | scan c = 4 to 14, single waves of 2 to 7 and 13 pair waves; 3/2, 5/2, 7/2: within 0.05 cycles; 0.44, 0.46, 0.38; K_n = 0.69, 0.51, 0.45, 0.43, 0.26 | F33.49 | `E/pair_sizes.txt` (160 points) | file |
| (3) | 0.86, 1.07, 1.46 | | `E/pair_sizes.txt` | arith (0.44 / 0.51, 0.46 / 0.43, 0.38 / 0.26) |
| (3) | halves: 0.34 to 0.44; 5/4: 0.24, 1.16, 1.52; 7/5: 0.62, 1.19, 2.31; 7/6 | F33.49 | `E/pair_sizes.txt` (c = 4 to 9 and 9 to 14) | file. The log reports the whole scan only |
| (4) | Moebius weights, m up to 30: -55, -90, +114; 0.34, 0.22, 0.30; at 6: 0.20, 0.58, 0.27, 0.24, 0.22 for m up to 2, 3, 6, 10, 30 | F33.49 | `E/bends_with_pairs.txt` | file |
| (4) | a = 1.3: 0.42, 0.34, 0.30; a = 1.5: 0.55, 0.52, 0.31 | F33.57 | `E/pair_weight_scan.txt` | file. Its row a = 0 has 0.38, 0.10, 0.38 where `E/bend_weights.txt` has 0.37, 0.10, 0.39 (two scripts) |
| (4) | K_n is 0.4 to 0.7 | | Table 3; `E/pair_sizes.txt` | recount (a round range) |

## Sections 7 and 9

| Place | Numbers | Log | File | Flag |
|---|---|---|---|---|
| Finding 3 | 95 cut-offs; +0.882; -0.258; a = 0.2465, b = -0.564; 83.2%; 0.2488, 0.2448; -0.365, -0.834; +0.945 | F33.14, F33.22 | `E/delta_slope.txt` | file |
| Finding 3, after | Chekmachev's slope formula | F33.13, F33.56 | the helpers' reports | helper; not read by us |
| Item 2 | up to 0.03 cycles; 47 cut-offs | F33.20, F33.23 | Table 3; `E/limits.txt` | arith; recount |
| Item 3 | 0.41 to 0.75; 0.35 to 0.84 | as Finding 2(a) | as Finding 2(a) | recount |
| Item 3 | the curve is 0.27 off for the wave of 3; sizes move by up to 0.26 | F33.46 | `E/size_ahead_new.txt` | arith (0.71 - 0.44); recount (see Sizes, caution) |
| Item 4 | seven of 34 | as Pair waves | `E/phase_checks.txt`, `E/pair_phases_characters.txt` | recount |
| Item 5 | 0.87 in chi8m | F33.32 | `E/char_waves_chi8m.txt` | file |
| Item 6 (iii) | five windows; within 0.05; within 0.06; up to 0.37 | F33.35 | `E/which_cutoff_zeta_above.txt` | file. The log reports two of the five windows |
| Item 6 (iii) | wave of 5: 0.001 off (c = 2 to 5), 0.011 off (c = 5 to 8) | F33.35 | `E/which_cutoff_enter5.txt` | file. The log writes 0.007 for the first |
| Item 6, caution | 3.7% against 3.1%; 5.1% against 63.7% | F33.36 | `E/char_small_chi4_rhythm_check.txt` | file |
| Item 7 | 8.889, 7.111, 6.857; 6.1; 0.27 | | | arith (16 minus the frequency). The log has the pair 9 / 7 only |
| Item 8 | 2.49 at 1.25; 4.72 at 1.78; 4.18 at 1.94 | F33.15 | `E/small_cutoffs.txt` | file |
| Item 8 | 0.934, 0.930; 0.971, 0.979; 25 and 89 cut-offs | F33.39 | `E/formula3_zeta_small.txt` | file (`E/size_and_small.txt` has 0.935 for the first) |
| Item 8 | 64, 65, 33; median 7 | F33.40 | `E/no_primes.txt`, part (b) | file |
| Item 8 | zero crossings at c = 1.99, 2.99, 3.82, 6.02, 9.89 | F33.15, F33.54(b) | `E/zero_crossings.txt` | file (stored since F33.54) |
| Item 8 | smooth at five other crossings | F33.44 | `E/zero_crossings.txt` (the cut-offs 1.673, 2.421, 2.621, 3.256, 3.448) | log only for "smooth": the curvature at these cut-offs is not printed in a file |
| Item 9 (bends) | one matrix size; a second size in one window; nine whole numbers | F33.48, F33.53, F33.56 | `E/bends.json`, `E/char_bends.json`, `E/bends_size_check.txt` | recount (3 windows of zeta, 6 of chi4) |
| Item 10 (range) | c up to 12, and to 14 at one matrix size; d up to 9 | | scans above | file |

## Numbers that differ from the log, or from the draft of 10:14

| Place | Before | Now | Why |
|---|---|---|---|
| Section 6.1 (c), size of the wave of 2 on c = 10 to 12 | 0.78 | 0.75 | `E/size_ahead_new.txt` (21 points) replaces `E/size_ahead_old.txt` (17 points) |
| Section 5, pair waves | 15 of 29 within 0.065; 25 within 0.125; four far off | 16 of 34; 27; seven far off | recount over the stored files in place of the log entries (F33.54(a)) |
| Section 1, cut-offs of the one-size scan | not stated | 148 when rows 21, 25, 28 were read; 160 since | F33.54(c) |
| Table 2, row 32, S(6) | 7.2 (the log's registration) | 7.1 | recount from `E/bends.json` (7.13) |
| Section 5 and Limits, item 3: how far single sizes move between windows | about 0.1 to 0.2 (log) | up to 0.26 | recount from `E/size_ahead_new.txt` |
| Section 8, Finding 4(d): difference of the two matrix sizes at 5 and above | 72.7 (from the rounded values) | 72.6 | `E/bends_size_check.txt` prints 72.632 |
| Row 27 and Section 8, jump J | read as a feature of the curve (F33.48) | numbers of one matrix size, not a finding about the limit | F33.56, `E/bends_size_check.txt` |
