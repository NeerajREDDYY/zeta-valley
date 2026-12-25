# Sources of the numbers in `writeup/noteE_waves.tex`

State of the project log when this table was made: `FINDINGS.md` up to entry F33.45 (25 December 2026, 10:14).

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
- The phases, sizes and shares of one family are always in the same pair of files (`E/char_waves_<name>.txt` for shares and peaks, `E/phase_law_<name>.txt` and `.json` for phases and sizes). Names: chi3, chi4, chi7, chi8m (odd mod 8), chi5, chi8p (even mod 8), chi12.

## Summary, status box, Section 1

| Place | Numbers | Log | File | Flag |
|---|---|---|---|---|
| Summary | 113 cut-offs, c = 4 to 12 | F33.2, F33.8, F33.21 | `E/limits.txt` | file |
| Summary | seven characters, d = 4 to 9; one also d = 1 to 4 | F33.11 to F33.34, F33.33 | `E/char_waves/*.json`, `E/char_small/chi4.json` | file |
| Summary | root mean square of the waves 0.04 to 0.11 | F33.11 to F33.34 | `E/char_waves_*.txt` (0.039 to 0.112) | recount |
| Summary, Section 5 | 33 phases; 25 within 0.065; 29 within 0.125 | F33.20, F33.25, F33.26, F33.30 to F33.34 | `E/phase_law_*.json`, `E/phase_checks.txt`, `E/all_integers_measure6_zeta_chi7_chi5.txt` | recount (Table 3) |
| Summary, Finding 2(a) | sizes 0.59 to 0.75 (main waves); 0.41 to 0.73 (20 weaker); 0.16 to 0.44 (5 tiny, below 0.2% share) | same | same files | recount; n = 4 and n = 9 are the JSON `size_ratio` divided by 2, because the JSON uses the first-order weight |
| Summary | size formula within about 20% | F33.42 | `E/kappa_check.txt` and Table 3 | arith (measured / formula 0.96 to 1.21) |
| Summary, Section 4 | 38 decided: 27 held, 5 failed, 4 weak, 1 not judged, 1 set aside; 8 pending | rows of Table 2 | outcome files of the rows | recount |
| 1, Certified | 1024, 576 to 896, 256 bits | F33.2, F33.11, F33.33 | `E/char_waves/*.json` (bits), `experiments/exp33z_char_small.py` | file |
| 1, infinite matrix | N_1 = 16.5 (c = 4), 332.8 (c = 12); z = 2.4, 3.5, 4.7; 306 matrices; 47 cut-offs with two sizes | F33.2, F33.8, F33.21 | `E/limits.txt` | file; 306 and 47 are recounts |
| 1, infinite matrix | curve measured at c = 5 and 8 | F32.21 | note D, Section 10 | note D |
| 1, infinite matrix | second scan: 89 cut-offs, sizes 80, 120, 180 | F33.9, F33.15 | `E/small_cutoffs.txt` | file |
| 1, error | 1.1% to 3.9%; 0.01 to 0.04 in ln eps; 0.15% in rho | F33.8 | `E/limit_check.txt` | file |
| 1, error | 0.004 in eta_1 | F33.8 | | log only |
| 1, one size | rms 0.075 | F33.11 | `E/char_waves_chi3.txt` (first line) | file |
| 1, one size | correlation 0.989; peaks 1.51, 0.79, 2.64, 2.10 at one matrix size | F33.11 | | log only (the peaks for an infinite matrix are in `E/frequency_law.txt`) |
| 1, characters | 81 cut-offs, c = 12 to 108, N = 93 to 933 | F33.11 to F33.34 | `E/char_waves/*.json` | recount |
| 1, characters | small scan: 97 cut-offs, c = 4 to 16, sizes 120 and 180 | F33.33, F33.36 | `E/char_small/chi4.json`, `E/char_small_chi4_formulas.txt` | file |
| 1, measuring | resolution 0.17 and 0.2 | F33.23 | | arith (1 / length of the scan) |
| 1, registered | "within four minutes" in rows 4, 12, 16, 22, 24 | | commit times | git |

## Section 2 (earlier work)

| Place | Numbers | Log | File | Flag |
|---|---|---|---|---|
| Table 1, all rows | all quotations, lemma and remark numbers, dates, the eleven values of ACL, 22%, 42%, 48 sign changes, (2, 2.27) | F33.13, F33.28 | `writeup/lit_check_exp33.md` | helper; not read by us |
| What was not found | 80 to 85%; about 35 of some 300 records | F33.28 | `writeup/lit_check_exp33.md` | helper |

## Section 3 (the law)

| Place | Numbers | Log | File | Flag |
|---|---|---|---|---|
| Finding 1 | rho from 5.94 to 9.59; eta_1 from 0.28 to 1.08 | F33.2, F33.22 | `E/limits.txt` | recount (minimum and maximum over the 113 rows). F33.2 and F33.3 write 5.95 for the minimum; the file has 5.9447 |
| after (2) | kappa = 9, 3, 1; C = 7/8, 1/8, -1/8 | F29.7, F33.19 | note D, Appendix F.3 | note D |
| after (2) | r_0 is 0.04 to 0.08 cycles | F33.19 | | arith from the formula at the cut-offs of the tests |
| Finding 2(a) | 0.35 to 0.66 at d = 1 to 4 | F33.36 | `E/char_small_chi4_n3.txt`, `E/char_small_chi4_n5.txt`, `E/char_small_chi4_above_1_2.25.txt` | file (0.66, 0.54, 0.52, 0.47, 0.40, 0.40, 0.48; 0.35 is the log's lower end) |
| Finding 2(b) | 1.5: 50% (zeta), 73% (chi3), 0.0%, 1.7%, 1.4%, 1.3% | F33.7, F33.16, F33.18, F33.25, F33.32, F33.34 | `E/frequency_law.txt`, `E/char_waves_chi3.txt`, `_chi4`, `_chi8m`, `_chi8p`, `_chi12` | file |
| Finding 2(b) | 2.667: 34%, 35%, 19%; 0.2%, 0.6% | F33.16, F33.32, F33.34, F33.18, F33.25 | `E/char_waves_chi4.txt`, `_chi8m`, `_chi8p`, `_chi3`, `_chi12` | file |
| Finding 2(d) | 0.61 to 0.88 | F33.22 to F33.34 | `E/wave_formula_outcome_*.txt`, `E/wave_formula_insample.txt` | recount (0.611 to 0.878) |
| Figure 1 | rms 0.33; +0.665; 0.41 against 0.53 | F33.10, F33.22 | `E/extrapolate.txt` | file |
| Figure 2 | ranges and frequencies | F33.7, F33.16, F33.18, F33.25 | `E/fig_wave_spectrum_characters.png`, `E/char_waves_*.txt` | file |
| History (iv) | K = 0.70; n up to 16; nu at least 0.4 | F33.19, F33.21 | `E/wave_formula_prediction_zeta.txt` | file |
| History (v) | sizes at n = 4: 0.42 to 0.58 (weight n^(-1/2)); 0.85 to 1.17 (first-order weight) | F33.20, F33.26, F33.30, F33.31 | `E/phase_law_zeta_chi3_chi4.json`, `E/phase_law_chi7.json`, `E/phase_law_chi5.json` | file (larger values), arith (halved) |
| History (vi) | 0.816 against 0.878; 0.096 against 0.075 (and chi3, chi4, chi7, chi12) | F33.30 | `E/all_integers_insample.txt` | file. The log says "formula 2 is NOT better"; by correlation it is worse in two families, better in two, equal in one |

## Section 4, Table 2

Registration times are commit times from `git log`; the hashes f9ff9cd, 3df431e, 9a22354, 46bf6e9, fe84bf1, 66700f6, a6e021d, 43a6fba, 441a890, dd3d3cb, 1eae6e6, 22332cb, af670d1, d17e59b, 4ea5901, eb3b669 are from `git log` (flag git). Three times in the log text differ by one minute from the commits (06:45 / 06:44; 06:54 / 06:53; 07:11 / 07:12).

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
| 21 | 0.7, 0.4; c = 4 to 14 | F33.27 | `E/ahead_12_14_prediction.json`; outcome pending (`E/ahead_12_14.txt`) | file |
| 22 | 5.8333; 0.174, 0.286, 0.980; 0.125, 0.3 to 1.2, 0.25; 0.141 (0.033), 0.43; 0.930 (0.050), 0.51; 0.135 (0.150), 0.65 | F33.29, F33.30 | `E/all_integers_prediction6.json`, `E/all_integers_measure6_zeta_chi7_chi5.txt` | file |
| 23 | 0.335, 0.0917; 0.784, 0.0311; 0.125, 0.3, 0.15; 74%; 0.349 (0.015), 0.66; 0.769 (0.015), 0.54; 0.347, 0.763 | F33.33, F33.36 | `E/char_small_prediction_chi4_n3.json`, `_n5.json`, `E/char_small_chi4_n3.txt`, `E/char_small_chi4_n5.txt` | file |
| 24 | 0.743, 0.236, 0.731; 0.742 (0.001), 0.344 (0.109), 0.748 (0.017); 0.40, 0.40, 0.48; 0.006, 0.006, 0.049; 41 cut-offs | F33.35, F33.36 | `E/char_small_prediction_chi4_above.txt`, `E/char_small_chi4_above_1_2.25.txt` | file; "1 case in 16" is the log's (it assumes independent, uniform phases) |
| 25 | 0.7, 0.4 | F33.37 | outcome pending | log only (the rule) |
| 26 | 0.389, 0.500, 0.906; 0.06, 0.125; 0.7, 0.4 | F33.38 | outcome pending | log only (no prediction file) |
| 27 | step 1/64, size 240; one third, two thirds | F33.41 | outcome pending (`E/bends.json`) | log only (the rule) |
| 28 | 0.574; 0.79; 0.47 to 0.67; 0.69 to 0.89 | F33.43 | `E/kappa_check.txt` and `T/tw12_size_vs_cutoff.txt` (0.574 to 0.575); outcome pending | file; 0.79 = 6.5 / (6.5 + 1.74), arith |
| 29 | n = 2 to 600; 0.7, 0.4 | F33.44 | `E/chirp_prediction.json`; outcome pending | file (prediction), log only (the rule) |
| 30 | +24.7, +0.4, -30.2, +35.4, +0.4, -33.5; size 200; 1 in 16 | F33.45 | `E/char_bends_prediction_chi4.json`; outcome pending | arith (the six values recomputed from the file by the rule of the log; they agree with the log) |
| The count | 38; 27; 5; 4; 1; 1 | rows 1 to 24 | | recount |
| How to read it | 0.3 points; 0.2 points; a third of the limit; factor two; 73%; 0.04 | rows 8, 13, 11, 5, 8, 12 to 20 | files of those rows | arith |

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
| Sizes, wave of 6 | 0.2 to 0.5%; 0.05 to 0.23, 0.12 to 0.31, 0.10 to 0.46 | F33.30 | `E/all_integers_measure6_zeta_chi7_chi5.txt` | file |
| Pair waves | zeta 3/2, 5/3; chi4 5/3; chi3 5/2 with shares | F33.20, F33.23 | `E/phase_checks.txt`, `E/phase_law_zeta_chi3_chi4.txt` | file |
| Pair waves | chi12 7/5; chi7 3/2; chi5 3/2; chi8m 5/3; chi8p 7/5; the sixteen others; 9/7, 13/7, 4/3 | F33.25, F33.26, F33.31, F33.32, F33.34 | | log only (script `experiments/exp33u_pair_phase.py` has no stored output) |
| Pair waves | 15 of 29 within 0.065; 25 within 0.125 | same | | recount over the log entries and the files above |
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
| 6.1 (c) | 0.53, 0.55, 0.56, 0.57 against 0.61, 0.62, 0.66, 0.78 | F33.42, F33.43 | `E/size_ahead_old.txt` | file |
| 6.1 (c) | wave of 5: 0.43, 0.49 against 0.26, 0.27 | F33.35, F33.42 | `writeup/phase3_waves.md`, 3.5; `E/which_cutoff_enter5.txt` | file for 0.26, 0.27 (the log and the report write 0.25) |
| 6.1 (c) | 9, 11, 13 in chi4: 0.55 against 0.40 to 0.48 | F33.36, F33.42 | `E/kappa_check.txt`, `E/char_small_chi4_above_1_2.25.txt` | file |
| 6.1 (d) | ten digits at c = 1.5 to 2; not positive at 2.125 | F33.40 | `E/no_primes.txt` | file |
| 6.1 (e) | 0.985 to 1.000 | F33.42 | `T/tw11_duality.txt` | file (helper's script, re-run by the coordinator) |
| 6.1 (f) | 13 times too small; about twice too strong | F33.42 | `writeup/phase3_waves.md`, 3.6 and 4.3 | helper |

## Sections 7 and 8

| Place | Numbers | Log | File | Flag |
|---|---|---|---|---|
| Finding 3 | 95 cut-offs; +0.882; -0.258; a = 0.2465, b = -0.564; 83.2%; 0.2488, 0.2448; -0.365, -0.834; +0.945 | F33.14, F33.22 | `E/delta_slope.txt` | file |
| Item 2 | up to 0.03 cycles; 47 cut-offs | F33.20, F33.23 | Table 3; `E/limits.txt` | arith; recount |
| Item 3 | 0.41 to 0.75; 0.35 to 0.66 | as Finding 2(a) | as Finding 2(a) | recount |
| Item 4 | four of 29 | as Pair waves | | recount |
| Item 5 | 0.87 in chi8m | F33.32 | `E/char_waves_chi8m.txt` | file |
| Item 6 (iii) | five windows; within 0.05; within 0.06; up to 0.37 | F33.35 | `E/which_cutoff_zeta_above.txt` | file. The log reports two of the five windows |
| Item 6 (iii) | wave of 5: 0.001 off (c = 2 to 5), 0.011 off (c = 5 to 8) | F33.35 | `E/which_cutoff_enter5.txt` | file. The log writes 0.007 for the first |
| Item 6, caution | 3.7% against 3.1%; 5.1% against 63.7% | F33.36 | `E/char_small_chi4_rhythm_check.txt` | file |
| Item 7 | 8.889, 7.111, 6.857; 6.1; 0.27 | | | arith (16 minus the frequency). The log has the pair 9 / 7 only |
| Item 8 | 2.49 at 1.25; 4.72 at 1.78; 4.18 at 1.94 | F33.15 | `E/small_cutoffs.txt` | file |
| Item 8 | 0.934, 0.930; 0.971, 0.979; 25 and 89 cut-offs | F33.39 | `E/formula3_zeta_small.txt` | file (`E/size_and_small.txt` has 0.935 for the first) |
| Item 8 | 64, 65, 33; median 7 | F33.40 | `E/no_primes.txt`, part (b) | file |
| Item 8 | 0.91 to 0.96; 0.98 to 1.00; 0.18 to 0.34; 0.96 to 0.97; 0.26, 0.48 | F33.44 | `E/chirp_stored.txt`, `E/chirp_primes_vs_all.txt` | file |
| Item 8 | zero crossings at c = 1.99, 2.99, 3.82, 6.02, 9.89 | F33.15 | | log only |
| Item 9 | c up to 12; d up to 9 | | scans above | file |
