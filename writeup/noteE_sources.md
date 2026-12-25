# Sources of the numbers in `writeup/noteE_waves.tex`

State of the project log when this table was made: `FINDINGS.md` up to entry F33.79 (25 December 2026, 12:58). Four registered tests (Table 2, rows 31, 39, 40 and 41) and two close-ups (F33.73; the second matrix size of F33.77) were still running; no value of them was read for the note or for this table, and none of their raw files was opened. `E/bend_table.txt` was read in its state of 12:35 (38 windows, after F33.74 and before the batch of F33.75 existed), `E/two_parts.txt` in its state of 12:40. F33.78 (a reading, not a result) is not used in the note.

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
- More names: the log's S = |J| + |R| (F33.51, F33.72) is V in the note, because S is the fluctuating part of the zero count there. The "rms ratio" of `E/bend_table.txt` is s in the note; its q (measured B over the law's B) is u in the note, because q is the conductor. The fitted amplitude of a wave is H (R is the rise).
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
| Summary, Section 4 | 56 decided: 38 held (two of them, rows 29 and 30, by rules judged badly made), 6 failed, 9 between the thresholds (4 weak, 2 neither held nor failed, 3 partly), 3 without such a verdict (row 28: a choice between two size formulas; row 15: not judged; row 1: set aside); 8 pending (rows 31(1), 31(2), 31(3), 39(1), 39(2), 40(1), 40(2), 41) | rows of Table 2 | outcome files of the rows | recount |
| Summary | bends: steps of 1/64; 38 whole numbers in zeta and three characters; 0.17 to 0.49 below primes; composite numbers; the two close-ups (0.07; 0.38 to 0.40 down to 2/256) | F33.48 to F33.79 | see Section 8 below | file, recount; the second close-up: log only |
| 1, Certified | 1024, 576 to 896, 256 bits | F33.2, F33.11, F33.33 | `E/char_waves/*.json` (bits), `experiments/exp33z_char_small.py` | file |
| 1, infinite matrix | N_1 = 16.5, 32.0, 209.6, 332.8 (c = 4, 5, 10, 12); z = 2.4, 3.5, 4.7; 306 matrices; 47 cut-offs with two sizes | F33.2, F33.8, F33.21 | `E/limits.txt` | file; 306 and 47 are recounts |
| 1, infinite matrix | curve measured at c = 5 and 8 | F32.21 | note D, Section 10 | note D |
| 1, infinite matrix | second scan: 89 cut-offs, sizes 80, 120, 180 | F33.9, F33.15 | `E/small_cutoffs.txt` | file |
| 1, error | 1.1% to 3.9%; 0.02 to 0.04 in ln eps; 0.15% in rho | F33.8 | `E/limit_check.txt` | file (what was still left at c = 4, 6, 6.25, 7: 0.041, 0.025, 0.022, 0.025) |
| 1, error | 0.004 in eta_1 | F33.8 | | log only |
| 1, error | an outside check against published upper bounds at c = 4, 6.25, 9 is in note D, Section 10 | F33.8 | `E/limit_check.txt`; `writeup/noteD_factor_law.tex` (Section 10, "An outside check") | note D; the values are not repeated in this note |
| 1, infinite matrix | five or six matrices at six cut-offs | F33.5, F33.8 | `E/limits.txt` | recount (c = 4, 5, 6, 6.25, 7, 8) |
| 1, definitions taken from note D | F; eta_1 at the height t = c; level formula; N_1 about c^2 ln c (d^2 ln c for a character); common curve, measured at c = 5 and 8; arcsec law | F29 to F32 | `writeup/noteD_factor_law.tex` | note D |
| 1, characters | earlier computations for characters: Luekens, Section 9; Groskin; rStation 80, 81, 84, 91; none with a sign rule | F33.28, F33.56 | the helpers' reports; note D | helper (rStation 84 was read in part for note D) |
| 1, one size | rms 0.075 | F33.11 | `E/char_waves_chi3.txt` (first line) | file |
| 1, one size | correlation 0.989; peaks 1.51, 0.79, 2.64, 2.10 at one matrix size | F33.11 | | log only (the peaks for an infinite matrix are in `E/frequency_law.txt`) |
| 1, characters | 81 cut-offs, c = 12 to 108, N = 93 to 933 | F33.11 to F33.34 | `E/char_waves/*.json` | recount |
| 1, characters | small scans of chi4 and later of chi3, chi5, chi7: 97 cut-offs each (d = 1 to 4), sizes 120 and 180 | F33.33, F33.36, F33.38, F33.52 | `E/char_small/chi4.json`, `chi3.json`, `chi5.json`, `chi7.json`; `E/char_small_chi4_formulas.txt`, `E/char_small_chi3_formulas.txt`, `_chi5`, `_chi7` | file |
| 1, characters | the two sizes in the three later scans: correlations of row 26 within 0.005, phases of the wave of 2 within 0.003 | F33.52 | `E/char_small_chi3_formulas.txt`, `_chi5`, `_chi7` | recount. The log says that the two sizes agree to 0.003 in every number; for chi7 the correlations differ by 0.005 (0.871 / 0.876 and 0.896 / 0.901), the size by 0.01 and the share by one point |
| 1, measuring | resolution 0.17 and 0.2 | F33.23 | | arith (1 / length of the scan) |
| 1, registered | "within four minutes" in rows 4, 12, 16, 22, 24 | | commit times | git |
| 1, registered | rows 25, 28, 29: the runs were under way or done when the prediction was committed; not read | F33.37, F33.43, F33.44 | | log only |
| 1, registered | the times are commit times taken from the author's clock; the push is not recorded | | | git (a property of git; nobody else attests the times) |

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
| Finding 1 | about eleven points per cycle on the grid of sixteenths | | | arith (one cycle of the main wave is 1/1.5 = 0.667; times 16 = 10.7) |
| after (2) | kappa = 9, 3, 1; C = 7/8, 1/8, -1/8 | F29.7, F33.19 | note D, Appendix F.3 | note D |
| after (2) | r_0 is 0.04 to 0.08 cycles | F33.19 | | arith from the formula at the cut-offs of the tests |
| after (2) | r_0 is taken at the middle of the scan; zeta, n = 2: 0.095 at c = 4, 0.072 at c = 10 | F33.19 | `experiments/exp33o_phase_law.py` | arith by the writer from the formula (0.0953, 0.0723) |
| Finding 2(a) | 0.35 to 0.66 at d = 1 to 4 | F33.36 | `E/char_small_chi4_n3.txt`, `E/char_small_chi4_n5.txt`, `E/char_small_chi4_above_1_2.25.txt` | file (0.66, 0.54, 0.52, 0.47, 0.40, 0.40, 0.48; 0.35 is the size of n = 7 in the third file) |
| Finding 2(a) | 0.57, 0.65, 0.84 (wave of 2 in chi3, chi5, chi7 at d = 1 to 4, size 180) | F33.52 | `E/char_small_chi3_formulas.txt`, `_chi5`, `_chi7` | file |
| Finding 2(b) | 1.5: 50% (zeta), 73% (chi3), 0.0%, 1.7%, 1.4%, 1.3% | F33.7, F33.16, F33.18, F33.25, F33.32, F33.34 | `E/second_wave.txt` (zeta: 50.3% for an infinite matrix, 50.1% at one size), `E/char_waves_chi3.txt`, `_chi4`, `_chi8m`, `_chi8p`, `_chi12` | file |
| Finding 2(b) | 2.667: 34%, 35%, 19%; 0.2%, 0.6% | F33.16, F33.32, F33.34, F33.18, F33.25 | `E/char_waves_chi4.txt`, `_chi8m`, `_chi8p`, `_chi3`, `_chi12` | file |
| Finding 2(c) | the two fitted pairs with m = 4 do not follow the sign rule | F33.54(a) | `E/pair_phases_characters.txt` (5/4 and 7/4 in chi3: 0.466 and 0.427 cycles off) | file |
| Finding 2(d) | 0.61 to 0.88 | F33.22 to F33.34 | `E/wave_formula_outcome_*.txt`, `E/wave_formula_insample.txt` | recount (0.611 to 0.878) |
| Finding 2(d) | between about a third and three quarters of the variance | | | arith (0.61^2 = 0.37, 0.88^2 = 0.77) |
| Figure 1 | rms 0.33; +0.665; 0.41 against 0.53 | F33.10, F33.22 | `E/extrapolate.txt` | file |
| Figure 2 | ranges and frequencies | F33.7, F33.16, F33.18, F33.25 | `E/fig_wave_spectrum_characters.png`, `E/char_waves_*.txt` | file |
| History (iv) | K = 0.70; n up to 16; nu at least 0.4 | F33.19, F33.21 | `E/wave_formula_prediction_zeta.txt` | file |
| History (iv) | formula 1 has pairs with a common factor (4/2, 8/4, 16/8, 9/3, 8/2, 16/4, 16/2); its wave at 1.5 has 0.49 of (3), its wave of 3 has 0.58 | F33.21 | `experiments/exp33p_wave_formula.py` (no condition that n and m are coprime; K multiplies every term) | arith by the writer from the weights of the formula |
| History (v) | sizes at n = 4: 0.42 to 0.58 (weight n^(-1/2)); 0.85 to 1.17 (first-order weight) | F33.20, F33.26, F33.30, F33.31 | `E/phase_law_zeta_chi3_chi4.json`, `E/phase_law_chi7.json`, `E/phase_law_chi5.json` | file (larger values), arith (halved) |
| History (vi) | on 12 < c <= 14: formula 2 has 0.563, formula 1 0.838 | F33.46 | `E/all_integers_outcome_zeta12_14.txt`, `E/ahead_12_14.txt` | file. The first file prints "REGISTERED" for formula 2; formula 2 was never registered |
| History (vi) | 0.816 against 0.878; 0.096 against 0.075 (and chi3, chi4, chi7, chi12) | F33.30 | `E/all_integers_insample.txt` | file. The log says "formula 2 is NOT better"; by correlation it is worse in two families, better in two, equal in one |

## Section 4, Table 2

Registration times are commit times from `git log`; the hashes f9ff9cd, 3df431e, 9a22354, 46bf6e9, fe84bf1, 66700f6, a6e021d, 43a6fba, 441a890, dd3d3cb, 1eae6e6, 22332cb, af670d1, d17e59b, 4ea5901, eb3b669, 11e194a, 4150ede, 46e74a8 are from `git log` (flag git). The prediction files of rows 29, 30 and 31 are in those commits (`E/chirp_prediction.json` in 4ea5901, `E/char_bends_prediction_chi4.json` in eb3b669, `E/ahead_14_16_prediction.json` in 11e194a). Three times in the log text differ by one minute from the commits (06:45 / 06:44; 06:54 / 06:53; 07:11 / 07:12). Added for rows 34 to 41 and Section 8: a55be31 (11:33), 7222ba6 (11:39), 88525fe (11:40), cbd1040 (11:42), 7d0aa89 (11:44), 14b275b (12:04), ff4166b (12:06), ac6fad4 (12:36), 535ef9b (12:41), e3a75fe (12:51), cd79fb7 (12:58); outcome commits 92ca2e3 (12:05), 13380e8 (12:09), 14240ff (12:14), 6525357 (12:18).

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
| 22 | two of three random phases within 0.125 in about 1 case of 6 | | | arith (3 x 0.25^2 x 0.75 + 0.25^3 = 0.156) |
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
| 32 | m = 8 to 12; sizes 290, 390, 510, 650, 810; V = 218.9, 7.1, 131.8 at 5, 6, 7; factor 3; outcome V = 53.7, 71.8, 31.6, 106.8, 27.5; 3.4 and 3.9 times; 2.3 and 2.6 times | F33.51, F33.72 | `E/bends.json` (5, 6, 7), `E/bends2.txt` (J and R at 8 to 12) | the outcome values are the log's; from J and R as printed in `E/bends2.txt` the sums are 53.8, 71.8, 31.6, 106.9, 27.5 (the raw file was not opened). V(6) = 7.13 from the stored runs; the log has 7.2. The ratios: arith |
| 33 | m = 4, 5, 7, 8, 10, 11, 13, 14; size 200; +52.3, -58.6, +62.0, -60.9, +56.2, -49.2, +34.3, -29.7; 0.25; one third, two thirds; outcome u = 0.15, 0.37, 0.38, 0.20, 0.11, 0.41, 0.33, -0.04; a third of the smallest 0.108; u(10) = 0.113, over by 0.004; "failed" from 0.217 | F33.58, F33.67 | `E/char_bends_prediction_chi3.json`, `E/char_bends_chi3.txt`, `E/bend_table.txt` | arith (the eight law values recomputed from the file; they agree with the log); file (u to two digits); log only (0.113, 0.108, 0.004); arith (0.217 = two thirds of 0.325) |
| 34 | recipe's values 84.3, 75.2, 36.3, 130.4, 21.5; single waves 72 to 77; band 0.22 to 0.56; outcome 0.18, 0.27, 0.29, 0.25, 0.38 | F33.59, F33.72 | `E/bends2_prediction.txt`, `E/bends2_law.txt` (column "with pairs, a = 1.3") | file; git (a55be31) |
| 35 | recipe's B: +43.3, -49.6, +52.6, -50.7, +22.1, -41.6, +29.7, -10.3; t = 0.45, 0.49, 0.37 (mean 0.44; 0.22 to 0.87); t(10) = 0.29; t(14) = -0.11 | F33.61, F33.67 | `E/char_bends_pairs_chi3.txt` (the recipe's values are stored in `E/char_bends_pairs_prediction_chi3.txt`) | file (t); log (the recipe's eight values, not compared with the stored file by the writer); arith (mean, half, twice); git (7222ba6) |
| 36 | signs of chi5; B = +9.2, -1.5, -12.3, +1.0, +3.4, -11.4, -0.7, +10.5; five of five; 1.5, 1.0, 0.7 against 3.1; ratio 1.02 against 1.75 (recipe) and 1.08 (single waves); band 1.3 to 2.3 | F33.62, F33.68, F33.63 | `E/char_bends_pairs_chi5.txt`, `E/bend_table.txt` | file (B); arith (3.1 = a third of 9.2; 1.02 = (11.4 + 10.5) / (9.2 + 12.3); 1.08 and 1.75 follow from the ratios printed in the file to within rounding); log only (the rule); git (88525fe; cbd1040 for the note of 11:42) |
| 37 | bands 0.28 to 0.50, 0.12 to 0.28, 0.08 to 0.20, below 0.14; outcome 0.45, 0.28, 0.19, 0.11; 0.145 at 10, over by 0.005 | F33.66, F33.72 | `E/bends2_law.txt` (column "single waves only"), `E/bend_table.txt` | file (two digits); log only (0.145); git (14b275b) |
| 38 | windows and sizes; r = 0.56, 0.53, 0.32, 0.33; squares 0.54, higher powers 0.32; correlations 0.18, 0.16 below 8 and 9 in chi5; seen at 12:18 | F33.69, F33.74, F33.72 (protocol note) | `E/bend_table.txt` | log (r); arith check from the two-digit values of the file: 0.25 / 0.447 = 0.56, 0.24 / 0.456 = 0.53, 0.14 / 0.456 = 0.31 (log: 0.32), 0.12 / 0.36 = 0.33; file (correlations, signs); git (ff4166b). The raw files of these windows were not opened |
| 39 | windows; size 320; d = 5.3 to 7.3; bands 0.30 to 0.75, 0.18 to 0.55, 0.08 to 0.38; expected 0.25 to 0.5 and below 0.15 | F33.75 | | log only; git (ac6fad4); pending; no file of this batch was opened |
| 40 | the fit with a and b, split at 12; bands 0.38 to 0.62, 0.21 to 0.45, 0.08 to 0.32; b below 0.1 at 21 and 28 | F33.76 | `E/two_parts.txt` (the measure on windows already read) | log only (the rule); git (535ef9b); pending |
| 41 | four close-ups, size 200; G and g; 0.80 and 0.57; limits 0.72 and 0.65 | F33.79 | | log only; git (cd79fb7); pending. The four signs of chi: arith |
| The count | 56; 38; 6; 9 (4 weak, 2 neither, 3 partly); 1; 1; 1; two of the 38; eight not decided | rows 1 to 41 | | recount |
| How to read it | rows 32 to 38: ten statements, four held, one failed, five between; misses at 10 by 0.004 and 0.005; the recipe: partly, partly, failed | F33.67, F33.68, F33.72, F33.74 | files of those rows | recount; log only (the two misses with three digits) |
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
| Table 3, layout | phases and sizes side by side; zeta's sizes at n = 2 to 5 stand in the row of one matrix size, n = 6 in the row of the infinite matrix | F33.20, F33.30 | as the rows above | layout only; no number changed |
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
| Sizes | 0.31 (4 values), 0.77 (2 values), 0.26 to 0.81; 1.74; 0.105; one constant 0.147; 0.75 t / (t + 0.81): 0.102; 1 - 0.61 / sqrt(t): 0.112 | F33.37 | `E/size_trend.txt` | file |
| Sizes | the order d^(-1/2) and the fall n^(-2) are anticipated by Connes and Kastoris for their cross term | F33.28 | `writeup/lit_check_exp33.md` | helper; not read by us |
| Sizes | formula 3: higher by 0.001 to 0.051; up to 27% too large | F33.37 | `E/formula3_insample.txt` | arith (column "3, pairs*" minus column "form. 1"; rms ratio 1.27). With the first rule for pairs formula 3 is lower than formula 1 for zeta and chi12; the log reports the better rule only and says so |
| Sizes | formula 3 in its registered tests: 0.890; 0.936, 0.870, 0.901; formula 1 there: 0.838, 0.798, 0.782, 0.876; 0.76 against 0.79 | F33.46, F33.52 | files of rows 21, 25, 26, 28 | file |
| Sizes, caution | wave of 3: 0.44 against 0.71 from the curve, 0.68 on c = 10 to 12; wave of 4: 0.11 off; 3 to 7.5 swings; seven fitted frequencies; up to 0.26 from one window to the next | F33.46 | `E/size_ahead_new.txt` | file; arith: 0.71 = t / (t + 1.74) with t = 13 / 3; swings = 2 x (1.5, 2.667, 3.75). Recount over the five windows of the file: the waves of 2 to 5 move by 0.01 to 0.26 between neighbouring windows (largest: the wave of 4, 0.45 to 0.71; the wave of 3, 0.68 to 0.44). The log says "about 0.1 to 0.2" and "3 to 7 swings" |
| Sizes, wave of 6 | 0.2 to 0.5%; 0.05 to 0.23, 0.12 to 0.31, 0.10 to 0.46 | F33.30 | `E/all_integers_measure6_zeta_chi7_chi5.txt` | file |
| Pair waves | zeta 3/2, 5/3; chi4 5/3; chi3 5/2 with shares | F33.20, F33.23 | `E/phase_checks.txt`, `E/phase_law_zeta_chi3_chi4.txt` | file |
| Pair waves | chi12 7/5; chi7 3/2; chi5 3/2; chi8m 5/3; chi8p 7/5; 9/7, 13/7, 11/7, 4/3, 5/4, 7/4 with their distances and shares | F33.25, F33.26, F33.31, F33.32, F33.34, F33.54(a) | `E/pair_phases_characters.txt` | file (stored since F33.54) |
| Pair waves | strongest pair wave of each family and 5/3 in zeta: 0.002 to 0.057 cycles off; shares 4.5% to about 50% | same as the two rows above | same files | recount over nine values (0.002, 0.003, 0.014, 0.009, 0.026, 0.057, 0.036, 0.005, 0.032; shares 22%, 4.5%, 21%, 5.5%, about 50%, 24%, 13%, 9.6%, 15%) |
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
| Defect 4 | end wave: amplitude 0.44 against 0.53 (n = 2), 0.30 against 0.25 (n = 3), 0.25 against 0.16 (n = 4) | F33.42 | `T/tw1_integral_check.txt` | file (helper's script) |
| Defect 5 | 0.24 of a spacing | F33.6 | `E/which_primes.txt` (0.239) | file |
| Defect 5 | collected by reduced fraction, the formal weight is the printed one times the sum of mu(k) chi(k)^2 / k over the k prime to m | | | the referee's algebra, checked by the writer by hand |
| Defect 6 | 1.5 to 1.9 times | F29.7 | note D, Appendix F.3 | note D |
| Defect 6 | the predicted phases would move by about 0.02 to 0.07 cycles | F29.7 | note D, Appendix F.3 | arith (0.5 to 0.9 times r_0 = 0.04 to 0.08) |
| Defect 7 | the model's peak at 1.50 (72%) with the prime 2 alone, at 1.48 (61%) with the primes 3 to 100; c = 4 to 7.5 | F33.6 | `E/which_primes.txt` | file |
| 6.1, known | Remark 10.2(b), Lemma 5.7 | F33.28 | `writeup/lit_check_exp33.md` | helper; not read by us |
| 6.1 | K = 0.7041 | F33.28, F33.42 | `E/kappa_check.txt`, `T/tw4_norm_k.txt` | file |
| 6.1 | twelve scripts, two re-run, ten not | F33.42 | `T/` (tw1 to tw12) | file list |
| 6.1 (a) | 0.005 cycles | F33.42 | `writeup/phase3_waves.md`, 1.4; `T/tw1_integral_check.txt` | helper |
| 6.1 (b) | 0.87 (chi4), 0.94 (chi12) | | `writeup/phase3_waves.md`, 3.5 | helper; checked by the writer by hand to two digits |
| 6.1 (c) | formula (7) | F33.42 | `writeup/phase3_waves.md`, 3.3; `experiments/exp33zf_kappa_check.py` | helper; not checked line by line |
| 6.1 (c) | 0.55 to 0.74; measured / formula 0.96 to 1.21 | F33.42 | `E/kappa_check.txt`, Table 3 | arith. The log gives 0.69 and 0.71 as measured sizes of chi3 and chi4; the files give 0.68 and 0.70 |
| 6.1 (c) | 0.35 to 0.44 against 0.30 to 0.48 | F33.42 | `writeup/phase3_waves.md`, 3.5; `T/tw9_kappa_small.txt` | helper |
| 6.1 (c) | row 28: size 0.76; formula 0.575, band 0.47 to 0.67; curve 0.79 | F33.43, F33.46 | as row 28 | file |
| 6.1 (c) | from 0.525 to 0.575 over five windows, against 0.61 to 0.76 measured | F33.42, F33.43, F33.46 | `E/size_ahead_new.txt` (0.525, 0.546, 0.559, 0.568, 0.575 against 0.61, 0.62, 0.66, 0.75, 0.76) | file. The older file `E/size_ahead_old.txt` (17 points on c = 10 to 12) had 0.78 where the new one (21 points) has 0.75 |
| 6.1 (c) | wave of 5: 0.43, 0.49 against 0.26, 0.27 | F33.35, F33.42 | `writeup/phase3_waves.md`, 3.5; `E/which_cutoff_enter5.txt` | file for 0.26, 0.27 (the log and the report write 0.25) |
| 6.1 (c) | 9, 11, 13 in chi4: 0.55 against 0.40 to 0.48 | F33.36, F33.42 | `E/kappa_check.txt`, `E/char_small_chi4_above_1_2.25.txt` | file |
| 6.1 (d) | ten digits at c = 1.5 to 2; not positive at 2.125 | F33.40 | `E/no_primes.txt` | file |
| 6.1 (e) | 0.985 to 1.000 | F33.42 | `T/tw11_duality.txt` | file (helper's script, re-run by the coordinator) |
| 6.1 (f) | 13 times too small; about twice too strong | F33.42 | `writeup/phase3_waves.md`, 3.6 and 4.3 | helper |

## Section 8 (bends below whole-number cut-offs)

One matrix size per window. "Curvature" is the second difference of ln eps with the step 1/64, times 64^2. s is the "rms ratio" of `E/bend_table.txt`, u is its "q".

| Place | Numbers | Log | File | Flag |
|---|---|---|---|---|
| Opening | 38 whole numbers; 29 runs per window; summed law over n = 2 to 600 | F33.41 to F33.74 | `E/bend_table.txt`; `E/chirp_prediction.json`, `E/char_bends_prediction_chi4.json`, `E/char_bends_prediction_chi3.json` | recount (8 + 8 + 11 + 11 windows: 18 primes, 9 prime powers, 9 composite, 2 with chi = 0) |
| Opening | shape cos(4 pi sqrt(k(k - c)) / q + const); "chi(n) has the period q" | F33.71 has the form for zeta and puts the difference for a character into the phase constant | | the writer's own arithmetic (stationary phase in n); not in the log |
| Measures | s(k): 17 steps below k, straight line removed, with the correlation | F33.67, F33.72 | `E/bend_table.txt` (heading) | file |
| Measures | B for zeta: +1.4, +12.6, -29.6; law +2.2, -5.8, -80.6; "nine times" | F33.67 | `E/bend_table.txt` | file; arith (12.6 / 1.4) |
| Table 4 | all entries | F33.48, F33.53, F33.67, F33.68, F33.72, F33.74 | `E/bend_table.txt` | file. chi4 at 6 and 14 (chi = 0): the file prints "nan". u in brackets where d is above 5 |
| Table 4, caption | matrix sizes 200; 320 for chi3 at 16, 17, 19; zeta 240 and 290 to 810 | same | `E/bend_table.txt` | file |
| What is known | all statements | F33.56 | `writeup/lit_check_exp33_bends.md` | helper; not read by us |
| What is known | odd block negative 2 to 7 steps of 1/64 above 2, 3, 4, 5, 7 at matrix size 240 | F33.55, F33.65 | `E/without_p_5.txt`, `E/without_p_7.txt`, `_3`, `_4`, `_2` | file |
| Finding 4(a) | fourteen primes with d above 2: 0.17 to 0.49, mean 0.38; correlations 0.82 to 1.00; d = 1.40, 1.67, 1.75: 0.33, 0.32, 0.38 | F33.74 | `E/bend_table.txt` (rows and summary lines) | file; recount |
| Finding 4(a) | the sign of chi at every prime and prime power of the three characters | F33.68, F33.74 | `E/bend_table.txt` | recount (B against the column "sign" where d is below 5; chi3 at 16 and 19: B is -0.8 and -0.2 against the sign +1, correlation +0.99) |
| Finding 4(a) | chi4 before 5: from +3 to +7 against +7 to +42; 0.02, -0.89; chi3 before 4: 0.04, +0.57 | F33.53, F33.67 | `E/char_bends_chi4.txt`, `E/bend_table.txt` | file |
| Finding 4(b) | curvature below 0.9 in size at 6 and 14 in chi4 | F33.53 | `E/char_bends.json` | recount (largest 0.56 and 0.85) |
| Finding 4(c) | characters: six cases, s from 0.01 to 0.09, correlations of either sign; zeta: 0.10, 0.14, 0.11, correlations 0.76 to 0.87; primes of zeta 0.38, 0.38, 0.45 | F33.68, F33.72, F33.74 | `E/bend_table.txt` | file |
| Finding 4(c) | "passes these numbers smoothly" | F33.53, F33.67, F33.68 | `E/char_bends_chi4.txt`, `E/char_bends_chi3.txt` | file for chi4 and chi3; log only for chi5 (no per-step file) |
| Finding 4(c) | row 33 at 10: 0.11 of the law's bend, about 0.3 of that of a prime | F33.67 | `E/bend_table.txt` | arith (0.11 over the mean of 0.37, 0.38, 0.41, 0.33) |
| Finding 4(c) | the reading "ordinary waves" is withdrawn; a = 0.12 to 0.15 against 0.41 to 0.50; b = 0.03 to 0.10 against 0.27 to 0.31 | F33.72 (b), F33.76 | `E/two_parts.txt` | file |
| Finding 4(d) | six prime powers with d above 2: 0.11, 0.15, 0.12, 0.09, 0.19, 0.28; primes 0.26 to 0.49, and 0.17 | F33.74 | `E/bend_table.txt` | file; recount |
| Finding 4(d) | row 38: 0.32 to 0.56; 1/j gives 0.50, 0.50, 0.33, 0.25 against 0.56, 0.53, 0.32, 0.33 | F33.69, F33.74 | `E/bend_table.txt` | log; arith check (see row 38) |
| Finding 4(e) | chi4 below 13: sizes 200 and 280; law summed to n = 5000; 0.55 to 0.57 from 0.10 to 0.07; +19.4 against +87.2; 0.50, 0.41, 0.30, 0.22; 0.7 to 0.9 per step; 2 to 3% (6% at the far end) | F33.64, F33.70 | `E/zoom_chi4_13.txt` | file; arith (ratios and increments from the rounded values). The log has "2.5%, the same at every step" and "about 0.8 per step" |
| Finding 4(e) | "about 0.5 to 0.75" farther out, in the steps of 1/64 | F33.70 ("a bit more than half strength from about 0.2") | `E/char_bends_chi4.txt` | arith from rounded values; the ratio has no meaning near the sign change at about 0.11 below 13 |
| Finding 4(e) | the two expectations: one right, one wrong | F33.64, F33.70 | | log only; git (7d0aa89, 11:44) |
| Finding 4(e) | second close-up, chi3 below 11, size 200: 0.44; 0.38 to 0.40; 0.38; 0.32; the expectation was wrong; the two signs in the runs with step 1/64 | F33.77, F33.79 | `E/zoom_chi3_11.txt` exists and was not opened (the second size was running) | log only; git (e3a75fe, cd79fb7) |
| Finding 4(e) | "known: no jump of the slope, it tends to its value from the left"; the question of the curvature is left open | F33.56 | `writeup/lit_check_exp33_bends.md` | helper. The log (F33.70) says that the theorem requires a finite curvature; the note does not say so (see the last table) |
| Finding 4(f) | five windows: 9.6 / 101.8; 2.4 / 20.8 (5.9 in the last step); 8.5 / 51 (18.4 in the last step but one); 0.4 / 17.6; below 1.7; -79.6 / -15.3; +89.6 / +43.1; -42.3 / -33.9 | F33.56, F33.71 | `E/bends_size_check.txt` | file; recount |
| Finding 4(f) | zeta near 8 to 12: about 2.4 times N_1; near 5, 6, 7: 2.9 to 7.5 times | F33.51, F33.71 | `E/bends2.txt`, `E/limits.txt`, `E/limit_check.txt` | arith (size over N_1; N_1 = 32.0 at 5, 82.0 at 7, 159.7 at 9, 209.6 at 10, 332.8 at 12) |
| Figure 4 | factors 0.4 and 0.45; grey zone | F33.54(d), F33.56 | `E/fig_bends.png`, `experiments/exp33zo_fig_bends.py` | file (the factors are set in the script); the heading inside the picture is cut off in the note |
| No sum of single waves | "three and a half to four times too strong" | F33.48 | `E/bend_weights.txt` (0.37, 0.10, 0.39; 0.84, 0.22, 0.81; 0.50, 0.13, 0.45) | arith (ratios 3.5 to 3.9) |
| Remark | smooth entries except at prime powers with chi(p) not 0 | F33.49, F33.56 | | the writer's wording of the log's remark; not a proof |
| Ramanujan's sum | k = 5, 6, 7; m = 2, 3, 5, 6, 7, 10; 18 ratios within 0.010 | F33.49 | `E/ramanujan.txt`, part 1 | file; recount (largest distance 0.010, at m = 7, k = 7) |
| Ramanujan's sum | chi5 by hand: 2.06 and 1.21 against 2.02 and 1.23 | F33.63 | | log only |
| Hardy's identity | the identity; 0.38, 1.49, 0.21 | F33.49 | `E/ramanujan.txt`, part 2 | file. The reference is the referee's recollection (not verified; not in our files; not read). That the series converges only conditionally: the referee's remark |
| Recipe | weights times 1.3, denominators up to 30; fitted on 5, 6, 7; dropped; the note of 11:42 | F33.57, F33.63, F33.67, F33.68, F33.72 | `E/pair_weight_scan.txt`; rows 34, 35, 36 | file; log; git (cbd1040) |
| Pair sizes | denominator 2: 0.34 to 0.46 on the one-size scan of zeta and on its two halves | F33.49 | `E/pair_sizes.txt` | file; recount (whole scan 0.44, 0.46, 0.38; halves 0.34 to 0.44) |

## Sections 7 and 9

| Place | Numbers | Log | File | Flag |
|---|---|---|---|---|
| Finding 3 | 95 cut-offs; +0.882; -0.258; a = 0.2465, b = -0.564; 83.2%; 0.2488, 0.2448; -0.365, -0.834; +0.945 | F33.14, F33.22 | `E/delta_slope.txt` | file |
| Finding 3, after | Chekmachev's slope formula | F33.13, F33.56 | the helpers' reports | helper; not read by us |
| Item 2 | up to 0.03 cycles; 47 cut-offs | F33.20, F33.23 | Table 3; `E/limits.txt` | arith; recount |
| Item 3 | 0.41 to 0.75; 0.35 to 0.84 | as Finding 2(a) | as Finding 2(a) | recount |
| Item 3 | the curve is 0.27 off for the wave of 3; sizes move by up to 0.26; two other curves fit as well; too weak just below a prime for large n | F33.46, F33.37, F33.70 | `E/size_ahead_new.txt`, `E/size_trend.txt` | arith (0.71 - 0.44); recount; file; log only (the last statement: no stored file) |
| Item 4 | seven of 34 | as Pair waves | `E/phase_checks.txt`, `E/pair_phases_characters.txt` | recount |
| Item 4 | a recipe for the weights failed its registered tests | F33.67, F33.68, F33.72 | rows 34, 35, 36 | see those rows |
| Item 5 | 0.87 in chi8m | F33.32 | `E/char_waves_chi8m.txt` | file |
| Item 6 (iii) | five windows; within 0.05; within 0.06; up to 0.37 | F33.35 | `E/which_cutoff_zeta_above.txt` | file. The log reports two of the five windows |
| Item 6 (iii) | wave of 5: 0.001 off (c = 2 to 5), 0.011 off (c = 5 to 8) | F33.35 | `E/which_cutoff_enter5.txt` | file. The log writes 0.007 for the first |
| Item 6 (iii) | nine other sliding windows of width 3: 0.007 to 0.087 off | F33.35 | `E/which_cutoff_enter5.txt` | recount |
| Item 6, a stored result that speaks against | c = 1.25 to 1.97, 24 cut-offs: wave of 2 at 0.18 of the law's size, 0.172 cycles off; wave of 3 at 0.22, 0.181 off | F33.35 | `E/enter_test.txt` | file. The log set this window aside as too short |
| Item 6, caution | 3.7% against 3.1%; 5.1% against 63.7% | F33.36 | `E/char_small_chi4_rhythm_check.txt` | file |
| Item 7 | 8.889, 7.111, 6.857; 6.1; 0.27 | | | arith (16 minus the frequency). The log has the pair 9 / 7 only |
| Item 8 | 2.49 at 1.25; 4.72 at 1.78; 4.18 at 1.94 | F33.15 | `E/small_cutoffs.txt` | file |
| Item 8 | 0.934, 0.930; 0.971, 0.979; 25 and 89 cut-offs | F33.39 | `E/formula3_zeta_small.txt` | file (`E/size_and_small.txt` has 0.935 for the first) |
| Item 8 | 64, 65, 33; median 7 | F33.40 | `E/no_primes.txt`, part (b) | file |
| Item 8 | zero crossings at c = 1.99, 2.99, 3.82, 6.02, 9.89 | F33.15, F33.54(b) | `E/zero_crossings.txt` | file (stored since F33.54) |
| Item 8 | 52 crossings between c = 1.25 and 12, one every 0.2 to 0.3; matches within about 0.05 | F33.54(b) | `E/zero_crossings.txt` (60 crossings in the file, 52 in this range) | recount; arith |
| Item 8 | smooth at five other crossings | F33.44 | `E/zero_crossings.txt` (the cut-offs 1.673, 2.421, 2.621, 3.256, 3.448) | log only for "smooth": the curvature at these cut-offs is not printed in a file |
| Item 9 (bends) | one size per window; a second size in five windows, none near 8 to 12; 38 whole numbers, 9 composite with chi not 0, 6 prime powers with d above 2; 0.10 to 0.14 in zeta; two misses at 10 | F33.48 to F33.79 | `E/bend_table.txt`, `E/bends_size_check.txt`, rows 33 and 37 | recount |
| Item 10 (range) | c up to 12, and to 14 at one matrix size; d up to 9 | | scans above | file |

## Numbers that differ from the log, or from the draft of 10:14

| Place | Before | Now | Why |
|---|---|---|---|
| Section 6.1 (c), size of the wave of 2 on c = 10 to 12 | 0.78 | 0.75 | `E/size_ahead_new.txt` (21 points) replaces `E/size_ahead_old.txt` (17 points) |
| Section 5, pair waves | 15 of 29 within 0.065; 25 within 0.125; four far off | 16 of 34; 27; seven far off | recount over the stored files in place of the log entries (F33.54(a)) |
| Section 1, cut-offs of the one-size scan | not stated | 148 when rows 21, 25, 28 were read; 160 since | F33.54(c) |
| Table 2, row 32, V(6) (the log's S) | 7.2 (the log's registration) | 7.1 | recount from `E/bends.json` (7.13) |
| Section 5 and Limits, item 3: how far single sizes move between windows | about 0.1 to 0.2 (log) | up to 0.26 | recount from `E/size_ahead_new.txt` |
| Row 27 and Section 8, jump J | read as a feature of the curve (F33.48) | numbers of one matrix size, not a finding about the limit | F33.56, `E/bends_size_check.txt` |
| Table 2, row 32, V at 8 and 11 | 53.7 and 106.8 (log, F33.72) | kept | from J and R as printed in `E/bends2.txt` the sums are 53.8 and 106.9; the raw file was not opened |
| Table 2, row 38, r of 8 in chi5 | 0.32 (log, F33.74) | kept | 0.14 / 0.456 = 0.31 from the two-digit values of `E/bend_table.txt` |
| Table 4, zeta at 5, 6, 7 | 0.37, 0.10, 0.39 (`E/bend_weights.txt`, F33.48) | 0.38, 0.10, 0.38 | `E/bend_table.txt` (a second script); the first set is still behind the sentence on the sums of single waves |
| Finding 4(a), counts | ten primes, mean 0.37; two prime powers; seven composite numbers, -0.09 to +0.10 (the instruction for this revision) | fourteen primes, mean 0.38; six prime powers; nine composite numbers, 0.01 to 0.14 in size | `E/bend_table.txt` of 12:35, with zeta at 8 to 12 (F33.72) and the windows of F33.69 (F33.74) |
| Finding 4(c), zeta's rest of 0.10 to 0.14 | "the ordinary waves, not a bend" (F33.72 (b)) | "we do not know what makes this rest" | withdrawn in F33.76; `E/two_parts.txt` |
| Finding 4(c), chi5 | "passes 12, 14, 18 without any kink" (F33.68) | "for chi5 by the log" | no per-step file is stored |
| Finding 4(e), strength before the last 0.07 | "from about 0.2 to about 0.07 below the prime, a bit more than half strength" (F33.70) | 0.55 to 0.57 from 0.10 to 0.07; about 0.5 to 0.75 farther out | `E/zoom_chi4_13.txt` covers only the last 0.10 |
| Finding 4(e), the two matrix sizes | "2.5%, the same at every step" (F33.70) | 2 to 3% over the last 20 steps, 6% at the far end | rounded values of `E/zoom_chi4_13.txt` |
| Finding 4(e), Chekmachev's theorem | "a finite curvature is what the theorem requires; the summed law cannot hold there" (F33.70) | not stated; the note gives what the theorem says and leaves the question open | differentiability does not bound the curvature (to the right of a prime power the same paper has an unbounded one), and the second close-up (F33.79) follows the law down to 2/256 |
| Finding 4(f), zeta near 7 | "within 2 to 8, except the last two steps" (F33.71) | at most 8.5; 18.4 in the last step but one | `E/bends_size_check.txt` (8.5 at 3/64 below, 18.4 at 2/64, 2.2 at 1/64) |
| F33.72, protocol note | "the mod 4 windows near 9 and 11" were in the table at 12:18 | the note repeats the log (row 38) | the table of 12:17 also had chi5 near 8 and 9 |
| Section 8, shape of the bend for a character | not in the log | cos(4 pi sqrt(k(k - c)) / q + const) | the writer's own arithmetic |
| Limits, item 3: the size curve near a prime | F33.70 | "log entry F33.70; no stored file" | log only |

## Changes made after the last four registered tests ended (25 December 2026, 13:15 to 13:50)

These lines replace the older lines above where they speak about the same place. `E/` stands for `results/exp33/` as above.

| Place | Statement | Log | File | How checked |
|---|---|---|---|---|
| Summary; Section 4, "The count" | 64 statements decided: 44 held, 7 failed, 9 between, 4 without such a verdict; none pending | F33.80, F33.83, F33.84, F33.85 | Table 2 itself | recount: 56 before; row 41 failed; rows 31(1), 31(2), 39(1), 39(2), 40(1), 40(2) held; row 31(3) is a choice between two size formulas |
| Table 2, row 31 | 0.855, 0.824; size 0.65, phase 0.008; 0.45 to 0.86 on 20 windows of two units | F33.84 | `E/ahead_14_16.txt`, `E/size_windows.txt` | file |
| Table 2, row 39 | r = 0.545, 0.349, 0.402, 0.274; correlations +0.98 to +1.00; primes 0.42, 0.23, 0.39, 0.32; 21 and 28: 0.04, 0.03 | F33.83, F33.85 | `E/bend_table.txt`, `E/bend_table.json` | file; arith (prime power over the mean of the two primes of its character in the batch) |
| Table 2, row 40 | r_b = 0.505, 0.401, 0.344, 0.172; b = 0.018, 0.016 at 21 and 28 | F33.83, F33.85 | `E/two_parts.txt`, `E/two_parts.json` | file; arith |
| Table 2, row 41 | g = 0.67, 0.71 against 0.61, 0.63: failed | F33.80 | `E/zoom_chi4_11.txt`, `E/zoom_chi5_17.txt`, `E/zoom_chi3_13.txt`, `E/zoom_chi5_19.txt` | file |
| Section 6, Sizes; Section 7(c); Limits, item on sizes | the two size tests gave opposite verdicts; wave of 2: 0.45 to 0.86 on windows of two units, 0.62 to 0.80 (mean 0.67) on windows of four units, no clear rise; phase within 0.066 cycles on every window; formula 0.53 to 0.58 | F33.84 | `E/size_windows.txt`; `E/size_ahead_new.txt` for the formula | file. The check was made after the outcome of row 31 was read: exploration |
| Section 6, Sizes | formula 3 on 14 < c <= 15.5: 0.855; formula 1: 0.824 | F33.84 | `E/ahead_14_16.txt` | file |
| Section 8, opening | 48 whole numbers (4 to 32) | F33.85 | `E/bend_table.txt` | recount (46 windows with a non-zero sign, and 6 and 14 in chi4) |
| Table 4 | ten new rows (chi4 at 21, 23, 25, 27, 29; chi5 at 27, 28, 29, 31, 32), matrix size 320 | F33.83, F33.85 | `E/bend_table.txt` | file |
| Finding 4(a) | eighteen primes with d above 2: 0.17 to 0.49, mean 0.37; correlations 0.82 to 1.00 | F33.85 | `E/bend_table.json` | recount by a short program |
| Finding 4(c) | eight composite numbers in characters: 0.01 to 0.09 | F33.85 | `E/bend_table.json` | recount (0.035, 0.045, 0.067, 0.034, 0.092, 0.033, 0.006, 0.029) |
| Finding 4(d) | ten prime powers by s; by b: primes (16) 0.27 to 0.47, mean 0.37; prime powers (9) 0.06 to 0.17; composite numbers (10) -0.12 to +0.10, mean 0.02; ratios 0.58, 0.50; 0.36, 0.41, 0.40, 0.34; 0.27, 0.26; 0.17; eight of nine above 1/j, by up to 0.085; by s the same ratios are 0.20 to 0.69 | F33.76, F33.83, F33.85, corrected in F33.88 | `E/two_parts.json`, `E/bend_table.json` | recomputed at full precision by a short program and by an independent helper (0.585, 0.505, 0.357, 0.414, 0.401, 0.344, 0.275, 0.262, 0.172); reference: mean b of the primes of the same system and matrix-size batch with d of 2.5 or more (zeta: 5, 7, 11; mod 3 at size 200: 11, 13; at 320: 17, 19; mod 5 at 200: 13, 17, 19; mod 4 and mod 5 at 320: 23, 29 and 29, 31) |
| Section 7(c) | no-fit formula on windows of four units: 0.54 to 0.58 | F33.88 | `E/size_windows.txt` | file |
| All changed places | an independent check of the numbers against the files, 25 December 14:00 | F33.88 | none | helper's report, each point re-checked |
| Finding 4(e) | seven close-ups; matrix sizes; the failed test of the two signs | F33.70, F33.80, F33.81, F33.82 | `E/zoom_*.txt` | file |
| Layout | page margins 1.8 cm (before: 2 cm); 17 pages since row 42 and the matrix-size results were added | none | `writeup/noteE_waves.tex`, line 2 | build: 17 pages, no error, no undefined reference, no overfull box |
| Summary; "The count" (final) | 70 statements read: 49 held, 8 failed, 9 between, 4 without such a verdict | F33.89, F33.91, F33.93 | Table 2 itself | recount: 64 before (checked by an independent helper, F33.88); row 42 adds (A), (B1), (B2), (C), (D2) held and (D1) failed |
| Table 2, row 42 | (A) 0.456, 0.400; (B1) 0.456; (B2) 0.569; (C) 0.565, +24%; (D1) 0.173, 0.215, 0.226 and 0.280, 0.354, 0.413; (D2) 0.533, 0.377 | F33.89, F33.91, F33.93 | `E/size_check_batch_chi4.txt`, `E/size_check_batch_chi4_600.txt`, `E/bend_table.json`, `E/two_parts.json` | file; arith |
| Table 4, chi3 at 23 and 25 | 7.67, 0.34, +0.96, (-0.03); 8.33, 0.19, +0.93, (-1.13) | F33.91 | `E/bend_table.txt` | file |
| Section 8, counts | 50 windows; nineteen primes with d above 2 (mean 0.37); eleven prime powers by s; by b: 37 windows, primes (17) 0.27 to 0.47, prime powers (10) 0.06 to 0.17; third square 0.46; eight of ten above 1/j | F33.91 | `E/bend_table.json`, `E/two_parts.json` | recount by a short program |
| Finding 4(f), larger d | b from size 320 to 450: 0.407 to 0.453, 0.173 to 0.215, 0.138 to 0.152, 0.280 to 0.354; s: 0.42 to 0.47, 0.18 to 0.23, 0.11 to 0.15, 0.23 to 0.32; size 600: 0.226 and 0.413; 0.53 and 0.38 at 450 (0.50 and 0.40 at 320); "10 to 47%" (smallest and largest growth: 27 from 320 to 450, 29 from 320 to 600) | F33.89, F33.91, F33.93 | `E/size_check_batch_chi4.txt`, `E/size_check_batch_chi4_600.txt` | file; arith. N_1 "taken at d": 90 at d = 7.25 and 60 at d = 6.25, from `n1` in `experiments/exp33_runs.py` |
| Final state (25 December, 16:45) | 72 statements read: 50 held, 9 failed, 9 between, 4 without such a verdict; row 42 (E1) 0.512 and 0.436, (E2) 0.407, 0.453, 0.469 and 0.138, 0.152, 0.193 | F33.95 | `E/size_check_batch_chi4.txt`, `E/size_check_batch_chi4_600.txt` | file; recount: 70 before, (E1) held, (E2) failed |
| Finding 4(f), three sizes | b at 320, 450, 600 for 23, 25, 27, 29; s at 600: 0.49, 0.26, 0.20, 0.40; last steps 3.5%, 5%, 26%, 17%; growth from 320 to 600: 15 to 47%; ratios 0.50, 0.53, 0.51 and 0.40, 0.38, 0.44; 0.226 / 0.469 = 0.48 | F33.93, F33.95 | `E/size_check_batch_chi4.txt`, `E/size_check_batch_chi4_600.txt` | file; arith. At size 600 only the 20 cut-offs up to one step above the whole number were run; the measures use those up to the whole number |

## Added after the second read of row 31 (25 December 2026, 17:30)

| Where in the note | Number | Source |
|---|---|---|
| Row 31, second read; Sizes paragraph | 0.805 (formula 3), 0.792 (formula 1) on the 32 new cut-offs 14.0625 to 16 | `results/exp33/ahead_14_16_read_at_16.txt`; log entry F33.96 |
| Row 31, second read; Sizes paragraph; Section on the no-fit formula is NOT changed | size of the wave of 2 on c = 14 to 16: 0.78 | same file |
| Abstract, Section 2, Finding 1, Limits (Range) | "up to c = 16 at one matrix size" (was 15.5); 32 more cut-offs | `results/exp33/runs/c14p*.json`, `c15*.json`, `c16_N1630.json` |
| Not changed on purpose | the windows of two and four units (0.45 to 0.86; 0.62 to 0.80, mean 0.67) still end at 15.5 | `results/exp33/size_windows.txt` |
| The count | stays 72: the second read of the same rules is not counted again | F33.96 |
