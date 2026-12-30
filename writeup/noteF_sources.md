# Sources of the numbers in `writeup/noteF_bends.tex`

State of the project log when this table was made: `FINDINGS.md` up to entry F34.18 (31 December 2026, 02:56). Every registered test of experiment 34 (F34.1 to F34.17) has its outcome in the log, and no place of the note is marked pending. The outcomes for the function at modulus 13 (F34.11, and the second batch F34.16), for the size check (F34.12), for the function at modulus 11 (F34.14) and for the third batch (F34.18) were taken from the log entries and checked against `results/exp34/fam13_2_tinf_outcome.txt` and `.json`, `results/exp34/fam13_batch2_outcome.txt` and `.json`, `results/exp34/size_check_outcome.txt`, `results/exp34/fam11_1_tinf_outcome.txt` and `results/exp34/fam_batch3_outcome.txt` and `.json`. The raw window files of these runs (`fam13_2_tinf_k*.json`, `fam11_1_tinf_k*.json`, `fam13_2_t1_2_k*.json`, `fam11_1_t1_2_k*.json`, `char_bends_dh_k*_N450.json`) were not opened; they were only counted by name. F34.15 holds corrections to the log that came from this table; see the end of the section "Where the log and the files disagree".

How to read the table.

- "Log" is the entry of `FINDINGS.md`. "File" is the stored result. `X/` stands for `results/exp34/`. All paths are relative to the project root.
- Flags in the last column:
  - **file**: the number is printed in the named file (rounded in the note).
  - **recount**: a count, a minimum, a maximum or a mean that the writer of the note took over the rows of the named file(s), with a few lines of Python that only read the stored JSON.
  - **arith**: small arithmetic by the writer from numbers of the named file(s) or of the log.
  - **log only**: the number is in the log entry; no stored result file with it was found.
  - **git**: commit hash and time, read from the text files in which git keeps its own log (`.git/logs/HEAD` and the one of the remote branch); they were read as plain text, and no git command was run.
  - **note E**: taken from `writeup/noteE_waves.tex`.
  - **helper**: from the literature report `writeup/lit_check_exp34.md` of an AI assistant, not from a result file of the project and not from a source read by the writer.
- Where the log and a file disagree, the note uses the file. All such places are listed in the section "Where the log and the files disagree".
- Names. The log calls the two fitted parts a and b and their ratio r; the note calls them p_1, p_2 and r_fit, because a and b are the coefficients of f and of ln f there. The log's B_f(k) is b(k) in the note; the log's "ideas" are "readings"; the log's "second measure" is the projection P with the ratio r_P. In `X/blaw_*.txt` the column `P_a` is the note's P, `P_b0` is the note's P_b, `cos_a` and `cos_b1` are the cosines with the summed law and with the b-law, `|D_b1|/|D_law|` is the size of the b-law over the size of the law, and "chirp share" is the share of the chirp of k.
- Nothing in this file is a new result. No experiment script was run for the note.

## Summary and Section 1 (setting and method)

| Place | Numbers | Log | File | Flag |
|---|---|---|---|---|
| Summary, Section 2 | note E: bend over the last 0.2 below k; full below a prime, about 1/j below p^j, hardly any below a composite number | F33.78, F34 (head) | `writeup/noteE_waves.tex` (Summary, Section 8) | note E |
| Summary, Table 2 | Davenport-Heilbronn function: 15 windows; 2 of 4 registered statements held, 2 failed | F34.3 | `X/outcome.txt` | file; the four verdicts were worked out again by the writer from the printed ratios |
| Summary, Finding 1(d) | projection: within 0.3 of b/a in 7 of 9 windows; correlation +0.975; "kind" 3, "all" 2 | F34.3 | `X/outcome.txt` (last line), `X/outcome_second_measure.json` | file |
| Summary, Finding 2 | family at modulus 7: 38 windows; 18 of 19; correlation +0.995; slope 0.93; 4 more held, 1 partly; by the fitted measure 3 of 6 failed | F34.9 | `X/dial_outcome.txt` (lines "members with t > 0 (19)": 18, +0.995, 0.926), `X/dial_outcome.json` | file; 38 = 4 x 10 - 2 windows left out; verdicts worked out again by the writer |
| Summary, Table 1 (row 3) | even function at modulus 13, first batch: 10 windows; two statements held, one partly, one failed; b/a = 3.08 and ratio 2.27 below 33; -0.13 against -0.52 below 42 (a quarter) | F34.11 | `X/fam13_2_tinf_outcome.txt`, `X/fam13_2_tinf_outcome.json`, `X/fam13_2_tinf_prediction.txt` | file; 0.134 / 0.520 = 0.26 (arith) |
| Summary, Table 1 (row 5) | second batch at modulus 13: 9 windows; all five statements held; ratio 3.13 below 46, where b/a = 3.08 | F34.16 | `X/fam13_batch2_outcome.txt`, `.json` (r_P = 3.1306) | file |
| Summary, Table 1 (row 6) | third batch: four windows where a reversed bend is predicted, three functions (two new); reversed in all four; both statements on the size failed; size 0.18 to 1.20 of the predicted one | F34.18 | `X/fam_batch3_outcome.txt`, `.json` (r_P over "log": 0.515, 1.196, 1.200, 0.183) | file |
| Summary, Table 1 (row 3) | odd function at modulus 11: 7 windows; the one registered statement held, 4 of 4 | F34.14 | `X/fam11_1_tinf_outcome.txt` | file |
| Summary, Table 1 (row 4) | five windows of the Davenport-Heilbronn function again at matrix size 450: all three statements held; the projection changed by at most 0.029 | F34.12 | `X/size_check_outcome.txt` | file |
| Summary, "What we take" | r_P within 0.3 of b/a in 40 of the 48 windows of functions without an Euler product (reference numbers and the two windows set aside left out); correlation +0.968; the eight misses | F34.18 ("40 of 48") | `X/fig_log_rule_points.json` (9 + 19 + 20 points; field `correlation_without_product`: 0.9676) | recount from the point file: misses DH 9 and 18; t = 1/2 at 18 on the dial; modulus 13 at 33, 35, 42 (t = inf) and 36 (t = 1/2); modulus 11 at 26 (t = inf) |
| Summary | of the 26 registered statements 19 held, 2 held in part, 5 failed by the letter | F34.18 | Table 1 | recount, see the row "Table 1, caption" |
| Summary, Section 8 item 3 | the term with a(k) failed as a prediction for single windows | F34.18 (H3) | `X/fam_batch3_outcome.txt` (0 of 4 within 0.25) | file |
| Summary, Section 6 | pooled over 94 windows: 0.39 (b + 0.11 a) | F34.10 | `X/blaw_split.txt` (row "all 17 steps": 0.392, +0.108) | file |
| Summary, Section 7 | closest item: Ikonen, 28 December 2026, slope falls just below 2, 3, 4, 5 | F34.5 | `writeup/lit_check_exp34.md` | helper |
| 1, Certified | 256 bits; lowest state simple and even at every cut-off; 95 runs of a window, six of them second runs at matrix size 450; 1805 cut-offs | F34.3, F34.9 | `X/outcome.txt` (column "simple"), `X/dial_outcome.txt`; `experiments/exp34_dh_bends.py`, `exp34b_dial.py` | file; 722 = 38 x 19 lowest states of the dial (arith); the 15 x 19 of the Davenport-Heilbronn function are stated in the log. The 95 runs are a count of the window files in `X/` by name (the Davenport-Heilbronn function 5 + 10 and 5 at size 450; the dial 38; modulus 13, t = inf: 19 and 1 at size 450; modulus 11, t = inf: 8; t = 1/2: 5 and 4); 1805 = 95 x 19 (arith; 19 cut-offs per window by the log and the scripts). "Simple and even" for the runs of F34.11 to F34.18 is the statement printed in each outcome file. Two more files hold one cut-off each at matrix size 120 (F34.17) and are not counted |
| 1, windows | 19 cut-offs c = k - j/64, j = 0..18; step 1/64; 17 steps | F34.1 | `experiments/exp34_dh_bends.py`, `experiments/exp33zy_two_parts.py` | file (scripts) |
| 1, summed law | sum over n = 2..600; the formulas of A and of the phase; beta = 9, 3, 1 | F33.76, F34.1 | `experiments/exp33zy_two_parts.py` (function `part`; its constant C is beta/8 - 1/4, that is 7/8, 1/8, -1/8) | file (script); the form with beta is the writer's rewriting of the script's formula |
| 1, summed law | sizes of single waves 0.59 to 0.75 of the size formula (strongest wave of each family, d = 4 to 9) | F33.20 to F33.34 | `writeup/noteE_waves.tex`, Finding 2 | note E |
| 1, measures | fit on the laws of n = 2..12 and n = 13..600, straight line removed; rule for d below 2.5 (s times the sign of the correlation) | F34.1 | `experiments/exp33zy_two_parts.py`, `experiments/exp34_dh_bends.py`; header lines of `X/outcome.txt` | file |
| 1, measures | P = sum(D_meas D_law) / sum(D_law^2) on the 17 steps, nothing fitted, no line removed; r_P = P over the mean P of the reference numbers of the same matrix size | F34.2a | `X/outcome.txt` (text above the second table), `experiments/exp34_dh_bends.py` | file |
| 2 | note E: 50 windows; 0.17 to 0.49 below primes; ten prime powers; composite numbers | F33.48 to F33.91 | `writeup/noteE_waves.tex`, Section 8 and Limits | note E |

## Section 3 (the summed law sorted by whole numbers)

| Place | Numbers | Log | File | Flag |
|---|---|---|---|---|
| after (4) | a-hat(m) = gamma a(m); gamma = 1, 1/sqrt q (even), i/sqrt q (odd); largest error 3.2e-15; "the nine functions of Section 6" are zeta, chi4, chi3, chi5, the Davenport-Heilbronn function and the four members at modulus 7 | F34.7, F34.9 | `X/blaw_old.txt` (lines "ahat/a = ...": 1; 0.5i; 0.5774i; 0.4472; 0.4472i; largest deviations 0 to 2.3e-16), `X/blaw_dial.txt` (0.3780i; 9.1e-16 to 3.2e-15) | file |
| (6) | stationary point x* = sqrt(c/(m - c)), only for c below m | F34.7 | none | log only for the formula; the derivative of the phase and the value -4 pi sqrt(c(m - c))/q of the phase at x* are two lines of algebra by the writer (arith), not in the log |
| Check | seven windows: zeta 7, 10, 13; chi4 13, 21; chi5 16, 19; share of the chirp of k 0.96 to 1.03 | F34.7 | `X/blaw_check.txt` (0.959 to 1.026) | file |
| Check | with the next one or two whole numbers: 0.99 to 1.01 | F34.7 | `X/blaw_check.txt` (0.990 to 1.005) | file |
| Check | all 94 windows: share 0.82 to 1.13 | none | `X/blaw_old.json`, `X/blaw_dial.json` (field `chirp_share`: 0.823 to 1.133) | recount; this range is not in the log |

## Section 4 (the test functions)

| Place | Numbers | Log | File | Flag |
|---|---|---|---|---|
| (a) | coefficients (1, kappa, -kappa, -1, 0); kappa = 0.284079; odd; conductor 5 | F34.1 | `experiments/exp34_dh_bends.py`, `src/zv/ccm_general.py` | file (scripts); the value was recomputed from the closed form (arith) |
| (a) | positive up to c about 30.6 at matrix size 240 | F34 (head: "about 30.5") | `results/exp14/cstar_all.csv` (first negative eigenvalue between 30.617 and 30.621) | file; the log is corrected, see below |
| (b) | the family f_t; g; root number; real coefficients | F34.2 | `src/zv/ccm_family.py`, `experiments/exp34b_dial.py` | file (scripts) |
| (b) | first negative eigenvalue at c = 136, 60, 53.7 for t = 1/4, 1/2, 1 (matrix size 240) | F34.2 | `results/exp14/cstar_all.csv` (136.25, 60.09, 53.74) | file |
| (b) | b_t(26) = 0 for every t; a_t(26) = -1, -0.815, -0.692, -0.538 | F34.2 | `X/dial_prediction.txt` (row 26) | file |
| (c) | modulus 13 (even) positive up to c = 117; modulus 11 (odd) up to c = 125 | F34.4 | `results/exp14/cstar_all.csv` (117.08 at size 240; 125.375 at size 240, 124.95 at size 480) | file |
| (c) | the b(n) of DH, of the four members of the dial and of the two functions g were checked against ln f(s) at s = 5 and 7 | F34.9 ("Check of the tables") | none | log only. The check does not cover the two members t = 1/2 of the third batch |
| (c) | the members t = 1/2 at moduli 13 and 11; one cut-off of each was run first at matrix size 120 | F34.17 | file names `X/fam13_2_t1_2_k*_N120.json`, `X/fam11_1_t1_2_k*_N120.json` (one each; not opened) | log only for what was seen there |

## Section 5 (registered predictions and outcomes)

| Place | Numbers | Log | File | Flag |
|---|---|---|---|---|
| Table 1, caption | 26 statements: 4 + 6 + 5 + 3 + 5 + 3; 19 held, 2 partly, 5 failed | F34.1 to F34.18 | Table 1 itself | recount (row 1: 2 held, 2 failed; row 2 by r_P: 5 held, 1 partly; row 3: 3 held, 1 partly, 1 failed; row 4: 3 held; row 5: 5 held; row 6: 1 held, 2 failed) |
| Table 1, all rows | times 18:06, 18:20, 20:37, 21:04, 21:56 (30 December), 01:11 and 01:59 (31 December) and commits da2f4a3, d2b1336, d736837, 64d7f1d, 59231f6, 6a209e8, 0478de5 | F34.1, F34.2, F34.2a, F34.4, F34.8, F34.13, F34.17 | git's own log files | git; each commit was pushed 2 to 3 seconds later (same files). The outcome entries were committed as 53cd94a (F34.3, 21:02), e18bdfd (F34.9, 31 December 00:03), e2faa15 (F34.11, 00:54), 3990a08 (F34.12, 01:10), a8d9a8c (F34.14, 01:14), 50eb108 (F34.16, 01:57) and 097dee1 (F34.18, 02:56) |
| Table 1, row 1 | windows, matrix sizes, reference numbers, the four statements and their rules | F34.1 | `X/prediction.txt` | file (the rules: log) |
| Table 1, row 1, outcome | 2 of 9; 4 of 4; held; only 24 | F34.3 | `X/outcome.txt`, `X/outcome.json` | file; recount of the four verdicts |
| Table 1, row 2 | windows, reference numbers, left-out windows (\|a\| below 0.25: t = 1 at 18 and 24), statements D1 to D6 | F34.2 | `X/dial_prediction.txt` | file (the rules: log) |
| Table 1, row 2, addendum | both measures are read; the verdict by r_P counts; made before any window of the dial existed | F34.2a | file times in `X/` (first `dial_t*.json` at 21:01; addendum committed 20:37) | git; file times |
| Table 1, row 2, outcome by r_P | 18 of 19; 0.321; 7 of 7; rise 0.60; 6 of 7 | F34.9 | `X/dial_outcome.txt`, `X/dial_outcome.json` | file; recount of all six verdicts (rise below 27: 0.95 - 0.35) |
| Table 1, row 2, outcome by r_fit | 8 of 19; partly; 5 of 7; failed; held; 2 of 7 | F34.9 | `X/dial_outcome.txt` (first tables), `X/dial_outcome.json` (list `b`) | file; recount of all six verdicts |
| Table 1, row 3 | modulus 13: windows 33 to 38 and 40 to 43, references 37, 41, 43; values of "log" +3.08, +0.81, 0, +0.52, +0.81, 0, -0.52; a = 0.262, b = 0.807 at 33 | F34.4 | `X/fam13_2_tinf_prediction.txt`, `.json` | file |
| Table 1, row 3 | modulus 11: windows 28, 29, 31, 32, 34, 35, 37; references 29, 31, 37; "log" +0.57, +0.44, +0.35, +0.64; "kind" 0.2 at 32 | F34.4 | `X/fam11_1_tinf_prediction.txt`, `.json` | file |
| Table 1, rows 3 to 6 | the statements E1 to E4, F1, S1 to S3, G1 to G5, H1 to H3 and their rules | F34.4, F34.8, F34.13, F34.17 | none | log only (registered text) |
| Table 1, row 3, outcome for modulus 13 | r_P = +2.27, +0.91, -0.70, +0.53, +0.82, +0.19, -0.13 (33, 34, 35, 36, 38, 40, 42); (E1) held, 5 of 7, 35 and 42 miss; (E2) held; (E3) partly, 40 passes; (E4) failed | F34.11 | `X/fam13_2_tinf_outcome.txt` (+2.270, +0.913, -0.703, +0.532, +0.823, +0.193, -0.134; "within the tolerance ... of 'log': 5"), `X/fam13_2_tinf_outcome.json` | file; the four verdicts were worked out again by the writer from the printed ratios and the registered rules |
| Table 1, row 3, outcome for modulus 11 | r_P = +0.58, +0.55, +0.44, +0.64 (28, 32, 34, 35); (F1) held, 4 of 4 | F34.14 | `X/fam11_1_tinf_outcome.txt` (+0.583, +0.549, +0.437, +0.644; "within the tolerance ... of 'log': 4") | file; the verdict was worked out again by the writer |
| Table 1, row 4, outcome | at size 450: P = 0.474, 0.523, 0.032, 0.508, 0.061 (19, 21, 22, 23, 24); r_P = +1.065, +0.065, +0.125 below 21, 22, 24; (S1), (S2), (S3) held; largest change of P 0.029 | F34.12 | `X/size_check_outcome.txt` (changes +0.010, +0.029, +0.002, +0.025, +0.023; mean P of 19 and 23 at size 450: 0.491) | file; the three verdicts were worked out again by the writer from the printed numbers and the registered rules. The values at size 320 printed in the file are those of Table 2 |
| Table 1, row 5 | modulus 13 again: windows 44 to 51 and 53; "log" +0.21 (44), +3.08 (46), +1.05 (49), 0 (50, a = 0.738), +0.81 (51); \|a\| = 0.262 at 45 and 48 | F34.13 | `X/fam13_batch2_prediction.txt` | file. Log only: matrix size 320, 46 also at size 450, reference numbers 47 and 53, 45 and 48 not read with r_P |
| Table 1, row 5, outcome | r_P = +0.33, +3.13, +0.93, +0.11, +0.76 (44, 46, 49, 50, 51); set aside: +0.14 (45), +0.30 (48); (G1), (G2), (G3) held, 3 of 3; (G4) held: six windows, five with a projection of 0.42 to 0.62 and a cosine of 0.98 to 1.00, 45 outside (-0.31, -0.57); (G5) held: P = 1.618 and 1.699, a change of 5.0% | F34.16 | `X/fam13_batch2_outcome.txt` (+0.334, +3.131, +0.928, +0.110, +0.763; +0.144, +0.304; columns `P_b1`, `cos_b1`, `\|D_b1\|/\|D_law\|`), `X/fam13_batch2_outcome.json` (`46_N450`: 1.6994) | file; the five verdicts were worked out again by the writer from the printed numbers and the registered rules |
| Table 1, row 6 | windows 36 and 42 (modulus 13, t = 1/2; references 37, 41, 43), 28 (modulus 11, t = 1/2; references 29, 31, 37), 26 (modulus 11, t = inf); "log" -1.33, -1.31, -0.93, -0.79; \|a(k)\| 0.42 to 0.45; values of (b/a + 0.11)/1.11: -1.10, -1.08, -0.74, -0.61 | F34.17 | `X/fam_batch3_prediction.txt` (a = +0.421, +0.421, -0.426, +0.449) | file. Log only: matrix size 320; the single cut-offs run before at size 120 |
| Table 1, row 6, outcome | r_P = -0.69, -1.57, -1.12, -0.14; (H1) held, 4 of 4; (H2) failed: r_P over "log" 0.52, 1.20, 1.20, 0.18 (1 of 4); (H3) failed, 0 of 4 | F34.18 | `X/fam_batch3_outcome.txt`, `.json` (-0.687, -1.567, -1.116, -0.144; 0.515, 1.196, 1.200, 0.183) | file; the three verdicts were worked out again by the writer (for (H3) the differences are 0.415, 0.486, 0.377, 0.465) |
| "What we take", modulus 13 | correlation of r_P with "log" +0.93; within 0.11 of "log" below 34, 36, 38; a(35) = -0.262, b(35) = 0, r_P = -0.70; below 42 a quarter of the predicted size | F34.11 | `X/fam13_2_tinf_outcome.txt` (+0.928; differences 0.106, 0.016, 0.016), `X/fam13_2_tinf_prediction.txt` (a(35) = -0.2620, B(35) = 0) | file; arith (0.134 / 0.520 = 0.26) |
| "What we take", second batch | 3.13 below 46 where "log" gives 3.08; 0.11 below 50 where a = 0.74 and b = 0 | F34.16 | `X/fam13_batch2_outcome.txt` | file |
| "What we take", third batch | reversed in all 14 windows where "log" is below -0.2; r_P over "log" 0.52, 1.20, 1.20, 0.18 in the four new windows, 0.61 to 0.91 and once 0.26 in the ten earlier ones | F34.18, F34.15 | `X/fig_log_rule_points.json` (the 14 points with "log" below -0.2: all have negative r_P) | recount |
| "What we take", modulus 11 | all four values within 0.11 of "log"; "kind" misses them by 0.35 to 0.64, "all" by 0.36 to 0.56 | F34.14 | `X/fam11_1_tinf_outcome.txt` (differences 0.012, 0.110, 0.084, 0.007) | file; arith ("kind" 0, 0.2, 0, 0: 0.583, 0.349, 0.437, 0.644; "all": 0.417, 0.451, 0.563, 0.356) |
| "How the second measure came in" | first seven finished windows 7, 8, 9, 11, 12, 16, 21 | F34.2a | file times in `X/` | log only for "seven"; by the file times nine window files existed at 20:37 (see below) |
| same | correlation of the two regressors -0.8 to -0.98 | F34.2a ("-0.79 to -0.98") | `X/outcome.txt` (text above the second table: "correlation -0.8 to -0.98") | file (a sentence in the file; the note uses the file's wording, see below) |
| same | first file of the dial at 21:01; three windows of row 1 on disk at 18:20 | F34.2, F34.2a | file times in `X/` (k = 8 at 18:12, 9 at 18:16, 12 at 18:19; `dial_t1_2_k20_N320.json` at 21:01) | file times; "none had been read" is log only |
| Table 2, columns k, d, N, a, b, "log", "kind" | all 15 rows | F34.1 | `X/prediction.txt`, `X/prediction.json` | file |
| Table 2, columns P, r_P, D_meas, D_law | all 15 rows | F34.3 | `X/outcome.txt` (second table), `X/outcome_second_measure.json` | file; r_P is printed with three decimals as in the file |
| Table 2, column r_fit | -1.42, +3.50, -4.24, +1.78, -0.65, -1.37, +1.86, +0.59, -0.05 | F34.3 | `X/outcome.txt` (-1.419, +3.503, -4.238, +1.775, -0.650, -1.370, +1.865, +0.592, -0.055), `X/outcome.json` (full precision: +1.8649, -0.0547) | file; two values differ from the log by a double rounding, see below |
| Finding 1(b) | p_2 = -0.18 next to p_1 = -2.17 (16); +0.17 next to +3.2 (22); s = 0.10 and 0.12 (7, 11) | F34.3 | `X/outcome.txt` (first table: -2.174, -0.183; +3.245, +0.166; 0.102, 0.120) | file |
| Finding 1(c) | which windows bend, do not bend, bend against the law | F34.3 | Table 2, last two columns | file |
| Table 2, reference rows | P = 0.26 and 0.40 (size 200); 0.44 to 0.60 (size 320) | F34.3 | `X/outcome.txt` (0.257, 0.397; 0.596, 0.437, 0.464, 0.482) | file |
| Finding 1(d) | misses 9 and 18: 0.50 and 0.42 from "log", 1.04 and 0.67 from "kind" | F34.3 ("0.50 and 0.41") | `X/outcome_second_measure.json` (1.538 - 1.040 = 0.498; 1.081 - 0.665 = 0.416; 1.538 - 0.5 = 1.04; 0.665) | arith; see below |
| Finding 1(d) | with r_P all four statements of row 1 would have held | F34.3 | `X/outcome_second_measure.json` | recount by the writer |
| Table 3 | all cells r_P / "log"; left-out cells with \|a\| = 0.038 | F34.9 | `X/dial_outcome.json` (list `P`), `X/dial_prediction.txt` | file; all 26 cells were compared with the file by a short program |
| Table 3 | P of the reference numbers 19, 23, 29 for the four members | F34.9 | `X/dial_outcome.txt`, `X/blaw_dial.txt` (column `P_a`) | file |
| Finding 2(a) | miss: 18 at t = 1/2 (-1.02 against -1.34); with t = 0: 24 of 26, +0.992 | F34.9 | `X/dial_outcome.txt` (line "all windows (26)") | file |
| Finding 2(a) | within 0.3 of "kind" in 4 of the 19 windows, of "all" in 5 | none | `X/dial_outcome.json` | recount; not in the log |
| Finding 2(b) | 0.14 and 0.32 to 1.35 and 0.96; seven windows with opposite signs all negative; 0.35 to 0.95; 0.07 to 0.16 | F34.9 | Table 3 | file |
| Finding 2(c) | -1.65 below 20 at t = 0 | F34.9 | `X/dial_outcome.txt` (first table) | file |
| Figure 1 | the picture, four groups of points | F34.3, F34.9, F34.11, F34.14, F34.16, F34.18 | `X/fig_log_rule.png`, `X/fig_log_rule_points.json` (made again on 31 December after F34.18; 28 + 9 + 19 + 20 points) | file; the points of the Davenport-Heilbronn function and of the family equal the outcome files exactly, those of moduli 13 and 11 to the decimals compared. The first group holds 21 windows of note E (the window of chi3 below 25 has no prime at its matrix size and is not shown) and the 7 windows of the member t = 0. The windows 45 and 48 of the second batch are not shown. The heading inside the picture says "76 windows; correlation 0.965 (48 windows without a product over primes: 0.968)"; the caption quotes no count |

## Section 6 (pooled; the shape)

| Place | Numbers | Log | File | Flag |
|---|---|---|---|---|
| head | 94 windows = 41 (note E, d at least 2) + 15 + 38 | F34.10 | `X/blaw_old.json` (56 rows: zeta 8, chi4 9, chi3 11, chi5 13, DH 15), `X/blaw_dial.json` (38) | recount |
| (7) | 0.39, 0.11; root mean square left 0.064 | F34.10 | `X/blaw_split.txt` (0.392, +0.108, 0.064) | file |
| after (7) | "about one sixth of a prime's weight" | none | 0.064 / (0.392 x 1.108) = 0.15 | arith |
| after (7) | b alone: 0.43 b, left 0.068; a alone: left 0.19 | none | `X/blaw_split.json` (list `windows`: the 94 values of y, a, b) | recount (least squares by the writer: 0.4345, 0.0684; 0.186); not in the log |
| after (7) | mean of y/a: 0.42 (37 windows, b = a), 0.055 (21, b = 0), -0.29 (10, a b below -0.01) | F34.10 | `X/blaw_split.txt` (+0.420, +0.055, -0.286) | file; the classes are stated by their rule, see below |
| blocks | factors 0.62, 0.50, 0.38, 0.385; parts of a +0.08, +0.22, +0.28, +0.075 | F34.10 | `X/blaw_split.txt` (0.623, 0.500, 0.379, 0.385; +0.077, +0.221, +0.278, +0.075) | file |
| b-law, DH | 12 windows; P: mean 0.32, standard deviation 0.31, -0.33 to +0.60; P_b: 0.44, 0.10, 0.26 to 0.60 | F34.7 | `X/blaw_old.txt` (0.320, 0.305, -0.329, 0.596; 0.442, 0.096, 0.257, 0.596) | file |
| b-law, note E | standard deviation of P 0.09 to 0.12, of P_b 0.06 to 0.07 (zeta, chi4, chi3, chi5) | F34.7 | `X/blaw_old.txt` (P / P_b: 0.087/0.063, 0.119/0.069, 0.086/0.067, 0.114/0.068) | file |
| b-law, dial | 25 windows with t above 0 where the b-law is not small: P_b 0.33 to 0.57 | F34.9 | `X/blaw_dial.txt` (9 + 9 + 7 windows; lowest 0.326, highest 0.569) | file; recount of 25 |
| shape | the change from P_b0 to P_b1 is below 0.03 in 48 of 56 windows | F34.7 | `X/blaw_old.json` | recount |
| shape | DH 12 and 18: cosine -0.97, -0.96 (law) and +0.98, +0.99 (b-law) | F34.7 | `X/blaw_old.txt` (columns `cos_a`, `cos_b1`) | file |
| shape | dial: +0.96 to +1.00 with the b-law in the 25 windows; -0.96 to -1.00 with the own law in the seven reversed windows | F34.9 | `X/blaw_dial.json` (`cos_b1` 0.963 to 0.9995; `cos_a` -0.956 to -0.997) | recount |

## Section 7 (earlier work)

| Place | Numbers and statements | Log | File | Flag |
|---|---|---|---|---|
| whole section | every statement about a source; the quotations; what was read in full, in part, by key words or as a snippet; what could not be opened; where was searched | F34.5 | `writeup/lit_check_exp34.md` | helper; no source was read by the writer of the note |
| closest sighting | only 2, 3, 4, 5 looked at; one certified statement (not convex below the entry of 2). The sizes of the falls given in the report (2.4, 8, 0.7 and 3%) are not in the note | F34.5 | `writeup/lit_check_exp34.md` | helper |
| (ii) | Connes and Consani: positivity confines p to within about 10^-3 of 2 (the note's short form of the report's quotation "by requiring positivity one restricts the allowed values of p to an interval of size ~10^-3 around p = 2"); the second quotation is word for word from the report | F34.5 | `writeup/lit_check_exp34.md` | helper |
| closest sighting | "three days after": 25 December (bends below primes in the public log) and 28 December (Zenodo record) | F33.48 to F33.79, F34.5 | `FINDINGS.md`, `writeup/lit_check_exp34.md` | arith |
| (iv) | "the jump does not survive in the exact form" | F33 | `writeup/noteE_waves.tex` (paragraph "What is known at a prime power") | note E |
| reading marks | [part]: rStation paper 66 (the section on the setting), Berzai (Sections 1 and 2), Seale, Ikonen (Appendices C and D), Groskin. [kw]: Mondal, Chekmachev. [snip]: Durmagambetov. Not opened (so marked in the reference list): Krein and Langer, Durmagambetov. No mark: read by the assistant | F34.5 | `writeup/lit_check_exp34.md` | helper |
| not cited | rStation papers 86 and 242, Liu, Cruanas Pardo, Oltulu (the "five more"); Veltri, Johns, Guri (the "three more"); Luekens; Booker; the second of Suzuki's three papers of 2026; Montgomery; rStation papers 126 and 156; the classical theory of Szego and Krein | F34.5 | `writeup/lit_check_exp34.md` | left out for space; they are in the report |

## Section 8 (not explained; limits)

| Place | Numbers | Log | File | Flag |
|---|---|---|---|---|
| item 2 | B_0 about 0.4; P_b from 0.26 to 0.60 (note E and DH, b-law not small); 0.40 to 0.57 on the dial | F34.7, F34.9 | `X/blaw_old.json` (39 windows: 0.255 to 0.596), Table 3 (0.403 to 0.569) | recount |
| item 2 | modulus 13: P_b 0.29 to 0.82 (first batch), 0.44 to 0.60 (second batch), -0.67 below 45; modulus 11: 0.49 to 0.72 | F34.11, F34.14, F34.16 | `X/blaw_fam13_2_tinf.txt` (P_b0 over the 9 windows where the b-law is not small: 0.294 to 0.817), `X/fam13_batch2_outcome.json` (field `P_b0` of the six windows where the b-law is not small: 0.567, 0.595, 0.455, 0.496, 0.439 and -0.672 at 45), `X/blaw_fam11_1_tinf.txt` (7 windows: 0.491 to 0.718) | file; recount for the second batch (the log gives the column `P_b1` there) |
| item 3 | 11 composite numbers of note E: P = 0.09, 0.12, 0.09 (zeta 6, 10, 12); 0.01 to 0.10 (characters); b-law 1 to 13% of the law | F34.6, F34.7 ("2 to 13 per cent") | `X/blaw_old.txt` (0.086, 0.123, 0.093; 0.013 to 0.103; 0.010 to 0.131) | file, recount; see below |
| item 3 | 0.11 a(k) poorly fixed: 0.08 to 0.28 in the four blocks | F34.10 | `X/blaw_split.txt` | file |
| item 3 | 11 prime powers of note E: P_b over the mean P of the primes of the same function and matrix size 0.95 to 1.47, mean 1.25 | F34.7 ("1.0 to 1.5 times") | `X/blaw_old.json` | recount (0.952 to 1.47; mean 1.247; ten of the eleven at or above 1.0). For chi3 at 25 there is no prime at the same matrix size; all primes of chi3 were used. See below |
| item 3 | a registered test of the term 0.11 a(k) failed: none of the four new windows within 0.25 of the value | F34.18 (H3) | `X/fam_batch3_outcome.txt` | file |
| item 4 | direction held in all 14 windows; before the third batch 0.61 to 0.91 of the rule in nine windows and 0.26 in one; withdrawn as a rule: two of the four new ones are stronger (1.20), one has 0.18 | F34.11, F34.15, F34.18 | `X/fig_log_rule_points.json`; `X/fam_batch3_outcome.txt` | recount (the ten earlier windows: 12 and 18 of DH, seven of the dial, 42 at modulus 13) |
| item 4 | exploration: \|a(k)\| 0.42 to 0.45; projection on the b-law 0.44, 0.43, 0.40 (cosine 0.92 to 0.99) and 0.27 below 26 (cosine 0.72); reference numbers of these functions 0.39 to 0.57 | F34.18 | `X/fam_batch3_outcome.txt` (columns `P_b1`, `cos_b1`: 0.443, 0.425, 0.399, 0.266; 0.92, 0.99, 0.98, 0.72; P of the references 0.475, 0.393, 0.526 and 0.565, 0.546, 0.485) | file |
| item 6 | 89 windows = 15 + 28 + 10 + 24 + 12; rows 5 and 6 registered after row 3 had been read; two windows set aside | F34.3, F34.9, F34.11, F34.13, F34.14, F34.16, F34.17, F34.18 | the outcome files of all rows | arith (28 = 10 + 10 + 8 windows with t above 0; 24 = 10 + 9 + 5; 12 = 7 + 1 + 4) |
| item 7 | P = 0.26 to 0.60 (DH references), 0.40 to 0.57 (dial references), 0.39 to 0.82 (modulus 13), 0.485 to 0.615 (modulus 11) | F34.3, F34.9, F34.11, F34.14, F34.16, F34.18 | Tables 2 and 3; `X/fam13_2_tinf_outcome.txt` (0.536, 0.401, 0.817); `X/fam13_batch2_outcome.txt` (0.595, 0.439); `X/fam11_1_tinf_outcome.txt` (0.540, 0.615, 0.491); `X/fam_batch3_outcome.txt` (0.475, 0.393, 0.526; 0.565, 0.546, 0.485) | file |
| item 7 | r_P is not stable for small \|a(k)\| (35 at modulus 13; for this reason 45 and 48 were set aside, F34.13; the four windows of row 6 have \|a(k)\| at most 0.45) | F34.11 (its exploration remark) | `X/fam13_2_tinf_outcome.txt` (row 35: a = -0.262, "log" 0, r_P = -0.703) | file for the numbers; the reading is the log's, made after the verdicts |
| item 7 | below composite numbers of zeta and characters P is up to 0.15 | F34.6, F34.9 | `X/blaw_old.txt` (up to 0.123), `X/dial_outcome.json` (t = 0 below 22: 0.321 x 0.464 = 0.149) | arith |
| item 7 | the tolerance separates "log" from "kind" only where they differ by more than 0.6 | none | none | arith (2 x 0.3) |
| item 8 | note E: two sizes agree within 2 to 3% for d up to 4.3; growth of 15 to 47% at d near 6 to 7 | F33.89 to F33.95 | `writeup/noteE_waves.tex`, Finding 4(f) | note E |
| item 8 | five windows of DH at size 450 (d = 3.8 to 4.8): P rose by 0.002 to 0.029; 46 at modulus 13 (d = 3.5): P rose by 5.0%; dial d up to 4.3; modulus 13 d up to 4.1; modulus 11 d up to 3.4 | F34.1, F34.2, F34.11, F34.12, F34.14, F34.16 | `X/size_check_outcome.txt`; `X/fam13_batch2_outcome.txt` (1.618, 1.699); `X/fam13_batch2_prediction.txt` (d = 3.54 at 46, 4.08 at 53); Tables 2 and 3; `X/fam11_1_tinf_outcome.txt` (d up to 3.36) | file |
| item 9 | moduli 5, 7, 11, 13; cut-offs 7 to 53 | F34.1, F34.2, F34.4, F34.13 | Tables 1 and 2 | arith |
| item 10 | the coefficients of every function tested have a period below k | none | none | a remark of the writer, not in the log |
| Layout | 8 pages | none | `writeup/noteF_bends.tex` | build: 8 pages (the reference list is page 8), no error, no undefined reference or citation, no overfull or underfull box |

## Where the log and the files disagree (the note uses the file)

1. F34.3 gives r(21) = +1.87 and r(24) = -0.06 for the fitted measure. `X/outcome.json` has 1.8649 and -0.0547 (printed as +1.865 and -0.055 in `X/outcome.txt`). The note has +1.86 and -0.05. The log rounded twice.
2. F34.3 gives r_P(18) = -0.67 in its table. The file has -0.6648 (printed -0.665). The note prints three decimals.
3. F34.3 says the two misses are "0.50 and 0.41 away" from "log". From the file they are 0.498 and 0.416. The note says 0.50 and 0.42.
4. F34.2a and F34.6 say that the projection gives 0.26 to 0.45 for the primes of the windows of note E. In `X/blaw_old.txt` the column `P_a` of the 19 primes runs from 0.255 to 0.512 (chi5 at 13 has 0.512). The note does not quote this range.
5. F34.7 says that below the composite numbers of note E the b-law has "2 to 13 per cent" of the law's size. The file column `|D_b1|/|D_law|` of the 11 composite numbers runs from 0.010 to 0.131. The note says 1 to 13%.
6. F34.7 says that below prime powers the projection on the b-law is "1.0 to 1.5 times" that of a prime. Counted from `X/blaw_old.json` it is 0.95 to 1.47 (mean 1.25; ten of eleven at or above 1.0). The note gives the counted numbers.
7. The head of experiment 34 in the log says that the Davenport-Heilbronn form is positive "up to a cut-off of about 30.5". `results/exp14/cstar_all.csv` has the first negative eigenvalue between 30.617 and 30.621 (matrix size 240). The note says "about 30.6".
8. F34.10 describes the 21 windows with b = 0 as "composite numbers of zeta and of the characters, and 26 on the dial". By the file they are: the 11 composite numbers of note E, 22 of the Davenport-Heilbronn function, the six composite numbers of the character mod 7 (t = 0), and 26 for t = 1/4, 1/2, 1. It calls the 10 windows with a b below -0.01 "reversed"; they are 12, 18 and 24 of the Davenport-Heilbronn function (24 has b/a = -0.09 and y/a = +0.035) and the seven of the dial. The note names the classes by their rules (b = a; b = 0; a b below -0.01).
9. F34.2a says that the first seven finished windows were looked at. By the file times nine window files of the Davenport-Heilbronn function existed when the addendum was committed at 20:37 (23 at 20:32 and 13 at 20:34 are the last two). The note follows the log ("the first seven finished windows"); which files were opened cannot be checked from the stored files.

10. F34.2a gives the correlation of the two regressors as -0.79 to -0.98. The text of `X/outcome.txt` says -0.8 to -0.98; no stored file has the single values. The note uses the file's wording.
11. F34.12 gives r_P below 24 at size 450 as +0.12. `X/size_check_outcome.txt` prints +0.125. The note prints three decimals (+0.125).
12. F34.12 says of the windows 23 and 24 that "they moved by 0.025". By the file, P moved by 0.025 (23) and 0.023 (24). The note does not quote this.
13. F34.14 says that with the weight of ln f the projection is "0.48 to 0.67 in all seven windows". In `X/blaw_fam11_1_tinf.txt` the column `P_b1` runs from 0.482 to 0.680 and the column `P_b0` from 0.491 to 0.718. The note quotes `P_b0` (its P_b): 0.49 to 0.72.
14. F34.14 counts "34 of 39" windows under the words "within 0.3 of log". By the files 33 of the 39 are within 0.3; the window below 33 at modulus 13 is 0.81 away and passes only by the registered rule of (E1), "or within 30% of that value if this is more". The note said "34 of 39 by the tolerance registered for each group (33 are within 0.3)"; with the second batch the counts are 39 of 44 and 38 of 44, as F34.16 has them.

No disagreement was found between F34.11 and `X/fam13_2_tinf_outcome.txt`, between F34.13 and `X/fam13_batch2_prediction.txt`, between F34.17 and `X/fam_batch3_prediction.txt`, between F34.18 and `X/fam_batch3_outcome.txt`, `.json` and the point file (40 of 48, 0.965 and 0.968, the 14 reversed windows, 26 statements with 19, 2 and 5, and 95 runs were counted again), or between F34.16 and `X/fam13_batch2_outcome.txt`, `.json` and `X/fig_log_rule_points.json` (38 of 44, 39 of 44, 0.970 and 0.973 were counted again). The numbers that F34.11 gives "without the reference number 43" were worked out again from the file and agree; they are not in the note.

F34.15 (31 December, 01:24) corrects the log in the points 1 to 9 and 11 to 14 above, with the same numbers as the note. Point 10 (the correlation -0.79 of the two regressors) is not in F34.15; there the note still differs from the log.

## Numbers that could not be checked against a stored file

- The correlation of the two regressors: only the range in a sentence of `X/outcome.txt` (-0.8 to -0.98); no stored file has the single values.
- The check of b(n) against ln f(s) at s = 5 and 7 (F34.9).
- What was seen in the single cut-offs run at matrix size 120 before the third batch (F34.17): the two files exist, but they were not opened.
- "By the log none had been read" (the three windows on disk at 18:20) and "the first seven finished windows".
- The registered rules themselves (they are text of the log; the commits show when they were written).
- Everything taken from note E (0.17 to 0.49; 50 windows; ten prime powers; 0.59 to 0.75; 2 to 3%; 15 to 47%): checked against the text of note E, not again against the files of experiment 33.
- The remark of F34.11 that the part going with a(k) "would have to be about 0.2 a(k)" for the reversed windows could not be worked out again in one clear way; it is not in the note.
- That every one of the 1805 lowest states is simple and even: this is the statement of the outcome files, group by group; the raw window files were not opened for this table.
- The b(n) of the two members t = 1/2 (third batch): the check of F34.9 against ln f(s) does not cover them; their values are those of `X/fam_batch3_prediction.txt`.
- Everything in Section 7: it rests on the assistant's report.

## Places marked PENDING in the note

None. The outcome places of F34.13 and of F34.17 were filled in from F34.16 and F34.18.
