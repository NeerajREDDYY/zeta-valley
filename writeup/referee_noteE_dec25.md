# Referee report on Note E (25 December 2026)

Made by an independent helper that had not worked on the note. It read `writeup/noteE_waves.tex` as it was at 11:33 (402 lines; the line numbers below are for that version), the sources map, the log, the stored result files and the prior-work checks. It changed nothing. It did not open the raw data of tests that were still unread.

## Short verdict

- **Numbers: very good.** Well over 150 numbers were compared with the stored `.txt` files. No outcome number in Table 2 (rows 1 to 30), Table 3 or the four Findings is wrong. Group (A) holds only out-of-date counts and small slips.
- **Registration order: confirmed for all 30 decided rows.**
- The note is honest in most places. The real problems: (1) Table 2 is no longer complete, (2) a few statements about the bends, and a few sentences of the abstract, say more than the files, (3) several objects are defined only by pointing to Note D.

## (A) Wrong numbers

- **A1.** l.161 "lists every prediction on this topic that was registered"; l.45 "five more are pending"; l.61; l.212. Out of date: three later registrations are not in Table 2 (F33.59, F33.61, F33.62; F33.64 is an expectation). Fix: add the rows and update the counts, or say up to which time the table goes.
- **A2.** l.71 "(0.01 to 0.04 in ln eps)". At the four cut-offs named in that sentence (4, 6, 6.25, 7) `limit_check.txt` has 0.041, 0.025, 0.022, 0.025. Fix: "0.02 to 0.04".
- **A3.** l.71 "For each cut-off we ran two or three matrices". Six cut-offs have five or six sizes. Fix: add "(five or six at six cut-offs)".
- **A4.** l.178 (row 2) "the three frequencies explain 6.4%". The prediction in the row has four frequencies; the 6.4% is for 2 ln 2, 2 ln 3, 2 ln 4. Fix: "the three frequencies of n = 2, 3, 4".
- **A5.** Three printed differences do not match the printed (rounded) values: row 13 (0.928 against 0.920, "0.007 off"), row 20 (0.479 against 0.504, "0.026 off"), row 24 (0.344 against 0.236, "0.109 off"). Fix: one sentence in the caption, "differences are taken before rounding".

## (B) Overstated or wrongly labelled

- **B1. The prime 5 in the mod 4 character has no bend of the law's shape.** l.350, l.349, l.45, l.52. In `char_bends_chi4.txt` the curvature below 5 goes from +3 to +7 in a straight line while the law's goes from +7 to +42; with a line removed the ratio is 0.02 and the correlation -0.885. Fix: take 5 out of the mod 4 list and say so; "before four of the five prime cut-offs we looked at".
- **B2. The picture of the bends depends on which measure is used.** l.214, l.354, l.350. For zeta the measure B gives +1.4, +12.6, -29.6 at 5, 6, 7 (law: +2.2, -5.8, -80.6): with B the bend at 6 would be nine times the one at 5. B does not remove a line and averages over the swings. With R and with the line-removed size (0.37, 0.10, 0.39) the picture holds. Fix: say that a sharp bend is judged by the line-removed size and correlation; add a small table with all windows; say that B is not usable for zeta.
- **B3. Two sentences of the abstract have no limit.** l.45 "each whole number n >= 2 ... gives a wave" and "Two whole numbers n > m give a wave". Tested: n = 2 to 7 and 9; pairs: none registered, 16 of 34 within 0.065, only prime m fits. Fix: "each whole number that we could test (2 to 7 and 9)"; "for the pairs that we could fit (m a prime; none registered)".
- **B4. Row 22 is weak and the row does not say so.** The wave of 6 explains 0.2 to 0.5% of the variance; two of three phases within 0.125 happens by chance in about 1 case in 6. Fix: add this to the row.
- **B5. Numbers above the cut-off.** l.140 heading "(e) No condition on the cut-off"; row 24 "Held."; l.386. A stored result that speaks against is left out (`enter_test.txt`: wave of 2 on c = 1.25 to 1.97: 0.18 of the law's size, 0.172 cycles off; wave of 3: 0.22, 0.181 off; withdrawn in F33.35 as "window too short"). For the wave of 5 only the two best windows are quoted; the others are up to 0.087 off. Fix: heading "No condition on the cut-off was seen"; in row 24 add "(weak: Section 9, item 6)"; add the numbers.
- **B6. One defect of the model is missing.** `which_primes.txt`: inside the model, zeros rebuilt without the prime 2 still give a peak at 1.48 (61%). So inside the model the wave at 1.5 is not tied to the prime 2. Fix: add it as a seventh defect.
- **B7. The count.** l.212, l.45. Row 1 "failed by the letter at c = 11" is not among the five; row 27 held by a rule one half of which (J) is withdrawn; row 9 has no rule and is not named. Fix: say all three.
- **B8.** l.356 "So (a) to (c) are stable in the one window checked." The window is zeta near 5 only. Fix: say exactly that (now replaced by the full size check, F33.71).
- **B9.** l.366 "cannot bend sharply at 6, or at 15". By the note's definition a sharp bend is smooth, so smooth entries do not forbid it; and the same argument holds on the left side of 5 and 7. What the argument gives: at a fixed matrix size the curve has no singularity at 6 and none on the left side of a prime, while the summed law has one below every whole number. Fix: reword to exactly that.
- **B10.** l.364 "No sum of single waves gives this". Fix: "None of the sums of single waves that we tried".
- **B11.** l.138 "So the law gives the larger part of the waves." A correlation of 0.61 to 0.88 is 37% to 77% of the variance. Fix: "between about a third and three quarters of the variance".
- **B12.** l.108, l.347 "any law for the size of the waves" (as not found); l.263. Connes and Kastoris expect the order 1/lambda and an amplitude like a^(-2); equation (3) has exactly d^(-1/2) and, for large n, n^(-2). Fix: say so, and write "any formula for the size beyond that order".
- **B13.** l.388 "Several minima of rho lie where a zeta zero crosses the edge." There are about 60 such crossings between c = 1.1 and 13; some matches are expected by chance. Fix: add the count and the tolerance.
- **B14. Words.** "values for an infinite matrix" -> "extrapolated to an infinite matrix" at first use; l.315 "Confirmed by a second derivation" -> "Re-derived"; title "a law" -> consider "an empirical law"; "sharp" is used in l.203 and l.208 before it is defined.

## (C) Unclear, or what a specialist would object to

- **C1. What formula 1 contains.** The code also takes pairs with a common factor (4/2, 8/4, 16/8, 9/3, 8/2, 16/4, 16/2), which lie on single-wave frequencies with a minus sign. So in formula 1 the wave at 1.5 has 0.49 of formula (3), not 0.70; the wave of 3 has 0.58. Fix: one sentence.
- **C2. Objects defined only by pointing to Note D**: eta_1, the transform F, N_1, the common curve, the matrix for a character, "level formula", "arcsec law". Fix: a short paragraph "Definitions taken from Note D".
- **C3. Where r0 is taken, and how much it matters.** r0 contains c; the script takes c at the middle of the scan; the note does not say so. For zeta and n = 2, r0 goes from 0.095 (c = 4) to 0.072 (c = 10). With the measured rest (1.5 to 1.9 times larger) the predicted phases would move by about 0.02 to 0.07 cycles, as large as the agreement claimed. Fix: say both.
- **C4. Prior work on the left side of a prime power.** The lit-check file has two things the note leaves out: Chekmachev's Corollary 8.13 (to the left the slope tends to its value at the prime power like (ln 1/delta)^(-5/4)), and his Appendix A.2 remark that at c = 6.99 the slope ratios climb with the matrix size. Fix: add both; "Not there: a description of the bend to the left beyond Corollary 8.13".
- **C5. The display after "Stationary phase".** Not said whether the sum runs over pairs (n, m) or over reduced fractions. Collected by r, the formal weight is the printed one times the sum of mu(k) chi(k)^2 / k over k prime to m, which is formally zero; the law keeps k = 1 only. (The referee's own algebra, to be checked.) Fix: "sum over pairs n > m >= 1", and one sentence in defect 5.
- **C6. Notation.** S has three meanings; P is used before equation (5); R is the fitted amplitude and also the rise; K has four meanings; x is t/(4 pi c) and t/(4 pi d); say why Euler's function is written E.
- **C7.** l.154 "below c = 2 it has no prime term at all and still depends on the zeros". Fix: "is still equal to a sum over the zeros", plus one sentence on conductor and parity.
- **C8. Citations.** Earlier computations for characters are not credited (Luekens Section 9; Groskin arXiv:2605.20224; rStation 84, 91). Hardy 1921: the referee gives from memory, unverified: G. H. Hardy, "Note on Ramanujan's trigonometrical function c_q(n), and certain series of arithmetical functions", Proc. Cambridge Philos. Soc. 20 (1921), 263-271; the series converges only conditionally. Three bib entries have no title. "withdrawn by Montgomery" is unclear. "the term is only bounded" -> bounded as o(delta_4). "its shape" is never written in the note.
- **C9.** l.79 "committed and pushed ... before the analysis". Git records commit times from the author's own clock and does not record pushes. Fix: add as a limit "the times are our own commit times; no third party attests them".
- **C10.** Row 6: the fit included c = 11, 12, 13, so the 14 points lie between known points. Fix: say so in the row.
- **C11.** l.263: two other one-number curves fit as well (0.102 and 0.112 against 0.105). Fix: add in brackets.
- **C12.** l.302 "nearly as strong as the main one": true for n = 2; for n = 3 and 4 the end wave is stronger. Fix: "as strong as the main one, or stronger".
- **C13.** The list of peaks that are not assigned is not complete (chi3 1.79 (7%); chi7 0.62 (9%); chi12 0.42 (8%), 1.36 (6%); chi8+ 1.99 and 1.75 (6% each)).

## (D) Small things

- D1. Sources map: the "50%" of Finding 2(b) points to the wrong file; "0.35" is the value for n = 7.
- D2. The status box names Sections 3, 4, 7, 8 for numerical findings; Section 5 is missing.
- D3. Figure 2 is printed at 0.40 of the text width; its labels cannot be read.
- D4. l.45 "one matrix size" for the characters: the small scans have two sizes.
- D5. Table 1 head "date (2026)", but one row is from 2021.
- D6. Echt2026 is in the bib and not cited.
- D7. l.113 "Both are smooth on the grid of sixteenths": no measure given.
- D8. The first helper's report exists only as a log entry.

## Registration order

For all 30 decided rows, hash, time and commit message agree with Table 2, and the registration commit is earlier than the first commit that holds the outcome file. Shortest gaps: row 22 (52 s), row 16 (2 min 05 s), row 4 (2 min 21 s), row 12 (2 min 53 s), row 24 (3 min 26 s). The reflog shows only plain commits on 25 December (no amend, no rebase). Not checkable from git: push times (see C9).

## What was checked, and what was not

Checked and found correct: all outcome numbers and thresholds of Table 2 rows 1 to 30; all 33 phases and sizes of Table 3; the count 46 = 34 + 5 + 4 + 3; the numbers of Findings 1 to 4, of Sections 5, 6, 6.1, 8 and of Limits items 6 to 8; registration order and messages; cross-references; cite keys; the algebra from equation (2) to (6); Hardy's identity as stated.

Not checked: rows 31 to 33 and Finding 4(d) for the other windows; the raw files of unread tests; numbers marked "log only"; J, R and B to one decimal; the helpers' derivations and equation (7); the cited papers themselves; push times; whether the code computes what the note says, beyond three scripts.
