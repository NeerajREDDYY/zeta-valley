# Referee report on the draft note `writeup/noteD_factor_law.tex`

"The ground state of the truncated Weil form as Xi times an explicit factor: a heuristic law and numerical tests" (draft of 24 December 2026, 14 pages).

Report written 25 December 2026 by an independent checking helper with no stake in the note.

**What was done.** The whole source (548 lines) and the PDF were read. Every formula was re-derived by hand and tested with numbers. Every number in the text, the tables and the captions was traced to a project file or recomputed; the exceptions are listed in part D. The quotations were compared with `writeup/quote_check_phase2.md`, `writeup/lit_update_dec24.md` and `writeup/novelty_exp24.md`, and for CCM and Groskin with the TeX sources in `papers/` (read as text only). The statements were compared with FINDINGS.md (Experiment 24 and Phase 3) and the reports of experiments 26, 28, 30.

**Limits of this review.** Light computations only (five scripts, each under 5 seconds and about 22 MB; no matrix was built, no ground state was computed). No web access was used, so nothing in the outside literature was checked afresh; "matches" below means "matches the project's own checked records". No existing project file was changed. My scripts and their outputs are in `results/noteD_referee/`.

**Line numbers** ("l.") are lines of `writeup/noteD_factor_law.tex`. Equation numbers are those of the PDF: (5) the law, (6) the identity with H_2, (7) the error of a zero, (8) the matrix size, (11) the recurrence, (14) the single-function formula, (15) the zero-error identity.

**Count:** 5 MUST FIX, 17 SHOULD FIX, 11 MINOR.

---

## A. MUST FIX

### 1. The zero-error identity (15) is exact for every matrix size. The note says the opposite, in five sections.

**Place.** Section 5.5: l.212 ("Let xi be the ground state for N = infinity"), l.223 ("For a finite matrix eta_k is not in E_N and (15) has an extra term that we do not bound"). Section 5.7, l.237 ("the use of (15) for a finite matrix" is listed as a formal step). Section 6.2, l.314 ("the term from the truncation is not visible"; "because the series for J_k is only asymptotic"). Section 6.3, l.353 ("Identity (15) holds for N = infinity; we think that a matrix that is too small loses digits ... even when the eigenvalue of the truncated matrix is used"). Section 7, l.398 ("exact for N = infinity only. The effect of the truncation is not bounded") and l.399 ("the truncation term").

**What is wrong.** The test vector eta_k does lie in E_N. There is no extra term.

**Evidence.**
- Proof (four lines). Put eta = sum over |j| <= N of [xi_j/(tau_j - z_k)] V_j. This is a vector of E_N. By formula (1) its transform is (2 sin(tL/2)/sqrt L) times the sum of xi_j/((tau_j - z_k)(t - tau_j)). Use 1/((tau_j - z_k)(t - tau_j)) = [1/(t - z_k)] [1/(t - tau_j) + 1/(tau_j - z_k)]. The second part sums to -(sum of xi_j/(z_k - tau_j)), which is a multiple of F(z_k) = 0. So the transform of eta is exactly F(t)/(t - z_k). The eigen-equation of the truncated matrix, tested against eta, is (15) with the eigenvalue eps_N and the transform F_N of that matrix, and with the exact J_k = sum_j xi_j^2 z_k^2/(z_k^2 - tau_j^2).
- The project's own record: FINDINGS.md F28.3 ("The zero-error identity is exact for every matrix size ... |C_k - I_k - T_k| <= 1.3e-11 for all 1,032 zeros below 4 pi c and for matrix sizes from 0.49 N* to 7.2 N* ... The coordinator's guess that a truncated matrix leaves a remainder was wrong") and `writeup/exp28_report.md` section 3.
- Two sources that the note itself cites say it: Groskin arXiv:2607.02828, quoted at l.73 ("every value of the truncated form is an exact sum over the zeros"), and the title of Chehda's paper ("An exact identity for the zero displacements of the truncated Weil quadratic form").
- The "0.001 to 0.002" difference at the first zero (l.314) is not a truncation effect and not a mystery: it comes from using the two-term series for J_k. With the exact J_k the two sides agree to 1.3e-11 (F28.3). My check `results/noteD_referee/check5_moment.txt`: exact J_1 = 1.06607 at c = 13 against the two-term value 1.05109.

**Suggested correction.** State (15) for the truncated matrix, with eps_N, F_N and the exact J_k, as exact under the Riemann hypothesis for every N, and give the four-line proof or cite Groskin and Chehda for it. Say what really changes when N is too small: not the identity, but the shape of F_N, so that the step F_N' = A G Xi' fails (F28.5: at c = 30, N = 100, x = 0.4 the loss is 31.59 digits = 23.95 from the eigenvalue + 0.17 from the constant + 7.47 from the shape).

### 2. The sentence on Groskin's value 18489 at c = 67 is false, and the "open inconsistency" is already settled by files in the project.

**Place.** Section 3, l.73; Section 6.2, l.318 ("The value 18489 of Groskin at c = 67 is not reproduced ... We did not compute at c = 67 and do not know the reason"); source comment l.505-512.

**What is wrong.** The project did compute at c = 67 (zeros at ten matrix sizes from N = 100 to 560, eigenvalues up to N = 960), and the reason is known: Groskin's number is for a matrix of size N = 100, which is 0.18 of 2 c ln c = 563. It is not a value for the cut-off c = 67.

**Evidence.**
- Groskin's own paper (`papers/2605.20224/main.tex`, the version with the note added in August 2026): the table is a "15-point c-sweep at N=100, T=800"; the row c = 67 has lambda_min = 7.993e-173, error of the first zero 1.478e-168, ratio 18489. He writes himself that lambda_min(c = 67, N = 150) = 5.329e-219, "46 OOM smaller", and that the N = 100 data across the sweep "are ... Galerkin upper bounds rather than near-continuum values". His ancillary sweep at c = 23 (`papers/2605.20224/anc/results_N_sweep_c23.json`) shows the same fall of the ratio with N: 15584.8, 11024.6, 9740.0, 9267.7, 9097.6, 9051.6 at N = 40, 60, 80, 100, 120, 140.
- The project's stored runs `results/exp3/runs/c67_N*_fast.json` (my table: `results/noteD_referee/check3_c67_stored.txt`). Ratio (z_1 - gamma_1)/eps at c = 67: 18469.9 (N = 100), 15984.9 (120), 14021.5 (150), 13624.3 (160), 12569.4 (200), 11697.9 (280), 11387.5 (360), 11268.4 (440), 11226.8 (540), 11226.0 (N = 560, eps = 2.9785e-350, error 3.3437e-346).
- The law at c = 67: 11040 as the note has it. With the corrections of point 6 it is 11230 (norm factor, and C_1 = 1.0627 as measured at c = 50) or 11215 (norm factor, limit value of J_1, no sum S_1); `results/noteD_referee/check4_zero_law.txt`, block (d). So at N = 560 the law agrees with the project's own run to 0.03 to 0.1 percent, and at N = 100 the project reproduces Groskin's ratio to 0.1 percent.
- The author's earlier draft `writeup/paperB2_weilform.tex` (l.201) already says it: "the value at N=100 measures the matrix size, not the cut-off, and is 178 orders of magnitude above what c=67 allows", and its table of N* has a row c = 67 with N up to 960.
- One thing that should be said: at N = 100 the two eigenvalues differ by a factor 1.42 (project 1.138e-172, Groskin 7.993e-173) although the ratio agrees to 0.1 percent (18469.9 against 18488.8). Groskin cuts the archimedean term at a height T = 800; that is the likely cause (see point 15), not tested in the project's code.

**Suggested correction (how the note should treat it).** Delete "We did not compute at c = 67 and do not know the reason". Write instead that Groskin's 18489 belongs to N = 100 = 0.18 x 2 c ln c, quote his own caveat, and give the project's sweep (18470 at N = 100 falling to 11226 at N = 560) next to the law (1.10e4, or 1.12e4 with the corrected constant). This turns the "inconsistency" into a confirmation of the size rule (8) and of the law. No new run is needed.

### 3. The abstract, the introduction and equation (5) state the law with f_1 and a remainder O(1/c) for the ground state F. The evidence supports this only for the approximant k_lambda.

**Place.** Abstract l.30 ("gives F(t) ≈ Ξ(t) exp(c g(x) + f_1(x))"); Introduction l.39 ("The calculation gives F ≈ Ξ exp(c g(x) + f_1(x))"); statement (i), equation (5), l.112-116 (written for F/F(0), with "+ O(1/c)"); Section 5.5, l.225 ("By (5), F ≈ A G Ξ"); Section 7, l.395.

**What is wrong.** The calculation is for k_lambda. For the computed ground states only the term c g is confirmed. The term of order one is larger than f_1, and the difference is not seen to be O(1/c). The text under (5) says this honestly, and so does the label of (i); but the displayed equation, the abstract and the introduction do not, and a reader will quote those.

**Evidence.**
- The note's own Table 2: for the ground state the remainder after c g + f_1 at t/c = 1 is 0.00062, 0.00094, 0.00100 at c = 13, 30, 50. For the approximant it is 0.0029/13 = 0.00022 and 0.0027/50 = 0.00005. The term of order one exceeds f_1 by 19 to 21 percent at c = 50 (column 3 against column 4) and by 12 to 16 percent at c = 13 (column 5 against column 4).
- FINDINGS.md F26.6: "The second term f1 is NOT fully right ... The index read from the SHAPE of the factor is higher than the index read from the eigenvalue, by 0.5 to 1.1, also for zeta (shape 5.10 against 4) ... the statement 'F = Xi exp(c g + f1)' must be read as: g exact in the limit, f1 right in its dependence on the index, with an unexplained correction of this size." Report: `writeup/exp26_report.md`, sections 7.2 and 9.
- FINDINGS.md F30.1: with the expected index the law misses by 0.142 to 0.236 for zeta at small cut-offs; the fitted index at c = 13 is 5.71, 5.50, 5.35, 5.17 for N = 80, 120, 160, 240 (expected 4).
- My rough reading of the stored table `results/exp24/theory_helper/t3_analysis.txt` ("ln G_measured - ln G_B"): the excess of the ground state over the approximant is 0.00040, 0.00067, 0.00085, 0.00083, 0.00095 times (t/c)^2 at c = 13, 20, 30, 40, 50, and 0.00052, 0.00062 (converged in N) at c = 5, 8. Multiplied by c it rises from 0.003 to 0.047; it does not look like O(1/c). (These runs have unequal relative matrix size, see point 8, so this is an indication, not a measurement.)

**Suggested correction.** Write (5) for G_lambda (the approximant), where the O(1/c) is supported up to c = 200. Add a separate, measured statement for the ground state: ln G = c g(x) + O(1), where the O(1) term is f_1 to within about 12 to 21 percent in the stored runs and carries an unexplained extra part of about (0.5 to 1.1) x (-ln cos(p/2)) (F26.6). Change the abstract and the introduction in the same way ("gives, for the prolate approximant, ..."; "for the computed ground states the leading term is confirmed and the next term is close to f_1 but not equal to it").

### 4. "The eigenvalue settles" at N = 2 c ln c is not true, and the note never says that its eigenvalues depend on N.

**Place.** Section 6.4, l.377 ("the eigenvalue settles for N in (120,140] at c = 20 and in (900,950] at c = 100"); Table 3 (l.293-308), column "-log10 eps"; statement (v), l.137-141; "Data", l.243.

**What is wrong.** The brackets come from a criterion "within a factor 2 of the value at the largest size computed". The eigenvalue goes on falling far above 2 c ln c. The rule (8) is enough for the zeros (through the identity of point 1), not for the eigenvalue or for the shape of F.

**Evidence.**
- The earlier draft from which the brackets are taken, `writeup/paperB2_weilform.tex` l.162-166: N* is "the smallest N of the sweep such that lambda_min(c,N') <= 2 lambda_min(c,N_max)", and "we did not reach a value independent of N at any cut-off". At c = 67 it lists 2.98, 2.30, 1.94, 1.66, 1.50, 1.32 (all e-350) at N = 560, 600, 640, 720, 800, 960.
- `results/exp24/theory_helper/t4_tail.txt`: eps/delta_4 = 11.34 (c = 13, N = 240), 10.23 (N = 480); 15.36 (c = 50, N = 520), 10.80 (N = 1040). `writeup/phase2_theory_factor.md` l.234: 9.493 at c = 13, N = 1920 (ACL print 9.49). So the eigenvalues of Table 3 are 1.19 times (c = 13) and at least 1.42 times (c = 50) the values at the larger sizes.
- FINDINGS.md F26.7: "Matrix size matters more than we thought ... eps is 1.326, 1.142, 1.060, 1.014 times its limit at kappa = 4, 8, 16, 32 ... The size rule N* = 2 c ln c ... is kappa = 2: enough for the zeros, far from enough for the eigenvalue itself or for the shape to 1%."
- The note contradicts itself: l.347 says that ACL's matrix at lambda^2 = 250 "is not fully converged" at N = 4000, which is 1.45 times 2 c ln c.

**Suggested correction.** Replace "settles" by the true criterion ("comes within a factor 2 of its value at the largest size computed"). Say in (v) and in Section 6.4 that (8) is the size at which the zeros below 4 pi c are reproduced with the error eps_N C_k/(z_k F_N'^2), and that eps_N itself is still about 2 to 3 times its value at the largest sizes there (c = 50: 4.02e-258 at N = 391, 2.08e-258 at N = 520, 1.47e-258 at N = 1040; `writeup/exp28_report.md` section 7.2 and `t4_tail.txt`). Add to the caption of Table 3 that eps is the eigenvalue of the truncated matrix at the N shown, with the size of the effect.

### 5. Draft left-overs are printed in the PDF.

**Place.** l.405; bibliography (`writeup/refs.bib`, printed through `writeup/noteD_factor_law.bbl`).

**What is wrong.**
- l.405 prints "[Adapt to the journal's policy.]".
- Ten bibliography entries print the word "CHECK" with a note to the author (list in part E below).
- The entry AndrewsZenodo2026 has no title at all: it prints "Ronnie Andrews, Jr., 2026. Zenodo record ... CHECK title (not recorded in the project files)".

**Suggested correction.** Remove the bracketed sentence. Resolve each CHECK (part E says what is open in each) or replace it by a plain, honest phrase such as "not read by us; cited after [CCM]". Find the title of the Andrews record or drop the citation and quote the formula from ACL.

---

## B. SHOULD FIX

### 6. The constant of (7) lacks a factor that follows from the note's own law; the two-term value of C_1 is too small. With both, the "few percent" gap closes to 0.03 percent for c >= 13 (0.3 percent at c = 5).

**Place.** Section 5.5, l.225 ("A^2 tends to 1/(16 K_2)"); Section 6.2, l.316 ("At the smaller cut-offs the two differ by a few percent") and l.318 ("that is without the sum S_1"; "it tends to 1.24e4").

**What is wrong.** (a) Norm. With F = A G Xi and G^2 = exp(t^2/(8 pi c)) at low heights, the condition (1/2 pi) int F^2 = 1 gives A^2 = 1/(16 K_2 (1 + <t^2>/(8 pi c))), not 1/(16 K_2). So the constant of (7) is 16 K_2 (1 + <t^2>/(8 pi c)). (b) J_1. The two-term series 1 + <t^2>/gamma_1^2 = 1.0511 is not accurate at the first zero; the exact J_1 is 1.0661 (c = 13), 1.0625 (c = 50), with limit 1.06131. (c) The text blames the missing 3 to 5 percent on the sum S_1. At c = 13 the three parts are: norm +3.1 percent, exact J_1 +1.4 percent, S_1 +0.35 percent.

**Evidence.** `results/noteD_referee/check4_zero_law.txt`, block (d): law as in the note / measured ratio = 0.881, 0.926, 0.952, 0.966, 0.975, 0.979, 0.981 at c = 5 to 50; with the measured C_1 and the norm factor: 1.0033, 1.0011, 0.9997, 1.0001, 1.0001, 1.0000, 1.0000. Example c = 13: 0.31975 x 1.0698 x 0.9879 x 1.0312 = 0.3485, measured K = 0.3485. Block (c): limit of J_1 = 1.0613126 (quadrature), confirmed by the stored vectors (`check5_moment.txt`: J_1 - 1.06131 = 0.0048, 0.0030, 0.0020, 0.0015, 0.0012 at c = 13, 20, 30, 40, 50, that is about 0.06/c). Limit of the ratio for large c: 12557, not 12436. FINDINGS.md F26.3 has the norm factor ("K = N2 C_1 (1 + <t^2>/(8 pi c) + ...)"), as measured; it is in fact derived by the two lines above.

**Suggested correction.** Put the factor (1 + <t^2>/(8 pi c)) into (7) with its two-line derivation; use the exact J_k; say "1.26e4" for the limit; replace "differ by a few percent" by the agreement to four digits. The effect on Table 4 is 0.005 digit, so the table stands.

### 7. C_k is defined in two ways, and the integral that defines <t^2> does not converge for a finite matrix.

**Place.** Statement (iii), l.129 (C_k = 1 + <t^2>/gamma_k^2 + S_k; "<t^2> = (1/2 pi) int t^2 F^2 dt"); Section 5.5, l.216 and l.223 (C_k = J_k + S_k, J_k = 1 + <t^2>/z_k^2 + ..., "The series for J_k is asymptotic").

**What is wrong.** (iii) and (15) do not give the same C_k (gamma_k against z_k is harmless; two terms against the full J_k is not, see point 6). And for large t, F(t) behaves like 2 sin(tL/2) (sum_j xi_j)/(sqrt L t), so t^2 F^2 is not integrable unless sum_j xi_j = 0.

**Evidence.** `results/noteD_referee/check5_moment.txt`, from the stored vectors in `results/exp19/runs/`: sum_j xi_j = 1.5e-8 (c = 5), 5.0e-16 (c = 8), 5.3e-29 (c = 13), 1.5e-47 (c = 20): small, about 5 to 13 times sqrt(eps), but not zero. The lattice sum sum_j xi_j^2 tau_j^2 is finite: 12.157, 11.321, 10.856, 10.617, 10.476, 10.407, 10.366 at c = 5 to 50; it tends to 10.2076 roughly like 10.2076 + 8/c.

**Suggested correction.** Define J_k = sum_j xi_j^2 z_k^2/(z_k^2 - tau_j^2) (exact, finite) and <t^2> = sum_j xi_j^2 tau_j^2, and say that 1 + <t^2>/gamma_k^2 with 10.2076 is the approximation used in Table 4 (good to 0.005 digit there). Use one definition of C_k in (iii) and in (15).

### 8. Table 2 compares ground states of different relative matrix size, so "the remainder does not fall with c" is not a clean statement about c.

**Place.** Table 2 and its caption, l.270-285; l.287 ("this remainder does not fall with c in our range"); l.289.

**What is wrong.** The three ground-state columns use N = 480, 560, 1040 at c = 13, 30, 50, that is N/(c ln c) = 14.4, 5.5, 5.3. The caption does not give N. The remainder depends on N (the note says so two paragraphs later), so part of the rise from c = 13 to c = 30, 50 is the matrix size.

**Evidence.** `results/exp24/theory_helper/t3_analysis.txt`, last block: at c = 13 the remainder at t/c = 1 is 0.00062 at N = 480 and 0.00078 at N = 240. `writeup/exp26_report.md` section 6.1: the fitted index is 0.51, 0.26, 0.12, 0.03 too high at N/(d ln c) = 4, 8, 16, 32.

**Suggested correction.** Give N (or N/(c ln c)) for each column in the caption, and say that the comparison across c is at unequal relative size, so that the data show neither a fall nor a rise with c.

### 9. "A factor of at most 1.4 in the error of a zero" uses Table 2 (N = 1040) for zeros computed at N = 520.

**Place.** Section 6.2, l.320; also l.287 ("at most 0.16 for x <= 0.8 and c >= 13").

**Evidence.** `results/noteD_referee/check4_zero_law.txt`, block (e), c = 50, N = 520, law (7) with the measured C_k: measured/law = 0.954 (x = 0.376), 0.835 (0.631), 0.739 (0.749), 0.686 (0.798), 0.597 (0.862). At x = 0.798 the factor is 1/0.686 = 1.46, which is a remainder of 0.19 in ln G, not 0.16.

**Suggested correction.** Write "a factor of about 1.5 at x = 0.8 (N = 520)", and say that the figure 0.16 is for the largest matrices only.

### 10. "f_1 is right to within about 5 to 20 percent" does not match the note's own table.

**Place.** Section 7, l.395.

**Evidence.** Table 2: (column 3 - f_1)/f_1 at c = 50 is 19 to 21 percent; from the c = 13 column it is 12 to 16 percent. No number in the note gives 5 percent; the nearest is the difference to the approximant at c = 13, N = 1920 (0.00027/0.0052 = 5 percent), which is a different quantity.

**Suggested correction.** Write "the term of order one exceeds f_1 by 12 to 21 percent in our runs".

### 11. Two claims in the abstract are stronger than the body.

**Place.** Abstract l.30; Introduction l.39.

**What is wrong.** (a) "this gives the error of every zero with its constant": the constant C_k is known only for low zeros. It grows to 2 to 3.7 towards the edge (Table 3), and the note says "We have no formula for it" (l.320). (b) "reproduced to 0.05 digit with no fitted parameter": true as arithmetic (my recomputation: differences -0.001, -0.002, -0.000, -0.003, +0.004, -0.001, +0.008, +0.011, +0.051), but Section 6.3 itself says that at the last entry a neglected term (S_k, about -0.15 digit) and an unexplained factor act against each other, and that the test is weak for f_1 (0.45 digit at the last entry, at most 0.16 elsewhere).

**Suggested correction.** (a) "the error of every zero up to a slowly growing factor C_k, known for the low zeros and measured for the others". (b) Add "(0.15 digit at the highest entry once the neglected sum is counted)".

### 12. The paragraph on lambda^2 = 256 rests on an unsourced check and is overtaken by experiment 28.

**Place.** Section 6.3, l.353.

**What is wrong.** (a) "The first ten zeros agree to 0.02 digit": only three printed values of ACL lie among the first ten (k = 1, 2, 10). (b) The c = 40 check (0.53 N*, losses 0.05, 0.18, 0.41, gone at 1.36 N*) and its scaling (0.3, 0.9, 1.7, 2.6) are in no result file; the source comment (l.531-534) says "FIND F24.5 ONLY". (c) "Our reading of the drift differs, and we state both ... The present data do not decide": FINDINGS F28.5 decides it. ACL's sentence is exactly right in the form of point 1; the drift is the changed shape of F_N below 2 c ln c. (d) N* is used here without a definition.

**Evidence.** My recomputation of the drift (`check4_zero_law.txt`, block (b)): excess of the simplest law over ACL = -0.00, -0.02, +0.02 at k = 1, 2, 10 and +0.39, +1.13, +2.10, +3.30 at k = 50, 100, 150, 200 (agrees with the note). F28.5 and `writeup/exp28_report.md` section 7.5: prediction 0.41, 1.12, 2.07, 3.24 from the measured shape effect at N = 0.53 N*, c = 20 to 50.

**Suggested correction.** Replace the c = 40 scaling by the stored result of experiment 28 (with its limits: an extrapolation by a factor 5 in c), drop "Identity (15) holds for N = infinity", say "the three printed values among the first ten zeros", and say that ACL's sentence and the drift are both right.

### 13. "Every number below is in the repository" is not accurate.

**Place.** Section 6, "Data", l.243; also l.403 ("All code and all numbers are in the project repository").

**Evidence.** By the note's own list (l.416-548): the c = 40 check and the lambda^2 = 256 comparison are "FIND F24.5 ONLY (no result file stores this)"; the values 11040 and 12436 are "COMPUTED FOR THIS NOTE, NOT STORED IN THE REPOSITORY" (the two scripts are now in `results/exp24/`, without stored outputs; the comment still says they are "in the scratch folder of the writing helper"); "150 digits or more" for the recurrence (l.177) has a script (`results/exp24/theory_helper/t2_recurrence_check.py`) but no stored output.

**Suggested correction.** Store the outputs (my `check4_zero_law.txt` already holds the lambda^2 = 256 and c = 67 numbers), or soften the sentence to "every number is in the repository or can be reproduced with the scripts named there".

### 14. Wording about Oviedo Briones: "later proved" and "proved".

**Place.** Abstract l.30 ("in December 2026 Oviedo Briones proved the same curve"); Introduction l.41 ("was later proved"); Section 3, l.93-95.

**What is wrong.** (a) "Later" can be read as a claim that the project came first. In the public record the order is the other way: his version 1.0 is dated 17/18 December, the project's repository 24 December (the note says this correctly at l.95). (b) "Proved" is said without reserve of a preprint that says of itself "The work has not yet been reviewed by a human expert", that the project read only in part, and whose statement for zeta is conditional with "a last check of some terms" pending.

**Suggested correction.** "Oviedo Briones (Zenodo, 17 to 21 December 2026, not reviewed) states a proof of the same curve for a product over a selected set of points"; drop "later" or replace it by the dates.

### 15. The paragraph "Osman and Groskin" gives Groskin's ratio without its matrix size and date, and treats the two tables as independent.

**Place.** Section 3, l.73; Section 6.2, l.318.

**What is wrong.** (a) Groskin's arXiv:2605.20224 has version 1 of 13 May 2026 and version 4 of 14 August 2026 (`writeup/reference_check.md` l.34); the copy in `papers/2605.20224/` is the later one (it has a "Note added (2026 August)"). The note gives no date or version for it, in the text or in the bibliography, and names Osman first. (b) The quoted range "6999 at c = 13 to 18489 at c = 67" is for N = 100, T = 800 throughout (see point 2). (c) The two tables are not independent. Osman's value at c = 23, 9097.646, is the N = 120, T = 400 entry 9097.646419 of Groskin's ancillary file `papers/2605.20224/anc/results_N_sweep_c23.json`, digit for digit, and Groskin's paper says so itself (`main.tex` l.2459): "M. Osman reports agreement in every printed digit of the c=23 row ..., measured with his own harness". (d) "Osman reports 7005.193 (N = 100)" suggests that the difference to the project's 6996 is the matrix size. It is not: at N = 100 the project gets 6992.37 (FINDINGS F28.6; `writeup/exp28_report.md` l.155-163), 0.18 percent below Osman. The cause is very likely their cut-off T of the archimedean term. At c = 13, N = 100 the ratio is 6992.37 with no cut-off (project), 6998.8 at T = 800 (Groskin, `papers/2605.20224/anc/results_15pt_T800.json`) and 7005.193 (Osman; T = 400 is my inference from his agreement with Groskin's T = 400 file at c = 23). The two gaps, 6.4 and 12.8, are in the ratio 1 to 2, as for a correction proportional to 1/T. The eigenvalues differ much more than the ratio: 3.721e-59 (project) against 2.865e-59 (Groskin, T = 800) at c = 13, N = 100.

**Suggested correction.** Give Groskin's dates and version, N and T; say that Osman's and Groskin's numbers agree with each other by Groskin's own account; state the 0.11 to 0.18 percent gap to the project's values, with the cut-off T as the likely cause (three numbers, no test with a cut-off in the project's own code).

### 16. Durmagambetov: the object is not the plain ground state, and the reading of "0.021" needs a caveat.

**Place.** Section 3, l.87.

**What is wrong.** By `writeup/lit_update_dec24.md` the abstract speaks of the extremal vector of a "lower form" at one window (a = 1.82), not of the CCM ground state; the note does not say so. The symbol F_z is not defined in what was read, and the letter c in "c - beta gamma^2" is his constant, not the cut-off. The match 0.021 against 1/(16 pi) = 0.0199 (5 percent off) is the note's reading of an abstract.

**Suggested correction.** Add "for the extremal vector of a related form, at one window", "(his c is a constant)", and "if F_z is the residue of 1/F, as we assume". A person should open the full text in a browser before the note is sent out (the site refuses automated reading).

### 17. Missing credit in three places.

**Place.** Section 3, "The matrix size", l.97; "The construction and the lowest eigenvalue", l.69.

**What is missing.** (a) Batista de Souza's own choice of size, recorded in `writeup/novelty_exp24.md` l.85: "we used a smaller basis, N ≈ 2.6 λ² log λ² (ceiling 2πN/L ≈ 1.3 t*)". With t* = 4 pi lambda^2 this is one line away from (8): ceiling = edge means N = 2 lambda^2 log lambda^2. He does not state it as a rule, so the note's "not found" (l.101) is true, but a reader of his paper will see (8) as implicit there. It is public since 1 December and belongs next to (8). (b) Carachalios and Fox (Zenodo 10.5281/zenodo.25000137, 9 December 2026: QW(k_lambda,k_lambda) = (2C* + o(1)) delta_4 log lambda) in the paragraph on the eigenvalue. (c) ACL's own statement that eps/(delta_4 log lambda) "stays between 4.9 and 8.8, without upward trend" (`writeup/novelty_exp19.md` l.97), which is more telling than the range 7 to 19.

**Suggested correction.** Add the three items, each with one sentence.

### 18. The sentence on the Riemann hypothesis is attributed and hedged, but a doubting reader needs four more things.

**Place.** Section 3, l.99.

**What is good.** It names the source, gives the dates, and says "we have not checked it"; the statements of Section 5.5 stay conditional.

**What is missing.** (a) Which statements use the hypothesis: only the sum rule as a sum of squares and the sign in Section 5.5. (b) That nothing in the note depends on the formal proof, and that no written, refereed proof was found (FINDINGS.md, Phase 3 literature update: "no journal paper was found"). (c) The project's own file records that an arXiv abstract (Schiller, 2611.37492) mentions "A critique by Nielsen", which the project has not read (`writeup/lit_update_dec24.md` l.380, l.393). A reader who knows of it will ask. (d) "certified by them" is a paraphrase; quote the statement.

**Suggested correction.** One neutral sentence, for example: "A formal proof in Lean was announced on 20 November 2026 and endorsed in a joint statement of the Lean FRO and the Mathlib Initiative [ref]; we have not checked it, we know of no refereed account, and nothing in this note depends on it: where the hypothesis is used we say so."

### 19. Statement (iv): "and not beyond" has no criterion, and the data pass 4 pi c slightly.

**Place.** Statement (iv), l.135.

**Evidence.** Table 3: the error first exceeds half the gap at x = 1.032, 1.035, 1.005, 1.004 for c = 8, 13, 40, 50, that is above 4 pi c. With the 1 percent criterion the end is at 0.76 to 0.97 of 4 pi c (Table 5).

**Suggested correction.** "The exponent vanishes at x = 1; with the criteria of Section 6.4 the zeros are lost between 0.76 and 1.04 times 4 pi c."

### 20. Table 5: the "law" column uses a fitted growth of C_k that is not specified.

**Place.** Table 5 caption, l.372; l.375.

**What is wrong.** The form and the number of fitted parameters are not given, and the fit was made on the same seven runs that the column is compared with. FINDINGS F28.4 names it (1 + s^2/(S^2 - s^2), s = gamma/c, S = 16) and calls it "only a rough picture".

**Suggested correction.** Give the form and S = 16, say that it was fitted on these runs, and that "exactly at five of the seven cut-offs" is therefore not an independent test.

### 21. Symbols used without definition.

**Place.** N* (l.97, l.353; a loose definition only at the second use). T(4 pi c) (l.231, Table 5): the tail function T is never written down; there is only "the squared tail 2 sum_{j>n} xi_j^2" in words. K is defined only inside the caption of Table 3 and is then used in the text (l.316, l.320, and as "the constant 0.345" at l.353).

**Suggested correction.** Define N*(c) (and with which criterion, see point 4), T(s) = 2 sum over tau_j > s of xi_j^2, and K once in Section 2 or 4.

### 22. Internal notes in the source would become public with an arXiv upload.

**Place.** l.379-389 (comment block "PLACE FOR LATER SECTIONS", naming internal files); l.416-548 (the NUMBER -> FILE list, with the stale remark at l.505-512 about "the scratch folder of the writing helper").

**Suggested correction.** arXiv publishes the TeX source. Remove both blocks from the file that is uploaded; keep the list as a separate file in the repository and correct the stale remark (the scripts are in `results/exp24/`).

---

## C. MINOR

23. **l.229, "Lambda between 1.6 and 2.7".** `results/exp24/theory_helper/t4_zeros.txt` gives 2.8 at c = 5 (values 2.8, 2.2, 1.8, 2.7, 2.2, 1.9, 1.6 for c = 5 to 50). The range 1.6 to 2.7 holds for c from 8 to 50, as the theory report says. Write "1.6 to 2.8", or add "for c >= 8".

24. **Figure 1.** The panel titles and labels are informal plain text ("pi x^2", "ln(factor)/c", "The method ends at height 4 pi c"); in the middle panel the lines are hidden under the dots. The caption uses the constant 0.35, Section 6.3 uses 0.345, Table 3 gives K = 0.342 to 0.352: say once which is used where.

25. **Clashing notation.** chi_4 (l.69: eigenvalue of the truncated Fourier transform) and chi_n (equation (10): eigenvalue of the differential equation). S_0, S_1 (l.196: WKB) and S_k, "S_1" (l.318: sum over zeros). C_n (equation (13)) and C_k. k (Riemann's function), k (index), K, K_2, kappa_c. G_lambda of the note (factor of the approximant) and G_lambda in the Blum quotation (factor of the ground state), l.75.

26. **Foreign symbols inside quotations** (l.77-79): the rStation papers' L (= log lambda, half of the note's L, as l.69 implies), lambda, F, T*, Q(c), mu_1, epsilon_k (their error of a zero; the note's epsilon is the eigenvalue). Add a short key, as was done for d and u.

27. **Bibliography style.** rStation80 cites version 1 only, but version 3 is quoted at l.79. Groskin2026 has no date or version. "UNREFEREED" is printed in capitals in 11 entries; say it once in the text (as l.67 does) or use lower case. Carachalios is given as "I." (Zenodo: Ioannis); ACL as "R. Andrews, ... A. La Gatta".

28. **Labels.** In (iii), l.129, "In particular z_k > gamma_k" has no label; it follows from C_k > 0, which is measured (Section 5.5 says so). In Section 5.7, l.235, the list of exact items should include (15) ("exact under the Riemann hypothesis, for every N; public").

29. **l.349, the exponent 1.9 of ACL.** The explanation is only qualitative. From the note's own Table 4 the law gives an effective exponent 2 x 242.38/254.73 = 1.90 between the 1st and the 200th zero at lambda^2 = 250, and 1.52 over the whole table. Say so, and say that the fitted exponent depends on the range.

30. **l.314, Chehda.** His -1.44 at the 36th zero against the note's 1.412 differs by 2 percent; the note prints both without comment. If the reason is the size (N = 80 against 240; C_k depends on N although the identity is exact), say so; if not known, say that.

31. **l.177, "they agree to 150 digits or more".** Not traceable to a stored output (script only). I confirmed the recurrence by hand and to 58 digits (`check1_formulas.txt`); I could not check the figure 150.

32. **Title page and wording.** "Draft of 24 December 2026" (l.24). A personal e-mail address is printed (l.23): confirm that this is wanted. "our lab log" (l.95): say "our project log (FINDINGS.md in the repository)".

33. **Further sources the project knows but the note does not cite:** Farinez (Zenodo 24702833/24702847; sum rule, enclosures of the first three zeros) and Botha (Zenodo 23834265; edge and tail, abstract only). Optional.

---

## D. Numbers: what could not be traced, and what disagrees

**Not traceable to a result file** (all in FINDINGS or in a report only):

| Number | Place | Status |
|---|---|---|
| c = 40 check: 0.53 N*, 0.05 / 0.18 / 0.41, 1.36 N*; scaling 0.3 / 0.9 / 1.7 / 2.6 | l.353 | FINDINGS F24.5 only; not recomputed by me (needs ground states) |
| lambda^2 = 256: 0.02 digit; 0.39, 1.13, 2.10, 3.30 | l.353 | FINDINGS F24.5 only; recomputed by me, agree (`check4_zero_law.txt`) |
| law 1.10e4 at c = 67; limit 1.24e4 | l.318 | scripts only; recomputed, 11040 agrees; the limit should be 1.26e4 (point 6) |
| "150 digits or more" | l.177 | script only; not confirmed beyond 58 digits |
| "about 0.15" digit from S_k at the last ACL entry | l.347 | an estimate; consistent with F28.4 (T = 0.41 to 0.45 at x = 0.7, i.e. 0.15 digit) |

**Disagreements** (note / file):

| Note | File value | File |
|---|---|---|
| Lambda 1.6 to 2.7 (l.229) | 1.6 to 2.8 | `results/exp24/theory_helper/t4_zeros.txt` |
| factor at most 1.4 (l.320) | 1.46 at x = 0.798, N = 520 | `results/noteD_referee/check4_zero_law.txt` (e) |
| limit 1.24e4 (l.318) | 1.26e4 (12557) | `check4_zero_law.txt` (c) |
| 5 to 20 percent (l.395) | 12 to 21 percent | Table 2 of the note; `t3_analysis.txt` |
| constant 0.35 (Fig. 1) / 0.345 (l.353) | K = 0.342 to 0.352 | Table 3 |
| "the eigenvalue settles" (l.377) | factor 2 criterion; still falling | `writeup/paperB2_weilform.tex` l.162-166 |
| "We did not compute at c = 67" (l.318) | stored runs at ten sizes | `results/exp3/runs/c67_N*_fast.json` |
| identity "for N = infinity only" (l.398) | exact for every N | FINDINGS F28.3 |

**Conflicts with experiments 26, 28, 30, in one list.** F28.3 and F28.5 against l.212, 223, 237, 314, 353, 398 (points 1, 12). F26.6 and F30.1 against the abstract, the introduction and equation (5) (point 3). F26.7 against l.377, Table 3 and (v) (point 4). F26.3 is missing from the note (point 6). F28.6 is missing from l.318 (point 15). No conflict: F28.2 and F28.4 with l.223 and l.320 ("the sum is carried by the zeros near and above 4 pi c"; no formula for the growth of C_k); F30.2 (a function with no Euler product has the same factor) supports "zeta drops out of the factor" (l.152).

---

## E. Bibliography entries marked CHECK: what is unverified in each

| Entry | Printed note | What is open |
|---|---|---|
| CCM2025 | "CHECK editors of the volume" | Editors unknown. Volume, pages 39-76, year 2026 come from a Crossref record (`writeup/reference_check.md` l.31), not from the publisher's page. |
| AndrewsConnesLaGatta2026 | "CHECK given names and full text" | Given names of two authors. The TeX source was read (`writeup/novelty_exp19.md` l.227), so "full text" is stale. |
| Fuchs1964 | "CHECK: not read" | Not read; known through CCM. I confirmed that the constant in the note is the one printed in the CCM source (`papers/2511.22755/mc2arXiv.tex`) and that it agrees with a direct computation of delta_4 (ratio 0.905 at c = 13, 0.958 at c = 30, tending to 1). Volume and pages not verified. |
| ConnesKastoris2026 | "CHECK given name; read in part" | Given name; only part of the text read. |
| Groskin2026b | "CHECK full text" | The note says "abstract read"; `writeup/novelty_exp19.md` l.227 lists 2607.02828 among TeX sources read. Settle which, and for which version. |
| Durmagambetov2026a | "CHECK given name and full text" | Full text never read (site refuses automated access). Needs a person. See point 16. |
| AndrewsZenodo2026 | "CHECK title" | No title in the entry at all. |
| CCMprolate2024 | "CHECK: publication data second-hand; read in part" | Journal data not verified; read in part. |
| Slepian1965 | "CHECK: not read" | Not read. |
| Dunster2017 | "CHECK: not read; publication data second-hand" | Not read; no page numbers. |

---

## F. Checked and correct

**Mathematics** (by hand and with `results/noteD_referee/check1_formulas.py`, `check2_prolate.py`; outputs in the `.txt` files of the same names).

- Series of g: pi x^2 + (pi/12) x^4 + (pi/40) x^6. g(1) = pi^2 - 2 pi (difference 5e-41).
- f_1 = (13/16) x^2 + O(x^4) (next coefficient 0.3359).
- Identity (6): 4 pi + 2 g - 2 pi^2 x = 2 H_2(2x) = 4 pi (sqrt(1-x^2) - x arccos x); H_2(0) = 2 pi; g = H_2(2x) - H_2(0) + pi^2 x (to 1e-40).
- 1/(16 pi) = 0.0198944; 1/(3072 pi^3) = 1.04985e-5.
- 16 K_2 = (1/2 pi) int Xi^2 = 0.319751812; K_2 = 0.01998448825 (two ways); <t^2> for Riemann's k = 10.20756475; the transform of k is Xi/4; M[h](w) = (1/4)(w(w-1)/2) pi^(-w/2) Gamma(w/2).
- Formula (1) for F; F(tau_j) = (-1)^j sqrt(L) xi_j; (1/2 pi) int F^2 = 1; the formula for G on the lattice.
- Proposition 1 and its proof (by hand; numerical residual at most 4e-59 at c = 2 and 5, n = 0 and 4, off and on the critical line).
- The characteristic equation (12), its roots, the discriminant, the Hermite limit 2ix, and the step to d ln G/dt = (1/2) arcsin x and ln G = c g. Root check at c = 20, x = 0.9, n = 0: I get 1.6235 + 0.7317 i against rho_+ = 1.6200 + 0.7846 i (the note: 1.623 + 0.732 i; 1.620 + 0.785 i).
- The WKB form (13), the saddle point, the second derivative, the cancellation of the phases, formula (14) as a formal result. Numerically c x (ln|m_n/m_n^H| - c g - f_1) is the same at c = 5, 8, 20 (n = 0: 0.0081, 0.0079, 0.0077 at t/c = 4; n = 4: -0.0718, -0.0721, -0.0721), so the remainder of (14) is O(1/c).
- The constant of delta_4: it is the one printed by CCM; direct computation gives delta_4 = 2.4855e-60 at c = 13 and 1.8921e-151 at c = 30.
- Identity (15): both sides, the factor 2 z_k, the sign, and the first-order step (by hand). It is exact for every N (point 1).
- The edge: sin(theta) - theta cos(theta) = theta^3/3; (2 pi)^(1/3) (3 x 2.3)^(2/3) = 6.69; the tail exponent in Section 5.6.
- Oviedo Briones' profile in the note's variables, P(t) = c g(x) - pi t/4.
- 2 c ln c = 10 c at c = e^5 = 148.4; 2 x 250 x ln 250 = 2760.7; 2 x 256 x ln 256 = 2839.1; 2 pi x 1500/ln 256 = 1699.6.

**Numbers** (traced to the file named, or recomputed).

- Table 1, all entries; "at most 0.00032 for x <= 0.90"; 0.0032 at x = 0.95 (`results/exp24/summary.json`).
- Table 2, all entries (`results/exp24/theory_helper/t3_analysis.txt`, `t4_largec.txt`); the column f_1 recomputed; "five sixths"; window against all u: 0.0002 up to t/c = 10 for c >= 13.
- Taylor coefficients 0.019896 and 1.052e-5 (`t1_fit.txt`); kappa_c: 0.00052, 0.00062, 0.00079 to 0.00027 (`writeup/phase2_theory_factor.md`).
- Table 3, all entries (`t4_zero_law_a..d.txt`, `t4_predict.txt`, `summary.json`); the counts of zeros 14 to 361; working precision 1024 to 4096 bits (`results/exp24/runs/*.json`); the sizes are above 2 c ln c.
- Identity check 1.28056 / 1.28056 and 1.83474 / 1.83463; C_36 = 1.412 (`t4_zero_law_full.txt`).
- Ratio 6996 at c = 13 (6995.998) and 1.08e4 at c = 50 (10803.6) from the run files; law values 6663, 7735, 8137, 8767 (95.1 to 96.4 percent of Osman's); 0.31975 x 1.0627 = 0.340.
- Table 4, all nine rows and all four columns recomputed independently (`check4_zero_law.txt`, block (a)): span 1127.90 digits; worst difference +0.051; 16.6 and 350 digits; f_1 gives 0.447 digit at the last entry and 0.158 at the one before; 1.205e4; ln G = 12.5 at the 200th zero; 13.0, 6.9, 3.1 digits near the edge.
- lambda^2 = 256: 1190.12, 1186.52, 1168.92, 1109.37, 1049.08, 996.59, 947.45 and the drift 0.39, 1.13, 2.10, 3.30.
- Table 5 (`t4_predict.txt`, `t4_tail.txt`, `t4_zeros.txt`); 0.46 to 0.75 and 0.37 to 0.70 at half size; n*/(2 c ln c) = 0.870 to 0.997; 3111.9.
- eps/delta_4 between 7 and 19 for ACL (`writeup/novelty_exp19.md`).
- A commit dated 24 December 2026, 21:29 +0530, exists in the local git history (as the source comment says). That it is public on the remote was not checked (no web access).

**Quotations and credit.** All quotations of Section 3 agree with the project's checked records (rStation 80 versions 1 and 3, rStation 81, ACL, Osman, Groskin, Blum, Durmagambetov's abstract, Chehda, Bieg, Batista de Souza, Oviedo Briones, Connes-Kastoris, Carachalios, Andrews, the Lean statement). From the CCM source: Theorem 5.10, Lemma 7.1 and Lemma 7.3 are numbered as cited; the constant of delta_4 is in the proof of Lemma 7.2; "educated guess" is there. The statement that g is not new, and the comparison with H_2, are fair to rStation 80/81.

**Labels.** [exact] is right for (6), g(1), the recurrence, formula (1), the constant 1/4 and the scaling of the Mellin transform. [heuristic] is right for Sections 5.3, 5.4, 5.6. [public] is right for the identity (15) and the sign. [measured] is right for Lambda, T(4 pi c)/eps and S_k >= 0. The one wrong label is "formal" for the use of (15) at finite N (point 1); the one misleading display is (5) (point 3).

**Presentation.** No unresolved reference ("??") in the PDF. No machine-specific path in the source or in `results/exp24/`. The program does stop when the lowest eigenvalue is not shown to be simple and even (`src/zv/ccm.py`).

---

## G. Files of this review

- `results/noteD_referee/check1_formulas.py`, `.txt`: closed forms, constants, recurrence.
- `results/noteD_referee/check2_prolate.py`, `.txt`: prolate functions, delta_4, formula (14), root check.
- `results/noteD_referee/check3_c67_stored.txt`: the project's stored runs at c = 67.
- `results/noteD_referee/check4_zero_law.py`, `.txt`: Table 4, lambda^2 = 256, limits, first-zero constant, c = 50 against the law.
- `results/noteD_referee/check5_moment.py`, `.txt`: sum of xi_j, the lattice moment, exact J_1.

---

## H. The three weakest places of the note (my judgement)

1. **Everything about the finite matrix** (points 1, 2, 4, 12). The note treats the truncation as an unknown extra term in the identity. The project's own later results show that the identity is exact at every size, that the size acts only through the eigenvalue eps_N and the shape of F_N, that the eigenvalue never "settles", and that Groskin's value at c = 67 is a small-matrix value. A specialist who knows Groskin's or Chehda's paper will see this at once.

2. **The step from the approximant to the true ground state beyond the leading term** (points 3, 8, 9, 10). f_1 and the remainder O(1/c) are supported for k_lambda only. For the computed ground states the term of order one is 12 to 21 percent larger than f_1, the cause is not known, and the table that shows it mixes matrix sizes. The abstract, the introduction and the displayed law do not say this.

3. **The constant C_k and the headline test** (points 6, 7, 11, 20). The law gives "the error of every zero with its constant" only for low zeros: C_k grows to 2 to 3.7 with no formula, and it is fitted where the edge is predicted. The constant 16 K_2 lacks a factor that the note's own law gives. The "0.05 digit" of the abstract is true, but it is not sensitive to f_1 and at the highest entry it rests on two neglected terms that partly cancel.
