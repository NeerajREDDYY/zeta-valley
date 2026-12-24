# Sources of the numbers in `noteD_factor_law.tex`

One line per table or number: where it is stored, and the script that made it. Paths are from the project root.
Section, table and finding numbers are those of the PDF built on 25 December 2026.

Marks used below:

- **ARITH**: plain arithmetic from numbers already in the note or in the named file (no new computation of eigenvectors).
- **RE-RUN**: produced by running the named small script again; its printed output is not stored in the repository.
- **LOG**: the number is stored only in the project log `FINDINGS.md` or in a report under `writeup/`, not in a separate result file.

Abbreviations: `TH/` = `results/exp24/theory_helper/`, `T25/` = `results/exp25_theory/`, `REF/` = `results/noteD_referee/`,
`P3` = `writeup/phase3_proofs.md`, `QC` = `writeup/quote_check_phase2.md`, `NOV24` = `writeup/novelty_exp24.md`,
`LIT24` = `writeup/lit_update_dec24.md`, `LIT26` = `writeup/lit_check_exp26_30.md`, `R26` … `R31` = `writeup/exp26_report.md` … `writeup/exp31_report.md`.

The abstract, the Introduction, Section 4 (list of statements), Section 10 (summary) and Section 11 repeat numbers of the later sections; they are listed where they first appear with their data.

## Section 2 (setting)

- N_2 = 0.3197518, <t^2> = 10.20756 — `TH/t4_acl_check.txt` (0.31975181, 10.207565; script `TH/t4_acl_check.py`); again `T25/t9_norm.txt` (`T25/t9_norm.py`).
- Taylor coefficients of g; g(1) = pi^2 - 2 pi — closed form; `results/exp24/summary.json` (fields `g_at_1`, `pi2_minus_2pi`).
- Factor of k_lambda (window only) against G^P: at most 0.0002 in the logarithm up to t/c = 10, c >= 13 — `TH/t3_analysis.txt` (models A and B; `TH/t3_analysis.py`), `writeup/phase2_theory_factor.md` part (c).

## Section 3 and Appendix A (earlier work)

- All dates, versions, titles, identifiers — `QC` section 3 (table of sources); for the sources found on 24 and 25 December: `LIT24` and `LIT26`.
- ACL quotations (signs, 1.2e4, exponent 1.9, 3050 and 3110, "factor close to one", N about 10 lambda^2) — `NOV24` 3.7; `QC` items A17 to A25, B38 to B43.
- ACL: eps/delta_4 between 7 and 19; "stays between 4.9 and 8.8, without upward trend" — `writeup/novelty_exp19.md`; `writeup/noteD_referee_report.md` point 17.
- ACL counts 134, 93, 72 beyond the lattice; density "close to L/2pi = 0.88" — `LIT26` section C8a.
- ACL and Carachalios: pairing of the eigenvalues with delta_4j, delta_(4j+2) — `LIT24` section 3.6; `P3` Part B.
- Fuchs formula for delta_4 — `writeup/novelty_exp19.md` (as used in CCM, Lemma 7.2).
- Connes–Kastoris bound, 7 December 2026 — `writeup/phase2_lit_random.md`; `QC` line 70; `NOV24`.
- rStation 81 title; papers 83, 84 (titles, versions, quoted bounds) — `LIT26` section C1 (lines 54–55); paper 85 — `LIT26` section C3 (line 133).
- Carachalios (quotation "No lower bound is proved …") — `LIT24` section 3.6. Carachalios–Fox ((2C* + o(1)) delta_4 log lambda) — `LIT24` line 217; `QC` line 99.
- rStation 80 and 81 quotations (Conjecture 4.2, "after the fact", "4–8.4%", "Neither the −9L term …", Proposition 2, "upper bound on lambda* only", Lemma 3.1) — `NOV24` 3.1, 3.2; `QC` items B1 to B17; `LIT26` section C8a.
- rStation 80 version 3: equations (2.1), (3.1), (3.2'), "0.3%", table 1.04, 1.18, 1.47, 1.77, 2.0, remark on bramble_trace — `LIT24` section 3.4 (2); `QC` item B13.
- Oviedo Briones: dates, versions, quotations, P = c g − pi t/4, "Spare zeros …", eigenvalue statement — `LIT24` section 3.1.
- Dates of our experiment (10 December 2026) and of the public repository (24 December 2026) — `FINDINGS.md` heading of Experiment 24; git log of the repository (first public commit of 24 December 2026).
- Blum quotations — `QC` correction 12, items A52 to A54. Bieg, Batista de Souza quotations — `NOV24` 3.4, 3.5; `QC` items B26 to B33. Batista de Souza "N ≈ 2.6 lambda^2 log lambda^2" — `NOV24` line 85.
- Durmagambetov abstract, beta e^(2a) ≈ 0.021 — `NOV24` 3.6; `QC` item A16. Comparison 1/(16 pi) = 0.0199 — ARITH.
- Chehda quotations and partial sums 0.538, 0.835, 0.864 — `NOV24` 3.3; `LIT26` (section on C9).
- Groskin arXiv:2607.02828 quotation — `LIT24` section 3.4 (1). Farinez — `LIT24` line 169.
- Groskin arXiv:2605.20224: "approximately 6999 at c=13 to 18489 at c=67", N = 100, T = 800, "Galerkin upper bounds …" — `NOV24` 3.8; `QC` item B45; `writeup/noteD_referee_report.md` points 2 and 15.
- Osman: 7005.193, 8052.033, 8441.326, 9097.646, matrix sizes, "Nothing here is proved", counts "0, 1, 2, 3, 4" — `LIT24` section 3.3.
- Luekens quotations (sections 2.4, 3.3, 9) — `LIT26` sections C1 (characters) and C4 (matrix size); checked word for word by the coordinator (`FINDINGS.md`, "Prior-work check").
- Andrews (Zenodo) quotation — `NOV24` 3.8 (line 118); `QC` item B47.
- Botha: edge law, tail law, kinks, quotations, credit to rStation 67 — `LIT26` section C9 and lines 436–449; `QC` line 101.
- Connes–Moscovici symbol — `LIT26` section C8b (line 400).
- rStation 80 "(9/2) ln d", C = −11.4 ± 0.3, "do not pin" — `LIT24` section 3.4b; `LIT26` section C2. rStation 68, 89 — `LIT26` section C2 (lines 80, 92).
- rStation 86 ("1.71 <= a_DH < 1.7125"), rStation 66 (L = 1.725), Ismail — `LIT26` section C6; conversion to c: 30.569 <= c < 30.723 — `LIT26`, ARITH (c = e^(2a)).
- "What we did not find": the search lists — `NOV24`, `LIT24` section 6, `LIT26` (lists of searches at the end of each part).

## Section 5 (prolate functions)

- Residuals of the recurrence below 1e-149, 1e-166, 1e-208 (c = 2, 5, 13; n = 0 to 5) — `T25/c1_exact_checks.txt` (`T25/c1_exact_checks.py`).
- a·theta = −0.300, −0.060, 0.146, 0.540, 3.07 (n = 0, c = 50) — `T25/c2_theorem1_check.txt` (`T25/c2_theorem1_check.py`); table in `P3` A7.
- chi_n expansion (DLMF 30.9.1) — cited; numerical comparison in `P3` A3.
- a·E_n(a) = 0.2506, 0.5018, 1.5065, 4.2783 (c = 50) — `T25/a2_certify_c50.txt` ("connection constant K_n", certified); `P3` Part A'.
- f_2 of the model: 0.0043 … 1.63 at x = 0.1 … 0.9 — `results/exp31/runs/prolate_rest_c*.json` and `results/exp31/summary.json` (`experiments/exp31_prolate.py`, `exp31_analysis.py`); `R31` section 3; `FINDINGS.md` F31.3.
- Table 2 (certified bounds), 626 to 1199 bits, numbers of points — `T25/a2_certify_c5.txt`, `_c13.txt`, `_c30.txt`, `_c50.txt` (`T25/a2_certify.py`).
- Certified statement 1, values 0.000086, 0.00084, 0.00282, 0.00792, 0.01445 at c = 50 — `T25/a2_certify_c50.txt`.

## Section 6 (zero-error identity)

- I_1 = 1.0661 at c = 13 against 1.0511; limit 1.0613 — `REF/check5_moment.txt` (`REF/check5_moment.py`).
- Finding 1: 1,032 zeros, 31 ground states, sizes 0.49 N* to 7.2 N*, largest difference 1.3e-11, example C_1 = 1.0698395240 = 1.0660664052 + 0.0037731188, sum rule to 7 digits — `results/exp28/summary.json`, `results/exp28/checks.json` (`experiments/exp28_analysis.py`, `exp28_checks.py`); `writeup/exp28_report.md` sections 3 to 5; `FINDINGS.md` F28.1, F28.3.
- C_k between 1.00 and 3.7 — Table 7 of the note (see Section 7).
- Table 3 (closed form against measured C_k) and Finding 2, c = 5 to 50 — `results/exp28/closed_form_check.json` (`experiments/exp28b_closed_form.py`). Note: this file has 271 zeros at c = 40 (Finding 1 has 272), hence 1,031 zeros.
- Finding 2, c = 64 and 80 (4% to 11%, 2.5% to 6%, e^(−0.036), e^(−0.020)) — `results/exp31/summary.json`; `R31` section 2; `FINDINGS.md` F31.4.
- rStation 80 table against the closed form (1.02, 1.16, 1.40, 1.63, 1.77) — `FINDINGS.md` "Prior-work check" (table, last row); ARITH from the closed form at u = 0.4 … 1.65.
- Shares below 4 pi c "3% to 14% for c >= 13" — Table 11 of the note and `results/exp28/closed_form_check.json`.
- eta "between 0.3 and 1.4 at our matrix sizes" — Table 6 of the note.

## Section 7 (true ground state)

- N* = 16.1, 33.3, 66.7, 119.8, 204.1, 295.1, 391.2 — ARITH (2 c ln c).
- Table 4 (leading term) and Finding 3 (0.00032, 0.0032) — `results/exp24/summary.json` (fields `a_factor`, `a_worst_difference_up_to_0.9`), `results/exp24/run_analysis.log` part (a) (`experiments/exp24_analysis.py`).
- A_2 = 0.019892 to 0.019906, A_4 = 1.050e-5 to 1.054e-5 — `TH/t1_fit.txt` (`TH/t1_fit.py`). Positivity of G up to t/c = 12.1 to 12.6 — `writeup/phase2_theory_factor.md` part (a); `TH/t4_zeros.txt`.
- Figure 1 — `results/exp24/fig1_one_curve.png` (`experiments/exp24_analysis.py`). The number 0.35 and "0.351 to 0.342" — `results/exp24/run_analysis.log` (ln K at the first zero); `FINDINGS.md` F24.3.
- Table 5 (term of order one): true states — `TH/t3_analysis.txt` (block "ln G_measured − c F − f1"); model columns — `TH/t3_analysis.txt` (model B), `TH/t4_largec.txt`; column f_1(x) — ARITH (closed form); N/N* = 7.2, 2.7, 2.7 — ARITH.
- "five sixths", "12% to 21%" — ARITH from Table 5.
- Finding 4 (a): shape test at c = 20, N = 1920 (0.652 to 0.661; drifts 1.58, 1.17, 0.83) — `T25/t8_shape.txt` (`T25/t8_shape.py`); `P3` T8.2.
- Finding 4 (b), (c) and Table 6 (eta by c and N; Aitken limits 0.660, 0.786, 0.644; 0.67 to 0.80) — `T25/t8_kappa_N.txt` (`T25/t8_kappa_N.py`); `P3` T8.3. Second extrapolation (0.66; 0.70 to 0.77; 0.27 to 0.32; 0.59 to 0.64; 0.65 to 0.80) — `results/exp31/summary.json`; `R31` section 3; `FINDINGS.md` F31.3 (kappa at infinite size, times 128 pi^2: ARITH).
- Table 7 (zeros, c = 5 to 50): zeros, eps, first errors, C_1, ranges of C_k, counts of resolved zeros — `results/exp24/runs/*.json`, `TH/t4_zero_law_a.txt` … `_d.txt` (`TH/t4_zero_law.py`); columns "measured", "law", I_1 — `REF/check4_zero_law.txt` part (d) (`REF/check4_zero_law.py`), `REF/check5_moment.txt`; x_(1/2) — `results/exp24/summary.json`.
- Finding 5: 0.33%, 0.11%, 0.03%; 12% to 2% — `REF/check4_zero_law.txt` part (d). T_1 between 0.0002 and 0.03 — `results/exp28/closed_form_check.json`. Factors 0.92, 0.988; +1.4%, −0.9%, ±0.2% — ARITH from f_1, the norm factor and Table 6. Limit 1.256e4 — `R31` section 2 (12557.4); `REF/check4_zero_law.txt`.
- c = 67: 18469.9 … 11226.0 at N = 100 … 560; eps from 1.14e-172 to 2.98e-350 — `results/exp3/runs/c67_N*_fast.json`, listed in `REF/check3_c67_stored.txt`. Law 11215 to 11230 — `REF/check3_c67_stored.txt`; `REF/check4_zero_law.txt`. 0.18 N*, 0.10% — ARITH.
- Osman comparison (6992.37, 8041.67, 8431.55, 9087.93; 0.11% to 0.18%; 6992.2 to 6998.3 for N = 90 to 480) — `results/exp28/public_compare.json` (`experiments/exp28_public.py`); `results/exp24/osman_compare.py`, `results/exp24/osman_c67.py`; `FINDINGS.md` F28.6; `writeup/exp28_report.md`.
- Finding 6 (c = 50, N = 520: 1.000, 0.946, 0.828, 0.733, 0.680, 0.592; errors 1e-253.6 to 1e-13) — `REF/check4_zero_law.txt` part (e). Values of (cos p/2)^(2 eta) with eta = 1.39 — ARITH.
- Chehda −1.07 … −1.44 — `NOV24` 3.3; ours C_1 = 1.070, C_36 = 1.412 — `TH/t4_zero_law_b.txt`.
- Table 8 (lambda^2 = 250): columns ACL, law, full, first term of g, G ≡ 1 — RE-RUN of `experiments/exp28d_acl_closed_form.py` (2.7 s; reads `data/zeros_3000.txt`; the differences are also in `FINDINGS.md` F28.8 (b'')); column "without T_k" — `REF/check4_zero_law.txt` part (a) and `TH/t4_acl_check.txt`; ACL values — `QC` item A24; x_k — ARITH.
- Finding 7 and remarks: 1127.90 — ARITH; 16.8 and 350 — the same re-run; 0.15 and 0.09 — ARITH from the two columns; "0.22 x^2", eta 1.3 to 1.8 — ARITH from the column "full"; 1.0016, 0.005 — ARITH; 1.21e4 to 1.22e4 — ARITH from 1.205e4 (script output); 0.065 from N = 4000 to 5000 — `QC` line 56.
- Exponents 1.90 and 1.52 — ARITH from Table 8.
- Near the edge: 12.5, 6.2, 2.2 digits — the same re-run (last lines of its output).
- Matrices below N*: 0.53 N*; "0.4 to 3.3 digits"; 0.14 digit — see Appendix H below.
- Section 7.6: 0.76 to 0.97; 0.97 to 1.04; "0 to 3 zeros"; 3109; 1231.7 and zero 840 — see Appendix F below.
- Table 9 and Finding 8 (c = 64, 80): eps, zeros, ratios 11166.80 and 11432.79, 1.00003, 1.00088, 1.00071, x_(1/2), rest, eta, eps/delta_4; slopes 0.00050, 0.00137, 0.00098, 0.00210; 0.31977 ± 0.00007; misfit ranges; 4e-6; rest at x = 0.5; powers p; eta at N = N*; shares; half-points — `results/exp31/summary.json`, `results/exp31/run.log`, `results/exp31/run_factor.log`, `run_zeros.log` (`experiments/exp31_ground.py`, `exp31_zeros.py`, `exp31_factor.py`, `exp31_analysis.py`); `R31` sections 1 to 5; `FINDINGS.md` "Experiment 31" (F31.1 to F31.6). The two first-zero ratios were recomputed by the coordinator (`FINDINGS.md`).
- Finding 8 (e): Oviedo Briones −86.2, −171.3, −581.0 — `LIT24` section 3.1; ours — `results/exp31/summary.json`; `R31` section 4.
- Open prediction 11642.5 at c = 100, N = 924, registered 25 December 2026 — `FINDINGS.md` "Experiment 31" (last item); `R31` (table of the law). 1231.7 / zero 840 — `T25/t7_lastzero.txt`.

## Section 8 (matrix size)

- Finding 9 (a): 1.326, 1.142, 1.060, 1.014, 1.002, 1.001; relative errors; 102 cases, mean step 0.075, sd 0.019 — `results/exp26/summary.json`, `results/exp26/run_eps.log` (`experiments/exp26_analysis.py`); `R26` section 6.1; `FINDINGS.md` F26.7.
- Finding 9 (b), (c), (d): fitted ratios at c = 20, 9, 16, 13; p from 0.70 to 2.32; 2.4 to 3.4 at N*; 3.8% at c = 13; steps 9.45%, 0.6% to 2.4%, 4.87%, 0.03%, 0.2% to 1.9% — `results/exp31/summary.json`; `R31` sections 2.1 and 4.4; `FINDINGS.md` F31.5, F31.6.
- "0.02% between N = 204 and 280 while eps changes by a factor 1.64" (c = 30) — `R31` section 2.1; `results/exp31/summary.json`.
- (2/pi) arcsin(N*/N) = 0.333, 0.161, 0.080, 0.040 — ARITH; `P3` T8.7.
- Test as a prediction (within 7%; 921; 900 to 950) — see Appendix H below.

## Section 9 (above the turning point)

- Accuracy of the uniform formula (0.2/a to 0.4/a) — see Appendix F below.
- Table 10 (counting law) — `T25/t7_ground_c5_N1920.txt`, `t7_ground_c13_N480.txt`, `t7_ground_c20_N1920.txt`, `t7_ground_c30_N1440.txt` (`T25/t7_ground.py`); law column — ARITH.
- Finding 10: "within one zero in 33 of the 35 entries, within 1.5 in all" — count over the 35 entries of Table 10 (differences above one: 45 against 43.8 at c = 5, X = 4; 521 against 519.5 at c = 13, X = 10): ARITH. The same statement in (S11).
- Finding 10: ACL counts against 133.5, 92.5, 72.0 and 132.7, 92.0, 71.6 — `LIT26` section C8a; ARITH with the first and second term of the level formula (checked with mpmath for this note).
- 2c(1 − ln 2) − 11/8 = 6.60, 29.31; measured 6.60, 29.46 — ARITH; `results/exp29/above_join.json` (`experiments/exp29b_above_join.py`); `FINDINGS.md` F29.2.
- Finding 11 (a) — `T25/t10_levels.txt` (`T25/t10_levels.py`); `results/exp29/levels_N480.json`; `P3` T10.5.
- Finding 11 (b): 1,223 levels; x up to 59.5, 28.8, 14.4; windows 0.044 to 0.115, 0.048 to 0.121, 0.018 to 0.101; fits 0.065, 0.078, 0.072 — `results/exp29/far_levels_c5.log`, `_c8.log`, `_c13.log` and the `.json` files (`experiments/exp29e_far_levels.py`); `FINDINGS.md` F29.10 (corrected version).
- Finding 11 (c): ripple 0.04 to 0.17 — `results/exp29/summary.json`; `FINDINGS.md` F29.3.
- Table 11 (shares against the arcsec law) — `T25/t7_ground_c5_N1920.txt`, `t7_ground_c13_N1920.txt`, `t7_ground_c20_N1920.txt`, `t7_ground_c30_N1440.txt` (`T25/t7_ground.py`); `P3` T7.6.
- Finding 12: 0.015, 0.024, 0.005 — ARITH from Table 11; smaller matrices 0.015, 0.043, 0.009, 0.014, 0.012, 0.06, 0.09 — `results/exp28/closed_form_check.json` (`experiments/exp28b_closed_form.py`); shares below the edge — the same file and Table 11.
- Chehda 0.538, 0.835, 0.864 against 0.515, 0.805, 0.871 — `FINDINGS.md` "Prior-work check"; `LIT26`.
- Botha far end: (8c/T)(1 − (4.5 + …)/(4 pi c)) — `FINDINGS.md` "Prior-work check" (last paragraph); ARITH.
- delta_4 exact over asymptotic: 0.762, 0.905, 0.938, 0.975, 0.984 — `results/exp31/summary.json`; `R31` section 4.
- Finding 13 (a), (b), (c): rho at N*, 1.35 N*, 2.7 N*; extrapolations 7.057 ± 0.005 … 8.82 ± 0.51; steps −0.37, −0.36; 9.493 — `results/exp31/summary.json`; `R31` section 4; `FINDINGS.md` F31.6. Aitken values 7.056, 7.774, 9.374 — `T25/t8_kappa_N.txt`; `P3` T9.1.
- Finding 13 (d): ACL 7.06, 9.49, 16 to 19 — `writeup/novelty_exp19.md`; ours 7.0571, 9.4929 at N = 1920 — `results/exp31/summary.json`.
- "N = 4000 at lambda^2 = 250 is 1.45 N*", "10 to 12" — ARITH (a guess, said so in the note).
- 3.317 = 3/(2 sqrt2 N_2); kappa_eff = 2.1, 2.3, 2.6 to 3.0 — ARITH from Finding 13 (b).

## Appendix B (proof of Theorem 2)

- "checked numerically to 40 digits" (identity for R_1) — checked for this note with mpmath (not stored); the same identity to 15 digits: `T25/c3_lemma_checks.txt` (`T25/c3_lemma_checks.py`), `T25/p1_defect_orders.txt`.

## Appendix E (side results)

- Relative differences below 1e-145, 1e-160, 1e-200 for the Bessel series — `T25/c1_exact_checks.txt`, `T25/c1b_bessel_odd.txt` (`c1_exact_checks.py`, `c1b_bessel_odd.py`).

## Appendix F (near and above the turning point)

- Uniform formula: 0.28/a to 0.39/a (modulus), 0.22/a (phase) — `T25/t7_uniform.txt` (`T25/t7_uniform.py`), `T25/t10_phase.txt` (`T25/t10_phase.py`).
- t_tp = 4 pi c − 4.5; unit of Z = 6.9, 10.8, 18.5 — ARITH.
- Table 12 (last good zero): observed — `TH/t4_zeros.txt` (`TH/t4_zeros.py`); "law, nothing fitted" — `T25/t7_errlaw.txt` (`T25/t7_errlaw.py`); closed form — `T25/t7_lastzero.txt` (`T25/t7_lastzero.py`). The old fit with S = 16 — `TH/t4_predict.txt` (not used).
- Finding 14: 0.76 to 0.97 — `TH/t4_zeros.txt`; 0.968 to 1.035 — Table 7 and `results/exp24/summary.json`; geometric means 0.99 … 0.61, "factors up to about 5" — `T25/t7_errlaw.txt`; `P3` T7.5.
- Phi_A/pi = 0.01 at Z = 1.55 — `T25/t7_lastzero.txt`. Heights 3109 (lambda^2 = 250) and 1231.7 (c = 100, zero 840) — `T25/t7_lastzero.txt`.
- Rest of the level formula: 0.066 down to 0.039; fit 1.87, 1.74, 1.50; scatter 0.04 to 0.08 — `results/exp29/far_levels_c*.log`; `FINDINGS.md` F29.10. eta' = 0.58 ± 0.05, 0.73 ± 0.08 against 0.51, 0.85 — `T25/t10_levels.txt`; `P3` T10.5; Table 6.
- Ripple: line strengths 15, 24, 9, 21, 16, 3, 3, 16, 4; 0.2, 0.2, 0.8; 0.1 to 1.1; median 0.4 of 400 — `results/exp29/summary.json` (`experiments/exp29_connes_valley.py`); `writeup/exp29_report.md`; `FINDINGS.md` F29.3.
- Wave constant B^2, "1 − 1.2/c" — `T25/t9_wave_const.txt` (`T25/t9_wave_const.py`); `P3` T11.3. 3.317 ln(4c) = 9.9 to 17.6 — ARITH; `P3` T11.4.

## Appendix G (other L-functions and controls)

- Finding 15 (a) to (c), (e), (f) and Finding 16 (characters; odd block) — `results/exp26/summary.json`, `results/exp26/run_analysis.log`, `run_eps.log`, `run_odd.log` (`experiments/exp26_runs.py`, `exp26_analysis.py`); `R26` sections 7.1 to 7.7; `FINDINGS.md` F26.1 to F26.7. The refit character by character (3.69/3.56, 3.78/3.65, 3.89/3.74; spreads) is the coordinator's and is stored only in `FINDINGS.md` F26.5 — LOG.
- Finding 15 (d) (2,076 zeros; 0.6%, 1.0%, 1.4%, 2.6%) — `results/exp28/closed_form_characters.json` (`experiments/exp28c_closed_form_characters.py`); `FINDINGS.md` F28.8 (b').
- Finding 15 (g) (2,979 zeros of F; family differences) — `results/exp29/above_join_characters.json`, `results/exp29/run_above_join_characters.log` (`experiments/exp29c_above_join_characters.py`); `T25/t10_chars.txt`; `FINDINGS.md` F29.8. Predicted differences — ARITH (−(1/2pi) arcsin(1/x) per index step).
- Open points for characters (7% to 13%; 1.98, 2.11, 2.75) — `R26` section 7.2 (table of fitted indices); `FINDINGS.md` F26.
- Davenport–Heilbronn onset: sign changes 30.989 … 30.572 for N = 60 … 1920; positive at 30.57 and negative at 30.5722 for N = 1920 — `FINDINGS.md` F4.2 and F17.3; `results/exp17/` (`experiments/exp17_checks.py`, `exp17_nsweep.py`); `writeup/paperB2_weilform.tex`.
- Finding 17 (174 runs; misfits; off-line pair at height 85.7) — `results/exp30/summary.json`, `results/exp30/run.log` (`experiments/exp30_runs.py`, `exp30_analysis.py`); `R30`; `FINDINGS.md` F30.1 to F30.3.
- Finding 18 (ladder: 137 states, 135 of 137, 0.002% to 6%, example zeros, 11,025 zeros, 4% to 7%, random mixes) — `results/exp27/run.log` (tables T1 to T16), `results/exp27/h1_ladder.json` … `h6_above.json`, `summary.json` (`experiments/exp27_runs.py`, `exp27_analysis.py`); `writeup/exp27_report.md`; `FINDINGS.md` F27.1 to F27.4.

## Appendix H (matrix size: further data)

- ACL at lambda^2 = 256, N = 1500: eps = 6.142e-1195 and the quotations — `QC` item A20; `FINDINGS.md` F24.5. Excess +0.01 … +3.34 — `REF/check4_zero_law.txt` part (b).
- Finding 19 (a), (b): 0.14 digit; 31.59 = 23.95 + 0.17 + 7.47 — `results/exp28/summary.json` (`experiments/exp28_grid.py`, `exp28_analysis.py`); `writeup/exp28_report.md` section 7; `FINDINGS.md` F28.5.
- Finding 19 (c): (a_2, a_4); 0.41, 1.12, 2.07, 3.24 against 0.39, 1.13, 2.10, 3.30 — `writeup/exp28_report.md` sections 7.1, 7.2; `FINDINGS.md` F28.5 and F24.5 — LOG for the last four numbers.
- Brackets 60–80 … 560–600; 921; 900 to 950; eps = 7.76e-530 at N = 1200 (c = 100) — `FINDINGS.md` F17.2 and F19.4; `writeup/paperB2_weilform.tex` (table of N*); `results/exp19/` (`experiments/exp19_runs.py`, `exp19_analysis.py`).
- n* = 14, 30, 63, 117, 201, 288, 390; 0.87 to 0.997; Tail(4 pi c)/eps between 0.46 and 0.75 — `TH/t4_tail.txt` (`TH/t4_tail.py`); `FINDINGS.md` F19.4; `P3` T8.3.

## Numbers that have no result file of their own

- Table 8: the printed output of `experiments/exp28d_acl_closed_form.py` is not stored (the script runs in under 3 seconds and needs only `data/zeros_3000.txt`).
- The coordinator's refits in F26.5 and the last four numbers of Finding 19 (c) are stored only in `FINDINGS.md` and the reports.
- ARITH items were computed by hand or with a few lines of mpmath from the numbers named; none of them needs an eigenvector.
