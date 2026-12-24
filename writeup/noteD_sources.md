# Sources of the numbers in `noteD_factor_law.tex`

One line per table or number: where it is stored, and the script that made it. Paths are from the project root.
Section, table and finding numbers are those of the PDF built on 25 December 2026 after the second referee round
(50 pages; Tables 1 to 14, Findings 1 to 19). Against the first build: a new Table 6 (shape of the extra factor) moved
the old Tables 6 to 12 to 7 to 13, and Table 14 (Davenport–Heilbronn) is new. The numbers of the findings did not change.

Marks used below:

- **ARITH**: plain arithmetic from numbers already in the note or in the named file (no new computation of eigenvectors).
- **LOG**: the number is stored only in the project log `FINDINGS.md` or in a report under `writeup/`, not in a result file of an experiment.
- **CHECK FILE**: the number is in a check file of one of the two referees (`results/noteD_referee/`, `results/noteD_referee2/`), not in a result file of an experiment.

Abbreviations: `TH/` = `results/exp24/theory_helper/`, `T25/` = `results/exp25_theory/`, `REF/` = `results/noteD_referee/`,
`REF2/` = `results/noteD_referee2/`, `X31` = `results/exp31/run.log` (parts A1 to A6, B1 to B7, C0 to C5, G1 to G4),
`P3` = `writeup/phase3_proofs.md`, `P3E` = `writeup/phase3_edge.md`, `QC` = `writeup/quote_check_phase2.md`,
`NOV24` = `writeup/novelty_exp24.md`, `LIT24` = `writeup/lit_update_dec24.md`, `LIT26` = `writeup/lit_check_exp26_30.md`,
`R26` … `R31` = `writeup/exp26_report.md` … `writeup/exp31_report.md`, `RR2` = `writeup/noteD_referee2_report.md`.

The abstract, the Introduction, Section 4 (list of statements), Section 10 (summary) and Section 11 repeat numbers of the later sections; they are listed where they first appear with their data.

## Section 1 (Introduction)

- Footnote on the Lean announcement (20 and 21 November 2026; what was read) — `LIT24` (section on the announcement); `RR2` point 7.
- "the first 100,000 zeros, which are known to be on the line" — `data/zeros_float_100000.npy`; the statement on the line is cited (Platt and Trudgian, not read by us; title, authors and DOI checked on the arXiv page 2004.09765).

## Section 2 (setting)

- N_2 = 0.3197518, <t^2> = 10.20756 — `TH/t4_acl_check.txt` (0.31975181, 10.207565; script `TH/t4_acl_check.py`); again `T25/t9_norm.txt` (`T25/t9_norm.py`); `REF2/checkC_xi_acl.txt` (CHECK FILE).
- Taylor coefficients of g; g(1) = pi^2 - 2 pi — closed form; `results/exp24/summary.json` (fields `g_at_1`, `pi2_minus_2pi`).
- Phase of G^P at a lattice point: −0.023 at c = 13, j = 60 — `REF2/checkA_prolate.txt` (CHECK FILE).
- Factor of k_lambda (window only, G^w) against |G^P|: at most 0.00021 in the logarithm up to t/c = 10, c >= 13 — `TH/t3_analysis.txt` (models A and B; 2.09e-4; `TH/t3_analysis.py`), `writeup/phase2_theory_factor.md` part (c); `REF2/checkA_prolate.txt`.

## Section 3 and Appendix A (earlier work)

- All dates, versions, titles, identifiers — `QC` section 3 (table of sources); for the sources found on 24 and 25 December: `LIT24` and `LIT26`; Caceres (full title) — `writeup/reference_check.md`.
- "A check of the 67 quotations found eight that are not exact to the letter" — `RR2` point 29 (count by the second referee's helper; LOG).
- ACL quotations (signs, 1.2e4, exponent 1.9, 3050 and 3110, "factor close to one", N about 10 lambda^2) — `NOV24` 3.7; `QC` items A17 to A25, B38 to B43.
- ACL "Convergence in N" (nested subspaces; factor 0.3–0.4 per doubling; eigenvalues at N = 480, 960, 1920); higher eigenvectors as xi times a polynomial in the large-lambda limit — `LIT26` (section on ACL and the matrix size); `LIT24` section 3.2.
- ACL: eps/delta_4 between 7 and 19; "stays between 4.9 and 8.8, without upward trend" — `writeup/novelty_exp19.md`; `writeup/noteD_referee_report.md` point 17.
- ACL counts 134, 93, 72 beyond the lattice; density "close to L/2pi = 0.88" — `LIT26` section C8a.
- ACL and Carachalios: pairing of the eigenvalues with delta_4j, delta_(4j+2) — `LIT24` section 3.6; `P3` Part B.
- The trial function goes back to Connes and Consani (2023); CCM recall it — `RR2` point 29; `QC`.
- Fuchs formula for delta_4 — `writeup/novelty_exp19.md` (as used in CCM, Lemma 7.2).
- Connes–Kastoris bound, 7 December 2026; the envelope formula of Dunster as quoted there — `writeup/phase2_lit_random.md`; `QC` line 70; `NOV24`; `RR2` point 29.
- rStation 81 title; papers 83, 84 (titles, versions, quoted bounds) — `LIT26` section C1 (lines 54–55); paper 85 — `LIT26` section C3 (line 133).
- Carachalios (quotation "No lower bound is proved …") — `LIT24` section 3.6. Carachalios–Fox ((2C* + o(1)) delta_4 log lambda) — `LIT24` line 217; `QC` line 99.
- rStation 80 and 81 quotations (Conjecture 4.2, "after the fact", "4–8.4%", "Neither the −9L term …", Proposition 2, "upper bound on lambda* only", Lemma 3.1) — `NOV24` 3.1, 3.2; `QC` items B1 to B17; `LIT26` section C8a.
- rStation 80 version 3: equations (2.1), (3.1), (3.2'), "0.3%", table 1.04, 1.18, 1.47, 1.77, 2.0, remark on bramble_trace — `LIT24` section 3.4 (2); `QC` item B13.
- Oviedo Briones: dates, versions, quotations, P = c g − pi t/4, "Spare zeros …", eigenvalue statement — `LIT24` section 3.1.
- Dates: our experiment (10 December 2026) — `FINDINGS.md`, heading of Experiment 24. The repository has been public since 4 December 2026 — local git history (first commits d25828d and four more on 4 December 2026; `RR2` point 7). Experiment 24 was placed in the repository on 24 December 2026 — commit 1dd1185.
- Blum quotations — `QC` correction 12, items A52 to A54. Bieg, Batista de Souza quotations — `NOV24` 3.4, 3.5; `QC` items B26 to B33. Batista de Souza "N ≈ 2.6 lambda^2 log lambda^2" — `NOV24` line 85.
- Durmagambetov abstract, beta e^(2a) ≈ 0.021 — `NOV24` 3.6; `QC` item A16. Comparison 1/(16 pi) = 0.0199 — ARITH.
- Chehda quotations and partial sums 0.538, 0.835, 0.864 — `NOV24` 3.3; `LIT26` (section on C9).
- Groskin arXiv:2607.02828 quotation — `LIT24` section 3.4 (1). Farinez — `LIT24` line 169.
- Groskin arXiv:2605.20224: "approximately 6999 at c=13 to 18489 at c=67", N = 100, T = 800, "Galerkin upper bounds …" — `NOV24` 3.8; `QC` item B45; `writeup/noteD_referee_report.md` points 2 and 15.
- Groskin on Osman ("measured with his own harness"; "a printed-decimal agreement claim on one row, not a spectrum reproduction") — `papers/2605.20224/main.tex` lines 2459 to 2462. Osman's 9097.646 = entry N = 120, T = 400 (9097.646419) — `papers/2605.20224/anc/results_N_sweep_c23.json`; `RR2` point 7.
- Osman: 7005.193, 8052.033, 8441.326, 9097.646, matrix sizes, "Nothing here is proved", counts "0, 1, 2, 3, 4" in two tables and 0, 1, 3, 3, 13 in the third (sorted by modulus) — `LIT24` section 3.3.
- Luekens quotations (sections 2.4, 3.3, 9; section 7.3 on other L-functions) — `LIT26` sections C1 (characters) and C4 (matrix size); checked word for word by the coordinator (`FINDINGS.md`, "Prior-work check").
- Luekens on the admixture of the level 8 ("along the second even eigenvector, the window-limited oscillator state of level 8"; a_8 = 0.013/c^2; levels 12 and 16; sin^2 = 10^(−3.8) c^(−4); matrices near 2N*) — `FINDINGS.md` F32.2; `P3E` lines 78 to 134 (LOG; the paper was read as text only).
- Andrews (Zenodo) quotation — `NOV24` 3.8 (line 118); `QC` item B47.
- Botha (version 0.2.0): edge law, derivative formula, kinks, tail law and its quotation, "The logarithms cancel", credit to rStation 67 for the edge traces and the derivative formula only — `LIT26` section C9 and lines 436–449; `QC` line 101; `P3E` lines 85 to 87.
- Connes–Moscovici symbol — `LIT26` section C8b (line 400).
- rStation 80 "(9/2) ln d", C = −11.4 ± 0.3, "do not pin" — `LIT24` section 3.4b; `LIT26` section C2. rStation 68 (tabulates the even characters mod 5 and mod 8), 89 — `LIT26` section C2 (lines 80, 92).
- rStation 86 ("1.71 <= a_DH < 1.7125"), rStation 66 (L = 1.725), Ismail, De Jesús, Ziad, Caceres — `LIT26` section C6; conversion to c: 30.569 <= c < 30.723 — `LIT26`, ARITH (c = e^(2a)).
- "What we did not find": the search lists — `NOV24`, `LIT24` section 6, `LIT26` (lists of searches at the end of each part).

## Section 5 (prolate functions)

- Residuals of the recurrence at most 3.5e-149, 4.4e-166, 3.5e-208 (c = 2, 5, 13; n = 0 to 5) — `T25/c1_exact_checks.txt` (`T25/c1_exact_checks.py`).
- a·theta for n = 0 (real parts −0.300, −0.060, 0.146, 0.540, 3.07 at c = 50) — `T25/c2_theorem1_check.txt` (`T25/c2_theorem1_check.py`); table in `P3` A7. The complex values, the values for n = 4, and the change between c = 13 and c = 50 (3.97 to 3.07; 17.5 to 13.5 at tau = 1.8) — `REF2/checkA_prolate.txt`, block A2 (CHECK FILE).
- chi_n expansion (DLMF 30.9.1) — cited; numerical comparison in `P3` A3.
- a·E_n(a) = 0.2506, 0.5018, 1.5065, 4.2783 (c = 50) — `T25/a2_certify_c50.txt` ("connection constant K_n", certified); `P3` Part A'.
- Share of the part with m_0: 4.5e-3 at t/c = 1, 1.6e-5 at x = 0.9 (c = 13) — `REF2/checkA_prolate.txt` (CHECK FILE).
- f_2 of the model: 0.0043 … 1.63 at x = 0.1 … 0.9 — `results/exp31/runs/prolate_rest_c*.json` and `results/exp31/summary.json` (`experiments/exp31_prolate.py`, `exp31_analysis.py`); `R31` section 3; `FINDINGS.md` F31.3.
- Table 2 (certified bounds), 626 to 1199 bits, numbers of points — `T25/a2_certify_c5.txt`, `_c13.txt`, `_c30.txt`, `_c50.txt` (`T25/a2_certify.py`). (S2) uses these bounds rounded upwards: 0.366, 0.183, 0.060, 0.036.
- Certified statement 1, the six stored values per cut-off; at c = 50: 0.000086, 0.00084, 0.00282, 0.00792, 0.01445, 0.03504 — `T25/a2_certify_c50.txt`. The sign at the other lattice points is not stored (said in the note).

## Section 6 (zero-error identity)

- I_1 = 1.0661 at c = 13 against 1.0511; limit 1.0613 — `REF/check5_moment.txt` (`REF/check5_moment.py`); `REF2/checkC_xi_acl.txt` (1.061313).
- Finding 1: 1,032 zeros; matrix sizes as multiples of N*; largest difference 1.33e-11; example C_1 = 1.0698395240 = 1.0660664052 + 0.0037731188; sum rule between 7e-9 and 1.75e-7 — `results/exp28/summary.json`, `results/exp28/checks.json` (`experiments/exp28_analysis.py`, `exp28_checks.py`); `writeup/exp28_report.md` sections 3 to 5; `FINDINGS.md` F28.1, F28.3. The 11 further ground states (c = 9 to 100; 2.6e-10 and 9e-7 at c = 100) — `X31` part B6. "31 ground-state files: 26 pairs (c, N) at the seven cut-offs, three at c = 17, 19, 23, two repeats" — count of `results/exp28/runs/` (`RR2` point 15).
- C_k between 1.00 and 3.7 — Table 8 of the note (see Section 7).
- Table 3 (closed form against measured C_k) and Finding 2, c = 5 to 50; the medians of measured T_k over the formula — `results/exp28/closed_form_check.json` (`experiments/exp28b_closed_form.py`). This file counts the zeros with x_k < 0.999: 271 at c = 40 (Finding 1 has 272), hence 1,031; the four columns of errors use the 897 zeros with x_k < 0.9. Ratios "1.7 to 12 times": ARITH from Table 3.
- Finding 2, c = 64, 80 and 100 (medians 1.04 to 1.11, 1.03 to 1.06, 1.03 to 1.08; e^(−0.036), e^(−0.020), e^(−0.027)) — `results/exp31/summary.json`, `X31` part B4; `R31` section 2; `FINDINGS.md` F31.4, F31.8.
- rStation 80 table against (1 − x^2)^(−1/2) = 1.021, 1.155, 1.400, 1.631, 1.770 at x = 0.2, 0.5, 0.7, 0.79, 0.825 — ARITH (`RR2` point 15).
- Shares below 4 pi c "3% to 14% for c >= 13 (19% at c = 8, 29% at c = 5)" — Table 12 of the note and `results/exp28/closed_form_check.json` (field `a_share_below_x`).
- eta "between 0.3 and 1.4 at our matrix sizes" — Table 7 of the note.

## Section 7 (true ground state)

- N* = 16.1, 33.3, 66.7, 119.8, 204.1, 295.1, 391.2 — ARITH (2 c ln c).
- Table 4 (leading term) and Finding 3 (0.00032 on the 17 grid values 0.10 … 0.90; 0.0032 at 0.95) — `results/exp24/summary.json` (fields `a_factor`, `a_worst_difference_up_to_0.9`), `results/exp24/run_analysis.log` part (a) (`experiments/exp24_analysis.py`).
- A_2 = 0.019892 to 0.019906, A_4 = 1.050e-5 to 1.054e-5 — `TH/t1_fit.txt` (`TH/t1_fit.py`). G positive at all lattice points up to t/c = 11.7 to 12.6, first negative value at 12.1 to 12.6 — `writeup/phase2_theory_factor.md` part (a); `TH/t4_zeros.txt`.
- Limits (2) after Finding 3: eta = 1.082, 1.052, 1.201 — Table 7; shift of the slope 0.0059 (−ln cos p/2) = 0.0002, 0.0007, 0.0010 — ARITH (`RR2` point 23).
- Figure 1 — `results/exp24/fig1_one_curve.png` (`experiments/exp24_analysis.py`). The number 0.35 and "0.351 to 0.342" — `results/exp24/run_analysis.log` (ln K at the first zero); `FINDINGS.md` F24.3.
- Table 5 (term of order one): true states — `TH/t3_analysis.txt` (block "ln G_measured − c F − f1"); trial function on the window (columns 8 to 10) — `TH/t3_analysis.txt` (model B), `TH/t4_largec.txt`; column f_1(x) — ARITH (closed form); N/N* = 7.2, 2.7, 2.7 — ARITH. The entries for |G^P| (0.0029, 0.0503, 0.7820) and the exact value 0.1195 — `REF2/checkA_prolate.txt`, `REF2/checkD_identity.txt` (CHECK FILE).
- "five sixths", "12% to 21%" — ARITH from Table 5.
- Finding 4 (a): agreement of D/s^2 at the lattice points with t/c < 3 to 0.013 in units of eta (largest 0.011 to 0.013 at N = 280, 400, 520); 30 ground states — `T25/t8_kappa_N.txt` (`T25/t8_kappa_N.py`).
- Finding 4 (b) and Table 6 (shape; 0.6524 to 0.6612; factors 1.40, 1.13, 0.89; drifts 6% to 23%; second form; irregular heights at c = 5 and 8) — `T25/t8_shape.txt` (`T25/t8_shape.py`); `RR2` point 1 (table). "From 0.68 to 1.06 (c = 30) and from 0.55 to 0.85 (c = 50) at N = N*" — `P3` T8 (line 1026): LOG.
- Finding 4 (c) and Table 7 (eta by c and N; Aitken 0.660, 0.786, 0.644 and the values one size earlier 0.660, 0.780, 0.500; forced powers 0.67, 0.76, 0.80 at c = 30; c = 13: steps −0.091, −0.079, extrapolations −0.10, 0.35, −0.20) — `T25/t8_kappa_N.txt` (values of kappa times 128 pi^2: ARITH); `P3` T8.3. Second extrapolation (0.66; 0.70 to 0.77; 0.59 to 0.64; 0.65 to 0.80) — `results/exp31/summary.json`; `R31` section 3; `FINDINGS.md` F31.3.
- Finding 4 (d): eta at N = N* (0.87, 0.78, 0.66, 0.69, 0.62, 0.57, 0.55; 0.46, 0.47 at c = 80, 100; 0.76 at c = 64) — `X31` part A4 (kappa times 128 pi^2: ARITH).
- Link to Luekens: eta = 2 a_8 (1 + 8/(2 pi c)) to 0.004 (c >= 13), 0.02 (c = 8), 0.07 (c = 5); a_8 c^2 = 0.01159 (c = 13, N = 120), 0.01266 (c = 20, N = 240); 0.0127, 0.0079, 0.0075 at N = 240, 960, 1920 — `T25/edge_family_c*.txt` (also `edge_family_c13_N120.txt`, `edge_family_c20_N240.txt`, `edge_family_c20_N960.txt`; script `T25/edge_family.py`); `P3E` lines 100 to 134; `FINDINGS.md` F32.2.
- Open formula for eta: families of 2 to 19 smooth states (eta low by 0% to 25%; eps/delta_4 high by 6%, 10%, 16%; 0.29 to 0.40 at c = 13); two closed models (0.47; 0.33 to 0.37) — `T25/edge2_family_*.txt` (`T25/edge2_family.py`), `T25/edge_szego.txt`, `T25/edge_szego2.txt`; `P3E`; `FINDINGS.md` F32.1, F32.4.
- Table 8 (zeros, c = 5 to 50): zeros, eps, first errors, C_1, ranges of C_k, counts of resolved zeros — `results/exp24/runs/*.json`, `TH/t4_zero_law_a.txt` … `_d.txt` (`TH/t4_zero_law.py`); columns "measured", "law", I_1 — `REF/check4_zero_law.txt` part (d) (`REF/check4_zero_law.py`), `REF/check5_moment.txt`; x_(1/2) — `results/exp24/summary.json`.
- Finding 5: 0.33%, 0.11%, 0.034%, 0.01%; 12% to 2% — `REF/check4_zero_law.txt` part (d). T_1 between 0.00026 and 0.031 — `results/exp28/summary.json`, `results/exp28/run.log` (also `results/exp31/summary.json`; not `closed_form_check.json`). Factors 0.92, 0.988; +1.4%, −0.9%, ±0.2% — ARITH from f_1, the norm factor and Table 7. Limit 1.256e4 — `R31` section 2 (12557.4); `REF/check4_zero_law.txt`; `REF2/checkC_xi_acl.txt`.
- c = 67: 18469.9 … 11226.0 at N = 100 … 560; eps from 1.14e-172 to 2.98e-350 — `results/exp3/runs/c67_N*_fast.json`, listed in `REF/check3_c67_stored.txt`. Law 11215 to 11230 — `REF/check3_c67_stored.txt`; `REF/check4_zero_law.txt`. 0.18 N*, 0.10% — ARITH.
- Osman comparison (6992.37, 8041.67, 8431.55, 9087.93; 0.11% to 0.18%; 6992.2 to 6998.3 for N = 90 to 480) — `results/exp28/public_compare.json` (`experiments/exp28_public.py`); `results/exp24/osman_compare.py`, `results/exp24/osman_c67.py`; `FINDINGS.md` F28.6; `writeup/exp28_report.md`.
- Finding 6 (c = 50, N = 520: 1.000, 0.946, 0.828, 0.733, 0.680, 0.592; errors 1e-253.6 to 1e-13) — `REF/check4_zero_law.txt` part (e) (CHECK FILE). Values of (cos p/2)^(2 eta) with eta = 1.39 and the shares 94% … 75% — ARITH.
- Chehda −1.07 … −1.44 — `NOV24` 3.3; ours C_1 = 1.070, C_36 = 1.412 — `TH/t4_zero_law_b.txt`.
- Table 9 (lambda^2 = 250): columns ACL, law, full, first term of g, G ≡ 1 — `results/exp28/acl_closed_form.txt` (output of `experiments/exp28d_acl_closed_form.py`; reads `data/zeros_3000.txt`); also `REF2/checkC_xi_acl.txt`. Column "without T_k" — `REF/check4_zero_law.txt` part (a) and `TH/t4_acl_check.txt` (CHECK FILE; not in `acl_closed_form.txt`). ACL values — `QC` item A24; x_k — ARITH.
- Finding 7 and remarks: 1127.90 — ARITH; 16.8 and 350 — `results/exp28/acl_closed_form.txt` (16.75, 350.45); 0.15 and 0.09 — ARITH from the two columns; "0.22 x^2", eta 1.3 to 1.8 — ARITH from the column "full"; 1.0016, 0.005 — ARITH; 1.205e4 — `results/exp28/acl_closed_form.txt`; 1.21e4 to 1.22e4 (with the norm factor and I_1^inf) — ARITH; 0.065 from N = 4000 to 5000 — `QC` line 56.
- Exponents 1.90 (2 × 242.38/254.72) and 1.52 — ARITH from Table 9; `REF2/checkC_xi_acl.txt`.
- Near the edge: 12.5, 6.2, 2.2 digits — `results/exp28/acl_closed_form.txt` (last lines).
- Matrices below N*: 0.53 N*; "0.4 to 3.3 digits"; 0.14 digit — see Appendix H below.
- Section 7.5: 0.76 to 0.97; 0.97 to 1.04; misses by 0 to 3 zeros for c <= 50; c = 100: 1230.7 (zero 839) against 835 at 1225.9; lambda^2 = 250: 3108 and 3093 (zero 2561) — see Appendix F below.
- Section 7.6, scope: certificates of the three eigenvalues (simple, even) — `results/exp25/runs/c64_N544.json`, `c80_N704.json`, `c100_N924.json` (at c = 100 the run at 10240 bits; the run at 8192 bits failed); stability 1.1e-40, 2.7e-40, 2.6e-40 — `X31` part B7.
- Table 10 and Finding 8 (c = 64, 80, 100): eps, zeros, ratios 11166.80, 11432.79, 11649.74; 1.00003, 1.00003, 1.00002; 1.00088, 1.00071, 1.00056; x_(1/2); rest; eta; eps/delta_4; slopes 0.00050/0.00137, 0.00072/0.00154, 0.00146/0.00317; 0.31977 ± 0.00005; misfit ranges; 4e-6 and 2.6e-5; rest at x = 0.5; powers p; shares; half-points — `results/exp31/summary.json`, `X31` (parts A1 to A6, B1 to B6, C5), `results/exp31/run_factor.log`, `run_zeros.log`, `results/exp31/runs/zeros_c100_N924.json` (`experiments/exp31_ground.py`, `exp31_zeros.py`, `exp31_factor.py`, `exp31_analysis.py`); `R31` sections 1 to 5; `FINDINGS.md` "Experiment 31" (F31.1 to F31.8). The first-zero ratio at c = 100 was recomputed by the coordinator and by the second referee (`REF2/checkE_c100_prediction.txt`: 11649.7362).
- Finding 8 (e): Oviedo Briones −86.2, −171.3, −581.0 — `LIT24` section 3.1; ours — `results/exp31/summary.json`; `R31` section 4.
- Finding 8 (f): last good zero 835 at 1225.9 (0.976); zero 836 at 2.5% of a gap; zeros 837 to 842 — `REF2/checkE_c100_prediction.txt` (block E2); `results/exp31/runs/zeros_c100_N924.json`.
- The two predictions for c = 100: registered 11642.5 and "height 1231.7, zero number 840" — `FINDINGS.md` "Experiment 31" (F31.8 and the item before it); `T25/t7_lastzero.txt` (closed form with Z = 1.5; "(P1) no fitted number": 835 at 1225.9 with eps = 12.3 delta_4 assumed). Outcome: 11649.74; C_1 = 1.0619477; 11643.2 with the recipe of column (ii); law 11649.5; zero 829 at 1219.1 with the eigenvalue of the run — `REF2/checkE_c100_prediction.txt`, `REF2/checkC_xi_acl.txt` (CHECK FILE); `FINDINGS.md` F31.8.
- Prediction at c = 90 (N = 810), registered in commit 62c0d1e (25 December 2026): 11545 from the law, about 11552 expected. Outcome 11552.82 — `results/exp31/first_zero_newton_c90_N810.txt` (own Newton script) and `results/exp31/run.log` (row c = 90: 11552.8164, C_1 measured 1.062025, 756 errors all positive). Run file `results/exp25/runs/c90_N810.json` (9216 bits, certified, ln eps = -1092.5606). Last good zeros 471, 627, 729, 835 against the closed form 476, 633, 735, 839 at c = 64, 80, 90, 100 — `results/exp32/last_good_zero_large_c.txt`.

## Section 8 (matrix size)

- ACL "Convergence in N" and Luekens "still creeping down" — see Appendix A above.
- Finding 9 (a): 1.326, 1.142, 1.059, 1.014; relative errors; mean steps 0.149 (36 cases), 0.075 (102, sd 0.019), 0.044 (26), 0.011 (15), 0.0018 (1); the assumed tail of one third of the last step — `results/exp26/summary.json`, `results/exp26/run_eps.log` (`experiments/exp26_analysis.py`, line 321); `R26` section 6.1; `FINDINGS.md` F26.7.
- Finding 9 (b): fitted ratios at c = 20, 9, 16, 13, 5, 8; p from 0.70 to 2.32; ratios 2.13 … 3.36 at the size nearest to N* — `X31` parts C1 to C3 (law P); `results/exp31/summary.json`; `R31` sections 2.1 and 4.4; `FINDINGS.md` F31.5, F31.6.
- Finding 9 (c): 3.7% at c = 13 (9.85677 to 9.49293) — `T25/t8_kappa_N.txt`; ARITH.
- Finding 9 (d): steps 9.45%, 0.6% to 2.4% (c = 30); 4.87%, 0.03% (c = 40); c = 25: 0.3% to 4.8% per mode over seven stored intervals; c = 35: 0.2% to 1.9% — `X31` part C1 (per-mode averages: ARITH); `results/exp31/summary.json`; `R31` section 2.1.
- "within 6% from 8N* at c = 5, 9, 16, 20, within 10% at c = 8, 13" — ARITH from (b).
- "0.02% between N = 204 and 280 while eps changes by a factor 1.64" (c = 30) — `R31` section 2.1; `results/exp31/summary.json`.
- (2/pi) arcsin(N*/N) = 0.333, 0.161, 0.080, 0.040 — ARITH; `P3` T8.7; `REF2/checkB_formulas.txt`.
- Test as a prediction (brackets; 921; 900 to 950) — see Appendix H below.

## Section 9 (above the turning point)

- Accuracy of the uniform formula (0.2/a to 0.4/a) — see Appendix F below.
- Table 11 (counting law) — `T25/t7_ground_c5_N1920.txt`, `t7_ground_c13_N480.txt`, `t7_ground_c20_N1920.txt`, `t7_ground_c30_N1440.txt` (`T25/t7_ground.py`); law column — ARITH (`REF2/checkB_formulas.txt`).
- Finding 10: "within one zero in 33 of the 35 entries, within 1.5 in all" — count over the 35 entries of Table 11 (differences above one: 45 against 43.8 at c = 5, X = 4; 521 against 519.5 at c = 13, X = 10): ARITH.
- Finding 10: ACL counts against 133.5, 92.5, 72.0 and 132.7, 91.9, 71.5 — `LIT26` section C8a; `REF2/checkB_formulas.txt` (132.703, 91.932, 71.543).
- Finding 11 (a): window means, the exception −0.045, the largest +0.191, the step at the edge at c = 30, 40, 50, scatter 0.19 to 0.25 and 0.13 to 0.26 — `T25/t10_levels.txt` (`T25/t10_levels.py`); `results/exp29/levels_N480.json`; `P3` T10.5. First term at the edge 4.9 to 30.7 — ARITH (2c(1 − ln 2)).
- Finding 11 (b): 1,223 levels; x up to 59.5, 28.8, 14.4; windows 0.044 to 0.115, 0.048 to 0.121, 0.018 to 0.101 — `results/exp29/far_levels_c5.log`, `_c8.log`, `_c13.log` and the `.json` files (`experiments/exp29e_far_levels.py`); `FINDINGS.md` F29.10 (corrected version). Plain means for x > 4: 0.087 (469 levels), 0.085 (398), 0.068 (256) — ARITH from the stored bins of `results/exp29/far_levels_c*.json` (weighted means of the bins with x > 4; also `RR2` point 12).
- Finding 11 (c): ripple rms 0.06, 0.10, 0.12, 0.18, 0.21, 0.19, 0.22 — `results/exp29/summary.json` (parts / wiggle / cutoffs / c / `level_shifts_in_mean_gaps` / `above_join_1.05_to_0.9_of_top` / `connes_fast_part_rms`); lines and exceptions — the same file (see Appendix F.3 below).
- Section 9.3, how sigma is computed (2 × sum over the zeros from 0.85 · 4 pi c to the 3000th zero; c = 5 from the first zero) — header of `T25/t7_ground_*.txt`; share below 0.9 · 4 pi c at most 4.7e-4 — `results/exp28/closed_form_check.json` (field `a_share_below_x`).
- Table 12 (shares against the arcsec law) — `T25/t7_ground_c5_N1920.txt`, `t7_ground_c13_N1920.txt`, `t7_ground_c20_N1920.txt`, `t7_ground_c30_N1440.txt` (`T25/t7_ground.py`); `P3` T7.6. Lattice tops 119, 28.8, 16.0, 7.06 — ARITH (N/N*).
- Finding 12: 0.016 (largest +0.0154), 0.024; for X >= 4: 0.013, 0.007, 0.008, 0.0003 (+0.0074 at c = 20, X = 4); up to 0.13, 0.05, 0.05, 0.03 near the edge — ARITH from Table 12 and the same files. Smaller matrices 0.015, 0.043, 0.009, 0.014, 0.012, 0.058, 0.085 — `results/exp28/closed_form_check.json` (`experiments/exp28b_closed_form.py`). Shares below the edge: 0.03 to 0.14, 0.19, 0.29 — the same file and Table 12; 0.23 and 0.17 at N nearest to N* (c = 13, 20) — `X31` part C5.
- Chehda 0.538, 0.835, 0.864 against 0.515, 0.805, 0.871 — `FINDINGS.md` "Prior-work check"; `LIT26`. "1.2, 2.8, 4.1 times the lattice top; 0.95, 0.85, 1.05" (if N = 80) — `RR2` point 48 (ARITH).
- Botha far end: (8c/T)(1 − (4.5 + …)/(4 pi c)) — `FINDINGS.md` "Prior-work check" (last paragraph); ARITH.
- Above the top of the lattice: ratios 0.99, 0.93, 0.88, 1.04, 1.69, 2.06, 2.26; "within 7%"; K = 24.7 against 8c = 104 (c = 13, N = 240, 40,000 zeros) — `REF2/checkD_identity.txt` (`REF2/checkD_identity.py`): CHECK FILE, made by the second referee.
- delta_4 exact over asymptotic: 0.762, 0.905, 0.938, 0.975, 0.984, 0.987 — `X31` part C0; `results/exp31/summary.json`; `R31` section 4.
- Finding 13 (a): rho at N nearest to N*, at 1.35 N*, at 2.7 N* (interpolated in ln rho) — `X31` parts C1, C3 (`experiments/exp31_analysis.py`). (b): 7.057 ± 0.005, 7.61 ± 0.10, 8.25 ± 0.31, 9.01 ± 0.24, 9.22 ± 0.06; borrowed laws 8.72 ± 0.36, 9.56 ± 0.56, 8.82 ± 0.51 — `X31` part C2 (laws P, Q, L); `R31` section 4; `FINDINGS.md` F31.6. Aitken 7.056, 7.774, 9.374; 8.906 one size earlier at c = 20; c = 13: steps −0.37, −0.36, stored Aitken power 0.04 and limit −2.98 — `T25/t8_kappa_N.txt`; `P3` T9.1.
- Finding 13 (d): ACL 7.06, 9.49, 16 to 19 — `writeup/novelty_exp19.md`; ours 7.0571, 9.4929 at N = 1920 — `X31` part A4; `T25/t8_kappa_N.txt`.
- "N = 4000 at lambda^2 = 250 is 1.45 N*", "10 to 12" — ARITH (a guess, said so in the note).
- 3.317 = 3/(2 sqrt2 N_2); kappa_eff = 2.1, 2.3, 2.5; 2.6 to 2.9; below 2.86 at c = 13; ln(4c) = 3.0 to 5.3 — ARITH from Finding 13 (b).

## Section 10 and 11

- All numbers repeat those of Appendix G and of the sections above. Section 11 item 2, "within 6% to 25%" — `FINDINGS.md` F32.4; `P3E`.

## Appendix B (proof of Theorem 2)

- "checked numerically to 40 digits" (identity for R_1) — checked for this note with mpmath (not stored); the same identity to 15 digits: `T25/c3_lemma_checks.txt` (`T25/c3_lemma_checks.py`), `T25/p1_defect_orders.txt`.

## Appendix E (side results)

- Relative differences below 1e-145, 1e-160, 1e-200 for the Bessel series — `T25/c1_exact_checks.txt`, `T25/c1b_bessel_odd.txt` (`c1_exact_checks.py`, `c1b_bessel_odd.py`).

## Appendix F (near and above the turning point)

- Uniform formula: 0.28/a to 0.39/a (modulus), 0.22/a (phase) — `T25/t7_uniform.txt` (`T25/t7_uniform.py`), `T25/t10_phase.txt` (`T25/t10_phase.py`).
- t_tp = 4 pi c − 4.5; unit of Z = 6.9, 10.8, 18.5 — ARITH.
- Table 13 (last good zero): observed — `TH/t4_zeros.txt` (`TH/t4_zeros.py`); row c = 100: `REF2/checkE_c100_prediction.txt`, `results/exp31/runs/zeros_c100_N924.json`. "Law, nothing fitted" — `T25/t7_errlaw.txt` (`T25/t7_errlaw.py`), `T25/t7_lastzero.txt`; c = 100 (829 at 1219.1, with the eigenvalue of the run): `REF2/checkE_c100_prediction.txt` (block E3). Last two columns (closed form (22) with the coefficient 2.5 and 4 pi c − 4.5; zero below the height) — ARITH from the printed formula and `data/zeros_float_100000.npy` (heights 50.4, 86.8, 148.0, 234.3, 358.2, 482.4, 606.8, 1230.7; `RR2` point 6 has the same heights). The earlier column (Z = 1.5, exact turning point) is in `T25/t7_lastzero.txt` and is not used. The old fit with S = 16 — `TH/t4_predict.txt` (not used).
- Finding 14: 0.76 to 0.97 — `TH/t4_zeros.txt`; 0.968 to 1.035 — Table 8 and `results/exp24/summary.json`; 0.986, 0.988, 0.999 — Table 10; 153 zeros (8, 12, 16, 22, 27, 32, 36), geometric means 0.99 … 0.61, single ratios 0.13 to 5.0 — `T25/t7_errlaw.txt`; `P3` T7.5.
- Phi_A/pi = 0.01 at Z = 1.5813; 1.5813 · 2^(2/3) = 2.510 — `REF2/checkB_formulas.txt`; recomputed with mpmath for this note.
- Misses +1, 0, 0, +3, +2, 0, −1 and +4 — ARITH from Table 13. lambda^2 = 250: 3108.0 (zero 2575) — ARITH from the printed formula; 3093.2 (zero 2561, with ACL's eigenvalue at N = 4000) — `T25/t7_lastzero.txt`.
- Checks of the level formula: 2c(1 − ln 2) − 11/8 = 6.60, 29.31; measured 6.60, 29.46 — ARITH; `results/exp29/above_join.json` (`experiments/exp29b_above_join.py`); `FINDINGS.md` F29.2.
- Rest of the level formula: prediction 0.066 down to 0.040 — ARITH (formula in the note); ratios 1.86, 1.81, 1.48 — ARITH from the stored window means of `results/exp29/far_levels_c*.json`; scatter 0.03 to 0.09 — `results/exp29/far_levels_c*.log`. eta' = 0.58 ± 0.05, 0.73 ± 0.08 (and 0.23, 0.38; 1.3 to 1.7 ± 0.6 to 0.7), fit range — `T25/t10_levels.txt`; `P3` T10.5; eta = 0.51, 0.85 — Table 7.
- Ripple: line strengths at c = 13 and 20; variance explained 0.69, 0.76 against 0.04, 0.08 — `results/exp29/summary.json` (`experiments/exp29_connes_valley.py`); `writeup/exp29_report.md`; `FINDINGS.md` F29.3.
- Side waves in the transform (ratios 0.99 to 1.10 … 1.08 to 1.26 at the primes; 1.14 to 2.3 at higher prime powers; 0.004 to 0.06 against 0.09 to 0.23) — `T25/edge_sidewaves.txt` (`T25/edge_sidewaves.py`); `FINDINGS.md` F32.3; `P3E`. The ranges are the full ranges of the file (re-derived with a small script).
- Wave constant B^2, "1 − 1.2/c" — `T25/t9_wave_const.txt` (`T25/t9_wave_const.py`); `P3` T11.3. 3.317 ln(4c) = 9.9 to 17.6 — ARITH; `P3` T11.4.

## Appendix G (other L-functions and controls)

- Finding 15 (a) to (c), (e), (f) (characters) — `results/exp26/summary.json`, `results/exp26/run_analysis.log`, `run_eps.log` (`experiments/exp26_runs.py`, `exp26_analysis.py`); `R26` sections 7.1 to 7.7; `FINDINGS.md` F26.1 to F26.7.
- Finding 15 (d) (2,090 zeros; 0.6%, 1.0%, 1.4%, 2.6%) — `results/exp28/closed_form_characters.json` (`experiments/exp28c_closed_form_characters.py`); `FINDINGS.md` F28.8 (b').
- Finding 15 (g) (2,978 zeros of F; family differences from the runs with d >= 10) — `results/exp29/above_join_characters.json`, `results/exp29/run_above_join_characters.log` (`experiments/exp29c_above_join_characters.py`); `T25/t10_chars.txt`; `FINDINGS.md` F29.8. Predicted differences — ARITH (−(1/2pi) arcsin(1/x) per index step).
- Finding 16 (odd block): (a), (b), (e) — `results/exp26/summary.json`, `results/exp26/run_odd.log`; `R26` section 7.6. (c), (d): free powers 3.69 / 3.64 / 3.49, 3.78 / 3.73 / 3.68, 3.89 / 3.83 / 3.87; 3.72, 3.61, 3.56 for d from 4, 8, 10; rms 0.11 to 0.17 against 0.35 to 0.49 and 0.21 to 0.27 against 0.32 to 0.36; even characters 2.43 to 2.78, zeta 6.96 to 7.14 — `results/exp26/odd_block_refit.txt` (and `.json`; script `experiments/exp26b_odd_block_refit.py`).
- Open points for characters (standard deviation 7% to 13%; 1.98, 2.11, 2.75) — `results/exp26/summary.json`; `R26` section 7.2 (table of fitted indices). Single jumps 20% to 28% — `RR2` point 15 (from `results/exp26/summary.json`; LOG).
- Davenport–Heilbronn onset: sign changes 30.989 … 30.572 for N = 60 … 1920 — `results/exp17/summary.json` (key `dh_cstar`), `results/exp17/NOTES.md`; `FINDINGS.md` F4.2 and F17.3. Positive at c = 30.57 and negative at c = 30.572174072265625 for N = 1920 (ball arithmetic) — `results/exp17/NOTES.md` sections 2 and 4, `results/exp17/log_cstar_dh.txt` (`experiments/exp17_checks.py`, `exp17_nsweep.py`).
- Table 14 and Finding 17 (Davenport–Heilbronn; 174 runs: 22 runs behind the table, 26 controls; yardstick; ten cut-offs; factor differences; N-dependence at c = 30; lowest state after the sign change; closest state 2.75, 0.43 … 0.093; off-line pair at height 85.7; changes 0.005 to 0.024 between N = 160 and 240) — `results/exp30/summary.json` (table T1, controls, matrix-size checks), `results/exp30/run.log` (`experiments/exp30_runs.py`, `exp30_analysis.py`); `R30`; `FINDINGS.md` F30.1 to F30.3.
- Finding 18 (ladder): (a) 7.2 to 12.4 and 1.4 to 2.2, counts c − 1 and c − 2, factors 1.05 to 1.40; (b) 135 of 137 — `results/exp27/h1_ladder.json`, `results/exp27/run.log` (tables T1 to T16), `summary.json`. (c) 125 states; 0.0055% to 10% (variable t^2), 0.0024% to 6.1% (stretched variable), 1.2% to 25% (Xi^2 alone); example zeros — `results/exp27/h3_ortho.json` (`experiments/exp27_analysis.py`, function `stretch`). (d) 11,025 zeros; exception at c = 5; 4% to 7% — `results/exp27/run.log`, `summary.json`. (e) by K — `results/exp27/h5_mix.json`. (`experiments/exp27_runs.py`, `exp27_analysis.py`; `writeup/exp27_report.md`; `FINDINGS.md` F27.1 to F27.4.) Literature search for this subsection — `LIT24` sections 3.2, 3.3.

## Appendix H (matrix size: further data)

- ACL at lambda^2 = 256, N = 1500: eps = 6.142e-1195 and the quotations — `QC` item A20; `FINDINGS.md` F24.5. Excess +0.01 … +3.34 — `REF/check4_zero_law.txt` part (b).
- Finding 19 (a), (b): 0.14 digit; 31.59 = 23.95 + 0.17 + 7.47 — `results/exp28/summary.json` (`experiments/exp28_grid.py`, `exp28_analysis.py`); `writeup/exp28_report.md` section 7; `FINDINGS.md` F28.5.
- Finding 19 (c): (a_2, a_4), in decimal digits (the script divides by ln 10, `experiments/exp28_analysis.py` line 395) — `results/exp28/summary.json`; 0.41, 1.12, 2.07, 3.24 (coefficients extrapolated in 1/c) — `writeup/exp28_report.md` sections 7.1, 7.2; `FINDINGS.md` F28.5; 0.39, 1.09, 2.00, 3.13 (coefficients of c = 50) — ARITH; 0.39, 1.13, 2.10, 3.30 — `FINDINGS.md` F24.5.
- Brackets 60–80 … 560–600; 921; 900 to 950; eps = 7.76e-530 at N = 1200 (c = 100) — `results/exp17/summary.json` (key `zeta_N_dependence`), `results/exp17/NOTES.md` (table at lines 189 to 208); `FINDINGS.md` F17.2. Distances of the brackets from 2c ln c (0.1% to 5.0%; 6.5% to 34%) — ARITH.
- n* = 14, 30, 63, 117, 201, 288, 390; 0.87 to 0.997; Tail(4 pi c)/eps between 0.46 and 0.75 — `TH/t4_tail.txt` (`TH/t4_tail.py`); `FINDINGS.md` F19.4; `P3` T8.3.

## Numbers that do not rest on a result file of an experiment

The note says in "Code and data" that a few numbers rest on a report or a check file. They are:

- Checks made by the second referee (`results/noteD_referee2/`, scripts `checkA` … `checkE` beside the outputs): the complex values of a·theta and the case n = 4; the share of the part with m_0; the phase of G^P; the entries of Table 5 for |G^P| and the value 0.1195; the shares above the top of the lattice and the law with the logarithm (K = 24.7); the outcome of the two predictions at c = 100 with the recipes of the law (11643.2, 11649.5, zero 829); Z = 1.5813.
- Checks made by the first referee (`results/noteD_referee/`): the columns "measured" and "law" of Table 8, Finding 5, Finding 6, the column "without T_k" of Table 9, the excess at lambda^2 = 256, the values at c = 67.
- From reports or the project log only (LOG): the shape ratio at N = N* (0.68 to 1.06; 0.55 to 0.85; `P3` T8); the count "eight of 67 quotations"; the single jumps of 20% to 28% for characters; the values 0.41, 1.12, 2.07, 3.24 and 0.39, 1.13, 2.10, 3.30 of Finding 19 (c); the wording of Luekens on the level 8 (project log; the paper was read as text only); Osman's third table.
- The identity for R_1 "to 40 digits" (Appendix B) was checked with mpmath for this note and is not stored.
- ARITH items were computed by hand, with a few lines of mpmath, or with a small script from the numbers and files named; none of them needs an eigenvector. Among them: the last two columns of Table 13, the plain means 0.087, 0.085, 0.068 of Finding 11 (b), the ratios 1.86, 1.81, 1.48 of Appendix F.3, the per-mode steps at c = 25, and the distances of the size brackets from 2c ln c.
- The registered prediction for c = 90 (commit 62c0d1e) was tested after the second revision; the paragraph on it was added by the coordinator on 25 December 2026 (see the entry above).
