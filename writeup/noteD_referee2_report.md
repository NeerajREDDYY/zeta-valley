# Second referee report on `writeup/noteD_factor_law.tex`

"The ground state of the truncated Weil form as Xi times an explicit factor: a theorem for the prolate model, numerical findings for the true state" (draft of 25 December 2026, 1165 source lines, 40 pages; file dated 25 December 02:33).

Report written 25 December 2026 by an independent referee with no stake in the note.

**What was done.** The whole source was read. Every theorem, proposition, lemma and corollary, and the proofs in Appendices B, C, D and the proof of the Bessel series in `writeup/phase3_proofs.md` (part A4), were followed step by step by hand. Five small check scripts of my own were run (mpmath, one process at a time, at most 60 seconds and 70 MB each); they are in `results/noteD_referee2/`. Numbers were traced to the stored files; three helper agents did part of the tracing and the comparison of the quotations with the four literature files. In the tables below **R** means: I opened the stored file myself or recomputed the number; **H** means: traced by a helper and not re-opened by me. Every point in part B rests on R unless marked H. The first referee report was read only after my own view was formed.

**Limits.** No ground state and no eigenvalue was computed. No web access was used, so "matches" for outside sources means "matches the project's own records". No existing file was changed, nothing was committed, no process was touched.

**Line numbers** ("l.") are lines of `writeup/noteD_factor_law.tex`.

**Count:** 16 MUST FIX, 18 SHOULD FIX, 14 MINOR. 63 numbers or groups of numbers spot-checked: 29 agree, 29 are wrong, unsupported, selected or to be updated, 5 are rounded in the note's favour. 31 independent checks: 28 confirm the note, 1 refutes a printed statement, 1 restricts the scope of a finding, 1 tests the two registered predictions for c = 100 against the run that finished during this review (one holds to 0.06%, one fails by five zeros).

---

## A. Verdict (five lines)

1. The mathematics that is labelled Theorem is correct: I found no error in Proposition 1, Theorem 2 with its four lemmas, Lemma 3, the corollaries, Theorem 7 (the identity) or the size inequality, and my own independent code confirms them.
2. The abstract, the title and l.399 claim more than is proved: the theorem is about single prolate functions measured against their edge value, not about "the prolate trial function" (the note says so itself at l.254).
3. The statements about the extra factor (its shape "to about 1%", its limit for large matrices, "does not fall with c") and about the limit of eps/delta_4 go beyond the stored data, and the project's own later record says that this factor is partly known (Luekens).
4. Of the 63 numbers or groups of numbers I checked, 34 are wrong, unsupported, selected or rounded in the note's favour, most of them in Sections 8 and 9 and Appendices F to H; one printed statement of the edge heuristic is false (Z = 1.58, not 1.55), and the registered prediction "zero 840" for c = 100 fails by five zeros in the run that has now finished.
5. Not ready to be sent out. The core (Sections 5 and 6; Tables 2 to 5 and 7 to 9 up to a few last digits) is sound; the fixes are text and numbers, no new computation is needed.

---

## B. MUST FIX

### 1. The shape of the extra factor, "(cos p/2)^(-eta) to about 1%", rests on one run. All other stored runs contradict "1%".

**Place.** Abstract l.44 ("an extra term, close to -eta ln cos(p/2)"); (S4) l.162 ("f_1(x) - eta ln cos(p/2) to about 1% in shape for a large matrix"); Finding 4(a) l.462 to 465 ("So, to about 1%, G = G^P (cos p/2)^(-eta)"); Finding 6 l.515; Section 11 item 2, l.765.

**What is wrong.** The stored file `results/exp25_theory/t8_shape.txt` has this test for seven runs. The ratio D/(-ln cos(p/2)) is flat only at c = 20, N = 1920:

| run | N/N* | first lattice point | at t/c near 10 (x near 0.79) | change | at t/c near 11 (x near 0.87) | change |
|---|---|---|---|---|---|---|
| c = 20, N = 1920 | 16 | 0.6524 | 0.6612 | 1.3% | 0.6610 | 1.3% |
| c = 5, N = 1920 | 119 | 0.6534 | 0.7505 (t/c = 7.8; above it 0.92, 0.49, 0.84) | 15% | irregular | - |
| c = 8, N = 1920 | 58 | 0.7810 | 0.9640 | 23% | 0.7286 | irregular |
| c = 13, N = 1920 | 29 | 0.3365 | 0.3805 | 13% | 0.4206 | 25% |
| c = 30, N = 1440 | 7 | 0.8227 | 0.8890 | 8% | 0.9291 | 13% |
| c = 40, N = 800 | 2.7 | 1.0438 | 1.1057 | 6% | 1.1358 | 9% |
| c = 50, N = 1040 | 2.7 | 1.1911 | 1.2841 | 8% | 1.3321 | 12% |

The same file has a second form, D/(-(1/4) ln cos p). Over the ten heights it is flatter than the form of the note at c = 13 (3.4% against 13%), c = 5 (8% against 15%), c = 8 (9% against 23%), c = 30 (5.5% against 8%) and c = 50 (6% against 8%); the form of the note is flatter only at c = 20 and c = 40. At c = 5 and 8 the matrices are larger (119 and 58 times N*) than at c = 20, and the note calls their limits "reached", yet the shape misses by 15% and 23%. The note's sentence (c), "For N near N* the shape is not clean", hides this: the shape is not clean at 29, 58 and 119 N* either.

Finding 6 shows the same: (cos p/2)^(2 eta) gives 0.949, 0.848, 0.773, 0.735, 0.675 where the measured ratio is 0.946, 0.828, 0.733, 0.680, 0.592. In the logarithm the factor explains 94%, 87%, 83%, 80%, 75%; the part it misses grows with x.

A second, smaller error in the same sentence: the drifts "1.58, 1.17, 0.83 over the same range" (ten heights, x up to 0.793) belong to eleven heights (x up to 0.876). Over the ten heights quoted the same file gives 1.40, 1.13, 0.89 (0.6541 to 0.9141, 0.1632 to 0.1839, 0.6518 to 0.5802). The competing forms are made to look worse than they are.

**Fix.** Say "at one run (c = 20, N = 16 N*) the ratio is constant to 1.3%; at the six other runs it changes by 6% to 23% over the same ten heights, and at five of the seven runs the form -(1/4) ln cos p is flatter". Remove "to about 1%" from (S4) and from Finding 4(a) as a general statement, and "close to -eta ln cos(p/2)" from the abstract, or restrict them to that run. Give the true drifts for the ten heights. D is taken against the window model, not against G^P (H); say so.

### 2. The limits of eta and of eps/delta_4 for large matrices are stated more firmly than the stored sequences allow.

**Place.** Abstract l.44 ("about 0.3 at c = 13. It does not fall with c"); (S4) l.162; Finding 4(b) l.465 ("The limit for large N is reached at three cut-offs"; "A second, independent extrapolation"; "about 0.3 at c = 13, with no trend toward zero"); Table 6 caption l.484 ("(Aitken)"; "spread below 0.01 in every run"); Finding 13(b), (c) l.742 ("9.30 +- 0.09 (13)"; "about 9 from c = 13 to 50"); (S13) l.171; l.765; l.768.

**What is wrong** (all from `results/exp25_theory/t8_kappa_N.txt`; eta = 128 pi^2 kappa).

- c = 13. eta = 0.716, 0.509, 0.418, 0.339 at N = 240, 480, 960, 1920. The last two steps are -0.091 and -0.079 (ratio 0.87): such a sequence gives no limit. The stored Aitken limits are -0.095, +0.348, -0.200 for the three triples; the last one (the largest matrices) is negative. "About 0.3" comes from fits with a forced power (0.299, 0.354, 0.381 in this file); two of these three "limits" lie above the last measured value 0.339 although the sequence is falling. The data do not exclude a limit near zero. The same holds for eps/delta_4: the stored Aitken estimate for N = 480, 960, 1920 is "power p = 0.04, limit = -2.98", that is no convergence, and the last two steps are -0.374 and -0.364. "9.30 +- 0.09" cannot be printed next to that; the three power fits in this file give 9.26, 9.53, 9.66, and the last two are above the last measured value 9.493, which is impossible because eps_N can only fall with N. The note itself says two lines later that "the safe statement is rho < 9.493". Then (S13) "about 9 for c = 13 to 50" and l.768 lose their first cut-off.
- c = 20. The Aitken limit is 0.500 from N = 240, 480, 960 and 0.644 from N = 480, 960, 1920. One more matrix size moved it by 0.14. The note prints 0.644 as "reached".
- c = 30 is not an Aitken limit: the file says "Aitken limit none", and "0.67 to 0.80" is the range of three fits with a forced power through three points (0.669, 0.755, 0.797). The caption of Table 6 says "(Aitken)". At c = 40 and 50 the file has one usable matrix size each, so the values "9.56 +- 0.56, 8.82 +- 0.51" of Finding 13(b) cannot come from these sequences; the "three fitted laws" are taken over from other cut-offs (H).
- "A second, independent extrapolation" uses the same kappa(N) and the eps/delta_4 of the same runs (kappa at infinity = kappa at the largest N minus a slope times the remaining fall of eps/delta_4) (H). It is not independent.
- "It does not fall with c" rests on four cut-offs (5, 8, 20, 30) with limits 0.66, 0.79, 0.64 (moved by 0.14 with the last size) and "0.67 to 0.80 (rough)". At fixed relative size N = N* eta falls with c, as the note says itself at l.591: 0.87, 0.78, 0.66, 0.69, 0.62, 0.57, 0.55 for c = 13 to 50, and 0.46 at c = 80 (Table 9). So the abstract's sentence is a statement about four extrapolations, and should say so.
- Table 6: six entries do not match the file: 0.791 (stored 0.7904), 0.975 (0.9756), 0.995 (0.9956), 1.263 (1.2639), 1.083 (1.0822), 0.68 (0.6891; l.591 prints 0.69). The caption says "their spread is below 0.01 in every run"; the stored spread is 0.0114, 0.0115, 0.0126 at c = 30 (N = 280), 40 (N = 400), 50 (N = 520). l.465 "0.55 to 0.68" then reads 0.55 to 0.69.

**Fix.** Abstract: "extrapolated to large matrices eta is about 0.65 to 0.8 at c = 5, 8, 20 (c = 30: rough); at c = 13 the sequence has not converged and its limit is not known; among these few cut-offs no trend with c is visible". Delete "9.30 +- 0.09" and write "c = 13: not converged, below 9.49". Replace "independent" by "a second extrapolation of the same data". Correct the caption and the six entries.

### 3. The extra factor is partly known (Luekens, 1 November 2026) by the project's own record; the note calls it unexplained and gives no credit.

**Place.** Abstract l.44 ("we cannot explain it; this is the main open point"); (S4); Section 7.2; l.765 ("We have no explanation and no formula for eta").

**Evidence.** `FINDINGS.md` l.1037, item F32.2 (commit 8969412, 25 December 02:47, nine minutes after the commit of the note): "The extra factor is PARTLY KNOWN. Luekens (1 November 2026) measured exactly this weight: the true state leaves the guess 'along the second even eigenvector, the window-limited oscillator state of level 8', with a8 = 0.013/c^2. Our delta is his a8 ... checked at seven cut-offs, and his numbers are reproduced at his matrix sizes". `writeup/phase3_edge.md` l.131 to 132: "the extra factor of phase 3 and Luekens's level-8 admixture are one and the same thing". The same record gives a mechanism (F32.1) and says what Luekens does not have (the fall with the matrix size). I did not read Luekens's paper; I report the project's record.

**Fix.** Cite Luekens for the first measurement of this deviation, in Section 4 (table and "What follows"), in Section 7.2 and in Appendix A. Restate what is the note's own: the factor seen below the edge at the lattice points, its dependence on N, its values for large matrices. Replace "we cannot explain it" by what F32.1 and F32.4 support, with their limits.

### 4. Title, abstract and l.399 say that the law for the prolate trial function is a theorem. It is not; l.254 of the note says why.

**Place.** Title ("a theorem for the prolate model"); abstract l.43 ("Proved: ... For the prolate trial function of Connes, Consani and Moscovici this reads 'transform = Xi x exp(c g + f_{1,4})'"); Introduction l.56 ("This is a statement about the trial function of CCM and ACL ('the prolate model')"); l.399 ("The input 'F = A Xi e^(c g + f_1)' is a theorem only for the prolate model").

**What is wrong.** Theorem 2 and Corollary 5 control one prolate function psi_n against its value at the edge, psi_n(1), and only in modulus. The factor G^P of (eq:GP) is normalised at t = 0 and is a combination of m_0 and m_4. To reach it one needs three more things, none proved in the note:
(i) the connection between centre and edge, E_n(a) -> 0, which l.254 cites to Dunster, "which we read in part and did not reduce to our form by hand";
(ii) that the m_0 part does not matter. It has another shape (f_{1,0}, not f_{1,4}), so its relative weight must tend to zero uniformly in x. This is not stated anywhere. My computation at c = 13 gives a share of 4.5e-3 at t/c = 1 falling to 1.6e-5 at x = 0.9, so it is true numerically, but it is not proved;
(iii) the step from the model on all u > 0 to the trial function k_lambda on the window (l.123: "numerically ... at most 0.0002").
The body is honest about (i) at l.254. The title, the abstract, l.56 and l.399 are not.

Two smaller points in the same sentence of the abstract. "equals that of the Hermite function" holds for the modulus only (Corollary 5 is about ln|m_n|); the phase is in Theorem 2 but is not compared with the Hermite function. And the comparison is up to a constant that depends on a.

**Fix.** Title: "a theorem for prolate functions". Abstract: "Proved: for every prolate function, the modulus of the Mellin transform ... . For the prolate trial function this gives 'transform = Xi x exp(c g + f_{1,4})' if a cited connection formula is granted; it is certified at c = 5, 13, 30, 50." At l.399 write "is certified at four cut-offs and proved up to a cited connection formula". Add (ii) to the list at l.254.

### 5. Two "Certified" bounds are printed too small; one certified sentence has no stored support; one table column is mislabelled.

**Place.** (S2) l.160; Certified statement 1, l.273 to 275; Table 5, columns 8 to 10, l.441.

- (S2): "|ln G^P(tau_j) - c g - f_1| <= 0.366, 0.182, 0.060, 0.035". The certified bounds (Table 2) are 0.36588037, 0.18240853, 0.05954405, 0.03504341. The second and the fourth were rounded down, so the printed inequalities are false: my own value at c = 13, j = 60 (x = 0.8997) is 0.18240852 > 0.182 (`checkA_prolate.txt`, block A4). Write 0.366, 0.183, 0.060, 0.036.
- "The difference ln G^P - c g - f_1 is positive at every lattice point tested" stands under the label Certified. The stored outputs (`results/exp25_theory/a2_certify_c13.txt` and its three companions) hold a certified bound for the largest absolute value and six sample values per cut-off, not the sign at every point. Either store the signs or move the sentence out of the certified statement. (Table 2 itself rounds its bounds upwards, as it must; only (S2) does not.)
- Table 5, header "model: c (ln G^P - c g - f_1)". The entry 0.7792 (c = 13, t/c = 10) is the window model, not G^P. For G^P as defined in (eq:GP) I get 0.78195; the entries at t/c = 1 and 4 (0.0029, 0.0503) agree with G^P to the digits printed. Either relabel the columns or recompute them.
- G^P as defined in (eq:GP) is complex: the factor lambda^(it) is left out, and even at the lattice points, where that factor is +-1, the phase is not zero (-0.0233 at c = 13, j = 60; below 1e-37 at j = 20). "ln G^P" in (S2), Table 2 and Certified statement 1 must be "ln |G^P|".

### 6. The edge heuristic prints a false number, the table column "closed form (eq:tlast)" was not computed from the printed formula, and the registered prediction "zero number 840" hangs on 0.02 in height and has now failed by five zeros.

**Place.** Heuristic derivation l.1062 to 1064 ("Since Phi_A(Z)/pi = 0.01 at Z = 1.55"); (eq:tlast) l.559 to 561; Table 12, last two columns; l.561 and l.597 ("the height 1231.7 (zero number 840)"; "the height 3109").

**What is wrong.**
- Phi_A(Z)/pi = 0.01 holds at Z = 1.5813, not at 1.55. At Z = 1.55 it is 0.01079; at Z = 1.5 it is 0.01215 (`checkB_formulas.txt`).
- Three coefficients are in play: 1.5813 x 2^(2/3) = 2.510 (true), 1.55 x 2^(2/3) = 2.460 (the text), 1.5 x 2^(2/3) = 2.381 (the script: `results/exp25_theory/t7_lastzero.txt` says "(P2) closed form, Zs = 1.5"). The note prints 2.4.
- The script also uses the exact turning point, not "4 pi c - 4.5". So the column of Table 12 is not the printed formula. Printed formula: 50.76, 87.17, 148.45, 234.81, 358.73, 483.01, 607.50; table: 50.6, 87.1, 148.5, 234.9, 358.8, 483.1, 607.6. With the true coefficient: 50.41, 86.77, 147.97, 234.25, 358.10, 482.31, 606.75.
- c = 100. The file gives 1231.7 with Zs = 1.5. The printed formula gives 1231.58; the zero 840 is at 1231.562, so "zero 840" holds by 0.02. With the true Z the height is 1230.64 and the zero below it is number 839. The same file has a second prediction, "(P1) no fitted number", which Table 12 calls "law, nothing fitted": zero 835 at 1225.9 (with "eps = 12.3 delta_4 assumed"). The note registers only the more favourable one and does not mention the other.
- lambda^2 = 250: "it gives the height 3109, where ACL report that the agreement disappears near t = 3110". The law with nothing fitted gives 3093.2 (zero 2561) in the same file; this is not quoted. "Disappears" is also not the 1% criterion.

**Added while this report was being written: the run at c = 100 has finished.** `results/exp31/runs/zeros_c100_N924.json` was stored at 03:53 on 25 December (not my process; I only read the file; `results/noteD_referee2/checkE_c100_prediction.txt`).
- First zero: (z_1 - gamma_1)/eps_N = 11649.74. The registered 11642.5 is 0.062% low; the recipe of Table 9, column (ii), gives 11643.24, 0.056% low, in line with 0.09% and 0.07% at c = 64 and 80. This prediction holds.
- Last good zero, with the definition used for Table 12 ("last right zero before the first miss"): zero 835 at 1225.9; the first miss is zero 836 (error 2.5% of a gap). The registered prediction, zero 840 at 1231.7, is five zeros too high, more than the "0 to 3 zeros" of l.561. With the true Z it would be zero 839, four too high.
- The other prediction in the stored file, "(P1) no fitted number", says 835 at 1225.9 and so agrees, but by accident: it assumed eps = 12.3 delta_4, and the eigenvalue of the run is 2.8 times larger (log10 eps_N = -528.84 against -529.29). With the eigenvalue of the run the same law gives zero 829 at 1219.1, six zeros too low (my recomputation; with the assumed eigenvalue it reproduces 835). This continues the column "law, nothing fitted" of Table 12, which is low by 1, 3, 5 zeros at c = 30, 40, 50.
So at c = 100 neither form gives the last good zero to better than five or six zeros, on opposite sides. The note must report this outcome as it is, and "misses the observed last zero by 0 to 3 zeros" must be limited to c <= 50.

**Fix.** Correct Z to 1.58 and the coefficient to 2.5, recompute the column from the printed formula (the fit to the observed zeros gets slightly better at c = 5 to 40), add the row c = 100 with the observed zero 835 and both predictions, and say that the prediction of 25 December was made with Z = 1.5.

### 7. Wrong or unsupported credit.

- **l.803**: "The two tables are not independent: by Groskin's own account Osman's values agree with his in every printed digit of the c = 23 row." Groskin's sentence (`papers/2605.20224/main.tex` l.2459 to 2462) is: "M. Osman reports agreement in every printed digit of the c=23 row of Table [sobolev-scaling], measured with his own harness ... This is a printed-decimal agreement claim on one row, not a spectrum reproduction." That table lists a convergence exponent s(c) (row c = 23: 46.1, R^2 = 1.00), not the ratio. So the note misreports the source. What is true: Osman's 9097.646 equals the N = 120, T = 400 entry 9097.646419 of Groskin's ancillary file `anc/results_N_sweep_c23.json`. That two computations of one quantity agree does not make them "not independent"; Groskin says "with his own harness". (This sentence came in through point 15(c) of the first referee report, which misread the same line.) Fix: "Osman's value at c = 23 agrees to all printed digits with the N = 120, T = 400 entry of Groskin's ancillary file." Consequence for l.512: the cut-off behind Osman's numbers is then T = 400, not "T = 800 ... in their computations".
- **l.152**: "the day our repository became public (24 December 2026)". The local git history starts on 4 December 2026 (d25828d and four more commits that day, one of them "Add the repository link to the paper drafts and guides"). 24 December (1dd1185, 21:29) is the commit that brought experiment 24 into the repository. l.797 says it correctly ("was placed in the public repository on 24 December 2026"). Correct l.152 and `noteD_sources.md` l.38 (H). I could not check the remote, so I do not know on which day the repository was opened to the public; the note should give the date that can be shown.
- **l.807** and Table 1: "He [Botha] credits rStation paper 67 for the first proofs." The project's record (`writeup/phase3_edge.md` l.85 to 87) has this for the edge traces and the Hadamard formula only, not for the kinks and not for the tail law, which is the result the note uses. The bibliography says paper 67 was not read. Write "for the first proofs of the edge traces and of the derivative formula".
- **l.429** and l.152: "conjectured in rStation papers 80 and 81". By the project's records the conjecture is in paper 80 only, and for real odd characters (H). l.152 has "Conjecture 4.2(b) of paper 80 with d = c" correctly; make l.429 agree.
- **l.287**: `\cite[Section~4]{CCM2025}` for the explicit formula. In the arXiv source (`papers/2511.22755/mc2arXiv.tex`) the explicit formula is in Section 3, "The Weil quadratic form QW" (l.400 to 428); Section 4 is "The matrix of QW_lambda in the basis V_n".
- **Footnote, l.70**: "the later preprints that discuss the announcement were not read by us". `writeup/lit_update_dec24.md` records that abstracts and one TeX source were read, and that one abstract mentions a critique (H; this was point 18(c) of the first report and is still open). Write what was read, and mention that a critique is on record and was not read.
- **S12, l.152(iv), l.735**: "the far end of the arcsec law is a theorem of Botha". Botha's paper is version 0.2.0, not refereed, its proofs were not checked by the project (H), the statement is for the eigenfunction of the full window form under the hypothesis "sector-simple" (quoted at l.807), and the step from his tail law to a share is the note's own arithmetic "in our reading of his normalisation" (l.735). See also point 8 for the finite matrix. Write "agrees with a tail law stated and proved by Botha (not refereed), in our reading of his normalisation".

### 8. The arcsec law: one false number, a wrong description of the method, and a scope that is wider than the data.

**Place.** Finding 12, l.720 to 726; l.699; l.735; (S12).

- "within 0.005 for X >= 4 at c = 20 and 30". The stored value at c = 20, X = 4 is 0.84655 against 0.83914: +0.0074 (`results/exp25_theory/t7_ground_c20_N1920.txt`). "Within 0.015 for X >= 2 at c = 13, 20, 30": the largest is 0.0154 at c = 20, X = 2.
- l.699: "(In the computations the sum runs over the first 100,000 zeros, which are on the line, plus an estimate of the tail.)" The files behind Table 11 say "2 * sum over the zeros from 0.85 R to the 3000th zero".
- Scope. Finding 12 says "For t > 4 pi c". All entries of Table 11 are below the top of the lattice tau_N. Above tau_N the shares of a computed (finite-N) state do not follow the arcsec law, and the logarithm that l.735 says "the data exclude" is present. Reason: for t above tau_N, F(t) is 2 sin(tL/2) S/(sqrt(L) t) with S = sum of xi_j, which is not zero; the mean of F(gamma)^2 times the density of zeros then gives a share above T of K (ln(T/2 pi) + 1)/T with K = 2 S^2/(pi L eps). My check on the stored state c = 13, N = 240 with 40,000 zeros (`checkD_identity.txt`): S = 5.29e-29, K = 24.7 (against 8c = 104); 1 - sigma(T) divided by the arcsec value is 0.99, 0.93, 0.88, 1.04, 1.69, 2.06, 2.26 at T = 0.5, 1, 2, 4, 8, 16, 30 times tau_N, and the formula with the logarithm fits the last three to 0.93, 1.04, 1.07. So "the far end of the arcsec law is a theorem of Botha" is not true for the objects that are computed; it can hold only for N = infinity, or for 4 pi c < t < tau_N.

**Fix.** Correct the two numbers and the description. State the finding for 4 pi c < t < tau_N and add one sentence on what happens above tau_N. Any tail estimate that uses 8c/T above tau_N should be replaced by the formula with the logarithm. In my check of Theorem 7 the tail of T_1 from this formula closes the identity to 2.9e-11 with 40,000 zeros (4.3e-10 with no tail); my first attempt, a tail proportional to 1/T after 3,000 zeros, left 7.5e-8.

### 9. The odd block: numbers to update from `results/exp26/odd_block_refit.txt`, and a false sentence.

**Place.** Section 10 item 3, l.756; Finding 16(c), (d), l.1115; l.1118.

| Note | Stored (largest matrix / k = 8 / infinite) |
|---|---|
| l.1115(c) "3.69, 3.78, 3.89 at the largest matrix" | 3.69, 3.78, 3.89: agrees |
| l.1115(c) "3.56, 3.65, 3.74 after extrapolation in N" | 3.49, 3.68, 3.87 |
| l.756, l.1118 "3.56 to 3.89" | 3.49 to 3.89 |
| l.1115(d) "spread 0.10 to 0.15, against 0.35 to 0.46 with 9/2" (mod 3, mod 4) | 0.15, 0.14, 0.11 and 0.15, 0.12, 0.17, against 0.40, 0.42, 0.49 and 0.35, 0.37, 0.41: so 0.11 to 0.17 against 0.35 to 0.49 |
| l.1115(d) mod 7 "0.18 to 0.23 against 0.32 to 0.39" | 0.23, 0.21, 0.27 against 0.32, 0.35, 0.36: so 0.21 to 0.27 against 0.32 to 0.36 |

l.1118: "Every power we measure at these d lies 0.1 to 0.6 above its half-integer (zeta: 4.71 against 9/2), so 3.56 to 3.89 is what the power 7/2 would look like." This is false by the note's own numbers at l.1106: 1.36 (mod 3) is 0.14 below 3/2; 1.54, 0.54, 0.53 are 0.04, 0.04, 0.03 above. With the stored refit the extrapolated odd-block power of mod 3 is 3.49, below 7/2, and the even characters give 2.62 and 2.43 around 5/2. Delete the sentence. The argument does not need it: 3.49, 3.68, 3.87 lie on both sides of 7/2 and far from 9/2. Also say that the columns "largest matrix" and "k = 8" use the older size correction (H), and that the free power falls when small d are dropped (3.72, 3.61, 3.56 for d from 4, 8, 10) (H). `noteD_sources.md` l.149 still says the refit "is stored only in FINDINGS.md".

### 10. Finding 17 (Davenport-Heilbronn) reports four chosen cut-offs. The other positive cut-offs in the same file do not support the conclusion.

**Place.** Finding 17(b), (c), l.1129; Section 10 item 4, l.757 ("the factor law holds for it as well as for a true character at the same d (misfit 0.07 to 0.16 against 0.09 to 0.15)"); l.1132.

**Evidence** (`results/exp30/summary.json`, table T1; misfit of Davenport-Heilbronn / of the character mod 4 at the same d, while the form is positive):

| c | 10 | 15 | 20 | 25 | 26 | 27 | 28 | 29 | 30 | 30.5 |
|---|---|---|---|---|---|---|---|---|---|---|
| DH | 0.472 | 0.156 | 0.369 | 0.069 | 0.163 | 0.105 | 0.108 | 0.281 | 0.011 | 0.358 |
| mod 4 | 0.381 | 0.128 | 0.178 | 0.092 | 0.115 | 0.148 | 0.116 | 0.133 | 0.095 | none |

The note quotes c = 25 to 28 only. Its yardstick is "d >= 5", which explains why c = 10 to 20 are left out, but the form is still positive at c = 29, 30 and 30.5 (d = 5.8 to 6.1), with the misfits 0.281, 0.011 and 0.358. At c = 20 and 29 the misfit of the Davenport-Heilbronn function is twice that of the character. In (c) the state closest to zero has the misfit 2.75 at c = 32, left out between "7 to 88" and "0.43 at c = 33". At c = 30.75 and 31 the form is negative and the lowest state has the misfit 0.42 and 0.51, not "7 to 88". In l.1132, "0.06 for the Davenport-Heilbronn function" is the value of another family in the file (H). The heading says "174 runs"; about 45 of them enter the finding (H).

**Fix.** Give the whole table. The conclusion becomes: "at seven of the nine cut-offs with a comparison the misfit is within a factor 1.5 of that of the character; at c = 20 and 29 it is twice as large, and at c = 30.5 it is 0.36; we do not know why."

### 11. Finding 18 (higher eigenvectors): (e) is false as stated; (c) and (d) leave out the cases that do not fit.

**Place.** l.1139.

- (e): "In random real combinations of the K lowest even states (200 draws each) every zeta zero below 2 pi c is kept in every draw (10 of 10, 21 of 21, 41 of 41, 73 of 73 zeros at c = 8, 13, 20, 30); between 0 and K-1 false zeros appear". `results/exp27/h5_mix.json`: at c = 8, K = 8 the mean number of zeros kept is 1.46 of 10 and there are 3 to 16 false zeros (K - 1 = 7); at c = 13, K = 16 it is 1.98 of 21 with 13 to 31 false zeros; at c = 5, K = 4 it is 2.7 of 4. The statement holds when the eigenvalue of the K-th state is still tiny (c = 8: K <= 4; c = 13: K <= 8; c = 20, 30: K <= 16). Say this, with K.
- (c): "0.002% to 6%" and the example zeros belong to a variant with a stretched variable; with the plain weight the range is 0.0055% to 10% (H). Name the variant.
- (d): "The errors have one sign only in the first three states" fails at c = 5 for the third odd state (H).
- (a): "about 12 ... 1.5 to 2" is 7.2 to 12.4 and 1.4 to 2.2 in the file (H).
- l.1136: "We made no separate literature search for this subsection" is contradicted by `writeup/lit_update_dec24.md` sections 3.2 and 3.3 (H). ACL's structure of the higher states (polynomial times the lowest) should be credited there (H).

### 12. Finding 11 (levels above the edge): a false range, three constants without a stored source, and "no systematic jump".

**Place.** l.694; (S11) l.169; l.766.

- (a) "between +0.01 and +0.19 for x >= 1.2". `results/exp25_theory/t10_levels.txt`: c = 13, x = 1.30: -0.045.
- (a) "with no systematic jump at the edge". In the same file, for c = 30, 40, 50 the window means are between -0.015 and +0.014 for x = 0.6 to 0.95, and +0.078, +0.078, +0.061 (c = 30), +0.007, +0.100, +0.179 (c = 40), +0.096, +0.171, +0.158 (c = 50) at x = 1.00, 1.05, 1.10. That is a step of about a tenth of a spacing at the edge. Also, the scatter "0.15 to 0.25" and "0.08 to 0.26" has its lower ends at c = 5, which is not in the stated range c = 8 to 50 (0.19 to 0.25 and 0.13 to 0.26 there).
- (a) "where the first term alone is 3 to 31 spacings" is the value at x = 1, not for x >= 1.2 (H).
- (b) "Fitted as a constant over all levels with x > 4 it is 0.065, 0.078, 0.072, that is 0.07 +- 0.01". These three numbers are in no stored file: `results/exp29/far_levels_c5.log`, `_c8.log`, `_c13.log` hold window means only. The plain means for x > 4 are 0.087, 0.085, 0.068; the note's numbers come out only as the constant of a fit that also contains cos 2 pi m and sin 2 pi m (H). "0.07 +- 0.01" is in (S11) and in Section 11.
- (c) "a ripple of 0.04 to 0.17 spacings" leaves out c = 30, 40, 50 (0.21, 0.19, 0.22) (H); "sharp lines at ... the prime powers q <= c and none elsewhere": the stored spectrum at c = 20 has no line at 16 and a weak line at 6 (H).

### 13. Finding 19(c): wrong unit, and numbers that do not come from the printed coefficients.

**Place.** l.1151.

"the loss from the shape, in natural logarithms and per unit of c, is a_2 x^2 + a_4 x^4". The script divides by ln 10 (`experiments/exp28_analysis.py` l.395), so the unit is decimal digits. With natural logarithms the scaled values would be 0.18 to 1.4 digits, not 0.41 to 3.24. The values "0.41, 1.12, 2.07, 3.24" come from coefficients extrapolated in 1/c; the printed coefficients of c = 50 give 0.39, 1.09, 2.00, 3.12 (H; my own arithmetic for the last: 256 x (0.7769 x 0.1232^2 + 1.837 x 0.1232^4) = 3.13). Say which coefficients were used.

### 14. Finding 9 (matrix size): the "measured" mean curve ends in an assumption, and three numbers are off.

**Place.** (S10) l.168; Finding 9(a), (c) l.617; l.622.

- `results/exp26/summary.json`: the curve is "value at kappa minus C(kappa); C = sum of the mean steps from kappa on plus a tail of a third of the last step" (`experiments/exp26_analysis.py` l.321). The steps were measured in 36, 102, 26, 15 and 1 cases. So "1.002 at 32 N*" rests on one run (step 0.0018) plus the assumed tail, and "1.001 at 64 N*" is the assumed tail alone (0.0018/3); nothing was measured there. The note gives "relative errors 0.04 ... 0.001" and does not mention the assumption.
- "1.060" (and "0.060" at l.622): stored 1.05947, so 1.059 and 0.059.
- "(c) eps_N still falls by 3.8% from N = 14 N* to N = 29 N*": 9.85677 to 9.49293 is 3.69%.
- l.622 "within 6% (within 10% at c = 13) only from 8 N* on": c = 8 has 1.0965 at 8 N* (H).
- (d) "At c = 25 and 35 the steps are even (0.2% to 1.9% per mode)": that range is for c = 35; c = 25 has steps of 2.08% and 4.81% (H).

### 15. Counts and ranges that do not match the stored files.

| Place | Note | Stored | File |
|---|---|---|---|
| l.329 | "matrix sizes from 0.49 N* to 7.2 N*" | c = 5, N = 240 is 14.9 N* | `results/exp28/runs/` |
| l.329 | "31 ground states" | 31 files: 3 of them at c = 17, 19, 23, which are not in the list of cut-offs, and 2 are repeats at higher precision; 26 distinct (c, N) at the seven cut-offs | same |
| l.329 | "closes to 7 digits" | 1.75e-7 at c = 50 (H) | `results/exp28/checks.json` |
| l.165, l.379 against l.329 | 1,031 against 1,032 zeros | 272 at c = 40; 271 comes from a cut x < 0.999 that is not stated; the columns of Table 3 cover 897 zeros (x < 0.9) (H) | `closed_form_check.json` |
| l.165, l.754, l.1105 | "2,076 zeros in 27 runs" | 2,090 | `results/exp28/closed_form_characters.json` |
| l.754, l.1108 | "2,979 zeros of F" | 2,978 | `results/exp29/above_join_characters.json` |
| l.426 | "the 18 values x = 0.05, 0.10, ..., 0.90" | the grid is 0.10, 0.15, ..., 0.95; 17 values up to 0.90 | `results/exp24/summary.json` |
| l.383 | "c = 20 and 40 are about three times worse than c = 13, 30, 50" | ratios 0.6 to 12.7, and for x < 0.9 c = 13 is the worst (H) | `closed_form_check.json` |
| l.383 | closed form "1.02, 1.16, 1.40, 1.63, 1.77" against rStation 80 | no stored source; (1 - x^2)^(-1/2) at x = 0.2, 0.5, 0.7, 0.79, 0.825 is 1.021, 1.155, 1.400, 1.631, 1.770; the value of I_k that was added is not stated | - |
| l.197 | residuals "below 1e-149, 1e-166, 1e-208" | largest values 3.5e-149, 4.4e-166, 3.5e-208 (H) | - |
| l.1120 | "jumps by 7% to 13%" | that is a standard deviation; single jumps reach 20% to 28% (H) | `results/exp26/summary.json` |
| l.1108 | family differences for "d >= 8" | the numbers are those of d >= 10 (H) | `above_join_characters.json` |

l.777 says "Every number in this note is in a stored file of the repository or can be reproduced with the scripts named". By this report that is not so for: 0.065, 0.078, 0.072 (point 12); the ratios of Finding 6 in the form printed (H); 1.02 ... 1.77 above; the sign statement of point 5; the line strengths of Appendix F.4 ("log only", H).

### 16. Finding 14(c), Finding 9(b) and Appendix H: ranges that leave out the unfavourable end.

- l.1059: "single zeros differ from the prediction by factors up to about 5 either way". The low side reaches 0.13, a factor 7.7 (H).
- l.1158 (H): "within 7% of 2 c ln c" is true for the nearer end of each bracket only; the brackets allow up to +34% at c = 12.
- l.617(b): "At N = N* itself eps_N/eps_infinity is about 2.4 (c = 20) to 3.4 (c = 50), and it grows with c": the stored values 2.13, 2.53, 2.55, 2.42, 2.75, 2.85, 3.36 are not monotone, and the first is 2.13 (H).

---

## C. SHOULD FIX

**17. Lemma 3 does not prove its last sentence as stated.** l.219: the upper bound is given with "e_n(a) -> 0" and no rate; then "Hence kappa_n = 2n + 1 + O(a^(-1/2))". From the stated inequality only kappa_n <= 2n + 1 + o(1) follows. The proof in Appendix C gives more (the part of the norm of a Hermite function outside |z| < sqrt(a) is exponentially small), so one line repairs it: state e_n(a) <= C_n a^(n-1/2) e^(-a), or simply e_n(a) = O(a^(-1/2)). Corollary 5 depends on this rate.

**18. (S1), l.159.** "with error O(ln c/c)" holds for formula (T1) with kappa_n = chi_n/a left in it. The next sentence ("this is the factor exp(c g + f_{1,n}) times a constant") needs kappa_n -> 2n + 1 and has the error O(a^(-1/2)) from Lemma 3, or O(ln a/a) with the cited expansion. Say which error belongs to which sentence.

**19. Theorem 2: what is printed about the size of theta.** l.214 gives the real part of a theta only (-0.300, -0.060, 0.146, 0.540, 3.07 for n = 0, c = 50). theta is complex; the imaginary parts are -0.524, 0.068, 0.230, 0.383, 0.884. For n = 4, the index that matters, a theta is -4.3 + 8.4i, -1.0 + 5.8i, 1.1 + 5.3i, 3.8 + 5.3i, 13.5 + 6.1i at c = 50, and at tau = 1.8 it still moves between c = 13 and c = 50 (17.5 to 13.5; for n = 0: 3.97 to 3.07). "a theta tends to a fixed function of tau" is plausible but not shown near tau = 1.8. Print the complex values and the case n = 4 (`checkA_prolate.txt`, block A2).

**20. Theorem 2, hypotheses.** "0 <= chi" is not needed: by my reading the proof uses only |chi| <= kappa_max a (I tested chi = 0, 2.3 a and 6 a, which are not eigenvalues; I did not test negative values). "psi(1) != 0" is automatic for a solution that is bounded at z = 1 and not identically zero; say so, so that the reader sees that the theorem applies to psi_n without a further condition.

**21. Corollary 8 (the identity) needs eps != 0.** The division by the eigenvalue is used; state the hypothesis (for the lowest state it holds under RH by Corollary 9; in general it is an assumption).

**22. Finding 8(b), l.588.** The heading says "The zero-error law holds" while measured over law is 0.78 to 1.00. And "Zero by zero this misfit equals -2 (ln G - c g - f_1) plus a constant, to 4e-6" is not a test of anything: since F = A G Xi, at a zero of Xi one has F' = A G Xi' exactly, so by the exact identity the misfit of the law is -2 (ln G - c g - f_1) + const up to the first-order step. The 4e-6 measures the linearisation. It also holds only for x < 0.8 (2.6e-5 for x < 0.9) (H). Say "holds up to the extra factor", and call the 4e-6 a consistency check.

**23. Table 4 and Finding 3, "the limit agrees with g to 0.0003".** The limit is the slope of a straight line through c = 30, 40, 50. This assumes that the term of order one is the same in the three runs. By Table 6 it is not: eta = 1.083, 1.05, 1.20. With the note's own form of the extra factor this alone shifts the slope by 0.0059 x (-ln cos(p/2)), that is 0.0002, 0.0007, 0.0010 at x = 0.5, 0.8, 0.9 (my arithmetic), the same size as the differences in the last column (+0.00013, +0.00031, +0.00001). So "to 0.0003" has a systematic uncertainty of the same order, and the +0.00001 at x = 0.9 is a cancellation. State it. l.429 "the limit rests on three cut-offs" is right and should be in the abstract's "(c <= 50)".

**24. The registered prediction 11642.5 (l.597) does not use the recipe of Table 9, column (ii).** With I_1^infinity and no T_1 the law gives 11642.5; with the closed form of T_1, as in column (ii), it gives 11643.2 (`checkC_xi_acl.txt`). The difference is small (0.006%) but a registered number should say which recipe it is. The finished run gives 11649.74 (point 6); with its measured C_1 = 1.0619477 the law gives 11649.5, right to 0.002%.

**25. First zero, l.509.** "within 0.03% for c = 13 to 50": 0.034% at c = 13 (H). "T_1 between 0.0002 and 0.03": 0.000257 to 0.0311 (H). Table 7: I_1 at c = 8 is printed 1.0696, stored 1.06954727 (H).

**26. ACL counts, Section 9.1.** The second-order values are 132.703, 91.932, 71.543; the note prints 132.7, 92.0, 71.6. The last two are rounded up twice (`checkB_formulas.txt`).

**27. Favourable wording in Section 7** (all H). l.426 "G stays positive up to t/c = 12.1 to 12.6" quotes the first negative lattice points; the last positive ones are at 11.71 to 12.59. l.570 "unchanged to 1e-40" is 1.1e-40 and 2.7e-40, on five zeros per run. l.383: the medians for c = 20, 40, 5, 8 (1.09 to 1.14, 1.04 to 1.08, 1.18 to 1.51, 1.23 to 1.45) are not quoted next to "1.03 to 1.05 at c = 13, 30, 50". The family N = N* without c = 64, 80 has larger slopes (0.00146, 0.00317) than the two families that are quoted.

**28. Section 7.6, l.512.** "The cut-off T = 800 of the archimedean term in their computations is a possible cause": Osman's cut-off is not on record (H), and the agreement with Groskin's file at c = 23 points to T = 400 (point 7).

**29. Credit, smaller points (H, from the comparison with the four literature files).** Osman's counts "0, 1, 2, 3, 4" need the qualifiers of his tables (third table 0, 1, 3, 3, 13; sorted by modulus). ACL print eigenvalues at N = 480, 960, 1920, so "not found" in item (5) of the list of Section 4 is too broad. ACL and Luekens have convergence in N; credit them in Section 8. rStation 68 already tabulates the even characters mod 5 and mod 8, and Luekens Section 7.3 is relevant to Appendix G. The arcsec density is implicit in the envelope of Dunster as used by Connes and Kastoris (space variable). The trial function is that of Connes and Consani 2023; CCM "recall" it. "certified by rStation paper 86" (l.1124): the certificates were not checked by the project, and De Jesus, Ziad and Caceres are earlier on the same point. Chehda's hypotheses are not on record. Durmagambetov: only the abstract was read (said). Eight of 67 quotations are not word for word (typography, cuts without dots, the label "(3.2')").

**30. Dates.** l.52 "Between July and December 2026" against Groskin, version 1 of 13 May 2026 (l.803). Several dates are dates of a later version or of the last change (H); say "version n of ...".

**31. Bibliography.** Not all sources that were read only in part are marked so (ACL, Groskin 2026, CCM, Connes and Consani; H). The Lean entry is adequate for the joint statement only.

**32. Pronouns.** The note writes "he" and "his" for several authors (Groskin, Botha, Luekens, Chehda, Oviedo Briones, Osman) without any record of how they wish to be referred to. Use the name or "the author".

**33. The Riemann hypothesis.** It is nowhere asserted, and where it is used the note says so (Corollary 9, (S6)); the Lean footnote is neutral and nothing depends on it. Two gaps in the wording. (a) l.70: "Two statements below need it"; the arcsec section also needs the zeros in play to be on the line (l.699 says so there), and so does every use of the shares as positive numbers. (b) l.70: "All numerical results are independent of it" should read "use only the first 100,000 zeros, which are known to be on the line, and tail estimates that assume real zeros".

**34. Status of the first referee report.** By my reading most of its 33 points are dealt with in the new text, among them all five MUST FIX (the identity for every N, Groskin's value at c = 67, the law stated for the model, "settles", the draft left-overs; no "CHECK" is left in the source or in the bibliography). I did not re-verify each of the 33 one by one. Not or wrongly dealt with: 15(c) (now a false sentence, point 7 here); 18(c) (the critique on record, point 7); 13 ("every number is stored or reproducible", point 15); 20 (the description of Table 12 is now right but its last column is not the printed formula, point 6); 32 (a personal e-mail address is still printed at l.35; confirm that this is wanted).

---

## D. MINOR

35. l.123: "at most 0.0002": stored 2.09e-4 at seven heights (H); my value at c = 13, t/c = 10 is 0.00021. Write 0.00021.
36. l.329: "at most 1.3e-11": stored 1.33e-11 (H). Fine; with my own tail formula the first zero at c = 13 closes to 2.9e-11.
37. Table 8, last row, "full": -0.09; to three places it is -0.095. "To 0.1 digit" is right.
38. Table 5, c = 13, t/c = 10: 0.1194; from the stored state I get 0.11946 by exact evaluation. The printed value is interpolated.
39. l.552: 2 x 242.38/254.73; I get 254.72 for the denominator (no effect on 1.90).
40. Remark (3) after Finding 7: "1.21e4 to 1.22e4" from 1.205e4: say that the range is with the norm factor and I_1^infinity.
41. Finding 13(a), l.742: "with no trend in c" for 10.4 to 12.6 at 2.7 N* rests on three cut-offs.
42. Appendix F: the range of the fit of eta' is "1.03 < x < 1.3" in the text and "x > 1.03 up to 0.9 of the lattice top" in the file (H).
43. l.1124 (Davenport-Heilbronn subsection): "negative at c = 30.5722": the run is at 30.572174072265625 (H).
44. `noteD_sources.md`. (a) l.90 and l.167 say the output for Table 8 is not stored, but `results/exp28/acl_closed_form.txt` now exists. All entries of Table 8 that it contains, and 12.5, 6.2, 2.2, 16.75, 350.45, 1.205e4, agree with the note, so nothing in the note changes; only the source map must point to the file. The column "without T_k" is still only in the first referee's file. (b) l.149 says the odd-block refit is stored only in FINDINGS.md; it is now in `results/exp26/odd_block_refit.txt` (point 9). (c) From the helper's reading (H): the brackets, 921 and 7.76e-530 are in `results/exp17/summary.json`, not exp19; T_1 is not in `closed_form_check.json`; Finding 19(c) is stored, not "log only".
45. Proof of the Bessel series (`writeup/phase3_proofs.md`, A4, step 1): "|b| <= gamma^2 + chi + 1 for |z| >= 2" is not true (at |z| = 2 the bound is (4/3) gamma^2 + chi/3). Any constant works, so the proof stands.
46. Notation: kappa is used for chi/a (Sections 2, 5, 9) and for D/s^2 (Section 7, where eta = 128 pi^2 kappa); rho is used for the zeros of zeta (Section 6) and for eps/delta_4 (Section 9).
47. l.570 ("The eigenvalues are certified", c = 64 and 80) and l.1124 ("both certified for that matrix"): `noteD_sources.md` names certificate files only for Table 2. Name the files for these two statements or change the word. I did not look for the certificates.
48. l.728 compares the arcsec law with Chehda's partial sums at cut-off 13 (0.538, 0.835, 0.864 at the zeros 100, 300, 500). Give his matrix size, since the shares depend on N (point 8). If it is 80, as for his table of the constant (l.518), these zeros lie at 1.2, 2.8 and 4.1 times the top of his lattice, where the arcsec law does not apply to a finite matrix; his share above, divided by the arcsec value, is 0.95, 0.85, 1.05, the same pattern as in my check at N = 240 (0.93, 0.88, 1.04 at 1, 2, 4 times tau_N).

---

## E. Numerical spot-checks

R = opened or recomputed by me; H = traced by a helper. "ok" = agrees to the digits printed.

| # | Number in the note (place) | Stored or recomputed value | File | ok? |
|---|---|---|---|---|
| 1 | N_2 = 0.3197518; <t^2> = 10.20756; I_1^inf = 1.061313 (Sec. 2, 6) | 0.319751811962; 10.2075647535; 1.061312573 | `checkC_xi_acl.txt` (R) | ok |
| 2 | limit ratio 1.256e4 (l.509) | 12557.44 | `checkC_xi_acl.txt` (R) | ok |
| 3 | "at most 0.0002", model against window (l.123) | 0.00021 at c = 13, t/c = 10 | `checkA_prolate.txt` (R) | rounded down |
| 4 | residuals "below 1e-149, 1e-166, 1e-208" (l.197) | max 3.5e-149, 4.4e-166, 3.5e-208 | (H) | no (favourable) |
| 5 | a theta = -0.300, -0.060, 0.146, 0.540, 3.07 (l.214) | real parts -0.300, -0.060, 0.146, 0.540, 3.072 | `checkA_prolate.txt` (R) | ok (imaginary parts left out) |
| 6 | Table 2, c = 13 bound 0.18240853 | stored ball 0.18240852 +- 3.6e-9; my value at j = 60: 0.18240852; at j = 20: 0.003394724 (stored 0.0033947240) | `a2_certify_c13.txt`; `checkA_prolate.txt` (R) | ok |
| 7 | (S2) "<= 0.182", "<= 0.035" | 0.18240853, 0.03504341 | Table 2 (R) | **no** |
| 8 | Table 2, row c = 13, single functions: 0.0491, 0.0776, 0.1143, 0.2143 | 0.049036, 0.077530, 0.114223, 0.214271 (rounded upwards, as a bound must be) | `a2_certify_c13.txt` (R); other rows and a E_n (H) | ok |
| 9 | C_1 = 1.0698395240 = 1.0660664052 + 0.0037731188 (l.329) | 1.0698395239896 = 1.0660664052069 + 0.0037731188 (+2.9e-11) | `checkD_identity.txt` (R) | ok |
| 10 | "0.49 N* to 7.2 N*", "31 ground states" (l.329) | up to 14.9 N*; 31 files, 26 distinct runs at the listed cut-offs | `results/exp28/runs/` (R) | **no** |
| 11 | "closes to 7 digits" (l.329) | 1.75e-7 | `checks.json` (H) | no (6.8 digits) |
| 12 | Table 3, row c = 13 (0.1% ... ) | my errors -0.006% (k = 5) ... -0.80% (x = 0.70), -3.2% (x = 0.82), -8.2% (x = 0.88): consistent | `checkD_identity.txt` (R) | ok |
| 13 | 1,031 zeros (l.165, 379) against 1,032 (l.329) | 272 at c = 40; 271 after an unstated cut | `closed_form_check.json` (H) | inconsistent |
| 14 | "1.02, 1.16, 1.40, 1.63, 1.77" (l.383) | 1.021, 1.155, 1.400, 1.631, 1.770 without I_k | arithmetic (R) | no source; 2nd differs |
| 15 | Table 4, x = 0.5: 0.82310, 0.81216, 0.80861, 0.80328, +0.00013 | 0.8230974, 0.8121636, 0.8086101, 0.8032799, +0.000133 | `results/exp24/summary.json` (R) | ok |
| 16 | "at most 0.00032" (l.426) | 0.00032009 | same (R) | ok |
| 17 | "18 values x = 0.05 ... 0.90" (l.426) | grid 0.10 ... 0.95 | same (R) | **no** |
| 18 | Table 5, true state c = 13: 0.00062, 0.01053, 0.05424, 0.1194 | 0.00062058, 0.010528, 0.054242, 0.11946 | `checkD_identity.txt`, stored state N = 480 (R) | ok (last: 0.1195) |
| 19 | Table 5, model c = 13: 0.0029, 0.0503, 0.7792 | G^P: 0.0028576, 0.050317, 0.78195 | `checkA_prolate.txt` (R) | last: **no** (window model) |
| 20 | Finding 4(a): 0.652 to 0.661 | 0.6524 to 0.6612 | `t8_shape.txt` (R) | ok |
| 21 | Finding 4(a): 1.58, 1.17, 0.83 "over the same range" | 1.40, 1.13, 0.89 for the ten heights (x <= 0.793); 1.58, 1.17, 0.83 belong to eleven heights | `t8_shape.txt` (R) | **no** |
| 22 | Table 6: 0.791, 0.975, 0.995, 1.263, 1.083 | 0.7904, 0.9756, 0.9956, 1.2639, 1.0822 | `t8_kappa_N.txt` x 128 pi^2 (R) | **no** |
| 23 | Table 6: 0.660, 0.788, 0.339, 0.657 (N = 1920) | 0.6602, 0.7878, 0.3391, 0.6574 | same (R) | ok |
| 24 | Table 6: limits 0.660, 0.786, 0.644 | 0.6598, 0.7856, 0.6443 (c = 20, earlier triple: 0.500) | same (R) | ok (0.500 not quoted) |
| 25 | Table 6: 0.68 (c = 30, N = 204); caption "spread below 0.01 in every run" | 0.6891 (l.591 prints 0.69); spread 0.0114, 0.0115, 0.0126 in three runs | `t8_kappa_N.txt` (R) | no |
| 26 | Table 7: I_1 = 1.0696 at c = 8 | 1.06954727 | (H) | no |
| 27 | ratio 6996 at c = 13 | 6995.997985 | `checkD_identity.txt` (R) | ok |
| 28 | Table 7, all other entries | agree | (H) | ok |
| 29 | Table 8, nine rows, columns law, full, without T_k, first term, G = 1 | all recomputed; agree; last "full" -0.095 | `checkC_xi_acl.txt`; `results/exp28/acl_closed_form.txt` (R) | ok |
| 30 | 12.5, 6.2, 2.2 digits near the edge (l.552) | 12.5, 6.2, 2.2 | `acl_closed_form.txt` (R) | ok |
| 31 | exponents 1.90 and 1.52 (l.550) | 1.903, 1.524 | `checkC_xi_acl.txt` (R) | ok |
| 32 | Table 9: 11166.80, 11432.79; (ii) 1.00088, 1.00071 | law 11157.03, 11424.72; ratios 1.00088, 1.00071 | `checkC_xi_acl.txt` (R) | ok |
| 33 | prediction 11642.5 at c = 100 (l.597) | 11642.5 without T_1; 11643.24 with the recipe of column (ii); finished run: 11649.74 | `checkC_xi_acl.txt`, `checkE_c100_prediction.txt` (R) | holds to 0.06%; recipe not stated |
| 34 | Table 9 and Finding 8, other entries | agree | `results/exp31/summary.json` (H) | ok |
| 35 | Finding 9(a): 1.326, 1.142, 1.060, 1.014, 1.002, 1.001 | 1.32566, 1.14217, 1.05947, 1.01392, 1.00238, 1.00059 | `results/exp26/summary.json` (R) | third: no |
| 36 | "102 cases (mean 0.075, s.d. 0.019)" | 102; 0.07517; 0.01878 | same (R) | ok |
| 37 | "falls by 3.8%" (l.617) | 3.69% | `t8_kappa_N.txt` (R) | **no** |
| 38 | (2/pi) arcsin(N*/N) = 0.333, 0.161, 0.080, 0.040 | 0.3333, 0.1609, 0.0798, 0.0398 | `checkB_formulas.txt` (R) | ok |
| 39 | N* = 204.1, 295.1, 563.4 | 204.07, 295.11, 563.4 | arithmetic (R) | ok |
| 40 | counting law 1.164, 23.448, 175.23, 852.72, 519.54, 43.808 | the same | `checkB_formulas.txt` (R) | ok |
| 41 | ACL counts 132.7, 92.0, 71.6 | 132.703, 91.932, 71.543 | same (R) | rounded up twice |
| 42 | 2c(1 - ln 2) - 11/8 = 6.60, 29.3 | 6.603, 29.31 | same (R) | ok |
| 43 | Finding 11(a): "+0.01 to +0.19 for x >= 1.2" | minimum -0.045 (c = 13, x = 1.30) | `t10_levels.txt` (R) | **no** |
| 44 | Finding 11(b): 0.065, 0.078, 0.072 | not in the logs; window means only | `results/exp29/far_levels_c*.log` (R) | **no source** |
| 45 | Table 11: 0.682 at X = 2, c = 20 | 0.68208 | `t7_ground_c20_N1920.txt` (R) | ok |
| 46 | "within 0.005 for X >= 4 at c = 20" | +0.0074 at X = 4 | same (R) | **no** |
| 47 | "within 0.015 for X >= 2" | 0.0154 at c = 20 | same (R) | rounded down |
| 48 | share below the edge, c = 13, N = 240: 0.1128 (source of "0.03 to 0.14") | 0.112789 | `checkD_identity.txt` (R) | ok |
| 49 | Finding 13: 9.4929, 7.0571; Aitken 7.056, 7.774, 9.374; steps -0.37, -0.36 | 9.49293, 7.05711; 7.05604, 7.7737, 9.3736; -0.374, -0.364 | `t8_kappa_N.txt` (R) | ok |
| 50 | Finding 13(b): 9.30 +- 0.09 at c = 13 | Aitken: no limit (p = 0.04, -2.98); power fits 9.26, 9.53, 9.66 | same (R) | **beyond the data** |
| 51 | Table 12, all rows | agree with the file, but the file uses Zs = 1.5 and the exact turning point | `t7_lastzero.txt` (R) | ok against file; no against (eq:tlast) |
| 52 | "Phi_A/pi = 0.01 at Z = 1.55" | Z = 1.5813 | `checkB_formulas.txt` (R) | **no** |
| 53 | 1231.7, zero 840; 3109 | file: 1231.7 (840), 3109.4; printed formula: 1231.58, 3109.19; true Z: 1230.64 (zero 839), 3107.9 | `t7_lastzero.txt`, `checkB_formulas.txt`, zero file (R) | fragile |
| 54 | "2,076 zeros in 27 runs" | 2,090 | `closed_form_characters.json` (R) | **no** |
| 55 | "2,979 zeros of F" | 2,978 | `above_join_characters.json` (R) | **no** |
| 56 | odd block 3.56, 3.65, 3.74; "3.56 to 3.89" | 3.49, 3.68, 3.87; 3.49 to 3.89 | `odd_block_refit.txt` (R) | **update** |
| 57 | odd block spreads 0.10 to 0.15 / 0.35 to 0.46; 0.18 to 0.23 / 0.32 to 0.39 | 0.11 to 0.17 / 0.35 to 0.49; 0.21 to 0.27 / 0.32 to 0.36 | same (R) | **update** |
| 58 | DH misfit 0.069 to 0.163 at c = 25 to 28; 0.43, 0.18, 0.041, 0.019; 0.073 to 0.144 | agree; but 0.369, 0.281, 0.358 at c = 20, 29, 30.5 and 2.75 at c = 32 left out | `results/exp30/summary.json` (R) | selected |
| 59 | ladder (e): 10 of 10, 21 of 21, 41 of 41, 73 of 73 | 1.46 of 10 (c = 8, K = 8); 1.98 of 21 (c = 13, K = 16) | `results/exp27/h5_mix.json` (R) | **no** as stated |
| 60 | Finding 19(c): "in natural logarithms" | divided by ln 10 | `exp28_analysis.py` l.395 (R) | **no** |
| 61 | "the day our repository became public (24 December 2026)" | first commits 4 December 2026 | git log (R) | **no** |
| 62 | c = 67: 18469.9 ... 11226.0; Osman comparison | not re-opened by me; agree in the first referee's file | `results/noteD_referee/check3_c67_stored.txt` (H) | ok |
| 63 | prediction "last good zero at 1231.7 (zero number 840)" at c = 100 (l.561, l.597) | finished run: zero 835 at 1225.9; first miss at zero 836 | `results/exp31/runs/zeros_c100_N924.json`, `checkE_c100_prediction.txt` (R) | **no** (five zeros too high) |

---

## F. Independent mathematical checks

All with my own code (mpmath, 40 to 300 digits). The prolate functions were computed from the power series at z = 1 and the eigenvalue by shooting; no matrix was used.

| # | Statement | What I computed | Result |
|---|---|---|---|
| 1 | g(1) = pi^2 - 2 pi; identity (eq:id); Taylor coefficients of g and f_1 | direct evaluation at x = 0.1, 0.5, 0.9 | residuals below 2e-40 |
| 2 | Proposition 1, the recurrence (rec) | residual at c = 2, 5, 13, n = 0 to 5, on and off the critical line, also for Re w < 0 and for chi that is not an eigenvalue | 1e-120 to 1e-260 (my working precision) |
| 3 | w m(w) -> psi(1); continuation | Beta-function series against direct quadrature | 1e-64 to 1e-120 |
| 4 | chi_n against 30.9.1 of DLMF | shooting | agree to O(1/a) |
| 5 | Theorem 2, |theta| <= C ln a / a | a theta at c = 13 and 50, n = 0 and 4, tau = 0.2 to 1.8 | bounded: |a theta| up to 3.2 (n = 0), 18 (n = 4) |
| 6 | Theorem 2 without the eigenvalue condition | chi = kappa a with kappa = 0, 2.3, 6 | a theta bounded and stable from c = 13 to 50 |
| 7 | Lemma "defect": D = O(h^2/(1 + |W'|^2)) | D/h^2 for h down to 1e-5 at four W' | stable |
| 8 | first-order condition for R_1; mu' = e^(-2 omega)/cosh omega; second form of R_1/mu | symbolic identities evaluated numerically | residuals 1e-40 |
| 9 | Phi of the theorem = Phi of the lemma; derivatives of the two pieces | numerical differentiation | residuals 1e-40 |
| 10 | arcsinh(1) = 0.88137 as the lower bound used in the contraction lemma | minimum of arcsinh(y)/y on (0, 1] | 0.88137 |
| 11 | (T1) and Corollary 5 | ln|m_4| minus the formula at c = 13, 50, x = 0.3, 0.8 | -0.012, 0.086 (c = 13); -0.003, 0.021 (c = 50): falls like 1/c |
| 12 | identity in the proof of Corollary 5; c_n(a) | n = 0, 1, 4 | residuals 1e-40 |
| 13 | G^P against c g + f_1 at c = 13 | m_0, m_4, combination with m_c(1) = 0 | c x remainder = 0.0029, 0.0503, 0.782 at t/c = 1, 4, 10 |
| 14 | Certified values at c = 13 | remainder at j = 60 and j = 20, without rigour | 0.18240852 and 0.003394724; the stored balls are 0.18240852 +- 3.6e-9 and 0.0033947240 +- 1.5e-11 |
| 15 | Proposition "Bessel series" | both sides at c = 2, n = 0 to 3, three w each | relative difference below 1.2e-59 |
| 16 | Proof of the Bessel series (repository file) | read step by step | correct; one harmless constant (point 45) |
| 17 | Lemma "integral" (Section 6) | both sides at x = 0.3, 0.7, 0.95 | 9e-41 |
| 18 | Theorem 7 / Corollary 8 for a finite matrix | stored state c = 13, N = 240; first zero from mpmath at 90 digits; 40,000 zeros; tail with the logarithm | C_1 - I_1 - T_1 = 2.9e-11 |
| 19 | the same for k = 5 to 50 | I_k + T_k against the left side | agree to 9 digits |
| 20 | closed form of C_k | error at k = 5 ... 50 | -0.006% ... -8.2%; always too small |
| 21 | normalisation and F(tau_j) = (-1)^j sqrt(L) xi_j | stored state | exact |
| 22 | sum rule; all shares positive | 40,000 zeros | positive; share below the edge 0.112789 |
| 23 | zero-error law, first zero | N_2, I_1^inf, Xi'(gamma_1) by quadrature | 11157.03, 11424.72, 11643.24 at c = 64, 80, 100 |
| 24 | Table 8 | all nine zeros, four variants | agree; exponents 1.903, 1.524 |
| 25 | integral of ln(1 + e^(-2q)) sinh q = 1 - ln 2; counting law | quadrature; six values | agree |
| 26 | Fuchs constant; 3.317 = 3/(2 sqrt 2 N_2) | arithmetic | agree |
| 27 | Botha arithmetic (8c/T)(1 - (4.5 + ...)/(4 pi c)); (2/pi) arcsin limit | arithmetic | agree |
| 28 | **Phi_A(Z)/pi = 0.01 at Z = 1.55** | arctan(Ai/Bi) | **false: Z = 1.5813** |
| 29 | arcsec law at c = 13, N = 240 below tau_N | sigma(X) - arcsec at X = 1.5 to 20 | -0.011 to +0.015 |
| 30 | far tail of the shares for a finite matrix | 1 - sigma(T) up to 30 tau_N | arcsec law fails above tau_N (ratio up to 2.26); the law with the logarithm fits to 7% |
| 31 | the two registered predictions for c = 100 | read the finished run; redid the zero-by-zero law with the eigenvalue of the run | ratio 11649.74 (predicted 11642.5); last good zero 835 (registered 840; zero-by-zero law with the true eigenvalue: 829) |

Checks 1 to 27 and 29 confirm the note. Check 28 refutes a printed statement (point 6). Check 30 limits the scope of Finding 12 (point 8). Check 31 is the test of the registered predictions (point 6).

Proofs read by hand and found correct: Proposition 1; Theorem 2 (Steps 1 to 6, the lemmas "defect", "contraction", "start", "trapezoid", and "the modulus"); Lemma 3 (with the gap of point 17); Corollaries 4, 5, 6; Theorem 7 (Appendix D: formula for F, v-hat = F/(z^2 - z_0^2), the eigen-equation, the right side); Corollary 8; Corollary 9 (the use of RH is explicit, the Jensen step is right); the lemma on the integral; the size inequality (Proposition, Section 8). The heuristic derivations (zero-error law, count, level formula, first-order term in kappa, Airy asymptotics, arcsec integral) are consistent as formal calculations.

---

## G. Not checked

- The constants C and a_0 of Theorem 2 (not computed in the note either), and the uniformity near tau = 0 and tau = 2.
- The ball-arithmetic computations behind the label Certified. I did not re-run them and did not read their code; I reproduced two of the certified values at c = 13 to eight and ten digits without rigour.
- Dunster's connection formula and every other outside source: no web access. Whether Luekens's paper says what F32.2 reports.
- Any ground state or eigenvalue (forbidden): so none of the values of eps_N, of the zeros of F, or of eta, was recomputed from a matrix. I used the stored states at c = 13 (N = 240, 480), and I read the stored zeros of the run at c = 100 that finished during the review.
- The runs at c = 67 and the comparison with Osman (taken from the first referee's file).
- Numbers marked H in parts B to E (about 900 numbers were traced by the helpers; I re-opened the files for the points in part B that are not marked H).
- The figure, the PDF page by page (I checked only that it has 40 pages and the same time stamp as the source), and the bibliography entries one by one.
- Whether the repository is public and since when (only the local git history was read).
- Appendix F.4 (the line spectrum) beyond the helper's reading.
- The 33 points of the first referee report one by one (point 34 gives my reading).

---

## Files of this review

- `results/noteD_referee2/checkA_prolate.py`, `.txt`: recurrence, Theorem 2, (T1), the model G^P, the Bessel series (60 s).
- `results/noteD_referee2/checkB_formulas.py`, `.txt`: closed forms, lemma checks, Airy phase, edge formula, counting law, drifts.
- `results/noteD_referee2/checkC_xi_acl.py`, `.txt`: N_2, <t^2>, I_1, the law at the first zero, Table 8.
- `results/noteD_referee2/checkD_identity.py`, `.txt`: the identity on the stored state c = 13, N = 240, the closed form of C_k, the shares and their far tail (46 s).
- `results/noteD_referee2/checkE_c100_prediction.py`, `.txt`: the two registered predictions for c = 100 against the stored run that finished at 03:53 (reads the file only; a few seconds).
