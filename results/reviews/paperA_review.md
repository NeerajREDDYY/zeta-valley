# Referee and fact-check report on writeup/paperA_valley.tex (3 December 2026)

Written by an independent reviewer agent (read-only pass). Line numbers are tex lines of the draft as it was on 3 December 2026. "Stored" means results/ or FINDINGS.md; "recomputed" means recomputed in memory by the reviewer from the stored .npz files (not saved by a script: every such number must be reproduced by a saved script before it is used).

Verdict: not submittable as it stands. Most numbers match the stored results, but several headline claims are stronger than the data, some numbers are stale or have no stored source, and the novelty claims do not survive the project's own literature review.

## MUST-FIX

**M1. "Smoothed limit" is not shown (title l.13, abstract l.22, l.103, l.107, l.231).**
Objected text: "the potentials agree to better than 1% in shape, for all N and for two different reconstruction methods" and "has a limit in shape after smoothing".
- 500 against 1000 is 0.109 of 5.03, which is 2.2% (2.1% with the constant removed, recomputed).
- The 1% holds only at sigma=0.05. With the constant removed (recomputed), the residual is 1.2 to 2.4% of the smoothed size at sigma=0.2 and 2 to 8% at sigma=0.5.
- The successive differences do not shrink. Constant removed, sigma=0.05: 0.106, 0.036, 0.043, 0.027, 0.026, 0.031. That is stability, not convergence.
- The method comparison exists for N=500 only.
- Replace with: "After Gaussian smoothing (sigma=0.05) successive potentials differ by 2% (N=500 to 1000) and by 0.5 to 1% for N>=1000; the difference does not decrease further up to N=50,000, so convergence is not demonstrated. For N=500 the two methods agree to 0.3% after smoothing."
- Change the title to "...no pointwise limit, a stable smoothed shape, and the place of the primes".
- A cheap strengthening from stored data (recomputed from results/exp2/parts): the smoothest-change fit agrees with the smallest-change fit after smoothing to 0.0002 to 0.016 for N=250 to 2000, and the fit potentials show the same offset as the dressing ones (0.154, 0.184, 0.209, 0.229 at sigma=0.2).

**M2. Drift paragraph is partly wrong and has no stored source (l.105, abstract l.22).**
Objected text: "by the same amount for 2<x<10 and for 20<x<40" and "successive smoothed potentials agree to 0.007".
- None of these numbers is in summary.json or produced by any script.
- Recomputed mean rise at sigma=0.2, by step:

| Step | 2<x<10 | 20<x<40 | Residual, constant removed (2<x<10) |
|---|---|---|---|
| 500 to 1000 | 0.026 | undefined (N=500 ends at x=38.5) | 0.014 |
| 1000 to 2000 | 0.020 | 0.045 | 0.011 |
| 2000 to 5000 | 0.025 | 0.038 | 0.013 |
| 5000 to 10,000 | 0.016 | 0.020 | 0.007 |
| 10,000 to 20,000 | 0.016 | 0.018 | 0.007 |
| 20,000 to 50,000 | 0.020 | 0.0205 | 0.008 |

- So the drift is not uniform in x for N<=5000, and "0.007" holds for two steps only.
- Steps 3 and 6 are factors of 2.5. Per doubling the drift is 0.026, 0.020, 0.019, 0.016, 0.016, 0.015, which is slowly falling.
- Replace with: "The mean of the smoothed potential on 2<x<10 rises by 0.026, 0.020, 0.019, 0.016, 0.016, 0.015 per doubling. For N>=5000 the rise on 20<x<40 is the same within 0.004; for smaller N it is up to twice as large. With the mean removed the potentials agree to 0.007 to 0.014 (sigma=0.2)."
- Abstract: delete "uniform". Add the script and its output to the repository.

**M3. The "reproduction" of the published dimensions is not sound (l.125 to l.131, abstract l.23).**
- (a) The box-type estimator in src/zv/fractal.py is biased at small windows: a window of w points spans (w-1) steps but is assigned width w. Recomputed: it gives D=0.68 for a smooth sine. The stored fine-scale values are 0.69 to 0.71 for every potential, which is impossible for a curve and not reported.
- (b) With the width corrected, the whole-range fit gives 1.534 at N=10^4, not 1.499.
- (c) The value moves with the fit range. Recomputed at N=10^4: box-type 1.28 (0.02 to 10 wavelengths) to 1.73 (0.5 to 50); madogram 1.64 to 2.03.
- (d) At N=500, the size Wu and Sprung used, the stored values are 1.381 (box-type) and 1.736 (madogram). At N=1000 they are 1.429 and 1.779. The paper omits these, yet says "The result is the same for every N from 500 to 50,000".
- (e) "The coarse range alone gives 2" is true for the madogram only; the box-type coarse value is 1.78 to 1.82.
- (f) "The controls give the same numbers at every scale" is false for control (c). Stored for evenly spaced levels: crossover 2.11 to 2.14, whole range 1.58 to 1.70 (box-type) and 1.85 to 1.89 (madogram).
- Replace l.129 with: "A single straight-line fit over a wide range can give any value between about 1.3 and 2.0, depending on estimator, range and N (for example 1.38 to 1.50 with a box-type estimator and 1.74 to 1.81 with the madogram over 0.02 to 100 wavelengths). The published values lie in this range. We did not run the original procedures."
- Restrict l.131 to controls (a) and (b). Fix or disclose the estimator bias. State the fit ranges (0.02 to 0.2, 0.15 to 1.5, 2 to 100) and the window (0.1 to 0.5 of the turning point).
- Change "The potential is not a fractal" to "The potential has no scaling range".

**M4. Stale number (l.131).** "The fluctuating part with its Fourier phases scrambled gives 1.016, 1.565, 2.006". Stored (summary.json, test_curves, N=50,000): 1.017, 1.583, 2.005. State N.

**M5. Peak and background numbers use different statistics (l.150, l.152).**
- Prime-power values are the maximum within +-0.06; "other integers" are the mean within +-0.03 (exp5c_prime_ridges.py lines 166 to 175).
- "0.8 to 1.5 times the median" holds only for 6, 10, 12, 14, 15, 18, 20. Stored for all non-prime-powers up to 39 at N=5x10^4: 0.93 to 2.44.
- Like for like (maximum within +-0.06, recomputed, N=5x10^4): 2.03, 1.79, 1.64, 1.76, 1.91 at 6, 10, 12, 15, 21. So the ln 8 peak (2.1 at 2x10^4, 2.7 at 5x10^4) is marginal.
- "values at prime powers are 1.0 to 2.0": stored maximum is 1.75 (N=10^4), 1.53 (2x10^4), 1.41 (5x10^4).
- "(0.15 of the median)": stored 0.150, 0.151, 0.173.
- Replace with: "With the same statistic (maximum within +-0.06), the nine prime-power peaks are 2.7 to 9.7 times the median at N=5x10^4, non-prime-power integers up to 21 give 1.6 to 2.0, and random-matrix levels give 1.0 to 1.4 (1.0 to 1.75 at N=10^4). Below ln 2 the level is 0.15 to 0.17."
- Peaks at 16, 27, 32 are not resolved (stored positions 2.825, 3.355, 3.435); say so.

**M6. Second-order bumps (l.156).** "weak bumps (up to twice the median) near tau=0.40, 0.90, 1.25, 1.79 and 2.30".
- Recomputed heights: 0.42, 0.85, 0.86, 2.03, 1.79. Three are below the median.
- Combinations without the prime 2 show nothing: ln5-ln3 0.35, ln7-ln3 0.38, ln7-ln5 0.22; ln 14 and ln 15 are about 1.75 on a background of 1.4.
- Five matches chosen from about 70 possible pair sums and differences is not evidence. Delete the paragraph, or test it by computing the same spectrum for the first-order sum (4).

**M7. Novelty and literature (l.34, l.38, l.131).**
- "Two further questions are stated as open in the literature. The first is whether the potential ... converges": the project's own review lists this as "Not found". Write "has not been examined".
- Ujfalusi, Varga and Schumayer 2011 (cited only for a dimension) conclude, as the reviewer recalls their abstract, that for random-matrix levels the N->infinity potential is nowhere differentiable and probably nowhere continuous. That anticipates "no pointwise limit". Check and credit.
- Hayashi and Sakai 2026, per the project's review, find about 1.79 "the same as for random matrices" and say box counting "does not robustly distinguish" zeros from random matrices. Claim (ii) "the roughness carries no arithmetic information" is therefore not new. Credit them and state what is added (lowest raw zeros, scale-by-scale, transplant control).
- Missing: Schumayer et al. 2008 built 100,000 zeros and reported "multifractal", 1.458. The novelty item "reconstructions ... up to N=50,000" needs this context. Also missing: van Zyl and Hutchinson's 1.8 for the primes potential, and Wu and Sprung's 1995 Reply (in refs.bib, uncited), whose objection the transplant control answers.
- van Zyl and Hutchinson claim numerical uniqueness of the potential (reviewer's memory of the abstract). l.76 "as is well known" should instead say that the 6% ripple between methods contradicts that claim.
- Eq. (4) is the semiclassical form of the classical first-order inverse Sturm-Liouville formula (Borg; Hald). "we derive it" needs that citation. Peaks of the zeros' Fourier transform at m ln p are also classical.
- "the 1993 and 1995 papers were available to us only through later papers": a referee will not accept a comparison with unread sources.
- Unverifiable from local material: the quotes "somewhat puzzling" (l.34) and "cannot reproduce ... even qualitatively" (l.131), and both arXiv items.

**M8. Information claims are tautological or too wide (l.25, l.36, l.220, l.233).** "holds no information beyond it", "contains nothing more", "carries no usable information about the next zeros".
- Any V_N is computed from the first N zeros, so it cannot contain more than them. That is not a finding.
- The prediction test covers two regularisers and N<=2000. The smallest-change correction lies in the span of psi_n^2 (n<=N), so it cannot move higher levels to first order.
- Replace l.25 with: "Neither of two natural fitted potentials predicts the next zeros better than the smooth potential (N<=2000). To first order the potential is a linear re-coding of the shifts delta_n."
- Replace l.220 with: "So neither fitted potential carries usable information ... ; for the smallest-change potential this is expected from Sec. 3.2."

**M9. Traceability claim is false (l.237).** "Each number in this paper is produced by a script named in FINDINGS.md". No script or stored output exists for:
- the drift values and 0.007 (l.105);
- 1.772, 1.501, 1.221 (l.125). Reviewer's rerun with fractal.py gives 1.74 to 1.78, 1.48 to 1.50, 1.19 to 1.21 depending on seed and lags;
- 4.6e-7 (l.62). Reviewer's rerun gives 5.3e-7 inside the turning point and 1.7e-5 over the whole grid; state the region;
- the calibration of 0.0115 (l.62);
- 5e-8 and "thousands" (l.60);
- 0.7065, 0.33, 0.18 (l.154);
- the transplant bump positions (l.152);
- "five orders of magnitude" (l.101).
Add the scripts or remove the sentence.

**M10. Footnote (l.36).** "A formally verified proof was announced in November 2026." An uncited extraordinary claim. Delete the footnote; the paper does not need it.

**M11. Controls are under-reported (l.66 to l.70, l.93, l.97, Fig. 2).**
- The random-matrix list: 3N matrix, middle N eigenvalues, semicircle unfolding, first level pinned (surrogate.py). The pinning adds a common offset to all levels. Describe this.
- For this control the first-order size prediction fails. Stored predicted against measured: 29.8/14.6, 53.8/16.8, 75.1/22.1, 71.7/30.5, 94.2/40.3, 152/51.7, 380/73.2. Fig. 2 shows it; the text is silent.
- l.93 "the expected mean square of W is 2 Sum delta_n^2" holds only for shifts uncorrelated between neighbouring levels. Say so and give the control numbers.
- "0.7 to 1.2" is seed 1 only; seed 2 gives 1.80 at N=2000.
- Control (c) is announced and never reported. Stored: W of 0.31 to 0.47 with zero shifts, the floor of the method.
- The transplant control at N=50,000 is built (valley_transplant_50000_0.npz, level error 8.7e-4) but not analysed. Recomputed: roughness 1.017, 1.578, 2.005, whole-range box-type 1.497; no peaks at ln p; bumps at 0.62, 1.00, 1.49 (about 0.9 x ln 2, 3, 5). Run it and include it.
- l.152 gives no N for the transplant (it is 10^4).

**M12. Table 1 (l.181).** p<=100, 10<x<30: paper 0.96, stored 0.9549. Write 0.95.

## SHOULD-FIX

- **S1 (l.22, l.97) "grows like N^0.38".** This is an effective exponent on 500 to 50,000. Eq. (4) with delta_rms proportional to 1/ln E gives sqrt(N)/ln N, whose local exponent at N=5x10^4 is 0.39. Write "an effective exponent 0.38 on this range, consistent with sqrt(N)/ln N". Note that measured/predicted falls steadily from 97% to 87%.
- **S2 (l.24, l.38, l.235) "test it up to N=2000" / "about 92%".** The unsmoothed test is N=250, 500, 1000 on the fit potential only, and the share falls (93.0, 92.9, 91.4). N=2000 is tested only after smoothing (0.958, 0.882, 0.761). Say so in the abstract and in Limits.
- **S3 (l.24, l.169) "primes up to 13 already reproduce 92%".** True for N=2000, sigma=0.05, 2<x<10 only (85% at 30<x<60; 96.9% for p<=1000). By the paper's own argument the number of primes needed is set by sigma. State this.
- **S4 (l.201 to l.205).**
  - "(0.96 against 0.865)" compares true shifts with primes. Same primes give 0.934 (p<=13) or 0.953 (p<=100) against 0.865.
  - "unchanged to six digits": stored 0.8653537 against 0.8653530; write "five".
  - Display (8) holds for the integral form only; the next sentence says the level sum lets larger primes in. Write "enters the integral form (7) only through...".
  - State the integration limits.
- **S5 (l.101) "falls by more than five orders of magnitude".** Recomputed drop just above 2 sqrt(E_N): 3.8 orders (N=500) to 5.3 (N=5x10^4). A second band up to 4 sqrt(E_N) sits at 1e-5, then a further drop to 1e-10. Band-averaged spectra agree within 1 to 10%, not "the same curve".
- **S6 (l.62) "independent shooting method".** It uses the same grid and the same Numerov order, so it is not independent of the discretisation. Say so.
- **S7 Not reproducible from the text.** Missing: fit grid (dx=0.02; pi/dx = 4.5 k_max in exp2) and smoothness length (1.0); box length for dressing; meaning of "central part" (0.1 to 0.5 of the turning point); sigma is a standard deviation; short-window transform (width 2.0, Hann, half overlap, 0.08 to 0.85 of the turning point, tau bins 0.01, E<0.97 E_N, normalisation by the median over 0.3<tau<3.6); definition of "share" (centred in exp10, uncentred in exp5); the primes-only solver uses theta(t)/pi+1 with smooth starting guesses; bootstrap (4000 resamples over N).
- **S8 (l.150) peak heights.** The script stores an expected strength (ln p)^2/p^m, never compared. Height over expected varies by a factor 3 (36 at p=2, 13 at p=13). Either compare peak areas with theory or say the heights are not calibrated. Explain why the peaks grow with N.
- **S9 (l.218) "from level N+3 on ... the same error".** Stored: fitted is 0.2 to 1% worse, significantly so for N+11 to N+50 (skill -0.0045 and -0.0055, intervals exclude 0). Write "within 1%". Fig. 7 omits the smoothest-change curve that the text cites.
- **S10 Two meanings of "root-mean-square difference".** The method comparison (l.103) uses the standard deviation, mean removed; the N comparison uses the raw rms. Also 0.7 (l.76, x<10) against 0.61 (l.103, 2<x<10) reads as a contradiction; name the windows.
- **S11 Limits paragraph (l.235).** Add: method independence at N=500 only; transplant analysed to N=10^4 only; Table 1 and the formulas at N=2000 only, x<60; random-matrix peak analysis one seed; the second seed repeated roughness and size only.

## MINOR

- l.22: "N and 2N" includes two steps of 2.5 (the lowest correlations, 0.715 and 0.700).
- l.103: "5.02 to 5.03 for every N": N=500 is 5.04.
- l.76: Fig. 1 shows only the fitted W, not the difference between methods; use exp1/fig3_two_methods.png.
- l.89: E_n means gamma_n in Eq. (1) but the smooth level in Eq. (4); write E_n^s.
- Notation: q is a wavenumber (l.146) and a prime (l.205); p is a prime and a momentum (l.146).
- l.50: say S(gamma_n) is the mean of the left and right limits.
- l.105: "Sec. 2.2" is hard-coded.
- l.218: "about 1e-11": stored fit errors reach 6.9e-10.
- Figures: titles inside the images use "valley", "wiggle", "blurred", while the text uses "potential", "fluctuating part", "smoothed". Legends in Figs. 2 and 4 are unreadable at print size. Fig. 4 compares N=50,000 with a transplant at N=10,000 and shows an overshoot to 2.25 that the text does not explain. Captions lack N, sigma and line identities.
- PDF: "[AUTHOR NAME]", "[LINK TO BE ADDED]", "[Adapt to the journal's policy.]". arXiv entries have no proper format.
- FINDINGS.md disagrees with stored results:
  - F2.1 "never better ... at any N": the fit is better at N=300, 350, 800, 900, 950.
  - F5.7 "2.0" and "1.0 to 1.6": stored 1.75 and 0.96 to 1.38.
  - F7.8 scrambled values (see M4).
  - F7.9 "the same between x=2 and 10 and between x=20 and 40" (see M2).

## Checked and matching

Level accuracies and iteration counts (l.58 to l.62); shift 0.39 to 0.25; all seven sizes and predictions (l.97); 60 to 71% and correlations (l.99); the six smoothed differences; the two-method numbers; roughness values for zeros and controls (a) and (b); both sets of nine peak heights and positions; 0.84 to 0.88; all other Table 1 entries; the closed-formula and integral shares; all prediction-test numbers. Formulas (2) to (8), the dressing step, the travel-time quadrature and the damping factor agree with src/zv and the scripts; no sign or factor error found.

## Rejection risks

1. **Novelty and scholarship.** The 1993 and 1995 papers were not read; Hayashi and Sakai already report that zeros and random matrices give the same dimension; Ujfalusi et al. already discuss the N->infinity limit; Schumayer et al. built 100,000 zeros; Eq. (4) is a classical linearisation. Fix: restate the contribution as the controlled scale-by-scale measurement, the smoothed-shape stability, the travel-time map and the prediction test, and cite the prior results (M7).
2. **Claims beyond the data.** "Smoothed limit" where differences plateau at 0.5% and a drift remains; "reproduces" 1.5 with a biased estimator and a chosen range, failing at N=500; "no information" from two regularisers. Fix: the replacements in M1, M2, M3, M8, plus one figure of successive differences against N for several sigma.
3. **Controls, statistics and traceability.** Single realisations; a random-matrix control with an undisclosed anchoring artefact and a failed amplitude prediction; unequal peak statistics; an unanalysed N=50,000 transplant; about ten numbers with no script; an uncited footnote; draft-grade figures and placeholders. Fix: M4, M5, M6, M9, M10, M11, several seeds with error bars, and regenerated figures.

---

# Preliminary results of the reviewer (in memory only; NOT stored; to be reproduced by saved scripts)

**Roughness with the window-width bias fixed (M3).** "1.50 to three digits" does not survive; "zeros equal controls (a) and (b)" does.

| Whole range 0.02-100, box-type | old | corrected |
|---|---|---|
| zeros N=500 / 1000 / 2000 | 1.381 / 1.429 / 1.487 | 1.429 / 1.470 / 1.522 |
| zeros N=5000 / 10^4 / 2x10^4 / 5x10^4 | 1.501 / 1.499 / 1.497 / 1.500 | 1.534 / 1.534 / 1.532 / 1.536 |
| random-matrix 10^4 (seeds 1, 2) / 5x10^4 | 1.492, 1.492 / 1.492 | 1.527, 1.527 / 1.528 |
| transplant 10^4 / 5x10^4 | 1.492 / 1.497 | 1.527 / 1.533 |

- Fine-scale box-type value: 0.69 old, 1.007 corrected. A smooth sine gives 0.76 old, 1.000 corrected.
- The box-type estimator also reads low on test curves: 1.62 for true 1.8, 1.43 for true 1.5.
- Madogram on test curves (8 seeds): 1.770+-0.003, 1.496+-0.005, 1.206+-0.009. The paper's 1.221 is outside that.
- Scrambled phases at N=5x10^4: 1.017, 1.581, 2.005.
- Transplant at N=5x10^4 (madogram): 1.017, 1.578, 2.005, the same as the zeros.
- Evenly spaced levels differ: crossover 2.11 to 2.14.

**Peaks, like for like (M5).** Maximum within +-0.06 everywhere. Conclusion unchanged; the ln 8 peak is marginal.

| N | nine prime-power peaks | ln 8 | zeros, windows clear of prime powers (max) | random-matrix, same windows (max) |
|---|---|---|---|---|
| 10^4 | 1.9-5.6 | 1.86 | 1.41 | 1.62 (seed 1), 1.35 (seed 2) |
| 2x10^4 | 2.1-6.7 | 2.12 | 1.51 | 1.23 |
| 5x10^4 | 2.7-9.7 | 2.66 | 2.03 | 1.24 |

- Transplant at N=5x10^4: no peaks at ln p; bumps at 0.62, 1.00, 1.49 (about 0.9 x ln 2, 3, 5).

**First-order law at large N (S2, M11).**

| Levels | N | rms W measured | sqrt(2 Sum delta^2) | rms of first-order sum | share of W reproduced |
|---|---|---|---|---|---|
| zeros | 2000 | 19.2 | 21.1 | 18.5 | 0.935 |
| zeros | 10^4 | 35.7 | 40.1 | 34.0 | 0.918 |
| zeros | 2x10^4 | 46.8 | 53.3 | 44.4 | 0.909 |
| transplant | 10^4 | 36.9 | 49.3 | 34.9 | 0.872 |
| random-matrix, seed 1 | 10^4 | 40.3 | 94.2 | 38.1 | 0.51 |
| random-matrix, seed 2 | 10^4 | 39.7 | 108.5 | 37.8 | 0.07 |

- The law holds for the dressing potential up to at least N=2x10^4 (N=5x10^4 not yet run).
- Random-matrix amplitude failure is explained. Eq. (4) itself gives the right size (38 against 40). What fails is the shortcut sqrt(2 Sum delta^2): the slow part of the shifts cancels between neighbouring waves (rms shift 0.67, of which 0.39 is fast).
- The pinning offset is real: mean unfolded shift +0.17 and -0.23 for the two seeds, 0.000 for the zeros.
- New caveat: for these large shifts the law fails pointwise (share 0.07 to 0.51) while the size is right.

**Second-order bumps (M6), N=2x10^4.** Spectrum of the first-order sum against the residual W - W1, in units of the full median:

| Position | full | first-order sum | residual (its local background) |
|---|---|---|---|
| ln3-ln2 | 0.35 | 0.01 | 0.28 (0.13) |
| ln5-ln2 | 0.63 | 0.04 | 0.38 (0.17) |
| ln7-ln2 | 0.71 | 0.09 | 0.35 (0.18) |
| ln 6 | 1.53 | 0.44 | 0.41 (0.22) |
| ln 10 | 1.45 | 0.68 | 0.24 (0.20) |

- The difference bumps are absent at first order and present in the residual, so they are beyond first order. ln 6 is weak; ln 10 is not shown by this test.
- The whole region below ln 2 is beyond first order (0.15 full, 0.002 first-order).

**Drift (M1, M2).** Per doubling 0.026, 0.020, 0.019, 0.016, 0.016, 0.015; not uniform in x for N<=5000; shape change does not shrink below 0.5%. The smallest-change and smoothest-change fits agree after smoothing to 0.0002-0.016.

Two helper files written by the reviewer before it stopped: experiments/exp7b_common.py (helpers; first-order sum) and experiments/exp7b_drift.py (never run). They may be reused or replaced.
