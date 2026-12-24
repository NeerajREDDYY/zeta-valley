# zeta-valley

Author: Neeraj Reddy Mandadi. Code licence: MIT (see [LICENSE](LICENSE)).

A computational project on one question: if the zeros of the Riemann zeta function are treated as the energy levels of a particle in a valley, does that picture explain anything about them?

**New here? Read [START_HERE.md](START_HERE.md) first.** It explains the whole project for a reader with no background.

The background, the literature review and the full plan are in [docs/literature_review.md](docs/literature_review.md).

## Status

| Experiment | What | Status |
|---|---|---|
| 1 | Rebuild the 500-zero valley by two methods | **Done** |
| 2 | Prediction test: build from the first N zeros, predict the next ones | **Done** (answer: no) |
| 3 | Reproduce the Connes-Consani-Moscovici method | **Done** |
| 4 | Control for experiment 3: a "fake zeta" with zeros off the line | **Done** |
| 5 | Is the wiggle made by the primes? | **Done** |
| 6 | Zeros from primes only: benchmark of the known methods | **Done** |
| 6c, 6d, 6e | Why the errors follow one curve, and two tests of the explanation (added during the work) | **Done** |
| 7 | Large valleys (up to 50,000 zeros) and the fractal question | **Done** |
| 7b, 7c | Checks and corrections for the valley paper after a review; the 100,000-zero valley (added later) | **Done** |
| 8 | Symbolic regression with controls | **Done** |
| 10 | The blurred valley written with primes only (added during the work) | **Done** |
| 11 | How exactly must the Connes matrix know each prime? (added during the work) | **Done** |
| 12 | "Dig C": the part of the valley beyond the one-wave formula (added later) | **Done** |
| 13 | The error curve as a formula, and the best weights for the primes (added later) | **Done** |
| 14 | A whole family of "fake zetas", from true to fake (added later) | **Done** |
| 15 | The same curve for many more L-functions (added later) | **Done** |
| 16, 17 | Checks and corrections for the two papers on primes after reviews (added later) | **Done** |
| 8b | The machine-learning experiment redone after a review (added later) | **Done** |
| 9 | Write-up | Four drafts are in [writeup/](writeup/): three papers and one short note |

All findings, with numbers, are in [FINDINGS.md](FINDINGS.md). This file explains them in plain language.

**How the results were checked.** On 3 and 4 December 2026 each paper draft was read by a helper acting as a strict referee. The reviews found real mistakes: claims stronger than the data, numbers without a saved script, one bug in a measuring tool, and results that earlier papers already had. Every doubtful number was redone, about 110 sentences in FINDINGS.md were corrected, and each correction is listed there under "What was wrong before". The reviews are in [results/reviews/](results/reviews/), the literature checks in [writeup/reference_check.md](writeup/reference_check.md) and [writeup/novelty_exp13.md](writeup/novelty_exp13.md).

## The story in short

1. We can build the "valley" whose energy levels are the zeta zeros, for up to 100,000 zeros, and check that it is right.
2. The valley is, almost exactly, **one wave per zero** added on top of a smooth valley. The size of each wave is how far that zero sits from its "smooth" position.
3. Because of this, the valley **keeps changing** when zeros are added (it gets finer and bigger ripples) and never settles. But if you **blur** it a little, its shape stays the same to about 1%, and it no longer depends on the method used to build it. (We cannot show that the blurred valley truly settles; its height still drifts slowly.)
4. The valley has **no single fractal dimension**. One straight-line fit gives anything from 1.3 to 2.1, depending on how one measures; the values in the old papers (1.5, 1.8, 2) lie in this range. Random levels with no primes give the same numbers.
5. **The primes are inside the valley**, and we found where: a special frequency analysis shows a sharp peak for every prime power. Random levels show no peaks. Between the peaks there are small bumps where two primes mix (at ln p + ln q and ln p - ln q); a formula with nothing fitted predicts them.
6. The blurred valley can be **written down from primes only**: primes up to 13 already give 92% of it, primes up to 1000 give 99.7%.
7. The valley **cannot predict** the next zeros. It holds the same information as the zeros it was built from, no more.
8. For "zeros from primes only", the classical formulas follow **one simple curve** at all heights, within about 5% (low zeros do up to 20% better). The curve is predicted, with nothing fitted, by random-matrix theory. We wrote the curve as a formula, used it to design better weights for the primes (**about 40% less error**, confirmed on real primes), and confirmed the curve on 15 sets of other functions of the same family (190,000 zeros). The basic picture behind the curve is from earlier papers (Gonek 2012, Ghosh 2022); the curve, its prediction, the formula and the weights were not found in the literature.
9. The new method of Connes and co-authors is in a different league for the first zeros (55 correct digits from primes up to 13). We reproduced it and found a simple rule for how large the matrix must be (about 2 × cut-off × ln cut-off). Their own published numbers are fine; numbers quoted by others for large cut-offs with a small matrix are limited by the matrix size.
10. That huge accuracy is **not** what makes zeta special: a "fake zeta" that has zeros off the line gets the same accuracy. What makes the true functions special is that their matrix stays **positive**. For the fake zeta it turns negative at cut-off 30.57, and one single group of four zeros off the line is the cause. (That the fake zeta's matrix turns negative was already reported in two 2026 preprints; the exact place and the guilty zeros are ours.)
11. Positivity is an extremely sharp test: at cut-off 13 the matrix turns negative if the weight of the prime 2 is too large by 7 parts in 10⁵⁸. But a control showed that this is **not special to the primes**: the non-prime parts of the matrix are pinned even more sharply. What is special to the primes is how steeply their influence falls from 2 to 11.
12. A machine-learning formula search finds a few primes in the zeros (2 to 8 in one formula, 22 with ten formulas in a row) and nothing new. A plain classical fit on the same data finds 41.
13. A family of fake zetas with a dial from "true" to "fake" shows there is no single rule for when the Connes matrix catches a fake. One bad zero is responsible each time, and below the critical cut-off a fake looks perfectly healthy.

## Experiment 1: results

The goal was to rebuild the valley of Wu and Sprung (1993): a valley whose first 500 energy levels are the first 500 zeros. This is not a new result. It is the base that the later experiments stand on.

**Both methods work.** Each produces a valley whose levels match the zeros to about 0.00000000004.

| Step | Result |
|---|---|
| Zeros | First 2,000 zeros computed in 5.5 seconds, each with a proven error below 10⁻³⁰ |
| Smooth valley (formula only) | Misses each zero by 0.39 on average, and by 0.98 at worst |
| Method A: least-squares fit | All 500 levels match to 6 × 10⁻¹²; 7 steps, 19 seconds |
| Method B: dressing transformation | All 499 bound levels match to 4 × 10⁻¹¹; 143 seconds on 20 cores |
| A against B | The two valleys agree to about 0.7, where the wiggle itself is about 10 |

![The valley](results/exp1/fig1_valley.png)

![The wiggle](results/exp1/fig2_wiggle.png)

![Two methods](results/exp1/fig3_two_methods.png)

![Smooth valley errors](results/exp1/fig4_smooth_errors.png)

### What we learned

1. **The dressing method cannot be run in ordinary arithmetic.** With the usual 16 digits, the recursion is wrong by 5 × 10⁻⁸ at 10 levels and by thousands at 60 levels. It needed about 2,500 digits (8,192 bits) for 500 levels. We run it in arithmetic that carries a proven error bound on every number, so the valley values are certified. This matters for the plan: a valley from 100,000 zeros will need a different algorithm, not just more time.
2. **We see no difference between odd and even levels.** A 2008 paper reported that its valley reproduced even-numbered zeros well and odd-numbered ones badly (first zero 13.03 in place of 14.13), and left the reason open. Our dressing valley gives 14.134725141720 for the first zero, and the worst error is the same size for odd and even levels. In our reconstruction the effect does not appear.
3. **The two valleys are close but not identical.** Their difference is a fast ripple of about 1 unit across the whole valley. A finite list of levels does not fix the valley uniquely, and the two methods treat the top level differently (method A keeps the smooth wall above it; method B makes the valley flat there). We have not tested whether that fully explains the ripple.
4. **One published number does not match ours.** The research notes quote a paper that gives 542.023 for the 300th level of the smooth valley. We get 542.547 (the true zero is 541.847). Our value agrees with the counting rule the valley is built from, so we trust it, but we could not read the original paper to find the cause.
5. **A first look at prediction.** The fitted valley's levels 501 to 505 are almost the same as the smooth valley's (for example 812.756 against 812.746; the true zero is 812.771). This is only five levels and is not a result yet. Experiment 2 measures it properly.

### Limits

- The 1993 paper is behind a paywall. The formula and the constant V0 = 3.10073π come from later papers that quote it.
- That constant does not make the smooth count exactly zero at the bottom of the valley (it gives 0.0045). We kept the published value. The exact root would be 3.0803π.
- Method A here uses Gauss-Newton steps. The original used conjugate gradients. Both adjust the valley along the same directions, but they need not end at exactly the same valley.
- All numbers are from single runs on one machine (Apple M2 Ultra).

## Experiment 6: zeros from primes only

**Question.** Several published formulas estimate the zeros using only prime numbers. How good are they, compared fairly, at low and at very high zeros?

**What was done.** Eight groups of zeros, from the first 100 up to zero number 10,000,000,000. Three published rules. 22 choices of "use primes up to X", from X = 2 to X = 10,000,000. The error is measured as a fraction of the average gap between neighbouring zeros.

| Finding | Numbers |
|---|---|
| With no primes, the smooth formula alone | misses by 0.22 of a gap (first zeros) to 0.37 of a gap (zero 10¹⁰) |
| Primes help everywhere, but less at great height | best error 0.0066 of a gap for zeros 1001-2000; 0.052 at zero 10¹⁰ |
| **One curve for all heights** | the error depends almost only on u = ln X / ln(height / 2π). From zero 10⁴ upward all 73 measured points are within 6% of one curve (at u = 1 the curve is 0.039 of a gap). Low zeros do up to 20% better |
| "Euler product" and "sharp sum" | give the same error for cut-offs of 30 and more (within 1.3%). For very small cut-offs the Euler product is 2 to 7% better |
| The formulas break when X is larger than about (height × ln(height/2π))² / 6 | first 100 zeros: error jumps from 0.006 to 0.23 |
| **The break can be repaired** | adding one closed-form term (it comes from the pole of zeta) brings 0.23 down to 0.0013. For one of the three rules (Gonek's) the repair is already built into the published formula; the repair of the plain sum and the numbers are ours |
| A published rule for the size of the error (LeClair) | describes the break only. We read the paper: it was meant for that case, so this is no criticism of the rule |

![One curve](results/exp6/fig3_collapse.png)

![Pole term](results/exp6/fig4_pole_term.png)

![All methods](results/exp6/fig1_error_vs_cutoff.png)

### Why one curve? (experiment 6c, added later)

We found the reason, and it gives a prediction with nothing fitted.

Using primes up to X is the same as looking at the list of zeros through a filter that removes all fast waves. Measured in gaps between zeros, the filter depends only on the number u. And the local pattern of the zeros is known to be the same as the pattern of the energy levels of large random matrices, at every height. So we did the same filtering on random-matrix levels, with no primes and no zeros at all. **The result is the orange line: it goes through the measured points.**

![Random-matrix prediction](results/exp6/fig5_universal_curve.png)

For example at u = 1 the random-matrix prediction is 0.0392 of a gap; measured with real primes: 0.038 to 0.041. **Honest note on novelty.** The picture "a cut prime sum is the list of zeros seen through a smoothing filter" is not ours: Gonek (2012) and Ghosh (2022) had it. What we did not find in the literature is the single curve in u and its prediction from random matrices.

### The curve as a formula, and a better weight for the primes (experiment 13, added later)

A helper worked out the theory behind the orange line.

1. **A formula.** To first order the curve can be written in closed form (logarithms and one special function). It is within 2% of the true curve for small and for large u, and up to 8% too high near u = 0.5.
2. **An exact limit.** For many primes the error tends to 0.045944/u² (the exact number is 1/(4√3·π)). With one more correction (an argument, not a proof) the formula is right to 0.25% for every u from 1 to 10.
3. **A better way to weight the primes.** The theory was used to design the best weights. The best shape is a smooth dome that ends with a jump; it does not fade to zero. Predicted gain over the sharp cut: 38% and 44%. Measured with real primes, with the weights fixed beforehand: 37% and 42%. In plain words: with the new weights, primes up to one million do almost as well as primes up to 100 million did before.
4. **The price.** The typical error gets much smaller, but the rare worst errors (two zeros very close together) get larger.

![Formula against simulation](results/exp13/fig1_formula_vs_mc.png)

![Better weight](results/exp13/fig2_best_weight.png)

A literature search (48 searches, [writeup/novelty_exp13.md](writeup/novelty_exp13.md)) did not find the formula, the limit or the optimised weight anywhere. The building blocks are classical, so a specialist should confirm before we call it new mathematics.

### Two tests of that explanation (experiments 6d and 6e, added later)

If the curve really comes from random-matrix statistics, two more things must be true. We tested both.

**Test 1: other functions.** Zeta has relatives, called Dirichlet L-functions. They have their own zeros and their own prime formulas. We took three of them and estimated about 600 zeros of each from primes only. Their errors follow the same curve as zeta's at the same heights (within about 15% of the random-matrix curve at these low heights), with nothing adjusted.

![Other L-functions](results/exp6/fig7_other_lfunctions.png)

**Test 2: use the idea as a tool.** There are many ways to cut the prime sum: stop sharply at the last prime, or let the weights fade out slowly. Which is best? We answered this with random matrices only (no primes, no zeros), and then checked with real primes.

| Question | Random-matrix prediction | Real primes (zeros near number 10⁶) |
|---|---|---|
| Error of the sharp cut, primes up to 10⁸ | 0.0160 of a gap | 0.0156 ± 0.0001 |
| Best shape with primes up to 10⁶ and 10⁸ | full weight for the first quarter, then fade out | the same shape wins (and in 7 of 7 cases in all) |
| Gain of the best shape over the sharp cut | 12% and 17% | 14 ± 2% and 19 ± 2% |
| A triangle-shaped fade | 60 to 68% worse than sharp | 54 to 64% worse |

(Numbers from the repeat with 10,000 zeros and error bars, experiment 16.)

The gain itself is small. The point is that the prediction was made before any prime was used, and it was right in all three cases we tried. (Experiment 13 later found a much better shape, with a gain of about 40%.)

![Best cut](results/exp6/fig6_best_cutoff.png)

### Many more functions (experiment 15, added later)

The test on other functions was repeated on a much larger scale: 190,000 zeros of 15 sets of functions. Real and complex Dirichlet characters, moduli from 3 up to 100,000, and two functions of a different kind ("degree 2": Ramanujan's Delta function and an elliptic curve).

1. **The curve holds for all of them.** Where the zeros are dense, every set is within 6% of the random-matrix curve, and within 1% on average.
2. **Only the density of zeros matters.** 40 functions with modulus near 1000, at heights 16 to 58, give the same curve as zeta at heights 18,000 to 50,000.
3. **The curve is not exact.** With this much data a fine structure of a few per cent shows up, and it is a little different for each function. We traced it to sharp "spectral lines" that the zeros have and random matrices do not. A formula for these lines was right in 108 of 108 checks. A literature search made afterwards showed that this formula is already known for zeta (Fujii, 1982); what is ours is the link between these lines and the fine structure of the curve.

![More L-functions](results/exp15/fig1_more_lfunctions.png)

![Fine structure](results/exp15/fig2_fine_structure.png)

## Experiment 5: is the wiggle of the valley made by the primes?

**Yes, and we can now say how.**

1. **One wave per zero.** The wiggle is close to a plain sum of waves, one for each zero. The size of each wave is twice the distance between the zero and the smooth guess for it. This simple formula explains 91 to 93% of the wiggle.
2. **A valley built from primes only looks like the real one.** We estimated the first 500 zeros from primes alone (experiment 6) and built a valley from those estimates. With the prime 2 alone it reproduces 26% of the true wiggle. With primes up to 5: 72%. Up to 13: 88%. Up to 1000: 99.2%.
3. **The primes can be read back from the shape of the valley.** A local frequency analysis of the valley, with the right change of variable ("travel time"), shows a sharp peak at ln 2, ln 3, ln 4, ln 5, ln 7, ln 8, ln 9, ln 11, ln 13 and so on, and nothing at 6, 10, 12, 14, 15. Valleys built from random-matrix levels show no peaks. Valleys built from zeros taken from much higher up show the peaks in the wrong places, as theory says they should.

![Primes read from the valley](results/exp5/fig_prime_ridges_N50000.png)

![Map](results/exp5/fig_prime_map_N20000.png)

**What this means.** The valley is a re-coding of the list of zeros. It holds the same information as the zeros, no more. The primes are in it because they are in the zeros.

### What the one-wave formula misses (experiment 12, "dig C", added later)

The one-wave formula explains 90 to 95% of the wiggle. Three things were left over: a remainder, small bumps between the prime peaks, and a slow upward drift of the blurred valley. All three turn out to be "second-order" effects (they come from the squares of the zero shifts).

1. **The small bumps are two primes mixing.** They sit at ln p + ln q and ln p - ln q. A formula with nothing fitted gives their heights from the strengths of the two primes. Over 142 such lines the measured heights follow the formula (correlation 0.95), but they are 15 to 25% weaker than predicted; that part is not explained. Random levels have no such lines.
2. **The drift is explained.** A formula predicts each step of the drift to about 2%. One step was predicted before it was measured: from 50,000 to 100,000 zeros, predicted 0.0140, measured 0.0137.
3. **The drift is not special to zeta** (random levels drift in the same way) and it probably never stops, but it is extremely slow: the height would grow from 0.32 at 100,000 zeros to about 0.36 at one million. The "never stops" part rests on one assumption.
4. **Honest negative part.** The corrections do not get small quickly (the third is as large as the second), so this is not a practical way to describe everything that is left.
5. **How new?** A literature search (26 web searches) did not find the second-order formula, the two-prime bumps or the drift law for the valley. The physical reason for the drift is known in another setting (a 2019 physics paper on fast ripples), and Paper A now cites it. The report is in [writeup/novelty_exp12_exp15.md](writeup/novelty_exp12_exp15.md).

![Combination bumps](results/exp12/fig2_combination_bumps.png)

![Drift](results/exp12/fig3_drift.png)

## Experiment 7: big valleys, and is the valley a fractal?

**What was done.** Valleys were built from 500, 1000, 2000, 5000, 10,000, 20,000 and 50,000 zeros. Every valley was checked: about 200 of its levels were recomputed by another method and agree with the zeros to 0.001. The same was done for three "fake" lists of levels: random-matrix levels (no primes), zeros taken from much higher up and moved down, and perfectly evenly spaced levels.

| Finding | Numbers |
|---|---|
| The wiggle keeps growing | size 11.9 with 500 zeros, 67.6 with 50,000 zeros (grows like N^0.38) |
| The raw valley never settles | valleys for N and 2N differ by 60 to 70% of the wiggle |
| **The blurred valley keeps its shape** | after a small blur (width 0.05), one size and the next differ by 2.1%, then 0.7, 0.9, 0.5, 0.5, 0.6% (the last is 20,000 against 50,000). It stops improving after 10,000 zeros, so we cannot say that it settles |
| A slow drift remains | the height of the blurred valley rises each time N doubles: 0.026, 0.020, 0.019, 0.016, 0.016, 0.015 |
| **No single fractal dimension** | smooth at small scales (1.02), like pure noise at large scales (2.00), a short crossing zone between. One straight-line fit gives anything from 1.3 to 2.1, depending on how it is made |
| We do not reproduce the old value 1.5 | our first match (1.50) came from a bug in our own measuring tool. Fixed, it gives 1.53 (and 1.43 for 500 zeros). This claim is withdrawn |
| Roughness has nothing to do with primes | random-matrix levels and zeros from higher up give the same numbers (1.017, 1.571, 2.000 and 1.017, 1.578, 2.005 against 1.017, 1.581, 2.005 for the zeros, at 50,000 levels). An earlier paper (Hayashi and Sakai, 2026) already made this kind of comparison |

![Roughness](results/exp7/fig1_roughness_by_scale.png)

![Size of the wiggle](results/exp7/fig2_wiggle_size.png)

![Spectrum](results/exp7/fig3_spectrum_fixed_stretch.png)

**Corrections after a review (experiment 7b).** A helper acted as a referee for the valley paper and found claims that were stronger than the data. Every doubtful number was redone with a saved script. What changed: "settles" became "keeps its shape"; the match with the published value 1.5 was withdrawn (bug in our tool); the comparison of prime peaks with the background is now done with one rule for both (the peaks stay, the one at 8 is weak); of five small "combination bumps" only two pass a real test; the one-wave formula is now tested up to 50,000 zeros (it explains 90 to 95% of the wiggle in the middle of the valley and 99.9% near the centre). Details: section "Experiment 7b" in [FINDINGS.md](FINDINGS.md).

**The 100,000-zero valley (experiment 7c).** It finished building on 4 December 2026. Nothing changes: wiggle size 89.6, one-wave formula 90% in the middle and 99.9% near the centre, same roughness numbers, blurred shape 0.4% away from the 50,000-zero one, drift as predicted.

**Plan change.** A valley from one million zeros was a stretch goal. The cost grows like N^2.3 and would be hundreds of hours. It was dropped, because nothing changes between 5000 and 50,000 zeros.

## Experiment 10: the blurred valley from primes only

This experiment was added during the work, because experiments 5 and 7 pointed to it.

1. **The blurred valley does not depend on the building method** (tested for 500 zeros). Two different methods give valleys that differ by 0.67. After a small blur they differ by 0.019 (and 0.002 with a bit more blur).
2. **It can be built from primes alone.** Take zeros estimated from primes only, build the valley, blur it. With the prime 2 alone: 43% of the true blurred valley. Primes up to 5: 84%. Up to 13: 92%. Up to 100: 98%. Up to 1000: 99.7%.
3. **There is a direct formula** (no valley building at all) that gives 93 to 96% near the centre.
4. **Which primes matter where.** At height E in the valley, the primes that shape it (to first order) are those up to about the square root of E / 2π. This is our own short calculation; the numbers agree with it.

![Blurred valley from primes](results/exp10/fig1_blurred_valley_from_primes.png)

![How many primes](results/exp10/fig2_primes_needed.png)

## Experiment 2: can the valley predict the next zeros?

**No.** For 22 sizes N from 100 to 2000 we fitted a valley to the first N zeros and looked at its next 50 levels (1100 predictions).

| Method | Typical error on the next 50 zeros |
|---|---|
| Smooth valley (uses no zeros at all) | 0.338 |
| Fitted valley, smallest change | 0.342 |
| Fitted valley, smoothest change | 0.866 |

The fitted valley is never better than the smooth one. For the first two levels after N it is even worse. This is a clean negative result: building the object from known zeros does not tell us new zeros.

![Prediction](results/exp2/fig1_prediction_error.png)

## Experiment 3: the Connes method

Connes, Consani and Moscovici (2025) build a matrix from the primes below a cut-off. One of its eigenvectors gives numbers extremely close to the zeta zeros. We wrote our own program from their paper, with exact error bounds on every number.

| Finding | Numbers |
|---|---|
| Their headline number is reproduced | first zero, primes up to 13: error 2.43629 × 10⁻⁵⁵ (published: 2.44 × 10⁻⁵⁵) |
| Their whole table is reproduced | 150 of 150 entries, to the rounding of the printed digits |
| **The error depends on the matrix size, not only on the primes** | cut-off 67: error 10⁻¹⁶⁸ with a matrix of size 100, 10⁻³⁴⁶ with a large enough matrix. The published table (cut-offs up to 14) is fine; values quoted by others for large cut-offs with a small matrix are not final |
| **How large must the matrix be?** | about 2 × cut-off × ln(cut-off). Found from cut-offs up to 67; it then correctly predicted the size needed at cut-off 100 (921 predicted, 900 to 950 found). We have no explanation for this rule |
| With a large enough matrix | about 5.3 more correct digits for each unit of cut-off |
| Misprints | three formulas in their paper do not fit together as printed; four numbers in Connes's letter are 10 times too large |
| Against the classical formulas (experiment 6) | with primes up to 13, classical error 0.07; Connes method 10⁻⁵⁵ for the first zero, 0.002 for zero 50 |

![Two regimes](results/exp3/fig1_two_regimes.png)

![Digits per cut-off](results/exp3/fig2_first_zero_vs_cutoff.png)

The technical notes are in [results/exp3/NOTES.md](results/exp3/NOTES.md).

## Experiment 4: a "fake zeta" as a control

The Connes matrix gives 55 digits of the first zero. Is that a special property of zeta? To find out we fed the same program a "fake zeta": the Davenport-Heilbronn function. It has the same kind of symmetry as zeta, but it is not built from primes in the same way, and it is known to have zeros off the famous line. We also ran three true relatives of zeta (Dirichlet L-functions) and a zeta with deliberately wrong primes.

| Input | Small cut-off | Large cut-off |
|---|---|---|
| Three true relatives of zeta | tiny positive lowest eigenvalue, zeros very accurate | still positive up to cut-off 100 to 150 (first zero right to 10⁻¹⁶⁹) |
| Fake zeta | **also** tiny positive, zeros about as accurate (10⁻²⁷ at cut-off 30) | **negative** from cut-off 30.57, and the method stops working |
| Zeta with wrong primes | negative at once | negative |

What this means:

1. **The amazing accuracy is a property of the method, not of zeta.** The fake zeta gets it too.
2. **The real fingerprint is the sign.** For true functions the lowest eigenvalue stays positive. For the fake one it becomes negative. This is an old theorem (Weil's criterion) seen at work in a finite matrix.
3. **Where exactly, and which zero.** Proved: the matrix has a negative eigenvalue at cut-off 30.5722 and above. Best estimate of the exact point: 30.571 (an extra, larger run made afterwards as a test landed where the estimate said). An exact formula splits the eigenvalue into one amount per zero: the first group of four zeros off the line (at height 85.7) gives the negative amount that tips the balance, and nothing else does. Take that group out and the matrix is positive again. At this cut-off the method does not yet locate that zero (it resolves zeros only up to height 62), so the sign is the more sensitive detector.
4. **The information is still there.** After the sign change, another eigenvector takes over. At cut-off 200 it gives the off-line zeros of the fake zeta to 137 digits.
5. A published table for one of the relatives of zeta (Groskin 2026) had negative eigenvalues at cut-offs 23 and 29. With exact formulas they are positive. The author had already suspected a rounding problem.
6. **Corrections after a review (experiment 17).** Some of our large cut-off runs used a matrix that was too small: the answers "positive" stand, but the sizes of the eigenvalues were not final (for one function the true value is 48,000 times smaller). For the true relatives of zeta, "stays positive" must be so if the Riemann hypothesis holds for them, so it is a check of our program, not a discovery.

![Sign change of the fake zeta](results/exp17/fig2_dh_sign_change.png)

![Zero by zero](results/exp17/fig3_zero_by_zero.png)

The technical notes are in [results/exp4/NOTES.md](results/exp4/NOTES.md).

### A whole family of fake zetas (experiment 14, added later)

One fake zeta is one example. To see if its numbers are a rule, we built a family with a dial t: at t = 0 it is a true relative of zeta, at t = infinity it is a pure fake, and in between the zeros off the line can be moved up, down, and closer to the line.

| Question | Answer |
|---|---|
| Does the true member (t = 0) stay positive? | Yes, as far as we looked (cut-off 208.75) |
| Do the fakes lose positivity? | Yes: proved for 39 members, at cut-offs from 2.7 to 330 |
| Is there one rule "height of the first bad zero / cut-off = 14"? | No. The number runs from 7 to 25 |
| Which zero causes it? | One zero each time. Mostly the lowest bad zero (38 of 44 functions), sometimes a higher one further from the line |
| A bad zero very close to the line? | Still caught, only a little later (moved off by 0.000001: less than twice the cut-off needed for 0.3) |
| Does a fake look bad before its critical cut-off? | No. Just below it, the matrix of a fake looks as healthy as that of a true function |

So the matrix is a real detector of bad zeros, but only once the cut-off is high enough for the zero in question, and a positive matrix at one cut-off says nothing about zeros higher up.

![The family](results/exp14/fig1_law.png)

The technical notes are in [results/exp14/NOTES.md](results/exp14/NOTES.md).

## Experiment 11: how exactly must the matrix know each prime? (added later)

Experiment 4 showed that the sign of the lowest eigenvalue is the real test. So how sharp is that test? We changed the weight of one prime by a tiny amount and looked for the smallest change that turns the sign negative.

| Prime (cut-off 13) | Smallest error that turns the matrix negative | Meaning |
|---|---|---|
| 2 | 7 × 10⁻⁵⁸ | its weight may not be too large by more than this |
| 3 | 8 × 10⁻⁵⁶ | |
| 5 | 2 × 10⁻⁵⁰ | |
| 7 | 8 × 10⁻⁴⁴ | |
| 11 | 7 × 10⁻²⁵ | |

- **The small primes are pinned almost to the full accuracy of the method** (on one side; a weight that is too small is tolerated about 1,600 times more).
- **But the primes are not special in this.** This is a correction from experiment 17. The same test on the parts of the matrix that contain no primes gives an even sharper limit (3 × 10⁻⁵⁹), and adding a random matrix of that size breaks positivity too. So the earlier sentence "positivity fixes ln 2 to 57 digits" read too much into the numbers and is withdrawn. What is special to the primes is the steep ranking in the next point.
- **The prime 2 does almost all the work.** In the special eigenvector it carries 99.1% of the prime part; the prime 3 carries 0.9%; the last prime before the cut-off carries almost nothing.
- **A wrong prime does two things to the zeros:** it moves the true zeros (the first one by about 10 times the error) and it creates false zeros that do not belong.

![Sensitivity](results/exp11/fig1_sensitivity.png)

![Controls](results/exp17/fig4_sensitivity_controls.png)

This is simple mathematics once the eigenvalue is known (a straight-line law, see FINDINGS F11.3).

**Honest note on novelty.** A web search made after this experiment found that the question is not new: Connes and Consani asked it in 2023 for a very small cut-off, and a preprint posted on 25 November 2026 reports numbers very close to ours. So this experiment is an independent confirmation. What we did not find elsewhere is the share of each prime and the effect on the zeros. The same search found two 2026 preprints that already report the sign change of the fake zeta (experiment 4); see FINDINGS for what remains ours there.

## Experiment 8: can a formula-search program find the primes?

Symbolic regression is a program that searches for a short formula that fits data. We gave it the zeros and asked for a formula. We also gave it test data where we know the answer, and random data with no primes.

The first version of this experiment had mistakes (a wrong sign, a test with too much noise, an unfair comparison). A helper acting as referee found them. The experiment was done again with rules fixed before the runs (experiment 8b: 118 new runs). The table shows the new results. There are 47 prime powers that could be found.

| Method, on the first 1000 zeros | Prime powers found | False waves |
|---|---|---|
| Formula search, one formula (up to one hour) | 2 to 8 | 0 to 20 |
| Formula search, ten formulas in a row | 22 | 9 to 10 |
| Classical least-squares fit of waves (50 seconds) | 41 | 0 |
| Classical Fourier analysis of the count of zeros | 41 (47 with 10,000 zeros) | 0 |

| Control | Result |
|---|---|
| Made-up data with known waves, also with realistic noise | found in all runs |
| Random levels with no primes | no prime reported in 20 of 20 runs (good) |
| Waves at false "prime" places | in 1 of 4 runs the program reports the prime 2; we found the reason (the zeros themselves carry the primes) |
| Law of the wave sizes, from a table we prepared | finds 0.3183 × e^(−w/2) / m; the true number is 1/π = 0.31831 |
| Anything beyond the primes | nothing found; a planted wave of 0.0013 gaps is found |

So the program works honestly, but classical methods are far stronger on this problem, and nothing new was found. That is a clear negative result, and the note says so.

![Spectrum](results/exp8b/fig1_spectrum.png)

The technical notes are in [results/exp8b/NOTES.md](results/exp8b/NOTES.md).

## The papers

Drafts are in [writeup/](writeup/) (LaTeX source and PDF). After the reviews, the old combined paper on primes was split in two, because it held two different stories.

| File | Topic | Pages | Experiments |
|---|---|---|---|
| [paperA_valley.pdf](writeup/paperA_valley.pdf) | The valley: no limit, stable blurred shape, no single fractal dimension, where the primes sit, second-order structure, no prediction | 23 | 1, 2, 5, 7, 7b, 7c, 10, 12 |
| [paperB1_primesums.pdf](writeup/paperB1_primesums.pdf) | Paper I. Zeros from prime sums: the one-curve law, its random-matrix prediction and formula, better weights, other L-functions, the pole term | 23 | 6, 6c to 6e, 13, 15, 16 |
| [paperB2_weilform.pdf](writeup/paperB2_weilform.pdf) | Paper II. The Connes matrix: certified computation, matrix size, the fake zeta and where it fails, sensitivity with controls | 25 | 3, 4, 11, 14, 17, 19 (in part) |
| [noteC_symbolic.pdf](writeup/noteC_symbolic.pdf) | Short note: formula search with controls, against classical fits | 9 | 8, 8b |
| [paperB_primes.pdf](writeup/paperB_primes.pdf) | The old combined draft. Kept for the record only; it is replaced by Paper I and Paper II and contains claims that were later corrected | 14 | |

They are drafts, not ready to submit. Open in every paper: reference details marked CHECK. The code is public at https://github.com/NeerajREDDYY/zeta-valley. Several 2026 preprints by others were read only as abstracts and must be read in full first. A specialist should look at the claims of novelty.

## Folder layout

```
zeta-valley/
  README.md              this file (plain-language summary)
  FINDINGS.md            every finding with numbers, what went wrong, plan changes
  requirements.txt       exact library versions
  data/                  the zeros (computed here, with proven error bounds)
  src/zv/                the library
    zeros.py smooth.py solver.py     zeros, smooth valley, energy levels
    fit.py dressing.py dress_ode.py  the valley-building methods
    shoot.py                         independent check of levels
    primesum.py                      zeros from primes (classical sums)
    ccm.py                           the Connes method
    ccm_general.py                   the same for other functions (experiments 4 and 11)
    ccm_checks.py ccm_family.py      checks and the second fake-zeta family (experiments 17, 14)
    rmt_curve.py                     the error curve as a formula (experiment 13)
    lfun.py                          zeros of other L-functions (experiment 15)
    second_order.py                  second-order part of the valley (experiment 12)
    fractal.py fractal2.py surrogate.py   roughness measures (fractal2 is the corrected one), fake level lists
  experiments/           one or more scripts per experiment (exp1_... to exp17_...)
  results/expN/          numbers (summary.json), figures (fig*.png), logs, technical notes (NOTES.md)
  results/reviews/       the stored referee-style review (valley paper); the others are summarised in FINDINGS
  writeup/               paper drafts, reference check, novelty checks
  START_HERE.md          the guide for a reader with no background
  papers/                arXiv sources that were read (not our work; NOT in the online repository, because the copyright belongs to their authors)
```

**Not in the online repository.** The Python environment (`.venv/`), the papers by other authors (`papers/`) and the large binary intermediate files (`results/**/*.npz`, `*.npy`, about 1.1 GB: potentials, zero lists, cached sums). The scripts produce the binary files again when they are run; all numbers, tables, logs and pictures that the papers use are included.

## How to run it again

Every script is run from this folder in the same way, for example:

```
PYTHONPATH=src .venv/bin/python experiments/exp1_reproduce.py
PYTHONPATH=src .venv/bin/python experiments/exp7_build.py
PYTHONPATH=src .venv/bin/python experiments/exp7_analysis.py
```

Each script says at its top what it does and where its output goes. Run times on the Apple M2 Ultra (with other jobs running at the same time): experiment 1 about 5 minutes; experiment 3 about 50 minutes; experiment 4 about 35 minutes; experiment 11 about 40 minutes; the 50,000-zero valley about 50 minutes; experiment 2 about 2 hours; experiment 8 about 1 hour.

To rebuild the environment from nothing:

```
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
```

Experiment 8 uses PySR, which needs the Julia language. Julia was installed by PySR inside `.venv/` only. Nothing was installed system-wide.

## Author and licence

This project is by Neeraj Reddy Mandadi (independent researcher, Hyderabad, India; neerajreddy2004@gmail.com).

The code (the folders `experiments/` and `src/`, and the scripts in `results/`) is under the MIT licence: see [LICENSE](LICENSE). You may use, change and share it if you keep the copyright notice.

The paper drafts in `writeup/` and the texts (this file, START_HERE.md, FINDINGS.md) are copyright of the author and are not under the MIT licence. You may read and cite them; please ask before you reuse them.
