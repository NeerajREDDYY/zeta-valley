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
| 18 | The Connes operator drawn as an "object": a ring plus one term made from primes | **Done** (a picture of known work) |
| 19 | What the Connes object tends to (Riemann's bump), and where the uncertainty principle enters | **Done** (mostly a confirmation of a November 2026 paper) |
| 20 | Could the Connes system be a real, imperfect physical thing? | **Done** (one cut-off) |
| 21 | The uncertain environment: random errors in the primes, and random primes | **Done** |
| 22 | One landscape made from the primes, and a simulated laser cavity | **Done** (a simulation, not a design) |
| 23 | What a real device must keep, and how far up it shows the zeros | **Done** |
| 24 | One curve for the lowest state, for the error of every zero, and for the end of the method | **Done** (the curve was already public as a conjecture) |
| 25 | Not an experiment of its own: a runner script for certified large runs, and the folder of the theory report | Tool and stored runs |
| 26 | The same law for Dirichlet L-functions | **Done** |
| 27 | The ladder of low states | **Done** |
| 28 | Where the lowest eigenvalue comes from; the constant of the error law; small matrices; self-correction | **Done** |
| 29 | The valley of the Connes spectrum, and the levels above the end of the method | **Done** |
| 30 | Does the curve belong to the window or to the primes? | **Done** |
| 31 | Larger cut-offs (64 and 80), and what depends on the matrix size | **Done** (cut-offs 100 and 90 finished on 25 December; the first-zero predictions held at both, one other prediction at 100 missed) |
| 32 | How the lowest state and its eigenvalue depend on the matrix size, far above the rule size (false plateaus, common curve, primes in the matrix size) | **Done** |
| 33 | The two key numbers of the true state on a fine grid of cut-offs, for zeta and for relatives of zeta; the waves made by the primes | **Done for the main part** (25 December; registered tests held and failed as listed in the section on experiment 33 and, one by one, in the note `writeup/noteE_waves.pdf`: 72 statements, 50 held, 9 failed, 9 between, 4 without such a verdict) |
| 34 | The bends below whole-number cut-offs in functions without a product over primes: does the bend go with the kind of the number, or with the weight of the term that enters there? | **Done** (30 and 31 December; it goes with the weight; plain summary in [RESULTS_DEC30.md](RESULTS_DEC30.md), note for specialists `writeup/noteF_bends.pdf`) |
| 9 | Write-up | Five drafts are in [writeup/](writeup/): three papers and two short notes (the second note is being revised) |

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
9. The new method of Connes and co-authors is in a different league for the first zeros (55 correct digits from primes up to 13). We reproduced it and found a simple rule for how large the matrix must be (about 2 × cut-off × ln cut-off). (Correction, 25 December 2026: Luekens had published this rule on 1 November 2026; we found it independently.) Their own published numbers are fine; numbers quoted by others for large cut-offs with a small matrix are limited by the matrix size.
10. That huge accuracy is **not** what makes zeta special: a "fake zeta" that has zeros off the line gets the same accuracy. What makes the true functions special is that their matrix stays **positive**. For the fake zeta it turns negative at cut-off 30.57, and one single group of four zeros off the line is the cause. (That the fake zeta's matrix turns negative was already reported by others in 2026. Correction, 25 December 2026: the place was also bracketed by others before us, with certificates; our upper bound, 30.5722, is the sharpest one we know. That one group of zeros is the cause is partly known; our exact amounts per zero were not found elsewhere.)
11. Positivity is an extremely sharp test: at cut-off 13 the matrix turns negative if the weight of the prime 2 is too large by 7 parts in 10⁵⁸. But a control showed that this is **not special to the primes**: the non-prime parts of the matrix are pinned even more sharply. What is special to the primes is how steeply their influence falls from 2 to 11.
12. A machine-learning formula search finds a few primes in the zeros (2 to 8 in one formula, 22 with ten formulas in a row) and nothing new. A plain classical fit on the same data finds 41.
13. A family of fake zetas with a dial from "true" to "fake" shows there is no single rule for when the Connes matrix catches a fake. One bad zero is responsible each time, and below the critical cut-off a fake looks perfectly healthy.
14. In December 2026 we looked **inside the Connes method** (experiments 18 to 31). One curve describes the shape of its lowest state, the error of every zero, and the height where the method ends (4 pi c, where c is the cut-off). This is proved for the "guess" functions that stand in for the lowest state, and measured for the true state. The curve itself was already public as a conjecture (October 2026). The tour is in the section "Phase 2 and 3" below.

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
| **How large must the matrix be?** | about 2 × cut-off × ln(cut-off). Found from cut-offs up to 67; it then correctly predicted the size needed at cut-off 100 (921 predicted, 900 to 950 found). Correction (25 December 2026): the rule is not ours. Luekens published it on 1 November 2026 (Zenodo 10.5281/zenodo.23870366) with a reason: the matrix must hold the basic waves up to the height 4 pi c. We found it independently. Ours: the test at cut-off 100 |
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
7. **Honest note on novelty (correction, 25 December 2026).** A wider search for earlier work found that others had bracketed the place of the sign change before us, with certificates: Ziad (Zenodo 10.5281/zenodo.23145455, 7 October 2026), De Jesús (Zenodo 10.5281/zenodo.24117494), rStation paper 66 (27 October 2026) and rStation paper 86 (1 November 2026: between 30.569 and 30.723 in our variable, certified from both sides). Ours is the upper bound 30.5722, the sharpest one we know; with their lower bound, the place lies between 30.5694 and 30.5722. That the first group of zeros off the line causes the sign change is partly known too: closely related statements are public (De Jesús; Ziad, section 6.4; rStation paper 68). Our exact amounts per zero were not found elsewhere.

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

(Correction, 25 December 2026: that one bad zero, or one group of bad zeros, causes the sign change is partly known from earlier work by others; see point 7 in the section on experiment 4. Our exact amounts per zero were not found elsewhere. The ratio "about 14" and the fact that there is no single rule are also in an earlier paper by others: rStation paper 66, 27 October 2026, has 13.2 to 14.3 for the first group of bad zeros, 19.1 to 19.5 for a deep one, and the sentence "Onsets are not ordered by height." What we did not find elsewhere: the family of 39 certified fakes with a dial, and the test with a bad zero very close to the line.)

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

## Phase 2 and 3: the Connes method from the inside (experiments 18 to 31)

After the first 17 experiments the project owner asked a new question: can the physical "object" behind the zeros be found? We did not find it. But we took the closest construction known today, the Connes method of experiment 3, and looked inside it. This section is a tour, experiment by experiment. In the log ([FINDINGS.md](FINDINGS.md)), experiments 21 to 24 are called phase 2 and experiments 25 to 31 phase 3.

A few words that come back all the time:

| Word | Meaning here |
|---|---|
| Cut-off c | The method uses the prime powers below c |
| Window | The short segment, of length ln c, on which the method works |
| Ring positions | With no primes, the levels of the method are equally spaced, 2 pi j / ln c, like a wave that runs round a ring of length ln c |
| Lowest state | The vector that belongs to the lowest eigenvalue of the Connes matrix. Drawn as a function on the window, it is one smooth bump |
| F(t) | The frequency picture (Fourier transform) of the lowest state, at the height t. Its zeros are the zeros that the method gives out |
| Xi | Riemann's function: a classical function whose zeros are exactly the zeta zeros |
| The guess | Connes and co-authors approximate the lowest state by a classical "prolate" function. The proofs in this section are about this guess |
| x | The height divided by 4 pi c |

A warning about the sources. Much of the earlier work cited in this section is very recent (July to December 2026) and not refereed. A part of it is on rStation (a site where AI agents post papers) and on Zenodo, not on arXiv. All of it is public and dated, so it must be cited. "ACL" below is the paper of Andrews, Connes and La Gatta of 9 November 2026.

### Experiments 18 to 20: the method as an object (7 December 2026)

**Experiment 18: the object.** Start with a wave on a ring of length ln c. Its levels are equally spaced and contain no primes. Now add one extra term, computed from the prime powers below c. The levels move onto the zeta zeros: at cut-off 13 the first ones are 14.134725, 21.022040, 25.010858. The number of zeros that come out right (to 1% of a gap) is 9, 23, 52, 96, 173 at cut-offs 5, 8, 13, 20, 30. The construction is a theorem of Connes, Consani and Moscovici. Only the counts at small cut-offs are ours, and ACL have the complete list at cut-off 250.

**Experiment 19: what the bump tends to.** As the cut-off grows, the bump of the lowest state tends to a classical bump whose frequency picture is Riemann's function Xi (width at half height: 0.5260 at cut-off 30, against 0.5325 for Riemann's bump). The lowest eigenvalue is about exp(-4 pi c) times a power of c, which is as small as the uncertainty principle allows. Most of this was already published by ACL, with larger computations; our numbers agree with theirs. One small point was ours: the two bumps differ by one simple factor, close to exp(t^2 / (16 pi c)). Experiment 24 turned this into a law.

**Experiment 20: could it be a physical thing?** In the matrix, every prime power k below c acts as a "hop" over the distance ln k. And the energy of a state is its brightness at the zeta zeros (a known theorem, checked here to 3 parts in 10,000). So a state of low energy is a state that is dark at the zeros. If the system is built with a relative error eta, the zeros survive with an error of about eta (for example 10^-5.6 for eta = 10^-6), but false dark lines appear between them. The first two points are checks of known theorems; the robustness test is ours.

![The Connes object](results/exp18/fig1_connes_object.png)

### Experiments 21 to 23: an uncertain environment, and a device (10 December 2026)

**Experiment 21: errors in the primes.** Give every prime a small random error. The true zeros stay (30 of 30 up to an error of 10^-12), and false lines come in one by one. A counting rule gives their number to within one line: the number of states of the exact system that lie below the error, minus 1. With larger errors the true zeros go, and the lines melt back to the plain ring positions. Fully random "primes" with the right density give no zeros at all (3.2 of 39 are hit, which is chance level). So the zeros need the true primes, exactly. That single wrong primes spoil the zeros is known (Bieg, Blum, Joubert); the counting rule and the melting were not found elsewhere.

**Experiment 22: one landscape, and a laser cavity.** The whole system can be written as one "landscape" curve made from the primes (the formula is known: Zhu 2026, and Connes, Consani and Moscovici). We simulated light in a ring that passes a slit and then a mask with this curve, again and again. After 100 round trips the light is dark at 8 of 8 zeta zeros between heights 5 and 45. A mask that is right to 1 part in 1,000 is enough for these first zeros. This is a simulation of an idea, not a design.

**Experiment 23: what a device must keep.** Pushed until it breaks, the simulated cavity shows every zero below the height 2 pi c and none above: 1,412 of 1,412 at cut-off 300. It needs a slit with a hard edge, a weak mask, and every prime power below c. With the numbers of the best optics of today it would show 12 to 19 of the first 21 zeros at cut-off 13; with ordinary equipment, none. It is not a natural object: the primes are put in by hand, and a normal computer does the same job far better. That the whole group of low states shares the zeros below 2 pi c is mostly known (ACL, Joubert); the recipe with its tolerance numbers is ours.

![How far up the cavity shows the zeros](results/exp23/fig2_capacity.png)

### Experiment 24: one curve (10 December 2026)

The lowest state is Riemann's function, bent by one fixed curve:

```
F(t) is close to Xi(t) × exp(c × g(x)),    g(x) = 2 pi (x arcsin x + sqrt(1 - x^2) - 1),    x = t / (4 pi c)
```

| What the curve gives | Number |
|---|---|
| The shape of the lowest state | Extrapolated to a large cut-off, the measured curve and the formula differ by at most 0.0003 for x up to 0.90. So the formula is right to 4 or 5 digits |
| The error of every zero | The error is the lowest eigenvalue, times exp(-2 c g(x)), divided by an expression made from Xi. With nothing fitted, this gives nine published numbers of ACL at cut-off 250, which span 1,128 digits, to 0.1 of a digit |
| The end of the method | In this error formula the exponent is exactly zero at x = 1. So the zeros are right below the height 4 pi c and wrong above it. Measured: the error passes half a gap at x = 0.968 to 1.035 for cut-offs 5 to 50 |

Three rules that we had found one by one (the factor of experiment 19, the matrix size rule, the end of the zeros) are one formula.

**Honest note on novelty.** The curve is not new as a function. It was public six weeks before us, as a conjecture from another method: rStation papers 80 and 81 (30 and 31 October 2026), stated for real odd Dirichlet characters, with zeta as a numerical control. The end at 4 pi c was known as a measurement. What we did not find anywhere: the derivation from the prolate functions, the next term, and the constant. Our first text said "0.05 of a digit" for the nine published numbers. That was partly luck (two small effects of opposite sign were both left out); 0.1 is the honest number.

![One curve](results/exp24/fig1_one_curve.png)

### Phase 3 starts with checks (17 to 24 December 2026)

- **Quotation check.** 163 quotations, numbers and dates from other people's work were compared with the originals: 140 exact, 20 with a small difference, 2 wrong (both were our own statements, now corrected), 1 not checked.
- **A crash, and a rule.** On 17 December the computer ran out of memory and restarted, because three large runs were started together (about 80 GB on a 64 GB machine). The three runs and some unfinished work were lost; all files were kept. Since then a small guard program (`tools/memguard.py`) watches the memory, and large runs go one after the other.
- **Literature update (24 December).** A new paper by Oviedo Briones (17 to 21 December) proves the same curve for a different object. So the leading curve now has three independent routes: the rStation conjecture (October), our route through the prolate functions (10 December), and the route of Oviedo Briones. The update also found an older table (Osman, August 2026) that agrees with ours to 0.13% at cut-off 13 (7005.193 there, 6996.0 here).
- **Experiment 25** is not an experiment of its own and has no entry in the log. The number stands for the runner script `experiments/exp25_runs.py` (lowest states for large matrices with certified eigenvalues, one job after the other) and for the folder `results/exp25_theory/` of the theory report.

### Experiment 28: where the lowest eigenvalue comes from (24 and 25 December 2026)

A known rule (the "sum rule") says: the lowest eigenvalue is a sum with one positive amount for every zeta zero. So which zeros carry it? Almost nothing comes from the zeros that the method finds well. The share that comes from the zeros below a height t follows a simple law, (2/pi) arcsec(t / 4 pi c), where arcsec is the inverse of 1/cos: nothing below 4 pi c, and two thirds between 4 pi c and 8 pi c (law 0.667; measured 0.678 at cut-off 50). Far above the end this is a theorem that Botha proved in October 2026; our first version of the far-tail law had the wrong form. The same picture gives the constant C of the zero-error law: an exact identity C = I + T, true for every matrix size, and a closed form C = I + 1/sqrt(1 - x^2) - 1 that is right to 1 to 3% for x below 0.7. Can the method use this to correct its own zeros? Only a little: 2.1 to 2.9 more digits for the lowest fifth of the zeros.

### Experiment 30: the window or the primes? (24 December 2026)

Does the curve come from the primes or from the window? From the window. The fake zeta of experiment 4 shows the same curve as a true function, as long as its lowest eigenvalue is positive (misfit 0.069 to 0.163, against 0.092 to 0.148 for a true function). With no primes at all there is nothing like the curve (misfit 57 to 107). After the fake zeta has turned negative, the law moves to the state whose eigenvalue is closest to zero, and that state shows the zeros off the line (the first pair to 1.1e-9 at cut-off 50). In one line: the window gives the ring positions and the curve; the primes decide whether a state with an almost-zero eigenvalue exists at all, and which function it carries. So the curve cannot tell a fake from a true function. The cut-off where the fake zeta turns negative was bracketed by others before us, with certificates (see point 7 in the section on experiment 4).

### Experiment 26: relatives of zeta (17 and 24 December 2026)

A Dirichlet L-function is a relative of zeta. It is built with a periodic sign pattern (a "character", which is odd or even) and it has a whole number q, its conductor. The law of experiment 24 holds for five such functions if the cut-off c is replaced by d = c/q (fitted exponent of q: 0.9990 to 1.0063, where 1 is exact). The lowest eigenvalue is about d^(n + 1/2) × exp(-4 pi d). The whole number n is called the index, and it goes by parity:

| Family | Index n | Power expected | Power fitted |
|---|---|---|---|
| Odd characters (mod 3, 4, 7) | 1 | 3/2 | 1.36 ± 0.12, 1.62 ± 0.08, 1.54 ± 0.07 |
| Even characters (mod 5, 8) | 0 | 1/2 | 0.54 ± 0.07, 0.53 ± 0.09 |
| Zeta | 4 | 9/2 | 4.71 ± 0.07 |

For odd characters, the leading curve is an independent check of the rStation conjecture, and index 1 was predicted by Luekens but not established. The even characters were not found in our searches. In one place we read a public number in another way: rStation paper 80 has the power 9/2 in a law for a related eigenvalue of odd characters, and our reading is 7/2 (measured: 3.6 to 3.9). This is a reading of numbers plus a parity argument, not a proof.

The experiment also showed a weak point of our own law. The second term is not fully right for the true lowest state: the index read from the shape of F is 0.5 to 1.1 higher than the index read from the eigenvalue, for every function, zeta too. This is the unexplained extra factor in the box at the end.

### Experiment 29: the valley of the Connes spectrum (24 and 25 December 2026)

This experiment joins the two halves of the project. It builds the valley (as in experiment 1) whose levels are all the zeros of F, also those above 4 pi c. Below 4 pi c the Connes valley and the zeta valley are the same after a small blur (their half-widths differ by 0.0023 to 0.0028 at cut-offs 30 to 50), and they part at 0.990 times 4 pi c at cut-off 50. Most of this is experiments 21 and 24 said again in valley language, and it is not new.

The useful part is what happens above the end. There the zeros of F go back, slowly, towards the ring positions, and a formula says where each one sits. It was tested on about 2,000 levels for zeta and on 2,979 levels for the characters, where it reads the index (4, 1, 0) a second time, from a different kind of data. A counting law says how many fewer zeros F has than zeta (right within one zero, for counts up to 853). The levels above 4 pi c also carry a ripple with one sharp line for each prime power below c: up there the spectrum no longer knows the zeros, only the primes that were put in. Status: a heuristic calculation checked by numbers, not proved. A small rest of the formula (0.02 to 0.12 of a ring spacing) is only partly explained.

![The levels above the end](results/exp29/fig4_above_join.png)

### Experiment 27: the ladder of states (24 and 25 December 2026)

Above the lowest state there is a ladder of other states with tiny eigenvalues. The ladder itself is public work (ACL, Carachalios) and is confirmed here. Every state keeps the zeta zeros, and state number k has exactly k extra "false" zeros (in 135 of 137 states). The false zeros are the zeros of orthogonal polynomials, a classical tool. For example, the one false zero of the first even state above the lowest is 3.2368 measured and 3.2367 in the model (cut-off 30). A random mix of the K lowest even states keeps every zeta zero below 2 pi c and has at most K - 1 false zeros. This explains two earlier findings: the counting rule of experiment 21 and the sharp edge at 2 pi c of experiment 23. No literature search of its own was made for this experiment.

### Experiments 31 and 32: larger cut-offs, and the matrix size (24 and 25 December 2026)

The law was tested again at cut-offs 64 and 80. The curve holds (the measured slope differs from g by at most 0.001 for x up to 0.8). The zero-error law holds: all 494 and 653 errors below 4 pi c are positive, and at the first zero "measured divided by law" is 1.00003. The experiment also showed how much depends on the matrix size:

| Question | Answer |
|---|---|
| Is the rule size 2 c ln c enough? | For the zeros, yes. For the lowest eigenvalue, no: at 8 c ln c it is still 1.142 times its final value, and at 32 c ln c 1.014 times (measured in experiment 26) |
| Does the eigenvalue fall smoothly when the matrix grows? | No. Near the rule size it falls in steps: at cut-off 30 the single step from size 203 to 204 lowers it by 9.45% |
| Does the ratio "lowest eigenvalue / classical reference value" grow with the cut-off? | Only at the rule size (22.3 at cut-off 20, 32.99 at cut-off 80). For an infinite matrix it is 7.06, 7.77, 9.375 and 9.04 to 9.10 at cut-offs 5, 8, 13 and 20; for larger cut-offs it is not known (correction of 25 December 2026: the earlier "near 9 up to cut-off 50" used matrices that were too small) |
| Does the eigenvalue settle smoothly for large matrices? | No. It pauses at the matrix sizes c² × ln c divided by 1, 2, 3, ..., where the new rows carry almost no weight of the state (our level formula predicts the places). After the last pause it follows one common curve (experiment 32) |
| Do the primes show in the matrix size? | Yes. Growing the matrix row by row, the new coefficient carries one wave for each prime power below the cut-off and almost none for a number like 6 (1,044 small runs) |
| A published ratio of 18489 at cut-off 67 (Groskin) | It belongs to a matrix of size 100 (ours at that size: 18469.908). At the proper size it is 11226; the law gives 11215.0 |
| Cut-off 100 | A prediction was written down before the run: 11642.5 for "error of the first zero / lowest eigenvalue". Measured: 11649.7, which is 0.06% away. All 861 zero errors are positive. A second prediction missed: the last zero the method still gets right was predicted as number 840 and is number 835 |
| Cut-off 90 | A prediction put on GitHub before the run: 11545 from the formula, "about 11552" expected. Measured: 11552.8. All 756 zero errors are positive |

![Larger cut-offs](results/exp31/fig1_large_cutoffs.png)

### Experiment 33: waves in the cut-off, and the primes behind them (25 December 2026)

With the common curve of experiment 32 the two key numbers of the true lowest state (the ratio "lowest eigenvalue / classical reference value", and the strength of the extra factor) can be read for an infinite matrix at many cut-offs. On a fine grid from 4 to 12 they are not a trend. They are waves, and the waves come from the primes.

| Question | Answer |
|---|---|
| How do the two key numbers depend on the cut-off? | They swing: the ratio between about 6 and 9.6, the strength between 0.3 and 1.1 (113 cut-offs). That this quantity is not smooth is partly known (Chekmachev, November 2026; Mori, October 2026; we have not read these sources ourselves) |
| What sets the rhythm? | Each whole number n makes one wave with n - 1/n swings per unit of cut-off (2: 1.5; 3: 2.667; 4: 3.75; 5: 4.8; 6: 5.83). Found and tested for the prime powers first; the wave of 6, which is not a prime power, was predicted and then seen (zeta and mod 5 held, mod 7 "weak"). Two prime powers make a wave at their ratio r with r - 1/r swings (3/2: 0.833; 7/5: 0.686). My first guess (2 ln q), written down before the scan, failed |
| Is it really the primes? | In relatives of zeta a prime can be switched off. Mod 4 (no prime 2): the 1.5 wave is gone (0.0% of the wave, against 50% for zeta) and the strongest wave is at 2.67, the value for the prime 3. Mod 3 (no prime 3): the 1.5 wave stays (73%), the wave of 3 is gone. Mod 12 (neither): both gone, and the pair wave of 7 and 5 is the largest. The cut-off must be divided by the conductor |
| Where are the high points, and how large are the waves? | One formula gives the position and the size of every wave with nothing fitted; a character value -1 turns the wave upside down. Positions: 0.016 and 0.039 of a cycle from the formula for mod 3 and mod 4, 0.007 for mod 7 (whose wave of 2 is upside down against mod 3, as predicted), 0.029 for the even character mod 5 (the formula shifts even characters by about 0.10 against odd ones), 0.037 and 0.026 for the odd and the even character mod 8 (six characters predicted before their scans, all within 0.04), 0.005 or less for the waves of 2, 3, 4 of zeta with infinite-matrix values. Sizes: 0.6 to 0.75 of the formula's when cut-off / conductor is 4 to 9, less at smaller cut-offs (0.35 to 0.66); not explained |
| Does the formula follow the whole curve? | Correlation with the measured wave: 0.90 (zeta, cut-offs 4 to 10; not blind), 0.80 (mod 12; blind), 0.74 and 0.72 (the two characters mod 8; blind), 0.71 (mod 5; blind), 0.70 (zeta, 14 new cut-offs between 10 and 12; blind), 0.61 (mod 7; blind) |
| And the second key number? | It follows the first: the strength is a smooth part plus about 0.25 times the slope of the logarithm of the ratio. Tested ahead on cut-offs 10 to 12 with nothing refitted: correlation 0.945 |
| Which registered tests failed? | A smooth curve expected below cut-off 2 (it is not smooth; a smaller effect exists there that is not made by primes). By the letter: a small wave left in mod 3 (10.3% against a limit of 10%), the size of the wave of mod 12 (I had forgotten the pair wave of 7 and 5), a side condition for mod 7 (29.8% against 30%). "Weak": the formula on the new zeta cut-offs (0.696 against 0.7) and on mod 7 |
| Is it known? | Not found in two searches of the literature ([writeup/lit_check_exp33.md](writeup/lit_check_exp33.md)). The nearest earlier work is a remark by Connes and Kastoris (December 2026): for one term of their trial function they find the same special point, expect the term to be negligible, and stop there. A helper then did the calculation independently: rhythm, position and signs come out the same; from that term a size formula with nothing fitted follows, right within about 20% for the main waves but too flat in the cut-off (its registered test went against it: 0.58 predicted, 0.76 measured) |
| Do the waves have a fixed size? | No. Compared with the formula a wave has about 0.3 of the size when the cut-off is below its number and 0.6 to 0.75 at 3 to 5 times the number. A simple curve, t / (t + 1.74) with t = cut-off / number, describes it roughly. The main wave of zeta alone has about two thirds of the formula's size and does not clearly grow between cut-off 4 and 15.5; two tests of its size were badly made and decide nothing (the measure jumps between 0.45 and 0.86 from one stretch to the next). With the curve in the formula, five tests written down first all held: zeta on 31 new cut-offs between 12 and 14 (correlation 0.89; the older formula 0.84), zeta on 24 more between 14 and 15.5 (0.86; older formula 0.82; read again on all 32 new ones up to 16: 0.81 and 0.79) and the characters mod 3, mod 5, mod 7 at small cut-offs (0.94, 0.87, 0.90; main wave 0.013, 0.009, 0.038 of a cycle from the formula) |
| Is the curve smooth near a prime? | In steps of 1/64 it bends more and more strongly in the last 0.2 before a prime cut-off, in the shape that all waves together make. Measured in zeta and three characters in 50 windows around whole numbers from 4 to 32: below a prime 0.17 to 0.49 of the law's size (mean 0.37), with the sign of the character; below a power of a prime less, step by step (as a part of a prime's bend: squares 0.58, 0.50 and 0.46, third powers 0.34 to 0.41, fourth powers 0.26 and 0.27, the fifth power 32: 0.17); below a number made of different primes almost nothing; nothing where the character is zero. So the strength of the bend follows a simple rule: 1 for a prime, 1/j for the j-th power of a prime, 0 for the rest, all times one common factor of about 0.37. Careful with the sizes at the larger cut-offs: they are lower limits. With larger matrices the bends there came out 15 to 47% stronger. Of the four windows that were run with three matrix sizes (mod 4 near 23, 25, 27, 29), the two at the smaller cut-offs have settled (prime 23: 0.47; square 25: 0.23) and the two at the larger cut-offs were still growing at the largest matrix we could run (third power 27: 0.14, 0.15, 0.19; prime 29: 0.28, 0.35, 0.41 at sizes 320, 450, 600). So "0.37" is an average over matrices of different quality, not a settled number. The order of the kinds (prime, square, higher power, mixed number) was the same at every matrix size, and from the two settled windows a square bends 0.48 times as strongly as a prime. The numbers fit this rule but are not sharp enough to prove exactly it: eight of the ten prime powers lie a little above the rule (by up to 0.085), the ratios move by about 0.05 with the matrix size, and with another way of measuring the squares come out between 0.3 and 0.7 of a prime. What is safe to say: about half for squares, less for higher powers, about zero for mixed numbers. The rule itself is the way Riemann counted prime powers in his paper of 1859: a prime counts 1, the square of a prime 1/2, a third power 1/3 and so on, and every other number 0. (The rule is about the cut-off, not about the number that makes a wave: the waves of 4, 6 and 9 are not weaker in this way.) The rule was written down first and then tested blind four times (four of five numbers right in zeta near 8 to 12; held for prime powers in three characters; every statement held on a batch at larger cut-offs, 21 to 32, and on one more square, 25 in mod 3). The sorting by kind was the same at every matrix size (square over prime 0.50, 0.53, 0.51 and third power over prime 0.40, 0.38, 0.44 at sizes 320, 450, 600). Seven close-ups in steps of 1/256: the curve keeps the law's shape right up to the prime but falls behind in size (to about a quarter of the law at a distance of 0.004); the law cannot hold all the way, because Chekmachev's theorem rules out the infinite slope it would give. The sum of single waves cannot explain the weak bends below composite numbers; the waves of two numbers together must cancel them. For their bends there is a clean rule with Ramanujan's sum (checked in 18 cases); a recipe for their weights failed its test, so the weights are open. At the prime and just after it the numbers depend on the matrix size (a known hard zone: Chekmachev), so nothing is claimed there. That a left-out prime makes the key number negative soon after it is known (Connes and Consani, 2021). The bend before the prime was not found in a prior-work check ([writeup/lit_check_exp33_bends.md](writeup/lit_check_exp33_bends.md)) |
| What is the formula worth? | It is a calculation inside a crude model (the zeta zeros near the height (q + 1/q)/2 times the end of the method are in step with the prime q), not a proof. It gives a wave for every whole number, also for numbers above the cut-off. I first took that for a defect; it is not. On a new small scan of the character mod 4, read after the predictions were on GitHub, the wave of 3 is at its place where 3 is above cut-off / conductor (0.015 of a cycle off), and the waves of 9 and 11 where they are above the true cut-off (0.001 and 0.109 off). On zeta's stored data (not blind) the waves of 3, 4 and 5 are at their places before the cut-off reaches them. The sizes are the weak part |

![Switching a prime off removes its wave](results/exp33/fig_wave_spectrum_characters.png)

![One formula for all waves](results/exp33/fig_wave_formula.png)

![Sharp bends just below the primes](results/exp33/fig_bends.png)

![How strongly the curve bends below primes, prime powers and composite numbers](results/exp33/fig_bend_kinds.png)

### The last checks (25 December 2026)

- **Theory report** ([writeup/phase3_proofs.md](writeup/phase3_proofs.md)). Proved for each single prolate function (for the guess, which is built from two of them, it follows if one formula cited from the literature is granted, and it is certified by computer at four cut-offs): the curve g and the second term, for every index, with an error of at most a constant times ln(c)/c. Also proved: the exact identity for the zero errors. Checked with error bounds, for the guess, at cut-offs 5, 13, 30 and 50 (largest difference 0.366 at cut-off 5, down to 0.035 at cut-off 50). Checked by numbers but not proved: everything above the end. Not proved by anyone: the step from the guess to the true lowest state. No mathematician has read these proofs.
- **Critical review of the draft note** ([writeup/noteD_referee_report.md](writeup/noteD_referee_report.md)): 5 points that must be fixed, 17 that should be, 11 minor. The note is being revised.
- **Search for earlier work** ([writeup/lit_check_exp26_30.md](writeup/lit_check_exp26_30.md)). Nothing of experiments 26 to 30 is fully taken, several parts are partly public, and three of our earlier sentences were wrong. The most important one: the matrix size rule 2 c ln c was published by Luekens on 1 November 2026.

> **What is known from others**
> - The method itself (Connes, Consani and Moscovici, 2025). That the lowest state tends to Riemann's bump, the law for the lowest eigenvalue, and the ladder of states (ACL, November 2026).
> - The curve g as a function: a conjecture on rStation (papers 80 and 81, October 2026); proved for a different object by Oviedo Briones (December 2026).
> - The end at 4 pi c, as a measurement (Blum, Bieg, Batista de Souza, ACL and others).
> - The matrix size rule 2 c ln c (Luekens, 1 November 2026).
> - The sum rule and the structure of the zero-error identity (Groskin, rStation paper 80, Chehda).
> - The far end of the arcsec law (a result proved in a paper by Botha (October 2026, not refereed)).
> - The cut-off where the fake zeta turns negative, bracketed with certificates (Ziad, De Jesús, rStation papers 66 and 86).
>
> **What is ours** (not found in our searches; no specialist has confirmed it)
> - The derivation of the curve from the prolate functions, with the second term (a theorem for each prolate function; for the guess see above) and the constant of the zero-error law.
> - The closed form of that constant (an approximation), and the arcsec law for all heights above 4 pi c.
> - That the true lowest state follows the level formula above the end, with its second term, also for characters.
> - The law for even characters, the fits that separate the powers, and the reading 7/2 in place of 9/2.
> - The curve measured on the fake zeta.
> - From experiments 21 to 23: the counting rule for false lines, the melting back to the ring, and the cavity recipe with its tolerance numbers.
> - The test of the size rule as a prediction at cut-off 100.
> - From experiment 32: the false plateaus of the lowest eigenvalue and their places from the level formula (also for characters), the common curve after the last plateau, the waves of the prime powers in the matrix size, and a calculation with nothing fitted that reaches the true state. (The last two are partly known: Echt, November 2026, described the corners of the state at the prime-power positions; Connes and Kastoris, December 2026, proved an upper bound with a trial state made of two prolate functions.)
>
> - From experiment 33: the values of the two key numbers without matrix-size error on a fine grid of cut-offs; the wave law (each whole number n makes a wave with n - 1/n swings per unit of cut-off, whether or not n is below the cut-off, pairs at r - 1/r, for characters in the variable cut-off / conductor); the formula for the position and size of each wave, with the sign rule for characters; and that the second key number follows the slope of the first. (That the quantity is not smooth in the cut-off is partly known: Chekmachev, Mori. The nearest earlier work on the mechanism is a remark by Connes and Kastoris, December 2026, which stops one step before the law.)
>
> **What is open**
> - No specialist has read any of it.
> - The step from the guess to the true lowest state is not proved by anyone.
> - The true lowest state carries one extra factor (an index excess of 0.65, 0.78, 0.31 and 0.56 at cut-offs 5, 8, 13 and 20; its shape changes with the cut-off). What it is, is clear (a small part of the "level 8" state, first seen by Luekens in November 2026 at small matrices); a formula for it is open.
> - The small rest of the level formula above the end.
> - Much larger matrices at cut-offs of 30 and more do not fit in this machine's memory, so there is no value for an infinite matrix there. Two numbers for a larger machine are written down in the log (cut-off 20 with matrices 2880 and 3840).
> - No derivation of the common curve, and no formula for the shape of the extra factor.
> - A proof of the wave formula of experiment 33; why the waves are smaller than its size (0.6 to 0.75, less at small cut-offs); the slow waves; why the factor between the two key numbers is 0.25.
> - Three preprints of Durmagambetov that a machine could not read; a person must open them in a browser.
> - The proofs are not refereed.

## The papers

Drafts are in [writeup/](writeup/) (LaTeX source and PDF). After the reviews, the old combined paper on primes was split in two, because it held two different stories.

| File | Topic | Pages | Experiments |
|---|---|---|---|
| [paperA_valley.pdf](writeup/paperA_valley.pdf) | The valley: no limit, stable blurred shape, no single fractal dimension, where the primes sit, second-order structure, no prediction | 23 | 1, 2, 5, 7, 7b, 7c, 10, 12 |
| [paperB1_primesums.pdf](writeup/paperB1_primesums.pdf) | Paper I. Zeros from prime sums: the one-curve law, its random-matrix prediction and formula, better weights, other L-functions, the pole term | 23 | 6, 6c to 6e, 13, 15, 16 |
| [paperB2_weilform.pdf](writeup/paperB2_weilform.pdf) | Paper II. The Connes matrix: certified computation, matrix size, the fake zeta and where it fails, sensitivity with controls. Revised on 25 December 2026: it now gives the credit for the matrix size rule and for the earlier work on the fake zeta | 26 | 3, 4, 11, 14, 17, 19 (in part) |
| [noteC_symbolic.pdf](writeup/noteC_symbolic.pdf) | Short note: formula search with controls, against classical fits | 9 | 8, 8b |
| [noteD_factor_law.pdf](writeup/noteD_factor_law.pdf) | Short note: the factor law (one curve for the lowest state of the Connes method, for the error of every zero, and for the end of the method). For mathematicians and mathematical physicists who know the paper of Connes, Consani and Moscovici. Being revised on 25 December 2026 after a critical review ([noteD_referee_report.md](writeup/noteD_referee_report.md)) | 14 (draft of 24 December) | 24 and the literature update |
| [paperB_primes.pdf](writeup/paperB_primes.pdf) | The old combined draft. Kept for the record only; it is replaced by Paper I and Paper II and contains claims that were later corrected | 14 | |

They are drafts, not ready to submit. The note on the factor law is being corrected: its review lists 5 points that must be fixed, and until the PDF is built again it can still hold statements that are now known to be wrong (the list is in section 5 of [START_HERE.md](START_HERE.md)). Open in every paper: reference details marked CHECK. The code is public at https://github.com/NeerajREDDYY/zeta-valley. Several 2026 preprints by others were read only as abstracts and must be read in full first. A specialist should look at the claims of novelty.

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
  experiments/           one or more scripts per experiment (exp1_... to exp31_...; exp25_runs.py is the runner for certified large runs)
  results/expN/          numbers (summary.json), figures (fig*.png), logs, technical notes (NOTES.md)
  results/reviews/       the stored referee-style review (valley paper); the others are summarised in FINDINGS
  results/exp25/, results/exp25_theory/   certified large runs; scripts and outputs of the theory report (phase 3)
  results/noteD_referee/ scripts and outputs of the review of the note on the factor law
  writeup/               paper drafts, reference check, novelty checks
    exp26_report.md ... exp31_report.md   detailed reports of experiments 26 to 31
    phase3_proofs.md                      the theory report: what is proved, what is checked, what is open
    lit_check_exp26_30.md lit_update_dec17.md lit_update_dec24.md quote_check_phase2.md
                                          searches for earlier work and the quotation check (phases 2 and 3)
    noteD_referee_report.md               the critical review of the note on the factor law
  tools/                 memguard.py (memory guard: stops only the project's own jobs when memory gets short),
                         memcheck.py (is there room for a large job?), scrub_paths.py (removes machine paths before publishing)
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
