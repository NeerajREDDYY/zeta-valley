# What we found on 24 and 25 December 2026

This page is the short, plain summary of the last long work session. The full details, with every number, are in [FINDINGS.md](FINDINGS.md). The guide for new readers is [START_HERE.md](START_HERE.md).

Words used here:

- **The method** is the method of Connes, Consani and Moscovici. It builds a matrix from the primes below a number c (the **cut-off**) and gets the zeros of the Riemann zeta function from the matrix.
- **The lowest state** is the special vector of that matrix that carries the zeros.
- **The guess** is a classical function (a "prolate function") that Connes and his co-authors use as an approximation of the lowest state.
- **The end of the method** is the height 4 × pi × c. Below it the method gives zeta zeros. Above it, it does not.

Every finding has a label: **known** (others published it first), **partly known**, **ours** (we did not find it in searches of arXiv, Zenodo, rStation and GitHub; this is not a guarantee), or **open** (nobody knows).

---

## 1. The main result in short

One fixed curve describes the lowest state of the method, the error of every zero, and the height where the method ends. This curve was already public as a conjecture (October 2026, by an AI agent on rStation). Our part is: a proof for each prolate function (the building blocks of the guess), careful measurements on the true lowest state up to cut-off 100, the formulas around it, and an honest list of what is still not explained.

New in the last night (points 14 to 20 below): we now understand how the answer depends on the size of the matrix. The lowest eigenvalue does not settle smoothly. It pauses at certain matrix sizes, and our own formula says where. After the last pause it follows one common curve. With this we could correct four of our earlier numbers, and a calculation that uses no matrix at all was confirmed by a run whose result was predicted before it started.

The newest finding (points 19 and 20): the two key numbers of the true state are waves in the cut-off, and the main wave has exactly the rhythm that a short calculation gives for the prime 2 (1.5 swings per unit of cut-off). This was predicted first and tested after.

## 2. What was found, point by point

| # | Finding | In plain words | How sure | Whose |
|---|---|---|---|---|
| 1 | The law holds at larger sizes | At cut-offs 64 and 80 the error of the first zero matches the formula to 3 parts in 100,000. All 1,147 zero errors have the predicted sign. | Measured, checked twice with separate programs | The law's main curve: known. The test and the corrected constant: ours |
| 2 | A proof, but not yet for the true state | For every single prolate function the law with its second term is now a theorem, for every index (so also for the relatives of zeta). The guess is built from two prolate functions; for it the law follows if one formula cited from the literature is granted, and it is certified by computer at four cut-offs. | Proof written and checked by a second referee who found no error; not read by a mathematician | Ours |
| 3 | The true lowest state has a small extra factor | The true state is not exactly the guess. It differs by one small factor that does not shrink at larger cut-offs. | Measured in two ways. Its shape changes with the cut-off; only its start is the same everywhere (see point 14) | Partly known: Luekens (1 November) saw the same thing at small matrices. Its value for large matrices and its meaning for the law: ours |
| 4 | What the extra factor is | It is a small part of the "level 8" state mixed into the guess. A direct calculation with nothing adjusted gets it right to within 6 to 25%. There is no formula for it yet. | Mechanism checked by numbers; no formula | Mechanism: ours. Formula: open |
| 5 | The constant of the zero-error law | The error of each zero is the lowest eigenvalue times a known expression times a constant. For the constant there is an exact identity and a simple approximate formula, good to 1 to 3% in the lower two thirds of the range. | Identity proved; formula measured | Identity: known in structure (rStation 80, Chehda). The simple formula: ours |
| 6 | Above the end: where the levels go | Above the end the levels move back to the equally spaced "ring" positions. A formula gives each position, and a counting law says how many fewer zeros there are than zeta has (right within 1.5 zeros for counts up to 853). | Formula derived by a heuristic argument, tested on about 2,000 levels of zeta and 2,978 levels of five relatives | The rate of the count: known (Oviedo Briones, December). The formula on the true state, its second term, the test on relatives: ours |
| 7 | Where the lowest eigenvalue comes from | Almost nothing of it comes from the zeros the method finds. Two thirds come from the zeros between one and two times the end. One simple law ("arcsec law") gives the share below any height. | Measured to about 0.015 | The far end is proved in a paper by Botha (31 October, not refereed). The law for all heights: ours |
| 8 | Side waves only at prime powers | Above the end the lowest state has a main wave and small side waves. In the true state only the prime powers have a side wave, with a size given by a simple formula (right to 0 to 10% for the primes). | Measured at cut-offs 5 to 20 | This is the other face of Botha's "kink law"; the measurement on true states is ours |
| 9 | Relatives of zeta (Dirichlet characters) | The same law holds if the cut-off is divided by the conductor. A whole number in the law (the "index") is 1 for odd characters, 0 for even ones, 4 for zeta. | Measured on five characters | Odd characters: partly known (Luekens predicted index 1). Even characters: ours. Our reading 7/2 where rStation paper 80 has 9/2: ours, and for one of three characters the numbers alone do not decide |
| 10 | The curve belongs to the window, not to the primes | The fake zeta (zeros off the line) shows the same curve as a true function as long as its key number is positive. So the curve cannot tell a fake from a true function; only positivity can. | Measured | The place where the fake turns negative: known, with a certified bracket by others. Our upper bound 30.5722 is the sharpest we know. The curve measured on the fake: ours |
| 11 | The ladder of states | Above the lowest state there is a ladder of other states. State number k keeps the zeta zeros and has exactly k "false" zeros (135 of 137 states). The false zeros are where a classical tool (orthogonal polynomials) puts them. Random mixes of the low states keep every zeta zero below half the end. | Measured | The ladder of eigenvalues: known (ACL, Carachalios). The false zeros and the mixes: ours |
| 12 | Matrix-size effects | The rule "matrix size about 2 × c × ln c" is enough for the zeros but not for the lowest eigenvalue. Near that size the eigenvalue falls in steps (one single extra row lowered it by 9.45% at cut-off 30). Far above that size it still moves, with pauses (points 16 and 17). Values for an infinite matrix are now known for cut-offs 5, 8, 13 and 20 only. Our earlier sentence "the ratio stays near 9 from cut-off 13 to 50" is withdrawn for cut-offs 30 to 50: no stored run there is near its limit. | Measured | The size rule: known (Luekens, 1 November). That the eigenvalue settles slowly: known (Andrews, Connes and La Gatta; Luekens). The steps: ours |
| 13 | Cut-offs 100 and 90: two predictions that held, one that missed | Before the run we wrote down what the formula says for the error of the first zero divided by the lowest eigenvalue: 11642.5. The run gave 11649.7, which is 0.06% away. All 861 zero errors have the predicted sign. A second prediction missed: the last zero the method still gets right was predicted as number 840 and is number 835 (the short formula for it is 4 to 6 zeros too high at all four large cut-offs). Then we did the same at cut-off 90: "about 11552" was put on GitHub before the run, and the run gave 11552.8. (The first run did not pass its own safety check because it had too few digits; the second one passed.) | Measured, checked with two separate programs | Ours |
| 14 | The extra factor has no fixed shape | The small extra factor of point 3 changes its shape with the cut-off, and not in one direction. Only its start is the same everywhere. One simple formula for it does not exist. | Measured on 40 stored states; a separate calculation gives the same numbers | Ours |
| 15 | A calculation with nothing fitted reaches the true state | Take the guess, add free side waves at the prime powers, and minimise. No matrix, nothing adjusted. At cut-offs 5 and 8 this gives the true state to about 1 part in 10,000 (key ratio 7.0578 against 7.0571). At cut-offs 13 and 20 it gave lower values than our largest matrices. New runs then showed that the calculation was right and the matrices were not yet settled. | Checked by numbers (done by a helper program, spot-checked); not a formula, not a proof | Partly known. Both ingredients are public: Connes and Kastoris (7 December) prove an upper bound with a trial state made of two prolate functions, and Echt (November) gets high accuracy in a matrix method by using the prime-power positions. The combination with nothing fitted, and its accuracy: ours |
| 16 | False plateaus, and why | When the matrix grows, the lowest eigenvalue stops falling for a while and then falls again. Someone who stops at such a pause reads a value that is 12 to 30% too high. The pauses sit at the matrix sizes c² × ln c divided by 1, 2, 3, ... Our level formula of point 6 predicts them: at these sizes the new rows of the matrix carry almost no weight of the state. Seen at cut-offs 5 to 30, and in four relatives of zeta and the fake zeta (there with the cut-off divided by the conductor). | Measured; the places agree with the formula within 0 to 7% when the matrix is large enough (14% for the fake zeta). No proof | That the eigenvalue settles unevenly after a fast start: known (Echt, November). The places, the reason, the relatives: ours as far as a check with 40 searches shows |
| 17 | One common curve after the last pause | After the last pause the eigenvalue settles along one curve, the same at cut-offs 5, 8 and 13 (to 1 to 3%). With it the values for an infinite matrix are: ratio 7.06, 7.77, 9.375, 9.04 to 9.10 and extra factor 0.653, 0.779, 0.310, 0.56 at cut-offs 5, 8, 13, 20. The calculation of point 15 gives the same (9.354 and 0.307; 9.04 to 9.13 and 0.56). A test written down before the run: at cut-off 20 with matrix 2400 the usual way of extrapolating said the eigenvalue would fall by 0.002; the calculation said 0.007 to 0.009; the run gave 0.0085. A second test (cut-off 13, matrix 2400): the curve said a fall of 0.0050 to 0.0052, the usual way said 0.0057, the run gave 0.0049. That is just outside my range (I had made it too narrow), but 22 times closer than the usual way. | Measured; one registered test passed, one missed its range narrowly. Two more registered tests (cut-offs 6 and 7, matrix 960) passed. A direct check with larger matrices showed that these limits can be too high by up to 4% of the tail that was left (at most 0.15% in the ratio). Outside check: at cut-off 4 our direct value and Echt's published value agree to 5 digits; at cut-offs 6.25 and 9 ours lie slightly below his upper values, as they should | Ours as far as the same check shows |
| 18 | The primes show in the matrix size | Grow the matrix one row at a time and look at the new coefficient. It carries one wave for each prime power below the cut-off (2, 3, 4, 5, 7, ...), with a strength close to ln p divided by the square root of the prime power. A number like 6, which is not a prime power, gives almost no wave. | Measured on 1,044 small runs at cut-offs 5, 7, 8, 13; 20 prime powers seen, 4 controls all lower. The test was put on GitHub before the first look; the cleanest way to analyse it was added after | Partly known: it is the frequency side of the corners at the prime-power positions that Echt described in November (and of Botha's kink law). Seeing it in the matrix size, the measured strengths and the controls: ours |
| 19 | The two key numbers are waves in the cut-off | With point 17 we could, for the first time, get the two key numbers of the true state (the ratio "lowest eigenvalue / classical reference value", and the strength of the extra factor) at many cut-offs without the matrix-size error. They do not follow a trend. They swing up and down smoothly as the cut-off grows: the ratio between about 6 and 9, the strength between 0.3 and 1.1. My first guess for the cause (the primes, with frequency 2 ln q) was written down before the scan was read, and it FAILED. | Measured at 97 cut-offs between 4 and 10 (about 250 small runs) | Partly known: Chekmachev (November 2026) and Mori (October 2026) had seen that this ratio is not smooth in the cut-off, without an explanation. Ours: the values without matrix-size error on a fine grid, the two rhythms, and the second number that swings a quarter cycle apart |
| 20 | The rhythm of the waves comes from the primes, one rhythm for each prime | The main wave makes 1.5 swings per unit of cut-off, the second about 0.8. A short calculation gives a law: a prime power q makes a wave with q - 1/q swings per unit of cut-off (for 2: exactly 1.5; for 3: 2.667; for 4: 3.75; for 5: 4.8), and two primes together make a wave at their ratio (for 3/2: 0.833). Three tests were written down on GitHub before the data were read. (a) New scan of zeta up to cut-off 10: the main wave is at 1.503 to 1.506. HELD. (b) A relative of zeta in which the prime 2 is switched off (the character mod 4): the 1.5 wave is gone completely (0.0% of the wave, against about 50% for zeta), and the strongest wave sits at 2.67, exactly the law's value for the prime 3. HELD. (c) Very small cut-offs (below 2 the method contains no prime at all): I expected a smooth curve there and it is not smooth. FAILED; so a second, smaller effect exists that is not made by primes. Still open: the second wave of zeta sits at 0.78 to 0.79, a little below the law's 0.833. | Two registered tests passed, one failed (see the text). The derivation is a calculation inside a crude model, not a proof; that crude model itself, tested blind, came out only "weak". Two more tests are running | Ours as far as a prior-work check of 25 December shows: it searched for any explanation of these waves and found none (only an untested guess by Mori that the primes are involved) |

## 3. Corrections we had to make (honest list)

A prior-work check found earlier public work that our first searches had missed. Most of it is from October and November 2026.

- **The matrix size rule is not ours.** Luekens published it on 1 November 2026 with the same reason. We found it independently in December.
- **The far-tail law in experiment 28 had the wrong form.** The right form follows from a result proved in a paper by Botha (31 October 2026, not refereed).
- **The cut-off where the fake zeta turns negative** was bracketed with certificates by others before us (Ziad, De Jesús, rStation papers 66 and 86). Ours is the sharper upper bound.
- **"One group of zeros is guilty" and "no single rule for the family of fakes"** are partly known (rStation papers 66 and 68, Ziad, De Jesús).
- **The agreement with nine published numbers of Connes's group** is 0.1 of a digit, not 0.05. The earlier 0.05 was partly luck: two small effects cancelled.
- **The note was reviewed twice.** The first referee found three wrong statements in the first draft. The second referee found no error in the proofs, but found that the rewritten note still claimed too much in five places and that many numbers did not match the stored files exactly. All of this is being fixed; the note stays a draft.
- **Our "values for an infinite matrix" at cut-off 20 and above were wrong.** The matrices were not large enough (point 16). At cut-off 20 the ratio is 9.04 to 9.10, not 9.39, and the extra factor is 0.56, not 0.64. At cut-off 13 the extra factor is 0.31. For cut-off 30 and above no value can be given.
- **"Cut-off 13 is special" was wrong.** It is not special. Its last pause is simply far out (matrix size 406), so it needs larger matrices than we had assumed. Its low extra factor (0.31) is one low point of the wave of point 19; the same low value appears at cut-offs 4.5, 5.8, 6.4 and 7.
- **Several predictions that I wrote down before a run failed,** and are logged as failed: the last correct zero at cut-off 100 (840 predicted, 835 found); a power-law prediction at cut-off 30 with matrix 1920 (a narrow miss); one of my two readings for cut-off 20 with matrix 2400 (too high by a factor 2); the range for cut-off 13 with matrix 2400 (missed by a hair); a guess that the extra factor is small when the cut-off is a prime; and a guess about the cause of the waves in point 19. Others held: see points 13, 16, 17 and 18. Writing guesses down first is what makes it possible to say this.
- **The error ranges of the "infinite matrix" values were too narrow.** A direct check with larger matrices (25 December) showed the limits can be too high by up to 4% of the tail that was left. This is at most 0.15% in the ratio, so no finding changes, but the printed ranges were too small. At cut-off 13 the ratio is between 9.370 and 9.375; at cut-off 20 between 9.03 and 9.10.
- **My first explanation of the waves was too simple.** I first said the waves come from the first few zeta zeros above the end falling in and out of step with the method's own zeros. A direct look at the stored states showed that all groups of zeros carry the wave together, and a blind test of that simple model gave only a "weak" result. What survived is the frequency law of point 20, which was found inside that model.
- **Two labels "ours" were too strong.** A prior-work check on 25 December found a November note by Echt and a December paper by Connes and Kastoris. Points 15 and 18 are now labelled "partly known", and both works must be cited.
- **A caution I had planned to add to Paper II would have been wrong.** I checked it first: the fake zeta's matrices are far past its last pause. Nothing was added.
- **Three smaller guesses of mine were wrong** and are corrected in the log: a "rest" in the level formula is not a constant; the ratio in point 12 does not grow like ln c; a truncated matrix does not add an extra term to the identity in point 5.

Paper II, the start page, the README and the log are corrected for all of this.

Being second on some points is normal in a fast field. The checks found it before anything was sent out, which is what they are for.

## 4. What is still open

1. **No specialist has read any of it.** This is the most important point.
2. **The step from the guess to the true lowest state is not proved by anyone.**
3. **A formula for the extra factor** (point 4). The mechanism is clear; the number is not derived.
4. **The small rest in the level formula** far above the end (0.07 of a ring step; the edge law gives 0.04 to 0.06).
5. **No value for an infinite matrix at cut-off 30 and above.** It would need matrices of size 6,000 and more, or the calculation of point 15 carried further.
6. **No derivation of the common curve** of point 17, and no formula for the shape of the extra factor (point 14).
7. **A proof of the frequency law of the waves** (point 20), and why the second wave sits at 0.78 and not at 0.833. Any formula for the extra factor must produce these waves.
8. **Proofs are not refereed.**

## 5. What this says about the "object"

Earlier in the project we asked whether the method could be a real physical thing, for example a cavity with a mask made from the primes (experiments 20 to 23). The new results fit that picture and make it sharper. They do not find a physical object; they say what such an object would have to do.

- **The window is the cavity.** The curve of the law comes from the window alone (its length is ln c), not from the primes. With no primes at all there is still a window, but no such curve; with the primes, the lowest state is Riemann's own function bent by that one curve.
- **The primes come in as echoes.** Above the end the lowest state has side waves only at the prime powers, each with a strength given by the prime (ln p divided by the square root of the prime power, and by a slowly growing logarithm). In the cavity picture these are echoes with delays ln 2, ln 3, ln 4, ln 5, and so on. Whole numbers that are not prime powers give no echo.
- **There is a hard limit.** A device with cut-off c cannot show zeros above the height 4 × pi × c, and a mix of its low states shows them safely only up to half of that. More zeros need a larger cut-off, and the matrix (or the number of modes) must grow like 2 × c × ln c.
- **Accuracy is not the test.** A fake zeta with zeros off the line gives the same curve and the same accuracy until its key number turns negative. So a device would have to measure the sign of one very small number, not the positions of the zeros.

This is a description, not a discovery of a real object. It may still be the most useful thing for someone who wants to build an optical or electronic model.

## 6. Two pictures from the last night

| | |
|---|---|
| ![false plateau](results/exp32/fig_plateau_c8.png) | **The false plateau** (point 16). Cut-off 8: the eigenvalue pauses near matrix size 117 to 160 and falls steadily only later. The dashed lines are the places the formula gives. |
| ![prime waves](results/exp32/fig_prime_wave_c7.png) | **The primes in the matrix size** (point 18). Cut-off 7: peaks at 2, 3, 4 and 5; only a small bump at 6. |

## 7. Things only a person can do

- Open the three Durmagambetov preprints on Preprints.org in a browser. The site refuses automated reading, so we know only their abstracts.
- Ask a specialist to read the note before anything is sent out. A good first step is a short, polite e-mail to one of the authors whose work we build on (for example the author of the November note on the matrix size, or one of the December authors), with this summary page and the link to the repository. They can say quickly whether the closed formula and the arcsec law are new to them.
- Decide whether and where to send the note. The draft is [writeup/noteD_factor_law.pdf](writeup/noteD_factor_law.pdf), written for mathematicians and mathematical physicists who know the Connes–Consani–Moscovici paper. It should be read by a specialist first.
- Some bibliographic details are missing in the note because we could not confirm them: first names of several authors, the editors of the volume with the Connes–Consani–Moscovici paper, and the exact date of one Zenodo record.
- An old unfinished file, `writeup/lit_update_dec17.md`, is still in the folder and is not on GitHub. It can be deleted.
- Someone with a larger computer (128 GB of memory or more) can test two numbers we wrote down: at cut-off 20 the ratio of point 17 should be 9.28 with matrix 2880 and 9.18 to 9.19 with matrix 3840. This machine cannot run these safely, so they were not run.

## 8. Where things are

| What | File |
|---|---|
| Full log, every number | [FINDINGS.md](FINDINGS.md) |
| Draft note on the law | [writeup/noteD_factor_law.pdf](writeup/noteD_factor_law.pdf), sources of its numbers in [writeup/noteD_sources.md](writeup/noteD_sources.md) |
| Proofs | [writeup/phase3_proofs.md](writeup/phase3_proofs.md), [writeup/phase3_edge.md](writeup/phase3_edge.md) |
| Prior-work check | [writeup/lit_check_exp26_30.md](writeup/lit_check_exp26_30.md) |
| Experiment reports | `writeup/exp26_report.md` to `writeup/exp31_report.md` |
| Referee reports on the note | [writeup/noteD_referee_report.md](writeup/noteD_referee_report.md) (first), `writeup/noteD_referee2_report.md` (second) |
| Corrected Paper II | [writeup/paperB2_weilform.pdf](writeup/paperB2_weilform.pdf) |
| The calculation with nothing fitted (point 15) | [writeup/phase3_edge2.md](writeup/phase3_edge2.md) |
| Matrix-size results (points 14, 16, 17, 18) | `results/exp32/`: `shape_vs_size.txt`, `dips.txt`, `sign_places.txt`, `common_curve.txt`, `size_wave_c5.txt` to `size_wave_c13.txt` |

## 9. Status line

STATUS_PLACEHOLDER
