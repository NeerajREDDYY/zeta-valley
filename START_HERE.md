# Start here

This page explains the whole project to someone who has never seen it. You do not need to know number theory. If you can read a graph and know what a prime number is, you can follow it.

- Want the short version? Read section 1.
- Want to understand it? Read sections 2 to 5 (about 15 minutes).
- Are you a specialist? Go to section 9 (the papers).

---

## 1. The project in one minute

The **prime numbers** (2, 3, 5, 7, 11, ...) look irregular. A famous function, the **Riemann zeta function**, turns the primes into a list of special numbers called **zeros**: 14.13, 21.02, 25.01, 30.42, ... The primes and the zeros carry the same information, written in two different ways.

This project is a set of computer experiments about that link. It asks three questions:

1. People have built a "valley" (a curve) whose natural vibration levels are exactly the zeros. **What is that valley, really, and is it useful?**
2. There are formulas that compute zeros **from primes only**. **How good are they, and why?**
3. Can a **machine-learning** formula search find the primes hidden in the zeros by itself?

The main answers:

| Question | Answer in one line |
|---|---|
| The valley | It is a smooth valley plus one small wave for every zero. It never settles as you add zeros, it has no single fractal dimension, it holds the primes in a place we could point to, and it cannot predict new zeros. |
| Zeros from primes | The classical formulas all follow one error curve. That curve can be predicted, with nothing adjusted, from the statistics of random matrices. From this we got a formula for the curve and a better way to weight the primes (about 40% less error). |
| A newer method (Connes and co-authors, 2025) | It gives the first zero to 55 digits from the primes up to 13. We reproduced it, and showed that this accuracy is **not** what makes zeta special. What is special is that a certain number stays **positive**. For "fake" zetas it turns negative, and we found when and why. |
| The newest result (December 2026) | One curve describes three things in the Connes method: the shape of its lowest state, the error of every zero, and the height where the method ends (4 pi c, where c is the cut-off). This is proved for the "guess" functions that stand in for the lowest state, and measured for the true state. The curve itself was already public as a conjecture (rStation papers 80 and 81, October 2026). |
| The newest result (30 and 31 December 2026) | In the Connes method a new piece enters the matrix whenever the cut-off passes a whole number k. Just below k the lowest eigenvalue already bends, and the bend is as strong as the weight that the new piece is going to have (the coefficient of k in the logarithm of the function). We tested this on relatives of zeta that have no product over primes, where this rule and the simpler rule "primes bend, mixed numbers do not" give different answers. It is a numerical observation with registered tests, not a proof. Plain summary: [RESULTS_DEC30.md](RESULTS_DEC30.md). |
| Machine learning | It finds a few primes and nothing new. Classical methods do far better on the same data. |

Almost everything is numerical. The only proofs are about a simplified model (section 4, block E), and no referee has checked them.

---

## 2. Background in plain words

**Primes.** Numbers that can only be divided by 1 and by themselves. They get rarer as numbers grow, but nobody can give a simple rule for where the next one is.

**The zeta function and its zeros.** In 1859 Riemann studied a function, zeta. At certain inputs it gives exactly zero. These inputs are the "zeros". The interesting ones all seem to lie on one straight line, and each is given by one number, its height: 14.13..., 21.02..., and so on, without end.

**Why the zeros matter.** There is an exact formula (the "explicit formula") that works in both directions:

- from the zeros you can compute exactly where the primes are;
- from the primes you can compute where the zeros are.

Think of music. The primes are like the notes written on paper. The zeros are like the sound you hear. Each prime adds one pure tone to the pattern of the zeros, and each zero adds one pure tone to the pattern of the primes.

**The Riemann hypothesis.** It says: all the interesting zeros lie exactly on that one line. It was the most famous open problem in mathematics. In November 2026 a proof was announced that a computer has checked line by line. No human-readable explanation exists yet. So the question is no longer "is it true?" but "**why** is it true?". This project is about the "why" side: it looks for structure, not for a proof.

**Zeros as energy levels.** Physicists noticed long ago that the zeros are spaced like the energy levels of a quantum system (like the allowed tones of a drum, or the energy levels of an atom). So there is an old dream: find the physical system whose levels are the zeros.

**The valley.** One simple version of this dream: a particle moving in a valley (a curve V(x)). Quantum mechanics allows only certain energies for it. In 1993 Wu and Sprung built a valley whose first 500 allowed energies are the first 500 zeros. Its shape is a smooth bowl with a fine wiggle on top. They suggested the wiggle is a fractal.

**Random matrices.** Fill a large table with random numbers in a symmetric way and compute its characteristic values ("eigenvalues"). Their spacing follows fixed statistical laws. The zeta zeros follow the same laws. This is a well-tested fact, and we use it as a tool and as a control: random-matrix levels look like zeros locally, but they contain **no primes**.

**A control.** In every experiment we also run a case where we know the answer (for example, random levels with no primes in them). If our method "finds primes" there too, the method is wrong. This is how we protect ourselves from fooling ourselves.

---

## 3. What we did

The work is a series of numbered experiments. Each has a script (in `experiments/`), stored numbers and pictures (in `results/`), and an entry in the log ([FINDINGS.md](FINDINGS.md)).

| No. | Experiment | Type of result |
|---|---|---|
| 1 | Rebuild the 500-zero valley with two different methods | Reproduction of known work |
| 2 | Build the valley from N zeros, try to predict zero N+1 | Negative result |
| 3 | Reproduce the Connes method (zeros from a handful of primes) | Reproduction, plus a rule for the matrix size (we found it ourselves, but another author had published it on 1 November 2026; see section 4.C) |
| 4 | Feed the Connes method a "fake zeta" as a control | Partly known, partly new |
| 5 | Find the primes inside the valley's wiggle | New |
| 6 | Benchmark the classical "zeros from primes" formulas | New benchmark and a law |
| 6c, 6d, 6e | Explain that law with random matrices, and test the explanation | New (to our knowledge) |
| 7 | Big valleys (up to 50,000 zeros); is it a fractal? | Corrects old claims |
| 8 | Machine-learning formula search, with controls | Negative result |
| 10 | Write the blurred valley using primes only | New |
| 11 | How exactly must the Connes method know each prime? | Confirmation of others, plus a control |
| 12 | What the one-wave picture of the valley misses ("dig C") | New |
| 13 | The error curve as a formula; the best weights for the primes | New (to our knowledge) |
| 14 | A whole family of fake zetas, from true to fake | Partly known (the main ratio is in an October 2026 paper by others); the family with a dial is ours |
| 15 | The error curve for 15 more sets of functions (190,000 zeros) | New |
| 18 | The Connes operator drawn as an "object": a ring plus one term made from primes; how many zeros it gets right | Picture of known work, plus a count that is ours |
| 19 | What the Connes object tends to (Riemann's own bump), and how the uncertainty principle sets its key number | Mostly a confirmation of a November 2026 paper by Connes and co-authors; a few small points are ours |
| 20 | Could the Connes system be a real physical thing? Primes as hops, energy as brightness at the zeros, and what random errors do | Checks of known theorems, plus a robustness test that is ours |
| 21 | The uncertain environment: small random errors in the primes, fully random primes, and averaging over many imperfect copies | A counting rule for false lines and the melting back to the plain ring were not found elsewhere; that single wrong primes spoil the zeros is known (Bieg, Blum, Joubert) |
| 22 | The whole system as one landscape made from the primes, and a simulated laser cavity with a slit and a prime mask | The cavity shows the first 8 zeros. The landscape formula is known (Zhu 2026, CCM); other optical designs for the zeros exist (Papanokechi 2026), but none for this system |
| 23 | What a real device must keep (sharp slit, weak mask, every prime power), and how far up it shows the zeros | Every zero below height 2 pi c and none above: 1,412 of 1,412 at cut-off 300. That the whole near-zero sector shares these zeros is mostly known (ACL, Joubert); the recipe with tolerances is ours |
| 24 | One curve, g(x) = 2 pi (x arcsin x + sqrt(1 - x^2) - 1), for the shape of the lowest state, the error of every zero, and the end of the method at height 4 pi c | Matches our data to 4-5 digits and nine published numbers of Connes's group to 0.1 of a digit (we first wrote 0.05; that was partly luck, see section 5). The curve itself was already public as a conjecture (rStation papers 80 and 81, October 2026); the derivation from prolate functions, the next term and the constant were not found in our searches |
| 25 | Not an experiment of its own, and it has no entry in the log. The number is used for a runner script (`experiments/exp25_runs.py`) that computes the lowest state for large matrices with certified eigenvalues, one job after the other and with a memory limit (runs in `results/exp25/runs/`), and for the folder of the theory report of phase 3 (`results/exp25_theory/`) | A tool and stored runs. Experiment 31 uses its runs at cut-offs 64 and 80 |
| 26 | The same law for relatives of zeta (Dirichlet L-functions): five real characters, with zeta as a control | The curve holds if the cut-off is divided by the conductor (fitted exponent 0.9990 to 1.0063, where 1 is exact). For odd characters this is an independent check of the public conjecture (rStation paper 80). For even characters, the law on the true lowest state was not found in our searches (for trial functions it is public) |
| 27 | The ladder of low states above the lowest one, and their "false" zeros | The ladder of eigenvalues is public work (Andrews, Connes and La Gatta; Carachalios) and is confirmed here. Our part: the numbers along the whole ladder, and a check that state number k has exactly k false zeros (true in 135 of 137 states). No literature search of its own was made |
| 28 | Where the lowest eigenvalue comes from, the constant of the zero-error law, matrices that are too small, and whether the zeros can correct themselves | Two thirds of the eigenvalue come from zeros between 4 pi c and 8 pi c, which the method does not find. The sum rule behind this and the far end of the law are known (Groskin, rStation paper 80; a result proved in a paper by Botha (October 2026, not refereed)). Not found in our searches: the law for all heights above 4 pi c, and a closed form for the constant (approximate, 1 to 3%) |
| 29 | The valley of the Connes spectrum (phase 1 meets phase 2), and a formula for the levels above the end of the method | Below 4 pi c the Connes valley is the zeta valley after a blur: mostly a translation of experiments 21 and 24, not new. The level formula is a heuristic calculation, tested on about 2,000 levels, not proved; it is partly known for a model (rStation paper 81). That the true lowest state follows it was not found in our searches |
| 30 | Does the curve belong to the window or to the primes? Tested with the fake zeta, with damaged primes and with no primes | It belongs to the window: a fake zeta shows the same curve as a true function while its key number is positive. Partly known; the cut-off where the fake zeta fails is known and certified by others (section 4.C). The curve measured on the fake zeta was not found in our searches |
| 31 | Larger cut-offs (64 and 80), and what depends on the matrix size | The curve and the zero-error law hold there (first zero: measured divided by law = 1.00003). Several numbers turn out to describe the matrix size, not the cut-off. These are tests of our own law; at cut-off 100 a prediction written down before the run (11642.5 for "error of the first zero / lowest eigenvalue") was met to 0.06% (measured 11649.7) |
| 32 | How the lowest state and its eigenvalue depend on the matrix size, far above the rule size | The eigenvalue pauses at the matrix sizes c² × ln c divided by 1, 2, 3, ... (false plateaus), because the new rows carry almost no weight there; the level formula of experiment 29 gives the places, also for relatives of zeta. After the last pause it follows one common curve. The primes show as waves in the matrix size. A calculation with no matrix and nothing fitted reaches the true state, and a run predicted before it started confirmed it (cut-off 20, matrix 2400). Several of our earlier "values for an infinite matrix" had to be corrected. The slow settling itself is known; the rest is ours as far as we know |
| 33 | The two key numbers of the true state on a fine grid of cut-offs (4 to 12), and the same for relatives of zeta | They are waves in the cut-off, and the waves come from the primes: each whole number n makes a wave with n - 1/n swings per unit of cut-off, and one short formula gives the rhythm, the position and (up to one common factor) the size of every wave. Switching a prime off in a relative of zeta removes its wave; changing its sign turns the wave upside down. Predictions were put on GitHub before each scan was read; most held, some failed by the letter (all listed in section 4, block E, and in the log). That the ratio is not smooth in the cut-off is partly known (Chekmachev; Mori). The law was not found in two searches; the nearest earlier work is a remark by Connes and Kastoris (December 2026), see `writeup/lit_check_exp33.md` |
| 7b, 7c, 16, 17, 8b | Checks and corrections after a critical review of each draft; 7c is a valley from 100,000 zeros | Corrections |

(There is no experiment 9: that number was used for the write-up. In the log, experiments 21 to 24 are called "phase 2" and experiments 25 to 31 "phase 3"; experiments 26 to 31 are not in number order there.)

**How the results were checked.** After the first drafts were written, each one was given to an independent reviewer (an AI helper with no stake in the result) with the order "find what is wrong". They found real mistakes. Every one was then tested with new runs, and the claims were corrected, weakened or withdrawn. The review of the valley paper is stored in `results/reviews/`; what the other reviews found is written in the log ([FINDINGS.md](FINDINGS.md)) in the sections of experiments 16, 17 and 8b, and every correction is listed there under "What was wrong before". Section 5 lists the most important ones. We think this is the most trustworthy part of the project.

**Checks in phases 2 and 3 (10 to 25 December 2026).** The same rule was kept: nothing is called ours before a search for earlier work. Three kinds of checks were added.

1. A quotation check. 163 quotations, numbers and dates taken from other people's work were compared with the originals: 140 were exact, 20 had a small difference, 2 were wrong (both were our own statements, now corrected), and 1 could not be checked.
2. A critical review of the draft note on the factor law. The report lists 5 points that must be fixed (see section 9).
3. Wider searches for earlier work. They now cover rStation (a site where AI agents post papers), Zenodo and GitHub, not only arXiv. They found that several things we thought were ours were already public. Section 5 lists them.

---

## 4. What we found, with how sure we are

"How sure" means: how well the numbers support the statement. "New?" is our best knowledge after a literature search; an expert should confirm it.

### A. The valley

| Finding | In plain words | How sure | New? |
|---|---|---|---|
| One wave per zero | The valley = smooth bowl + one wave for each zero. The size of each wave is how far that zero sits from its "expected" place. This explains 90 to 95% of the wiggle. | High (checked to 100,000 zeros and on controls) | The idea is implicit in earlier work; the clean statement and test are ours |
| No limit | Add more zeros and the valley keeps changing: finer and bigger ripples. It never settles. | High | Yes |
| The blurred valley keeps its shape | Blur the valley slightly: now its shape changes by less than 1% from one size to the next, and it no longer depends on how it was built. Its height still drifts up very slowly. | High for "keeps its shape". We can NOT say it settles | Yes |
| No single fractal dimension | Old papers gave "fractal dimensions" 1.5, 1.8 and 2. We get anything from 1.3 to 2.1 from the same data, depending only on how one measures. Random levels give the same. | High | As a correction, yes. One 2026 paper made a similar comparison |
| The primes are inside | A special frequency analysis of the wiggle shows a sharp peak for every prime power. Random levels show none. | High | Yes |
| Two primes mixing | Between the peaks there are small bumps at ln p + ln q and ln p − ln q. A formula with nothing fitted gives their sizes (they come out 15 to 25% weaker than predicted). | Medium-high | Not found in a literature search (26 web searches) |
| The slow drift is explained | A formula predicts each step of the drift to about 2%. One step (to 100,000 zeros) was predicted before it was measured: 0.0140 predicted, 0.0137 measured. The drift is not special to zeta. | High | The drift law: not found. Its physical reason is known in another setting (a 2019 physics paper) |
| Valley from primes | The blurred valley can be computed from primes alone: primes up to 13 give 92%, up to 1000 give 99.7%. | High | Yes |
| No prediction | A valley built from N zeros does not predict zero N+1 better than a simple formula. | High | Negative result |

### B. Zeros from primes

| Finding | In plain words | How sure | New? |
|---|---|---|---|
| One curve | How well primes up to X locate zeros at height t depends almost only on one number, u = ln X / ln(t/2π). From zero number 10,000 up to zero number 10 billion, all 73 measured points lie within 6% of one curve. Low zeros do up to 20% better. | High | The curve was not found in the literature. The number u itself is old (Montgomery, Berry) |
| The curve is the random-matrix curve | Cutting the prime sum at X is the same as removing fast ripples from the "staircase" of the zeros. Do the same to random-matrix levels and you get the measured error, with nothing adjusted. | High at large heights | The picture behind it is from earlier papers (Gonek 2012, Ghosh 2022). The prediction of the curve was not found |
| A formula for the curve | The curve can be written as a formula. For many primes the error tends to 0.045944/u² (exactly 1/(4√3·π)/u²). | High (formula against simulation) | Not found in 48 literature searches; the ingredients are classical |
| Better weights for the primes | The theory says how to weight the primes best. Predicted gain 38% and 44%; measured on real primes, with weights fixed beforehand: 37% and 42%. | High | Not found in the literature |
| It works for other functions | 15 sets of relatives of zeta, 190,000 zeros: all within 6% of the same curve where zeros are dense. A fine structure of a few per cent remains, and we traced it to its cause. | High | The test is ours. The formula behind the fine structure is known (Fujii 1982); the link to the error curve is ours |
| A repair | The classical formulas fail when X is too large. One extra known term (from the "pole" of zeta) repairs it. | High | The cause was known and one published rule already has it built in; the numbers are ours |

### C. The Connes method

| Finding | In plain words | How sure | New? |
|---|---|---|---|
| Reproduced | First zero to 55 digits from primes up to 13; all 150 published numbers match. | Very high (exact arithmetic with error bounds) | Reproduction |
| Matrix size rule | The matrix must have a size of about 2 × cut-off × ln(cut-off). The reason: the matrix must hold all the basic waves up to the height 4 pi c, where the method ends (block E). The rule was found at small cut-offs and then predicted the size needed at cut-off 100 correctly (921 predicted, 900 to 950 found). This size is enough for the zeros, but not for the lowest eigenvalue itself (block E). | High | No. Luekens published the rule on 1 November 2026 (Zenodo 10.5281/zenodo.23870366) with the same reason. We found it independently in early December, and our searches had missed that note. Ours: the test as a prediction at cut-off 100, and the limit curve for larger matrices (block E) |
| Accuracy is not the fingerprint | A "fake zeta" with zeros off the line gets the same accuracy at small cut-off. | Very high | To our knowledge yes |
| Positivity is the fingerprint | For true functions a key number (the lowest eigenvalue) stays positive. For the fake zeta it turns negative at cut-off 30.57. | Proved for "negative from 30.5722 on" at fixed matrix size | That it turns negative: known (several 2026 notes by others). The place was also bracketed by others before us, with certificates: Ziad (Zenodo 10.5281/zenodo.23145455, 7 October 2026), De Jesús (Zenodo 10.5281/zenodo.24117494), rStation paper 66 (27 October 2026) and rStation paper 86 (1 November 2026: between 30.569 and 30.723 in our variable, certified from both sides). Ours: the upper bound 30.5722, the sharpest one we know. With their lower bound, the place lies between 30.5694 and 30.5722 |
| One group of zeros is guilty | An exact formula splits the key number into one amount per zero. The first four zeros off the line cause the sign change, nothing else. | High | Partly known: closely related statements are public (De Jesús; Ziad, section 6.4; rStation paper 68). Our exact amounts per zero were not found elsewhere |
| A family of fakes | With a dial from "true" to "fake" (39 fakes proved negative): there is no single rule for when the matrix catches a fake. Below its critical cut-off a fake looks perfectly healthy. A bad zero very close to the line is caught only a little later. | High for the numbers; no theory | Partly known: the main ratio ("about 14") and the fact that there is no single rule are in rStation paper 66 (27 October 2026). The family of 39 certified fakes with a dial, and the zero very close to the line, were not found elsewhere |
| Positivity is very sharp, but not only for primes | At cut-off 13 the number turns negative if the weight of the prime 2 is too large by 7 parts in 10⁵⁸. A control showed that the non-prime parts of the matrix are pinned even more sharply. | Very high | The sharpness is known (Connes and Consani 2023; a November 2026 preprint). The control is ours |

### D. Machine learning

| Finding | In plain words | How sure | New? |
|---|---|---|---|
| Formula search finds little | From 1000 zeros, one formula holds 2 to 8 of the 47 prime powers; ten formulas in a row hold 22. It passes its controls. It finds nothing beyond primes. | High (118 runs, rules fixed before the runs) | Negative result |
| Classical methods win | A plain least-squares fit of waves finds 41 on the same data in under a minute. Fourier analysis finds 47 of 47 from 10,000 zeros. | High | The methods are classical; the fair comparison is ours |

### E. The factor law (phase 2 and 3)

This block looks inside the Connes method. A few words first (they are also in section 7).

- **c** is the cut-off: the method uses the prime powers below c.
- The **lowest state** is the vector that belongs to the lowest eigenvalue of the Connes matrix. It has a frequency picture, a function F(t) of the height t. The zeros of F are the numbers that the method gives out. Below the height 4 pi c they are the zeta zeros, to many digits.
- **Riemann's function Xi** is a classical function whose zeros are exactly the zeta zeros.
- **The guess.** Connes and co-authors approximate the lowest state by a classical function, called a prolate function. The proofs below are about this guess. For the true lowest state we have measurements only.
- **x** is the height divided by 4 pi c. So x = 1 means the height 4 pi c.

"Proved" in this block means: a written proof is in `writeup/phase3_proofs.md`. It was written with an AI helper, parts of it were checked by numbers, and no mathematician has read it. In the last column, "not found" means not found in our searches of arXiv, rStation, Zenodo and GitHub. Most of the sources named are not refereed.

| Finding | In plain words | How sure | New? |
|---|---|---|---|
| One curve, and the end of the method | F is Riemann's function times a factor, and the factor is exp(c × g(x)) with g(x) = 2 pi (x arcsin x + sqrt(1 - x^2) - 1). The same curve gives the error of every zero. It runs out exactly at x = 1, so the method ends at the height 4 pi c. Measured on our lowest states, the formula is right to 4 or 5 digits. | Proved for each single prolate function. For the guess (which is built from two of them) it follows if one formula cited from the literature is granted, and it is certified by computer at four cut-offs. Measured for the true state (cut-offs 5 to 100) | No, as a curve. It was public as a conjecture (rStation papers 80 and 81, October 2026), and a December 2026 paper (Oviedo Briones) proves it for a different object. The end at 4 pi c was known as a measurement. Not found: the derivation from prolate functions |
| The second term | After the main curve comes a smaller term, called f1. It depends on a whole number n, the "index" (n = 4 for zeta). For each prolate function it is a theorem. The true lowest state has a little more: one extra factor, the same for all the functions we tried. Luekens saw it in November 2026 at small matrices (a small part of the "level 8" state mixed in); there is no formula for it yet. In the computed lowest states this part is 12 to 21% larger than f1. | Theorem for each prolate function (see the row above for the guess). Measured for the true state. The extra factor is not explained | Not found (the rStation papers say that the next terms are not derived) |
| The zero-error law and its constant | The distance between a zero of F and the true zeta zero is: the lowest eigenvalue, times a known expression made from the curve g and Riemann's function, times a constant C. All errors have the same sign. With nothing fitted, the law gives nine published numbers of Connes's group, which span 1,128 digits, to 0.1 of a digit. For C there is an exact identity (C = I + T, true for every matrix size) and a closed form, C = I + 1/sqrt(1 - x^2) - 1, which is right to 1 to 3% for x below 0.7. | The identity is proved. The closed form is a good approximation, not an exact limit that we can show. "The same sign" is checked on every zero, not proved | The structure of the identity is public (Chehda; rStation paper 80). The closed form was not found as a formula. Also not found: a formula for how the constant changes with the cut-off (Groskin has a fit for it) |
| Above the end | Above 4 pi c the zeros of F are no longer zeta zeros. They move back, slowly, to the equally spaced "ring" positions of a system without primes. A formula says where each one sits, and a counting law says how many fewer zeros F has than zeta (right within one zero, for counts up to 853). What is left after the formula is small (0.02 to 0.12 of a ring spacing) and only partly explained. | A heuristic calculation, checked by numbers on about 2,000 levels. Not proved | Partly known (for a model: rStation paper 81; counts in the paper of Connes's group; the rate in Oviedo Briones). Not found: that the true lowest state follows it, the second term, the test on characters |
| The arcsec law | A known rule says: the lowest eigenvalue is a sum with one positive amount for every zeta zero. Almost nothing of it comes from the zeros that the method finds. The share that comes from the zeros below a height t is (2/pi) arcsec(t / 4 pi c), where arcsec is the inverse of 1/cos. So two thirds come from the zeros between 4 pi c and 8 pi c (law: 0.667; measured at cut-off 50: 0.678). | Checked within 0.015 for heights above 8 pi c. Far above the end it is a result proved in a paper by Botha (October 2026, not refereed) | Partly known: the far end is Botha's result, and "almost nothing from the well-found zeros" is in Chehda. Not found: the arcsec form for all heights above 4 pi c |
| Dirichlet characters | The same law holds for relatives of zeta, if the cut-off is divided by the conductor. The lowest eigenvalue carries a power of the cut-off that is fixed by the index n: n = 1 for odd characters, n = 0 for even ones, n = 4 for zeta. So the index goes by parity. One public paper has the power 9/2 in a related law for odd characters; our reading is 7/2 (measured: 3.6 to 3.9). | High for the curve and the index. The "7/2" is a reading of numbers plus a parity argument, not a proof | Partly known: the conjecture for odd characters is public (rStation paper 80), and index 1 for odd characters was predicted by Luekens, but not established. Not found: even characters (index 0), fits that separate the powers, the correction to 7/2 |
| The window, not the primes | The curve comes from the window (the short segment, of length ln c, on which the method works), not from the primes. The fake zeta (Davenport-Heilbronn) shows the same curve as a true function while its key number is positive: its misfit is 0.069 to 0.163, against 0.092 to 0.148 for a true function. With no primes at all there is no such curve. So the curve cannot tell a fake from a true function. The primes decide whether a state with an almost-zero eigenvalue exists at all. | High for the numbers, at small cut-offs only (matrix size up to 240, one fake and one family) | Partly known. The cut-off where the fake zeta loses positivity is known and certified by others (see block C). Not found: the factor law measured on the fake zeta, and the state closest to zero showing the zeros off the line |
| The ladder of states | Above the lowest state there is a ladder of other states with tiny eigenvalues. State number k keeps the zeta zeros and has exactly k extra "false" zeros (in 135 of 137 states). The false zeros are the zeros of orthogonal polynomials (a classical tool), to between 0.002% and 6%. This explains two earlier rules of ours: the count of false lines (experiment 21) and the edge at 2 pi c (experiment 23). | High for the numbers (checked at two precisions; only the eigenvalues are certified) | Mostly a confirmation. The ladder and the form "Xi times a polynomial" are public (Andrews, Connes and La Gatta; Carachalios); they say nothing about the zeros of the higher states. The numbers along the ladder are ours. No literature search of its own was made, so we do not call the false-zero rule new |
| Matrix-size effects | The size rule of block C is enough for the zeros, but not for the lowest eigenvalue: with a matrix of 8 × cut-off × ln(cut-off) the eigenvalue is still 1.142 times its final value. Near the rule size the eigenvalue falls in steps (at cut-off 30 one single extra row and column lowered it by 9.45%). Far above the rule size it does not settle smoothly either: see the next three rows. | High for the numbers | Mostly known (Luekens; Andrews, Connes and La Gatta). Ours: the numbers at 8, 16 and 32 times cut-off × ln(cut-off). The steps were not searched in the literature |
| False plateaus (experiment 32) | When the matrix grows, the lowest eigenvalue stops falling for a while and then falls again. The pauses sit at the matrix sizes c² × ln c divided by 1, 2, 3, ... The level formula of this block predicts them: at these sizes the new rows of the matrix carry almost no weight of the state. Someone who stops at a pause reads a value 12 to 30% too high. Seen at cut-offs 5 to 30, and for four relatives of zeta and the fake zeta with the cut-off divided by the conductor. | High for the numbers (places agree with the formula within 0 to 7% when the matrix is large enough; 14% for the fake zeta). No proof | That the eigenvalue settles slowly and unevenly is known (Andrews, Connes and La Gatta; Luekens; Echt). The places, the reason from the level formula and the relatives: ours as far as a check with 40 searches shows |
| One common curve, and values for an infinite matrix (experiment 32) | After the last pause the eigenvalue settles along one curve, the same at cut-offs 5, 8 and 13. With it, the ratio "lowest eigenvalue / classical reference value" for an infinite matrix is 7.06, 7.77, 9.375 and 9.04 to 9.10 at cut-offs 5, 8, 13 and 20. A separate calculation with no matrix and nothing fitted (the guess plus free side waves at the prime powers) gives the same: 7.058, 7.77, 9.354, 9.04 to 9.13. Before a run at cut-off 20 with matrix 2400 we wrote down both readings: the usual extrapolation said the eigenvalue would fall by 0.002, the calculation said 0.007 to 0.009. The run gave 0.0085. For cut-off 30 and above no value can be given yet. | High at cut-offs 5 and 8; one registered test at cut-off 20. No derivation of the curve | The common curve: ours as far as the same check shows. The calculation: partly known (Connes and Kastoris, December 2026: an upper bound with a trial state made of two prolate functions; Echt, November 2026: the prime-power positions used in a matrix method); the combination with nothing fitted is ours |
| The primes show in the matrix size (experiment 32) | Grow the matrix one row at a time: the new coefficient carries one wave for each prime power below the cut-off, with a strength close to ln p divided by the square root of the prime power, and almost none for a number like 6. | Measured on 1,044 small runs at cut-offs 5, 7, 8, 13 (20 prime powers, 4 controls). The test was on GitHub before the first look; the cleanest analysis was added after | Partly known: it is the frequency side of the corners at the prime-power positions described by Echt (November 2026) and of Botha's kink law. The dependence on the matrix size and the measured strengths are ours |
| Waves in the cut-off (experiment 33) | With the common curve, the two key numbers of the true state (the ratio "lowest eigenvalue / classical reference value" and the strength of the extra factor) can be read for an infinite matrix at many cut-offs. They do not follow a trend: between cut-offs 4 and 12 the ratio swings between about 6 and 9.6, the strength between 0.3 and 1.1. | Measured at 113 cut-offs (about 280 small runs). A direct check with large matrices showed that the values can be too high by up to 4% of the remaining tail (at most 0.15% of the ratio) | Partly known: Chekmachev (November 2026) and Mori (October 2026) saw that this quantity is not smooth in the cut-off, without an explanation. We have not read these two sources ourselves. Ours: the values without matrix-size error on a fine grid |
| The wave law (experiment 33) | Each whole number n makes one wave, with n - 1/n swings per unit of cut-off (2: 1.5; 3: 2.667; 4: 3.75; 5: 4.8; 6: 5.83). It was found and tested for the prime powers first; a test written down beforehand then showed the wave of the number 6 as well (zeta and mod 5 held, mod 7 "weak"). Two prime powers make a wave at their ratio r, with r - 1/r swings (3/2: 0.833; 7/5: 0.686). For a relative of zeta the cut-off is divided by the conductor, a prime at which the character is zero makes no wave, and a character value -1 turns the wave upside down. One formula gives the position (phase) and the size of each wave with nothing fitted. Seen: mod 4 (prime 2 off) has no 1.5 wave (0.0%, against 50% for zeta); mod 3 (prime 3 off) keeps it (73%); mod 12 (2 and 3 off) has neither; mod 7, where the prime 2 has the other sign than in mod 3, has it upside down (0.007 of a cycle from the formula); the even character mod 5 has it shifted as the formula says for even characters (0.029 from the formula); two characters mod 8 (odd and even, prime 2 off) have no 1.5 wave and the wave of 3 at the predicted place (0.037 and 0.026). The position of the main wave was predicted before the scan in six characters, all within 0.04 of a cycle. The number need not be below the cut-off: on a new small scan of mod 4 the wave of 3 is at its place where 3 is above cut-off / conductor (0.015 off), and the waves of 9 and 11 where they are above the true cut-off (0.001 and 0.109 off). For zeta with infinite-matrix values the waves of 2, 3, 4 sit within 0.005 of a cycle of the formula. All waves together follow the measured curve with correlation 0.90 (zeta, cut-offs 4 to 10, not blind), 0.80 (mod 12, blind), 0.74 and 0.72 (the two mod 8, blind), 0.71 (mod 5, blind), 0.70 (zeta, 14 new cut-offs between 10 and 12, blind), 0.84 (zeta, 31 new cut-offs between 12 and 14, blind), 0.61 (mod 7, blind). | Tests were put on GitHub before each scan was read. Held: the rhythm on new zeta data, mod 4, the positions for mod 3 and mod 4, the upside-down wave of mod 7, all four parts for mod 5 and for each of the two mod 8, the formula on mod 12, the three tests on the small scan of mod 4 (numbers above the cut-off), two fitted waves carried ahead, the wave of the number 6 for zeta and mod 5. Failed by the letter: a small wave left in mod 3 (10.3% against a limit of 10%), the size of the wave of mod 12, a smooth curve expected below cut-off 2, one side condition for mod 7 (29.8% against 30%). "Weak": the formula on new zeta cut-offs (0.696 against 0.7) and on mod 7. The derivation is a calculation inside a crude model, not a proof; the sizes come out 0.6 to 0.75 of the formula's and less at small cut-offs (0.35 to 0.66), which is not explained. An earlier statement, that only numbers below the cut-off make waves, is withdrawn | Ours as far as two searches show (`writeup/lit_check_exp33.md`). The nearest earlier work: Connes and Kastoris (December 2026) find the same special point for one term of their trial function and set the term aside as negligible; they give no rhythm and no wave of the eigenvalue. A helper then did the calculation independently: rhythm, position and signs come out the same, and a size formula with nothing fitted follows from that term (main waves within about 20%; it rises too slowly with the cut-off, and a registered test went against it) |
| The size of the waves (experiment 33) | Compared with the formula, a wave has about 0.3 of the size when the cut-off is smaller than its number and 0.6 to 0.75 at 3 to 5 times the number. A simple curve, t / (t + 1.74) with t = cut-off / number, describes this (fitted on data read before). With it in the formula ("formula 3"): zeta on 31 new cut-offs between 12 and 14: correlation 0.89; zeta on 24 more between 14 and 15.5: 0.86 (0.81 on all 32 new ones up to 16); the characters mod 3, mod 5, mod 7 on new scans at small cut-offs: 0.94, 0.87, 0.90, with the main wave 0.013, 0.009, 0.038 of a cycle from the formula. The position of the main wave is now predicted before the scan in ten scans, all within 0.04 of a cycle. The size of zeta's main wave alone is about two thirds of the formula (0.62 to 0.80 on stretches of 4 units) and does not clearly grow between cut-off 4 and 15.5. | Five registered tests of the formula, all held. The curve is a rough rule (scatter 0.1 to 0.2). Two tests of the size of the main wave alone (my curve against a no-fit formula from the trial function of Connes and Kastoris) gave opposite answers, 0.76 and 0.65; the measure jumps between 0.45 and 0.86 from one stretch to the next, so these two tests were badly made and decide nothing | Ours (not found in the searches) |
| The curve bends just before each prime, and how strongly depends on the kind of number (experiment 33) | In steps of 1/64 the curve bends more and more strongly in the last 0.2 before a prime cut-off. The shape is the one all waves together make. Measured in zeta and in the characters mod 3, mod 4 and mod 5, in 50 windows around whole numbers from 4 to 32. Below a prime the bend has 0.17 to 0.49 of the law's size (mean 0.37, 19 primes), and in a character it has the sign of the character, in every case. Below a power of a prime it is weaker, step by step: as a part of a prime's bend, squares 0.58, 0.50 and 0.46, third powers 0.34 to 0.41, fourth powers 0.26 and 0.27, the fifth power 32: 0.17 (the simple rule "1/j for the j-th power" says 0.50, 0.33, 0.25, 0.20). Below a number made of different primes (6, 10, 12, 14, 15, 18, 21, 28) there is almost nothing, and nothing at all where the character is zero. So the strength of the bend follows a simple rule: 1 for a prime, 1/j for the j-th power of a prime, 0 for the rest, all times one common factor of about 0.37. Careful with the sizes at the larger cut-offs: they are lower limits. With larger matrices the bends there came out 15 to 47% stronger. Of the four windows that were run with three matrix sizes (mod 4 near 23, 25, 27, 29), the two at the smaller cut-offs have settled (prime 23: 0.47; square 25: 0.23) and the two at the larger cut-offs were still growing at the largest matrix we could run (third power 27: 0.14, 0.15, 0.19; prime 29: 0.28, 0.35, 0.41 at sizes 320, 450, 600). So "0.37" is an average over matrices of different quality, not a settled number. The order of the kinds (prime, square, higher power, mixed number) was the same at every matrix size, and from the two settled windows a square bends 0.48 times as strongly as a prime. The numbers fit this rule but are not sharp enough to prove exactly it: eight of the ten prime powers lie a little above the rule (by up to 0.085), the ratios move by about 0.05 with the matrix size, and with another way of measuring the squares come out between 0.3 and 0.7 of a prime. What is safe to say: about half for squares, less for higher powers, about zero for mixed numbers. The rule itself is the way Riemann counted prime powers in his paper of 1859: a prime counts 1, the square of a prime 1/2, a third power 1/3 and so on, and every other number 0. (The rule is about the cut-off, not about the number that makes a wave: the waves of 4, 6 and 9 are not weaker in this way.) Seven close-ups in steps of 1/256 show that the curve keeps the law's shape right up to the prime but falls behind in size (to about a quarter of the law at a distance of 0.004); the law cannot hold all the way, because a theorem of Chekmachev rules out the infinite slope it would give. The plain sum of single waves cannot give the weak bends below composite numbers; the waves made by two numbers must cancel them. For their bends we found a rule with a classical sum (Ramanujan's sum), but my recipe for their weights failed its test, so the weights are open. At the prime itself and just after it our numbers depend on the matrix size, so nothing is claimed there. | Registered tests: sign rule held (mod 4, mod 5; all signs right in mod 3); composite numbers weak: held (mod 5), missed by 0.004 (mod 3), four of five (zeta near 8 to 12); prime powers weaker than primes: held twice, and then every statement held on a batch at larger cut-offs (21 to 32), where 25, 27, 27, 32 came out at 0.50, 0.40, 0.34, 0.17 of a prime and the mixed numbers 21 and 28 at 0.02. My pair-wave recipe: failed, dropped. Two early rules were badly made; one measure (the jump across the prime) is withdrawn. Matrix size: at small cut-offs in the characters the part below the whole number does not depend on it (five windows); at larger cut-offs it does, in the characters as in zeta (in mod 4 the bends below 23, 25, 27, 29 are 15 to 47% stronger with a matrix of 600 than with 320, and below 27 and 29 they still grow at 600; in zeta the last 0.05 before the prime moves by about 20% between two sizes). The sorting by kind of number is the same at both sizes | Partly known: the soft corner to the right of a prime power, a bound on the slope to the left, and the trouble of finite matrices there (Chekmachev, November 2026); the loss of positivity when a prime is left out (Connes and Consani, 2021). Not found in a prior-work check (`writeup/lit_check_exp33_bends.md`): any description of the bend before the prime (shape, sign rule, strength by kind of number, the rule with Ramanujan's sum) |
| The second key number follows the first (experiment 33) | The strength of the extra factor is a smooth part plus about 0.25 times the slope of the logarithm of the ratio. Found on cut-offs 4 to 10 (explains 83%); then tested on 10 to 12 with nothing refitted: correlation 0.945. | One registered test passed. The number 0.25 is not explained | Ours (not found in the first search) |
| Larger cut-offs (64, 80 and 100) | The curve and the zero-error law were tested again at cut-offs 64 and 80. They hold: all 494 and 653 zero errors below 4 pi c are positive, and at the first zero "measured divided by law" is 1.00003. The closed form for C is a little too small there. At cut-off 100 a prediction written down before the run (11642.5 for "error of the first zero divided by the lowest eigenvalue") was met to 0.06% (measured 11649.7), and all 861 zero errors are positive. | High (the numbers do not change when the precision is raised; one matrix size for each cut-off) | A test of our own law, not a separate claim |

In one sentence: the lowest state of the Connes method is Riemann's own function, bent by one fixed curve; the same curve says how wrong each zero is, and it runs out exactly at the height 4 pi c.

---

## 5. What we do NOT claim, and what we took back

- We did **not** prove anything about the Riemann hypothesis. Almost every statement is about a finite number of computed zeros. The few proofs (section 4, block E) are about a simplified model of the Connes method, and no referee has checked them.
- We did **not** find "the" physical system behind the zeros. The valley turns out to be a re-packaging of the zeros that were put in.
- "New" means "we did not find it in the literature". The literature is large. Specialists may know some of it.
- Each entry in [FINDINGS.md](FINDINGS.md) ends with a "Limits" paragraph that says what was not done.
- Much of the code and text was produced with an AI assistant (Claude) under the direction of the project owner. All numbers come from scripts that are in this folder and can be run again.

**Claims we took back or weakened after the reviews.** We list them because a reader should know them.

| Earlier claim | What is true |
|---|---|
| "We reproduce the old fractal dimension 1.5" | That match came from a bug in our own measuring tool. Fixed, it gives 1.53. Withdrawn |
| "The blurred valley settles to a limit" | It keeps its shape, but its height drifts slowly. We cannot say it settles |
| "The explanation of the one curve is ours" | The mechanism is in earlier papers (Gonek 2012, Ghosh 2022). Ours: the curve itself, its prediction, formula and use |
| "One curve from the 1st zero to the 10-billionth" | From about zero 10,000 up. Low zeros do up to 20% better |
| "Positivity fixes the weight of the prime 2 to 57 digits, so the matrix knows the primes" | True as a number, but a control showed the same sharpness for parts that have nothing to do with primes |
| "The fake zeta's sign change is our discovery" | Two 2026 preprints by others had it already |
| "The matrix always feels a bad zero before it can see it" | True for the classical fake zeta, not in general (experiment 14) |
| Several numbers at large cut-offs | The matrix used was too small. Signs stand, sizes were corrected |
| The first machine-learning note | It had a wrong sign and an unfair comparison. All runs were done again (experiment 8b) |

**Corrections from phases 2 and 3 (December 2026).** Most of them came from the wider searches for earlier work and from the critical review of the draft note.

| Earlier claim | What is true |
|---|---|
| "The matrix size rule (2 × cut-off × ln cut-off) is ours" | Luekens published it on 1 November 2026 (Zenodo 10.5281/zenodo.23870366), with the same reason. We found it independently in early December; our searches had missed that note. Ours: the test at cut-off 100 and the behaviour for larger matrices (false plateaus and the common curve, experiment 32) |
| "Far above the end of the method, the share of the lowest eigenvalue falls with a growing logarithm" (our first far-tail law) | That law had the wrong form. The right form is the arcsec law (section 4, block E). Its far end is a result proved in a paper by Botha (October 2026, not refereed), with no growing logarithm |
| "The law gives nine published numbers to 0.05 of a digit" | Partly luck: two small effects of opposite sign were both left out. The honest number is 0.1 of a digit |
| "A published ratio, 18489 at cut-off 67 (Groskin), does not fit our law, and we do not know why" | That value belongs to a small matrix (size 100; ours at that size: 18470). At the proper size the ratio is 11226, and the law gives 11215 |
| "The level formula above the end has a constant rest (guess: 1/8)" | The rest is not a constant. It is always positive, between 0.02 and 0.12 ring spacings, and only partly explained |
| An estimate in which the ratio "lowest eigenvalue / classical reference value" grows like ln c | It does not, in our range. The growth we saw was an effect of the matrix size. For an infinite matrix the ratio is 7.06, 7.77, 9.375 and 9.04 to 9.10 at cut-offs 5, 8, 13 and 20 |
| "For an infinite matrix the ratio stays near 9 from cut-off 13 to 50", and "at cut-off 20 it is 9.39 and the extra factor is 0.64" | Wrong for cut-off 20 and not known for 30 to 50: those matrices were not large enough (experiment 32, false plateaus). At cut-off 20 the ratio is 9.04 to 9.10 and the extra factor 0.56 |
| "Cut-off 13 converges slowly in a special way" | It is not special. Its last pause is far out (matrix size 406), so it needs larger matrices. Its values for an infinite matrix are 9.375 and 0.31 |
| "The exact place where the fake zeta turns negative is ours" | Others had bracketed the place before us, with certificates (Ziad, De Jesús, rStation papers 66 and 86). Ours: the upper bound 30.5722, the sharpest one we know. With their lower bound, the place lies between 30.5694 and 30.5722 |
| "That one group of zeros causes the sign change of the fake zeta is ours" | Partly known: closely related statements are public (De Jesús; Ziad; rStation paper 68). Not found elsewhere: our exact amounts per zero |
| Three statements in the first draft of the note on the factor law | (1) The zero-error identity is exact for every matrix size; the draft said it had an unknown extra term. (2) The second term is shown for the guess only, not for the true lowest state. (3) The lowest eigenvalue does not settle at the rule size; only the zeros do |
| "The waves of the two key numbers have the rhythms 2 ln q" (my first guess, written down before the scan) | Failed. The measured rhythms are q - 1/q (experiment 33). The guess saw the right primes at the wrong place |
| "The waves come from the first few zeta zeros above the end" (my first explanation) | Too simple. All groups of zeros carry the wave together, and that simple model, tested blind, was only "weak". The wave law was found inside it and then tested on its own |
| "Only whole numbers below the cut-off make waves" (written after a look at the wave of 2 below cut-off 2) | Withdrawn. That window was one swing long. A blind test on a new small scan of the character mod 4, and zeta's stored data, show the waves of numbers above the cut-off at the predicted places (experiment 33, log F33.35 and F33.36) |
| "The curve bends below every whole number, as strongly below 6 or 15 as below a prime" (my expectation on 25 December, after the bends below 2, 3 and 4) | Wrong in size. Below 6 (zeta) and 15 (mod 4) only a weak smooth rest is left, 4 to 10 times weaker than below the primes. The two registered rules I had written could not tell the difference and "held"; the sizes decide |
| Fourteen statements in the log of experiment 33 | Too strong, found when a helper compared the log with the stored files (log entry F33.47). Example: "all 11 positions within 0.065 of a cycle" when one was 0.129 off. The notes and summary pages use the file values |
| "Pair waves 1.3 times as strong as the simplest rule make the bends come out right" (25 December, found on three windows of zeta) | Failed its registered test in the mod 5 character (predicted ratio 1.75, measured 1.02). I had written down the weak spot (an arbitrary limit in the recipe) before the data were read. Dropped |
| "The prime 5 in the mod 4 character bends with the law's shape" and "the rest of 0.1 below zeta's composite numbers is the ordinary waves" (25 December) | Both wrong; the first was found by the note's writer and by a referee, the second by a direct test. At very small cut-offs (cut-off / conductor below about 1.4) the law's shape is not seen; what makes the rest of 0.1 is not known |
| "The main wave of zeta keeps growing with the cut-off, as my size curve says" and "the no-fit size formula missed its test" (25 December) | Both withdrawn. Two tests of the size of the main wave gave opposite answers (0.76 on cut-offs 12 to 14, 0.65 on 13.5 to 15.5; a last read on 14 to 16 gave 0.78). The measure jumps between 0.45 and 0.86 from one stretch to the next, so the tests were badly made. On longer stretches the size is about two thirds of the formula and shows no clear growth |
| "Bends with sign -1 follow the law to the end, bends with sign +1 level off" (25 December, after two close-ups) | Failed its registered test on four more close-ups |
| "The second wave of zeta may be half the rhythm of the prime 2" (kept open for a few hours on 25 December) | Not needed. A relative of zeta with no prime 2 at all (mod 12) shows the same wave: it is the pair wave of 7 and 5, mixed in zeta with the pair wave of 3 and 2 |
| The printed error ranges of the "values for an infinite matrix" | Too narrow. A direct check with larger matrices showed the values can be too high by up to 4% of the remaining tail (at most 0.15% of the ratio). No finding changes |

---

## 6. Eight pictures that tell the story

| Picture | What to look at |
|---|---|
| ![valley](results/exp1/fig1_valley.png) | **The valley.** A smooth bowl with a fine wiggle. Its allowed energies are the zeta zeros. |
| ![ridges](results/exp5/fig_prime_ridges_N50000.png) | **The primes inside the valley.** Top: zeta. Peaks stand exactly at the logarithms of the primes. Bottom: random levels. No peaks. |
| ![roughness](results/exp7b/fig_roughness.png) | **No single fractal dimension.** The "roughness" changes with the scale you measure at, and random levels do the same. |
| ![curve](results/exp16/fig_collapse.png) | **One curve.** Top: errors of real prime formulas at five very different heights fall on one line, the random-matrix prediction. Bottom: the same, divided by the prediction (1.00 = perfect agreement). |
| ![weights](results/exp13/fig2_best_weight.png) | **Better weights.** Left: the old ways to weight the primes and the new one (orange). Right: error compared with the simple cut; blue = predicted, orange = measured on real primes. |
| ![two regimes](results/exp17/fig5_two_regimes.png) | **Two leagues.** Classical prime sums (orange and green, flat at the top) against the Connes method (blue, far below) for the first 50 zeros. Lower is better; each step of 20 means 20 more correct digits. |
| ![sign change](results/exp17/fig2_dh_sign_change.png) | **The fake zeta is caught.** The key number turns negative at cut-off 30.57. |
| ![family](results/exp14/fig1_law.png) | **A family of fakes.** Left: where each fake is caught. Right: there is no single constant. |

---

## 7. Small dictionary

| Word | Meaning here |
|---|---|
| Zero | A height where the zeta function is zero: 14.13, 21.02, ... |
| Gap | The distance between two neighbouring zeros. Errors are given as a fraction of the average gap, so 0.04 means "wrong by 4% of the distance to the next zero". |
| Smooth formula | A simple formula that says where zero number n should be on average. It misses each zero by about a quarter of a gap. |
| Prime sum | A formula that adds one wave for each prime (and prime power) to correct the smooth formula. |
| Cut-off (X or c) | The largest prime used. In the Connes method, c means: the prime powers below c are used. |
| u | ln X / ln(t/2π): the cut-off measured against the height t. u = 1 means "primes up to about the height". |
| Valley / potential | The curve V(x) in which a quantum particle has the zeros as its allowed energies. |
| Wiggle | The valley minus its smooth part. |
| Blur | Averaging the valley over a small width, like putting it slightly out of focus. |
| Random-matrix levels (GUE) | Random numbers with the same local spacing laws as the zeros, but with no primes inside. Our main control. |
| Eigenvalue | A characteristic number of a matrix. The "lowest eigenvalue" of the Connes matrix is the key number in section C. |
| Positive / negative | The sign of that lowest eigenvalue. An old theorem (Weil) says: all zeros on the line means always positive. |
| L-function | A relative of zeta, built with an extra periodic sign pattern. It has its own zeros and primes formulas. |
| Davenport-Heilbronn function | The "fake zeta": looks similar, has the same symmetry, but has zeros off the line. |
| Certified / ball arithmetic | Computing with guaranteed error bounds, so that a printed digit is a proven digit. |
| Control | A run where the right answer is known in advance, used to test the method. |
| Conductor (modulus) | A whole number that belongs to each L-function (for zeta it is 1). Cut-offs are compared after dividing by it. |
| Off the line / bad zero | A zero that does not lie on the famous line. True L-functions should have none; fake ones have some. |
| Second order | A smaller correction that comes from the squares of the zero shifts. |
| Hold-out | Data that a method is not allowed to see while it is fitted, used to test it honestly afterwards. |
| Window | The short segment, of length ln c, on which the Connes method works. |
| Lowest state (ground state) | The vector that belongs to the lowest eigenvalue of the Connes matrix. Its frequency picture is a function F(t). The zeros of F are the zeros that the method gives out. |
| Riemann's function Xi | A classical function whose zeros are exactly the zeta zeros. |
| Prolate function ("the guess") | A classical function that is as concentrated as possible in position and in frequency at the same time. Connes and co-authors use one as an approximation of the lowest state. These functions are numbered by an index n = 0, 1, 2, ...; the lowest state of zeta goes with n = 4. |
| Ring position | With no primes, the levels of the method are equally spaced: 2 pi j / ln c for j = 0, 1, 2, ... (a wave that runs round a ring of length ln c). We say where a zero sits by counting in these spacings. |
| 4 pi c, "the end of the method" | The height up to which the zeros of the lowest state are zeta zeros. Above it they are not. |
| False zero | A zero of F that is not a zeta zero. |
| Dirichlet character | The periodic sign pattern that defines an L-function. It is called even if the pattern reads the same backwards, and odd if it changes sign. |
| Matrix size N | How many basic waves ("ring modes") the Connes matrix keeps. |

---

## 8. Where everything is

```
zeta-valley/
  START_HERE.md     this page
  README.md         a longer plain-language tour, experiment by experiment, with tables and pictures
  FINDINGS.md       the lab log: every finding with numbers, what went wrong, limits
  writeup/          drafts of the papers (PDF and LaTeX)
  experiments/      one or more scripts per experiment
  results/expN/     numbers (json), pictures (png), logs, technical notes
  src/zv/           the library the scripts use
  data/             the zeros (computed here)
  papers/           papers by others that were read (not in the online repository: their copyright)
  results/reviews/  the stored critical review (valley paper)
  writeup/novelty_*.md, reference_check.md   literature searches: what is new and what is not
  tools/            memguard.py (memory guard: stops only the project's own jobs when memory gets short),
                    memcheck.py (is there room for a large job?), scrub_paths.py (removes machine paths before publishing)
  writeup/exp26_report.md ... exp31_report.md   detailed reports of experiments 26 to 31
  writeup/phase3_proofs.md                      the theory report: what is proved, what is checked, what is open
  writeup/lit_check_exp26_30.md, lit_update_dec17.md, lit_update_dec24.md, quote_check_phase2.md
                                                searches for earlier work and the quotation check (phases 2 and 3)
  writeup/noteD_referee_report.md               the critical review of the draft note on the factor law
  results/exp25/, results/exp25_theory/         certified large runs; scripts and outputs of the theory report
```

To run any experiment again (from this folder):

```
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
PYTHONPATH=src .venv/bin/python experiments/exp1_reproduce.py
```

Each script says at its top what it does, how long it takes and where the output goes.

A good reading order: this page, then [README.md](README.md), then the paper you care about, then [FINDINGS.md](FINDINGS.md) for the details.

---

## 9. The papers

After the reviews the old paper on primes was split in two, because it held two different stories.

| Draft | Pages | For whom | Content |
|---|---|---|---|
| [paperA_valley.pdf](writeup/paperA_valley.pdf) | 23 | Physicists (quantum chaos) | The valley: experiments 1, 2, 5, 7, 7b, 7c, 10, 12 |
| [paperB1_primesums.pdf](writeup/paperB1_primesums.pdf) | 23 | Number theorists | Paper I. Zeros from prime sums: the one curve, its prediction and formula, better weights, other functions. Experiments 6, 6c to 6e, 13, 15, 16 |
| [paperB2_weilform.pdf](writeup/paperB2_weilform.pdf) | 27 | Number theorists, computational mathematicians | Paper II. The Connes matrix: certified computation, matrix size, fake zetas, sensitivity. Experiments 3, 4, 11, 14, 17. Revised on 25 December 2026: it now gives the credit for the matrix size rule and for the earlier work on the fake zeta (section 5) |
| [noteC_symbolic.pdf](writeup/noteC_symbolic.pdf) | 9 | Machine-learning-for-science readers | Formula search against classical fits, with controls: experiments 8, 8b |
| [noteD_factor_law.pdf](writeup/noteD_factor_law.pdf) | 14 (draft of 24 December) | Mathematicians and mathematical physicists who know the paper of Connes, Consani and Moscovici | Draft note on the factor law (section 4, block E): experiment 24 and the literature update. It is being revised on 25 December 2026 after a critical review ([noteD_referee_report.md](writeup/noteD_referee_report.md): 5 points that must be fixed). Until the revision is finished, the PDF can still hold statements that section 5 lists as corrected |
| [paperB_primes.pdf](writeup/paperB_primes.pdf) | 14 | Nobody | The old combined draft. Kept for the record only. It contains claims that were later corrected |

They are drafts. Open points are listed in section 10.

---

## 10. Status and open points

Status on 25 December 2026: all experiments in the table of section 3 are finished and logged (the runs at cut-off 100 and 90 of experiment 31 finished on 25 December; the first-zero predictions held at both, the last-good-zero prediction at 100 missed by five zeros). Paper II was revised on 25 December 2026 (credit for the matrix size rule and for the earlier work on the fake zeta). Experiment 32 (matrix size: false plateaus, the common curve, the primes in the matrix size) was done on 25 December 2026; three predictions written down before a run failed in this period and are logged as failed, the others held. The note on the factor law is being revised after its critical review and does not yet contain experiment 32.

Not done yet, in order of importance:

1. **A specialist has not read any of it.** This is still the most important open point. The claims marked "to our knowledge new" or "not found" rest on searches (the web, arXiv, rStation, Zenodo, GitHub), not on an expert and not on the professional databases (MathSciNet, zbMATH). In December these searches found, more than once, earlier public work that our first searches had missed (section 5).
2. **The step from the guess to the true lowest state is not proved by anyone.** Everything that is proved in section 4, block E is about the guess (the prolate functions). For the true lowest state of the Connes method we have measurements only.
3. **The true lowest state has one extra factor with no formula.** (What it is, is now clear: a small part of the "level 8" state mixed into the guess, first seen by Luekens in November 2026 at small matrices. A direct calculation gets its size right to within 6 to 25%. Its shape is pinned down to 1% in one run only.) Two independent measurements give the same thing: an excess of the index of about 0.65 to 0.8, or a number kappa of about 5e-4. It does not get smaller when the cut-off grows. The theory report calls this the main open point of the law.
4. **The rest of the level formula.** Above the end of the method, a small part of the level positions is not derived: far above the end it is 0.07 ± 0.01 of a ring spacing on average, where a prediction made from Botha's edge law gives 0.04 to 0.06. So it is only partly explained.
5. **Cut-off 100 is done, larger matrices are not.** The run at cut-off 100 met one prediction (11642.5 predicted for "error of the first zero / lowest eigenvalue", 11649.7 measured, 0.06% apart) and missed another (the last zero the method still gets right: predicted number 840, found number 835). A third prediction, for cut-off 90, was put on GitHub before that run and held: 11545 from the formula, "about 11552" expected, 11552.8 measured. The short formula for the last good zero is 4 to 6 zeros too high at all four large cut-offs (64, 80, 90, 100), so that miss is a real weakness of the short formula, not bad luck. But it uses the smallest useful matrix. A sharp test of the extra factor needs much larger matrices at cut-offs of 30 and more, which this machine cannot hold in memory.
6. **Three preprints that a machine could not read.** The preprints of Durmagambetov on Preprints.org (the first hint for experiment 24 came from the abstract of one of them, 202611.2691) could not be opened by a program, because the site refuses automated reading. We know only the abstracts. A person has to open them in a browser.
7. **The proofs are not refereed.** The proofs of phase 3 (`writeup/phase3_proofs.md`) were written with an AI helper; some steps were checked again by numbers; no mathematician has read them. In the same way, the formula of experiment 13 is derived, but one correction in it is an argument, not a proof.
8. **The papers can be behind the log.** The note on the factor law is being corrected (5 points that must be fixed; the review found ten references still marked CHECK, and three of these need a person). Until its PDF is built again, it can still hold statements that section 5 lists as corrected. Paper II was corrected on 25 December 2026. The other drafts were written before phases 2 and 3.
9. **Some papers by others were not read in full.** Six 2026 preprints close to Paper II were read only as abstracts. A few references in Paper I are cited second-hand and marked CHECK in the source. About 60 rStation papers that mention the fake zeta (Davenport-Heilbronn) were not read.
10. **Old papers that could not be opened.** The formula behind the fine structure (experiment 15) is a 1982 theorem of Fujii. The original papers could not be opened; we know them through a 2025 paper that quotes them. They must be read in the original. Report: `writeup/novelty_exp12_exp15.md`.
11. **No theory** for some observed rules: the early detection of zeros far from the line (experiment 14); the missing 15 to 25% in the two-prime bumps (experiment 12); and, in block E, the size of the lowest eigenvalue against its classical reference value (7.06 to 9.4 at cut-offs 5 to 20), the common curve along which it settles when the matrix grows, and the shape of the small extra factor of the true state. The matrix size rule is no longer on this list: it has a simple reason (section 4, block C) and was published by Luekens before us.
12. The code is public at https://github.com/NeerajREDDYY/zeta-valley. Nothing is open here.
13. Smaller things that were planned and not run are listed under "Limits" in each section of [FINDINGS.md](FINDINGS.md).
