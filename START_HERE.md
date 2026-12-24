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
| Machine learning | It finds a few primes and nothing new. Classical methods do far better on the same data. |

Everything is numerical. Nothing here is a proof.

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
| 3 | Reproduce the Connes method (zeros from a handful of primes) | Reproduction, plus a rule for the matrix size |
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
| 14 | A whole family of fake zetas, from true to fake | New (to our knowledge) |
| 15 | The error curve for 15 more sets of functions (190,000 zeros) | New |
| 18 | The Connes operator drawn as an "object": a ring plus one term made from primes; how many zeros it gets right | Picture of known work, plus a count that is ours |
| 19 | What the Connes object tends to (Riemann's own bump), and how the uncertainty principle sets its key number | Mostly a confirmation of a November 2026 paper by Connes and co-authors; a few small points are ours |
| 20 | Could the Connes system be a real physical thing? Primes as hops, energy as brightness at the zeros, and what random errors do | Checks of known theorems, plus a robustness test that is ours |
| 21 | The uncertain environment: small random errors in the primes, fully random primes, and averaging over many imperfect copies | A counting rule for false lines and the melting back to the plain ring were not found elsewhere; that single wrong primes spoil the zeros is known (Bieg, Blum, Joubert) |
| 22 | The whole system as one landscape made from the primes, and a simulated laser cavity with a slit and a prime mask | The cavity shows the first 8 zeros. The landscape formula is known (Zhu 2026, CCM); other optical designs for the zeros exist (Papanokechi 2026), but none for this system |
| 23 | What a real device must keep (sharp slit, weak mask, every prime power), and how far up it shows the zeros | Every zero below height 2 pi c and none above: 1,412 of 1,412 at cut-off 300. That the whole near-zero sector shares these zeros is mostly known (ACL, Joubert); the recipe with tolerances is ours |
| 24 | One curve, g(x) = 2 pi (x arcsin x + sqrt(1 - x^2) - 1), for the shape of the lowest state, the error of every zero, and the end of the method at height 4 pi c | Matches our data to 4-5 digits and nine published numbers of Connes's group to 0.05 digit. The curve itself was already public as a conjecture (rStation papers 80 and 81, October 2026); the derivation from prolate functions, the next term and the constant are ours as far as we found |
| 7b, 7c, 16, 17, 8b | Checks and corrections after a critical review of each draft; 7c is a valley from 100,000 zeros | Corrections |

(There is no experiment 9: that number was used for the write-up.)

**How the results were checked.** After the first drafts were written, each one was given to an independent reviewer (an AI helper with no stake in the result) with the order "find what is wrong". They found real mistakes. Every one was then tested with new runs, and the claims were corrected, weakened or withdrawn. The review of the valley paper is stored in `results/reviews/`; what the other reviews found is written in the log ([FINDINGS.md](FINDINGS.md)) in the sections of experiments 16, 17 and 8b, and every correction is listed there under "What was wrong before". Section 5 lists the most important ones. We think this is the most trustworthy part of the project.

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
| Matrix size rule | The matrix must have a size of about 2 × cut-off × ln(cut-off). The rule was found at small cut-offs and then predicted the size needed at cut-off 100 correctly. | High. No explanation yet | To our knowledge yes |
| Accuracy is not the fingerprint | A "fake zeta" with zeros off the line gets the same accuracy at small cut-off. | Very high | To our knowledge yes |
| Positivity is the fingerprint | For true functions a key number (the lowest eigenvalue) stays positive. For the fake zeta it turns negative at cut-off 30.57. | Proved for "negative from 30.5722 on" at fixed matrix size | That it turns negative: known (two 2026 preprints by others). The exact place: ours |
| One group of zeros is guilty | An exact formula splits the key number into one amount per zero. The first four zeros off the line cause the sign change, nothing else. | High | To our knowledge yes |
| A family of fakes | With a dial from "true" to "fake" (39 fakes proved negative): there is no single rule for when the matrix catches a fake. Below its critical cut-off a fake looks perfectly healthy. A bad zero very close to the line is caught only a little later. | High for the numbers; no theory | To our knowledge yes |
| Positivity is very sharp, but not only for primes | At cut-off 13 the number turns negative if the weight of the prime 2 is too large by 7 parts in 10⁵⁸. A control showed that the non-prime parts of the matrix are pinned even more sharply. | Very high | The sharpness is known (Connes and Consani 2023; a November 2026 preprint). The control is ours |

### D. Machine learning

| Finding | In plain words | How sure | New? |
|---|---|---|---|
| Formula search finds little | From 1000 zeros, one formula holds 2 to 8 of the 47 prime powers; ten formulas in a row hold 22. It passes its controls. It finds nothing beyond primes. | High (118 runs, rules fixed before the runs) | Negative result |
| Classical methods win | A plain least-squares fit of waves finds 41 on the same data in under a minute. Fourier analysis finds 47 of 47 from 10,000 zeros. | High | The methods are classical; the fair comparison is ours |

---

## 5. What we do NOT claim, and what we took back

- We did **not** prove anything about the Riemann hypothesis. Every statement is about a finite number of computed zeros.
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
| Cut-off (X or c) | The largest prime used. |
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
| [paperB2_weilform.pdf](writeup/paperB2_weilform.pdf) | 25 | Number theorists, computational mathematicians | Paper II. The Connes matrix: certified computation, matrix size, fake zetas, sensitivity. Experiments 3, 4, 11, 14, 17 |
| [noteC_symbolic.pdf](writeup/noteC_symbolic.pdf) | 9 | Machine-learning-for-science readers | Formula search against classical fits, with controls: experiments 8, 8b |
| [paperB_primes.pdf](writeup/paperB_primes.pdf) | 14 | Nobody | The old combined draft. Kept for the record only. It contains claims that were later corrected |

They are drafts. Open points are listed in section 10.

---

## 10. Status and open points

Status on 7 December 2026: all experiments in the table of section 3 are finished and logged (three long check runs of experiment 19 were still going). The four drafts compile and contain the corrected numbers.

Not done yet, in order of importance:

1. **A specialist has not read any of it.** This is the most important open point. The claims marked "to our knowledge new" rest on web searches, not on an expert and not on the professional databases (MathSciNet, zbMATH).
2. **Some papers by others were not read in full.** Six 2026 preprints close to Paper II were read only as abstracts. A few references in Paper I are cited second-hand and marked CHECK in the source.
3. **Old papers that could not be opened.** The formula behind the fine structure (experiment 15) is a 1982 theorem of Fujii. His papers could not be opened; we know them through a 2025 paper that quotes them. They must be read in the original. Report: `writeup/novelty_exp12_exp15.md`.
4. The code is public at https://github.com/NeerajREDDYY/zeta-valley. Nothing is open here.
5. **No theory** for two observed rules: the early detection of zeros far from the line (experiment 14), and the missing 15 to 25% in the two-prime bumps (experiment 12). The third one, the matrix size rule (2 × cut-off × ln cut-off), now has a partial explanation (experiment 19), and a similar rule was published by others in November 2026.
6. **No proof anywhere.** The formula of experiment 13 is derived, but one correction in it is an argument, not a proof.
7. Smaller things that were planned and not run are listed under "Limits" in each section of [FINDINGS.md](FINDINGS.md).
