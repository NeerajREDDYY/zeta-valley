# What we found on 30 and 31 December 2026

This page is the short, plain summary of the work session of 30 and 31 December. The full details, with every number, are in [FINDINGS.md](FINDINGS.md) (entries F34.1 to F34.18). The page for the session before is [RESULTS_DEC25.md](RESULTS_DEC25.md). The guide for new readers is [START_HERE.md](START_HERE.md).

Words used here:

- **The method** is the method of Connes, Consani and Moscovici. It builds a matrix from the primes below a number c (the **cut-off**) and gets the zeros of the Riemann zeta function from the matrix.
- **The curve** is the lowest eigenvalue of that matrix, followed while the cut-off grows. (We look at its logarithm.)
- **A bend** is a sharp turn of the curve just below a whole number k. It always has the same shape: a wave that gets faster and faster and stops at k. We found the bends on 25 December.
- **The term of k**: when the cut-off passes a whole number k, one new piece enters the matrix. For zeta this happens only at primes and their powers.
- **A function without a prime product**: zeta can be written as a product over the primes. Some close relatives of zeta have the same mirror symmetry (the "functional equation") but cannot be written this way. In their matrix a new piece enters at almost every whole number, also at mixed numbers like 14 or 21.
- **b(k)**, "the coefficient of ln f at k": write the logarithm of the function as a sum of terms, one for each whole number. b(k) is the number in front of the term of k. It is also the weight of the piece that enters the matrix at k (divided by ln k). For zeta, b(k) is 1 for a prime, 1/2 for a square of a prime, 1/3 for a cube, and 0 for a mixed number.
- **Registered** means: the prediction was written into the log and pushed to GitHub before the data were read.

Every finding has a label: **known** (others published it first), **partly known**, **ours** (we did not find it in searches of arXiv, Zenodo, rStation, MathOverflow and others; this is not a guarantee), or **open** (nobody knows).

---

## 1. The main result in short

On 25 December we saw: the curve bends fully below a prime, half as much below the square of a prime, a third below a cube, and almost not at all below a mixed number such as 6 or 10. Two different rules could be behind this:

- **"Kind"**: the bend depends on what kind of number k is (prime, power, mixed).
- **"Log"**: the bend is as strong as b(k), the weight of the piece that is about to enter at k.

For zeta and its simplest relatives the two rules say the same thing, so they cannot be told apart there. In functions without a prime product they say very different things. So we tested the Davenport-Heilbronn function (the best known function of this kind), a family that moves away from a true relative of zeta step by step (a "dial"), and two more functions.

**The answer is "log".** The bend below k follows b(k):

- Below the mixed numbers 14 and 21 of the Davenport-Heilbronn function, where b is about 1, the curve bends fully, like below a prime.
- Below 12 and 18 of the same function, where b is negative, the bend is turned over.
- Below 8, 22 and 24, where b is about 0, there is no bend.
- In a function at modulus 13 the rule asks, below 33 and below 46, for a bend about three times as strong as the function's own wave formula gives. It is there: 2.3 times and 3.1 times.
- Wherever the rule asks for a reversed bend (14 windows in 8 functions), the bend is reversed. How strong a reversed bend is, the rule does not give well (see point 4c).
- On the dial, the numbers stay the same kind (20, 22, 24, 30 are always mixed numbers), but b(k) changes with the dial, and the bends change with it, step by step: they grow from nothing to a full bend below 20 and 22, they turn over below 18, 24 and 30, and they stay away below 26, where b is zero for every setting of the dial.

In the dial test, where the way of measuring was fixed before any data existed, 18 of 19 windows agree with the rule, and measured and predicted values go together almost perfectly (correlation 0.995). Over all the functions without a prime product, 40 of 48 windows agree with "log" to within 0.3 of a full bend, and predicted and measured values have the correlation 0.97.

**In plain words:** just below k the matrix does not yet contain the piece of k. Still the curve already shows, by the strength and the direction of its bend, what weight that piece is going to have. This holds for relatives of zeta with and without a prime product. The old rule (primes bend, mixed numbers do not) is the special case for zeta.

That the pieces below k fix the piece of k is known in other forms (for example: if the piece of a prime is left out, the matrix soon stops being positive; Connes and Consani 2021). What we did not find anywhere: that this shows as a bend of a fixed shape below k, with a strength equal to b(k), and the test on functions without a prime product. There is **no proof and no derivation**. It is a careful numerical observation.

## 2. What was found, point by point

| # | Finding | In plain words | How sure | Whose |
|---|---|---|---|---|
| 1 | A test that can tell "kind" from "log" | Functions with the mirror symmetry but without a prime product have b(k) different from the kind of k. Tables of what each rule predicts were made before any run. | Design; tables checked a second way (point 11) | ours |
| 2 | Davenport-Heilbronn function, 15 windows | Full bends below 14 and 21, reversed bends below 12 and 18, none below 8, 22, 24, about half below 16. With the simple measure 7 of 9 windows are within 0.3 of "log" (correlation 0.975); "kind" fits 3, "all" fits 2. | Observed. Caution: of the four statements registered first, two held and two failed by the letter, because the first measure was faulty (section 3). The simple measure was chosen after a first look. | ours |
| 3 | The dial at modulus 7, 38 windows | Measure fixed in advance. Six registered statements: five held, one "partly" (missed by 0.02 at one point). 18 of 19 windows within 0.3 of "log"; correlation 0.995. | Registered and held. One family, one matrix size. | ours |
| 4 | Two more functions without a prime product (moduli 13 and 11), 17 windows | Modulus 11: all 4 windows agree with "log"; the other two rules miss all 4. Modulus 13: 5 of 7 agree. Below 33 the rule asked for a bend more than twice as strong as the function's own formula gives, and it is there (2.3 times; predicted 3.1). Two misses: below 42 the bend is turned over as predicted but is too weak; below 35 a bend shows where none was predicted (the simple measure is weak there, because the function's own coefficient is small; a finer reading explains it by the next whole numbers). | Registered. Modulus 11: held. Modulus 13: two statements held, one partly, one failed by the letter. | ours |
| 4b | A second batch for the modulus 13 function, on nine new numbers (44 to 53) | Made to test the weak points of point 4 again. All five registered statements held: a bend 3.1 times the formula's below 46 (predicted 3.08), no bend below 50 although the function's own coefficient there is large, three more values within 0.15 of the rule, and the same result with a larger matrix. | Registered; all held. | ours |
| 4c | A third batch: how strong are reversed bends? Four new windows in three functions (two of them new) | All four bends are reversed, as the rule says. But their strength is 0.2 to 1.2 times what the rule gives. I had registered that it would be 0.5 to 1.0 times, and a finer formula; both failed. | Registered: one statement held, two failed. | ours |
| 5 | Check with a larger matrix (Davenport-Heilbronn, 5 windows, size 450 instead of 320) | The five values change by at most 0.03. The full bend below the mixed number 21 and the missing bends below 22 and 24 are the same with the larger matrix. | Registered; all three statements held. | ours |
| 6 | Our wave formula, sorted by whole numbers | The formula of 25 December is a sum of waves, one for each number n. The same sum can be written as one "chirp" for each whole number k: a wave that speeds up and stops at k. Below k, this one chirp is 96 to 103 per cent of the formula's bend. So "the bend below k" is one clean piece, and the rule says: its weight is b(k). | A fact about our own formula (simple mathematics, checked by numbers). Not a statement about the matrix. | ours |
| 7 | The rule in numbers, 94 windows together | measured weight = 0.39 × (b(k) + 0.11 × a(k)), where a(k) is the function's own coefficient. What is left over is about one sixth of a prime's bend. The small second part (0.11 × a(k)) is only a fit over many windows; the test of point 4c showed that it does not predict single windows. The shape agrees too: where the rule says "reversed", the measured curve is the same curve turned over. | Explored after the data were read. | ours |
| 8 | The rule holds in every part of the stretch below k | I expected the far part of the stretch to behave like the ordinary waves (which follow a(k), not b(k)). It does not: also the far quarter follows b(k). | Explored; my guess was wrong. | ours |
| 9 | Small things the rule does not explain | A small bend is left below mixed numbers of zeta (about 0.03 to 0.3 of a prime's bend). Powers of primes bend a little more than 1/j. The common factor 0.39 is not understood, and it is larger far from k (0.62) than near k (0.38). | Observed. | open |
| 10 | Search for earlier work | Not found: the rule, the sizes below k, the shape, any test of this kind. Closest: H. Ikonen (28 December 2026) saw the slope of a neighbouring quantity fall just below 2, 3, 4, 5, "with no explanation". The picture "the matrix on a window is an extension problem" that I had in mind as an idea is already worked out by M. Suzuki (2026). | A helper searched; we did not read the sources ourselves. | partly known / ours |
| 11 | Check of the prediction tables | The numbers b(k) were computed a second way (directly from ln f) for all six functions. They agree. | Checked. | - |

## 3. Corrections we had to make (honest list)

1. **Two of my first four registered statements failed by the letter** (Davenport-Heilbronn function). The reason is my own measure: it fits two curves at once, and in many windows these two curves are almost the same curve, so the fit jumps. I wrote this down before reading the outcome, and I replaced the measure by a simpler one (a plain projection, nothing fitted). For the Davenport-Heilbronn function the simple measure was chosen after a first look, so that result counts as exploration. For the dial and the later tests it was fixed in advance.
2. **The same weakness touches some numbers of 25 December.** The fitted numbers are sound for zeta. For some windows of the relatives mod 4 and mod 5 they should not be read one by one. Read again with the simple measure, the 25 December result stands: about 1/2 below squares, about 1/3 below cubes, little below mixed numbers.
3. **One dial statement was missed by a hair**: below 22 the bend at the start of the dial is 0.32, and I had allowed at most 0.30.
4. **A guess of mine was wrong**: I expected the far part of the stretch below k to follow a(k). It follows b(k) as well (point 8).
5. **An idea I had noted as possibly new is known**: the matrix on a window as an "extension problem", where a lowest eigenvalue of zero means only one continuation is possible (Suzuki 2026, with older work of Krein and Langer). Also, "a tiny eigenvalue means the next piece is almost fixed" is not automatic; a step is missing, in the literature and with us.
6. **A wording of 25 December needs a change**: someone else has now described a fall of slope below 2, 3, 4 and 5 in a neighbouring quantity (Ikonen, 28 December, three days after our entry was pushed).
7. **One registered statement on the modulus 13 function failed by the letter, and one held only partly.** A reversed bend had the right direction but only a quarter of the predicted strength (the limit asked for more). And one window showed a bend where none was predicted. I then guessed that reversed bends are always weaker than the rule by a fixed factor, and registered this for four new windows. It failed: the direction was right in all four, but the strength was 0.2 to 1.2 times the rule (point 4c).
8. **Machine.** My memory guard stopped eight of my own jobs: seven in the first minutes (its limit was set for a day with more free memory) and one at 21:42 (my own analysis job pushed my jobs over my own limit). All were run again; nothing was lost. The Mac went to sleep at 18:28 and my runs stood still for two hours, because I had not switched on "stay awake". None of your programs was touched, and the machine did not restart.

## 4. What is still open

- **Why?** There is no derivation of the rule. This is the main open point.
- The common factor 0.39, and why it falls from 0.62 to 0.38 towards k.
- How strong reversed bends are. Their direction always fits the rule; their strength does not fit it well.
- Functions whose coefficients do not repeat. Every function tested here has coefficients that repeat with a period smaller than k.
- Whether there really is a small part that goes with the function's own coefficient a(k). The fit over many windows says about one tenth; single windows do not confirm it.
- Larger cut-offs. The windows here go up to 43. The needed matrix size grows fast with the cut-off.
- Other relatives: complex characters, and functions of higher degree.
- Whether the bend can be used the other way round: to read off from the curve below k alone what the next piece must be. For most numbers tested this works (40 of 48 windows within 0.3 of a full bend). For reversed bends only the direction is reliable.

## 5. What this says about the "object"

If there is an object behind the zeros, this is one more thing we now know about how it behaves: **it is rigid.** The pieces up to k - 1 already fix how strong the piece of k must be, and the curve shows this before the piece arrives. The strength is not about primes as such. It is about the weight of the piece in the logarithm of the function. For zeta these weights sit on the primes and their powers; that is why the primes looked special on 25 December. This is a statement about the matrix of the method. It does not prove anything about the zeros.

## 6. Picture

![measured bend against the rule](results/exp34/fig_log_rule.png)

Each point is one window. Left to right: what the rule "log" predicts. Bottom to top: what was measured. Points on the line agree with the rule. The colours and shapes are the different groups of functions.

## 7. Things only a person can do

1. Read H. Ikonen, "The echo of primes" (Zenodo, record 25701475), Appendix C.5 and D. It is the closest earlier sighting, and a write-up must cite it correctly.
2. Read the manuscript 202611.2692 on Preprints.org ("How rigidly Weil positivity on a finite window fixes the weights of the primes"). The site refuses automated access, so the helper could not open it.
3. Before citing Krein's uniqueness criterion, read it in the original (Krein 1940, or Krein and Langer 2014).
4. Search MathSciNet or zbMATH (they need a login).
5. Decide whether to show the note to a specialist. A good first question to ask: "Is it known that the lowest eigenvalue of the truncated Weil form bends below a cut-off k in proportion to the coefficient of k^-s in log L?"

## 8. Where things are

- Log with every number: [FINDINGS.md](FINDINGS.md), heading "Experiment 34".
- Research note for specialists: [writeup/noteF_bends.pdf](writeup/noteF_bends.pdf), sources of its numbers: [writeup/noteF_sources.md](writeup/noteF_sources.md).
- Search for earlier work: [writeup/lit_check_exp34.md](writeup/lit_check_exp34.md).
- Scripts: `experiments/exp34_dh_bends.py`, `exp34b_dial.py`, `exp34c_family_bends.py`, `exp34d_fig.py`, `exp34e_blaw.py`, `exp34f_size_check.py`; job queue for days with little memory: `tools/jobqueue.py`.
- Data and outcomes: `results/exp34/`.

## 9. Status line

Status on 31 December 2026, 03:00: all runs of experiment 34 are finished and logged (F34.1 to F34.18): 89 windows (6 of them run a second time with a larger matrix), 1,805 certified runs in all, every lowest state simple and even. 26 statements were registered before their data were read: 19 held, 2 held partly, 5 failed by the letter (2 because of the faulty first measure, 1 reversed bend that was too weak, 2 about the strength of reversed bends). Nothing is proved or derived. The note for specialists is a draft; no specialist has read it.
