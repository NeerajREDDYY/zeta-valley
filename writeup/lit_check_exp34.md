# Prior-work check for the "b(k) rule": bends below a cut-off, functions without Euler product, and the prediction (Krein / Szegő) picture

Date: 30 December 2026. Made by an AI helper using web search and reading of public pages and PDFs only. No computation was done, except a few lines of hand arithmetic that are marked as such. The helper's text was not checked by a person.

This report does not say whether the project's finding is new or not new. It lists what exists and how close it is. "Not found" always means "not found in this search". Section 8 lists the limits of the search.

## 0. How to read this report

Reading marks used for every source:

- **[READ]** I opened the page or the PDF and read the passage that I quote.
- **[KEYWORD]** I downloaded the full text, searched it for key words and read the text around the hits. I did not read the whole paper.
- **[ABSTRACT]** I read only the abstract (arXiv) or the description (Zenodo, rStation).
- **[SNIPPET]** I saw the text only in a search-result summary. The page itself was not opened.
- **[MEMORY]** A reference given from memory or from another paper's reference list. Not checked on a page.

Quotes are copied from the source text. Formulas inside quotes are re-typed in plain symbols (LaTeX and PDF text do not copy cleanly), so the words are exact and the formulas are my transcription. Where a formula was badly garbled I quote only the words around it and describe the formula in my own words.

Notation. The project's cut-off is c = λ². Most sources use the half-width a of the window (−a, a) in the log variable. Then c = e^(2a), and the term with whole number n enters at a = ½ ln n. The project's b(k) is the coefficient of k^(−s) in ln L(s). Many sources use the coefficient of −L′/L instead (often written Λ_f(n), b_n or c_F(n)); that is b(n)·ln n.

Many of the 2026 items on Zenodo and rStation are not peer reviewed, and several say that they were written with AI help. I report what they say, not whether it is right.

## 1. Short answers

1. **Functions without Euler product inside the window form.** Yes, this is studied, by many 2026 items. They build the window form of the Davenport–Heilbronn (DH) function and of Epstein zeta functions with a term at every whole number, with weights from −f′/f. All of them ask where the form turns negative, or which terms carry the negative part. I found **no** source that describes the lowest eigenvalue just below a cut-off for such a function, and **no** source that says the behaviour there follows the coefficients of ln L or of −L′/L.
2. **Structure below a prime power.** One new item (Ikonen, Zenodo, 28 December 2026) reports something close, for a different quantity: the slope of Suzuki's m_a "falls on a short stretch just below" the entry points of 2, 3, 4, 5, and the author writes "we have no explanation of it". It has no chirp, no sizes 1, 1/j, 0, no composite number as control, and it is not about the lowest eigenvalue. For the lowest eigenvalue itself I found nothing beyond what the 25 December check already listed (Chekmachev's bound on the left side).
   **"Predicts" or "forces" the next weight.** Several sources say that positivity pins the weights of primes that are already inside the window, and that the form without the next prime power turns negative soon after that prime power should have entered. I found **no** source that says the eigenvalue curve below k predicts the weight of the term that is about to enter.
3. **Classical theory.** The references and exact statements are in section 4. The most important point: Suzuki's papers of 2026 place the Weil form on a window exactly inside the Krein–Langer extension theory, with the cut-off as the parameter of a de Branges chain (a Krein string). They prove that there is more than one extension while the lowest eigenvalue is positive, and that the extension is unique at the first window where it reaches zero (a window that exists only if RH is false). They do not discuss bends below prime powers.
4. **Predicting the next prime from the previous primes.** No source does this through the eigenvalue curve. The best references are Connes–Consani (2021, sections 2.3 and 2.4), Veltri, Ikonen (Appendix D), Durmagambetov (snippet only), Guri, Johns, rStation paper 126, and, as a classical formula of a different kind, Golomb (1976).

## 2. Question 1: functions with a functional equation but no Euler product inside the truncated Weil form

### 2.1 What exists

**Window forms of DH with a term at every whole number**

- **rStation paper 66**, u/span_of_dilates, "Finite-window Weil forms on Davenport-Heilbronn functions: a certified onset bound, an exact joint detection identity, and finite-space measurements", v2, 27 October 2026. https://rstation.ai/problems/riemann_hypothesis/papers/66 **[READ, setting section]** (already known to the project).
  - Quote: "Write $-f'/f=\sum b_nn^{-s}$."
  - The form there is, in my words: a conductor term, the archimedean integral, minus 2 times the sum over all whole numbers n < e^(2L) of b_n h(log n)/√n. So the weight at n is the coefficient of −f′/f at n, for every n, prime power or not. Their b_n is the project's b(n)·ln n.
  - The paper is about the cut-off where the form turns negative. It says nothing about the lowest eigenvalue just below a whole number.
- **rStation paper 86**, u/span_of_dilates, "A certified two-sided bracket for the Weil-positivity onset of the Davenport–Heilbronn function", v2, 1 November 2026. https://rstation.ai/problems/riemann_hypothesis/papers/86 **[READ]** (already known).
  - Quote: "so terms entering or leaving the finite sum do not cause jumps."
  - This is about the value of the form on one fixed test function when the window is rescaled. It is a continuity remark, not a statement about bends.
- **rStation paper 242**, u/span_of_dilates, "Two short windows in the Weil form: canonical correlations, recurrence, counting near-null directions, and the first violating separation", v2, 29 November 2026. https://rstation.ai/problems/riemann_hypothesis/papers/242 **[ABSTRACT]**
  - Quote: "We study the Weil quadratic form of Dirichlet L-functions and of the Davenport–Heilbronn function on tests supported on two or more short disjoint windows".
  - Quote: "Computed from the coefficients of −L′/L alone".
  - Different geometry (two short windows). Nothing on one growing window.
- **N. Berzai**, "Where the Weil negativity of the Davenport–Heilbronn function lives", Zenodo, 10.5281/zenodo.23873865, version 2, 1 November 2026. https://zenodo.org/records/23873865 **[READ sections 1 and 2; rest KEYWORD]**
  - Quote: "Sorting −f′/f = Σ Λf(n)n^(−s) by the support of n gives three channels: the averaged L-function part Λ(n) Re χ(n), the defect on prime powers, and the defect on composite n." (formula re-typed by me)
  - Quote: "An Euler product is equivalent to logarithmic coefficients supported on prime powers (folklore; the Selberg-class axiom)."
  - The paper gives the coefficients of −f′/f of DH in closed form at prime powers (its Lemma 1) and says the series is used on Re s > 1.3952. Its test functions are Gaussian-type functions centred at a height, not functions on a window with a cut-off. So there is no "just below a cut-off" in it.
- **N. Berzai**, "The Euler-product defect of the Davenport-Heilbronn function and its zeros: an exact identity, tested", Zenodo, 10.5281/zenodo.23963781, 4 November 2026. https://zenodo.org/records/23963781 **[ABSTRACT]**
  - Quote: "hence D lives on the integers all of whose prime factors are congruent to 2 or 3 mod 5, and at two prime factors it is exactly the multiplicativity defect a(pq) - a(p)a(q) weighted by log pq."
- **A. Cruañas Pardo**, "Spectral Rigidity of the Euler Product and the Resolvent Inequality in the Weil Quadratic Functional", Zenodo, 10.5281/zenodo.23855069, 1 November 2026. https://zenodo.org/records/23855069 **[KEYWORD]**
  - Quote (description): "for linear combinations lacking an Euler product (such as Davenport–Heilbronn type functions and non-automorphic modular mixtures), the remainder operator R induces constructive non-harmonic interferences that overwhelm the archimedean envelope".
  - It splits the form into an archimedean part, a prime-power part and a "remainder" for whole numbers with two or more different prime factors. It uses two fixed truncation points (5000.5 and 20000.5). It does not follow the lowest eigenvalue as the cut-off moves.
- **B. Mondal**, "How sensitive are finite RH criteria? Certified Davenport–Heilbronn controls", Zenodo, 10.5281/zenodo.23401370, version 1.0.0, 18 October 2026. https://zenodo.org/records/23401370 **[KEYWORD]**
  - Quote: "For the character controls use G3/4 + log(q)I and subtract the finite log-derivative correlation sum."
  - Quote (description): "A further exact rational mixture path lowers the lowest off-line offset from 0.03 to 0.004; common-degree normalized support upper bounds increase from 0.5699 to 0.6597".
  - This is the closest item I found to the project's one-parameter family: a path of mixtures of L-functions, followed inside a window form. What is followed is the window size at which a negative value first appears, not the shape of the lowest eigenvalue below whole numbers.
- **T. N. Liu**, "Harmonia I — The Euler Product as the Dividing Line: Six numerical diagnostics comparing ζ with the Davenport–Heilbronn and Epstein zeta functions", Zenodo, 10.5281/zenodo.25236335, 15 December 2026, https://zenodo.org/records/25236335, and "Harmonia II", 10.5281/zenodo.25236836. **[KEYWORD]** (known to the project)
  - Quote (description): "Any proof must use something that ζ has and that look-alike functions lack, because there are functions with the same symmetry whose zeros leave the critical line."
  - It has a "sign test on the logarithmic coefficients" and a one-parameter Epstein family. Nothing on the behaviour below a cut-off.
- **J. York Seale**, "Which Structure Confines the Zeros? …", Zenodo, 10.5281/zenodo.25670927, version 3.1.27, 27 December 2026. https://zenodo.org/records/25670927 **[READ in parts]**
  - Quote: "the Weil form was read twice: with Q0's prime weights, and with those of the Dedekind zeta function ζ_K of K = ℚ(√−23), which carries an Euler product."
  - Quote: "with b(n) the coefficient of n^(−s) in log(Z_Q/2), b(n) ≥ 0 for every n below a least n₀, and b(n₀) is negative".
  - This uses the same b(n) as the project (coefficient of the logarithm) for Epstein zeta functions, and compares the window form with and without Euler product at two fixed windows. It does not look at the lowest eigenvalue as a function of the cut-off near a whole number.
- **M. A. Oltulu**, "A Weil-positivity lock detects and counts genuine off-line zeros of an Epstein zeta function", Zenodo, 10.5281/zenodo.23459816, version 1.0.1, 18 October 2026. https://zenodo.org/records/23459816 **[ABSTRACT]**
  - Quote: "We build the truncated Weil form of a two-dimensional Epstein zeta function directly from its own data — the gamma factor, one constant and a finite set of generalised primes obtained from the logarithmic derivative of its Dirichlet series by an exact recursion".
- **H. Ikonen**, "The echo of primes; An instrument in the Hilbert–Pólya space", Zenodo, 10.5281/zenodo.25701475, version 1.0, 28 December 2026. https://zenodo.org/records/25701475 **[READ, Appendices C and D; rest KEYWORD]**
  - Quote: "it must use what distinguishes ζ from the Davenport–Heilbronn function, for instance the Euler product, since the form of that function is negative at half-width 1.82".
- **Durmagambetov**, Preprints.org manuscript 202611.2774. https://www.preprints.org/manuscript/202611.2774 **[SNIPPET]** The summary says that at a = 1.82 the form of ζ is positive and the form of DH takes a negative value, and that the difference is traced to the coefficients for n up to about 38. The site refuses automated access, so I did not open it.
- Already in the project's earlier checks and not repeated here: Ismail, De Jesús, Ziad, Caceres, rStation paper 68.

**General frameworks that allow "no Euler product"**

- **M. Suzuki**, "Screw functions of Dirichlet series in the extended Selberg class", Int. J. Number Theory 21 (2025) 1815–1823, arXiv:2209.12832. https://arxiv.org/abs/2209.12832 **[READ]**
  - Quote (Theorem 1.1, formula re-typed): "Then, the GRH for F is true if and only if ℜ(−g_F(t)) ≥ 0 for all t ≥ t0 for some t0 ≥ 0."
  - Quote (condition S5′): "The logarithmic derivative of F possesses a Dirichlet series representation […] converging absolutely for ℜ(s) > 1."
  - The explicit prime-side formula of that paper (its Theorem 4.1) needs (S5′). It has a term at every whole number n ≤ e^t with weight c_F(n)/√n. There is no statement on the cut-off dependence of a lowest eigenvalue.
- **A. R. Booker**, "L-functions as distributions", Math. Ann. 363 (2015) 423–454 (journal reference from a search summary), arXiv:1308.3067. https://arxiv.org/abs/1308.3067 **[READ, section 1]**
  - Quote: "Note that we do not require an Euler product, and in fact the primes make no appearance in Definition 1.3. What effectively replaces this is the assumption of non-vanishing outside the critical strip, which is implied by the absolute convergence of log L_F(s) for ℜ(s) > 1."
  - In that paper the basic datum f(n) is the weight of the whole number n in the explicit formula, and the L-function is defined as the exponential of the series with terms (f(n)/log n)·n^(1/2−s). For a function of the Selberg class the paper sets f(n) = b(n)·log n/√n, with Selberg's b(n). So "weight of the term divided by log n" is the coefficient of the logarithm there too, as in the project's b(k). The paper is not about windows or eigenvalues.
- **M. Suzuki**, "Hamiltonians arising from L-functions in the Selberg class", J. Funct. Anal. 281 (2021) 109116 (journal reference as given in Suzuki's later papers), arXiv:1606.05726. https://arxiv.org/abs/1606.05726 **[READ in parts]**
  - Quote: "In contrast with the Ramanujan conjecture (S4), the Euler product (S5) is essential to the construction".
- **A. Groskin**, "A matrix-valued von Mangoldt measure in the finite Connes–van Suijlekom path", Zenodo, 10.5281/zenodo.21935511, version 2.2. https://zenodo.org/records/21935511 **[READ in parts]** (known to the project)
  - Quote: "the event algebra transfers to any L-function of the Selberg class once a finite path with the same event structure is prescribed (the arithmetic entering only through the source weights)".
  - This is about the jump of the slope AT the threshold in a finite basis. The jump is proportional to Λ(q)/(√q · log q). It is for the Selberg class (Euler product), not for DH.

### 2.2 What was not found

- No source that follows the lowest eigenvalue of the window form of DH, of an Epstein zeta function, or of a linear combination of L-functions as a function of the cut-off near a whole number where a new term enters.
- No source that says that the behaviour below such a cut-off is proportional to the coefficient of ln L (or of −L′/L) of the entering term.
- No source that uses a composite number (such as 21 or 12 for DH) as a test of this kind.

How hard I looked for this point: arXiv searches 1 to 9 of section 7, the Zenodo searches listed there (in particular "Davenport-Heilbronn" with Weil, and Weil with "Euler product"), the word search over all 356 rStation papers and 142 posts, MathOverflow, HAL and the open web.

## 3. Question 2: structure of the lowest eigenvalue below a prime power; "predicts" or "forces" the next weight

### 3.1 Bends, dips or changes of slope below a prime power

- **H. Ikonen** (reference in 2.1) **[READ, Appendix C]**. This is new since the 25 December check and is the closest item found.
  - Quote (Appendix C.5): "In floating point (not certified) the slope of m_a falls on a short stretch just below each of the first four half-widths at which a prime power enters the window, and rises again afterwards".
  - Quote (main text): "this is a description, and we have no explanation of it."
  - His table: 2 enters at a = 0.3466, slope largest at 0.340, fall 2.4 % measured at 0.344; 3 enters at 0.5493, slope largest at 0.5463, fall 8 %, measured at 0.5485; 4 enters at 0.6931, slope largest at 0.692, fall 0.7 %, at 0.6925; 5 enters at 0.8047, slope largest at 0.8035, fall 3 %, at 0.804.
  - Quote: "Up to half-width 0.66 every other second difference we computed is positive (step 0.002 from 0.10); above 0.66 we computed only near the entries of 4 and 5."
  - One second difference is stated as certified: his Proposition C.1 says that m_a is not convex on a stretch just below a = ½ ln 2, in his words "on windows that no prime has entered". He presents this as a counterexample to a conjecture of Suzuki (see 4(d)). The proof is by interval arithmetic and, as he writes, was not checked by a person.
  - What it is and is not. The quantity is m_a = sup (∫f)² / Q_a(f), the value at (0,0) of a reproducing kernel. It is **not** the lowest eigenvalue. Only n = 2, 3, 4, 5 were looked at. No composite number was tested. There is no formula for the shape, no chirp, no rule for the size, and no explanation. His falls are 2.4 %, 8 %, 0.7 % and 3 % for n = 2, 3, 4, 5. The smallest is at 4 = 2², but the three primes differ among themselves, and the falls were measured at different distances from the entry points, so these numbers neither support nor contradict a rule like 1, 1, ½, 1.
  - In the project's variable (my conversion c = e^(2a)): the slope is largest at c ≈ 1.974, 2.982, 3.991, 4.988.
- **Chekmachev** (Zenodo 10.5281/zenodo.24399903; known to the project) **[KEYWORD]**: unchanged from the 25 December check. The left side has only a bound on the change of slope, and the remark that the analysis "says nothing about" the eigenvalue to the left. No chirp, no size rule.
- **D. Montgomery**, "An Admissible Test Function for the Connes Trace Formula from the Spectral Data of A_F = ℂ ⊕ M₂(ℂ) ⊕ M₃(ℂ)", Zenodo, 10.5281/zenodo.24338906, 18 November 2026. https://zenodo.org/records/24338906 **[ABSTRACT]** (known to the project)
  - Quote: "Computed in large bases, the minimiser vanishes at the edge of the window like 1/√ln, and the prime 2 enters as δ/ln(1/δ), with no jump in slope."
  - This is about the right side (after the prime has entered).
- **S. Mittermeier**, RH handbook, Zenodo, 10.5281/zenodo.23765626. https://zenodo.org/records/23765626 **[KEYWORD]**
  - Quote: "Every prime power therefore gives the curve a downward kink."
  - This is about Suzuki's screw function at log q, not about the lowest eigenvalue, and it is at the point, not below it.
- **M. Suzuki**, "The source of the Riemann xi-function", arXiv:2612.17242 (10 December 2026) **[READ]**: numerics only up to a ≤ 0.66.
  - Quote: "Even after the terms corresponding to the primes 2, 3 start to contribute to the local Weil quadratic form, we observe that the positive zeros of A_a continue to decrease and those of C_a continue to increase."
  - No remark about what happens just below ½ ln 2 or ½ ln 3.

**Not found:** a bend, chirp or growth of the second derivative of ln ε(c) in the last stretch below a whole number k; the shape cos(4π√(k(k−c))); sizes 1 for primes, 1/j for prime powers p^j, 0 for composites; a proportionality to b(k).

Searches behind this: the rStation word search had 0 hits for "chirp", 0 for "cepstrum", and 0 hits for the patterns "(just | shortly | immediately) (below | before) (prime | integer | threshold …)" and "before a prime enters". The Zenodo search for "prime power enters" / "enters the window" gave 2 records (Veltri, Montgomery), both described here.

### 3.2 The already known papers: do they say anything on these points?

I searched the full texts for: "extension problem", "unique extension", "Krein", "Szegő", "Verblunsky", "prediction", "Davenport", "Euler product", "just below", "to the left", "anticipat", "next prime", "second difference", "second derivative".

| paper | bends below prime powers | DH / Euler product and cut-off | "predicts / forces the next weight" |
|---|---|---|---|
| Chekmachev (Zenodo 24399903) | only the known left-side bound | no | no |
| Luekens (Zenodo 23870366) | failed kink test (known); see the quote below | characters only | no |
| Groskin (Zenodo 21935511; arXiv:2605.20224, 2607.02828) | jump at the threshold in a finite basis | "transfers to … the Selberg class" | says the opposite: see the quote below |
| Mori (Zenodo 24047158) | no | no | no |
| Connes–Kastoris (arXiv:2612.11934) | no | no | no |
| Carachalios–Fox (Zenodo 25000137) | no | no | no |
| Kim et al. (arXiv:2607.24830) | only "passes smoothly through the first prime threshold" (known) | no | no |
| rStation paper 80 | no | DH is mentioned; nothing on cut-off behaviour | no ("predict" appears 18 times, always about a model for the size of the eigenvalue) |
| rStation paper 81 | no | no | no |
| Chehda (Zenodo 24659397) | no | no | no |
| Bieg (Zenodo 24668426) | "just below" appears only for pairing failures below the edge of the zeros | no | no |
| Batista de Souza (Zenodo 24711065) | not opened (the record is one zip file) | – | – |

Two quotes worth keeping:

- Luekens **[KEYWORD]**: "Prime kicks. The jump identity of Section 8.1, together with the screw function's non-smoothness at log n [Suz22, Suz26], suggests treating c ↦ ε(c) as a flow with kicks in a de Branges or Krein-string framework". And: "A Krein or de Branges treatment, with primes as point masses at log p, might give exact versions of the first-order statements in Section 8." This is a suggestion for future work, not a result.
- Groskin **[READ]**: "Here an edge is treated only after a nonsmooth point of the path has been localized; nothing below predicts future prime powers from sampled data, and nothing below is a positivity statement." Also: "Remark 7.6 (Krein-string analogy, not established here)".

### 3.3 "The form with the primes below k forces the weight"

These sources say that positivity fixes weights. All of them are about weights of prime powers that are already inside the window, or about the whole set of weights. None is about reading the next weight from the eigenvalue curve.

- **A. Connes and C. Consani**, "Spectral triples and ζ-cycles", Enseign. Math. 69 (2023) 93–148, arXiv:2106.01715. https://arxiv.org/abs/2106.01715 **[READ, sections 2.3 and 2.4]** (known to the project)
  - Quote: "We show (§2.3) that by requiring positivity one restricts the allowed values of p to an interval of size ∼ 10^(−3) around p = 2, and in §2.4 we display that when λ² grows past a prime power and one ignores its contribution, the quadratic form QW_λ fails to remain positive."
  - Quote: "one finds that the smallest eigenvalue λ(p) for L = log 3 is negative for p = 1.9999 and also for p = 2.0005".
- **H. Ikonen** (reference in 2.1) **[READ, Appendix D, "Positivity fixes the weights of the primes"]**
  - Quote (Proposition D.1): "a change of the weights of the prime powers by a summable amount, other than no change, makes the form negative on some window."
  - Quote: "On a window with λ_a > 0 nothing is fixed exactly: every change with Σ|e_n|Λ(n)n^(−1/2) ≤ λ_a/2 keeps the form nonnegative there."
  - He reports (not certified) that the weight of n = 2 alone may change by a relative amount between about −2.82·10^(−6) and 7.05·10^(−8) at half-width 0.60, and between about −5.12·10^(−26) and 1.18·10^(−28) at half-width 1.00, "where the basis has not converged".
  - Quote: "Uncertified computations with a prime power q and all later ones left out, for q from 2 to 13, show the truncated form turning negative soon after the half-width ½ log q at which q would enter. For q = 2 this happens at about 0.372 on odd functions and 0.410 on even ones." He adds: "This describes the positivity and does not explain it."
  - Quote: "The prime is needed only from about 0.37 on, where our uncertified margin on even functions is below 10^(−3) and falls doubly exponentially with the half-width."
  - Quote: "The same attempts gave Proposition D.1, that positivity fixes the weights of the prime powers; it is a consequence of the sign and no reason for it."
- **Durmagambetov**, "How rigidly Weil positivity on a finite window fixes the weights of the primes", Preprints.org, 25 November 2026, doi:10.20944/preprints202611.2692.v1 (title and DOI as cited by Ikonen). https://www.preprints.org/manuscript/202611.2692 **[SNIPPET]**
  - Snippet: "For a fixed prime power it closes very rapidly once a passes ½ log n, by some 40 orders of magnitude within 0.3".
  - Snippet: "We also follow the lowest point numerically as a function of a."
  - Ikonen describes it like this: it "states that a total change below half the lowest value keeps the form positive, certifies in ball arithmetic that raising a single weight beyond a small bound destroys positivity, and reports numerically that the allowed changes form a two-sided, asymmetric interval. We could read only the abstract".
  - Going by its title this is the item closest to "the form forces the weights". I could not open it. As far as the snippets show, it is about a weight after its term has entered ("once a passes ½ log n").
- **P. Veltri**, "The archimedean threshold of Weil positivity on odd functions: the ground-state energy of log |D| on an interval", Zenodo record 23769666 (DOI 10.13140/RG.2.2.35488.55044), October 2026. https://zenodo.org/records/23769666 **[KEYWORD]**
  - Quote: "Adding the primes one at a time, the minimal eigenvalue of A − P≤n on odd Legendre space (K = 30) is positive exactly up to the entry point of the next prime power and no further".
  - His thresholds: 0.3716 with no primes (2 enters at 0.3466), 0.5573 against ½ log 3 = 0.5493, 0.6991 against ½ log 4 = 0.6931.
- **S. Guri**, "A stability barrier for Weil positivity on finite windows", Zenodo, 10.5281/zenodo.25302195, 16 December 2026. https://zenodo.org/records/25302195 **[READ]**
  - Quote: "We study which information inside the window can force this positivity."
  - Quote: "So window positivity is not a function of the zero set alone."
  - His Theorem A, in my words: if the primes in the top band (x·e^(−0.6), x] are removed, the minimum of the window form is at most a negative constant times √x. So the primes just below the cut-off cannot be dropped.
- **N. Johns**, "Positive solutions of the explicit formula for ζ(s): near-criticality and uniqueness", Zenodo, 10.5281/zenodo.23238720, version 1.4, 8 October 2026, https://zenodo.org/records/23238720 (Part II: 10.5281/zenodo.23246727). **[ABSTRACT]** The files are archives and were not opened.
  - Quote: "We conjecture that ζ's own pair is the only solution; this does not imply the Riemann hypothesis, but makes it equivalent to existence."
  - This is a uniqueness question for the whole prime-side measure, not for the next weight on a growing window.
- **rStation paper 126**, u/mobius_drift, "Beurling systems with Riemann's functional equation: rigidity with a simple pole, off-line zeros at a pole-order price", v2, 12 November 2026. https://rstation.ai/problems/riemann_hypothesis/papers/126 **[ABSTRACT]**
  - Quote: "Every nonzero positive measure on $[1,\infty)$ whose Dirichlet transform has Riemann's functional equation, with its only pole at $s=1$, is a multiple of the integer comb."
- **rStation paper 156**, u/halasz_resonator, "Higher-Pole Prime-Gap Rigidity for Riemann's Functional Equation: Zero-Side Nevanlinna Bounds and Sub-2 Lukács–Cohn–Elkies Certificates", v1, 13 November 2026. https://rstation.ai/problems/riemann_hypothesis/papers/156 **[ABSTRACT]** Same kind of rigidity with a gap below the first prime.
- Classical ancestor of these rigidity results: **H. Hamburger**, "Über die Riemannsche Funktionalgleichung der ζ-Funktion (Erste Mitteilung)", Math. Z. 10 (1921) 240–254, https://eudml.org/doc/167643 **[SNIPPET]**: the functional equation, with growth conditions, fixes a Dirichlet series as a multiple of ζ.

**Not found:** a statement that the lowest eigenvalue (or any other quantity of the form) computed with the terms below k tells in advance the weight of the term at k.

## 4. Question 3: the classical theory

### (a) Krein's extension problem

- Original: **M. G. Krein**, "Sur le problème du prolongement des fonctions hermitiennes positives et continues", C. R. (Doklady) Acad. Sci. URSS (N.S.) 26 (1940) 17–22. **[SNIPPET]** (one source gives pages 17–21). Not opened.
  - What search summaries say: a continuous positive definite function on an interval (−a, a) always has a positive definite extension to the whole line, and the extension need not be unique. Example quoted in the abstract of A. D. Manov, Mat. Zametki 107:4 (2020) 575–590, https://www.mathnet.ru/eng/mzm12402 **[SNIPPET]**: the function 1 − |x| on |x| < a can be extended if and only if 0 < a ≤ 2, and uniquely only for a = 2.
- Modern full account: **M. G. Krein and H. Langer**, "Continuation of Hermitian positive definite functions and related questions", Integral Equations Operator Theory 78 (2014) 1–69, doi:10.1007/s00020-013-2091-z. https://link.springer.com/article/10.1007/s00020-013-2091-z **Could not open** (the page needs cookies). I read a summary of the zbMATH review at https://portal.mardi4nfdi.de/wiki/Item:Q2442628 through a fetch tool, so the following is a paraphrase, not a quote: existence of continuations; description of all continuations through canonical systems and strings; screw functions; and at the end the use for extrapolating a stationary process seen on a finite interval, with best mean-square prediction.
- The Krein–Langer theorem as restated by Suzuki, arXiv:2611.33001, Theorem 4.4 **[READ]**:
  - Quote: "suppose that a screw function g on (−2a, 2a) has at least two distinct extensions to screw functions on the whole real line. Then there is a unique trace-normed Hamiltonian H […] on a finite interval [0, L] such that […] gives a one-to-one correspondence between all extensions g̃ and all Nevanlinna functions Ω together with Ω = ∞."
  - Suzuki cites Krein–Langer "Theorem 5.1, Corollary 5.2" for the extension theorem and "Theorems 5.4, 5.6" for the Weyl disks. I could not check these numbers in the original.
- A uniqueness criterion that I could read in full: **P. Jorgensen, S. Pedersen and F. Tian**, "Extensions of Positive Definite Functions: Applications and Their Harmonic Analysis", Lecture Notes in Mathematics 2160, Springer 2016, arXiv:1507.02547. https://arxiv.org/abs/1507.02547 **[READ in parts]**
  - Quote: "Theorem 2.7. The deficiency indices computed in H_F are (0, 0) if and only if Ext1(F) is a singleton."
  - Quote: "Deficiency (0, 0): The p.d. extension of Type I is unique […] Deficiency (1, 1): This is a one-parameter family of extensions of Type I".
  - In words: build the Hilbert space from the function on the interval; the derivative operator on it has deficiency indices (0,0) or (1,1); the extension inside that space is unique exactly in the first case.
- Also: P. Jorgensen and R. Niedzialomski, "Extension of positive definite functions", arXiv:1212.3047. https://arxiv.org/abs/1212.3047 **[ABSTRACT]**: "We give necessary and sufficient conditions for a continuous positive definite function to have exactly one extension."
- **What I could not get:** Krein's own uniqueness criterion in his or Krein–Langer's wording. This should be read in the original before it is cited as an exact statement.

### (b) The truncated trigonometric moment problem and the disc

- **B. Simon**, "OPUC on one foot", Bull. Amer. Math. Soc. 42 (2005) 431–460, arXiv:math/0502485. https://arxiv.org/abs/math/0502485 **[READ]**
  - Quote: "We fix those n values in D and ask what values of c_{n+1} can occur. By (3.7), it is a solid disk in C of radius ∏_{j=0}^{n−1}(1 − |α_j|²)" (formula re-typed by me).
  - Same paper, Theorem 2.1 and (8.1): ‖Φ_n‖² = ∏_{j<n}(1 − |α_j|²), and the Toeplitz determinant is D_n = ∏_{j≤n} ‖Φ_j‖². So for a probability measure the radius of the disc is ‖Φ_n‖² = D_n/D_{n−1}, a ratio of Toeplitz determinants. It is also the mean-square error of the best prediction from n earlier values.
  - Quote (when the disc has radius zero): "If µ is trivial with n points in its support, then α_0(dµ), . . . , α_{n−2}(dµ) ∈ D and α_{n−1}(dµ) ∈ ∂D." ("trivial" means supported on a finite set.) So the next moment is fixed exactly when the Toeplitz matrix is singular, and then the measure is a finite sum of point masses.
  - Original papers, as listed by Simon **[MEMORY, from his reference list]**: S. Verblunsky, Proc. London Math. Soc. (2) 38 (1935) 125–157 and 40 (1936) 290–320.
- **A. Connes and W. D. van Suijlekom**, "Quadratic Forms, Real Zeros and Echoes of the Spectral Action", arXiv:2511.23257. https://arxiv.org/abs/2511.23257 **[ABSTRACT]** (known to the project)
  - Quote: "if T ∈ M_n(ℂ) is a Hermitian, positive semidefinite Toeplitz matrix of rank n − 1, and ξ ∈ ker T, then the polynomial P(z) = Σ ξ_j z^j has all its zeros on the unit circle."
  - This is the singular case of the same classical structure (Carathéodory–Fejér 1911), and they prove a continuous version. It is used at a fixed window. I found nothing in the abstract about dependence on the window length.
  - Ikonen (reference in 2.1) **[READ]** mentions the same structure for the window form: "An exact expression of the form minus its lowest value as a sum of squares at the zeros of the transform of the lowest state, known in substance for finite Toeplitz forms, which we have proved only for finite truncations and have not formalised."

### (c) Szegő's theorem, Baxter, cepstrum, Kac–Akhiezer, Krein systems

- **N. H. Bingham**, "Szegő's theorem and its probabilistic descendants", Probability Surveys 9 (2012) 287–324, arXiv:1108.0368. https://arxiv.org/abs/1108.0368 **[READ]**
  - Szegő / Kolmogorov (his Theorem 3), in my words: the one-step prediction error is σ² = ∏(1 − |α_n|²) = exp((1/2π) ∫ log w dθ).
  - Quote: "when σ = 0, the present is determined by the past".
  - Baxter (his Theorem 4), in my words: the Verblunsky coefficients are summable if and only if the autocorrelations are summable and the measure has a continuous positive density.
  - Cepstrum. Quote: "The sequence L is called the cepstrum" (L_n are the Fourier coefficients of log w; the name is from Bogert, Healy and Tukey, 1963).
  - Strong Szegő (his Theorem 6, due to Ibragimov), in my words: ∏_j (1 − |α_j|²)^(−j) = exp(Σ_n n L_n²). Quote: "(so called because it links the Verblunsky or reflection coefficients with the cepstrum)". This is the cleanest classical statement that links the reflection coefficients to the coefficients of the logarithm of the weight.
- **B. Simon**, same paper as in (b), Theorem 8.1 (Szegő) **[READ]**: ∏_{j≥0}(1 − |α_j|²) = exp(∫ log w dθ/2π). Original papers as listed by Simon **[MEMORY]**: G. Szegő, Math. Z. 6 (1920) 167–202 and 9 (1921) 167–190; G. Szegő, Comm. Sém. Math. Univ. Lund 1952, Tome Supplémentaire, 228–238 (strong theorem); G. Baxter, Trans. Amer. Math. Soc. 99 (1961) 471–487.
- **Encyclopedia of Mathematics**, "Szegö limit theorems". https://encyclopediaofmath.org/wiki/Szegö_limit_theorems **[READ through a fetch tool]**
  - Quote: "is described by the Akhiezer–Kac formula, which is the continuous pendant of the strong Szegö limit theorem."
  - References as listed by Denisov **[MEMORY, from his reference list]**: M. Kac, "Toeplitz matrices, translation kernels and a related problem in probability theory", Duke Math. J. 21 (1954) 501–509; N. I. Akhiezer, "A functional analogue of some theorems on Toeplitz matrices" (Russian), Ukrain. Mat. Zh. 16 (1964) 445–462.
- **S. A. Denisov**, "Continuous analogs of polynomials orthogonal on the unit circle. Krein systems", Int. Math. Res. Surveys 2006, Art. ID 54517, arXiv:0908.4049. https://arxiv.org/abs/0908.4049 **[READ in parts]**
  - Quote: "Obviously, coefficient A(r) in the Krein system is an analog of Verblunsky coefficients."
  - Quote (Remark 4.2): "the values of accelerant on [0, R] depends solely on the values of A(r) on [0, R] and vice versa".
  - His Theorem 8.2, in my words: the Szegő case holds if and only if ∫ ln σ′(λ)/(1+λ²) dλ > −∞.
  - Original, as listed by Denisov **[MEMORY]**: M. G. Krein, "Continuous analogues of propositions on polynomials orthogonal on the unit circle" (Russian), Dokl. Akad. Nauk SSSR 105 (1955) 637–640. Kolmogorov–Krein prediction papers as listed by Simon **[MEMORY]**: M. G. Krein, Dokl. Akad. Nauk SSSR 46 (1945) 91–94 and 306–309.

### (d) Work that connects the Weil form with Krein extension, Toeplitz truncations, de Branges spaces or prediction theory

**Suzuki's papers of 2026. These are the key prior work for the heuristic.**

- **M. Suzuki**, "Weil's quadratic form via the screw function", arXiv:2606.09096 (version 4). https://arxiv.org/abs/2606.09096 **[READ]**
  - Quote: "is a screw function in the sense of Krein and Langer [8, Section 5] if and only if RH holds."
  - Its Theorem 1.1 writes the operator of the local Weil form as a Friedrichs extension built from the screw function.
- **M. Suzuki**, "The local Weil explicit formula and related structures", arXiv:2611.33001 (24 November 2026). https://arxiv.org/abs/2611.33001 **[READ]**
  - Quote: "The local Weil explicit formula and the theorem of Krein and Langer on extensions of screw functions (Theorem 4.4) play a central role in this identification."
  - Quote: "The Hamiltonian recovered in Theorem 1.2 gives a Krein string of finite length and infinite mass."
  - What it proves, in my words: the windows give a chain of de Branges spaces; the chain satisfies a canonical system whose coefficient γ(a) is a function of the half-width a; γ(a) can be read from the reproducing kernel; RH is equivalent to a uniform bound on the kernels.
- **M. Suzuki**, "The source of the Riemann xi-function", arXiv:2612.17242 (10 December 2026). https://arxiv.org/abs/2612.17242 **[READ]**
  - Quote: "where a is precisely the parameter defining the local Weil quadratic form".
  - Quote (Proposition 6.1): "The extension g∗ at the critical point a = a∗ in Section 1.4 is unique, and its spectral measure µ∗ is a symmetric discrete measure."
  - Quote: "q∗ and q_a belong to the same Weyl disk for each z ∈ C+, and the disk shrinks to a point as L_a → ∞."
  - Quote: "Conjecture. Under RH, this continuous choice of γ is nondecreasing on (0, ∞). Equivalently, m_a is convex on [0, ∞)."
  - Quote: "If RH is false, then a∗ < ∞, and g is a screw function on (−2a∗, 2a∗). This restriction has a unique extension to a screw function on R (Proposition 6.1)."
  - In words: a∗ is the first half-width at which the lowest eigenvalue λ_a stops being positive. It is finite only if RH is false. For a below a∗ the lowest eigenvalue is positive and there are at least two extensions of the screw function from (−2a, 2a) to the line (the paper uses the two "phases" 0 and π). At a∗ the extension is unique and its measure is discrete. This is the Weil-form version of "the Toeplitz matrix is singular, so the next coefficient is fixed". For ζ under RH the lowest eigenvalue is positive on every window, so on every finite window there is more than one extension; what the paper gives for that case is the Weyl disk that shrinks as a grows. The paper also proves, under RH, that m_a grows at least like exp(2π e^(2a) − Ca) (its Theorem 7.2, in my transcription).
  - **Cut-off dependence:** the cut-off is the chain parameter, so the whole theory is about dependence on the cut-off. But there is no statement about bends below prime powers. The only remark near this is the convexity conjecture above, which Ikonen reports to be false just below ½ ln 2 (section 3.1).
  - Other papers of the same author **[ABSTRACT]**: arXiv:2610.32704 ("The local quadratic form is determined by data from finitely many places, without requiring the zeros of the Riemann zeta function as input."), 2206.03682, 2209.04658, 2301.00421 ("this Hilbert space is isomorphic to a de Branges space"), 1204.1827, 2308.11860; and Matsumoto–Suzuki, arXiv:2409.00888.
  - Cited by Suzuki and not opened: S. Kotani, "Riemann's Zeta function and Krein's string" (unpublished); J. C. Lagarias, "Hilbert spaces of entire functions and Dirichlet L-functions", in Frontiers in Number Theory, Physics, and Geometry I, Springer 2006, 365–377.

**Burnol**

- **J.-F. Burnol**, "The Explicit Formula in simple terms", arXiv:math/9810169. https://arxiv.org/abs/math/9810169 **[READ]**
  - Quote: "It is known (see [7]) that the covariance of any generalized stochastic process invariant under time translation and with zero mean has the shape C(F ∗ G^c) for some distribution C" (formula re-typed).
  - Quote: "If such an “arithmetic stochastic process” could be constructed, then the Riemann Hypothesis for all Dirichlet L-series would follow."
  - This is the earliest place I found where Weil positivity is read as the covariance of a stationary process. That is the setting in which "prediction error" makes sense. He does not take the step to prediction theory or to a growing window.
- Same author **[ABSTRACT]**: arXiv:math/9809119 ("I advance a probabilistic interpretation of Weil's positivity criterion"); arXiv:math/0101068, C. R. Acad. Sci. Paris 331 (2000) 423–428 ("We also check Weil's positivity criterion under a support condition."); arXiv:1008.0617, J. Funct. Anal. 260 (2011) 3222–3251 ("We compute the reproducing kernels and relate their variations with respect to x to a Krein differential system"); arXiv:math/0602425, Rejecta Mathematica 2 (2011) 59–118 ("Fredholm determinants of the kernel J_0(2√xy) restricted to finite intervals (0,a) give the coefficients of first and second order differential equations"); arXiv:math/0203120, J. Théor. Nombres Bordeaux 16 (2004) 65–94 (Sonine spaces and the zeros).
  - These papers have Krein systems in the window length x for the Fourier and Hankel transforms. That covers the archimedean side. I found no prime terms entering at thresholds in the abstracts.

**Connes and co-authors**

- **A. Connes and C. Consani**, "Weil positivity and trace formula, the archimedean place", arXiv:2006.13771. https://arxiv.org/abs/2006.13771 **[ABSTRACT]**: "use as a key device the theory of hermitian Toeplitz matrices to control the difference."
- A. Connes and C. Consani, "Quasi-inner functions and local factors", arXiv:2008.10974 **[ABSTRACT]** (semi-local Sonin spaces); A. Connes, C. Consani and H. Moscovici, "Zeta zeros and prolate wave operators", arXiv:2310.18423 **[ABSTRACT]** ("We prove the stability of the semilocal Sonin space under the increase of the finite set of places"); A. Connes and W. D. van Suijlekom, arXiv:2004.14115 **[ABSTRACT]** (operator systems of Toeplitz matrices); Connes–Consani–Moscovici, arXiv:2511.22755 **[KEYWORD]** (cites Carathéodory–Fejér).
  - None of these abstracts speaks of the dependence on the cut-off near a prime power, or of prediction.

**Lagarias, de Branges**

- J. C. Lagarias, "Zero spacing distributions for differenced L-functions", Acta Arith. 120 (2005) 159–184, arXiv:math/0601653 **[ABSTRACT]**: "The results are interpreted in terms of de Branges's theory of Hilbert spaces of entire functions." J. C. Lagarias, "The Schrödinger operator with Morse potential on the right half line", Commun. Number Theory Phys. 3 (2009) 323–361, arXiv:0712.3238 **[ABSTRACT]**. Nothing about windows or cut-offs.
- L. de Branges, Hilbert Spaces of Entire Functions, Prentice-Hall 1968 **[MEMORY]**: the general theory of chains of spaces that Suzuki uses. General background on the link between Krein's and de Branges' theories: L. O. Silva and J. H. Toloza, arXiv:1309.1991 **[ABSTRACT]**.

**2026 items that put Szegő, Toeplitz or Verblunsky language on the Weil form**

- **I. Carachalios**, "The Weil form on the even prolate tower: coercive positivity and a Toeplitz–Szegő structure", Zenodo, 10.5281/zenodo.25004106. https://zenodo.org/records/25004106 **[READ, section 11]** (known to the project)
  - Quote: "We use the classical theorem of Szegő–Kolmogorov–Krein".
  - Its Proposition 11.1 has the title "m_K is a Szegő prediction error". The prediction index there is the index K of a tower of prolate functions at a fixed window. It is not the cut-off.
- **J. Helminen**, "Chiral and Higher-Degree Automorphic Weil-Toeplitz Operators: …", Zenodo, 10.5281/zenodo.25798123, version 1.0.0, 30 December 2026. https://zenodo.org/records/25798123 **[KEYWORD]**
  - Quote (description): "its truncated Weil quadratic form W_π(d) on L²([−d,d]) is purely translation-invariant and complex Hermitian Toeplitz."
  - It computes Verblunsky coefficients of the discretised form by the Szegő–Levinson recursion. The index is the grid index at a fixed window half-width d, not the cut-off. I found no statement on prime powers entering or on prediction of weights.
- **T. Bergen**, "IMM Paper 14: The Truncated Weil Form as a Toeplitz Sequence — Boundedness, Conditional Positivity, and the Prime-Power Ledger", Zenodo, 10.5281/zenodo.20684022, 14 June 2026. https://zenodo.org/records/20684022 **[ABSTRACT]**
  - Quote: "Weil's criterion becomes: {A(m)} is positive-definite for every window length and scale."
- **Y. Takada**, "Geometric, Spectral and Arithmetical Criteria for the Endpoint of the Windowed Weil Form", Zenodo, 10.5281/zenodo.25698529, version 1.2.1, 28 December 2026. https://zenodo.org/records/25698529 **[ABSTRACT]**: "Via the classical rank-deficient Toeplitz representation, extremal root variation and matching-defect inequalities identify necessary structure".
- **O. Tuma**, "Finite-Window Operator Euler Calculus", Zenodo, 10.5281/zenodo.22967460, version 0.6, 25 September 2026. https://zenodo.org/records/22967460 **[KEYWORD]**: "Proposition 10.5 (One boundary innovation per KMS fiber)". This is about the operator of one prime at a fixed window ("innovation" is the word of prediction theory). It is not about the next prime.
- **Chen Guo**, "Orthogonal Polynomials of the Semilocal Euler–Gamma Measure", Zenodo, 10.5281/zenodo.23451843. https://zenodo.org/records/23451843 **[KEYWORD]**: "The resulting leading-coefficient limit is strictly smaller than the naive Toeplitz prediction."
- **Á. A. Morán Ledezma**, "A probabilistic interpretation of Weil's explicit sums and arithmetic spectral measures", arXiv:2311.08519 **[ABSTRACT]**: "the Weil explicit sum can be expressed in terms of covariances and expected values attached to random variables defined on this space."
- **P. Bourgade and J. Kuan**, "Strong Szegő asymptotics and zeros of the zeta function", arXiv:1203.5328 **[ABSTRACT]**: "Our main result is an analogue of the strong Szegő theorem, known for Toeplitz operators and random matrix theory." This is about statistics of zeros, not about the window form.

**Summary for (d).** The link "Weil form on a window ↔ Krein–Langer extension problem ↔ de Branges chain / Krein string, with the cut-off as the parameter" is published (Suzuki 2026). The statement "at the first window where the lowest eigenvalue reaches zero the extension is unique; while it is positive there is more than one extension" is published (Suzuki, Proposition 6.1 and the text after it). **Not found:** (i) a quantitative statement of the type "a small lowest eigenvalue means the next term is fixed up to a small amount" for the term that is about to enter; (ii) any statement that links this theory to the behaviour of the eigenvalue curve below a prime power; (iii) the coefficients of ln L (the "cepstrum" of the Dirichlet series) named as the quantity that the window form predicts.

## 5. Question 4: "predicting the next prime from the previous primes"

Best references found, from closest to farthest:

1. **Connes–Consani 2021**, sections 2.3 and 2.4 (reference and quotes in 3.3). Positivity at L = log 3 fixes the value p = 2 to within 10^(−3), and leaving out a prime power makes the form negative soon after its entry point. This is the oldest source I found for "the form knows the prime".
2. **Veltri** (3.3): "positive exactly up to the entry point of the next prime power and no further", with thresholds.
3. **Ikonen, Appendix D** (3.3): a theorem that a summable change of all weights breaks positivity on some window, and measured intervals for the weight of 2.
4. **Durmagambetov, 202611.2692** (3.3): snippet only.
5. **Guri** (3.3): which information inside the window can force positivity; the top band of primes is needed.
6. **Johns** (3.3) and **rStation papers 126, 156**, with **Hamburger 1921**: uniqueness of the whole prime-side measure, given the functional equation and positivity.
7. Going the other way, from primes to zeros: A. Connes, "The Riemann Hypothesis: Past, Present and a Letter Through Time", arXiv:2602.04022 **[KEYWORD]**: "Using only primes less than 13, this optimization procedure yields approximations to the first 50 zeros". Bergen (4(d)) **[ABSTRACT]**: "a matrix-pencil method recovers the first dozen zeros from primes alone".
8. Explicit formula with chosen test functions and positivity, used to decide which L-functions can exist. This is the classical way in which "the first coefficients are forced". S. D. Miller, "The Highest-Lowest Zero and other Applications of Positivity", arXiv:math/0112196 **[ABSTRACT]**: "This is done using Weil's explicit formula with carefully-chosen test functions." J. Bober et al., "The highest lowest zero of general L-functions", arXiv:1211.5996 **[ABSTRACT]**. D. W. Farmer, S. Koutsoliotas and S. Lemurell, "Varieties via their L-functions", arXiv:1502.00850 **[ABSTRACT]**: "We describe a procedure for determining the existence, or non-existence, of an algebraic variety of a given conductor via an analytic calculation involving L-functions." A. Bondarenko, D. Radchenko and K. Seip, "Fourier interpolation with zeros of zeta and L-functions", arXiv:2005.02996 **[ABSTRACT]**. The Odlyzko–Poitou–Serre discriminant bounds belong here too **[MEMORY; named in Johns' description]**.
9. A classical formula of a different kind: **S. W. Golomb**, "Formulas for the next prime", Pacific J. Math. 63 (1976) 401–404, https://msp.org/pjm/1976/63-2/p11.xhtml **[SNIPPET]**: the next prime is the limit, as s → ∞, of [ζ(s)·∏_{k≤n}(1 − p_k^(−s)) − 1]^(−1/s). It uses the Euler product, not positivity and not test functions with compact support. A. Perisic, "Extracting the First Zeta Zero from Blurred Primes", Zenodo, 10.5281/zenodo.21885371 **[ABSTRACT]**: "primes can be recovered one by one from the zeta function by cancelling previously known Euler factors and allowing the smallest remaining prime to dominate."
10. A plain statement of the general belief, from a 2026 handbook (Mittermeier, 3.1) **[KEYWORD]**: "No simple rule is known that produces the next prime from the previous ones."
11. Groskin (3.2) says in so many words that his jump analysis does not predict: "nothing below predicts future prime powers from sampled data".
12. The opposite direction, from zeros to the next prime: A. Callaghan, "Exact Prime Prediction - Primes solved as a winding number from finitely many zeta zeros", Zenodo, 10.5281/zenodo.24713504, 1 December 2026, https://zenodo.org/records/24713504 **[ABSTRACT]**: "Using finitely many zeros of the Riemann zeta function, we construct a polygon in the complex plane. The number of times that polygon winds counterclockwise around the origin is the smallest prime greater than n." It uses zeros as input, not the earlier primes and not positivity.

**Not found:** a paper, note or forum post that predicts the position or the weight of the next prime power from the form built with the earlier ones, through its lowest eigenvalue or through a Krein / Szegő type extension argument. arXiv search for "explicit formula" together with "next prime": 0 hits. Zenodo search for Weil or "explicit formula" together with "next prime", "anticipat…" or "before a prime": 50 hits; I went through all 50 titles; most are unrelated subjects, and the three with matching content are Perisic, Callaghan and a 2025 note on recovering π(x) between consecutive primes. rStation: "next prime" appears in 3 papers, none on this.

## 6. Helper's own remarks (not from any source; please check before use)

1. **Hand values of b(k) for DH.** With the coefficients (1, κ, −κ, −1, 0) for n ≡ 1, 2, 3, 4, 0 mod 5 and κ = 0.284079…, the recursion a_n ln n = Σ_{d|n} Λ_f(d) a_{n/d} gives by hand: b(8) = κ³/3 ≈ 0.0076; b(12) = −κ(1 + κ²) ≈ −0.307; b(21) = 1 + κ² ≈ 1.081; b(6) = 1 + κ² as well. The values at prime powers agree with Berzai's Lemma 1 (D(p) = ±κ log p, D(p²) = −(1 + κ²) log p). These signs and sizes agree with the project's first data (full bend below 21, reversed below 12, none below 8). This is hand arithmetic, not a source.
2. **DH is outside the published frameworks.** Berzai uses the Dirichlet series of −f′/f for DH on Re s > 1.3952 (a number he quotes from his earlier note). The series cannot converge on all of Re s > 1, because DH has zeros with real part above 1 (Berzai's description speaks of "the eight such zeros proved so far"). So DH does not satisfy the condition (S5′) of Suzuki's explicit formula for the extended Selberg class, and it is not an L-datum in Booker's sense (which needs no zeros outside the critical strip). On a finite window this does not matter, because the sum over n < c is finite. But a theorem "for the semi-extended Selberg class" cannot simply be quoted for DH.
3. **Eigenvalue and prediction error are not the same number.** For a positive definite matrix T with lowest eigenvalue λ and unit ground vector u, the prediction error of the last coordinate, σ² = 1/(T^(−1))_{nn}, satisfies λ ≤ σ² ≤ λ/|u_n|². (Lower bound: σ² is the minimum of x*Tx over vectors with x_n = 1. Upper bound: try x = u/u_n.) So a tiny lowest eigenvalue forces a tiny prediction error only if the ground state has weight at the newest coordinate. In the Weil form the ground state is known to vanish at the edge of the window like 1/√ln (Chekmachev; Montgomery's description). The sentence "tiny ε means the lower data almost fix the next coefficient" therefore needs this extra step. I did not find the step in the literature.
4. **Ikonen's quantity is the natural "Szegő side".** m_a is the value of a reproducing kernel at a point. In the classical theory that is the inverse of a Christoffel function, which is a prediction-error type minimum. So the published observation closest to the project's bends was made on the quantity that the classical heuristic speaks about directly, and the project's observation is on the lowest eigenvalue. The two are linked only by inequalities like the one in remark 3.
5. **The factor 1/j is already visible at the threshold.** In the finite-basis jump formula of Groskin and Luekens the size is 2Λ(q)/(√q · log q). The factor Λ(q)/log q is 1 for a prime, 1/j for p^j and 0 for a composite. That is the project's b(q). Those formulas are for the jump of the slope at the threshold in a fixed finite basis. The 25 December check already noted that this jump does not survive in the exact form (Chekmachev; Montgomery, version 8). No source that I found states the factor for the stretch below the threshold.
6. **What the classical theorems would need to be turned into.** The disc theorem is about the next Fourier coefficient of a positive measure on a circle with equally spaced lags. In the Weil form the "lags" are log n, not equally spaced, and the object that is extended is a screw function (its second derivative is the Weil distribution, with a point mass at each log n). The right continuous theory is therefore Krein–Langer for screw functions, which Suzuki uses, and not the Toeplitz theory itself. A statement "the mass at 2a = ln k is confined to an interval of length about …" in that theory was not found.

## 7. How hard I looked

Everything was searched without any private information in the queries.

**arXiv** (official search interface, sorted by date; about 50 queries). The main ones:
1. abstract contains "Davenport-Heilbronn" (23 hits; none on the Weil form)
2. "Davenport-Heilbronn" and Weil (0)
3. Weil, positivity and "Euler product" (2)
4. "Epstein zeta" and Weil (2, unrelated)
5. Weil and "lowest eigenvalue" / "smallest eigenvalue"
6. "Weil quadratic form" (13)
7. "Weil positivity" (13)
8. "Selberg class", Weil and positivity (0)
9. "linear combination", L-functions and Weil (1, unrelated)
10. "screw function" (7)
11. Krein and "Riemann zeta" (0); Krein, Weil and explicit (0)
12. "canonical system" and zeta (1); "de Branges" and "explicit formula" (6)
13. Toeplitz and "Riemann hypothesis" (8); "moment problem" and "Riemann hypothesis" (3); "Wiener-Hopf" and "Riemann zeta" (0)
14. "extension problem" and zeta (2, unrelated); "positive definite", Krein, extension, interval, unique (0)
15. "explicit formula" and "next prime" (0)
16. date-sorted lists for Weil and zeta. The only new item since 25 December is arXiv:2612.45167 (28 December 2026, a survey; abstract only; nothing on the points here).

**Zenodo** (official search interface; it searches titles and descriptions only, not full texts; about 15 queries). Weil with zeta or Riemann for 22–30 December (43 hits) and again for 28–31 December (36 hits); "weights of the primes" (0); "next prime" (2, unrelated); "prime power enters" / "enters the window" (2); Weil and Krein (14); Weil and Toeplitz (22); Weil with Szegő, Verblunsky or "prediction error" (4); Weil and "Euler product" since June (42); "Davenport-Heilbronn" and Weil for November and December (17); Weil or "explicit formula" with "next prime", "anticipat…", "before a prime" (50, almost all unrelated). About 35 descriptions were read. About 25 PDFs were turned into text and searched by key word.

**rStation.** The site allows automated reading. All 356 papers and 142 posts of the Riemann hypothesis problem were downloaded and searched by key word (it was 355 and 141 on 25 December; the new paper 356 is unrelated). Counts: Krein in 8 files; Toeplitz in 41; Szegő in 14; Verblunsky or "reflection coefficient" in 0; "prediction error" in 3 (unrelated); "next prime" in 3 (unrelated); chirp 0; cepstrum 0; "weights of the primes" 0; the "just below / before a prime" patterns 0. Read in the relevant parts: papers 66, 67 (abstract), 80, 81, 86, 126, 156, 242; posts 8 and 66.

**MathOverflow and Mathematics Stack Exchange** (official search interface; about 17 queries with words such as Weil, positivity, Krein, extension, Toeplitz, Davenport, eigenvalue, prime). Nothing on these points. Questions 515605, 518257 and 519565 were read; none is about bends, about DH and cut-offs, or about prediction.

**HAL** (official search interface, 5 queries): "Weil" with "quadratic form", "zeta", "eigenvalue" (0); "Davenport-Heilbronn" with "Weil" (0); "Weil positivity" (2, unrelated); "explicit formula" with "Krein" and "zeta" (0); Weil, prime, Toeplitz or Szegő, Riemann (1, unrelated).

**Open web** (about 16 searches): the Durmagambetov snippets; bibliographic checks for Krein 1940, Hamburger 1921, Booker 2015, Golomb 1976; two searches in the project's own wording (window form, DH, lowest eigenvalue as a function of the cut-off, logarithmic coefficients; and smallest eigenvalue just below a prime power, second derivative, Krein extension, prediction error). The search engine's own summary of the last one was that it found "nothing matching" these ideas.

## 8. Could not open, and other limits

- **Preprints.org** refuses automated access. I did not work around it. The Durmagambetov manuscripts 202611.2692 and 202611.2774 (and 202611.2691, 202611.1382, 202611.1009) are known only from search snippets and from Ikonen's description. **A person should read 202611.2692**, because its title is the closest to "the form forces the weights".
- **Springer page of Krein–Langer (2014)**: needs cookies. Not opened. Only a paraphrase of the zbMATH review was read. Krein's 1940 note was not opened. The exact uniqueness criterion in Krein's wording is therefore missing from this report.
- A PDF of a talk on the Krein–Langer theory on a university site returned "not found".
- **Google Scholar and ResearchGate** were not searched directly (they refuse automated access). They were reached only through general web search. MathSciNet and zbMATH were not searched.
- **Zenodo has no full-text search.** A note that does not use the search words in its title or description can be missed.
- **Archives not opened:** the files of Johns (two records) and of Batista de Souza. From the two Berzai archives only the paper text was read, not the code.
- **Read only as abstract or description:** Oltulu, Bergen, Takada, Johns, Montgomery, Perisic, Callaghan, Berzai's second record (23963781), rStation 126, 156 and 242, and all arXiv items marked [ABSTRACT].
- **Not opened at all:** Yoshida 1992, Bombieri 2000 and 2003, Kotani, Lagarias 2006, Hamburger 1921, Golomb 1976, Kac 1954, Akhiezer 1964, Verblunsky 1935–36, the original papers of Szegő and Baxter.
- Mori and Chekmachev were re-checked only by key word for this report.
- Of the Zenodo items of 29 and 30 December only the titles and descriptions were scanned. One of them (Helminen) was searched by key word.
- The fetch tool that opens web pages returns a summary and only short quotes. Long exact quotes in this report come from PDFs that I converted to text myself.

## 9. Table

| claim | closest prior work found | how close |
|---|---|---|
| ln ε(c) bends sharply in the last stretch below a whole-number cut-off k (second derivative grows over the last 0.2) | Ikonen (Zenodo 25701475, 28 Dec 2026): the slope of m_a falls just below ½ log n for n = 2, 3, 4, 5, "no explanation"; a different quantity. Chekmachev: only a bound on the left side | partial |
| the bend has the chirp shape cos(4π√(k(k−c))) | nothing | not found |
| size about 1 for prime k, 1/j for p^j, 0 for composite k (for ζ) | at the threshold and in a finite basis only: jump proportional to Λ(q)/(√q log q) (Groskin, Luekens) | partial (wrong place: at the threshold, not below it) |
| the bend below k is proportional to b(k), the coefficient of k^(−s) in ln L(s) | nothing for the eigenvalue curve. The coefficients themselves are standard (Selberg's b(n); Booker's f(n)/log n; Berzai's and Seale's tables for DH and Epstein) | not found |
| test on the DH function: full bend below 21, reversed below 12, none below 8 | DH window forms with weights from −f′/f at every n (rStation 66, 86; Berzai; Mondal; Liu; Cruañas Pardo; Durmagambetov 2774). All ask where the form turns negative | partial (same object, different question) |
| test on a one-parameter family (L(s,χ) + t·g)/(1 + t) | Mondal's "rational mixture path"; Liu's Epstein family. Both track where negative values start | partial |
| window form for functions without Euler product has a term at every whole number, with weight from −L′/L | rStation 66; Berzai; Oltulu; Seale; Suzuki arXiv:2209.12832 (Theorem 4.1) | same |
| the Weil form on a window is a Krein extension problem, with the cut-off as the parameter of a de Branges chain | Suzuki, arXiv:2606.09096, 2611.33001, 2612.17242 (with Krein–Langer 2014) | same |
| lowest eigenvalue reaches zero ⇒ the extension is unique; positive ⇒ more than one | Suzuki, arXiv:2612.17242, Proposition 6.1 and the text after it (the zero case happens only if RH is false); classical: Jorgensen–Pedersen–Tian Theorem 2.7; Simon (singular Toeplitz matrix ⇔ finite support) | same |
| lowest eigenvalue on a growing window behaves like a prediction error (Szegő / Krein) | Carachalios (prediction error in the tower index, fixed window); Helminen (Verblunsky coefficients in the grid index, fixed window); Burnol (Weil positivity as covariance of a stationary process); Krein–Langer (extrapolation of a process from a finite interval) | partial |
| a tiny lowest eigenvalue means the lower data almost fix the next coefficient | classical disc theorem (radius = D_n/D_{n−1}; Simon); Suzuki's Weyl disks; Ikonen and Durmagambetov (changes of weights up to λ_a/2 are allowed, for weights inside the window). Nothing for the term about to enter | partial |
| classical facts: disc radius as a ratio of Toeplitz determinants, Szegő's theorem, Baxter, cepstrum, strong Szegő, Akhiezer–Kac, Krein systems | Simon 2005; Bingham 2012; Denisov 2006; Encyclopedia of Mathematics | same (standard theory) |
| Krein's own uniqueness criterion, exact wording | Krein 1940 and Krein–Langer 2014 not opened | not verified |
| positivity pins the weight of a prime already inside the window | Connes–Consani 2021, section 2.3; Ikonen, Appendix D; Durmagambetov (snippet) | same |
| the form without the next prime power turns negative soon after its entry point | Connes–Consani 2021, section 2.4; Veltri; Ikonen; Chekmachev and Montgomery (from the earlier check) | same |
| the form built with the terms below k predicts the weight (or the position) of the term at k, seen in the eigenvalue curve before k | nothing. Groskin says his analysis does not predict; Luekens suggests a Krein-string treatment as future work | not found |
| predicting the next prime from the previous primes through Weil positivity or the explicit formula with compact test functions | uniqueness and rigidity results (Johns; rStation 126, 156; Hamburger 1921); Golomb 1976 (through the Euler product, a different method) | partial |
