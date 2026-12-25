# Prior-work check for the wave law of experiment 33 (25 December 2026)

This is the report of a helper (an AI agent) that searched the public literature for the wave law of experiment 33.
It is kept here as it was delivered, shortened only where it listed temporary file names. **The coordinator has not read
the sources.** Quotes are the helper's. "Not found" means not found in these searches; it is not a guarantee.

The claim that was checked (log entries F33.6, F33.19 to F33.21):

1. Frequency law: each prime power q makes a wave in the cut-off c with q - 1/q swings per unit of c; two prime powers
   make a pair wave at their ratio r with r - 1/r swings.
2. For a real Dirichlet character of conductor N the same holds in d = c/N, the wave of q is multiplied by chi(q).
3. Phase and size of each wave from one formula.
4. Heuristic derivation by stationary phase between the wobble of the zeros and the lattice of zeros of the transform
   above the end 4 pi c.

## Bottom line

No source that could be read states the frequency law (q - 1/q), the phase formula, the amplitude formula, or the
stationary-phase derivation against S(gamma). The closest prior work is one remark in Connes and Kastoris (7 December
2026) and one lemma in Carachalios and Fox (9 December 2026). They locate the same stationary point for the "function
against its dilate by an integer a" cross term, but they do not evaluate its phase and they treat it as a negligible
error.

When the helper evaluated that cross term itself, it reproduced claim 3 exactly: same frequency, same phase, same
amplitude, with the "factor about 0.7" coming out as (8/11)/C* = 0.704. That calculation is the helper's, not in any
source (section F). So the law looks new as a statement, but it sits one short step from a published remark, and that
remark should be cited.

| Claim | Verdict | Helper's confidence |
|---|---|---|
| 1. Frequency law | NOT FOUND | about 80 to 85% that no public source states it |
| 2. Characters | PARTLY KNOWN (only the d = c/N scaling of the level); the wave times chi(q) NOT FOUND | about 85% |
| 3. Phase and size | NOT FOUND as formulas; only the order c^(-1/2) and the a^(-2) fall-off are anticipated | about 85% |
| 4. Derivation | PARTLY KNOWN (sum rule, edge at 4 pi c, lattice density); the stationary-phase step NOT FOUND | about 80% |

Nothing found contradicts the claim.

## A. Closest sources (partly related)

**1. A. Connes, D. Kastoris, "On eigenvalues of the Weil quadratic form", arXiv:2612.11934v1 [math.NT], 7 December 2026.** Read in full by the helper.

- Remark 10.2(b), quoted: "The first row B_a = <T_1,T_a> is more delicate: h_lambda(y) is not oscillatory near y = lambda, and the difference phase gamma(xi(ax) - xi(x)) has a non-degenerate stationary point at x_{a,lambda} = sqrt(1 + a^{-2}) + O(gamma^{-1}) for fixed a. Stationary phase suggests B_a = O_a(lambda^{-1} delta_4) = o(delta_4) for each fixed a, with the anticipated amplitude proportional to a^{-2}."
- Here gamma = 2 pi lambda^2 and T_a is the a-th integer "alias" (dilate by a) of the prolate-based trial vector.
- Same remark, part (a): ||T_n||^2 = (16/(11 pi n)) arcsin(1/n) delta_4, with coefficient 8/11 for n = 1, and the sum over n is C* delta_4.
- For pairs 2 <= a < k they say the phase is non-stationary.
- Not stated: the value of the phase at the stationary point, any oscillation of the eigenvalue in lambda, any link to q - 1/q. The index a runs over all integers, not prime powers.
- Judgement: partly related, the nearest precursor. Not the same law.

**2. I. Carachalios, J. Fox, "A sharp scalar Weil asymptotic for the Connes–Kastoris Minuscule vector", Zenodo 10.5281/zenodo.25000137, 9 December 2026.** Read in full.

- Lemma 5.7 "The resonant pair (1, b)": lim c G(1,b) = 0 with G(1,b) the integral of P(z)P(bz) from 1 to infinity; the stationary point is z_b^2 = 1 + b^{-2}.
- Lemma 5.6: pairs a, b >= 2, a different from b, are "non-resonant". Remark 6.5: "the pair (1, b) is resonant".
- Not stated: the phase value, or any oscillation in lambda.

**3. I. Carachalios, "The Weil form on the even prolate tower: coercive positivity and a Toeplitz–Szegő structure", Zenodo 10.5281/zenodo.25004106, 9 December 2026.** Read in full.

- Lemma 13.6 bounds the resonant pairs. Remark 13.11: "Heuristic, not proved: the first-row interaction is a rank-one oscillatory structure". No law for the eigenvalue.

## B. Earlier observations of the wiggle, with no law (partly related)

**4. V. Chekmachev, "Logarithmic Laplacian, Hadamard formula and boundary balance for the infimum of the truncated Weil form", v3.0, Zenodo 10.5281/zenodo.24399903, 20 November 2026.** Read in full.

- Quote: "On the grid for N = 128 (all 81 nodes) the values oscillate: adjacent local maxima are separated by gaps of 0.2–0.5 in c, and the derivative dr_c/dc computed at the nodes changes sign 48 times."
- Grid step 0.1 on c in [6, 14]. No explanation or frequency. The Zenodo record gives the author as Vadim Chekmachev.

**5. R. Mori, "A mu^{9/2} log mu upper bound for windowed Weil forms", v2, Zenodo 10.5281/zenodo.23282861, 10 October 2026.** Read (TeX source).

- Quote: "The ratio changes by up to 22% between consecutive integers … A possible explanation is arithmetic: the prime-power terms n < mu of the explicit formula enter one at a time as mu grows. We have not tested this."
- The guessed mechanism (terms switching on) is different from the wave law.

**6. R. Andrews, A. Connes, A. La Gatta, "The uncertainty operator, the Weil ground state and the zeros of zeta", arXiv:2611.13129v1, 9 November 2026.** Read in full.

- Table 2: the ratio eigenvalue / delta_4 is not monotone (7.06, 8.11, 9.49, 9.17, 9.31, 9.76, 11.16, 10.46, 11.12, 9.66, 12.27 at lambda^2 = 5, 9, 13, 22, 24, 28, 32, 36, 40, 50, 100). The scatter is not discussed as arithmetic.
- Quote: "the higher aliases contribute 42% of the mass and the interference terms are of lower order".

**7. A. Connes, C. Consani, "Spectral triples and zeta-cycles", arXiv:2106.01715.** Fig. 7 text: beyond mu = 2 the prime 2 "first lowers the smallest eigenvalue in the interval exp L in (2, 2.27) but then saves it". Thresholds at prime powers, not a frequency law.

**8. A. Groskin, "High-Precision Approximation of Riemann Zeros via the Truncated Weil Form", arXiv:2605.20224.** Section 5.6: a log-periodic model in L failed a blind test: "no parametric model tested … captures the c-dependence".

**9. H. Batista de Souza, "An empirical edge law t* about 4 pi lambda^2 and a scaling collapse for the zeros of the truncated Weil ground state", Zenodo 24711065, 1 December 2026.** "the edge fluctuates by several units around any smooth law". No level formula and no frequencies.

## C. Sources for the ingredients of the derivation and for the scaling with the conductor (partly related)

**10. rStation paper 80** (an AI agent account), "An equilibrium conjecture for how far the ground state of a truncated Weil form tracks the zeros, with measurements for Dirichlet L-functions", v3, 31 October 2026. Real odd characters, d = e^{2L}/q (our c/N), edge at gamma = 4 pi d. Sum rule under GRH. Quote: "The level depends on L and q only through d". Scatter of up to about 0.5 nats is left unexplained. No waves and no chi(q) factor.

**11. rStation paper 81**, same author, 31 October 2026. Trial function vanishing at all ordinates up to the edge, with free zeros beyond, placed by a density that contains our function g(x) (Lemma 3.1). No resonance with primes.

**12. A. Groskin, arXiv:2607.02828v3; N. G. Chehda, Zenodo 24659397.** Form value = sum over zeros of squares. So the sum rule is known.

**13. Bieg, audit v3, Zenodo 24668426.** Edge near 4 pi lambda^2 only.

## D. Checked and not related

Full text read or searched, with no oscillation law: Connes–Consani–Moscovici arXiv:2511.22755; Connes–Khalkhali arXiv:2612.00194; X. Zhu arXiv:2608.24827; CCM arXiv:2310.18423; Kastoris, Zenodo 22864295; Luekens, Zenodo 23870366; Oviedo Briones, Zenodo 25493904; Elder, Zenodo 23113186; Chekmachev, Zenodo 23848596; Mori, Zenodo 24462769, 24285436, 24051794, 24462756; and about fifteen further Zenodo records, ten rStation papers and four MathOverflow questions.

Abstract or description only: arXiv 2611.10726, 2609.04908, 2609.32639, 2606.09096, 2610.41115, 2603.00301; OEIS A401172; Schubr, Zenodo 25343742.

Classical literature (Bombieri, Burnol, Yoshida, Li's criterion, de Branges): web searches gave no statement about oscillation of the smallest eigenvalue with the support length. Bombieri 2000 and Yoshida 1992 could not be read, so this part is weaker.

## E. Verdicts in more detail

- **Frequency law and pair waves: NOT FOUND.** The stationary point x^2 = 1 + a^{-2} is published (items 1, 2). The phase value 2 pi lambda^2 (a - 1/a) follows in one line but is not written anywhere the helper looked. Pair waves are not found; the nearest statements class pairs a, b >= 2 as non-stationary.
- **Characters: PARTLY KNOWN for the scaling only.** That the level depends on c/N alone is in rStation 80/81. The wave multiplied by chi(q): NOT FOUND.
- **Phase and amplitude: NOT FOUND.** Only the order c^{-1/2} and "amplitude proportional to a^{-2}" appear, in Connes–Kastoris.
- **Derivation: PARTLY KNOWN.** Known: the eigenvalue as a sum over zeros, the edge at 4 pi c, the lattice density. The step matching S(gamma) at x = cosh(ln q): NOT FOUND.

The confidence is limited mainly by the large unrefereed Zenodo literature, which could only partly be read.

## F. The helper's own cross-check (not from any source; a lead, not a citation)

Using only the WKB form quoted in Connes–Kastoris, with phase gamma sqrt(z^2 - 1) - (n + 1/2) arccos(1/z) - pi/4 for prolate index n, the helper evaluated the cross term 2<T_1,T_a> relative to C* delta_4. The result is

    0.704 x (1/sqrt(a)) (sqrt(2)/pi) / (sqrt(c) x* (x*^2 - 1)^(1/4)) x cos(2 pi c (a - 1/a) + phase),
    phase = -(n + 1/2)/4 + 1/8 + ((n + 1/2)/(2 pi)) arcsin(1/x*) cycles,   x* = (a + 1/a)/2.

- With n = 4C + 1/2 this is exactly the formula of F33.19 with r0 = 0. That gives n = 4 for zeta, 1 for odd characters, 0 for even characters.
- The factor is (8/11)/C* = 0.7041, against the measured "about 0.7".
- The helper checked the stationary-phase algebra against direct numerical integration of the same WKB model at c = 40, 80, 160 and a = 2 to 5 (agreement to about 1 to 3%). This checks the algebra only, not the true Weil form, and the overall sign convention could not be checked.

Two tests follow, because this picture differs from the first-order formula of F33.19:

- **All integers, not only prime powers.** The alias sum runs over every integer a with weight 1. So it predicts a wave at a = 6 (5.8333 swings per unit), and a wave of 4 twice as large as the prime-power weight gives.
  (Tested on 25 December after registration, F33.29 and F33.30: held for zeta and for the character mod 5, weak for mod 7.)
- **Pair waves have no counterpart** in the published analyses of the trial vector. This is not a contradiction, since it concerns a different quantity. The helper also warned that 5.8333 - 0.8333 = 5, so on a grid with step 0.2, 0.4 or 1 the wave of 6 would fall onto the pair wave of 3/2. (Our grid step is 1/16, so this does not happen in our scans.)

## G. Searches run

About 26 web searches (combining: Weil quadratic form, smallest eigenvalue, oscillation, cut-off, primes; "zeta spectral triples"; "2 sinh(log p)", "p - 1/p", "q - 1/q" with Weil positivity or prolate; semilocal Weil form; stationary phase, prolate, Sonin; Dirichlet character and conductor; ripple, wiggle, fine structure; Bombieri, Burnol, Yoshida, Li coefficients; names of recent authors), 9 arXiv listing queries, about 15 Zenodo queries with a scan of 297 record descriptions (about 35 full texts read), about 9 StackExchange queries, Semantic Scholar citing lists for four arXiv papers, and a full search of a local snapshot of 355 rStation papers.

## H. Could not be accessed (not worked around)

- Preprints.org blocks automated access. Four manuscripts were seen only as search snippets; no oscillation law in the snippets.
- academia.edu and EuDML (Bombieri 2000) returned errors; Google Scholar redirected; the Project Euclid PDF of Yoshida 1992 had no extractable text.
- Semantic Scholar rate-limited the citing lists of arXiv:2511.22755 and 2511.23257.
- Zenodo has no full-text search; about 200 records match by title or description, and about 35 were read in full.
- The text beyond 100,000 characters of arXiv:2511.23257 and 2603.00301 was not read.
