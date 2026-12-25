# Prior-work check for the bends below prime cut-offs, the rule with Ramanujan's sum, the size of the waves, and "the prime arrives in time"

Date: 25 December 2026. Made by an AI helper (web searches and reading of public texts), on four statements of the project log (entries F33.37, F33.48, F33.49, F33.53, F33.55). The helper's report is given below with small edits for layout. We did not read the sources ourselves. "Not found" means: not found in this search, with the limits listed at the end.

## (A) Bends below primes: PARTLY FOUND

The bend before the prime, its shape cos(4 pi sqrt(m (m - c))), and the sign rule chi(p) for characters were not found anywhere. Neighbouring results that our text must agree with:

- **Chekmachev, version 3** (Zenodo 10.5281/zenodo.24399903, 20 November 2026; full text read).
  - Theorem 1.2: the smallest eigenvalue is differentiable at c = p^m when it is simple. So the exact curve has no jump of the slope.
  - Theorem 8.14: to the right, lambda'(a* + delta) = lambda'(a*) (1 + 2 w* / ln(1/delta)) + O(ln^(-5/4)), with w* = Lambda(p^m) / sqrt(p^m). This is a logarithmic cusp with unbounded curvature, not a finite jump of the curvature.
  - Corollary 8.13: to the left, lambda'(a* - delta) = lambda'(a*) + O((ln 1/delta)^(-5/4)).
  - Remark 8.15: his analysis "says nothing about lambda to the left".
  - Appendix A.2: slope ratios from finite (Galerkin) matrices do not stabilise within about 0.01 to the left and 0.03 to the right of prime powers. At c = 6.99 they climb with the matrix size towards 1.19 (elsewhere 0.85 to 1.12), which he attributes to the slow convergence of the cosine basis. A dip is "visible at c = 8 and c = 9 ... but not at c = 6"; it sits to the right and he calls it a resolution artefact.
- **Luekens** (Zenodo 10.5281/zenodo.23870366, 1 November 2026), section 8.3 and Appendix B: a preregistered second-difference test of log eps (grid 0.1) at the primes 23, 29, 31, 37 against the controls 21.0 and 34.5 failed. The control at 34.5 showed the deepest feature (-0.180). "No claim is made of kinks visible on a coarse grid." His windows were partly under-resolved.
- **Kim et al.** (arXiv:2607.24830): the eigenvalue "passes smoothly through the first prime threshold".
- **Characters**: Luekens section 9 (chi mod 3, chi mod 4), Groskin (arXiv:2605.20224, chi mod 3) and rStation papers 80, 81, 84, 91 compute forms of characters. None states a sign rule or the absence of a feature where chi(p) = 0.

## (B) The rule with Ramanujan's sum: NOT FOUND

Closest:

- **Connes and Kastoris** (arXiv:2612.11934), Remark 10.2(b), and **Carachalios and Fox** (Zenodo 10.5281/zenodo.25000137), Lemma 5.7, "the resonant pair (1, b)": the phase sqrt(z^2 - 1) - sqrt(b^2 z^2 - 1) is stationary at z^2 = 1 + b^(-2). Its value there is -(b - 1/b) (the helper's arithmetic, not their statement). They only bound the term as o(delta_4); Connes and Kastoris expect an amplitude proportional to a^(-2), size O(lambda^(-1) delta_4). No Ramanujan sums, no ratios n/m.
- **Botha** (Zenodo 10.5281/zenodo.23834265; GitHub AlexGenusCore/weil-edge-laws, tail note): the sum over zeros with |gamma| > T equals (A+^2 + A-^2)/(pi T) + ..., with a second-order term c_X = Lambda(X)/sqrt(X) only when X = e^(2L) is a prime power. It uses Landau's formula and sits at X, not below.
- Classical work (Hardy's identity, Landau and Gonek, Bogomolny and Keating, Conrey and Keating): search summaries only; none states (B). A Zenodo metadata search for "Weil" + "Ramanujan sum" gave 0 hits.

## (C) The size of the waves: PARTLY FOUND

Ratios and fluctuations are published; no law for the amplitude.

- **Andrews, Connes and La Gatta** (arXiv:2611.13129), Table 2: eps/delta_4 from 7.06 (lambda^2 = 5) to 19.0 (300), unconverged upper bounds. eps/(delta_4 log lambda) "stays between 4.9 and 8.8, without upward trend". Hypothesis 3.4: c delta_4 <= eps <= C delta_4 log lambda, lower half open.
- **Mori, version 4** (Zenodo 10.5281/zenodo.24047158), section 8: ratio 4.1 to 5.3 at whole mu; "changes by up to 22% between consecutive integers"; "A possible explanation is arithmetic ... We have not tested this." Conjecture 1.2: lambda_min of the order of 1 - lambda_4.
- **Chekmachev**, Appendix A: r_c in [0.85, 1.12], "adjacent local maxima are separated by gaps of 0.2 to 0.5 in c". Boundedness is open.
- **Carachalios and Fox** prove ||r_lambda||^2 = (C* + o(1)) delta_4 and Q(k, k) = (2 C* + o(1)) delta_4 log lambda, with C* = (16/(11 pi)) sum of arcsin(1/a)/a. There is no oscillating term.

## (D) "The prime arrives in time" (log entry F33.55)

(i) FOUND in kind; our numbers for p = 5 (5.02, 5.07) are not published.

- **Connes and Consani** (arXiv:2106.01715), sections 2.2 to 2.4, figures 7 and 9 to 17: curves with and without the newest prime (2, 3, 4, 5, 7), even and odd matrices. The prime 2 "first lowers the smallest eigenvalue in the interval exp L in (2, 2.27) but then saves it from being negative". Section 2.3: at L = log 3 the eigenvalue is negative for p = 1.9999 and p = 2.0005.
- **Chekmachev**, Theorem 8.7(b): lambda - lambda° = -(4 w* beta*^2 + o(1)) delta / ln(1/delta), so the form without the atom starts above. Appendix A.2: without n = 7 the Galerkin matrix at c = 7.07 is not positive definite.
- **Montgomery** (Zenodo 10.5281/zenodo.24338906): "Past x = 5 the form built on 2 and 3 is indefinite."

(ii) FOUND, and it contradicts the wording of F33.55 for the exact form.

- Exact result: d lambda/da = -2 beta^2 with u(a - delta) close to beta (ln 1/delta)^(-1/2) (Chekmachev, Theorem 1.2). The correction is delta/ln(1/delta), with no corner. The same law is in rStation paper 67 (bramble_trace, 27 October 2026, Theorem 2.4, sign by parity) and in Botha.
- A corner linear in ln(c/p), with a size given by the squared edge value, is the statement for a finite basis: Groskin (Zenodo 10.5281/zenodo.21242028, August 2026); Luekens section 8.1, Delta(d eps/du) = -(2 Lambda(q)/(sqrt(q) log q)) (1^T xi)^2; Chekmachev A.2 (absent in a Dirichlet basis). Montgomery, version 8, withdrew it as holding "only in a fixed finite basis".

(iii) A link between this loss of positivity and the structure of eps(c) just below the prime power: NOT FOUND.

## Sources that must be cited and were not in our list before

Connes and Consani arXiv:2106.01715, sections 2.2 to 2.4; Groskin, Zenodo 10.5281/zenodo.21242028; rStation paper 67; Montgomery, Zenodo 10.5281/zenodo.24338906; Kim et al., arXiv:2607.24830; and specifically Luekens section 8.3 and Carachalios and Fox Lemma 5.7.

## Not checked (limits of this search)

- preprints.org 202611.2692 was blocked by bot protection; search snippets only (empirical fit; weight sensitivity "closes very rapidly once a passes 1/2 log n"). 202611.2691 and 202611.2774 were not opened.
- Echt: nothing found.
- Bombieri, Burnol, Connes and van Suijlekom: abstracts only. Yoshida was not opened.
- The classical literature for (B) was not read.
- No citing list for Connes and Kastoris (rate-limited). No Google Scholar.
- rStation: about 255 titles scanned, six papers read through a summariser.
- HTML pages were read through a summarising model, which can miss passages.
- Chekmachev versions 1 and 2: dates unknown.

## Log of the search

- Web searches (about 45): truncated Weil form, smallest eigenvalue, prime powers, cusp; cut-off dependence and oscillation; prolate functions and Weil positivity; Ramanujan sums and the explicit formula; zeta spectral triples; plus queries by author name, Dirichlet characters, exponential sums, Hardy, Landau and Gonek, Bogomolny and Keating, Conrey and Keating, Cramér, Burnol, rStation.
- Zenodo API (10 queries; the first two returned an error), arXiv API (2 of 4 succeeded), Semantic Scholar (the citing list for arXiv:2511.22755: 13 items).
- Full text extracted from PDF: Connes and Kastoris; Chekmachev version 3; Andrews, Connes and La Gatta; Zhu arXiv:2608.24827; Mori version 4; Kastoris; Carachalios and Fox; Luekens; Kim et al.; Connes arXiv:2602.04022; two edited volumes (keyword search only).
- HTML through a summariser: arXiv:2106.01715, 2006.13771, 2511.22755, 2605.20224; Botha's two notes; rStation papers 67, 80, 81, 84, 91, 163.
- Abstract or record page only: arXiv:2607.02828, 2610.32704, 2606.09096, 2609.04908, 1311.2816, 2610.36606, 2612.17242, 2601.12133, 2511.23257, math/0101068; Zenodo records for Cruañas Pardo, Geiger, Muguet, Carachalios (tower), Groskin, Montgomery, Chekmachev (lower bounds).
