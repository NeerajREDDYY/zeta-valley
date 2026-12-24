# Literature check for the "uncertain environment" experiment (random or jittered primes in the Weil form)

> Note added 17 December 2026: every quotation in this report was checked against the original sources. The corrections (a few dates, versions, titles and reworded quotations) are listed in `quote_check_phase2.md`; where the two differ, that file is right.

Date of search: 10 December 2026. Tools: web search, page fetch, the arXiv listing service, arXiv TeX sources read as text, the Crossref metadata service. No MathSciNet, no zbMATH, no library access.
Effort: 49 web searches, 15 arXiv listing queries, 23 arXiv sources opened, 13 pages fetched.

**Main finding.** I found no paper that puts random, Cramer-type or jittered primes into the Weil form or the CCM matrix and studies the zeros that come out. The experiment looks new. The nearby literature does not predict GUE for it. It points to three other outcomes: zeros locked to a lattice, weak (linear) repulsion, or no correlation at all.

Short verdicts:

| | Question | Verdict |
|---|---|---|
| Q1 | Random and generalised primes, their zeta functions | **KNOWN** for location of zeros and continuation. **NOT FOUND** for spacing statistics (there is no critical line to study). |
| Q2 | Spacing of critical-line zeros without Euler product | **PARTLY KNOWN.** GUE needs the Euler product. Without it: superposed GUE sets, linear repulsion (COE), or equal spacing. |
| Q3 | Weil form / CCM matrix with wrong or random primes | **NOT FOUND** for random primes and for statistics of the approximate zeros. Several new neighbours found. |
| Q4 | What zero sets the general theorem can give | **PARTLY KNOWN.** No general spacing law. In the matrix (Toeplitz) case every point set can occur. High zeros sit on a lattice. |
| Q5 | Physics: primes as orbits, disorder | **KNOWN** as heuristics. GUE needs correlated orbit lengths. Random lengths alone do not give it. Quantum graphs get it from their wiring, not from their lengths. |

Wording: "TeX" means I read the arXiv source myself. "Abstract" means the arXiv or Crossref record. "Reader" means a page read through a summarising tool, which paraphrases. Quotes are only from text I saw myself.

---------------------------------------------------------------------------------------------------

## Q1. Random and generalised primes and their zeta functions

**Verdict: KNOWN (continuation, zero-free regions, existence of systems with RH). NOT FOUND (any spacing statistics of zeros). Looked: about 8 searches, 9 sources.**

**Cramer-model zeta function.** This is settled in one recent preprint.
V. Margarint, S. Molchanov, arXiv:2410.03044 (2024), TeX read. They put Cramer pseudo-primes into the Euler product. Theorem, in their words:
"a) $\zeta(s, \omega)$ has analytic continuation on the region $Re s> 1/2$ except at a singular point $s_0=1$, which is the simple pole." and
"b) For any fixed $t \in \mathbb{R},$ we have that $\limsup_{\sigma \to 1/2^{+}}|\zeta(\sigma+it)|=\infty$, $\mathbb{P}$-a.s."
Their remark: the function "can't be extended analytically from the domain $\{Re s >1/2\}$ through the line $Re s=\frac{1}{2}$."
In plain words: the random zeta function stops at the line Re s = 1/2. It has no functional equation. It has no zeros on a critical line, because it does not exist there. The paper does not study zeros. (A commented-out line in the source says the authors hope to study "the zeros (if any)" later. It is not part of the paper.)

**Beurling generalised primes.**
* T. Hilberdink, M. Lapidus, arXiv:math/0410270, TeX read in part. On continuation: "In general, one would expect the line $\Re s=1$ to be a natural boundary." On a functional equation: "We do not give a complete answer to the latter difficult question". So a functional equation is the exception, not the rule.
* Random constructions exist and can satisfy RH. F. Broucke, G. Debruyne, J. Vindas, Adv. Math. 370 (2020), arXiv:2004.11501, abstract: "We construct a Beurling generalized number system satisfying the Riemann hypothesis and whose integer counting function displays extremal oscillation". The method is "the Diamond-Montgomery-Vorhauer probabilistic method via random prime number system approximations."
* F. Broucke, J. Vindas, Math. Z. 307 (2024), arXiv:2102.08478, abstract: "a new random approximation method" that improves the one of Diamond, Montgomery, Vorhauer (Math. Ann. 334 (2006) 1-36), "refined by W.-B. Zhang [Math. Ann. 337 (2007), 671-704]".
* Diamond-Montgomery-Vorhauer 2006 and Zhang 2007: **second-hand only** (publisher pages did not open). Search summaries say: DMV build a system whose zeta function has infinitely many zeros close to the line Re s = 1. Zhang builds one system with large oscillation and one with RH.
* A trade-off. F. Broucke, G. Debruyne, Sz. Revesz, Trans. AMS 378 (2025), arXiv:2309.01567, abstract: "It is known that every $[\alpha,\beta]$-system satisfies $\max\{\alpha,\beta\}\ge1/2$." Here alpha and beta measure how well the primes and the integers are counted. Both cannot be better than square-root. (Credit to Hilberdink 2005 is second-hand.)
* A. Neamah, T. Hilberdink, Int. J. Number Theory 16 (2020) 1005-1011: Crossref abstract read, but the formulas are stripped there. It is about the Mobius sum for generalised primes.
* F. Broucke, arXiv:2409.10051, abstract: zero-density estimates for Beurling zeta functions. This is about how many zeros can lie off to the right, not about spacings.

**"Randomised zeta function" (Grosswald-Schnitzer 1978).** Pacific J. Math. 74 (1978) 357-364. Journal page and Wikipedia page, both through the reader. Statement as relayed: replace each prime p_n by any real q_n with p_n <= q_n <= p_{n+1}. The new Euler product continues to Re s > 0, has a simple pole at 1, and has the same zeros there as zeta. One search summary adds that these functions have no functional equation in general. **This matters for part (b) of the plan:** moving primes a little does not move the zeros of the Euler product. But it does destroy the positivity of the Weil form (see "What to expect", point 1).

**Hawkins random sieve.** W. Neudecker, D. Williams, "The 'Riemann hypothesis' for the Hawkins random sieve", Compositio Math. 29 (1974) 197-200 (title only). C. Heyde, Ann. Probab. 6 (1978) 870-875 (search summary): an analogue of RH, as an error term in the prime count, holds for this random sieve. Again a statement about counting, not about zeros on a line.

**Zero statistics of such functions: NOT FOUND.** Two searches ("Beurling zeta function zeros pair correlation / spacing / GUE") gave nothing. This is expected: without a functional equation there is no line of zeros.

**What this means for the plan.** The zeros the experiment produces are not approximations to zeros of a "random zeta function". No such zeros exist. They are a new object, defined only by the Weil-form recipe.

---------------------------------------------------------------------------------------------------

## Q2. Spacing statistics on the critical line without an Euler product

**Verdict: PARTLY KNOWN. All of GUE, superposed GUE, linear repulsion (COE) and equal spacing occur. Which one depends on the arithmetic. Looked: about 10 searches, 10 sources.**

* **GUE comes from the Euler product plus prime correlations.** E. Bogomolny, P. Leboeuf, Nonlinearity 7 (1994) 1155, arXiv:chao-dyn/9409004, TeX read. For Dirichlet L-functions the two-point function agrees with GUE. "The demonstrations assume that the Hardy-Littlewood conjecture on the correlations between prime numbers is valid."
* **Products and sums give superposed GUE sets.** Same paper, Section 4, on Epstein zeta functions. Class number one (a product of two L-functions): the zeros behave like "an uncorrelated superposition of two GUE sets". Class number two (no Euler product, a sum of two products): "This suggests that the statistical properties of the critical zeros for functions of the type (\ref{43}) should be close to an uncorrelated superposition of two GUE sets." (My addition, a standard fact: two independent sets laid on top of each other do not repel each other, so close pairs are common.)
* **Bombieri-Hejhal 1995** (Duke Math. J. 80, 821-862): **second-hand** (not on arXiv; Crossref has no abstract). As described by Bogomolny-Leboeuf and by Barhoumi et al.: under GRH and a spacing hypothesis, almost all zeros of a linear combination of L-functions lie on the critical line, because locally one term dominates. I found no measured spacing distribution for such combinations (2 searches). The random-matrix analogue is proved: Y. Barhoumi, C. Hughes, J. Najnudel, A. Nikeghbali, arXiv:1301.5144, abstract: "almost all the zeros of any finite linear combination of independent characteristic polynomials of random unitary matrices lie on the unit circle."
* **Random coefficients with a functional equation give linear repulsion, not GUE.** D. Farmer, F. Mezzadri, N. Snaith, Nonlinearity 19 (2006) 919-936, arXiv:math-ph/0509044, TeX read. They take random self-reciprocal polynomials (the polynomial version of a functional equation) and keep only those with all zeros on the circle. Result: "the joint probability density function for odd $N$ is the same as that for eigenvalues of a randomly chosen matrix in the Circular Orthogonal Ensemble". Their conclusion: "The Euler product fundamentally changes the nature of the spacing of the zeros, in particular changing the linear repulsion of zeros of random polynomials and the COE into the quadratic repulsion of the CUE". **This is the closest published statement to the planned experiment.**
* E. Bogomolny, O. Bohigas, P. Leboeuf, J. Stat. Phys. 85 (1996), arXiv:chao-dyn/9604001, abstract: for self-inversive random polynomials "a finite portion of all roots lies exactly on the unit circle." Farmer et al. describe the result: the fraction tends to 1/sqrt 3, and the two-point correlation "for short distances grows linearly."
* **Averaging gives equal spacing (picket fence).** J. Lagarias, Acta Arith. 120 (2005) 159-184, arXiv:math/0601653, abstract and TeX. For xi(s+h) +- xi(s-h) all zeros are on the line and the limiting spacing "is the "trivial" distribution with all spacings equal to 1." In the text: "We conclude that these differencing operations destroy the GUE property." So real zeros and a functional equation are fully compatible with a perfectly regular ladder.
* **Finite Euler product plus forced symmetry.** S. Gonek, arXiv:0704.3448, abstract: a family built from short Euler products; "their zeros are all simple, and they "repel"". No spacing law is stated in the abstract. This family would be a natural second test bed for random primes.
* **Random Dirichlet polynomials.** M. Aymone, C. Bueno, arXiv:2401.07375, abstract: the real part of a random Dirichlet polynomial has about 2/sqrt 3 times as many roots in [T,2T] as zeta has zeros. Counting only. No spacing statistics found (1 search).
* **How little the primes' density alone fixes.** J. Lagarias, B. Rodgers, Q. J. Math. 71 (2020), arXiv:1905.12123, abstract: there is "a deterministic collection of points lying in $\tfrac{1}{2}\mathbb{Z}$ which satisfy the Alternative Hypothesis spacing but mimic all statistics which are currently known about zeros of the zeta function." Companion paper, Ann. Appl. Probab. 31 (2021), arXiv:1907.03391: lattice point processes can mimic the sine process against all band-limited test functions, in some parameter ranges. A finite window is a band limit. So a finite window cannot always tell GUE from a lattice.

---------------------------------------------------------------------------------------------------

## Q3. The Weil form, the CCM matrix or Li coefficients with perturbed, fake or random primes

**Verdict: NOT FOUND for random primes, and NOT FOUND for the statistics of approximate zeros from wrong inputs. Looked: about 9 searches (2 in extended mode), 4 arXiv listing queries, newest first, up to 7 December 2026.**

Already known to the project (not re-read): Connes-Consani 2023 (prime 2 moved), Durmagambetov 202611.2692 (bounds on weights), Groskin 2026, Caceres and Joubert (Davenport-Heilbronn, sub-products), Voros and Bucur et al. (Li-type tests on Davenport-Heilbronn).

New items, nearest first:

* **A. Durmagambetov, "Finite Weil Forms, the Prime Zeta Function and the Muntz Tail", Preprints.org 202611.1009 v2, 12 Nov 2026** (not refereed; Crossref abstract). Three points. (1) "the threshold above which they are positive for every choice of the prime phases satisfies log(Ω*/2π) ≍ eL/2 (with a sketched proof)". This is a statement about arbitrary prime phases in his "local Weil matrices". It is the nearest thing to a random input that I found. I could not read the paper to see what exactly is varied. (2) "for every a ≤ 1.1 the lowest eigenvalue is simple and isolated with an even eigenfunction", and "A Perron–Frobenius argument gives them for a ≤ 0.3047 without computation." (3) "For the Davenport–Heilbronn function the first loss of Weil positivity lies in (1.1, 1.82]."
* **A. Durmagambetov, "The Weil Ground State on a Finite Window: Certified Interlacing with the Zeros of zeta", Preprints.org 202611.2691** (Crossref abstract, now read in full). For the true primes the zeros of the ground-state transform "are real, simple and interlace with those of \( \zeta \), shifted to one side", up to height 2 t_c with t_c = 2 pi e^{2a}; "the interlacing stops at \( 2t_c \), exactly where the shift of the zeros reaches half a spacing." This tells where the zeta-like part of the zero set ends. In our letters 2 t_c = 4 pi c (my conversion, assuming e^{2a} = c). It fits the remark of Andrews-Connes-La Gatta, recorded in novelty_book.md, that at c = 250 the agreement ends near height 3100 (4 pi x 250 = 3142).
* **Same author, 202611.2692** (Crossref abstract): "Numerically, the ground state vanishes at the endpoints like $\beta(\log1/\delta)^{-1/2}$". Useful for Q4.
* **A. Groskin, arXiv:2605.20224** (local TeX, Section "Random-matrix statistics of the bulk spectrum"). He tests the spacing of the *eigenvalues* of the matrix, not of the zeros: "KS tests indicate that the Poisson distribution is the best fit at every cutoff, with GOE second and GUE worst." On the zeros he says a test of Montgomery's law "is beyond the scope of the present sweep". Also "A port to $L(s,\chi_3)$ converges at $c=13,17,37$". So one other correct input has been tried. No wrong input.
* **T. Kim et al., arXiv:2607.24830** (TeX read in part). For Suzuki's Weil-form operator the eigenvalue spacings have "$\mathrm{Var}=0.0027 \;\ll\; 0.178\ (\text{GUE}),\ 1.00\ (\text{Poisson}),\ 0\ (\text{picket})$" and "The backbone is more rigid than GUE --- essentially a picket-fence ladder." They use shuffled and shifted-zero controls for correlations. They do not replace the primes by random ones. A warning from their table of failed methods: "a logarithmic ladder cannot be flattened by a polynomial". (Groskin's Poisson and Kim's picket fence are different matrices and different unfoldings. I did not try to reconcile them.)
* **M. Suzuki, arXiv:2610.41115** (abstract): the same construction for curves over finite fields, with a proof that "the eigenvalues converge to the ordinates of the zeros of the zeta function". A different, correct, arithmetic input.
* **Y. Shi, arXiv:2609.04908** (abstract): finite "Prime-Weil matrices". No random input.
* **A. Connes, D. Kastoris, "On Eigenvalues of the Weil Quadratic Form", arXiv:2612.11934, 7 Dec 2026** (abstract; TeX searched by keyword). This is the paper the earlier note could not find. Upper bound only: "The bound is one-sided: without a lower bound it does not imply that $|\epsilon_\lambda|$ is small." Nothing on other inputs.
* **A. Moran Ledezma, arXiv:2311.08519** (abstract): "probabilistic interpretation of Weil's explicit sums". Probability here means the Bohr compactification. Not random primes.
* CCM (arXiv:2511.22755) and Connes 2026 (arXiv:2602.04022): local TeX searched for "random", "perturb", "generic", "arbitrary". No discussion of wrong inputs. Connes 2026 only notes, on zeta itself, that "RH is unstable under perturbations: adding any constant to $\zeta(s)$ destroys the alignment of zeros".
* Li coefficients with random or Beurling primes: not found (1 search).

---------------------------------------------------------------------------------------------------

## Q4. The general theorem: which zero sets can arise, and is there a spacing or rigidity law?

**Verdict: PARTLY KNOWN. I found no theorem on the spacing statistics of Connes-van Suijlekom zero sets. The classical neighbours say: the input decides everything, from no correlation to a perfect lattice. Looked: about 9 searches, 10 sources, plus the local copy of the theorem.**

**What the proof itself shows (arXiv:2511.23257, local TeX, Sections 5 and 6 read).**
* The zeros are the eigenvalues of a rank-one change of the plain frequency operator D = diag(j). Lemma: "The operator $D':=D-\vert D\,\xi\rangle\langle \eta\vert$ is selfadjoint with respect to the inner product defined by $Q$." The zeros solve $\sum_j \xi_j/(s-j)=0$.
* **Exact lattice zeros.** For a vector with modes -N..N the transform is $2 e^{-iz/2}\sin(z/2)\sum_j \xi_j/(z-2\pi j)$, and "The zeros $z\in 2\pi \Z$ of $\sin \left(\frac{z}{2}\right)$ cancel the pole at $2\pi j$ which occurs when $\xi_j\neq 0$ and remain as zeros of $\widehat\xi(z)$ otherwise." So above the truncation height 2 pi N / L every zero sits exactly on the lattice with step 2 pi / L. Only about 2N zeros are free.
* The theorem puts no condition on the input beyond: bounded below, lowest eigenvalue simple and isolated, eigenfunction even.
* **My own remark (short algebra, not a citation).** At the lattice point 2 pi k the real function sin(z/2) sum_j xi_j/(z - 2 pi j) equals (-1)^k xi_k / 2. So a lattice cell holds an odd number of zeros exactly when xi_k and xi_{k+1} have the same sign. A ground state whose Fourier coefficients keep one sign gives one zero in every cell: a picket fence. A ground state whose coefficients alternate (a bump in the middle of the window, as for zeta) gives a zero only where the smooth transform changes sign. This is a ready-made diagnostic for the experiment.

**The matrix (Toeplitz) case: every point set occurs.** The first step of the paper is the Caratheodory-Fejer theorem. F. Bunger, "On the zeros of eigenpolynomials of Hermitian Toeplitz matrices" (accepted 2014; PDF pages 1-3 read): given any distinct points on the circle and positive weights, one builds a positive semidefinite Toeplitz matrix whose kernel polynomial has exactly these points as roots; the smallest-degree eigenpolynomial of the smallest eigenvalue "is therefore proved to have simple roots on the unit circle." He adds that this root property "is widely discussed and repeatedly reproved in the literature, surely also because of its direct applications in the area of signal processing". So in the simplest case the theorem carries no statistics of its own. Whether every real zero set also occurs in the continuous Connes-van Suijlekom setting: not found.

**Orthogonal polynomials on the circle (the same structure with random input).**
* R. Killip, M. Stoiciu, Duke Math. J. 146 (2009) 361-399, arXiv:math-ph/0608002, abstract. All eigenvalues lie on the circle whatever the coefficients. Their statistics: "For rapidly decreasing coefficients, the eigenvalues have rigid spacing (like the numerals on a clock); in the case of slow decrease, the eigenvalues are distributed according to a Poisson process. For a certain critical rate of decay we obtain the circular beta ensembles of random matrix theory." **This is the best rigorous model of "zeros forced onto a line, random input": anything from Poisson to clock, with every beta in between.**
* M. Stoiciu, arXiv:math-ph/0412025, abstract: zeros of random paraorthogonal polynomials are locally Poisson; "there is no local correlation".
* B. Simon, arXiv:math/0606037, abstract: zeros of paraorthogonal polynomials through "rank one perturbations of unitary operators". Same mechanism as the lemma above.

**Entire functions with real zeros.**
* GUE-type zero sets are possible in this class. B. Valko, B. Virag, GAFA 32 (2022), arXiv:2009.04670, TeX: "There exists a unique probability measure on the Cartwright class of entire functions $f$ with $f(0)=1$, $f(\R)\subset \R$, so that the law of zeros is given by the $\Sineb$ process." So nothing in "real zeros + exponential type" forbids GUE. J. Najnudel, A. Nikeghbali, arXiv:2202.04284 (abstract) extend this.
* Clock-type results. Polya 1918, as summarised in Y.-K. Cho, Y. W. Park, arXiv:2110.01885 (TeX): for a positive increasing density on (0,1) the cosine transform "has one and only one simple zero in each of the intervals $\,\big((k-1/2)\pi,\,(k+1/2)\pi\big)$". Polya 1918 itself not opened.
* Density. The Cartwright-Levinson theorem fixes the density of zeros of such a transform by the window length (search summary only; **second-hand**). With all zeros real this means the mean spacing tends to 2 pi / L far up. Together with the lattice remark above: **high zeros are always close to a lattice. Only the low zeros are free.**
* de Branges spaces. Lagarias 2005 (above) reads his equal-spacing result "in terms of de Branges's theory of Hilbert spaces of entire functions." M. Suzuki, arXiv:2606.09096 (abstract), "brings the theory of de Branges spaces into the analysis of the Weil quadratic form"; arXiv:2611.33001 (abstract) recovers "the Hamiltonian of the corresponding canonical system". Neither abstract speaks of spacing statistics.
* Durmagambetov 202611.2691 (above): for the true primes the ratio of the ground-state transform to Xi "behaves locally as a Nevanlinna function". That is an interlacing statement. He reports it up to 2 t_c (4 pi c in our letters, my conversion).
* Stable / hyperbolic polynomials, Polya-Schur: 1 search. Found only gap inequalities (a search summary cites M. Riesz and arXiv:2602.15822). Nothing on statistics for this class. Treat as **not searched in depth**.

---------------------------------------------------------------------------------------------------

## Q5. Physics: primes as periodic orbits, and disorder

**Verdict: KNOWN as semiclassical heuristics. Two lessons pull in opposite directions. Looked: about 10 searches, 14 sources.**

**Lesson 1. Long-range rigidity needs only the density of orbits. GUE at short range needs correlations between orbit lengths.**
* M. Berry, Proc. R. Soc. A 400 (1985) 229-251 (Crossref abstract; the publisher page refused). The universal rigidity arises "as a result of properties of very long classical orbits", and beyond a range L_max it "saturates non-universally at a value, determined by short classical orbits".
* E. Bogomolny, "Riemann zeta function and quantum chaos", arXiv:0708.4223 (TeX). The diagonal term (each prime paired with itself) "corresponds to Montgomery's theorem". For the off-diagonal term one needs the mean of Lambda(n) Lambda(n+r): "No exact theorems fix the value of this limit. It is known only from the famous Hardy-Littlewood conjecture".
* E. Bogomolny, J. Keating, Nonlinearity 8 (1995) 1115-1131 and 9 (1996) 911-935: **full texts not opened.** Abstract page of the first paper through the reader; no abstract in Crossref. As relayed: GUE three- and four-point functions derived from a Hardy-Littlewood conjecture.
* J. Keating, D. Smith, arXiv:1903.07057 (TeX abstract): the twin prime conjecture "is equivalent to an asymptotic formula for the two-point correlation function of Riemann zeros", by a formal calculation.
* N. Argaman et al., Phys. Rev. Lett. 71 (1993) 4326: **second-hand** (search summary). Random-matrix spectra imply universal correlations between orbit actions; the primes are their example.
* H. Primack, U. Smilansky, arXiv:chao-dyn/9907006 (TeX): "If the length spectrum as defined above were constructed by a random sequence of lengths with the same smooth counting function $U(l;n)$, or if the phases were picked at random, one would obtain the Poisson behavior of the form factor, namely, a constant". (This is the form factor of the length spectrum.) Their abstract: the true lengths are "correlated in a way which induces the expected (random matrix) correlations in the quantal spectrum".
* D. Cohen, H. Primack, U. Smilansky, Ann. Phys. 264 (1998), arXiv:chao-dyn/9708017 (TeX): "If the classical spectrum is of Poisson type, then the interference contribution is self-averaged to zero."
* P. Dahlqvist, arXiv:chao-dyn/9501023 (abstract): orbits behave "like a poissonian stochastic process on small scales", and this still allows agreement with random matrices "for other than infinitesimal" times.
* The opposite extreme. P. Braun, F. Haake, arXiv:1001.3339 (abstract): in arithmetic chaos the periodic orbits "are highly degenerate in length". Depending on the boundary conditions the levels are uncorrelated or follow Wigner-Dyson statistics, "although the classical dynamics in both cases is the same." So the same lengths can give Poisson or random-matrix statistics. The phases decide.

Reading (mine): Cramer or Poisson "primes" keep the density, so they keep the diagonal term. They lose the Hardy-Littlewood correlations, so the term that makes GUE at short range is gone. This argument assumes an exact trace formula with real zeros. Random primes do not have one (Q1). So it is a guide, not a prediction.

**Lesson 2. In quantum graphs random lengths do give random-matrix statistics, but the lengths are not the cause.**
* T. Kottos, U. Smilansky, Ann. Phys. 274 (1999), arXiv:chao-dyn/9812005 (abstract): "the spectral statistics of fully connected graphs is well reproduced by random matrix theory." The PRL of 1997 was not opened.
* S. Gnutzmann, U. Smilansky, Adv. Phys. 55 (2006), arXiv:nlin/0605028 (TeX, Section 6): "all large graphs with the same vertex scattering matrices but different incommensurate choices of bond lengths share the same spectral statistics." And: "The phases $\E^{\I k L_b}$ acquired during the propagation through a bond are a source of disorder in an \emph{individual} quantum graph with incommensurate bond lengths."
* S. Gnutzmann, A. Altland, arXiv:nlin/0402029 (abstract): "the spectrum of an individual chaotic quantum graph shows universal spectral correlations".
* G. Tanner, J. Phys. A 34 (2001), arXiv:nlin/0104014 (abstract): the statistics depend "crucially on the spectral gap" of the underlying Markov chain. Wiring matters.
* Star graphs. G. Berkolaiko, E. Bogomolny, J. Keating, J. Phys. A 34 (2001), arXiv:nlin/0010045 (abstract): the two-point function equals that of Seba billiards. That is not the random-matrix form (my gloss). Incommensurate lengths with poor wiring do not give GUE.
* Graphs with bond lengths ln p. J. Kuipers, Q. Hummel, K. Richter, Phys. Rev. Lett. 112 (2014) 070406, arXiv:1307.6055 (abstract, TeX): "we construct a set of quantum graphs that have the same oscillating part of the density of states as the Riemann zeros"; "The smooth part is completely different, and hence also the spectrum, but the graphs pick out the low-lying zeros." The graphs are many separate two-bond pieces with bond lengths m ln p. They do not discuss spacing statistics or random lengths.
* Not opened: Keating's "The Riemann zeta-function and quantum chaology" (1993); Berkolaiko-Kuchment, "Introduction to Quantum Graphs" (2013); F. Barra, P. Gaspard, J. Stat. Phys. 101 (2000) 283 (abstract only: a formula for the level spacing distribution of graphs).
* A model where random orbit lengths *alone* give GUE: **not found** (2 searches).

---------------------------------------------------------------------------------------------------

## Works used

"TeX" = arXiv source read by me (parts named in the text). "Abstract" = arXiv or Crossref record. "Reader" = page through a summarising tool. "Second-hand" = known only through another source or a search summary.

| # | Work | How read | Used for |
|---|---|---|---|
| 1 | Margarint, Molchanov, arXiv:2410.03044 | TeX (theorem, remark, introduction) | Q1 |
| 2 | Hilberdink, Lapidus, arXiv:math/0410270 | TeX (Sections 1, 3, passages) | Q1 |
| 3 | Broucke, Debruyne, Vindas, Adv. Math. 370 (2020), arXiv:2004.11501 | Abstract | Q1 |
| 4 | Broucke, Vindas, Math. Z. 307 (2024), arXiv:2102.08478 | Abstract | Q1 |
| 5 | Broucke, Debruyne, Revesz, arXiv:2309.01567; Broucke, arXiv:2409.10051 | Abstract | Q1 |
| 6 | Diamond, Montgomery, Vorhauer, Math. Ann. 334 (2006); Zhang, Math. Ann. 337 (2007) | Second-hand (titles confirmed in Crossref) | Q1 |
| 7 | Neamah, Hilberdink, IJNT 16 (2020) 1005-1011 | Abstract (Crossref, formulas stripped) | Q1 |
| 8 | Grosswald, Schnitzer, Pacific J. Math. 74 (1978) 357-364 | Reader (journal page, Wikipedia) | Q1 |
| 9 | Neudecker, Williams 1974; Heyde 1978 (Hawkins sieve) | Second-hand (titles, search summary) | Q1 |
| 10 | Bogomolny, Leboeuf, arXiv:chao-dyn/9409004 | TeX (abstract, introduction, Sections 4, 5) | Q2 |
| 11 | Bombieri, Hejhal, Duke Math. J. 80 (1995) | Second-hand | Q2 |
| 12 | Barhoumi, Hughes, Najnudel, Nikeghbali, arXiv:1301.5144 | Abstract | Q2 |
| 13 | Farmer, Mezzadri, Snaith, arXiv:math-ph/0509044 | TeX (Section 1, theorem, discussion) | Q2 |
| 14 | Bogomolny, Bohigas, Leboeuf, arXiv:chao-dyn/9604001 | Abstract | Q2 |
| 15 | Lagarias, arXiv:math/0601653 | Abstract + TeX lines | Q2, Q4 |
| 16 | Gonek, arXiv:0704.3448 | Abstract | Q2 |
| 17 | Aymone, Bueno, arXiv:2401.07375; Aymone, Frometa, Misturini, arXiv:2302.00616 | Abstract | Q2 |
| 18 | Lagarias, Rodgers, arXiv:1905.12123 and arXiv:1907.03391 | Abstract | Q2 |
| 19 | Lamzouri, Lee, arXiv:2010.10490; Lee, arXiv:1811.01613 | Abstract | Q2 (zeros near the line; no spacings) |
| 20 | Durmagambetov, Preprints.org 202611.1009, .2691, .2692 | Abstract (Crossref; site refused) | Q3, Q4 |
| 21 | Groskin, arXiv:2605.20224 | TeX (local; statistics section, summary list) | Q3 |
| 22 | Groskin, Zenodo record 19546515 (April 2026) | Reader | Q3 (same content as 21) |
| 23 | Kim et al., arXiv:2607.24830 | Abstract + TeX passages | Q3 |
| 24 | Suzuki, arXiv:2610.41115, 2610.32704, 2606.09096, 2611.33001 | Abstract | Q3, Q4 |
| 25 | Shi, arXiv:2609.04908 | Abstract | Q3 |
| 26 | Connes, Kastoris, arXiv:2612.11934 | Abstract + keyword search of TeX | Q3 |
| 27 | Moran Ledezma, arXiv:2311.08519 | Abstract | Q3 |
| 28 | CCM arXiv:2511.22755; Connes arXiv:2602.04022; ACL arXiv:2611.13129 | Keyword search of local TeX | Q3 |
| 29 | Connes, van Suijlekom, arXiv:2511.23257 | TeX (abstract, Sections 1, 5, 6) | Q4 |
| 30 | Bunger, "On the zeros of eigenpolynomials of Hermitian Toeplitz matrices" (2014) | PDF pages 1-3 | Q4 |
| 31 | Killip, Stoiciu, arXiv:math-ph/0608002; Stoiciu, arXiv:math-ph/0412025; Simon, arXiv:math/0606037 | Abstract | Q4 |
| 32 | Valko, Virag, arXiv:2009.04670 | Abstract + TeX (Section 1) | Q4 |
| 33 | Najnudel, Nikeghbali, arXiv:2202.04284 | Abstract | Q4 |
| 34 | Cho, Park, arXiv:2110.01885 (for Polya 1918) | TeX (introduction) | Q4 |
| 35 | Cartwright-Levinson theorem; Riesz; arXiv:2602.15822 | Second-hand (search summaries) | Q4 |
| 36 | Berry, Proc. R. Soc. A 400 (1985) | Abstract (Crossref; site refused) | Q5 |
| 37 | Bogomolny, arXiv:0708.4223 | TeX (Section on Hardy-Littlewood) | Q5 |
| 38 | Bogomolny, Keating, Nonlinearity 1995, 1996 | Reader (first paper), else second-hand | Q5 |
| 39 | Keating, Smith, arXiv:1903.07057 | TeX (abstract, introduction lines) | Q5 |
| 40 | Argaman et al., PRL 71 (1993) 4326 | Second-hand | Q5 |
| 41 | Primack, Smilansky, arXiv:chao-dyn/9907006 | TeX (one passage, abstract) | Q5 |
| 42 | Cohen, Primack, Smilansky, arXiv:chao-dyn/9708017 | Abstract + TeX passage | Q5 |
| 43 | Dahlqvist, arXiv:chao-dyn/9501023; Braun, Haake, arXiv:1001.3339 | Abstract | Q5 |
| 44 | Kottos, Smilansky, arXiv:chao-dyn/9812005; Kottos, Schanz, arXiv:nlin/0001041 | Abstract | Q5 |
| 45 | Gnutzmann, Smilansky, arXiv:nlin/0605028 | TeX (Section 6, passages of 8, 9) | Q5 |
| 46 | Gnutzmann, Altland, arXiv:nlin/0402029; Tanner, arXiv:nlin/0104014; Berkolaiko, Bogomolny, Keating, arXiv:nlin/0010045; Barra, Gaspard, arXiv:quant-ph/0011099 | Abstract | Q5 |
| 47 | Kuipers, Hummel, Richter, arXiv:1307.6055 | Abstract + TeX | Q5 |

## Search queries run

Web searches (49; long ones shortened with "..."):

1. Weil quadratic form OR "Weil positivity" "random primes" OR "Cramér model" OR "Beurling primes" OR "fake primes" truncated matrix eigenvector zeros
2. Bogomolny Leboeuf "Statistical properties of the zeros of zeta functions - beyond the Riemann case" Epstein zeta Poisson
3. Kuipers Hummel Richter "Quantum graphs whose spectra mimic the zeros of the Riemann zeta function"
4. random Beurling primes zeta function Riemann hypothesis almost surely Cramér model "natural boundary" random Euler product zeros
5. Killip Stoiciu "Eigenvalue statistics for CMV matrices: from Poisson to clock via random matrix ensembles"
6. Bombieri Hejhal 1995 "On the distribution of zeros of linear combinations of Euler products" spacing statistics ...
7. Grosswald Schnitzer 1978 "A class of modified ζ and L-functions" Pacific Journal modified primes same zeros
8. Argaman Dittes Doron Keating Kitaev Sieber Smilansky "Correlations in the actions of periodic orbits derived from quantum chaos"
9. "alternative hypothesis" zeta zeros spacing half-integer multiples ... Lagarias Rodgers Baluyot Tao
10. Valkó Virág "The many faces of the stochastic zeta function" random entire function Sine_beta zeros de Branges canonical system
11. Zhang "Beurling primes with RH and Beurling primes with large oscillation" Math. Ann. 337 2007 ...
12. (extended) Weil explicit formula quadratic form restricted finite interval perturbed primes OR "random primes" OR "jitter" lowest eigenvector zeros statistics GUE 2026 preprint
13. "Li coefficients" OR "Li's criterion" "Beurling" OR "random primes" OR "generalized primes" OR "random Euler product" positivity
14. Connes Consani Moscovici "zeta spectral triples" truncated Weil form "random" OR "shuffled" OR "perturbed" primes ...
15. Weil positivity explicit formula Beurling generalized primes "Weil" criterion "Beurling zeta"
16. Hejhal Epstein zeta function zeros critical line nearest neighbor spacing distribution numerical linear combination L-functions ...
17. "Spectral Stability Framework for Finite Gram Matrices Derived from the Weil Explicit Formula"
18. zenodo OR preprints.org 2026 Weil form "random primes" OR "Cramér primes" OR "randomized primes" OR "surrogate primes" Connes ...
19. Farmer Mezzadri Snaith "Random polynomials, random matrices and L-functions" self-reciprocal zeros on unit circle statistics
20. Bogomolny Bohigas Leboeuf "Quantum chaotic dynamics and random polynomials" self-inversive fraction of zeros on unit circle 1/sqrt(3)
21. Berry 1985 "Semiclassical theory of spectral rigidity" Proc. R. Soc. A 400 229 abstract ...
22. Bogomolny Keating "Random matrix theory and the Riemann zeros" Hardy-Littlewood off-diagonal pair correlation Nonlinearity 1995 1996 abstract
23. quantum graphs incommensurate bond lengths spectral statistics random matrix independent of lengths Barra Gaspard ... Kottos Smilansky
24. zeros of Fourier transform of compactly supported function all real zeros asymptotically equally spaced lattice Titchmarsh Cartwright Pólya 1918 ...
25. eigenvector smallest eigenvalue Hermitian Toeplitz matrix "eigenpolynomial" zeros on the unit circle Pisarenko Makhoul Delsarte Genin Gueguen simple eigenvalue
26. Simon "Rank one perturbations and the zeros of paraorthogonal polynomials on the unit circle" interlacing zeros
27. Stoiciu "statistical distribution of the zeros of random paraorthogonal polynomials on the unit circle" Poisson
28. Cramér random primes explicit formula zeros pair correlation "Hardy-Littlewood" needed for GUE; random primes no correlations form factor Keating ...
29. Hilberdink "Well-behaved Beurling primes and integers" alpha beta at least 1/2 theorem; Révész zeros of Beurling zeta function density critical strip
30. Connes van Suijlekom "Quadratic forms, real zeros and echoes of the spectral action" citations follow-up zeros statistics OR interlacing OR "de Branges" OR "orthogonal polynomials"
31. Neudecker Williams "The Riemann hypothesis for the Hawkins random sieve" Compositio Math 1974 Heyde log log improvement
32. zeros of random Dirichlet polynomials critical line random coefficients functional equation spacing statistics ...
33. Hejhal "On the distribution of zeros of a certain class of Dirichlet series" OR "On a result of Selberg concerning zeros of linear combinations of L-functions" gaps ...
34. Bogomolny Georgeot Giannoni Schmit "arithmetical chaos" Poisson statistics degenerate lengths periodic orbits ...
35. trace formula "random" periodic orbit lengths OR "random length spectrum" spectral statistics GUE model ... form factor does not saturate
36. Gonek Montgomery "Zeros of a family of approximations of the Riemann zeta-function" zeros on critical line spacing
37. Keating "Riemann zeta function and quantum chaology" OR "Periodic orbits, spectral statistics and the Riemann zeros" form factor diagonal primes density "Hardy-Littlewood" ...
38. Cartwright class entire function zeros density Levinson theorem "n(r)" exponential type real zeros "sine-type" Levin separated zeros perturbation of lattice Kadec
39. Connes Consani Moscovici truncated Weil form extension "Dirichlet L-functions" OR "Dedekind zeta" OR "elliptic curve L-function" numerical ground state zeros 2026
40. explicit formula zeros "fake primes" OR "random primes" OR "pseudo-primes" numerical experiment Fourier dual ... quasicrystal
41. Kottos Smilansky "Quantum chaos on graphs" Phys. Rev. Lett. 79 4794 incommensurate bond lengths; Berkolaiko Kuchment "Introduction to Quantum Graphs" ...
42. Diamond Montgomery Vorhauer "Beurling primes with large oscillation" abstract random primes probabilistic construction zeta zeros
43. (extended) Weil quadratic form control experiment "composite numbers" OR "all integers" OR "shuffled" OR "randomly chosen" instead of primes positivity fails ground state zeros truncated explicit formula 2026
44. Beurling zeta function zeros "pair correlation" OR "spacing statistics" OR "GUE" generalized primes zeros distribution statistics
45. Connes van Suijlekom theorem real zeros Fourier transform ground state alternative proof OR generalization "Hermite-Biehler" OR "de Branges" OR "Nevanlinna" 2026 ...
46. "random primes" OR "Cramér model" Riemann zeros "quantum chaos" trace formula "periodic orbits" spectral statistics would be Poisson OR GUE "prime correlations" Hardy-Littlewood essential
47. Tao blog "alternative hypothesis" unitary matrices "The alternative hypothesis for unitary matrices" pair correlation primes cannot rule out
48. real-rooted polynomials zeros spacing "rigidity" OR "repulsion" finite free convolution OR "Pólya-Schur" OR "hyperbolic polynomials" root spacing statistics ...
49. zeros of random band-limited function OR "random Paley-Wiener" real zeros fraction Gaussian process zeros pair correlation linear repulsion "sinc kernel" Kac-Rice 1/sqrt(3)

arXiv listing service (15 calls): 6 calls by paper number for abstracts (about 45 papers); 9 searches: author Lagarias + Rodgers; three title searches (quantum graphs); author Suzuki + Weil; all:"Weil quadratic form"; all:"Weil positivity"; all:"Weil form" AND random (no hits); all:Connes AND "ground state" AND zeta. The last four sorted newest first.

arXiv TeX sources opened (23): 2410.03044, chao-dyn/9409004, math/0410270, 1302.1452, 1307.6055, 2607.24830, 2610.41115, math/0601653, chao-dyn/9708017, chao-dyn/9501023, 1905.12123, 0704.3448, chao-dyn/9907006, 0708.4223, 1903.07057, 2110.01885, 2009.04670, 2612.11934, math-ph/0509044, nlin/0605028, chao-dyn/9812005; local: 2511.23257, 2605.20224 (and keyword searches of the local 2511.22755, 2602.04022, 2611.13129). Some were only searched by keyword (1302.1452, 2610.41115, 1905.12123, 0704.3448, chao-dyn/9501023, chao-dyn/9812005).

Pages fetched (13): preprints.org x3 (refused), tuhh.de PDF (Bunger, read), royalsocietypublishing.org (refused), iopscience.iop.org (Bogomolny-Keating I, reader), one PDF from Berry's web archive (wrong file, see Limits), zenodo.org/records/19546515 (reader), deepblue.lib.umich.edu (refused), msp.org (reader), link.springer.com x2 (redirect to a login service, not followed), en.wikipedia.org (Grosswald-Schnitzer theorem, reader).

Crossref metadata service: 11 DOI records (3 Preprints.org abstracts, Berry 1985 abstract, Neamah-Hilberdink abstract, 6 records with no abstract).

Temporary files: <scratch>/phase2_L2/ (folders abs, src, tools).

## Limits

* **Refused downloads.** preprints.org (three pages, bot protection), royalsocietypublishing.org (403), deepblue.lib.umich.edu (403). link.springer.com sent both requests to a login service; I did not follow. I did not try other routes to these pages.
* **One thing for you to judge.** For the three Preprints.org papers and for Berry 1985 I then read the abstract from the public Crossref record of the DOI. The earlier project note did the same for two of these. If you count that as working around a refusal, treat items 20 and 36 as unread. Nothing else in the report depends on a refused page.
* **A wrong file.** I guessed a file name on Berry's web archive. It was a page of book reviews. Nothing from it is used. I should not have guessed a URL.
* **Not opened at all:** Bombieri-Hejhal 1995; Diamond-Montgomery-Vorhauer 2006; Zhang 2007; Hilberdink 2005; Bogomolny-Keating 1995/1996 full texts; Argaman et al. 1993; Kottos-Smilansky PRL 1997; Keating 1993; Berkolaiko-Kuchment 2013; Polya 1918; Cartwright and Levinson originals; Hejhal's papers on linear combinations and on Epstein zeta functions; Neudecker-Williams 1974; Tao's 2019 blog post; the full texts of all three Durmagambetov preprints.
* **Abstract only** for most arXiv items (see the table). An abstract can hide a relevant remark.
* **The reader paraphrases.** Items marked "Reader" are never quoted. All quotes come from TeX, PDF pages, arXiv abstracts or Crossref records that I saw myself. TeX commands are left as they are.
* **Q3 is the question that matters most, and "not found" there means not found by me.** I used the open web, the arXiv listing up to 7 December 2026, and Zenodo / Preprints.org only through web search. Grey literature (GitHub, Zenodo) is easy to miss. Full-text citation search for arXiv:2511.23257 and arXiv:2511.22755 was not possible.
* **Q4:** the stable-polynomial and Polya-Schur literature got one search. de Branges theory got abstracts only. There may be a known description of all Connes-van Suijlekom zero sets that I missed.
* **Two items are my own working, not literature:** the sign rule for zeros in lattice cells (Q4), and the conversion 2 t_c = 4 pi c (Q3). I checked the identity behind the sign rule on one random 7-mode example (it holds to 6 digits). I did not test it on a real ground state. The conversion rests on reading his window (-a, a) as our segment of length ln c.
* Preprints of 2026 cited here are mostly not refereed.

---------------------------------------------------------------------------------------------------

## What to expect

**Everything in this section is my expectation from the reading above. None of it is a published result for this experiment.**

1. **Positivity will be lost.** Connes-Consani 2023 lose it when the prime 2 is moved to 1.9999 or to 2.0005 (project note reference_check.md). Durmagambetov's bounds are far tighter at larger windows. So for random primes, and for any visible jitter, the lowest eigenvalue should be negative and of ordinary size, not 10^-60.
2. **Real zeros: yes, whenever the lowest eigenvalue is simple and its vector even.** The theorem asks nothing else. So log, for every sample, the gap to the second eigenvalue and the parity of the ground state. If the ground state is odd, the theorem as stated does not apply. A possible reason to expect "even" often (my reasoning, unchecked): the prime terms enter with a minus sign, like attractive hops, which favours a vector with no sign change. Durmagambetov reports a Perron-Frobenius argument only for a <= 0.3047. That window is too short for any prime hop (my arithmetic: 2a < ln 2). So do not rely on this.
3. **High zeros will sit on the lattice 2 pi k / L.** Exactly so above 2 pi N / L (truncation), and nearly so higher up for any input (density). Spacing statistics only make sense well below that. For the true primes the zeta-like range ends near 4 pi c.
4. **Do not expect GUE.** Three lines of evidence agree. (a) For zeta, GUE at short range is tied to Hardy-Littlewood prime correlations (Bogomolny-Keating; Keating-Smith). Cramer or Poisson primes have none. (b) Random coefficients with a functional-equation symmetry and zeros on the line give linear repulsion, beta = 1, not beta = 2 (Farmer-Mezzadri-Snaith). (c) In the rigorous analogue with zeros forced onto a circle (Killip-Stoiciu), the outcome runs from Poisson to clock, set by how fast the coefficients decay.
5. **Most likely pictures, in my order.** (i) A near-lattice "picket fence" with jitter, if the ground state's Fourier coefficients keep one sign over long runs. (ii) Weak, roughly linear, short-range repulsion with Poisson-like long-range fluctuations, if the coefficients look random. (iii) GUE-like statistics only if the true-prime structure survives, that is for very small jitter. Use the sign pattern of the coefficients (Q4) to see at once which case a sample is in.
6. **Small jitter of true primes (a guess to test).** The true form has a family of very small eigenvalues, about c of them per sector. Their vectors are close to "prolate vectors", whose transforms are close to Xi times a polynomial (Andrews-Connes-La Gatta, as recorded in novelty_exp19.md and novelty_book.md). A jitter of size delta should mix only the vectors whose eigenvalues lie below about delta. The new ground state would then stay inside that small space. If so, most zeta zeros stay, and a few real zeros are added or lost. The statistics would stay zeta-like until the jitter is large. Grosswald-Schnitzer (same zeros for moved primes) points the same way for the Euler product, but that is a different object.
7. **Unfolding.** The mean density of the new zeros is not known in advance. Kim et al. were misled by polynomial unfolding of a logarithmic ladder. Unfold with the measured smooth counting function, and run synthetic Poisson, GUE and lattice controls through the same pipeline.

## Open spots

* **The experiment itself.** No paper found puts random, Cramer, Poisson or jittered primes into the Weil form or CCM matrix and looks at the zeros. Not even the statistics of the CCM zeros for the true primes are published as such (Groskin says the test is beyond his scope; up to about 4 pi c they are close to the zeta zeros).
* **Which real zero sets can the Connes-van Suijlekom theorem produce?** In the Toeplitz case, all of them. In the continuous case, not found.
* **A spacing or rigidity theorem for these zero sets below the lattice range.** Not found.
* **Is the ground state for random positive hop weights always even and simple?** Not found. Perron-Frobenius is reported only for a window too short for any prime hop.
* **Spacing statistics of zeros of linear combinations of L-functions and of Epstein zeta functions (class number above one).** Only a heuristic sentence (Bogomolny-Leboeuf) found. Hejhal's numerical work was not opened.
* **Random primes in Gonek's finite-Euler-product family.** A simpler model with forced real zeros. Not found. It would make a good comparison run.
* **Li coefficients for random or Beurling primes.** Not found.
* **What "every choice of the prime phases" means in Durmagambetov 202611.1009.** The paper should be read in full; it may contain a bound that applies directly to random inputs.
