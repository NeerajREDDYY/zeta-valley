# Literature search: experiment 12 (second-order valley) and the line formula of experiment 15

Search made on 4 December 2026 by a helper (web search only; no MathSciNet, no zbMATH, no Google Scholar). This file is the helper's report, saved as it came. "Not found" means not found in these searches, not proved absent.

Items searched:

- **A** (experiment 15): the formula L <e^{2i theta_chi(gamma)} (a/b)^{i gamma}> = -(q/phi(q)) mu(a) chi(a) conj(chi(b)) sqrt(a/b)/phi(a) for the "spectral lines" of the zeros.
- **B1** (experiment 12): the second-order term of the valley, W_2 = sum d_n K_n.
- **B2** (experiment 12): combination lines at ln q' +- ln q in the spectrum of the valley.
- **B3** (experiment 12): the slow drift of the blurred valley and its ln ln growth.

## 1. Verdicts

**A: found (same result) for zeta; closely related for Dirichlet L-functions.**

- **Zeta, general a/b:** this is a theorem of Fujii (1982, Corollary 5, under RH). Fujii's scanned PDFs could not be opened, so the statement below is as quoted in Suzuki (arXiv:2508.17701, 2025), writing e(x) = e^{2 pi i x}:
  - lim (1/T) sum_{0<gamma<=T} e( (gamma/2pi) log(gamma/(2 pi e alpha)) ) = -(e^{i pi/4}/2pi) * mu(q)/phi(q) * 1/sqrt(alpha) for alpha = a/q in lowest terms, and 0 for irrational alpha.
  - Mapping: e^{2 i theta(gamma)} = e^{-i pi/4} e((gamma/2pi) log(gamma/2 pi e)) (1+O(1/gamma)). Our (a/b)^{i gamma} is Fujii's alpha = b/a, so Fujii's denominator q is our a. The sum is then -(T/2pi) mu(a) sqrt(a/b)/phi(a); dividing by N(T) ~ (T/2pi) L gives our formula exactly, including mu(a)/phi(a), sqrt(a/b) and the vanishing for irrational ratios.
  - Suzuki also quotes Fujii 1992 (III), Cor. 3: the same formula with error O(x^{1/2+eps}) for all a mod q is equivalent to GRH mod q. Fujii's explicit formula ties sum_{n<=x} Lambda(n) e(-alpha n) to this zero sum, which is our stationary-phase mechanism.
- **Zeta, a = b = 1:** known unconditionally. Durkan, Hughes, Pearce-Crump 2026, Cor. 5.1: sum_{0<gamma<=T} chi(rho) = -T/2pi + O(T e^{-a sqrt(log T)}), or O(T^{1/2} log^2 T) under RH. They credit Conrey and Ghosh 1990, Karabulut and Yildirim 2011 and Pearce-Crump 2025 for earlier versions. Their Theorem 5 (unconditional, real X >= 1) gives sum_{T<gamma<=2T} chi(rho) X^rho = -X sum_{T/(2 pi X) < n <= T/(pi X)} Lambda(n) e(Xn) + error. They do not work out rational X, but it reproduces mu/phi for X = b/a >= 1.
- **Dirichlet L:** Fujii 1992 (III) gives, under GRH, an asymptotic for the same exponential sum over zeros of a primitive L(s, psi); the zbMATH review confirms this but the formula could not be read. Suzuki 2025, Theorem 4, gives a weighted version (weights 1/sqrt(gamma) and a log mollifier) with main term proportional to conj(tau(chi_1)) chi_1(a) delta(chi_1)/phi(q_1). It is non-zero only when the conjugate of psi is induced modulo the denominator q_1.
  - Our closed form (q/phi(q)) mu(a) chi(a) conj(chi(b))/phi(a) was not seen written out anywhere. It follows from Suzuki's main term with q_1 = a*q, the Gauss-sum rule for induced characters and |tau|^2 = q; this reduction is the helper's own and its phases are unchecked.
  - So the L-function case is known in substance, but our explicit plain-sum normalisation may be a new way of writing it.

**B1: not found (26 searches).** No paper gives a second-order term of the inverse reconstruction as W_2 = sum d_n K_n with level-repulsion shifts. Closest:

- Marchenko, Marchenko, Zolotarev 2021 recover V with error O(||V||^2), i.e. first order only, from different data.
- Guo, Xu, Zhang 2019 give second Frechet derivatives of eigenvalues (forward direction).
- Colin de Verdiere 2011 and higher-order RKR expand in hbar, not in the level shifts.
- The ingredients (second-order Rayleigh-Schrodinger shifts fed back through the first-order kernel, i.e. one Newton step) are textbook, so the novelty is the explicit semiclassical form and the d_n approximation, not the principle.

**B2: not found.** No paper located does a Fourier or travel-time analysis of the Wu-Sprung potential, and none reports lines at ln q' +- ln q. Van Zyl and Hutchinson 2003 and Schumayer et al. 2008 contain no Fourier analysis (checked in full text).

**B3: mechanism found for the forward problem; the inverse-problem drift, the ln ln law and the GUE statement were not found.**

- Novicenko, Ruseckas, Anisimovas 2019, Eq. (21): for a static potential k v(kx) Phi(x) + rho(x), V_eff = -<g^2> Phi^2 + rho, with g the zero-mean antiderivative of v (units hbar^2/2m = 1).
- The antiderivative of W_1 = sum 2 delta_l sin(theta_l), with theta_l' = 2 k_l, is -G. So the fast ripple lowers the effective potential by the smoothed G^2, and the inverse problem must raise the smooth part by the same amount. That is our B3 with the sign flipped.
- Ujfalusi, Varga, Schumayer 2011 note the fluctuation amplitude grows with N (GOE spectra) but give no mean drift or law.
- Jaksch 2025 has an empirical per-level phase shift s_n = (A_n - 1)/3, which is a different object.

## 2. Prior works

| Work | Venue, link | Refereed | Contains | Relation | Read |
|---|---|---|---|---|---|
| Fujii 1982, "On the uniformity of the distribution of the zeros of the Riemann zeta function. II" | Comment. Math. Univ. St. Paul. 31(1), 99-113 | yes | Cor. 5: the limit formula above (RH) | A, same result | via Suzuki only |
| Fujii 1992, "Some observations concerning the distribution of the zeros of the zeta functions. III" | Proc. Japan Acad. A 68(5), 105-110, doi 10.3792/pjaa.68.105 | yes | GRH asymptotic for exponential sums over zeros of primitive L(s, psi); GRH equivalence | A, L-function case | zbMATH review summary + Suzuki |
| Fujii 1988, "Zeta zeros and Dirichlet L-functions" I, II | Proc. Japan Acad. A 64, 215-218 and 296-299 | yes | distribution of (gamma/2pi) log(gamma/2 pi e) mod 1; link to GRH | A, background | search snippets |
| Fujii 1999, "Explicit formulas and oscillations" | IMA Vol. 109, 219-267 | yes | corrected explicit formula (p. 229) | A | via Suzuki |
| Suzuki 2025, "Detecting zeros of Dirichlet L-functions via the Riemann zeta-function" | arxiv.org/abs/2508.17701 | no | Thms 1-4: weighted sums, mu(q)/phi(q), Gauss sums, zeros of L(s, psi) | A, closest modern source | full text (HTML) |
| Durkan, Hughes, Pearce-Crump 2026, "Generalisations of the Landau-Gonek Theorem and applications to mean values of zeta" | arxiv.org/abs/2601.18025 | no | Theorem 5 and Cor. 5.1 above | A, a=b=1 and X>=1 | full text (HTML) |
| Gonek 1984 / 1993 | Invent. Math. 75; Contemp. Math. 143, 395-413 | yes | chi(1-s) lemmas; uniform Landau formula for sum x^rho | A, tools | not read (secondary) |
| Jaksch 2025, "Successive generation of nontrivial Riemann zeros from a Wu-Sprung type potential" | arxiv.org/abs/2510.16759 | no | empirical C_n = 2(-1)^n delta_n cos(int sqrt(Z_n - V)); no second order, primes, mean drift or GUE | B, first order only | full text (HTML) |
| Novicenko, Ruseckas, Anisimovas 2019, "Quantum dynamics in potentials with fast spatial oscillations" | Phys. Rev. A 99, 043608; arXiv:1903.04971 | yes | V_eff = -<g^2> Phi^2 + rho | B3 mechanism (forward) | pp. 1-3 |
| Rahav, Gilary, Fishman 2003, "Time independent description of rapidly oscillating potentials" | PRL 91, 110404; arXiv:nlin/0302023 | yes | Kapitza-type V_eff for time-oscillating potentials | B3 analogue | snippet |
| Marchenko, Marchenko, Zolotarev 2021, "On a Spectral Inverse Problem in Perturbation Theory" | J. Math. Phys. Anal. Geom. 17(1), 95-115, doi 10.15407/mag17.01.095 | yes | recover V up to O(||V||^2) from eigenvalues plus eigenfunction values | B1 related | pp. 1-4 |
| Guo, Xu, Zhang 2019, "On the Second-order Frechet Derivatives of Eigenvalues of Sturm-Liouville Problems in Potentials" | arXiv:1903.07794 | no | second derivatives of eigenvalues in the potential | B1 related (forward) | abstract |
| Colin de Verdiere 2011, "A semi-classical inverse problem II: reconstruction of the potential" | Progr. Math. 292; arXiv:0802.1643 | yes | potential determined by semiclassical spectrum | B1 context | snippet |
| van Zyl, Hutchinson 2003 | PRE 67, 066211; arXiv:nlin/0304038 | yes | two inversions; gradient 2 sum(eps_n - E_n) phi_n^2; no drift, no Fourier | B background | full text (ar5iv) |
| Schumayer, van Zyl, Hutchinson 2008 | arXiv:0811.1389 | yes (journal CHECK) | Marchenko inversion, multifractal; no drift, no Fourier | B background | full text (ar5iv) |
| Ujfalusi, Varga, Schumayer 2011, "Quantum chaos in one dimension?" | arXiv:1103.0433 | yes (journal CHECK) | GOE spectra; amplitude "larger and larger" with N; no law | B3 related | full text (ar5iv) |
| Wu and Sprung 1993; Ramani, Grammaticos, Caurier 1995; Mussardo 1997; Schumayer and Hutchinson 2011 review (arXiv:1101.3116) | PRE 48, 2595; PRE 51, 6323; arXiv:cond-mat/9712010 | yes (Mussardo: preprint) | original potential; GUE potentials; primes potential | B background | snippets only |

Hayashi and Sakai 2026 was not found in three searches.

## 3. BibTeX (verified unless marked CHECK)

```bibtex
@article{Fujii1982, author={Fujii, Akio}, title={On the uniformity of the distribution of the zeros of the {R}iemann zeta function. {II}}, journal={Comment. Math. Univ. St. Paul.}, volume={31}, number={1}, pages={99--113}, year={1982}}
@article{Fujii1992III, author={Fujii, Akio}, title={Some observations concerning the distribution of the zeros of the zeta functions. {III}}, journal={Proc. Japan Acad. Ser. A Math. Sci.}, volume={68}, number={5}, pages={105--110}, year={1992}, doi={10.3792/pjaa.68.105}}
@article{Fujii1988II, author={Fujii, Akio}, title={Zeta zeros and {D}irichlet {L}-functions. {II}}, journal={Proc. Japan Acad. Ser. A Math. Sci.}, volume={64}, number={8}, pages={296--299}, year={1988}}
@incollection{Fujii1999, author={Fujii, Akio}, title={Explicit formulas and oscillations}, booktitle={Emerging Applications of Number Theory}, series={IMA Vol. Math. Appl.}, volume={109}, publisher={Springer}, year={1999}, pages={219--267}}
@misc{Suzuki2025, author={Suzuki, Masatoshi}, title={Detecting zeros of {D}irichlet {L}-functions via the {R}iemann zeta-function}, year={2025}, eprint={2508.17701}, archivePrefix={arXiv}}
@misc{DurkanHughesPearceCrump2026, author={Durkan, Benjamin and Hughes, Christopher and Pearce-Crump, Andrew}, title={Generalisations of the {L}andau--{G}onek Theorem and applications to mean values of zeta}, year={2026}, eprint={2601.18025}, archivePrefix={arXiv}}
@article{Gonek1984, author={Gonek, S. M.}, title={Mean values of the {R}iemann zeta-function and its derivatives}, journal={Invent. Math.}, volume={75}, number={1}, pages={123--141}, year={1984}, note={CHECK last page: 141 or 142}}
@incollection{Gonek1993, author={Gonek, S. M.}, title={An explicit formula of {L}andau and its applications to the theory of the zeta-function}, booktitle={A tribute to Emil Grosswald}, series={Contemp. Math.}, volume={143}, pages={395--413}, year={1993}}
@article{KarabulutYildirim2011, author={Karabulut, Y. and Y{\i}ld{\i}r{\i}m, C. Y.}, title={On some averages at the zeros of the derivatives of the {R}iemann zeta-function}, journal={J. Number Theory}, volume={131}, pages={1939--1961}, year={2011}}
@article{PearceCrump2025, author={Pearce-Crump, Andrew}, title={Moments of the {R}iemann zeta function at its local extrema}, journal={Mathematika}, volume={71}, number={4}, pages={e70035}, year={2025}}
@misc{Jaksch2025, author={Jaksch, Peter}, title={Successive generation of nontrivial {R}iemann zeros from a {W}u-{S}prung type potential}, year={2025}, eprint={2510.16759}, archivePrefix={arXiv}}
@article{Novicenko2019, author={Novi{\v c}enko, Viktor and Ruseckas, Julius and Anisimovas, Egidijus}, title={Quantum dynamics in potentials with fast spatial oscillations}, journal={Phys. Rev. A}, volume={99}, pages={043608}, year={2019}, doi={10.1103/PhysRevA.99.043608}}
@article{MarchenkoMarchenkoZolotarev2021, author={Marchenko, V. A. and Marchenko, A. V. and Zolotarev, V. A.}, title={On a Spectral Inverse Problem in Perturbation Theory}, journal={J. Math. Phys. Anal. Geom.}, volume={17}, number={1}, pages={95--115}, year={2021}, doi={10.15407/mag17.01.095}}
@article{WuSprung1993, author={Wu, Hua and Sprung, D. W. L.}, title={Riemann zeros and a fractal potential}, journal={Phys. Rev. E}, volume={48}, number={4}, pages={2595--2598}, year={1993}, doi={10.1103/PhysRevE.48.2595}}
@article{Ramani1995, author={Ramani, A. and Grammaticos, B. and Caurier, E.}, title={Fractal potentials from energy levels}, journal={Phys. Rev. E}, volume={51}, number={6}, pages={6323--6326}, year={1995}, doi={10.1103/PhysRevE.51.6323}}
@article{vanZylHutchinson2003, author={van Zyl, Brandon P. and Hutchinson, David A. W.}, title={Riemann zeros, prime numbers, and fractal potentials}, journal={Phys. Rev. E}, volume={67}, pages={066211}, year={2003}, doi={10.1103/PhysRevE.67.066211}}
@misc{Ujfalusi2011, author={Ujfalusi, L{\'a}szl{\'o} and Varga, Imre and Schumayer, D{\'a}niel}, title={Quantum chaos in one dimension?}, year={2011}, eprint={1103.0433}, archivePrefix={arXiv}, note={CHECK journal reference}}
@misc{Schumayer2008, author={Schumayer, D{\'a}niel and van Zyl, Brandon P. and Hutchinson, David A. W.}, title={Quantum mechanical potentials related to the prime numbers and {R}iemann zeros}, year={2008}, eprint={0811.1389}, archivePrefix={arXiv}, note={CHECK journal reference}}
```

## 4. Search queries used

**A (15, plus one on the Fujii 1982 zbMATH review):**

1. Fujii "On a theorem of Landau" II sum over zeros e^{i gamma log(gamma/(2 pi e alpha))} mu(q)/phi(q)
2. Fujii "uniformity of the distribution of the zeros" II rational alpha
3. Gonek "An explicit formula of Landau..." sum x^rho uniform
4. Fujii sum over zeros "\frac{\gamma}{2\pi e\alpha}" rational irrational "\mu(q)" "\varphi(q)"
5. Kalpokas Steuding "value-distribution ... critical line" sum chi(rho)
6. Fujii "Some observations concerning the distribution of the zeros" II III Dirichlet Gauss sum
7. Steuding "Dirichlet series associated to periodic arithmetic functions and the zeros of Dirichlet L-functions"
8. Garunkstis Kalpokas "Sum of the periodic zeta-function over the nontrivial zeros"
9. Gonek "Mean values of the Riemann zeta-function and its derivatives" lemma chi(1-s)
10. mean of e^{2 i theta(gamma)} Gram points Hanga Hughes "Probabilistic models for Gram's law"
11. Pearce-Crump Hughes Martin heuristic chi(rho) "Shanks' conjecture"
12. sum over zeros of Dirichlet L-function twisted by functional equation factor, Gauss sum, Karabulut Yildirim
13. Fujii "Some observations ... III" Proc. Japan Acad. 68 1992 abstract
14. Conrey Ghosh Gonek "Simple zeros of the Riemann zeta-function" chi(1-s) method
15. Garunkstis Kalpokas "Sum of the Lerch zeta-function over nontrivial zeros of the Dirichlet L-function"

**B (26, counting three variants of query 2 and repeat phrasings):**

1. Wu-Sprung potential fluctuation WKB first order 2025 arXiv
2. Hayashi Sakai 2026 Riemann zeros potential reconstruction (three variants)
3. inverse Sturm-Liouville second-order perturbation Hochstadt Hald Borg
4. Schumayer van Zyl Hutchinson multifractal
5. Wu-Sprung 2026 "ln p" oscillations trace formula inverse
6. "inverse spectral" "second order" "level repulsion" Newton isospectral
7. semiclassical inverse beyond leading order Abel "RKR" higher-order WKB
8. Ramani Grammaticos Caurier GUE fractal
9. Mussardo quantum mechanical potential primes
10. Ujfalusi Varga Schumayer "Quantum chaos in one dimension?"
11. rapidly oscillating static potential effective potential Kapitza spatial analogue
12. potential from GUE eigenvalues mean drift logarithmic
13. Riemann zeros inverse scattering potential Fourier "log p + log q"
14. Wu Sprung 1993 abstract / 1995 reply
15. Gelfand-Levitan perturbation expansion second-order term
16. Colin de Verdiere semi-classical inverse problem II
17. static rapidly oscillating spatial potential V_eff short-wavelength averaging
18. "Wu-Sprung"/"fractal potential" "log log"/"number variance"/Selberg growth
19. second-order perturbation inverse problem normal modes combination wavenumbers
20. Riemann zeros Schrodinger potential reconstruction 2024 2025 fractal convergence large N
21. semiclassical inverse Bohr-Sommerfeld pseudo-orbits "ln p + ln q"
22. Poschel Trubowitz second derivative of eigenvalue Hessian

## 5. Limits

- Fujii's own papers are scanned PDFs on Project Euclid that could not be read, and zbMATH refused access. Every Fujii statement is second-hand (Suzuki 2025, a review summary). Check the exact normalisation and hypotheses of Fujii 1982 Cor. 5 and the 1992 L-function theorem against the originals before citing equation numbers.
- Fujii's long 1991 paper (Comment. Math. Univ. St. Paul. 40, 125-231) was not seen; it may contain the L-function formula explicitly.
- The reduction to (q/phi(q)) mu(a) chi(a) conj(chi(b))/phi(a) is the helper's own inference from Suzuki's Theorem 4, not a quoted result.
- Wu and Sprung 1993, Ramani et al. 1995, Mussardo 1997 and the Schumayer-Hutchinson review were seen only through snippets. A Fourier analysis or drift remark inside them cannot be ruled out.
- Hayashi and Sakai 2026 could not be located in this search.
- No MathSciNet or Google Scholar citation-forward search was possible. Poschel-Trubowitz and the Soviet inverse-problem literature (Levitan, Marchenko books) were not checked for second-order expansions.
- "Not found" for B1 to B3 means not found in these searches, not proved absent. The physical mechanism of B3 is known in the forward direction, so the paper should cite Novicenko et al. and claim only the inverse-problem consequence.
- Gram's-law literature (Hanga's thesis section "Fujii's conjecture for Gram's Law", Trudgian) was not opened; it may restate the a = b = 1 mean.
