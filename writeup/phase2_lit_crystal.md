# Literature check, phase 2: the "particle in a box" picture (P1) and the "crystal of zeros" picture (P2)

> Note added 17 December 2026: every quotation in this report was checked against the original sources. The corrections (a few dates, versions, titles and reworded quotations) are listed in `quote_check_phase2.md`; where the two differ, that file is right.

Date of search: 10 December 2026. Tools: web search, page fetch, arXiv listing queries, arXiv TeX sources read as text. No MathSciNet, no zbMATH, no library access.
Work done: 19 web searches, 5 arXiv listing queries, 3 arXiv metadata look-ups, 47 arXiv TeX sources downloaded (about 40 of them relevant), 9 page fetches (6 failed, see "Limits").

**Main finding.** The two pictures are known as formulas. They were not found as physical statements.

* The formula behind both pictures is printed. The closest source is X. Zhu, arXiv:2608.24827 (Aug 2026). He writes the restricted Weil form as "a rank-one pole term plus a frequency multiplier" and calls the multiplier "the Weil symbol". His symbol is exactly the V(t) of (P2). CCM print the same formula in their Section 3.1.
* Nobody I found calls the symbol an energy-momentum relation, or calls the window a box with a particle in it, or calls the form the energy of a band-limited wave in a crystal made of the zeros.
* Dyson's quasicrystal idea has been made exact (Arias de Reyna 2024). I found no paper that links it to the restricted Weil form of CCM.
* The Wu-Sprung valley has no published link to the Weil form or to Connes's operator.

Short verdicts:

| | Verdict |
|---|---|
| Q1 zeros as a 1D crystal with Fourier peaks at ln p^m | **KNOWN** as an exact Fourier pair (Guinand 1959, Arias de Reyna 2024). The zeros are **not** a Fourier quasicrystal in the strict sense (Kurasov-Sarnak 2020; Arias de Reyna 2024). Physics models exist but are different from (P2). |
| Q2 operators with prime-sum potentials or delta potentials at zeros or at log p | **PARTLY KNOWN.** Delta mirrors tied to primes: Sierra 2014, 2019. Impurities labelled by primes on a ring: LeClair-Mussardo 2024. Tight-binding chain with sites at the zeros: Varma-Pilati-Kravtsov 2016. **NOT FOUND:** delta potentials at the zeros in a Schrodinger or Kronig-Penney model; a potential equal to the prime cosine sum. |
| Q3 (P1) as a formula | **KNOWN.** CCM 2025 Section 3.1; Zhu 2026 Section 1.2; Suzuki 2026 Section 1.2; Connes-Kastoris 2026 Sections 2.4 and 8.5. |
| Q3 (P1) in physical words | **NOT FOUND.** |
| Q3 (P2) as a formula | **KNOWN.** Zhu 2026 (symbol, band-limited functions, "wells"); Suzuki 2026 (sum over zeros on a Paley-Wiener space). |
| Q3 (P2) in physical words | **NOT FOUND.** |
| Q4 Wu-Sprung valley linked to the Weil form, or built from primes only | **NOT FOUND.** |

---------------------------------------------------------------------------------------------------

## Q1. Dyson's quasicrystal and its follow-ups

**Verdict: KNOWN as mathematics, with a correction. PARTLY KNOWN as physics.**
The Fourier pair "zeros on one side, ln p^m on the other" is classical and has been written out exactly. But the zeros are not a quasicrystal in the strict modern sense. Physical models that treat the zeros or the primes as a crystal exist. None of them is (P2).

### What Dyson said

I could not open Dyson's essay (the AMS server answered "403 Forbidden"). I have two of his sentences only through other papers:

* Through Schumayer-Hutchinson (TeX read): "A fourth joke of nature is a similarity in behavior between quasi-crystals and the zeros of the Riemann Zeta function."
* Through Arias de Reyna (TeX read), in his italics: "if the Riemann hypothesis is true, then the zeros of the zeta-function form a one dimensional quasi-crystal".

Reference: F. Dyson, "Birds and Frogs", Notices Amer. Math. Soc. 56 (2) (2009) 212-223.

### The exact statement: Arias de Reyna 2024 (read in full)

J. Arias de Reyna, "Explicit formula and quasicrystal definition", arXiv:2402.10604 (v2, March 2025). A short note. Main theorem, in his words:

"The Riemann hypothesis is equivalent to say that the measure
mu = - sum_{n} Lambda(n)/sqrt(n) (delta_{log n} + delta_{-log n}) + 2 cosh(x/2) dx
is a tempered distribution. If this is true the measure mu is the Fourier transform of the tempered distribution
sum_gamma delta_{gamma/2 pi} - 2 theta'(2 pi t) dt".

(I replaced his TeX symbols by plain text; theta is the Riemann-Siegel phase.)

In plain words: put a unit point mass at every zero and subtract the smooth mean density. Its Fourier transform is a comb of point masses at plus and minus ln(p^m) with weight ln p / p^(m/2), minus a smooth exponential. This is exactly the statement "density of zeros = smooth part minus prime cosine sum" read as a pair of measures. It needs RH to make sense for all primes at once.

He also says:

* "Among these Fourier quasi-crystals there are none corresponding to the zeros of the zeta function." (He means the Kurasov-Sarnak and Olevskii-Ulanovskii classification.)
* "Dyson appear to refer to Weil's explicit formula, but one finds that Weil's explicit formula do not say exactly what Dyson claim."
* "Guinand in 1959 gave almost exactly what Dyson have in mind".
* "This is a trivial observation, but after so many years without anybody writing this explicitly I think it is not entirely superfluous."

He proposes a wider definition of quasicrystal (subtract a smooth density on both sides) so that Dyson's sentence becomes true.

Note for (P2): the delta peaks at the zeros appear only in this limit, with all primes, and only under RH. With primes up to c the potential is a smooth, almost periodic function. It has no delta peaks.

### The classification: Kurasov-Sarnak and Olevskii-Ulanovskii (introductions read)

* P. Kurasov, P. Sarnak, "Stable polynomials and crystalline measures", arXiv:2004.05678; J. Math. Phys. 61, 083501 (2020) (journal data from Arias de Reyna's reference list). They build new Fourier quasicrystals from the spectra of quantum graphs. About the zeros, one sentence in the Introduction: "Various examples of crystallline measures that are not Dirac combs were constructed by Guinand [Gu59]. Note however that his example 4 page 264 coming from the explicit formula in the theory of primes does not give a Fourier quasicrystal, even assuming the Riemann hypothesis." They cite Dyson once: a classification "is probably very difficult".
* A. Olevskii, A. Ulanovskii, "Fourier quasicrystals with unit masses", arXiv:2009.12810. Theorem: every Fourier quasicrystal with unit masses is the zero set of an exponential polynomial with real simple zeros. The paper does not mention zeta.
* F. Goncalves, "A classification of Fourier summation formulas and crystalline measures", arXiv:2312.11185 (abstract only). It extends both results and gives "a new construction using eta-quotients, generalizing an old example of Guinand".
* F. Goncalves, B. Kerr, O. Klurman, G. Vedana, "The Riemann zeta function at the zeros of real-rooted trigonometric polynomials", arXiv:2610.26705 (abstract and introduction read). The zero set of such a polynomial is a Kurasov-Sarnak quasicrystal. They prove that at most 2/3 of its points in [T, 2T] can be zeros of zeta (limsup). The same holds for the spectrum of a finite quantum graph. So a true quasicrystal cannot sit mostly on the zeros.
* A. Bondarenko, D. Radchenko, K. Seip, "Fourier interpolation with zeros of zeta and L-functions", arXiv:2005.02996 (introduction read). A second Fourier duality: a function is fixed by its values at the zeros and the values of its Fourier transform at ln(sqrt n)/(2 pi). They call the Riemann-Weil formula "a multiplicative" duality "between the zeta zeros and a distinguished sequence of integers".
* Lagarias: I did not find a paper of his that works out the zeros as a quasicrystal. His survey "Mathematical quasicrystals and the problem of diffraction" (2000) was not opened. **Not checked.**
* A. P. Guinand, "Concordance and the harmonic analysis of sequences", Acta Math. 101 (1959) 235-271: second-hand only (Kurasov-Sarnak, Arias de Reyna).

### Physics papers that use the crystal picture

* **M. Shaughnessy, arXiv:2410.03673** (TeX of the current version read in full; arXiv lists v13 of 4 Dec 2026 under the title "Quasicrystal Scattering and the Riemann Zeta Function"; the TeX title is "Quasicrystal Scattering and the Riemann Hypothesis"). It goes the opposite way to (P2). The atoms are at the primes, not at the zeros: "We construct a one-dimensional quasicrystal by placing scatterers at positions chi_n = ln(p_n), the logarithms of the primes." The scattering amplitude is the prime sum sum_n p_n^(-2 pi i k). It has peaks at gamma/(2 pi). The potential is "V(x) = sum_n delta(x - x_n)". There is no Schrodinger equation, no wave function, no band-limited probe, no Weil form. The appendix is titled "Proof of the Riemann Hypothesis". It starts from a "Guess" that the prime comb is a Fourier quasicrystal and then uses this guess as a fact. The paper is not refereed. **Do not rely on its claims.** Its numerical picture (peaks at the zeros) is the classical explicit formula.
* **V. K. Varma, S. Pilati, V. E. Kravtsov, "Conduction in quasi-periodic and quasi-random lattices: Fibonacci, Riemann, and Anderson models"**, arXiv:1607.06276, Phys. Rev. B 94, 214204 (2016) (abstract, introduction and the section "Riemann lattice" read). This is the nearest thing to "a crystal with atoms at the zeros". Quote: "we pursue its physical implications by defining a lattice with points located at the values gamma_n > 0. We refer to this model as the Riemann lattice." It is a tight-binding chain. The hopping between neighbours is set by the rescaled gap between zeros. They state Dyson's claim as k_m = log p^m. Result: the chain is an insulator at almost all fillings and behaves "more like a non-deterministic random model, rather than a quasicrystal, in apparent contrast to Dyson's proposal". No primes enter the Hamiltonian. No band-limited waves. No Weil form.
* **S. Torquato, G. Zhang, M. de Courcy-Ireland**, arXiv:1802.10498 and arXiv:1804.06279 (introduction passages read). They scatter waves off the primes in an interval and find dense Bragg-like peaks. On the zeros they say only that the zeros are "disordered but hyperuniform" and that Dyson "suggested an approach to the Riemann Hypothesis where one first classifies all one-dimensional quasicrystals". Earlier: Torquato, Scardicchio, Zachary, arXiv:0809.0449 (abstract only).
* **A. Humeniuk, C. Ramsey, N. Strungaru**, arXiv:2406.13687, J. Aust. Math. Soc. 119 (2025) (abstract only): the diffraction of the primes at their natural positions "is absolutely continuous, showing no bright spots (Bragg peaks)".
* **J. Sakhr, R. K. Bhaduri, B. P. van Zyl**, arXiv:nlin/0212042, Phys. Rev. E 68, 026206 (2003) (abstract read; already in refs.bib): the truncated sum over zeros produces "high resolution spectral lines" "at all powers of primes". This is the diffraction pattern of the zeros, computed.
* **B. Rodgers**, arXiv:1203.3275, Q. J. Math. 64 (2013) (abstract read; in refs.bib): the pair correlation of the zeros at large scale has the prime structure conjectured by Bogomolny and Keating. Berry 1988 (in refs.bib, not opened now) is the physics source for prime peaks in the form factor of the zeros.
* Standard formula. Schumayer-Hutchinson (TeX read) print the density of zeros as a smooth part plus "d_osc(T) = -(1/pi) sum_p sum_r ln(p) cos(r T ln p) / p^(r/2)" and credit Berry. This is the V(t) of (P2) up to a constant factor.

### What I did not find

A paper that says: the crystal of zeros, seen through a window of length ln c, is the restricted Weil form. Neither Arias de Reyna nor any physics paper above mentions CCM, Connes or the Weil quadratic form. How hard I looked: 4 web searches, 2 arXiv listing queries, 12 sources read.

---------------------------------------------------------------------------------------------------

## Q2. Operators with prime-sum potentials, or delta potentials at the zeros or at log p

**Verdict: PARTLY KNOWN.** Several models put delta-type scatterers at places tied to the primes or to the integers. One model puts lattice sites at the zeros. None has a potential equal to the density of zeros, and none is probed by band-limited waves. None uses the Weil form.

### LeClair and Mussardo 2024 (read in full)

A. LeClair, G. Mussardo, "Riemann zeros as quantized energies of scattering with impurities", arXiv:2307.01254, JHEP 2024 (04) 062.

* **The system.** One particle on a circle of length R. N impurities sit on the circle "with no particular location". Each impurity only transmits (no reflection). Quote: "Consider a single particle of momentum p moving on a circle of circumference R without any internal degree of freedom." The quantisation rule is the Bethe ansatz equation: p_n R + sum_j phi_j(p_n) = 2 pi (n - 1/2).
* **The dispersion relation.** They choose "p(E) = E log(E / 2 pi e)". For the exact zeros they take p(E) = 2 theta(E), twice the Riemann-Siegel phase. So their momentum is the smooth counting function of the zeros.
* **The impurities.** Impurity j carries the j-th prime. Its phase is phi_j(E) = -2 Im log(1 - e^(-i E log p_j) / p_j^sigma). The sum of the phases is 2 arg zeta(sigma + iE).
* **Input.** The primes and the Gamma factor. The zeros are not put in. But the dispersion relation and the phases are chosen by hand to reproduce the known equation theta(t_n) + arg zeta(1/2 + i t_n) = (n - 3/2) pi of Franca and LeClair.
* **Claims.** "the solutions of the Bethe Ansatz equation are exactly the Riemann zeros". And: "the validity of the Riemann Hypothesis becomes equivalent to the physical condition of completeness of the Bethe Ansatz solutions". They say plainly that "Understanding" is "different from proving". With 1000 impurities the 100th zero comes out as 236.521 (true 236.524). With the Davenport-Heilbronn function (no Euler product) the equation has no solution for n = 44 and 45.
* **Relation to (P1).** Close in words, different in content. Both have a particle on a segment or ring, a chosen "dispersion relation", and primes as scatterers with phases E log p. But in their model the zeros are the allowed energies. In (P1) the height t is the momentum and the density of zeros is the energy function. Their dispersion relation is the integral of ours.
* **My own remark (not in the paper; algebra checked by hand only).** Differentiate their total phase with respect to E and divide by 2 pi. The result is 2 theta'(E)/(2 pi) - (1/pi) sum_p sum_m (log p / p^(m sigma)) cos(m E log p). At sigma = 1/2 and with the primes cut at c this is the symbol of the restricted Weil form. In physics the derivative of a scattering phase is called the time delay. So the symbol of (P1) is the total time delay of the LeClair-Mussardo ring, and each prime power delays by m log p. They do not say this.
* **Naming warning.** If you call the symbol a "dispersion relation", readers of this paper will think of p(E) = E log(E/2 pi e).

### Mussardo 1997 (read up to the derivation of the potential)

G. Mussardo, "The Quantum Mechanical Potential for the Prime Numbers", arXiv:cond-mat/9712010 (preprint). A semiclassical potential whose energy levels are the prime numbers themselves. Abstract: "The sequence of the prime numbers fulfils the criterion and the corresponding one-dimensional quantum potential is explicitly computed in a semi-classical approximation." It is a Wu-Sprung-type inversion with the primes as levels. It has no zeros, no prime sum in the potential, no hops.

### Schumayer and Hutchinson 2011 (bound-state subsection read in full; rest by keyword)

D. Schumayer, D. A. W. Hutchinson, "Colloquium: Physics of the Riemann hypothesis", Rev. Mod. Phys. 83, 307-330 (2011), arXiv:1101.3116.

* Subsection "Bound state models" (III.B.2 by my count): Wu-Sprung, Ramani et al., van Zyl-Hutchinson, Schumayer et al., Mussardo. All are potentials found by inverting a spectrum. Fractal dimension 1.5 for the zeros and 1.8 for the primes.
* Subsection "Scattering state models" (keyword search): Pavlov-Faddeev, Joffily, Chadan-Musette, Khuri, Bhaduri-Khare-Law, Berry-Keating, Sierra.
* Section "Condensed matter physics": the only place where "crystal" appears. It holds the Dyson quote above and then goes on to lattice sums. No model.
* Zero hits in the whole review for: Kronig, "delta potential", "Dirac comb", "dispersion relation", "tight-binding", hopping, "band-limited", Weil, Bombieri, Burnol.
* They note that Connes reads the zeros "as gaps, missing lines from the otherwise continuous energy spectrum rather than discrete energy levels".

### Sierra's delta-mirror models (abstracts and key passages read)

* G. Sierra, "The Riemann zeros as energy levels of a Dirac fermion in a potential built from the prime numbers in Rindler spacetime", arXiv:1404.4252, J. Phys. A 47 (2014) 325204. Abstract: "The action contains a sum of delta function potentials that can be viewed as partially reflecting moving mirrors." The mirrors sit at l_n proportional to sqrt(n). A ray that bounces once off mirror n returns after the time log n. The primitive orbits have periods log p. The Hamiltonian between mirrors is the Berry-Keating (xp + px)/2. Result: "for generic values of theta the spectrum is a continuum, where the Riemann zeros are missing, as in the adelic Connes model. However, for some values of theta, related to the phase of the zeta function, the Riemann zeros appear as discrete eigenvalues immersed in the continuum."
* G. Sierra, "The Riemann zeros as spectrum and the Riemann hypothesis", arXiv:1601.01797, Symmetry 11 (2019) 494. Abstract: delta function potentials "localized on the square free integers". Mirror positions l_n = n^(1/2). Reflection coefficients mu(n)/n^(1/2), with mu the Moebius function. The eigenvalue condition contains sum mu(n)/n^(1/2 + iE) = 1/zeta(1/2 + iE). He says: "we are not able to find a single Hamiltonian encompassing all the zeros at once." He proposes "an interferometer" with "an array of semitransparent mirrors, or beam splitters, placed at positions related to the logarithms of the prime numbers." The abstract says the model "suggests a proof of the Riemann hypothesis in the limit where the potentials vanish"; that is his claim, not an accepted result.
* Relation to (P1). This is the published model nearest to "hops by log n on a line". But the weights are mu(n)/sqrt(n) (they build 1/zeta), not Lambda(n)/sqrt(n). The particle is a massless Dirac fermion. The zeros appear only after tuning a boundary phase to the phase of zeta. It is not the Weil form.

### Others

* **Berry-Keating 2011**, "A compact hamiltonian with the same asymptotic mean spectral density as the Riemann zeros", J. Phys. A 44 (2011) 285203 (publisher page, through a summarising reader; paraphrase). Classical Hamiltonian (x + 1/x)(p + 1/p). All orbits bounded. The first two terms of the mean level density agree with those of the zeros. No primes, no fluctuating part.
* **Remmen 2021**, "Amplitudes and the Riemann Zeta Function", arXiv:2108.07820, Phys. Rev. Lett. 127, 241602 (abstract read). A scattering amplitude with poles at masses m_n^2 = mu_n^2, where zeta(1/2 + i mu_n) = 0. Zeta is the input. "Requiring real masses corresponds to the Riemann hypothesis". No potential, no primes as objects.
* **Z. Pei 2025**, "Riemann zeros and the KKR determinant", arXiv:2504.07928 (abstract and key lines read; preprint). Rewrites the counting function of the zeros in the form "scattering phase + structure constant" known from the KKR band-structure method. Mentions the Kronig-Penney model as an analogy. The scattering phase is taken to be arg zeta. No crystal of zeros.
* **J. C. Hateley 2025**, "A Chiral Adelic Dirac Operator and the Spectral Realization of the Riemann Zeros", arXiv:2511.18309 (abstract and keyword lines; preprint). A periodic (Mathieu-type) potential at the real place, with Bloch bands, plus a "prime-indexed mass deformation". The zeros are tied to jumps of a spectral shift function. Different object.
* **Cassettari et al. 2024**, arXiv:2410.13988 (abstract only): traps whose levels are the primes or log n. Not about zeros.
* **Kronig-Penney.** Two searches. No model with delta potentials at the zeros was found. The nearest items are Sierra's mirrors, the Riemann lattice of Varma et al., and Pei's analogy.

---------------------------------------------------------------------------------------------------

## Q3. Has anyone written the restricted Weil form as (P1) or (P2)?

**Verdict: the formulas are KNOWN. The physical wording was NOT FOUND.**

### (P1) as a formula: KNOWN

* **CCM 2025**, arXiv:2511.22755, Section 3.1 "The quadratic form QW_lambda", first displayed formula (local TeX read):
  `QW_lambda(f,f) = int |fhat(t)|^2 (2 d_t theta(t) / 2 pi) dt + 2 Re( fhat(i/2) conj fhat(-i/2) ) - sum_{1<n<=lambda^2} Lambda(n) <f | T(n) f>`,
  with `<f | T(n) g> = n^(-1/2) ( (f^* * g)(n) + (f^* * g)(1/n) )`. So the smooth part is a multiplier in t equal to the mean density of zeros, the pole part is rank one, and the primes are the operators T(n), which shift by log n. CCM call theta "the angular Riemann-Siegel function".
* **Zhu 2026**, arXiv:2608.24827, Section 1.2, the two formulas labelled Q and symbol (numbers (2) and (3) by my count; TeX read). For f supported in [-L, L] and F = fhat:
  `Q(f) = 2 F(i/2)^2 + (1/2 pi) int |F(t)|^2 Psi_L(t) dt`,
  `Psi_L(t) = Re psi(1/4 + it/2) - log pi - sum_{log n < 2L} (2 Lambda(n)/sqrt n) cos(t log n)`.
  His words: "because supp(f * f~) is in [-2L, 2L], only prime powers with log n < 2L contribute, and (Q) is exactly a rank-one pole term plus a frequency multiplier." He names Psi_L "the Weil symbol". Elsewhere: "the prime terms are shift operators". Note his window is [-L, L], so his e^(2L) is your c.
* **Suzuki 2026**, arXiv:2606.09096, Section 1.2 (TeX read): "Formally, A_a may be viewed as an integral operator with difference kernel k(x-y), where k(t) = sum_{xi(1/2+i gamma)=0} e^{-i gamma t} is understood as a distribution." This is the statement "truncated convolution whose kernel is the Fourier transform of the zeros".
* **Connes-Kastoris 2026**, arXiv:2612.11934 (7 Dec 2026; now on arXiv; TeX read). Section 2.4: in the log variable F(e^s) = C(s) = <U(s)G, G> with "(U(s)G)(t) = G(t+s)", called "the unitary translation group". The prime term is W_p(F) = (log p) sum_m p^(-m/2) (F(p^m) + F(p^(-m))). Remark in Section 8.5: the archimedean term equals -int |Rhat(tau)|^2 m(tau) d tau with m(tau) ~ log|tau|; "This is the Fourier multiplier form of the archimedean term in [CCM] (digamma symbol)."
* **Connes-van Suijlekom 2025**, arXiv:2511.23257 (local TeX read). Main theorem: "the quadratic form with Schwartz kernel D~(x - y)" on L^2([-L/2, L/2]). They say that "the Toeplitz matrix is replaced by a convolution operator with continuous kernel h(x - y)". So the Toeplitz and truncated-convolution structure is the stated starting point of the whole programme.
* **Kim et al. 2026**, arXiv:2607.24830 (unrefereed; sections read): in the regime with primes "the operator symbol carries the primes"; they work with "the truncated von Mangoldt symbol D_X(xi) = sum_{n<=X} Lambda(n)/sqrt(n) cos(xi log n)" and say "the nontrivial zeros are not eigenvalues but the error term of the prime symbol".
* **ACL 2026** (from the earlier note): "In the variable t = log u the archimedean term is, up to bounded operators, the Fourier multiplier log|tau|".

### (P1) in physical words: NOT FOUND

Word search in the TeX of CCM, Connes-van Suijlekom, Connes 2026, Groskin (two papers), ACL, Zhu, Suzuki (four papers), Connes-Kastoris, Kim et al., Connes-Consani "The scaling Hamiltonian", Danesh 2611.10726:

* "Wiener-Hopf": 0 hits. "truncated convolution": 0 hits.
* "Toeplitz": Connes-van Suijlekom (title topic), CCM, ACL, one hit in Suzuki 2023.
* "symbol" in the multiplier sense: Zhu, Kim et al., Connes-Kastoris, ACL.
* "dispersion": 0 hits in all of these. (Hits only in LeClair-Mussardo, Hateley and Remmen, with other meanings.)
* "particle", "kinetic", "hopping", "crystal": 0 hits in all of these.
* "potential": only in other senses (logarithmic potential theory in Zhu; the prolate equation in Connes-Kastoris).
* "energy": the value of the form (ACL, Connes-Kastoris).

### (P2) as a formula: KNOWN

* **Zhu 2026** again. Formula (Q) is the integral of |F(t)|^2 against the symbol Psi_L(t), with F band-limited. He uses the Paley-Wiener space by name ("the Paley-Wiener space PW_L^2"). He speaks of "the depth of the wells of Psi_L" and of a "well set" on which "band-limited functions can concentrate". He writes: "Capping the symbol amounts to admitting fake zeros." On the zeros side he writes Q(f) = sum_{gamma>0} 2 |fhat(gamma)|^2 under RH. He defines the "resolution height" T* = 2 pi e^(2L) as "the height below which a function band-limited to [-L,L] has enough oscillation capacity to interpolate zeros of zeta". His conditional upper bound uses a trial function made of "a canonical product over zeros with a band-limited window", that is, a wave with nodes at the zeros.
* **Suzuki 2026**, Section 7.9 (heuristic part), formula (7.7) by his numbering: the norm of vhat equals `sum_{gamma} m_gamma |vhat(gamma)|^2`, and "L^2(-a,a)^ is a Paley-Wiener space". He then identifies the space with a de Branges space.
* **Groskin 2026b**, arXiv:2607.02828 (abstract read): every quadratic value of the truncated form is the zero side of the explicit formula for "an entire, band-limited Guinand-Weil test function".
* **ACL 2026**, Section 8.7 (from the earlier note): the window resolves the Mellin variable at scale pi/log lambda; the zeros are that dense at t = 2 pi lambda^2.
* "Low-energy states have nodes at the zeros" is the CCM result itself: the Fourier transform of the ground state has real zeros that approach the zeta zeros (CCM Section 6; ACL Section 7).

### (P2) in physical words: NOT FOUND

No source calls Psi_L or the density of zeros a potential for a wave psi(t). No source speaks of a crystal, atoms, a lattice or Bragg peaks in connection with the restricted Weil form. Zhu's "wells" is the nearest word. The sign also needs care: the zeros side is a sum of |fhat(gamma)|^2 with plus signs, so the zeros act as repulsive peaks, and Zhu's "wells" are the places where the truncated symbol dips.

### Older work on the Weil form

* **Yoshida 1992**, "On Hermitian forms attached to zeta functions", Adv. Stud. Pure Math. 21, 281-325. Not opened (the Project Euclid page and PDF came back empty). Second-hand from Suzuki 2026 (read): Yoshida "pioneered" the "localization of the Weil quadratic form" to functions supported in [-a, a], "observed that RH is equivalent to its positive definiteness for every a > 0", and "initiated the variational study" of the Rayleigh quotient, on functions of period 2a cut to [-a, a], "proving that it is positive for sufficiently small a". From Zhu (read): "Yoshida proved positivity for 2L <= log 2".
* **Bombieri 2000**, "Remarks on Weil's quadratic functional in the theory of prime numbers, I", Rend. Mat. Acc. Lincei (9) 11 (2000) 183-233. Not opened (bdim.eu: expired certificate; eudml.org: 403). Second-hand from Suzuki 2026: Bombieri "addressed the minimization of the Rayleigh quotient on a Sobolev space" and on L^2 of "a finite union of intervals"; the existence of a minimizer is his Theorem 3; his continuity claim (Theorem 5) "calls for a more careful analysis". Suzuki calls CCM's operator "a refinement of Bombieri's Lagrangian". A search summary says Bombieri also studies the form in Fourier coordinates as a quadratic form in infinitely many variables with finite truncations; I could not check this. **Whether Bombieri uses the words "Toeplitz" or "convolution operator" is unknown to me.**
* **Burnol 1998-2001** (arXiv TeX; abstracts and selected sections read).
  * "The Explicit Formula in Simple Terms", arXiv:math/9810169, first two sections read in full. Section "Weil's positivity criterion and stochastic processes": Weil's distribution C satisfies C(g) = sum_rho ghat(rho - 1/2), and positivity would follow if C(F * G^c) were "the covariance" of a stationary generalised random process. This is Bochner's theorem in words: the form is the Fourier transform of a positive measure (the zeros) if and only if RH. It is the nearest older "interpretation" of the form, and it is probabilistic, not mechanical.
  * "The Explicit Formula and a Propagator", arXiv:math/9809119 (abstract and conclusion read): "the new formulation of the Explicit Formula signals a specific link with Quantum Fields, as opposed to the Hilbert-Polya operator idea (which leads rather to Quantum Mechanics)". And: "-log(|x|) is the propagator of the free Boson field in 2 dimensions".
  * "The Explicit Formula and the Conductor Operator", arXiv:math/9902080 (abstract read): the local terms of the explicit formula come from the operator "H = log(|x|) + log(|y|) (where x and y are Fourier dual variables" on each completion. This is a physical-style reading of the archimedean term and of each prime term, place by place. It is not a particle in a box.
  * "An adelic causality problem related to abelian L-functions", arXiv:math/0001013 (abstract read): "a Lax-Phillips scattering which has the property of causality if and only if the Riemann Hypothesis holds".
  * "On Fourier and Zeta(s)", arXiv:math/0112254 and "Sur les formules explicites I", arXiv:math/0101068: keyword counts only. No Toeplitz, Wiener-Hopf, dispersion or crystal.
* **Connes-Consani, "The scaling Hamiltonian"**, arXiv:1910.14368, J. Operator Theory 85 (2021) (abstract, introduction and Section 4 read). Section 4 states the conjecture that the semilocal framework with the primes p < q "suffices to prove the Weil inequality for all test functions with support in the interval (q^(-1/2), q^(1/2))". Subsection "Time versus Energy": "In our own approach however the zeros appear naturally as "times" i.e. in a dual manner". This sentence supports your Fourier-dual reading: for Connes the zeros live on the "time" side, not on the energy side. No particle, no crystal, no Toeplitz.
* **Suzuki 2026c**, "The local Weil explicit formula and related structures", arXiv:2611.33001 (abstract and Section 7.3 opening read). From the local form he recovers a canonical system and, in Section 7.3, a Krein string: "A Krein string is described by its length l > 0 and a nondecreasing right-continuous function M(y) giving the cumulative mass". So one physical-type object attached to the restricted form is already in print: a vibrating string with a mass distribution. It is not (P1) or (P2).
* **Suzuki 2026b**, "Spectral convergence associated with Weil's quadratic form", arXiv:2610.32704 (abstract read): under RH the eigenvalues of a self-adjoint extension of d/dx, defined by the local form, "converge to the distinct positive ordinates of the nontrivial zeros".
* **Bourgade-Kuan**, "Strong Szego asymptotics and zeros of the zeta function", arXiv:1203.5328 (abstract only): a Szego-type theorem for linear statistics of zeros, "known for Toeplitz operators and random matrix theory". Toeplitz in the statistical sense; not the Weil form.
* **A. A. Moran Ledezma**, arXiv:2311.08519 (abstract only): the Weil explicit sum as covariances on the Bohr compactification. Probabilistic again.
* **Li's criterion literature**: not searched separately. Bombieri-Lagarias 1999 is cited by Connes-Consani for the reduction to compact support. **Not checked.**
* Truncated Toeplitz operators on Paley-Wiener spaces are a standard subject (search result titles only: Rochberg; Baranov et al.). One search for this theory together with zeta zeros or Weil gave nothing.
* M. Desogus, arXiv:2609.20367 (abstract only): claims a proof of Weil positivity. Unrefereed. It has no physical model. I mention it only so that you know it exists.

---------------------------------------------------------------------------------------------------

## Q4. The Wu-Sprung potential and its descendants

**Verdict: NOT FOUND.** No paper connects the Wu-Sprung valley to the Weil quadratic form or to Connes's operator. No paper builds such a valley from the primes only.

What exists (most of it is already in `reference_check.md` and `novelty_exp12_exp15.md`):

* Wu-Sprung 1993; Ramani-Grammaticos-Caurier 1995; Wu-Sprung 1995 (reply); van Zyl-Hutchinson 2003; Slater 2006 and 2007; Dominici 2005 (arXiv:math/0510341, title only); Schumayer-van Zyl-Hutchinson 2008; Ujfalusi-Varga-Schumayer 2011. All build the potential from the zeros (or from the primes used as levels). Summary read now in the Schumayer-Hutchinson review, "Bound state models".
* P. Jaksch 2025, arXiv:2510.16759 (abstract read; keyword search): corrections to the smooth potential, "almost entirely dependent on the approximation error in the Riemann - von Mangoldt formula". The words prime, Weil and Connes do not occur in the body.
* M. Hayashi, K. Sakai 2026, arXiv:2608.13475 (abstract read; keyword search): the dressing-transformation operators for the zeros fall "in the GUE sector". They say the link to "arithmetic corrections associated with primes and prime powers" is still open (their lines near the end). Connes is cited once, in the introduction, as a spectral-interpretation reference. Weil is not mentioned.
* The arXiv listing for "Wu-Sprung" returns 5 papers in all; the newest is Jaksch (Oct 2025).
* "A potential from primes only". Three things carry such a name, and none is a Wu-Sprung valley: Mussardo 1997 (primes as energy levels), Sierra 2014 ("a potential built from the prime numbers" means delta mirrors), LeClair-Mussardo 2024 (impurity phases). J. J. Garcia Moreta's viXra note (in `reference_check.md`) proposes to add the oscillating part; not refereed, not re-opened now.

How hard I looked: 4 web searches, 2 arXiv listing queries, keyword search in the two newest papers.

---------------------------------------------------------------------------------------------------

## Works used

"Full text" = I read the whole TeX. "Sections" = I read the named parts of the TeX. "Abstract" = abstract only (from TeX or the arXiv listing). "Second-hand" = known only through another source. Journal data come from the arXiv listing unless marked.

| # | Work | How read | Used for |
|---|---|---|---|
| 1 | Shaughnessy, "Quasicrystal Scattering and the Riemann Zeta Function / Hypothesis", arXiv:2410.03673 (v13) | Full text | Q1 |
| 2 | Arias de Reyna, "Explicit formula and quasicrystal definition", arXiv:2402.10604 | Full text | Q1, P2 |
| 3 | LeClair, Mussardo, arXiv:2307.01254, JHEP 2024 | Full text | Q2, P1 |
| 4 | Dyson, "Birds and Frogs", Notices AMS 56 (2009) 212-223 | Second-hand (Schumayer-Hutchinson; Arias de Reyna). Download refused (403) | Q1 |
| 5 | Kurasov, Sarnak, arXiv:2004.05678, J. Math. Phys. 61 (2020) | Sections (introduction) | Q1 |
| 6 | Olevskii, Ulanovskii, arXiv:2009.12810 | Sections (introduction, theorem) | Q1 |
| 7 | Goncalves, arXiv:2312.11185 | Abstract | Q1 |
| 8 | Goncalves, Kerr, Klurman, Vedana, arXiv:2610.26705 | Sections (abstract, introduction) | Q1 |
| 9 | Bondarenko, Radchenko, Seip, arXiv:2005.02996 | Sections (introduction) | Q1 |
| 10 | Guinand, Acta Math. 101 (1959) 235-271 | Second-hand | Q1 |
| 11 | Lagarias, "Mathematical quasicrystals and the problem of diffraction" (2000) | Not opened | Q1 |
| 12 | Varma, Pilati, Kravtsov, arXiv:1607.06276, Phys. Rev. B 94, 214204 (2016) | Sections (abstract, introduction, "Riemann lattice") | Q1, Q2 |
| 13 | Torquato, Zhang, de Courcy-Ireland, arXiv:1802.10498 and 1804.06279 | Sections (introduction passages) | Q1 |
| 14 | Torquato, Scardicchio, Zachary, arXiv:0809.0449; Zhang, Martelli, Torquato, arXiv:1801.01541; Humeniuk, Ramsey, Strungaru, arXiv:2406.13687 | Abstract | Q1 |
| 15 | Sakhr, Bhaduri, van Zyl, arXiv:nlin/0212042, Phys. Rev. E 68 (2003) | Abstract | Q1 |
| 16 | Rodgers, arXiv:1203.3275, Q. J. Math. 64 (2013) | Abstract | Q1 |
| 17 | Baez, blog post "Quasicrystals and the Riemann Hypothesis" (2013) | Not read (site did not answer, two tries) | Q1 |
| 18 | Mussardo, arXiv:cond-mat/9712010 | Sections (up to the derivation of the potential) | Q2, Q4 |
| 19 | Schumayer, Hutchinson, Rev. Mod. Phys. 83 (2011), arXiv:1101.3116 | Sections ("Bound state models" in full; start of "Condensed matter physics"; density formula); rest by keyword | Q1, Q2, Q4 |
| 20 | Sierra, arXiv:1404.4252, J. Phys. A 47 (2014) 325204 | Abstract + keyword passages | Q2 |
| 21 | Sierra, arXiv:1601.01797, Symmetry 11 (2019) 494 | Abstract + introduction passage + keyword passages | Q2 |
| 22 | Berry, Keating, J. Phys. A 44 (2011) 285203 | Abstract (publisher page, through a summarising reader) | Q2 |
| 23 | Remmen, arXiv:2108.07820, PRL 127 (2021) | Abstract | Q2 |
| 24 | Pei, arXiv:2504.07928 | Abstract + keyword passages | Q2 |
| 25 | Hateley, arXiv:2511.18309 | Abstract + keyword passages | Q2 |
| 26 | Cassettari et al., arXiv:2410.13988 | Abstract | Q2 |
| 27 | Connes, Consani, Moscovici, arXiv:2511.22755 | Sections (3.1; keyword search of the whole local TeX) | Q3 |
| 28 | Connes, van Suijlekom, arXiv:2511.23257 | Sections (introduction, "The continuous kernel case", start of the distribution section; local TeX) | Q3 |
| 29 | Zhu, arXiv:2608.24827 | Sections (abstract; 1.2; parts of 1.3; start of 2; discussion passages); rest by keyword | Q3 |
| 30 | Suzuki, arXiv:2606.09096 | Sections (1.1; 1.2 up to Theorem 1; parts of 7); rest by keyword | Q3 |
| 31 | Suzuki, arXiv:2610.32704 | Abstract + keyword | Q3 |
| 32 | Suzuki, arXiv:2611.33001 | Abstract + start of 7.3 + keyword | Q3 |
| 33 | Suzuki, arXiv:2301.00421, 2206.03682 | Headings / abstract + keyword | Q3 |
| 34 | Connes, Kastoris, arXiv:2612.11934 | Sections (abstract; 2.4; remark in 8.5); rest by keyword | Q3 |
| 35 | Kim, Hong, Kim, Choi et al., arXiv:2607.24830 | Sections (abstract; 1.2-1.4; 2.1-2.2; R4) | Q3 |
| 36 | Groskin, arXiv:2607.02828; Danesh, arXiv:2611.10726 | Abstract / keyword only | Q3 |
| 37 | Andrews, Connes, La Gatta, arXiv:2611.13129 | Keyword search now; read in full earlier (see novelty_book.md) | Q3 |
| 38 | Connes, Consani, "The scaling Hamiltonian", arXiv:1910.14368 | Sections (abstract, introduction, Section 4) | Q3 |
| 39 | Burnol, arXiv:math/9810169 | Sections (first two in full) | Q3 |
| 40 | Burnol, arXiv:math/9809119, math/9902080, math/9811040, math/0001013 | Abstract (+ conclusion of the first) | Q3 |
| 41 | Burnol, arXiv:math/0112254, math/0101068 | Keyword counts only | Q3 |
| 42 | Yoshida 1992 | Second-hand (Suzuki, Zhu). Page came back empty | Q3 |
| 43 | Bombieri 2000 | Second-hand (Suzuki; a search summary). Downloads failed | Q3 |
| 44 | Bourgade, Kuan, arXiv:1203.5328; Moran Ledezma, arXiv:2311.08519; Desogus, arXiv:2609.20367 | Abstract | Q3 |
| 45 | Jaksch, arXiv:2510.16759; Hayashi, Sakai, arXiv:2608.13475 | Abstract + keyword | Q4 |
| 46 | Wu, Sprung 1993 and the other Wu-Sprung papers | Second-hand (Schumayer-Hutchinson; earlier notes) | Q4 |

Downloaded but not relevant: arXiv:1701.04699 (Sunada), 2311.02728 (Favorov), 2512.07470, 2410.23673, 2404.00583, math/0002043 (wrong number, a topology paper).

## Search queries run

Web searches (19):

1. arXiv 2410.03673 "Quasicrystal scattering and the Riemann zeta function"
2. LeClair Mussardo "Riemann zeros as quantized energies of scattering with impurities"
3. Dyson quasicrystal Riemann zeros "Fourier quasicrystal" Olevskii Ulanovskii Kurasov Sarnak Lagarias zeta zeros diffraction peaks log primes
4. Weil quadratic form "Wiener-Hopf" OR "truncated Toeplitz" OR "truncated convolution" explicit formula zeta zeros Paley-Wiener space symbol
5. Wu-Sprung potential Riemann zeros Weil quadratic form OR "Connes" OR "explicit formula" inverse scattering potential built from primes 2025 2026 arXiv
6. "Kronig-Penney" OR "Dirac comb" potential "Riemann zeros" OR "zeta zeros" delta potentials located at the zeros Schrodinger operator band structure primes
7. Lagarias "quasicrystal" Riemann zeros Dyson "explicit formula" "not a quasicrystal" OR "almost periodic" Fourier transform of zeros measure supported at log prime powers tempered
8. Wu-Sprung potential Riemann zeros 2024 OR 2025 OR 2026 new paper inverse spectral potential primes "explicit formula" fluctuation "ln p" OR "log p"
9. "dispersion relation" "density of zeros" OR "zeros of the Riemann zeta" particle "hopping" OR "tight-binding" OR "translation by log p" Weil explicit formula Hamiltonian primes "log p" lattice model zeta
10. Schrodinger operator "delta" potentials at "logarithms of the primes" OR "log p" comb scattering "Riemann zeros" resonances Kronig-Penney array primes mirrors interferometer
11. "structure factor" OR "diffraction pattern" OR "Bragg peaks" "Riemann zeros" "log p" OR "logarithms of primes" one-dimensional crystal atoms at zeros Fourier transform peaks prime powers
12. Weil explicit formula "particle in a box" OR "dispersion relation" OR "energy-momentum" zeta zeros density "Weil quadratic form" physical interpretation band-limited potential
13. "Wu-Sprung" 2026 Riemann zeros potential "Weil" OR "Connes" OR "prolate" OR "explicit formula" fluctuating part prime sum reconstruct potential from primes
14. potential "from the primes" OR "built from primes" one-dimensional Schrodinger potential Riemann zeros eigenvalues "inverse scattering" "trace formula" oscillatory corrections "cos(E log p)" Wu Sprung semiclassical correction potential prime contribution
15. Bombieri "Remarks on Weil's quadratic functional in the theory of prime numbers, I" Rend. Mat. Acc. Lincei 2000 abstract eudml
16. Yoshida "On Hermitian forms attached to zeta functions" 1992 Advanced Studies in Pure Mathematics 21 281-325 positive definite support log 2 abstract
17. "truncated Toeplitz operator" OR "truncated Wiener-Hopf" "Paley-Wiener space" measure "zeros of the Riemann zeta" OR "Weil" "explicit formula" de Branges sampling measure quadratic form sum over zeros |F(gamma)|^2
18. almost periodic potential "cos" frequencies "log p" primes Schrodinger operator "von Mangoldt" potential V(x)=sum Lambda(n) n^{-1/2} cos(x log n) density of zeros used as potential
19. "Riemann zeros" "delta function" potentials "located at the zeros" OR "at the Riemann zeros" OR "supported on the zeros" Schrodinger OR "point interactions" lattice of zeros band-limited wave nodes at zeros

arXiv listing queries (5), newest first:

1. all:"Wu-Sprung" (5 results)
2. all:quasicrystal AND (all:"zeta zeros" OR all:"Riemann zeros" OR all:"Riemann zeta") (1 result)
3. all:"Weil quadratic form" OR all:"Weil positivity" OR all:"Weil form" (42 results, up to 7 Dec 2026)
4. all:"Fourier quasicrystal" AND (all:zeta OR all:Riemann) (0 results)
5. title has "Riemann zeros" or "zeta zeros" or "Riemann zeta", and abstract has potential or Hamiltonian, and abstract has primes (8 results)

Pages fetched: IOP abstract page of Berry-Keating 2011 (answered). Failed: AMS PDF of Dyson (403); golem.ph.utexas.edu, Baez's post (no answer, twice); bdim.eu, Bombieri (expired certificate); eudml.org, Bombieri (403); Project Euclid, Yoshida (page and PDF came back empty).

Local files read: `writeup/novelty_exp19.md`, `writeup/novelty_book.md`, `papers/2511.22755/mc2arXiv.tex`, `papers/2511.23257/Araki-final-oct25.tex`; keyword search in `papers/2602.04022` and `papers/2605.20224`, in `writeup/reference_check.md`, `novelty_exp13.md`, `novelty_exp12_exp15.md`, `refs.bib`.

## Limits

* **Refused or failed downloads.** Dyson 2009 (403). Bombieri 2000 (expired certificate at one site, 403 at another). Yoshida 1992 (empty content). Baez's blog post (no answer). I did not try to get around any of these. What I say about these works is second-hand and marked so.
* **Not opened at all:** Wu-Sprung 1993 and the other Phys. Rev. E papers (known through the review and earlier notes); Guinand 1959; Lagarias 2000; Berry 1988; Bombieri 2003 (Comm. Pure Appl. Math.); the Li-criterion papers; Rochberg and the truncated-Toeplitz literature.
* **No database.** No MathSciNet, no zbMATH, no Web of Science. "Not found" means "not found by me with open web search and arXiv". Physics journals were reached only through arXiv and the open web. Zenodo, viXra, Preprints.org and HAL were not searched this time.
* **Keyword reading.** Most long papers were read in the parts named in the table and otherwise searched by keyword. A physical remark in an unread section is possible. This holds most for Zhu (about 120 000 characters, perhaps a quarter read), Suzuki 2606.09096 (about 140 000 characters, perhaps a fifth read), Connes-Kastoris, and the Sierra papers.
* **Section and formula numbers** are counted by me from the TeX. They can be off by one in the PDF. Zhu's formula numbers "(2), (3)" and "III.B.2" for the review are my counts.
* **Quotes** come from TeX that I read myself. In a few quotes I replaced TeX commands by plain text and said so. The Berry-Keating 2011 abstract came through a summarising reader and is paraphrased, not quoted. The two Dyson sentences are quoted through other authors.
* **The web search tool returns summaries.** I used them only to find papers, never as a source for a statement, except where marked "search summary".
* **Unrefereed sources.** Shaughnessy, Kim et al., Zhu, Pei, Hateley, Desogus, Jaksch, Hayashi-Sakai, Arias de Reyna, the three Suzuki papers of 2026 and Connes-Kastoris are preprints. Shaughnessy and Desogus claim proofs of RH or of Weil positivity; I do not treat these claims as established. Kim et al. looks machine-assisted (address "arxivgpt"); I cite it only for its wording.
* **One item is my own working, not literature:** the remark that the Weil symbol is the energy derivative of the LeClair-Mussardo phase. I checked the algebra by hand, not numerically.
* **Dates.** The arXiv listing was checked up to 7 December 2026 with the phrases above. Newer or differently worded preprints may exist.

## Open spots

My judgement on what nobody seems to have stated, and how sure I am.

1. **(P1) as a physical sentence: "a particle in a box of length ln c whose energy-momentum relation is the prime-truncated density of zeros, with the primes as hops by ln k".** Not found. The formula is fully in print (CCM Section 3.1; Zhu Section 1.2), so only the wording and the picture would be yours. Confidence that the wording is new: **moderate** (about 70 %). Reasons for doubt: no database search; Bombieri 2000 and Yoshida 1992 unread; Zhu already says "frequency multiplier", "symbol" and "shift operators". You must cite Zhu and CCM for the formula, and say that the picture is a rewording.

2. **(P2) as a physical sentence: "a band-limited wave on the height axis in the potential V(t) = density of zeros; a crystal whose atoms sit at the zeros".** Not found. Again the formula is in print (Zhu's Weil symbol acting on Paley-Wiener functions; Suzuki's sum over zeros). Zhu even has "wells" and "fake zeros". Confidence that the crystal wording is new: **moderate** (about 65 %). Two cautions. (a) With primes up to c the potential is a smooth almost periodic function, not a row of delta peaks. The delta peaks need all primes and RH (Arias de Reyna). (b) There is no kinetic term. The "wave" has only potential energy plus the band limit. A physicist will ask where the Schrodinger equation is. Say this openly.

3. **The bridge "Dyson's quasicrystal = the restricted Weil form seen through a window".** Not found anywhere. Arias de Reyna makes Dyson's statement exact but does not mention Connes or the Weil form. The Connes-side papers never mention Dyson or quasicrystals (0 keyword hits). Stating that the CCM form is the pairing of Dyson's two measures with the autocorrelation of a function supported on a window of length ln c is mathematically one line, but I did not see it written. Confidence that it is unstated: **moderate to good** (about 75 %).

4. **The symbol as a time delay.** The Weil symbol equals (1/2 pi) times the energy derivative of the LeClair-Mussardo Bethe phase, and each prime power contributes a delay m log p. Not found. It would link (P1) to a published physics model. It is my own remark and needs a check. Confidence that it is unstated: **moderate** (about 70 %); it is simple, so someone may have noticed it.

5. **A laboratory proposal for (P1) or (P2).** Not found, as in the earlier note. Nearby proposals exist and must be cited: Sierra's interferometer with mirrors at positions tied to log p (weights mu(n)/sqrt n, not Lambda(n)/sqrt n); Berry's radiation patterns; the trapped-ion experiment. Confidence: **moderate**.

6. **A link between the Wu-Sprung valley and the Weil form or the CCM operator, and a valley built from primes only.** Not found. Confidence: **good** (about 80 %) for arXiv, lower for journals I cannot search.

7. **Things that are not open, although they may look new.**
   * "Only prime powers k < c enter, and this is exact, not an approximation": Zhu ("an exact identity"), CCM.
   * "The window resolves the zeros up to height 2 pi c": ACL Section 8.7; Zhu's "resolution height".
   * "Low states have nodes at the zeros": CCM, ACL, Zhu.
   * "The form is a truncated convolution with kernel the Fourier transform of the zeros": Suzuki 2026; Connes-van Suijlekom 2025.
   * "The zeros are not a true quasicrystal": Kurasov-Sarnak 2020; Arias de Reyna 2024.
   * "The zeros live on the time side, dual to energy": Connes-Consani 2019, "Time versus Energy".
   * "A physical string attached to the local Weil form": Suzuki 2611.33001, Section 7.3 (Krein string).

8. **Papers to read in full before writing.** Zhu arXiv:2608.24827 (closest prior work for both pictures). Bombieri 2000 and Yoshida 1992 (through a library). Connes-Kastoris arXiv:2612.11934 (new on 7 Dec 2026; the earlier note said it was not online).
