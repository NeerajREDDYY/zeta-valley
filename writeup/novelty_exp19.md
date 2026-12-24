# Prior-work check for experiment 19 (statements S1 to S4)

Date of search: 2026-12-07. Tools: web search, page fetch, arXiv TeX sources read as text. No MathSciNet, no zbMATH, no library access.
The search was interrupted once by a machine restart and resumed. 12 web searches, 1 arXiv listing query, 11 pages fetched, 7 arXiv sources read.

**Main finding.** One paper covers most of S1, S2 and part of S3:
R. Andrews, A. Connes, A. La Gatta, "The uncertainty operator, the Weil ground state and the zeros of zeta: a numerical study and conditional positivity of the Weil quadratic form", arXiv:2611.13129, 9 Nov 2026 (57 pages). Below it is called **ACL**. I read its TeX source directly (Sections 1 to 4, 6, 7.3 and the end of 8). It must be cited and compared with before any claim of novelty.

Short verdicts:

| | Verdict |
|---|---|
| S1 eigenvector -> Riemann's kernel | **KNOWN.** Conjectured in CCM 2025 and Connes 2026. Measured with rates in ACL 2026. |
| S1 extra: factor exp(t^2/(16 pi c)) | **NOT FOUND** as a formula. The first-order prolate-versus-Hermite correction of size 1/c is known (ACL). My hand calculation gives the factor 1 + (t^2 + a)/(16 pi c) at first order, which agrees with yours. |
| S2 eps ~ K c^k exp(-4 pi c) | **KNOWN**, with k = 4.5 and the prolate index n = 4. CCM 2025, Connes 2026, ACL 2026. Your formula is right but needs a factor 1/2 (see below). |
| S3 N* ~ 2 c ln c | **PARTLY KNOWN.** ACL publish the rule "N should exceed about 10 lambda^2". The form 2 c ln c and the argument from the decay of Xi were not found. |
| S4 (i) zeros as dark lines of a diffraction pattern | **KNOWN.** Berry 2012 treats exactly the wave whose Fourier transform is Xi(t). Van der Pol 1947 built an optical-electrical Fourier analyser. |
| S4 (ii) hopping Hamiltonian, laboratory proposal | **NOT FOUND** (4 searches). |
| S4 (iii) uncertainty principle and the zeros | **KNOWN** in mathematical language (Connes 1999; ACL 2026 use the words "uncertainty operator"). No laboratory proposal found. |

---------------------------------------------------------------------------------------------------

## S1. The eigenvector converges to Riemann's kernel Phi

**Verdict: KNOWN.** It is the stated strategy of CCM and Connes. ACL measured it with rates up to c = 250.

### What CCM say (arXiv:2511.22755, local TeX, Section 7 "Outlook" and Section 8 "The missing steps"; read directly)

* Riemann's function. Eq. (7.1) (equation numbers by my count from the TeX): `k(u) = E(h)(u)`, `h(u) = (pi/2) u^2 (2 pi u^2 - 3) e^{-pi u^2}`, with the map `E(f)(u) = u^{1/2} sum_{n>=1} f(nu)` (eq. 7.2).
  Lemma 7.1: "The Xi function of Riemann is the Fourier transform of k = E(h) where h is, up to a multiplicative scalar, the only linear combination of h_0, h_4 with vanishing integral."
  Here h_0, h_4 are Hermite functions (eigenfunctions of `-f'' + 4 pi^2 u^2 f`).
* Link to your Phi. By direct algebra `Phi(u) = 4 k(e^u)`. (My check. It agrees with the theorem of ACL Section 2.6: the Mellin transform of k is `xi(s + 1/2)/4`.)
* **Which prolate functions.** The guess is `k_lambda(u) = E(h_lambda)(u)` on `[1/lambda, lambda]` (eq. 7.6 by my count), where h_lambda is "the only linear combination of h_{0,lambda}, h_{4,lambda} with vanishing integral". h_{n,lambda} are the eigenfunctions of the prolate operator `PW_lambda = -d/dx((lambda^2 - x^2) d/dx) + (2 pi lambda x)^2`. In Mathematica notation `h_{n,lambda}(x) = PS_{n,0}(2 pi lambda^2, x/lambda)`. So: **indices n = 0 and n = 4, angular order 0, bandwidth parameter gamma = 2 pi lambda^2 = 2 pi c.**
  Notation trap: Connes 2026 writes `chi_2` for the Fourier eigenvalue of h_{4,lambda} (he numbers only the even functions). Connes-Consani 2021 write `psi_{m,lambda} = PS_{2m,0}`.
* What is proved. Lemma 7.2: `max |h_{n,lambda} - h_n| <= c lambda^{-2}` for n = 0, 4 (from Meixner-Schaefke 1954, Satz 9, p. 243). Lemma 7.3: "The Fourier transform of k_lambda converges, when lambda -> infinity, towards the Xi-function of Riemann uniformly on closed substrips of the open strip |Im(z)| < 1/2." The proof gives the error `O(lambda^{-1/2 - alpha})` on the line Im z = alpha.
* What is not proved. That k_lambda is close to the true eigenvector xi_lambda. CCM: "Justifying rigorously this step is the main remaining obstacle to our approach to RH." The numerical evidence is credited to Connes-Consani 2021, Section 3.
* The stated goal (Section 7): the functions xihat_lambda(z), "multiplied by suitable constants, converge uniformly on closed substrips ... towards the Xi-function of Riemann".

### What Connes 2026 says (arXiv:2602.04022, local TeX; read directly)

Same content in the section "The strategy and the next small steps". Quote: "we expect that the eta_x converge to the function whose Mellin transform is your function Xi(it)". Rate given for the guess: the difference of Fourier transforms on the line Im z = alpha is controlled by `c lambda^{-1/2 - alpha} (1 - 2 alpha)^{-1}`.

### What ACL 2026 add (arXiv:2611.13129; read directly)

* Section 2.6, theorem on the target: the function `theta(u) = sqrt(u) sum (pi/2) n^2 u^2 (2 pi n^2 u^2 - 3) e^{-pi n^2 u^2}` has Mellin transform exactly `xi(s + 1/2)/4`. It is even under u -> 1/u, positive, with maximum at u = 1.
* Section 6.4 "The three distances" and its table (c = lambda^2 from 5 to 250, N up to 5000). Norm used: `||g||_1 = int_1^lambda |g(u)| u^{-1/2} du`. Normalisation: value 1 at u = 1.
  * Ground state versus target: equal to the prolate-versus-Hermite distance to three digits. `lambda^2 ||tau_lambda - tau||_1 -> 0.1249`. So **the distance to Riemann's kernel falls like 0.125/c.** Quote: "it should decay like lambda^{-2} log lambda, a property of the Hermite limit of the prolate functions and not of the Weil form"; then: "The logarithm in the bound C lambda^{-2} log lambda is therefore not present."
  * Ground state versus the prolate guess: `||g_lambda||_1 ~ C lambda^{-3.5}` (fitted exponent -3.54), i.e. about c^{-1.75}. Values from 1.3e-4 (c = 5) to 9.8e-8 (c = 250).
  * Overlap defect `1 - rho^2` between ground state and prolate vector: 1.2e-7 (c = 5) down to 4.8e-14 (c = 250).
* These rates are proved in ACL only under two assumptions (positivity of the form and their "Fuchs ladder" hypothesis; Section 6). Numerically they hold.

### "The coefficients xi_j are samples Xi(2 pi j / L)"

**Not stated in these words in anything I read.** It follows at once from the above: a Fourier coefficient of a function on the window is a sample of its Fourier transform. ACL Section 7.3 writes the transform as the finite sum over `a_j = 2 pi j / L` with coefficients v_j, which is the same sampling formula as yours. Treat this as a rewording, not a new result.

### The correction factor exp(t^2 / (16 pi c)) (coordinator's addition)

**NOT FOUND as a formula.** What exists:

* ACL Section 6.4, item 3 (read directly): "h_lambda - h is lambda^{-2} times a Hermite-type function (e.g. h_{0,lambda} = h_0 - (sqrt 6 / (32 pi)) lambda^{-2} h_4 + O(lambda^{-4}) uniformly on [-lambda, lambda])". So a first-order correction of relative size 1/c is published. ACL also mention, without giving it, "E of the second-order Meixner-Schaefke expansion of h_lambda".
* ACL Section 2.6, proposition on Hermite combinations: for a zero-integral combination of Hermite functions h_0, h_4, ..., h_{4K}, the Mellin transform of E(h) is `xi(s + 1/2)` times a polynomial in s^2. So every Hermite-type correction multiplies Xi(t) by a polynomial in t^2. A factor `1 + (a + b t^2)/c` is therefore the expected shape.
* **My own short calculation (not a citation; done by hand, not checked numerically; please check it).** Write `PW_lambda / lambda^2 = H + lambda^{-2} W` with H the Hermite operator and `W = d/dx x^2 d/dx`. In the Mellin variable W is multiplication by `w(w - 1) = -(t^2 + 1/4)` at w = 1/2 + it. The Hermite levels n and n + 4 are 16 pi apart. First-order perturbation theory then gives, for the n = 0 function, Mellin(h_{0,lambda}) = Mellin(h_0) x (1 + (t^2 - 1/2)/(16 pi lambda^2)). The same calculation reproduces ACL's coefficient -sqrt 6/(32 pi), which is a check. For the zero-integral two-mode state the same argument gives more. To first order h_lambda lies in the span of h_0, h_4, h_8. Its Mellin transform is then Gamma_R(w) times a polynomial of degree 2 in t^2 with a root at t^2 = -1/4 (the zero-integral condition). The ratio of the top coefficients is again 1/(16 pi). So, to first order in 1/c, **the Fourier transform of the prolate guess is `Xi(t) x (1 + (t^2 + a)/(16 pi c))` times a constant**, where the number a depends only on the normalisation. Your factor `exp(t^2/(16 pi c))` agrees with this to first order, and 16 pi is the spacing of the Hermite levels n and n + 4. The true eigenvector differs from the prolate guess by about c^{-1.75} (ACL), which is smaller than 1/c, so the same first-order factor should hold for it. Whether the higher orders sum to an exponential, I do not know.
* No paper found states the Gaussian form exp(t^2/(16 pi c)). If your numbers confirm it beyond first order, that would be a new, small, checkable remark. Word it as "consistent with first-order perturbation of the prolate operator (ACL Section 6.4)".

---------------------------------------------------------------------------------------------------

## S2. The smallest eigenvalue falls like K c^k exp(-4 pi c)

**Verdict: KNOWN.** The rate exp(-4 pi c), the power c^{4.5} and the prolate index n = 4 are all published. What is still open is the proof of the lower bound and the exact slowly varying factor.

### Your formula: correct, with one factor of 2 to watch

* Formula in the brief: `1 - lambda_n(a) ~ 4 sqrt(pi) 8^n a^{n+1/2} e^{-2a} / n!`. **This is right** for the eigenvalues lambda_n of the sinc kernel `sin(a(x-y))/(pi(x-y))` on [-1, 1].
  Source as quoted in ACL Section 2.5 (read directly): "For fixed n and gamma -> infinity, Fuchs [Fu] (see also [Sle]) proved `1 - lambda_n(gamma) = A_n gamma^{n+1/2} e^{-2 gamma} (1 + O(1/gamma))`, `A_n = 4 sqrt(pi) 8^n / n!`." Fu = W. H. J. Fuchs, J. Math. Anal. Appl. 9 (1964) 317-330, Theorem 1. Sle = D. Slepian, J. Math. and Phys. 44 (1965) 99-140.
* I did not open Fuchs 1964 or Slepian 1965. A search summary says the leading term is due to Fuchs and Slepian added a 1/c correction; I could not check the correction term.
* Notation: Connes 2026 has the footnote "chi_k(lambda)^2 = lambda_{2k}(a) with a = sqrt(2 pi) lambda in the notations of this theorem". So in Fuchs's own letters the parameter is a with a^2 = 2 pi lambda^2. Your a = 2 pi c is Slepian's c. Same formula.
* My own numerical check (Gauss-Legendre discretisation of the sinc kernel, double precision): ratio numeric/formula for n = 0 is 0.920, 0.942, 0.954, 0.962, 0.966 at a = 6, 8, 10, 12, 14; for n = 4 it is 0.16, 0.32, 0.43, 0.50 at a = 8 to 14. The ratios rise towards 1. The formula is the correct leading term, but for n = 4 it is slow to set in.
* **The factor 2.** The quantity that matches the Weil eigenvalue is not `1 - lambda_4` but `delta_4 = 1 - |chi_4|`, where chi_4 is the eigenvalue of the finite Fourier transform itself and `lambda_4 = chi_4^2`. So `delta_4 = (1 - lambda_4)/2` to leading order. With a = 2 pi c:
  `delta_4 = (2^14 sqrt 2 pi^5 / 3) c^{4.5} e^{-4 pi c}` (ACL Section 2.5; CCM Section 7; Connes 2026). Your formula with n = 4 gives 2^15 in place of 2^14.

### Where the decay was first seen

* **Connes and Consani, "Spectral triples and zeta-cycles"**, arXiv:2106.01715, Enseign. Math. 69 (2023) 93-148. In the arXiv TeX (read directly) it is the subsection "Semi-local Weil quadratic form, small eigenvalues" (fifth subsection of Section 2). Quote: "One finds an exponential behavior, as reported in Figures ..., where log s(L) is plotted in terms of mu = exp L." Captions: "Decay of the log of the smallest eigenvalue of the even matrix as a function of mu = exp L". They also note that the number of small eigenvalues grows "roughly like mu".
  No rate is given there. No Fuchs formula there. I read the TeX only, not the figures, so I cannot confirm the range "up to 9" (the worked examples in the paper go up to mu = 10.5 or 11).
  ACL confirm the credit: "The minuscule nature of the eigenvalues of QW_lambda as well as the prolate approximation of the eigenvectors were discovered in [CC]."
* Not the source: "Weil positivity and trace formula, the archimedean place" (arXiv:2006.13771) deals with the single archimedean place and the Sonin space. I found no decay law there (search of the TeX only).

### Where the rate and the prolate index are given

* **CCM 2025**, Section 7, proof of Lemma 7.2 (read directly): "For instance for n = 4, by [Fuchs], Theorem 1, one has `1 - chi(lambda) ~ (2^14/3) sqrt 2 pi^5 e^{-4 pi lambda^2 + 9 log(lambda)}`." Section 8, point (2): "The extremely small numbers eps_lambda that occur as eigenvalues of the Weil quadratic form QW_lambda also appear - see Figure - when evaluating the discrepancy for h_lambda to belong simultaneously to P_lambda and Phat_lambda." Figure caption: "Graphs of log(eps_lambda) and log(1 - chi(lambda)) as functions of mu = lambda^2."
* **Connes 2026** (read directly): "a careful analysis reveals a striking similarity (Figure) between the behavior of eps(lambda) and of the angular function 1 - chi_2(lambda)"; the convergence is "exponential of exponential": `1 - chi_2 ~ (2^14/3) sqrt 2 pi^5 e^{-4 pi e^L + 9L/2}`.
* **Groskin, arXiv:2605.20224** (local TeX, read in part). Tests this at c = 100. Prediction from the formula: log10 = -530.38. He states the continuum rate is "~ e^{-4 pi c + 9 log c / 2}". His earlier fit `-13.24 c^{0.634}` at fixed N = 100 is, in his own words, "a finite-N=100 rate ..., not the continuum rate". He says the identification of eps with 1 - chi_2 "is the heuristic step".
* **ACL 2026** (read directly). This is the full treatment.
  * Abstract: the minuscule eigenvalues `delta_n(lambda) = 1 - |chi_n(lambda)|` are "governed by Fuchs' asymptotics delta_n(lambda) ~ c_n lambda^{2n+1} e^{-4 pi lambda^2}".
  * Proved (with Kastoris): the upper bound `eps_lambda <= C delta_4(lambda) (log lambda)^3`, and `eps_lambda(j) <= C_j delta_{4j}(lambda)(log lambda)^3` for the j-th even eigenvalue; odd sector with delta_{4j+2}.
  * Not proved: the lower bound. It is the hypothesis of their Section 3.3. They note that a lower bound `eps >= c delta_4` would imply Weil positivity, hence RH.
  * Numbers, c = 5 to 300 (eps down to about 10^-1618): the table of Section 4.2 gives `eps(1)/delta_4` = 7.06 (c = 5), 9.49 (c = 13), 9.66 (c = 50), 12.3 (c = 100), 13.8 (c = 150), 16 to 19 (c = 200 to 300). The ratio `eps(1)/(delta_4 log lambda)` "stays between 4.9 and 8.8, without upward trend". A fit at fixed N/c gives `eps/delta_4 ~ (log lambda)^p` with p = 0.73, 0.54, 0.37 as N/c grows.
  * They insist that the comparison "must use the exact" prolate eigenvalue, not Fuchs's asymptotic value, at small c.
* **Kastoris**, "Quantitative prolate approximants in the radical of the Weil quadratic form", Zenodo 10.5281/zenodo.22864295, 21 Sep 2026 (Zenodo page read, not the paper): a Rayleigh bound of order `C lambda^A (1 - chi_4(lambda))`. ACL say Connes-Kastoris ("On the eigenvalues of the Weil quadratic form", submitted) improve lambda^A to (log lambda)^3. I could not find that paper online.

### What this means for your fit

Your k "about 4.5 to 5.5" is the published k = 4.5 times a slowly growing factor (between a constant and log c). A fitted power above 4.5 over a finite range is expected. Your K should be compared with `(2^14 sqrt 2 pi^5/3) x (7 to 19)`. The exact form of the slow factor is not settled in ACL either. A clean measurement of it, fully converged in N, would be an addition, not a first observation.

### Other 2026 preprints (abstract level)

* X. Zhu, arXiv:2608.24827 (abstract read from the TeX). Different fit for the same quantity: `-ln lambda_min ~ 2 pi^2 N(T*)/ln N(T*)`, `T* = 2 pi e^{2L}` (his window is [-L, L], so e^{2L} = c), called a "Landau-Widom" law; "The constant is fitted, not derived." Certified upper bounds down to 3.2e-283 at his L = 2. No prolate index. This competes with the Fuchs form and should be cited.
* T. Kim et al., arXiv:2607.24830 (listing summary only): numerical study of Suzuki's Weil-form operator; the lowest eigenvalue is said to decay superexponentially (paraphrase).
* D. Sliwinski, arXiv:2601.12133, and R. Andrews (Zenodo 2026): second-hand only (via Groskin and ACL). They study the regime lambda = N, not the decay law.

---------------------------------------------------------------------------------------------------

## S3. The matrix size needed, N* ~ 2 c ln c

**Verdict: PARTLY KNOWN.** A rule of thumb for N is published. Your form and your explanation were not found.

* **ACL Section 4.1, "Convergence in N" and its table** (read directly): "for lambda^2 >= 40 the value N = 240 is far from sufficient, and N should exceed about 10 lambda^2." Also: "well below N ~ 10 lambda^2 the eigenvalue is far from converged, although the ground state is already close to the prolate vector". They use N = 16 c at c = 200 to 300. This is an empirical rule, linear in c, with no derivation.
* **ACL's convergence table agrees with your rule.** My reading of their numbers (-ln eps at two N):
  * c = 100: N = 500 gives 1066.1, N = 1000 gives 1218.07, N = 2000 gives 1218.63. Your rule gives N* = 921.
  * c = 150: N = 750 gives 1562.2, N = 1500 gives 1844.1, N = 2500 gives 1845.0. Your rule gives 1503.
  * c = 50: N = 240 gives 542.0, N = 480 gives 593.2. Your rule gives 391.
  * c = 36 and 40: N = 240 loses 1.9 and 9.0 against N = 960. Your rule gives 258 and 295.
  So the published data put the threshold between about 1.1 and 2.2 times c ln c. In the range c = 50 to 300, "10 c" and "2 c ln c" are nearly the same number (they cross at c = 148). Your data must reach larger c, or be precise at small c, to tell them apart. ACL do not test a c ln c law.
* **A proved, much larger bound.** ACL Section 3.2, upper-bound theorem (from Kastoris and Connes-Kastoris): the upper bound for eps holds for the truncation to "the first N(lambda) = O(lambda^{4+2s} log lambda) log-Fourier modes", s > 1 the Gevrey class. That is N = O(c^{2+s} log c). It is a sufficient size, far from sharp.
* **Groskin 2605.20224** (local TeX): at c = 13 the eigenvector's "effective support" is "approximately 45 modes"; going from N = 60 to N = 100 changes little. (Your rule gives 67 at c = 13.) No law in c.
* **The Xi-decay argument: NOT FOUND.** ACL use the decay "Xi(t) decays like e^{-pi t/4} t^{7/4}" only for the loss of digits with the height of the zero (Section 7.3), not for choosing N. They also report that beyond a breakdown height |M eta(it)| "stays near 10^-675, of the order of eps^{1/2}, instead of following |Xi(t)|" (c = 250).
* Caution on your argument (my arithmetic, not a citation). "Xi(2 pi N/L) smaller than eps" gives N > (8/pi) c ln c = 2.55 c ln c. "Xi squared smaller than eps" gives 1.27 c ln c. The data sit between. So the argument gives the right form c ln c, but the constant 2 is not derived by either version. Say so.
* Also relevant: ACL observe that "the accuracy of the zeros is governed by the eigenvalue of the truncated form, not by its distance to the limit" (zero error ~ 1.2e4 x eps_N, at any N).

---------------------------------------------------------------------------------------------------

## S4. The physical reading

### (i) Zeros as dark lines of a Fourier spectrum / diffraction pattern: **KNOWN**

* **M. V. Berry, "Riemann zeros in radiation patterns", J. Phys. A: Math. Theor. 45 (2012) 302001** (abstract read on the publisher's page; full text behind a paywall). Far-field propagation turns a wave into its Fourier transform. He studies two initial waves: one whose radiation pattern is Riemann's Xi(t), one giving zeta(1/2 + it)/(1/2 + it). For the Xi wave the side lobes are probably too weak to show the zeros; for the second they are stronger and an experiment looks feasible (paraphrase of the abstract, not his words). **This is exactly your "single bump Phi" picture, and Berry already notes its weak point** (my gloss on the reason: the lobes fall like exp(-pi t/4)).
* **Sequel: M. V. Berry, "Riemann zeros in radiation patterns: II. Fourier transforms of zeta", J. Phys. A 48 (2015) 385203** (abstract read). New Fourier pairs with stronger side lobes: zeta on the critical line times functions without zeros there.
* **B. van der Pol, "An electro-mechanical investigation of the Riemann zeta function in the critical strip", Bull. Amer. Math. Soc. 53 (1947) 976-981.** Original not opened (the AMS server refused). **Second-hand**, from M. Wolf, Rep. Prog. Phys. 83 (2020) 036001, arXiv:1410.1214 (HTML read): he used `zeta(1/2 + it)/(1/2 + it) = int (e^{-x/2} floor(e^x) - e^{x/2}) e^{-ixt} dx`. The saw-tooth function was cut into the edge of a paper disc. A light beam passed between the teeth onto a photocell. The current was mixed with a current of variable frequency to do the Fourier analysis. He plotted |zeta(1/2 + it)/(1/2 + it)| and located **the first 29 zeros, to better than 1 %**. Note: he analysed the saw-tooth, not the bump Phi. It is the same function as Berry's second wave.
* Laboratory measurements that exist, by a different method: R. He et al., "Riemann zeros from a periodically-driven trapped ion", npj Quantum Information 7 (2021) 109, arXiv:2102.06936 (abstract read). A driven qubit freezes when the drive parameter hits a zero. Theory: Creffield and Sierra, Phys. Rev. A 2015 (second-hand).
* Related language: Connes 1999 (abstract, as relayed by the page reader): "a spectral interpretation of the critical zeros of the Riemann zeta function as an absorption spectrum". So "dark lines" is Connes's own image since 1998.
* What I did not find: anyone who reads the **CCM finite-c eigenvector** as the aperture function of a diffraction experiment, or who notes that the finite window makes the pattern exactly realisable with a slit of length ln c. That link (Berry's Xi wave + CCM truncation) may be new as a remark. Berry's full text should be read before saying so.

### (ii) Weil form as a hopping Hamiltonian on a segment; laboratory realisation: **NOT FOUND**

* Four searches (hopping / tight-binding / delay line / photonic / cold atoms / quantum graph, with Weil form, log p, von Mangoldt). No paper describes the restricted Weil form as a particle on a segment of length ln c with hops of length ln n and strength Lambda(n)/sqrt(n). No laboratory proposal for it.
* The ingredients are standard and must be credited:
  * The matrix itself, with shifts by log p^m and weights log p / p^{m/2}: Connes-Consani 2021, CCM 2025, ACL Section 2.1.
  * Primes as periodic orbits of period log p: Berry 1986; Berry-Keating 1999 (in refs.bib already).
  * A self-adjoint operator whose quadratic form is Weil's: M. Suzuki, "Weil's quadratic form via the screw function", arXiv:2606.09096, and "Spectral convergence associated with Weil's quadratic form", arXiv:2610.32704 (listing summaries only). Numerical version: Kim et al., arXiv:2607.24830.
  * Scattering from a potential with deltas at log p: "Quasicrystal scattering and the Riemann zeta function", arXiv:2410.03673 (search summary only). A scattering set-up, not a hopping model.
* The archimedean part of the form is not a hop. ACL: "In the variable t = log u the archimedean term is, up to bounded operators, the Fourier multiplier log|tau|". A physical reading must include this logarithmic "kinetic" term and the pole term. Check that your wording does.
* Limit of this verdict: four searches are few. Physics journals were searched only through the open web.

### (iii) Uncertainty principle, prolate functions, Sonin space and the zeros: **KNOWN (mathematical language); no experiment found**

* **Connes, Selecta Math. 5 (1999) 29-106**, arXiv:math/9811068 (abstract read; the body not opened in this session). The cutoff in phase space with the two projections P_Lambda and Phat_Lambda; prolate functions enter here. Connes 2026 (read directly): "It is precisely here that, for the first time, prolate spheroidal wave functions naturally enter the scene." The abstract of Connes-Consani arXiv:2006.13771 speaks of "the cutoff in phase space".
* **Connes-Consani, "Weil positivity and trace formula, the archimedean place"**, Selecta Math. 27 (2021) 77, arXiv:2006.13771 (abstract read from TeX): the root of positivity is the scaling action compressed to the orthogonal complement of the two cutoff projections (the Sonin space); the difference is expressed with prolate functions.
* **Connes-Moscovici, "The UV prolate spectrum matches the zeros of zeta"**, PNAS 119 (2022) no. 22, arXiv:2112.05500 (abstract read from TeX): the negative eigenvalues of the self-adjoint prolate operator "reproduce" the ultraviolet behaviour "of the squares of zeros of the Riemann zeta function"; the eigenfunctions "belong to the Sonin space".
* **Connes-Consani-Moscovici, "Zeta zeros and prolate wave operators"**, arXiv:2310.18423, Ann. Funct. Anal. 15 (2024) 87 (abstract read from TeX; publication data second-hand from Groskin's bibliography): a semilocal prolate operator; positive spectrum for the low zeros, Sonin space for the ultraviolet.
* **ACL 2026** name the operator `U_lambda = 2 - P_lambda - Phat_lambda` the "time-frequency uncertainty operator". Quote: it "measures the failure of a function to be simultaneously time- and band-limited". The small Weil eigenvalues are its small eigenvalues (the "leakage"); the Sonin space is where it equals 2. Section 8.7, paragraph "Scales": the window resolves the Mellin variable at scale pi/log lambda, the zeros are spaced by 2 pi/log(t/2 pi), "the two coincide at t = 2 pi lambda^2". This is the sampling picture in their words.
* CCM 2025 Section 8 and Connes 2026: the parallel with Shannon and Slepian, "the world of information theory".
* A. Connes, M. Khalkhali, "Spectral Frontiers", arXiv:2612.00194, 30 Nov 2026, 591 pages (abstract only): a book for a broad audience; says (paraphrase) that a time-frequency uncertainty operator from signal theory governs the minuscule eigenvalues of the semi-local Weil form. **Check this book before writing a popular "physical reading"; it may already contain one.** I could not read it.
* Not found: a paper that proposes to *measure* this (a band-limited and time-limited signal experiment built to show the zeros).

---------------------------------------------------------------------------------------------------

## The owner's question: "the most uncertain particles"

Read as: which physical systems sit at the limit of the uncertainty principle, and is any tied to the zeta zeros.
The states that reach the limit exactly are the Gaussian ones: the ground state of the harmonic oscillator, coherent states (laser light) and squeezed states (used in gravitational-wave detectors); this is textbook physics, not checked against sources here. For signals limited in both time and bandwidth, the best possible functions are the prolate spheroidal functions of Slepian, Pollak and Landau (Bell Syst. Tech. J. 1961; cited from CCM, not opened). Both families are tied to the zeros in the published literature, through the Connes line of work: Riemann's Xi is the Fourier transform of E(h) with h built from the oscillator states h_0 and h_4 (CCM Lemma 7.1), and at a finite cut-off these are replaced by the prolate functions h_{0,lambda}, h_{4,lambda}, whose "leakage" sets the smallest Weil eigenvalue (ACL 2026). The squeezing generator (xp + px)/2 is also the Berry-Keating operator; a 2022 preprint builds on this link (arXiv:2211.01899, search summary only, not refereed as far as I saw). A paper titled "Riemann Hypothesis as an Uncertainty Relation" exists (arXiv:1304.2435, title and one-line summary only; treat with care). I found no experiment that uses a minimum-uncertainty state to display the zeros; the trapped-ion experiment (He et al. 2021) uses a driven qubit instead.

---------------------------------------------------------------------------------------------------

## Works used

"Full text" = I read the TeX or HTML of the parts named. "Abstract" = abstract or publisher page only. "Second-hand" = known only through another source.

| # | Work | How read | Used for |
|---|---|---|---|
| 1 | Connes, Consani, Moscovici, "Zeta spectral triples", arXiv:2511.22755 (EMS Ser. Lect. Math. 2026, pp. 39-76, per Groskin's bibliography) | Full text (local TeX; Sections 1, 6, 7, 8) | S1, S2 |
| 2 | Connes, "The Riemann Hypothesis: past, present and a letter through time", arXiv:2602.04022 (J. Open Math. Problems 2 (2026), per ACL) | Full text (local TeX; strategy section) | S1, S2, S4 |
| 3 | Andrews, Connes, La Gatta, arXiv:2611.13129 (9 Nov 2026) | Full text (TeX; Sections 1 to 4, 6, 7.3, 8.7, 8.8; Sections 5, 7.1-7.2 and 8.1-8.6 only searched by keyword) | S1, S2, S3, S4 |
| 4 | Connes, Consani, "Spectral triples and zeta-cycles", arXiv:2106.01715, Enseign. Math. 69 (2023) | Full text of the passages (TeX; Sections 2.4-2.5, 3); figures not viewed | S2 |
| 5 | Groskin, "High-precision approximation of Riemann zeros via the truncated Weil form", arXiv:2605.20224 | Full text of the passages (local TeX) | S2, S3 |
| 6 | Groskin, "A finite Guinand-Weil dictionary ...", arXiv:2607.02828 | Abstract (TeX) | S3 (no rule for N in c) |
| 7 | Zhu, "Weil positivity in compact windows ...", arXiv:2608.24827 | Abstract (TeX) | S2 |
| 8 | Kastoris, Zenodo 10.5281/zenodo.22864295 | Abstract (Zenodo page) | S2, S3 |
| 9 | Connes, Kastoris, "On the eigenvalues of the Weil quadratic form", submitted | Second-hand (ACL) | S2, S3 |
| 10 | Fuchs, J. Math. Anal. Appl. 9 (1964) 317-330 | Second-hand (CCM, Connes 2026, ACL quote Theorem 1) | S2 |
| 11 | Slepian, J. Math. and Phys. 44 (1965) 99-140 | Second-hand (ACL; search summary) | S2 |
| 12 | Meixner, Schaefke, "Mathieusche Funktionen und Sphaeroidfunktionen", Springer 1954, Satz 9 | Second-hand (CCM, ACL) | S1 |
| 13 | Berry, J. Phys. A 45 (2012) 302001 | Abstract (publisher page) | S4 (i) |
| 14 | Berry, J. Phys. A 48 (2015) 385203 | Abstract (publisher page) | S4 (i) |
| 15 | van der Pol, Bull. AMS 53 (1947) 976-981 | Second-hand (Wolf) | S4 (i) |
| 16 | Wolf, "Will a physicist prove the Riemann Hypothesis?", Rep. Prog. Phys. 83 (2020) 036001, arXiv:1410.1214 | Full text (HTML, first 100 000 characters, through a summarising reader) | S4 (i) |
| 17 | He et al., npj Quantum Inf. 7 (2021) 109, arXiv:2102.06936 | Abstract | S4 (i) |
| 18 | Connes, Selecta Math. 5 (1999) 29-106, arXiv:math/9811068 | Abstract | S4 (i), (iii) |
| 19 | Connes, Consani, Selecta Math. 27 (2021) 77, arXiv:2006.13771 | Abstract (TeX) + keyword search | S2, S4 (iii) |
| 20 | Connes, Moscovici, PNAS 119 (2022), arXiv:2112.05500 | Abstract (TeX) + keyword search | S4 (iii) |
| 21 | Connes, Consani, Moscovici, arXiv:2310.18423 | Abstract (TeX) + keyword search | S4 (iii) |
| 22 | Connes, Khalkhali, "Spectral Frontiers", arXiv:2612.00194 | Abstract (through a summarising reader) | S4 (iii) |
| 23 | Suzuki, arXiv:2606.09096, 2610.32704, 2611.33001; Kim et al., arXiv:2607.24830 | Listing summaries only | S2, S4 (ii) |
| 24 | Sliwinski, arXiv:2601.12133; Andrews, Zenodo 2026 | Second-hand (Groskin, ACL) | S2 |
| 25 | arXiv:2410.03673 (quasicrystal scattering); arXiv:2211.01899; arXiv:1304.2435 | Search summaries only | S4 (ii), last question |

## Search queries run

Web searches (12):

1. Berry "Riemann zeros in radiation patterns" J. Phys. A 45 302001 2012 abstract
2. van der Pol 1947 "An electro-mechanical investigation of the Riemann zeta function in the critical strip" Bull. Amer. Math. Soc. 53 how many zeros photocell disc
3. Slepian 1965 "Some asymptotic expansions for prolate spheroidal wave functions" 1-\lambda_n asymptotic "e^{-2c}" Fuchs 1964 eigenvalues close to 1 formula
4. Weil quadratic form truncated "Zeta spectral triples" Connes Consani Moscovici 2026 preprint smallest eigenvalue prolate Kastoris OR Sliwinski OR "Weil ground state"
5. Berry "Riemann zeros in radiation patterns" far-field nodal lines source distribution "Fourier transform" Xi function antenna ... "Fourier transform of zeta"
6. Riemann zeros experimental realisation Weil explicit formula "log p" delay line OR "photonic" OR "quantum graph" OR "cold atoms" hopping Hamiltonian von Mangoldt "Lambda(n)/sqrt(n)" primes periodic orbits lengths log p laboratory
7. "Riemann zeros in radiation patterns: II. Fourier transforms of zeta" Berry J. Phys. A 48 385203 abstract
8. Riemann zeros "coherent states" OR "squeezed states" OR "minimum uncertainty" OR "prolate spheroidal" physical system experiment zeta zeros uncertainty principle Sonin space physics
9. Weil quadratic form "tight-binding" OR "hopping" OR "long-range hopping" primes "log p" lattice Hamiltonian Riemann zeros "explicit formula" operator translation by log p "Lambda(n)" physical model
10. Connes Consani Moscovici zeta spectral triples Weil quadratic form 2026 arXiv "prolate" "ground state" physical interpretation OR "experimental" OR "optical" OR "photonic" realization primes cutoff
11. "Berry-Keating" xp Hamiltonian "squeezing" generator "squeeze operator" dilation Riemann zeros quantum optics
12. Riemann zeta zeros "Polya" kernel Phi(u) Fourier transform Xi experiment optical diffraction "aperture" OR "pupil" OR "spatial light modulator" zeros as dark fringes

arXiv listing query (1): all:"Weil quadratic form", newest first, 40 asked, 12 returned (2023 to 30 Nov 2026).

Pages fetched: arXiv abstracts 2611.13129, 2608.24827, 1410.1214 (and its HTML), 2610.04571 (not relevant), 2612.00194, 2102.06936, math/9811068; two IOP abstract pages (Berry 2012, 2015); Zenodo record 22864295; AMS PDF of van der Pol (refused).

arXiv TeX sources read: 2611.13129, 2608.24827, 2607.02828, 2106.01715, 2006.13771, 2310.18423, 2112.05500. Local TeX: 2511.22755, 2602.04022, 2605.20224. Earlier helper notes in `writeup/reference_check.md` gave the first pointer to ACL and Zhu; I re-checked both myself.

## Limits

* **Not opened:** Fuchs 1964, Slepian 1965, Meixner-Schaefke 1954, Slepian-Pollak 1961 (all quoted through CCM, Connes 2026 and ACL). Berry 2012 and 2015 full texts (paywall; abstracts only). Van der Pol 1947 (the AMS server returned "403 Forbidden"; I did not try to get around it). The "29 zeros, better than 1 %" is from Wolf's review.
* **Not available online:** Connes-Kastoris "On the eigenvalues of the Weil quadratic form" (submitted). Everything about it is from ACL.
* **Abstract only:** Connes-Khalkhali "Spectral Frontiers" (591 pages; may contain a physical reading), Zhu, Kastoris, Suzuki's three 2026 papers, Kim et al., He et al., Connes 1999 body.
* **Figures not viewed.** I read TeX, not PDFs. So I cannot confirm the cut-off range of the Connes-Consani 2021 decay plots ("up to 9" is unverified), nor read values off the CCM and Connes 2026 comparison figures.
* **ACL was not read end to end.** Sections 5, 7.1-7.2 and 8.1-8.6 were only searched by keyword. Section, table and equation numbers for ACL, and "Section 2.5" for Connes-Consani 2021, are counted by me from the TeX and may be off by one in the PDF. CCM lemma numbers 7.1 and 7.2 are confirmed by ACL's own citations.
* Some pages were read through a summarising tool that paraphrases. Quotes in this report come from TeX I read myself. The one exception is the Connes 1999 abstract sentence, which came through the page reader. Everything else from such pages is marked as paraphrase.
* **Dates.** ACL (9 Nov 2026) and "Spectral Frontiers" (30 Nov 2026) are very recent. The arXiv listing was checked up to 30 Nov 2026 with one query phrase only. Newer or differently worded preprints may exist. Zenodo, Preprints.org and HAL were not searched this time.
* **S4 (ii) rests on four searches** and no database access. "Not found" there means "not found by me", not "does not exist".
* **Two items are my own working, not literature:** the first-order perturbation argument for the factor 1 + t^2/(16 pi c), and the comparison of ACL's convergence table with the 2 c ln c rule. Both should be re-derived before use. The numerical check of the Fuchs formula is also mine (script kept only in the session scratch folder).
