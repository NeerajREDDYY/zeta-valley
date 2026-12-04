# Prior-work search for the results of experiment 13

Date of search: 2026-12-03. Tools: web search and page fetch only (no MathSciNet, no zbMATH, no library access).
49 searches in total (46 web searches, 3 arXiv listing queries); the list is in section 5.
"Not found in 48 searches" below counts the searches made before the last check described in section 6.

What was checked (from `results/exp13/NOTES.md`, sections 1.1 to 1.7 and 3.3 to 3.5):

1. Linear response `error_n ~ R_n / m`, `R_n = sum_{j != n} h(x_n - x_j)`, and a closed form for `Var R`
   under the sine process seen from one of its points (Palm measure), with logs and dilogarithms in three
   ranges of u; mean slope `m = 1 + u^2` (u <= 1), `2u` (u >= 1).
2. Large-u law `E(u) -> 1/(4 sqrt(3) pi u^2) = 0.045944/u^2`.
3. A formula for any weight w(f), and an optimised weight `w(r) = 1 - (1 - j) r^p` that ends with a jump
   and cuts the rms error by about 40 %.
4. Low zeros do slightly better than GUE; size explained by the Bogomolny-Keating pair correlation.

---------------------------------------------------------------------------------------------------

## 1. Verdict per item

### Item 1 - closed form for Var R: **not found in 48 searches. The building blocks are all known.**

No paper was found that gives the variance of the "missing part of the staircase" at a level (or at a zero),
in closed form or otherwise, and no formula with these dilogarithms turned up anywhere.
But every ingredient has a clear precedent, and a paper must say so:

* **The linear-response step is already written down for zeta**, in an equivalent form.
  Gonek (2012) proves, on RH and for his weight, that the phase function of his finite Euler product is the
  zero staircase with every step replaced by a smooth step:
  `F*_X(t)/2pi = N(t) - 1 - (1/pi) Im sum_gamma F_2(i(t - gamma) log X) + small`.
  Ghosh (2022, eq. 5 to 7; read directly) turns this into
  `(slope near gamma_0) x (error of the zero) = -(1/pi) Im sum_{gamma != gamma_0} F_2(i(gamma_0 - gamma) log X)`.
  That is exactly `error = R_n / slope` with the kernel `F_2` in place of `sgn/2 - Si/pi`.
  Ghosh then compares a one-neighbour and a two-neighbour version with data, fits the slope
  numerically (`-0.6 + 3.1 log(t/2pi)` at X = t/2pi), and fits the variance with "powers of log".
  He does **not** compute the variance from the pair correlation, does not use u = log X / log(t/2pi) as the
  single variable, and gets no universal curve.
  (Side check, by hand: the mean-slope formula of NOTES 1.3, `m_w = 1 + 2 int min(f,1) w(f) df`, gives
  exactly 3 for Gonek's weight at X = t/2pi. Ghosh's fitted 3.1 agrees. This is a free confirmation.)
* **The first term of the formula is the classical variance of a linear statistic.**
  `int h^2 - tr(hPhP) = int |hhat(f)|^2 min(|f|,1) df` is the Dyson-Mehta variance for the sine process,
  proved for zeta zeros by Hughes and Rudnick (2002) for test functions with small Fourier support.
  On the number-theory side the same quantity is the mean square of `S(t)` minus a weighted prime sum
  **at a typical t**: Goldston (1987), restated and extended by Chan (2006) and Heap (2022/2026), write
  `S(t) = P_x(t) + Z_x(t)` (weighted prime sum plus a sum of a kernel over the zeros) and get
  `int |S - P_x|^2` as an integral of Montgomery's `F(alpha)` against a kernel fixed by the weight,
  for `x = T^beta`, `beta < 1/2` (Heap, Lemma 10).
* **What is new in item 1** is the step from "a typical t" to "at a zero": the two extra terms
  `+||P(hS)||^2 - ||(1-P)(hS)||^2` from the Palm kernel `K0 = S(x-y) - S(x)S(y)`, the closed form, and the
  division by the slope. This changes the answer a lot: at a typical t the variance of the remainder falls
  like `1/u` for large u, at a zero it falls like `1/u^2`. I found this nowhere.
* The Palm kernel itself is standard (Shirai-Takahashi 2003; Bufetov's papers on conditional measures).
* Nearest relatives in random-matrix theory: the "1/6 formula" (French-Mello-Pandey 1978; proved for
  beta = 2 by Tian, Riser, Kanzieper 2026), which relates the variance of the position of the L-th level
  counted from a level to the number variance; and the power spectrum of level displacements
  (Riser-Osipov-Kanzieper 2017, 2020). Same family of questions, different statistic, no band limit.
* The recent preprint of Cordella (Nov 2026; read in full) states as **open** the mean square of
  `S - S_Q` in a related setting and says "Goldston's result does not imply the filtered variance formula
  needed here". So at least one other author looked and did not find it either.

Caution for the write-up: for u >= 1 the formula uses the pair density at frequencies above 1, i.e.
Montgomery's conjecture `F(alpha) = 1` for `alpha >= 1`. For zeta this part is conjectural; the theorem is
about the sine process.

### Item 2 - large-u law 0.045944/u^2: **not found in 48 searches.**

It is a direct consequence of item 1, so its novelty stands or falls with item 1.
What exists is qualitative or different:

* Berry-Keating (1999, p. 240; read directly): to tell zeros apart the prime sum must reach `p < t/2pi`
  (that is u = 1); truncated there it "can reproduce the jumps quite accurately for low-lying zeros".
  No error size, no law in u.
* LeClair (2021, eq. 36; read in full) gives a different heuristic for the error of a zero found from the
  first N primes, in units of the mean gap: `cos(t_n log p_N) / (pi sqrt(log N))`, derived from the pole of
  zeta for `N = [t^2]`. It depends on N only, not on u, and has no random-matrix input.
  His six published test values near the 10^21-st and 10^22-nd zero (5 x 10^6 primes, so u is about 0.40)
  have errors 0.05 to 0.14 gaps, rms about 0.09 (my arithmetic from his Table I). The curve of exp13 gives
  0.12 at u = 0.4. Six values cannot test anything, but there is no conflict.
  For his googol-th zero u is about 0.08, where the exp13 curve gives about 0.3 gaps (0.008 in t) against
  his estimate 0.002. This difference could be worth one sentence in the paper; it is not verified.
* Main, Mandelshtam, Wunner, Taylor (1998): harmonic inversion of the prime signal needs a signal length
  `ln p_max = 2 ln(w/2pi)` (u = 2) and then gives zeros to 12 digits. Different method (not a staircase
  crossing), so it is not bound by the curve E(u); it must be cited as the stronger "zeros from primes" method.

### Item 3 - general-weight formula and optimised weight with a jump: **not found in 48 searches.**

* Smooth weights on the prime sum are everywhere, but always chosen for convenience of proof, never
  optimised for the error of the zeros: Selberg's `Lambda_x(n)`; Goldston's `f(u) = (pi/2) u cot(pi u/2)`
  on `n <= x` (falls to zero at the end); Gonek's linear taper from X to X^2; the smooth cut of
  Gonek-Hughes-Keating; the Gaussian smoothing of Main et al.
* Weights **are** optimised in Carneiro-Chandee-Milinovich (2013) and related Beurling-Selberg work, but
  for a different target: the best pointwise bound for `S(t)` on RH. Not the rms error of zero positions.
* Heap's Lemma 10 is the "any weight" formula at a typical t (kernel `k` built from the weight, integrated
  against `F`). The exp13 formula is its analogue at a zero. So the general-weight formula is
  "closely related at a typical point, new at a zero".
* No paper was found that reports a weight ending in a jump, a 40 % gain, or any hold-out test of a weight
  on real primes.

### Item 4 - low zeros beat GUE: **found (closely related, differs by the quantity that is explained).**

* That zeros at finite height deviate from the GUE limit, and that the deviation is given by the
  Bogomolny-Keating two-point formula, is established: Bogomolny-Keating (1996);
  Bogomolny-Bohigas-Leboeuf-Monastra (2006), who give
  `R2 = 1 - sinc^2 - beta sin^2(pi e)/(pi^2 dbar^2) - delta e sin(2 pi e)/(2 pi^2 dbar^3)`, `beta = 1.57314`,
  `delta = 2.3157` (as quoted in Bogomolny's 2007 review), and an effective matrix size
  `N_eff = ln(E/2pi)/sqrt(12 beta)`; Forrester-Mays (2015) and Bornemann-Forrester-Mays (2017) test this on
  Odlyzko's data; Rodgers (2013) proves the Bogomolny-Keating measure for smooth test functions on RH;
  Berry (1988) is the number-variance version. The extra term is negative at short distance, so
  "finite-height zeros repel more than GUE levels" is already in these formulas.
* New in exp13: feeding that correction into the zero-from-primes error and checking it on seven windows
  of zeros. I found no paper that does this. The honest label is "application of a known correction".

### One-line summary

Items 1 to 3 were not found. Item 4 uses a known effect in a new place. The frame around item 1 is well
populated: Gonek/Ghosh have the linear-response formula, Goldston/Heap/Hughes-Rudnick have the variance at a
typical point, Shirai-Takahashi have the Palm kernel. The paper should present item 1 as "the variance at a
zero, in closed form", not as a new mechanism.

---------------------------------------------------------------------------------------------------

## 2. Table of prior works

"Read" column: **full** = I read the text myself (PDF pages); **summary** = an automatic summary of the full
text was read (formulas may be garbled; re-check before quoting); **abstract** = abstract or search snippet
only; **record** = bibliographic record only.

| # | Work | Venue, refereed? | Link | What it contains | Relation to exp13 | Read |
|---|---|---|---|---|---|---|
| 1 | A. Ghosh, "Report: Statistics of approximations to zeroes of zeta-function via truncated symmetrized Euler products", 2022 | arXiv, not refereed | https://arxiv.org/abs/2211.11042 | Errors of zeros of Gonek's zeta_X for fixed X and for X = t/2pi; heuristic `slope x error = -(1/pi) Im sum_{gamma != gamma_0} F_2(i(gamma_0-gamma) log X)`; one- and two-neighbour models; fitted slope and "powers of log" | Same linear-response formula as item 1 (other kernel). No variance from pair correlation, no curve in u | full for pp. 1-12, summary for the rest |
| 2 | S. M. Gonek, "Finite Euler products and the Riemann hypothesis", 2012 | Trans. AMS 364, 2157-2191, refereed | https://arxiv.org/abs/0704.3448 | zeta_X = P_X + chi P_X(conj); weight Lambda(n) up to X, linear taper to X^2; on RH the phase function is the zero staircase with smoothed steps (kernel F_2); zeros of zeta_X cluster at zeta zeros as X grows; no error size | Source of the "smoothed staircase" picture in exact form; no quantitative error, no weight optimisation | summary (whole arXiv text) |
| 3 | D. A. Goldston, "On the function S(T) in the theory of the Riemann zeta-function", 1987 | J. Number Theory 27, 149-177, refereed | (paywalled) | On RH: `S = P_x + Z_x` with weight `(pi/2)u cot(pi u/2)`; mean square of S with a lower-order term `int_1^inf F(alpha)/alpha^2` | Typical-point analogue of items 1 and 3 (first term of Var R) | not read; known through works 4, 5, 9 |
| 4 | W. Heap, "Conditional mean values of long Dirichlet polynomials", 2022 | arXiv 2201.02108; Crossref lists Forum Math. 2026 | https://arxiv.org/abs/2201.02108 | Section 5: Goldston's formula restated; Lemma 10: mean square of `S - P_x` (x = T^beta, beta < 1/2) as `int k(u/2 pi beta) F(u) cos(...) du` | "Any weight" variance at a typical t; exp13 adds the Palm terms and u >= 1/2 | summary |
| 5 | T. H. Chan, "Lower order terms of the second moment of S(t)", 2006 | Acta Arith. 123, 313-333, refereed | https://arxiv.org/abs/math/0411501 | Goldston's method with a general smooth weight; all lower-order terms of `int S^2` from a ratios-conjecture pair correlation; numerical test on zeros to height 70,000 | Same family as work 4; finite-height pair correlation enters the variance of S | summary |
| 6 | A. LeClair, "Riemann Hypothesis and Random Walks: the Zeta case", 2021 | Symmetry 13, 2014, refereed | https://arxiv.org/abs/1601.00914 | Zeros from primes by solving `theta(t) + arg(truncated Euler product) = (n - 3/2) pi`; error estimate `cos(t log p_N)/(pi sqrt(log N))` gaps; zeros near 10^21, 10^22, the 10^100-th zero | Same recipe as exp13 (sharp cut). Different, non-RMT error estimate; no curve in u; no weight | full |
| 7 | M. V. Berry, J. P. Keating, "The Riemann zeros and eigenvalue asymptotics", 1999 | SIAM Review 41, 236-266, refereed | https://doi.org/10.1137/S0036144598347497 | Sec. 2: N_fl as prime sum, need `p < t/2pi` to resolve zeros, Fig. 2 with 50 primes; Sec. 4: form factor, tau*, finite-height correction R_c; Sec. 5: Riemann-Siegel lookalike with erfc-smoothed cutoff | States the u = 1 threshold in words. No error curve. The erfc smoothing is for the Dirichlet series of Z(t), not for the prime sum | full for pp. 238-249 and 254-261 |
| 8 | E. B. Bogomolny, J. P. Keating, "Gutzwiller's trace formula and spectral statistics: beyond the diagonal approximation", 1996 | Phys. Rev. Lett. 77, 1472-1475, refereed | https://doi.org/10.1103/PhysRevLett.77.1472 | Two-point function of zeros at finite height (diagonal + off-diagonal terms) | The formula used in item 4 | record; content via work 10 |
| 9 | F. Cordella, "Prime-Power Expansions and Boundary Corrections for the Secular Coefficients of Riemann-Zero Windows", Nov 2026 | arXiv 2611.26149, not refereed | https://arxiv.org/abs/2611.26149 | Secular coefficients of windows of zeros from prime powers plus the zero count; proves a mean-square identity for finite prime-power tails; lists the mean square of `S - S_Q` as open | Closest recent preprint. Different object; explicitly leaves the variance of the remainder open | full (pp. 1-18) |
| 10 | E. Bogomolny, "Riemann zeta function and quantum chaos", 2007 | review, arXiv 0708.4223 (journal: see BibTeX note) | https://arxiv.org/abs/0708.4223 | Sec. 7-8: finite-height R2, constants beta and delta, effective N | Convenient source of the item-4 formulas | summary |
| 11 | E. Bogomolny, O. Bohigas, P. Leboeuf, A. G. Monastra, "On the spacing distribution of the Riemann zeros: corrections to the asymptotic result", 2006 | J. Phys. A 39, 10743-10754, refereed | https://arxiv.org/abs/math/0602270 | Finite-height corrections to the spacing distribution; effective matrix size | Item 4: prior explanation of "zeros differ from GUE at finite height" | abstract |
| 12 | P. J. Forrester, A. Mays, "Finite-size corrections in random matrix theory and Odlyzko's dataset for the Riemann zeros", 2015 | Proc. R. Soc. A 471, 20150436, refereed | https://arxiv.org/abs/1506.06531 | Order 1/N^2 correction to spacing statistics, checked on Odlyzko's zeros | Item 4, same effect for another statistic | abstract |
| 13 | B. Rodgers, "Macroscopic pair correlation of the Riemann zeroes for smooth test functions", 2013 | Q. J. Math. 64, 1197-1219, refereed | https://arxiv.org/abs/1203.3275 | On RH the Bogomolny-Keating measure matches the true pair correlation for smooth test functions | Rigorous backing for the formula used in item 4 | abstract |
| 14 | C. P. Hughes, Z. Rudnick, "Linear statistics for zeros of Riemann's zeta function", 2002 | C. R. Math. 335, 667-670, refereed | https://arxiv.org/abs/math/0208220 | Variance of a smooth linear statistic of zeros `= int min(abs(u),1) fhat(u)^2 du` for small Fourier support | Rigorous zeta version of the first term of Var R | summary |
| 15 | T. Shirai, Y. Takahashi, "Random point fields associated with certain Fredholm determinants I", 2003 | J. Funct. Anal. 205, 414-463, refereed | https://doi.org/10.1016/S0022-1236(03)00171-X | Palm measure of a determinantal process is determinantal with kernel `K(x,y) - K(x,a)K(a,y)/K(a,a)` | The kernel K0 of NOTES 1.3 | record; statement via secondary sources |
| 16 | J. Main, V. A. Mandelshtam, G. Wunner, H. S. Taylor, "Harmonic inversion as a general method for periodic orbit quantization", 1998 | Nonlinearity 11, 1015-1035, refereed | https://arxiv.org/abs/chao-dyn/9709009 | About 2600 zeros to 12 digits from primes below 10^6 by harmonic inversion; needs `ln p_max = 2 ln(w/2pi)` | A different zeros-from-primes method that beats the staircase recipe once u >= 2 | abstract + summary |
| 17 | E. Carneiro, V. Chandee, M. B. Milinovich, "Bounding S(t) and S_1(t) on the Riemann hypothesis", 2013 | Math. Ann. 356, 939-968, refereed | https://arxiv.org/abs/1309.1526 | Best constants in bounds for S(t) from optimal band-limited majorants | Weight optimisation for another criterion (item 3) | abstract |
| 18 | M. M. Lugar, M. B. Milinovich, E. Quesada-Herrera, "On the number variance of zeta zeros and a conjecture of Berry", 2023 | Mathematika 69, 303-348, refereed | https://arxiv.org/abs/2211.14918 | Variance of S(t+h) - S(t) on RH; proves Berry's 1988 conjecture under a hypothesis | Background for variance of S and its non-GUE part | abstract |
| 19 | M. V. Berry, "Semiclassical formula for the number variance of the Riemann zeros", 1988 | Nonlinearity 1, 399-407, refereed | https://doi.org/10.1088/0951-7715/1/3/001 | Number variance from primes, with the split at tau* | Background (already in refs.bib) | abstract |
| 20 | R. Riser, V. Al. Osipov, E. Kanzieper, "Power spectrum of long eigenlevel sequences in quantum chaotic systems", 2017; and "Nonperturbative theory of power spectrum in complex systems", 2020 | Phys. Rev. Lett. 118, 204101; Ann. Phys. 413, 168065; refereed | https://arxiv.org/abs/1703.06398 , https://arxiv.org/abs/1910.07432 | Exact power spectrum of level displacements for beta = 2 (Painleve V), using a "tuned" circular ensemble | Same family (fluctuation of level positions, conditioning on a level); different statistic | abstract |
| 21 | P. Tian, R. Riser, E. Kanzieper, "On the asymptotic duality of spectral variances in random matrix theory and the 1/6 formula", 2026 | J. Math. Phys. 67, 123501 (as stated on arXiv), refereed | https://arxiv.org/abs/2604.17150 | Proves for beta = 2 the French-Mello-Pandey relation between number variance and variance of the L-th ordered level | Nearest exact RMT result on "position variance seen from a level" | abstract |
| 22 | R. Aurich, F. Steiner, "Staircase functions, spectral rigidity, and a rule for quantizing chaos", 1992 | Phys. Rev. A 45, 583-592, refereed | https://doi.org/10.1103/PhysRevA.45.583 | Levels as zeros of `cos(pi N(E))` with N(E) from a finite set of periodic orbits; numerical tests | The recipe `staircase = n - 1/2` in quantum chaos (already in refs.bib); no error law | abstract |
| 23 | R. Aurich, A. Baecker, F. Steiner, "Mode fluctuations as fingerprint of chaotic and non-chaotic systems", 1997 | Int. J. Mod. Phys. B 11, 805-849, refereed | https://arxiv.org/abs/chao-dyn/9608016 | Distribution of the staircase fluctuation; Gaussian for chaotic systems | Related to the u -> 0 end of the curve | abstract |
| 24 | G. Franca, A. LeClair, "Transcendental equations satisfied by the individual zeros of Riemann zeta, Dirichlet and modular L-functions", 2015; and arXiv 1307.8395 | Commun. Number Theory Phys. 9, 1-50 (as cited by LeClair 2021); refereed | https://arxiv.org/abs/1502.06003 , https://arxiv.org/abs/1307.8395 | The equation for the n-th zero with the exact arg zeta (not a prime sum) | Origin of the equation solved in exp13; no truncation analysis | abstract |
| 25 | E. Carneiro, V. Chandee, F. Littmann, M. B. Milinovich, "Hilbert spaces and the pair correlation of zeros of the Riemann zeta-function", 2014 preprint | arXiv 1406.5462 (journal not checked) | https://arxiv.org/abs/1406.5462 | Extremal band-limited functions for the pair-correlation measure | Optimisation over band-limited functions, different goal | abstract |
| 26 | Y. Bachilov, "On Statistics of the Riemann Zeros Differences", 2014 | arXiv 1402.0865, not refereed | https://arxiv.org/abs/1402.0865 | Numerical study of zero differences using a prime sum with several cut-offs | Seen in a listing only; looks peripheral | listing line only |

Also seen and judged not relevant: a 2025 preprint on a truncated Gaussian kernel for prime counting
(arXiv 2506.22634; primes from zeros, the opposite direction); Groskin 2026 (truncated Weil form, already in
refs.bib); several Zenodo/GitHub items with no usable content.

---------------------------------------------------------------------------------------------------

## 3. BibTeX

Already in `writeup/refs.bib` (keys can be used as they are): `Goldston1987`, `Berry1988`, `BerryKeating1999`,
`Gonek2012`, `GonekHughesKeating2007`, `LeClair2021`, `Ghosh2022`, `FrancaLeClair2014`, `Montgomery1973`,
`Odlyzko1987`, `Selberg1946`, `AurichSteiner1992`, `BogomolnyKeating1996`, `ShiraiTakahashi2003`, `Sakhr2003`.
I did not edit `refs.bib`.

New entries. Fields without a CHECK note were read from the Crossref record or the arXiv page today.

```bibtex
@article{BogomolnyBohigasLeboeufMonastra2006,
  author  = {Bogomolny, E. and Bohigas, O. and Leboeuf, P. and Monastra, A. G.},
  title   = {On the spacing distribution of the {R}iemann zeros: corrections to the asymptotic result},
  journal = {J. Phys. A: Math. Gen.},
  volume  = {39},
  number  = {34},
  pages   = {10743--10754},
  year    = {2006},
  doi     = {10.1088/0305-4470/39/34/010},
  eprint  = {math/0602270}
}

@article{Rodgers2013,
  author  = {Rodgers, Brad},
  title   = {Macroscopic pair correlation of the {R}iemann zeroes for smooth test functions},
  journal = {Q. J. Math.},
  volume  = {64},
  number  = {4},
  pages   = {1197--1219},
  year    = {2013},
  doi     = {10.1093/qmath/has024},
  eprint  = {1203.3275}
}

@article{ForresterMays2015,
  author  = {Forrester, Peter J. and Mays, Anthony},
  title   = {Finite-size corrections in random matrix theory and {O}dlyzko's dataset for the {R}iemann zeros},
  journal = {Proc. R. Soc. A},
  volume  = {471},
  number  = {2182},
  pages   = {20150436},
  year    = {2015},
  doi     = {10.1098/rspa.2015.0436},
  eprint  = {1506.06531}
}

@article{BornemannForresterMays2017,
  author  = {Bornemann, Folkmar and Forrester, Peter J. and Mays, Anthony},
  title   = {Finite size effects for spacing distributions in random matrix theory: circular ensembles and {R}iemann zeros},
  journal = {Stud. Appl. Math.},
  volume  = {138},
  number  = {4},
  pages   = {401--437},
  year    = {2017},
  doi     = {10.1111/sapm.12160},
  eprint  = {1608.04638}
}

% CHECK: Crossref lists this as a Forum Math. article of 2026 without volume or pages (probably online first).
@article{Heap2026,
  author  = {Heap, Winston},
  title   = {Conditional mean values of long {D}irichlet polynomials},
  journal = {Forum Math.},
  year    = {2026},
  doi     = {10.1515/forum-2024-0193},
  eprint  = {2201.02108},
  note    = {CHECK volume and pages}
}

@article{Chan2006,
  author  = {Chan, Tsz Ho},
  title   = {Lower order terms of the second moment of {$S(t)$}},
  journal = {Acta Arith.},
  volume  = {123},
  number  = {4},
  pages   = {313--333},
  year    = {2006},
  doi     = {10.4064/aa123-4-2},
  eprint  = {math/0411501}
}

@article{HughesRudnick2002,
  author  = {Hughes, Chris and Rudnick, Ze{\'e}v},
  title   = {Linear statistics for zeros of {R}iemann's zeta function},
  journal = {C. R. Math. Acad. Sci. Paris},
  volume  = {335},
  number  = {8},
  pages   = {667--670},
  year    = {2002},
  doi     = {10.1016/S1631-073X(02)02541-4},
  eprint  = {math/0208220}
}

@article{LugarMilinovichQuesadaHerrera2023,
  author  = {Lugar, Meghann Moriah and Milinovich, Micah B. and Quesada-Herrera, Emily},
  title   = {On the number variance of zeta zeros and a conjecture of {B}erry},
  journal = {Mathematika},
  volume  = {69},
  number  = {2},
  pages   = {303--348},
  year    = {2023},
  doi     = {10.1112/mtk.12184},
  eprint  = {2211.14918}
}

@article{MainMandelshtamWunnerTaylor1998,
  author  = {Main, J{\"o}rg and Mandelshtam, Vladimir A. and Wunner, G{\"u}nter and Taylor, Howard S.},
  title   = {Harmonic inversion as a general method for periodic orbit quantization},
  journal = {Nonlinearity},
  volume  = {11},
  number  = {4},
  pages   = {1015--1035},
  year    = {1998},
  doi     = {10.1088/0951-7715/11/4/014},
  eprint  = {chao-dyn/9709009}
}

@misc{Cordella2026,
  author = {Cordella, Francesco},
  title  = {Prime-Power Expansions and Boundary Corrections for the Secular Coefficients of {R}iemann-Zero Windows},
  year   = {2026},
  eprint = {2611.26149},
  archivePrefix = {arXiv},
  primaryClass  = {math.NT}
}

@article{CarneiroChandeeMilinovich2013,
  author  = {Carneiro, Emanuel and Chandee, Vorrapan and Milinovich, Micah B.},
  title   = {Bounding {$S(t)$} and {$S_1(t)$} on the {R}iemann hypothesis},
  journal = {Math. Ann.},
  volume  = {356},
  number  = {3},
  pages   = {939--968},
  year    = {2013},
  doi     = {10.1007/s00208-012-0876-z},
  eprint  = {1309.1526}
}

@article{RiserOsipovKanzieper2017,
  author  = {Riser, Roman and Osipov, Vladimir Al. and Kanzieper, Eugene},
  title   = {Power spectrum of long eigenlevel sequences in quantum chaotic systems},
  journal = {Phys. Rev. Lett.},
  volume  = {118},
  number  = {20},
  pages   = {204101},
  year    = {2017},
  doi     = {10.1103/PhysRevLett.118.204101},
  eprint  = {1703.06398}
}

% Journal details as given by the authors on the arXiv page; publisher record not opened.
@article{TianRiserKanzieper2026,
  author  = {Tian, Peng and Riser, Roman and Kanzieper, Eugene},
  title   = {On the asymptotic duality of spectral variances in random matrix theory and the ``1/6'' formula},
  journal = {J. Math. Phys.},
  volume  = {67},
  pages   = {123501},
  year    = {2026},
  doi     = {10.1063/5.0340386},
  eprint  = {2604.17150}
}

% CHECK: journal, volume and pages are taken from the reference list of LeClair (2021), not from the journal.
@article{FrancaLeClair2015,
  author  = {Fran{\c{c}}a, Guilherme and LeClair, Andr{\'e}},
  title   = {Transcendental equations satisfied by the individual zeros of {R}iemann $\zeta$, {D}irichlet and modular {$L$}-functions},
  journal = {Commun. Number Theory Phys.},
  volume  = {9},
  pages   = {1--50},
  year    = {2015},
  eprint  = {1502.06003},
  note    = {CHECK volume and pages}
}

% CHECK: only the arXiv number and title were verified. Journal details below are from memory.
@article{Bogomolny2007,
  author  = {Bogomolny, E.},
  title   = {Riemann zeta function and quantum chaos},
  journal = {Prog. Theor. Phys. Suppl.},
  volume  = {166},
  pages   = {19--44},
  year    = {2007},
  eprint  = {0708.4223},
  note    = {CHECK journal, volume, pages}
}

% CHECK: from memory, not verified today.
@article{DysonMehta1963,
  author  = {Dyson, Freeman J. and Mehta, Madan Lal},
  title   = {Statistical theory of the energy levels of complex systems. {IV}},
  journal = {J. Math. Phys.},
  volume  = {4},
  pages   = {701--712},
  year    = {1963},
  note    = {CHECK all fields}
}

% CHECK: from memory, not verified today. Cited by Tian-Riser-Kanzieper as the origin of the 1/6 relation.
@article{FrenchMelloPandey1978,
  author  = {French, J. B. and Mello, P. A. and Pandey, A.},
  title   = {Statistical properties of many-particle spectra. {II}. {T}wo-point correlations and fluctuations},
  journal = {Ann. Phys. (N.Y.)},
  volume  = {113},
  pages   = {277--293},
  year    = {1978},
  note    = {CHECK all fields}
}
```

Minimum list a paper on exp13 must cite: `Gonek2012`, `Ghosh2022`, `Goldston1987`, `Heap2026` (or `Chan2006`),
`HughesRudnick2002`, `ShiraiTakahashi2003`, `Montgomery1973`, `BerryKeating1999`, `LeClair2021`,
`MainMandelshtamWunnerTaylor1998`, `BogomolnyKeating1996`, `BogomolnyBohigasLeboeufMonastra2006`,
`Rodgers2013`, `ForresterMays2015`, `Cordella2026`. For the weight section add `Selberg1946`,
`GonekHughesKeating2007`, `CarneiroChandeeMilinovich2013`.

---------------------------------------------------------------------------------------------------

## 4. Suggested wording for the paper (my proposal, to be edited)

* "The representation of the truncated prime sum as a staircase with smoothed steps is due to Gonek (for
  his weight, on RH), and the first-order formula for the displacement of a zero appears in Ghosh's report.
  The mean square of the remainder at a typical height goes back to Goldston. What we add is the variance
  at a zero, which needs the Palm measure of the sine process, and its closed form."
* "For u >= 1 the formula rests on Montgomery's conjecture beyond alpha = 1."
* "The finite-height correction is that of Bogomolny and Keating; we only apply it to a new statistic."

---------------------------------------------------------------------------------------------------

## 5. Search queries used

Web searches (46):

1. variance of S(t) minus truncated prime sum Dirichlet polynomial mean square pair correlation Montgomery F(alpha) Goldston
2. Goldston 1987 "On the function S(T) in the theory of the Riemann zeta-function" mean square S(t) pair correlation
3. sine process Palm measure variance linear statistic "conditioned to have a point at the origin" kernel sine determinantal closed form dilogarithm
4. accuracy of Riemann zeros computed from truncated prime sum S(t) error versus cutoff random matrix theory prediction "zeros from primes"
5. Selberg approximate formula S(t) Dirichlet polynomial mean square of difference S(t) minus prime sum x = T^alpha asymptotic constant Tsang thesis
6. Berry Keating 1999 "Riemann zeros and eigenvalue asymptotics" truncated prime sum counting function resolve individual zeros how many primes needed
7. Aurich Steiner quantization rule truncated periodic orbit sum staircase function cos(pi N(E)) accuracy number of orbits needed resolve levels
8. smoothed counting function eigenvalues GUE "band-limited" OR "low-pass" staircase crossing level estimate error variance sine kernel sine integral
9. Bogomolny Keating finite height pair correlation Riemann zeros correction to GUE ... Bogomolny Bohigas Leboeuf Monastra spacing distribution corrections
10. LeClair zeros of zeta from primes truncated Euler product n-th zero accuracy versus number of primes cutoff error table
11. "Hilbert spaces and the pair correlation of zeros of the Riemann zeta-function" Carneiro Chandee Littmann Milinovich bandlimited reproducing kernel optimal
12. optimal weight smooth cutoff prime sum explicit formula approximating S(t) OR "arg zeta" minimise mean square error taper "does not vanish" at cutoff
13. Riemann zeros "from primes" explicit formula truncation error "universal curve" random matrix GUE prediction preprint 2025 2026
14. Shirai Takahashi Palm measure determinantal point process kernel K(x,y) - K(x,a)K(a,y)/K(a,a) theorem
15. Gonek Hughes Keating hybrid Euler-Hadamard product smooth truncation weight ... Gonek finite Euler products weights "2 - log n / log X"
16. Keating "Riemann zeta function and quantum chaology" truncated Euler product zeros resolution primes up to t/2pi Riemann-Siegel lookalike smoothing error function cutoff
17. Goldston "S(t) + " "sin(t log p)" mean square "F(\alpha)" "x = T^\beta" Dirichlet polynomial approximation to S(t) second moment remainder
18. variance linear statistics sine process odd function evaluated from a particle "Palm" OR "conditioned on an eigenvalue at" ... dilogarithm "Li_2"
19. "1/(4\sqrt{3}\pi" OR "4 sqrt(3) pi" zeros error truncated explicit formula OR "eigenvalue" "band-limited" counting function crossing rms
20. sine process reduced Palm measure Hua-Pickrell "spectral singularity" Bessel kernel linear statistics variance near singularity
21. Berry 1988 "Semiclassical formula for the number variance of the Riemann zeros" Nonlinearity prime sum truncation tau* diagonal approximation
22. Fujii mean square S(t+h)-S(t) pair correlation zeros Riemann zeta ... Berry conjecture number variance
23. Franca LeClair "Transcendental equations satisfied by the individual zeros of Riemann zeta, Dirichlet and modular L-functions"
24. Aurich Steiner "Staircase functions, spectral rigidity and a rule for quantizing chaos" Phys. Rev. A 45 1992
25. Berry "Riemann's zeta function: a model for quantum chaos?" 1986 truncated sum over primes zeros appear as peaks resolution
26. number variance smoothed staircase GUE "Gaussian smoothing" OR "band-limited" level counting function fluctuation of level positions "spectral rigidity"
27. Riser Osipov Kanzieper "Power spectrum of long eigenlevel sequences in quantum chaotic systems" tuned circular unitary ensemble Painleve V Riemann zeros
28. Faleiro Gomez Molina Munoz Relano Retamosa "Theoretical derivation of 1/f noise in quantum chaos" delta_n statistic power spectrum form factor
29. Gonek "finite Euler products" OR "truncated Euler product" zeros of zeta_X distance to zeta zeros numerical study mean error ... 2023 2024 2025
30. Rodgers "Macroscopic pair correlation of the Riemann zeroes for smooth test functions" Bogomolny Keating conjecture
31. Riemann zeros computed from prime sum smoothing window taper Fejer OR Hann OR "Riesz mean" OR "Cesaro" numerical experiment accuracy of zero locations
32. arXiv 2025 2026 "Riemann zeros" primes only reconstruction "argument of zeta" truncated prime sum error scaling "log X / log T" random matrix sine kernel prediction
33. Zenodo OR "Preprints.org" OR HAL 2025 2026 Riemann zeros from primes truncated explicit formula error "mean spacing" GUE "band-limited" staircase
34. Hughes Rudnick "Linear statistics for zeros of Riemann's zeta function" variance int min(|u|,1) |f^(u)|^2 du mock-Gaussian
35. variance of k-th nearest neighbour spacing GUE "Sigma^2" minus 1/6 French Mello Pandey Brody
36. Bogomolny Schmit "Semiclassical computations of energy levels" Nonlinearity 1993 accuracy truncated periodic orbit staircase
37. Main Mandelshtam Wunner Taylor "Riemann zeros and periodic orbit quantization by harmonic inversion" primes signal length
38. "zeros of the zeta function" OR "Riemann zeros" approximated from primes "Gibbs" OR "Lanczos sigma" OR "sigma factor" smoothing truncated Euler product
39. Goldston Gonek Montgomery "Mean values of the logarithmic derivative of the Riemann zeta-function ..." GUE hypothesis pair correlation equivalence
40. S(t) OR "log zeta(1/2+it)" approximation by Dirichlet polynomial over primes of length T^theta with theta>1 mean square error twin prime conjecture OR "pair correlation"
41. "number variance" measured from an eigenvalue OR "starting at a level" Palm sine kernel GUE exact formula
42. CUE eigenvalue counting function truncated Fourier series sum Tr U^k e^{-ik theta}/k truncated at k <= K error locating eigenangles
43. zeta zeros "Palm" sine process "seen from a zero" OR "conditioned to have a zero" linear statistics variance explicit formula prime sum evaluated at zeros
44. discrete mean square over zeros of Dirichlet polynomial prime sum ... Landau Gonek formula pair correlation "X = T^theta"
45. Riemann zeros low zeros "more rigid" OR "stronger repulsion" than GUE finite height correction Odlyzko nearest neighbor spacing
46. Gonek Montgomery "Zeros of a family of approximations of the Riemann zeta-function" IMRN 2013 abstract

arXiv listing queries (3): title "Power Spectrum of Long Eigenlevel Sequences"; phrases "zeros from primes" /
"truncated prime sum" / "band-limited staircase" (0 hits); abstracts with "Riemann zeros" + primes + prime sum /
Euler product / explicit formula + truncat* / cutoff (1 hit), and "zeta zeros" + S(t) + Dirichlet polynomial /
prime sum (1 hit: Cordella).

No personal details, names or project paths were put into any query.

---------------------------------------------------------------------------------------------------

## 6. Honest limits of this search

* **No MathSciNet, zbMATH or Google Scholar citation search.** The strongest test for item 1 would be
  "who cites Gonek 2012 and Goldston 1987": that was not possible. Gonek's paper promises "a fuller analysis
  later" of how the zeros cluster; I did not find a follow-up, but I could not search citations.
  Two candidates were looked at through search snippets only (46th web search): Gonek and Montgomery,
  "Zeros of a family of approximations of the Riemann zeta-function" (IMRN 2013, 4712-4733), is about
  truncations of the Dirichlet series (approximate functional equation), not prime sums, so it does not
  overlap; Gonek, "A note on finite Euler product approximations of the Riemann zeta-function"
  (Proc. AMS 143, 2015), was seen by title and one line only and was **not read**. It is the most likely
  place for an overlap that I missed.
* **Paywalled papers not read**: Goldston 1987, Berry 1988, Bogomolny-Keating 1996, Aurich-Steiner 1992,
  Shirai-Takahashi 2003, Selberg 1946, Fujii's papers, Keating 1993 ("The Riemann zeta-function and quantum
  chaology"), Berry 1986, Bogomolny-Schmit 1993, Dyson-Mehta 1963, French-Mello-Pandey 1978. What I say
  about them comes from later papers that quote them.
* **Automatic summaries**: the fetch tool returns a summary made by a small model, not the page itself.
  Rows marked "summary" may contain garbled formulas (for example the constant in front of Heap's Lemma 10).
  Rows marked "full" were read by me page by page (Cordella, LeClair, Ghosh pp. 1-12, Berry-Keating in part).
* **Probability literature**: I searched for the Palm variance in several phrasings and found nothing, but
  a closed form like this could sit unnoticed in a paper on "rigidity", "hyperuniformity" or "number variance
  from a point". A specialist in determinantal processes should be asked before claiming novelty of the
  formula as mathematics (as opposed to its use for zeta).
* **Physics literature before 1995** is poorly indexed on the open web. A quantitative statement on how
  well a truncated periodic-orbit staircase locates levels may exist in the Hamburg (Aurich, Sieber, Steiner)
  or Bristol papers of 1988 to 1994; I only saw abstracts.
* Web search is US-only in this tool and returns about ten results per query. Preprint servers other than
  arXiv (Zenodo, Preprints.org, HAL, viXra, ResearchGate) are covered poorly; the one targeted query (no. 33)
  returned mostly arXiv.
* The two "by hand" checks in section 1 (slope 3 against Ghosh's 3.1; LeClair's six zeros against the curve)
  are my own arithmetic on published numbers. No code was run.
* "Not found" means not found by these searches. It is not proof of novelty.
