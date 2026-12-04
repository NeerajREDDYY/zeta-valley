# Experiment 3: zeta zeros from the primes up to a cutoff (Connes-Consani-Moscovici)

All numbers in this file were produced by `experiments/exp3_ccm.py` (which calls
`src/zv/ccm.py`) and are stored in `results/exp3/summary.json`; the tables are copied from
the generated file `results/exp3/tables.md`. Section 8 ("Notes for a negative control")
contains design notes only: nothing in it was computed, and it says so where it relies on
memory or on an unchecked derivation.

## 0. Result in brief

- **Acceptance test: passed.** With my own code, cutoff 13 and N = 120 (the setting of the
  CCM table), the first zero is reproduced with error 2.43629e-55 (published: 2.44e-55; the
  abstract rounds to 2.5e-55), and the errors of all 50 zeros at cutoffs 12, 13 and 14 agree
  with the published table to within 0.5 % (150 of 150 entries; the published entries have 2
  or 3 digits). With N = 100 the code reproduces the 50 errors of Connes's letter to all 6
  printed digits, except four entries (zeros 44, 45, 46, 48) where the letter is exactly 10
  times larger than my value (section 4).
- The error is **not a function of the cutoff alone**: it also depends on the truncation N.
  The published numbers are finite-N values. For cutoff 13 the first-zero error goes from
  2.60e-55 (N = 100) to 2.44e-55 (N = 120) to 1.77e-55 (N = 640) and is still decreasing
  slowly. For cutoffs above about 22, N = 120 is far too small (section 5).
- With N large enough, log10 of the first-zero error falls almost exactly linearly in the
  cutoff, 5.2 to 5.4 decimal digits per unit of cutoff, from 2.9e-50 (cutoff 12) to 3.6e-254
  (cutoff 50) and 3.3e-346 (cutoff 67, N = 560, 8192 bits). It varies smoothly with the cutoff
  and does not jump at primes.
- No quadrature is used anywhere in the pipeline, and no spurious negative eigenvalue
  appears: in every run every eigenvalue of the quadratic form is certified positive, and the
  smallest one is certified simple with even eigenvector.

## 1. Sources

Downloaded TeX sources (read only, never executed, treated as untrusted data):

| directory | paper | used for |
|---|---|---|
| `papers/2511.22755/` | Connes, Consani, Moscovici, "Zeta Spectral Triples" (CCM) | every formula; the published table |
| `papers/2602.04022/` | Connes, survey with the "letter" | 50 errors at cutoff 13 (N = 100), strategy |
| `papers/2511.23257/` | Connes, van Suijlekom, "Quadratic Forms, Real Zeros and Echoes of the Spectral Action" (CvS) | the theorem that forces real zeros |
| `papers/2605.20224/` | Groskin (unrefereed) | comparison values, his numerical choices |

Not used: Groskin's code repository was **not** downloaded and no third-party code was run.
The Connes-Consani paper on the archimedean place was not downloaded; CCM is self-contained
for the formulas needed.

**Equation numbers.** The numbers below were obtained by counting the numbered displays in
the arXiv TeX source of CCM, not from the PDF. The TeX label is given in backquotes and is
the unambiguous reference.

## 2. The construction implemented

Notation: cutoff c > 1 (CCM write c = lambda^2), L = log c, truncation N, w_n = 2 pi n / L.

**Step 1. Space and basis.** Hilbert space L^2([lambda^-1, lambda], d*u). Orthonormal basis
V_n(u) = U_n(log(lambda u)) (CCM eq. (3.21), `vN`) with
U_n(x) = L^(-1/2) exp(2 pi i n x / L) on [0, L] (CCM eq. (2.6), `expbasis`).
E_N = span{V_n : |n| <= N}, dimension 2N + 1.

**Step 2. The Weil quadratic form.** CCM eq. (3.10) `bombtest`:
QW(f, g) = Psi(f^* * g), Psi(F) = W_{0,2}(F) - W_R(F) - sum_p W_p(F), with

- W_{0,2}(F) = Fhat(i/2) + Fhat(-i/2) (CCM eq. (3.11), `bombtest-0`; the pole of zeta);
- W_p(F) = (log p) sum_{m>=1} p^(-m/2) (F(p^m) + F(p^-m)) (CCM eq. (3.7), `bombieriexplicit1bis`);
- W_R(F) = (log 4 pi + gamma) F(1) + int_1^inf (F(x) + F(1/x) - 2 x^(-1/2) F(1)) x^(1/2)/(x - 1/x) d*x
  (unnumbered display after (3.7)).

QW_lambda is the restriction to functions supported in [lambda^-1, lambda] (CCM section 3.1).
Its matrix in the basis V_n is tau[n,m] = QW_lambda(V_n, V_m) = Psi^#(F) with
F(x) = q(U_n, U_m)(log x) (CCM eq. (4.1), `weilformbase`), where (CCM Lemma 2.3, `polarize0`), for
0 <= y <= L,

    q(U_n,U_m)(y) = (sin(2 pi m y/L) - sin(2 pi n y/L)) / (pi (n - m))     (m != n)
    q(U_n,U_n)(y) = 2 (1 - y/L) cos(2 pi n y/L)

The three contributions:

1. **Pole term** (CCM Lemma 4.1, eq. (4.2), `hh`):
   W_{0,2}(n,m) = 32 L sinh^2(L/4) (L^2 - 16 pi^2 m n) / ((L^2 + 16 pi^2 m^2)(L^2 + 16 pi^2 n^2)).
   This is rank two: 32 L sinh^2(L/4) (u_n u_m - v_n v_m), u_n = L/(L^2 + 16 pi^2 n^2),
   v_n = 4 pi n/(L^2 + 16 pi^2 n^2).
2. **Prime term** (CCM eq. (4.3), `bomp`):
   sum_p W_p(n,m) = sum over 1 < k <= c of Lambda(k) k^(-1/2) q(U_n,U_m)(log k),
   Lambda = von Mangoldt function. Only prime powers k <= c occur.
3. **Archimedean term** (CCM eq. (4.4), `weinfty`): with omega = q(U_n,U_m),
   W_R(n,m) = (omega(0)/2)(gamma + log(4 pi (e^L - 1)/(e^L + 1))) + int_0^L (e^(x/2) omega(x) - omega(0))/(e^x - e^-x) dx.
   CCM Proposition 4.3 (`bigmatrix`): W_R(n,m) = (alpha_L(m) - alpha_L(n))/(n - m) for m != n,
   W_R(n,n) = 2 gamma_L(n) - 2 beta_L(n), with (CCM eqs. (4.12)-(4.14)), rho(x) = e^(x/2)/(e^x - e^-x):

       alpha_L(n) = (1/pi) int_0^L sin(w_n x) rho(x) dx
       beta_L(n)  = (1/L)  int_0^L x cos(w_n x) rho(x) dx
       gamma_L(n) = int_0^L (cos(w_n x) - e^(-x/2)) rho(x) dx + w(L),
       w(L) = (gamma + log 4 pi)/2 - (1/2) log((e^L + 1)/(e^L - 1))

   (gamma_L is written here in the form that follows from (4.4); the printed definition differs,
   see pitfall 6.1.)

   **How the integrals are evaluated** (this is CCM Proposition 4.2, `computearch`, eqs. (4.5)-(4.7),
   with the 2F1 and Lerch series summed directly). Expand rho(x) = sum_{k>=0} e^(-c_k x),
   c_k = 2k + 1/2, integrate term by term (the three elementary integrals are CCM eqs. (4.8)-(4.10)),
   and sum the part that does not carry the factor e^(-c_k L) in closed form:

       alpha_L(n) = (1/pi) [ (1/2) Im psi(1/4 + i pi n/L) - sum_k e^(-c_k L) w_n/(c_k^2 + w_n^2) ]
       beta_L(n)  = (1/L)  [ (1/4) Re psi'(1/4 + i pi n/L)
                             - sum_k e^(-c_k L) ( (c_k^2 - w_n^2)/(c_k^2 + w_n^2)^2 + L c_k/(c_k^2 + w_n^2) ) ]
       gamma_L(n) = -(1/2) Re[psi(1/4 + i pi n/L) - psi(1/4)]
                    + sum_k e^(-c_k L) w_n^2/(c_k (c_k^2 + w_n^2)) + cw(L)
       cw(L) = (1/2) log((e^(L/2) - 1)/(e^(L/2) + 1)) + atan(e^(L/2)) - pi/4 + gamma/2 + (1/2) log(8 pi)

   psi = digamma, psi' = trigamma. cw(L) is the closed form that CCM print as "c(L) + w(L)"
   after eq. (4.11) (`corectc`). The series converge geometrically (ratio e^(-2L)).

**Assembled matrix** (function `weil_matrix`): tau = W_{0,2} - W_R - sum_p W_p, i.e.

    tau[n,m] = W_{0,2}(n,m) + (B_n - B_m)/(n - m)                          (n != m)
    tau[n,n] = W_{0,2}(n,n) - 2 gamma_L(n) + 2 beta_L(n) - sum_k Lambda(k) k^(-1/2) 2 (1 - log k/L) cos(w_n log k)
    B_n = alpha_L(n) + (1/pi) sum_k Lambda(k) k^(-1/2) sin(w_n log k),   B_{-n} = -B_n

This is the divided-difference shape of CCM Lemma 5.1 (`basicexpli`, eq. (5.2)).

**Step 3. Ground state.** tau commutes with the parity V_n -> V_{-n} (CCM Lemma 5.2, `basics`), so
the code works with the even block E ((N+1) x (N+1), basis V_0, (V_n + V_{-n})/sqrt 2) and the odd
block O (N x N). Find the smallest eigenvalue eps_N of tau and check that it is simple and that its
eigenvector xi is even ("even-simple", CCM Definition 5.3). This is the hypothesis of CCM
Theorem 5.10 (`finmain`, the same statement as Theorem 1.1); it is not proved in the paper for
general lambda (CCM section 8, first missing step), so it is verified here, rigorously, for each
(cutoff, N) that was run.

**Step 4. Approximate zeros.** By CCM Theorem 5.10 (ii)-(iii) the spectrum of the perturbed
operator D_log^(lambda,N) is the zero set of the Fourier transform (CCM eq. (5.25), `four`)

    xihat(z) = 2 L^(-1/2) sin(zL/2) sum_{j=-N}^{N} xi_j / (z - 2 pi j/L).

The sine factor cancels the poles, so the zeros are the trivial ones 2 pi j/L with |j| > N and the
zeros of S(z) = sum_j xi_j/(z - 2 pi j/L). With xi even, w = z^2, p_n = (2 pi n/L)^2 and the
normalisation sum_j xi_j = 1 (CCM eq. (5.4), `norxi`; the zeros do not depend on the scale),

    z S(z) = g(w) = 1 + sum_{n=1}^{N} 2 xi_n p_n / (w - p_n).

g has exactly N zeros w_1 < ... < w_N (the numerator is a monic polynomial of degree N); the
approximations to the zeta zeros are z_k = sqrt(w_k), k = 1..N. The reported error is
|z_k - gamma_k| with gamma_k the k-th zero from `flint.acb.zeta_zeros`.

## 3. Numerical choices, and how independence from them was checked

| choice | value | check |
|---|---|---|
| arithmetic | Arb ball arithmetic (python-flint 0.9.0) throughout | every reported number has a certified radius (stored in `summary.json`) |
| working precision | 1024 bits for cutoff <= 24; 2048 or 4096 bits above; doubled automatically until every certification succeeds and every error has relative radius < 1e-12 (`run_adaptive`). Largest used: 8192 bits | precision ladder below |
| quadrature | **none** | closed forms compared with mpmath tanh-sinh quadrature of CCM eq. (4.4) at 40 digits, 20 matrix entries at cutoffs 13 and 30: largest difference 5.3e-70 |
| series truncation | K = (prec + 40) ln 2 / (2L) + 3 terms (146 terms at cutoff 13, 1024 bits); the rigorous tail bound (4 + 2L) e^(-(2K+1/2)L)/(1 - e^(-2L)) (1.4e-325 there) is added to the ball radius | K changes with the precision, so the precision ladder also tests it |
| truncation N | 120 (CCM), 100 (Connes letter, Groskin), and N up to 640 | **results depend on N**; see section 5 |
| eigen-solver | "full": Arb certified eigen-decomposition of both parity blocks (all eigenvalues isolated in disjoint balls). "fast": approximate inverse iteration + Rayleigh-quotient polish, then a rigorous residual bound, and LDL^T inertia certificates that O - sigma and E - sigma + x x^T/|x|^2 are positive definite (sigma = 100 x the Rayleigh quotient); by rank-one interlacing the ground state is then simple and even; eigenvector enclosure by Davis-Kahan | both methods give identical results (all 50 errors to the 12 printed digits) at cutoff 13, N = 120 |
| zero finder | starting values = approximate eigenvalues of diag(p) - c 1^T; Newton polish; one interval-Newton step per zero proves existence and uniqueness in a ball; N pairwise disjoint balls account for all N zeros of g | completeness is part of the certificate; a run fails if fewer than N zeros are certified |
| true zeros | `flint.acb.zeta_zeros(1, 50)` at the working precision | certified balls |

**Precision ladder** (cutoff 13, N = 120, full method, fixed precision, no doubling):

| bits | digits | certified | err 1 | err 50 | max relative radius | max rel. diff. to highest precision |
|---|---|---|---|---|---|---|
| 256 | 77 | no (eigenvalues not isolated) | - | - | - | - |
| 384 | 115 | no (zeros not all certified) | - | - | - | - |
| 512 | 154 | yes | 2.436292842e-55 | 2.044448829e-3 | 3.6e-09 | 0.0e+00 |
| 664 | 199 | yes | 2.436292842e-55 | 2.044448829e-3 | 9.8e-52 | 0.0e+00 |
| 1024 | 308 | yes | 2.436292842e-55 | 2.044448829e-3 | 4.5e-152 | 0.0e+00 |
| 1536 | 462 | yes | 2.436292842e-55 | 2.044448829e-3 | 1.7e-279 | 0.0e+00 |
| 2048 | 616 | yes | 2.436292842e-55 | 2.044448829e-3 | 0.0e+00 | 0.0e+00 |

("0.0e+00" in the last column: the 15 printed digits of all 50 errors are identical. The
"0.0e+00" radius at 2048 bits is a radius too small for a double.) 664 bits is the "200 digits"
quoted by CCM; it is enough, 384 bits (115 digits) is not enough for a certified result.

**Other consistency checks** (all in `summary.json` under `checks`):

- Zero side of the explicit formula: tau[n,m] = sum over zeta zeros gamma of
  Vhat_n(gamma) Vhat_m(gamma), Vhat_n(s) = 2 L^(-1/2) sin(sL/2)/(s - 2 pi n/L), summed over the first
  2000 zeros plus a mean-density tail estimate. Agreement to 2.0e-7 at cutoffs 13 and 14 for 7
  entries each (the tail estimate itself is 7e-4). This checks every sign and constant of the three
  terms together, but only to 7 digits. The tail needs the Landau term Lambda(c)/sqrt(c) when the
  cutoff is itself a prime power (cutoff 13), otherwise the check is off by 7e-5.
- Structure: symmetry, parity, the divided-difference shape and oddness of b_n hold to 1e-86 at
  300 bits; the certified spectrum of the full 41 x 41 matrix equals the union of the spectra of
  the two parity blocks (cutoff 13, N = 20).

## 4. Comparison with published values

### 4.1 CCM table (arXiv:2511.22755, section 6), N = 120

Absolute error of zero k; "pub" = published, "ours" = this code. All 50 rows are in
`comparison_published.csv`.

| k | c=12 pub | c=12 ours | c=13 pub | c=13 ours | c=14 pub | c=14 ours |
|---|---|---|---|---|---|---|
| 1 | 3.41e-50 | 3.4076e-50 | 2.44e-55 | 2.4363e-55 | 1.07e-60 | 1.0652e-60 |
| 2 | 5.89e-47 | 5.8927e-47 | 4.5e-52 | 4.4957e-52 | 2.08e-57 | 2.0774e-57 |
| 3 | 5.18e-45 | 5.1850e-45 | 4.16e-50 | 4.1559e-50 | 2.0e-55 | 2.0028e-55 |
| 4 | 4.2e-42 | 4.2015e-42 | 3.65e-47 | 3.6520e-47 | 1.89e-52 | 1.8856e-52 |
| 5 | 7.84e-41 | 7.8384e-41 | 7.11e-46 | 7.1137e-46 | 3.81e-51 | 3.8104e-51 |
| 10 | 2.99e-32 | 2.9857e-32 | 3.98e-37 | 3.9820e-37 | 2.96e-42 | 2.9563e-42 |
| 15 | 2.18e-25 | 2.1766e-25 | 4.82e-30 | 4.8171e-30 | 5.48e-35 | 5.4808e-35 |
| 20 | 9.55e-20 | 9.5453e-20 | 3.54e-24 | 3.5374e-24 | 6.19e-29 | 6.1947e-29 |
| 25 | 1.94e-15 | 1.9428e-15 | 1.33e-19 | 1.3327e-19 | 3.89e-24 | 3.8866e-24 |
| 30 | 2.72e-11 | 2.7193e-11 | 4.21e-15 | 4.2121e-15 | 2.39e-19 | 2.3878e-19 |
| 35 | 2.89e-7 | 2.8935e-7 | 1.04e-10 | 1.0450e-10 | 1.16e-14 | 1.1647e-14 |
| 40 | 1.83e-4 | 1.8277e-4 | 2.0e-7 | 1.9994e-7 | 5.24e-11 | 5.2380e-11 |
| 45 | 1.19e-2 | 1.1856e-2 | 5.3e-5 | 5.3001e-5 | 3.8e-8 | 3.8003e-8 |
| 48 | 1.43e-1 | 1.4286e-1 | 2.0e-3 | 2.0025e-3 | 2.98e-6 | 2.9756e-6 |
| 49 | 1.98e-1 | 1.9809e-1 | 3.01e-3 | 3.0069e-3 | 5.34e-6 | 5.3403e-6 |
| 50 | 9.02e-2 | 9.0239e-2 | 2.04e-3 | 2.0444e-3 | 4.78e-6 | 4.7849e-6 |

Ratio ours/published over all 50 zeros: [0.9963, 1.0042] (cutoff 12), [0.9967, 1.0048]
(cutoff 13), [0.9955, 1.0041] (cutoff 14). Every deviation is within the rounding of the published
2 or 3 digits. The published statement "errors ranging from 2.5e-55 for the first zero to
approximately 1e-3 for the fiftieth" corresponds to 2.436e-55 and 2.04e-3 here.

Lowest eigenvalues of the form at cutoff 13, N = 120 (not published by CCM): even block
3.48398819933e-59, 1.31185428457e-51, 1.09069940322e-44, ...; odd block 3.05591339752e-55,
4.24957812883e-48, ...; largest eigenvalue 5.79. All 241 eigenvalues are certified positive.

### 4.2 Connes's letter (arXiv:2602.04022), cutoff 13, N = 100

The survey lists 50 errors with 6 digits; a footnote says the computation used N = 100.

| k | published | ours | ours/published |
|---|---|---|---|
| 1 | 2.60179e-55 | 2.601792e-55 | 1.00000 |
| 2 | 4.80071e-52 | 4.800709e-52 | 1.00000 |
| 3 | 4.43756e-50 | 4.437561e-50 | 1.00000 |
| 10 | 4.24869e-37 | 4.248685e-37 | 1.00000 |
| 20 | 3.76751e-24 | 3.767509e-24 | 1.00000 |
| 30 | 4.47113e-15 | 4.471135e-15 | 1.00000 |
| 40 | 2.10931e-7 | 2.109312e-7 | 1.00000 |
| 43 | 5.77737e-6 | 5.777368e-6 | 1.00000 |
| 44 | 0.000141389 | 1.413890e-5 | 0.10000 |
| 45 | 0.000556111 | 5.561107e-5 | 0.10000 |
| 46 | 0.000720794 | 7.207937e-5 | 0.10000 |
| 47 | 0.000314865 | 3.148651e-4 | 1.00000 |
| 48 | 0.0209081 | 2.090810e-3 | 0.10000 |
| 49 | 0.00313565 | 3.135655e-3 | 1.00000 |
| 50 | 0.00212727 | 2.127273e-3 | 1.00000 |

46 of 50 entries agree to the 6 printed digits. Entries 44, 45, 46 and 48 of the letter are
exactly 10 times my values (same digits, decimal point shifted). My values for these four zeros
fit the smooth trend of the neighbours and of the CCM table (N = 120: 2.0e-3 at k = 48); the
letter's do not (0.0209 at k = 48 between 3.1e-4 and 3.1e-3). I take this to be a misprint in the
letter, but that is an inference.

### 4.3 First zero at cutoff 13, all sources

| source | N | first-zero error | lowest eigenvalue |
|---|---|---|---|
| CCM abstract/introduction | not stated | 2.5e-55 | - |
| CCM section 6 table | 120 | 2.44e-55 | - |
| Connes letter | 100 | 2.60179e-55 | - |
| Groskin (T = 800 quadrature) | 100 | 2.005e-55 | 2.865e-59 |
| this work | 100 | 2.60179e-55 | 3.72090e-59 |
| this work | 120 | 2.43629e-55 | 3.48399e-59 |
| this work | 640 | 1.766e-55 | 2.523e-59 |

### 4.4 Groskin (arXiv:2605.20224, unrefereed), N = 100

Groskin evaluates the archimedean term by numerical integration truncated at T = 800 and extracts
the first zero by a root finder; this work uses closed forms.

| cutoff | lowest eig. Groskin | lowest eig. ours | err 1 Groskin | err 1 ours | ours/Groskin |
|---|---|---|---|---|---|
| 13 | 2.865e-59 | 3.721e-59 | 2.005e-55 | 2.602e-55 | 1.298 |
| 14 | 4.835e-65 | 1.642e-64 | 3.541e-61 | 1.198e-60 | 3.383 |
| 17 | 2.030e-80 | 2.846e-80 | 1.634e-76 | 2.289e-76 | 1.401 |
| 19 | 1.265e-90 | 1.918e-90 | 1.070e-86 | 1.620e-86 | 1.514 |
| 23 | 5.959e-107 | 8.494e-107 | 5.520e-103 | 7.861e-103 | 1.424 |
| 29 | 4.366e-124 | 6.251e-124 | 4.587e-120 | 6.562e-120 | 1.431 |
| 31 | 1.045e-128 | 1.468e-128 | 1.141e-124 | 1.601e-124 | 1.403 |
| 37 | 4.670e-140 | 6.728e-140 | 5.686e-136 | 8.186e-136 | 1.440 |
| 41 | 2.122e-146 | 3.093e-146 | 2.760e-142 | 4.018e-142 | 1.456 |
| 43 | 2.519e-149 | 3.707e-149 | 3.379e-145 | 4.967e-145 | 1.470 |
| 47 | 2.994e-154 | 4.225e-154 | 4.270e-150 | 6.019e-150 | 1.410 |
| 53 | 9.615e-161 | 1.369e-160 | 1.493e-156 | 2.124e-156 | 1.423 |
| 59 | 2.328e-166 | 3.296e-166 | 3.911e-162 | 5.532e-162 | 1.415 |
| 61 | 5.063e-168 | 7.243e-168 | 8.722e-164 | 1.246e-163 | 1.429 |
| 67 | 7.993e-173 | 1.138e-172 | 1.478e-168 | 2.101e-168 | 1.422 |

Same order of magnitude at every cutoff, but not the same numbers: my errors are larger by a
factor 1.3 to 1.5 (3.4 at cutoff 14). At cutoff 13 my N = 100 value equals Connes's N = 100 value
to 6 digits, and Groskin's does not. Groskin's own convergence table gives 1.455e-55 at T = 400
and 2.005e-55 at T = 800, i.e. his value is still rising with T towards 2.60e-55. The likely
explanation is therefore his truncation of the archimedean integral; I did not run his code, so
this is not verified.

Cutoff 100 (his N-sweep; he reports the smallest *positive* even eigenvalue, because his T = 800
matrix has 3 to 11 negative eigenvalues, which he attributes to the truncation; here the lowest
eigenvalue is certified positive and simple). "digits" = floor(-log10 of the first-zero error).

| N | lowest eig. Groskin | lowest eig. ours | digits Groskin | digits ours | err 1 ours | bits |
|---|---|---|---|---|---|---|
| 100 | 1.22e-191 | 2.437e-191 | - | 186 | 6.235e-187 | 2048 |
| 150 | 6.42e-248 | 6.577e-248 | 242 | 242 | 1.141e-243 | 4096 |
| 200 | 4.87e-295 | 1.737e-294 | - | 289 | 2.553e-290 | 4096 |
| 250 | 2.08e-334 | 3.885e-334 | 329 | 329 | 5.236e-330 | 4096 |

At cutoff 67, N = 150 he reports a lowest eigenvalue 5.329e-219; this code gives 8.925e-219.

Published qualitative statements checked: "13 -> 14 improves the first zero by about 5 orders":
2.436e-55 -> 1.065e-60 at N = 120, a factor 2.3e5. "About 1.5e-168 at cutoff 67": 2.10e-168 at his
N = 100, but this is a finite-N value (3.2e-188 at N = 120, see section 5).

## 5. Dependence on the cutoff and on N

Complete tables: `tables.md` (sections D, E, F), `errors_by_cutoff.csv` (N = 120, 50 zeros x 49
cutoffs), `errors_by_cutoff_largeN.csv` (N about 8 x cutoff), `n_convergence.csv`.

### 5.1 Fixed N = 120 (the CCM setting), selected rows

| cutoff | bits | lowest eigenvalue | 2nd even | lowest odd | err 1 | err 10 | err 25 | err 50 |
|---|---|---|---|---|---|---|---|---|
| 2 | 1024 | 1.330e-3 | 6.607e-1 | 7.462e-2 | 2.130e-1 | 4.299e1 | 1.390e2 | 3.110e2 |
| 3 | 1024 | 5.552e-8 | 1.460e-3 | 1.578e-5 | 4.635e-5 | 1.031e1 | 5.617e1 | 1.439e2 |
| 5 | 1024 | 9.755e-18 | 5.037e-12 | 1.051e-14 | 2.561e-14 | 5.338e-2 | 1.389e1 | 5.420e1 |
| 7 | 1024 | 7.671e-28 | 1.880e-21 | 1.642e-24 | 3.199e-24 | 6.446e-9 | 3.027e0 | 2.333e1 |
| 10 | 1024 | 1.744e-43 | 2.499e-36 | 8.278e-40 | 1.020e-39 | 1.737e-22 | 1.257e-7 | 4.291e0 |
| 12 | 1024 | 5.122e-54 | 1.693e-46 | 4.039e-50 | 3.408e-50 | 2.986e-32 | 1.943e-15 | 9.024e-2 |
| 12.5 | 1024 | 1.212e-56 | 4.584e-49 | 1.044e-52 | 8.277e-53 | 1.004e-34 | 1.545e-17 | 1.598e-2 |
| 13 | 1024 | 3.484e-59 | 1.312e-51 | 3.056e-55 | 2.436e-55 | 3.982e-37 | 1.333e-19 | 2.044e-3 |
| 13.5 | 1024 | 6.312e-62 | 3.183e-54 | 5.810e-58 | 4.512e-58 | 9.682e-40 | 6.561e-22 | 1.029e-4 |
| 14 | 1024 | 1.460e-64 | 9.384e-57 | 1.668e-60 | 1.065e-60 | 2.956e-42 | 3.887e-24 | 4.785e-6 |
| 16 | 1024 | 3.743e-75 | 4.460e-67 | 5.606e-71 | 2.925e-71 | 1.899e-52 | 2.153e-33 | 1.301e-12 |
| 20 | 1024 | 2.505e-96 | 6.814e-88 | 5.494e-92 | 2.155e-92 | 4.577e-73 | 9.822e-53 | 1.409e-28 |
| 24 | 1024 | 3.313e-115 | 9.871e-107 | 7.872e-111 | 3.063e-111 | 1.571e-91 | 2.953e-70 | 1.115e-43 |
| 30 | 2048 | 2.194e-135 | 3.995e-127 | 4.031e-131 | 2.241e-131 | 3.926e-111 | 1.563e-88 | 1.942e-58 |
| 40 | 2048 | 3.622e-158 | 6.844e-150 | 6.891e-154 | 4.278e-154 | 4.477e-133 | 1.599e-108 | 4.934e-73 |
| 67 | 2048 | 2.004e-192 | 2.790e-184 | 3.364e-188 | 3.203e-188 | 1.419e-165 | 7.547e-137 | 7.028e-89 |
| 100 | 2048 | 3.487e-215 | 5.745e-207 | 6.147e-211 | 7.297e-211 | 9.212e-187 | 3.259e-154 | 2.415e-93 |

Observations:

- Each unit of cutoff gains 3.7 digits on the first zero from cutoff 2 to 3, about 5 from 5 to 6,
  and 5.1 to 5.4 from cutoff 7 to 21. Above cutoff 22 the gain per unit drops (2.9 digits from 29
  to 30, 1.9 from 39 to 40): the N = 120 basis is exhausted, not the method (5.3).
- The error varies smoothly with the cutoff: 12, 12.5, 13, 13.5, 14 give 3.4e-50, 8.3e-53, 2.4e-55,
  4.5e-58, 1.07e-60. Between cutoff 12 and 13 no prime power enters at all (the term k = 13 has
  weight zero at cutoff exactly 13, pitfall 3), yet 5.1 digits are gained; between 13 and 14 the
  only change in the prime term is that 13 acquires its weight, and 5.4 digits are gained.
- At small cutoff the higher zeros are not approximated at all (error 311 for the 50th zero at
  cutoff 2): the corresponding eigenvalues are still essentially the unperturbed grid 2 pi j/L.
- The ratio (first-zero error)/(lowest eigenvalue) grows slowly: 160 at cutoff 2, 7.0e3 at
  cutoff 13, 1.0e4 at cutoff 30, 2.1e4 at cutoff 100.

### 5.2 N scaled with the cutoff (N about 8 x cutoff, at least 240)

| cutoff | N | bits | lowest eigenvalue | 2nd even | lowest odd | err 1 | err 10 | err 25 | err 50 |
|---|---|---|---|---|---|---|---|---|---|
| 12 | 240 | 1024 | 4.363e-54 | (> 4.363e-52) | (> 4.363e-52) | 2.904e-50 | 2.561e-32 | 1.697e-15 | 8.556e-2 |
| 13 | 240 | 1024 | 2.819e-59 | (> 2.819e-57) | (> 2.819e-57) | 1.972e-55 | 3.242e-37 | 1.104e-19 | 1.831e-3 |
| 14 | 240 | 1024 | 1.206e-64 | (> 1.206e-62) | (> 1.206e-62) | 8.799e-61 | 2.454e-42 | 3.271e-24 | 4.241e-6 |
| 16 | 240 | 1024 | 2.846e-75 | (> 2.846e-73) | (> 2.846e-73) | 2.225e-71 | 1.449e-52 | 1.657e-33 | 1.037e-12 |
| 18 | 240 | 1024 | 5.711e-86 | (> 5.711e-84) | (> 5.711e-84) | 4.708e-82 | 5.907e-63 | 3.461e-43 | 1.733e-20 |
| 20 | 240 | 1024 | 1.342e-96 | (> 1.342e-94) | (> 1.342e-94) | 1.155e-92 | 2.446e-73 | 5.216e-53 | 7.391e-29 |
| 22 | 240 | 1024 | 2.511e-107 | (> 2.511e-105) | (> 2.511e-105) | 2.236e-103 | 7.236e-84 | 4.356e-63 | 8.473e-38 |
| 24 | 240 | 2048 | 4.973e-118 | (> 4.973e-116) | (> 4.973e-116) | 4.559e-114 | 2.100e-94 | 2.986e-73 | 4.915e-47 |
| 26 | 240 | 2048 | 9.599e-129 | (> 9.599e-127) | (> 9.599e-127) | 9.017e-125 | 5.599e-105 | 1.642e-83 | 1.600e-56 |
| 28 | 240 | 2048 | 1.727e-139 | (> 1.727e-137) | (> 1.727e-137) | 1.656e-135 | 1.327e-115 | 7.196e-94 | 3.135e-66 |
| 30 | 240 | 2048 | 3.274e-150 | (> 3.274e-148) | (> 3.274e-148) | 3.197e-146 | 3.193e-126 | 2.948e-104 | 4.649e-76 |
| 32 | 280 | 2048 | 5.507e-161 | (> 5.507e-159) | (> 5.507e-159) | 5.464e-157 | 6.619e-137 | 9.722e-115 | 4.690e-86 |
| 36 | 320 | 4096 | 1.304e-182 | (> 1.304e-180) | (> 1.304e-180) | 1.329e-178 | 2.216e-158 | 7.018e-136 | 2.127e-106 |
| 40 | 320 | 4096 | 3.841e-204 | (> 3.841e-202) | (> 3.841e-202) | 3.996e-200 | 8.610e-180 | 5.034e-157 | 6.559e-127 |
| 50 | 400 | 4096 | 3.313e-258 | (> 3.313e-256) | (> 3.313e-256) | 3.579e-254 | 1.221e-233 | 2.137e-210 | 3.724e-179 |
| 67 | 560 | 8192 | 2.979e-350 | (> 2.979e-348) | (> 2.979e-348) | 3.344e-346 | 1.815e-325 | 9.613e-302 | 2.257e-269 |

Here log10(err 1) is very nearly linear in the cutoff: -49.5, -54.7, -60.1 at cutoffs 12, 13, 14
and -91.9, -145.5, -199.4, -253.4, -345.5 at 20, 30, 40, 50, 67, i.e. 5.2 to 5.4 digits per unit
of cutoff over the whole range. The error of the 50th zero is 4.6e-76 at cutoff 30 and 3.7e-179 at
cutoff 50.

### 5.3 Dependence on N at fixed cutoff

| cutoff | N | bits | lowest eigenvalue | 2nd even | lowest odd | err 1 | err 10 | err 25 | err 50 |
|---|---|---|---|---|---|---|---|---|---|
| 13 | 20 | 1024 | 1.566e-39 | (> 1.566e-37) | (> 1.566e-37) | 2.268e-35 | 3.440e-9 | - | - |
| 13 | 30 | 1024 | 4.915e-48 | (> 4.915e-46) | (> 4.915e-46) | 4.408e-44 | 3.591e-24 | 2.321e1 | - |
| 13 | 40 | 1024 | 9.463e-54 | (> 9.463e-52) | (> 9.463e-52) | 7.188e-50 | 3.799e-31 | 3.789e-11 | - |
| 13 | 60 | 1024 | 1.014e-58 | (> 1.014e-56) | (> 1.014e-56) | 7.108e-55 | 1.205e-36 | 4.499e-19 | 1.566e-2 |
| 13 | 80 | 1024 | 4.483e-59 | (> 4.483e-57) | (> 4.483e-57) | 3.135e-55 | 5.120e-37 | 1.706e-19 | 2.439e-3 |
| 13 | 100 | 1024 | 3.721e-59 | (> 3.721e-57) | (> 3.721e-57) | 2.602e-55 | 4.249e-37 | 1.418e-19 | 2.127e-3 |
| 13 | 160 | 1024 | 3.123e-59 | (> 3.123e-57) | (> 3.123e-57) | 2.185e-55 | 3.580e-37 | 1.207e-19 | 1.926e-3 |
| 13 | 240 | 1024 | 2.819e-59 | (> 2.819e-57) | (> 2.819e-57) | 1.972e-55 | 3.242e-37 | 1.104e-19 | 1.831e-3 |
| 13 | 320 | 1024 | 2.645e-59 | (> 2.645e-57) | (> 2.645e-57) | 1.851e-55 | 3.050e-37 | 1.045e-19 | 1.778e-3 |
| 13 | 480 | 1024 | 2.543e-59 | (> 2.543e-57) | (> 2.543e-57) | 1.780e-55 | 2.938e-37 | 1.011e-19 | 1.746e-3 |
| 13 | 640 | 1024 | 2.523e-59 | (> 2.523e-57) | (> 2.523e-57) | 1.766e-55 | 2.916e-37 | 1.004e-19 | 1.740e-3 |
| 30 | 80 | 2048 | 1.247e-114 | (> 1.247e-112) | (> 1.247e-112) | 1.459e-110 | 1.475e-89 | 1.011e-64 | 1.417e-22 |
| 30 | 120 | 2048 | 2.194e-135 | (> 2.194e-133) | (> 2.194e-133) | 2.241e-131 | 3.926e-111 | 1.563e-88 | 1.942e-58 |
| 30 | 160 | 2048 | 1.802e-146 | (> 1.802e-144) | (> 1.802e-144) | 1.773e-142 | 1.947e-122 | 2.284e-100 | 6.869e-72 |
| 30 | 200 | 2048 | 5.127e-150 | (> 5.127e-148) | (> 5.127e-148) | 5.008e-146 | 5.016e-126 | 4.665e-104 | 7.494e-76 |
| 30 | 240 | 2048 | 3.274e-150 | (> 3.274e-148) | (> 3.274e-148) | 3.197e-146 | 3.193e-126 | 2.948e-104 | 4.649e-76 |
| 30 | 320 | 2048 | 2.478e-150 | (> 2.478e-148) | (> 2.478e-148) | 2.420e-146 | 2.416e-126 | 2.229e-104 | 3.512e-76 |
| 30 | 400 | 4096 | 2.251e-150 | (> 2.251e-148) | (> 2.251e-148) | 2.199e-146 | 2.196e-126 | 2.027e-104 | 3.199e-76 |
| 30 | 480 | 4096 | 2.095e-150 | (> 2.095e-148) | (> 2.095e-148) | 2.046e-146 | 2.044e-126 | 1.889e-104 | 2.988e-76 |
| 67 | 100 | 2048 | 1.138e-172 | (> 1.138e-170) | (> 1.138e-170) | 2.101e-168 | 6.005e-145 | 8.408e-114 | 3.871e-52 |
| 67 | 120 | 2048 | 2.004e-192 | (> 2.004e-190) | (> 2.004e-190) | 3.203e-188 | 1.419e-165 | 7.547e-137 | 7.028e-89 |
| 67 | 150 | 4096 | 8.925e-219 | (> 8.925e-217) | (> 8.925e-217) | 1.251e-214 | 1.058e-192 | 5.855e-166 | 3.141e-125 |
| 67 | 160 | 4096 | 2.365e-226 | (> 2.365e-224) | (> 2.365e-224) | 3.222e-222 | 1.901e-200 | 4.066e-174 | 1.103e-134 |
| 67 | 200 | 4096 | 2.705e-254 | (> 2.705e-252) | (> 2.705e-252) | 3.400e-250 | 7.378e-229 | 1.197e-203 | 1.853e-167 |
| 67 | 280 | 4096 | 2.027e-296 | (> 2.027e-294) | (> 2.027e-294) | 2.371e-292 | 2.127e-271 | 3.817e-247 | 1.803e-213 |
| 67 | 360 | 8192 | 2.233e-324 | (> 2.233e-322) | (> 2.233e-322) | 2.543e-320 | 1.642e-299 | 1.323e-275 | 8.553e-243 |
| 67 | 440 | 8192 | 2.277e-341 | (> 2.277e-339) | (> 2.277e-339) | 2.566e-337 | 1.458e-316 | 8.621e-293 | 2.633e-260 |
| 67 | 540 | 8192 | 5.087e-350 | (> 5.087e-348) | (> 5.087e-348) | 5.712e-346 | 3.103e-325 | 1.647e-301 | 3.886e-269 |
| 100 | 100 | 2048 | 2.437e-191 | (> 2.437e-189) | (> 2.437e-189) | 6.235e-187 | 1.079e-161 | 1.380e-125 | 2.033e-33 |
| 100 | 150 | 4096 | 6.577e-248 | (> 6.577e-246) | (> 6.577e-246) | 1.141e-243 | 1.324e-220 | 5.426e-191 | 2.833e-142 |
| 100 | 200 | 4096 | 1.737e-294 | (> 1.737e-292) | (> 1.737e-292) | 2.553e-290 | 3.748e-268 | 6.593e-241 | 1.460e-199 |
| 100 | 250 | 4096 | 3.885e-334 | (> 3.885e-332) | (> 3.885e-332) | 5.236e-330 | 2.645e-308 | 3.148e-282 | 4.518e-244 |

Two regimes. Up to a cutoff-dependent N* the error falls roughly geometrically with N (cutoff 13:
2.3e-35, 4.4e-44, 7.2e-50, 7.1e-55 at N = 20, 30, 40, 60). Beyond N* it creeps down slowly
(cutoff 13: 2.60, 2.44, 2.19, 1.97, 1.85, 1.78, 1.77 x 1e-55 at N = 100, 120, 160, 240, 320, 480,
640; cutoff 30: 3.20, 2.42, 2.20, 2.05 x 1e-146 at N = 240, 320, 400, 480). N* is about 60 at
cutoff 13, about 200 at cutoff 30 and about 500 at cutoff 67, so N* grows roughly like 5 to 8
times the cutoff. I did not reach an N-independent value at any cutoff; the order of magnitude
is stable once N > N*.
At cutoff 67 the plateau is reached only near N = 540: the first-zero error is 2.1e-168 at
N = 100 (the setting of Groskin's 1.5e-168), 3.2e-188 at N = 120, 2.5e-320 at N = 360, 2.6e-337 at
N = 440, 5.7e-346 at N = 540 and 3.3e-346 at N = 560. So the finite-N numbers quoted in the
literature for cutoff 67 understate what the cutoff allows by about 178 orders of magnitude, and
the value 3.3e-346 lies on the straight line of 5.2: -253.4 at cutoff 50 plus 17 x 5.4 = -345.
At cutoff 100 the ladder stops at N = 250 (5.2e-330), far below N*; the same line would give
about 1e-523 for large N (an extrapolation, not a computation).

## 6. Pitfalls

1. **Misprints in CCM between eq. (4.11) and Proposition 4.3.** As printed, the three displays are
   not mutually consistent. (a) The correction term is printed as
   c(L) = int_0^L (1 - e^(-x/2))/(e^x - e^-x) dx, and the printed closed form is indeed that integral
   (0.37600852... at L = log 13). But eq. (4.11) requires int_0^L (1 - e^(-x/2)) rho(x) dx
   = int_0^L (e^(x/2) - 1)/(e^x - e^-x) dx = 0.65368828... (b) The printed closed form of
   "c(L) + w(L)" (2.13073289... at L = log 13) equals the *required* integral plus w(L), not the
   printed c(L) plus the printed w(L) (difference 0.27768). (c) The printed definition of gamma_L(n)
   adds c(L) + w(L) to an integrand that already contains e^(-x/2), which counts the correction
   twice. I re-derived the diagonal from eq. (4.4): W_R(n,n) = 2 [int_0^L (cos(w_n x) - e^(-x/2)) rho dx + w(L)] - 2 beta_L(n),
   which uses the printed closed form of "c(L) + w(L)" together with int (cos - 1) rho. This choice
   is confirmed by the quadrature check (5e-70) and by the reproduction of the published table.
   Numbers: `summary.json`, `checks.ccm_printed_constants`.
2. **The error depends on N.** "The error at cutoff 13" is 2.60e-55, 2.44e-55 or 1.77e-55 for
   N = 100, 120, 640. Comparing two implementations at different N gives a spurious factor. At
   fixed N = 120 the apparent slow-down of the convergence above cutoff 22 is purely an N effect.
3. **A prime (power) equal to the cutoff contributes nothing.** q(U_n,U_m)(L) = 0 for all n, m, so at
   cutoff exactly 13 the term k = 13 of eq. (4.3) vanishes: the matrix "with primes <= 13" at c = 13
   contains the prime powers 2, 3, 4, 5, 7, 8, 9, 11 only. A prime enters gradually as the cutoff
   moves past it (weight proportional to 1 - log k/L on the diagonal).
4. **Precision.** The lowest eigenvalue (3.5e-59 at cutoff 13) sits 59 orders below the largest
   (5.8), and the next ones are 3e-55 (odd) and 1e-51 (even). A certified result needs 512 bits at
   cutoff 13, N = 120 (384 fails). Precisions used: 1024 bits up to cutoff 24 at N = 120 (not
   enough at cutoff 24 with N = 240); 2048 bits up to cutoff 100 at N = 120; 4096 bits for the
   large-N runs from cutoff 36 to 100 (2048 failed at cutoffs 36 and 40 with N = 320); 8192 bits
   at cutoff 67 with N >= 360 (4096 failed; the lowest eigenvalue there is 3e-350 at N = 560). A
   failure of precision shows up as a failed
   certificate, not as a wrong number.
5. **Do not invert the matrix in ball arithmetic.** A ball-arithmetic inverse of the even block lost
   several times log2(condition number) bits and made the inverse iteration converge to a wrong
   vector (caught by the residual bound). The fix is an approximate (midpoint) LU solve followed by
   an a-posteriori rigorous residual and inertia certificate.
6. **Cancellation in the zero finder.** With the normalisation sum_j xi_j = 1 the coefficients xi_n
   are many orders of magnitude larger than 1 and alternate in sign, so g(w) is evaluated with heavy
   cancellation, and the starting values from the companion-type matrix must be computed with
   several hundred bits (768 bits sufficed for most runs; 1536 bits were needed at cutoff 50 with
   N = 400, at cutoff 67 with N >= 200 and at cutoff 100 with N >= 150; the code doubles this
   automatically).
7. **Quadrature.** None is needed. If one integrates CCM eq. (4.4) numerically, the integrand has a
   removable singularity at 0 and oscillates up to frequency 2 pi N/L; it must be written in a
   cancellation-free form near 0. Converting a high-precision decimal string to mpmath outside the
   high-precision context silently truncates it to 15 digits (this produced a fake 2e-16
   "discrepancy" during development).
8. **Published errata.** Four entries of Connes's letter are off by a factor 10 (section 4.2).
9. **N < 50.** The form has only N positive approximating zeros, so runs with N = 20, 30, 40 have
   fewer than 50 rows.
10. **No negative eigenvalues.** Groskin reports spurious negative eigenvalues when the
    archimedean integral is truncated too early. With closed forms none appears: all eigenvalues of
    both blocks are certified positive for every cutoff from 2 to 100 at N = 120, and in the
    fast-method runs every eigenvalue other than the lowest is proved to exceed 100 times the lowest.

## 7. Not verified

- Equation numbers come from counting displays in the TeX source, not from the PDF.
- The closed forms were derived by me from CCM eq. (4.4) and Proposition 4.2 and are checked only
  numerically (quadrature to 5e-70 on 20 entries, zero side of the explicit formula to 2e-7, and the
  reproduction of 150 + 46 published numbers). CCM's 2F1/Lerch expressions were not evaluated.
- Rigor is relative to Arb / python-flint (digamma, trigamma, eigen-solver enclosures,
  `zeta_zeros`) and to my formulas. "Certified" means certified given those.
- The even-simple hypothesis is certified only for the finite matrices that were run, not for the
  operator on the full Hilbert space and not for other lambda.
- The limit N -> infinity was not reached at any cutoff (section 5.3); the values in 5.2 are
  finite-N values with N about 8 x cutoff (still changing by a factor 1.7 between N = 540 and 560
  at cutoff 67).
- Groskin's code was not downloaded or run. The explanation of the factor 1.3 to 1.5 between his
  numbers and mine (his T truncation) is an inference from his own T = 400 / T = 800 table. The
  factor 3.4 at cutoff 14 is unexplained.
- The factor 10 in four entries of Connes's letter is interpreted as a misprint; not confirmed.
- Zeros beyond the 50th were computed (all N of them are certified) but not compared with zeta zeros.
- CCM's probability statement (1e-1235), the prolate-function comparison (CCM section 7) and the
  lambda = 3 figure were not reproduced.
- The fresh full run was made with the run functions in their final form, but the reporting part of
  the script (tables, extra checks, the cutoff-100 ladder) was added while it was running; the
  final `summary.json` was produced by re-running the final script on the cached runs
  (`results/exp3/runs/`). `--fresh` recomputes everything.

## 8. Notes for a negative control

Design notes only. Nothing here was implemented or computed.

### 8.1 Which ingredients depend on the Euler product

| ingredient | depends on | Euler product? |
|---|---|---|
| Hilbert space, basis V_n, truncation E_N, parity, the shape tau_ij = (b_i - b_j)/(i - j) | nothing arithmetic: it is the shape of any real distribution D on [0, L] (CvS Proposition `freedom`; CCM Lemma 5.1) | no |
| Theorem 5.10: self-adjoint operator, xihat has only real zeros | only on tau having that shape and an even-simple smallest eigenvalue (CCM Lemma 5.4; CvS Theorem `main`) | no |
| pole term W_{0,2} (rank two) | the simple pole of zeta at s = 1 (and its mirror at 0) | no |
| archimedean term W_R (digamma at 1/4 + i t/2, constant log 4 pi + gamma) | the gamma factor pi^(-s/2) Gamma(s/2) and conductor 1 | no |
| prime term: weights Lambda(k) k^(-1/2) at log k, k <= c | the Dirichlet coefficients of -zeta'/zeta | **yes: this is the only place.** The Euler product is exactly the statement that these coefficients vanish unless k is a prime power (and equal log p >= 0 there) |
| "only k <= cutoff matter" | support of the test functions in [1/c, c] | no |

In the code the Euler product enters in one place: `prime_powers(cutoff)` and the loop that builds
`psin` and `pdiag` in `weil_tables`.

### 8.2 The same form for an L-function without Euler product

Input: gamma factor (parity a = 0 or 1, i.e. Gamma((s + a)/2)), conductor q, real Dirichlet
coefficients a(n) with a(1) = 1, a self-dual functional equation, and whether there is a pole.

1. **Coefficients of the logarithmic derivative.** Define c_L(n) by -L'/L(s) = sum c_L(n) n^(-s),
   i.e. recursively c_L(1) = 0 and a(n) log n = sum over d | n of c_L(d) a(n/d). For zeta,
   c_L = Lambda. Without Euler product c_L(n) is in general non-zero for every n. Only n <= cutoff
   are needed, so the cutoff has the same meaning.
2. **Prime term** becomes sum over 1 < k <= c of c_L(k) k^(-1/2) q(U_n,U_m)(log k) (replace the
   list of (k, Lambda(k)) by (k, c_L(k)) for all integers k).
3. **Archimedean term.** With G(x) = F(e^x), the Fourier-side term (1/2 pi) int Fhat(t) [log(q/pi) + Re psi((1/2 + a)/2 + i t/2)] dt
   gives, by Gauss's integral for psi,
   W_R^(q,a)(F) = (gamma + log(pi/q)) G(0) + int_0^inf [(G(x) + G(-x)) e^((1/2 - a) x) - 2 G(0) e^(-x)]/(e^x - e^-x) dx.
   For q = 1, a = 0 this equals CCM's W_R (the difference of the two subtractions integrates to
   2 log 2 G(0)). In the closed forms this means: digamma and trigamma at (1 + 2a)/4 + i pi n/L
   instead of 1/4 + i pi n/L, exponents c_k = 2k + 1/2 + a, and a different boundary constant in
   place of cw(L) (it has to be re-derived; the conductor adds log(q) omega(0)/2 to tau, i.e.
   + log q on the diagonal and nothing off the diagonal; check by quadrature as in section 3). **This formula is my own derivation and is untested.**
   Groskin describes the same change (psi(3/4 + i tau/2), weights multiplied by chi(n)) for the odd
   character mod 3.
4. **Pole term**: dropped if L is entire.
5. Everything downstream (parity blocks, ground state, zeros of xihat) is unchanged. The matrix
   keeps the shape of CCM Lemma 5.1 because it is again the matrix of a real even distribution.

The explicit formula that justifies the form holds for such an L without any Euler product
(contour integration of L'/L against the entire function Fhat, plus the functional equation). On
the zero side one gets tau[n,m] = sum over **all** non-trivial zeros rho = 1/2 + i g of
conj(Vhat_n(conj g)) Vhat_m(g), including zeros off the line (complex g, in quadruples g, -g,
conj g, -conj g). For a vector xi a zero on the line contributes |xihat(g)|^2 >= 0; an off-line
pair g, conj g contributes 2 Re(xihat(g) conj(xihat(conj g))), which has no sign. So positivity
of the form is what can fail (Weil's criterion), not the definition of the form.

**Davenport-Heilbronn function (from memory; verify before use).** f(s) = 5^(-s) [zeta(s,1/5) + t zeta(s,2/5) - t zeta(s,3/5) - zeta(s,4/5)]
with t = (sqrt(10 - 2 sqrt 5) - 2)/(sqrt 5 - 1) = 0.28408...; coefficients periodic mod 5:
(1, t, -t, -1, 0). It is a real linear combination of L(s, chi) and L(s, conj chi) for the complex
character mod 5, entire, and satisfies the functional equation of an odd character of conductor 5
with root number 1: (5/pi)^(s/2) Gamma((s+1)/2) f(s) is invariant under s -> 1 - s. So a = 1,
q = 5, no pole term. It has infinitely many zeros on the critical line and also zeros off it (the
first reported at about 0.8085 + 85.699 i, and zeros with real part > 1). Example of the missing
Euler product from the recursion: c(2) = t log 2, c(3) = -t log 3, and c(6) = (1 + t^2) log 6, which
is non-zero although 6 is not a prime power. Because f has zeros with real part > 1, the series
sum c(n) n^(-s) cannot converge absolutely on all of Re s > 1, so c(n) is not O(n^eps) for every
eps > 0, unlike Lambda(n) <= log n.

Suggested design:

- Run the same code path on three inputs that differ only in the coefficient list and the
  archimedean parameters: zeta (done here), a real odd primitive character as a positive control
  with the same gamma-factor type (conductor 3 or 4; Groskin reports 16 to 28 digits for the first
  zero of the mod-3 character at cutoffs 13 to 37, non-monotonic, and negative eigenvalues at
  cutoffs 23 and 29 that he attributes to his T truncation - unrefereed and unresolved, so the
  closed-form version should be run first), and Davenport-Heilbronn.
- Record for each cutoff and N: sign and size of the lowest eigenvalue, the gap to the second
  eigenvalue and to the lowest odd one, whether the ground state is even-simple, and the distance
  from the zeros of xihat to the true zeros (on-line and off-line separately).
- Scan N as well as the cutoff (section 5.3): a failure to converge at fixed N is not evidence.
- Validate each new matrix by the zero-side sum (section 3), using a list of true zeros that
  includes the off-line ones.

### 8.3 What the papers say forces the approximating zeros onto the critical line

- CCM Theorem 5.10 / Theorem 1.1: **if** the smallest eigenvalue of QW_lambda^N is simple and its
  eigenvector is even, **then** all zeros of xihat are real. The proof (Lemma 5.4) uses only that
  T = tau - eps_N is positive semi-definite with one-dimensional even kernel and that tau has the
  shape of Lemma 5.1; the zeros are the eigenvalues of a matrix that is self-adjoint for the inner
  product defined by T.
- CvS main theorem (stated in the introduction; precise form under the label `main`): the same
  for any real distribution D on [0, L] whose quadratic form is
  lower-bounded with a simple, isolated lowest eigenvalue and an even eigenfunction; "all the zeros
  of the entire function xihat lie on the real line". CvS Proposition `freedom`: the matrices
  obtained from distributions are *all* matrices of the shape (b_i - b_j)/(i - j) with a_{-i} = a_i,
  b_{-i} = -b_i. No arithmetic input is used.
- Consequently the fact that the approximating zeros lie on the line is **not** evidence about the
  zeros of the underlying function. It will hold for the Davenport-Heilbronn form as well whenever
  its lowest eigenvalue is simple with even eigenvector, although that function has zeros off the
  line. What is specific to zeta in the papers is (i) the even-simple property for QW_lambda itself,
  which CCM state as unproved (section 8, first missing step; supported by an analogy with the
  prolate operator), and (ii) the convergence of the zeros of xihat to the zeros of zeta as
  lambda -> infinity, also unproved (second missing step; the proposed route compares the ground
  state with a function k_lambda built from prolate spheroidal functions by the summation map
  E, whose Fourier transform converges to Riemann's Xi). Connes's survey describes the intended
  conclusion through Hurwitz's theorem: a locally uniform limit of entire functions with only
  real zeros has only real zeros.
- For a function with off-line zeros at least one of (i), (ii) must fail. The control therefore
  has a clear reading: either the lowest eigenvalue stops being a tiny positive number (it can
  become negative once the test functions resolve an off-line zero, since the form is then not
  positive), or the ground state stops being even-simple, or the real zeros of xihat fail to
  converge to the true zeros. Which of these happens, and from which cutoff, is the thing to
  measure. If instead the Davenport-Heilbronn form at small cutoffs behaves like the zeta form
  (tiny positive eigenvalue, real zeros close to its on-line zeros), then the small-cutoff
  accuracy seen here would not by itself discriminate between functions that satisfy RH and
  functions that do not.

## 9. Reproducing

    cd <repo>
    PYTHONPATH=src .venv/bin/python experiments/exp3_ccm.py --quick --fresh   # checks + acceptance, about 2 minutes
    PYTHONPATH=src .venv/bin/python experiments/exp3_ccm.py                   # everything; cached runs are reused
    PYTHONPATH=src .venv/bin/python experiments/exp3_ccm.py --fresh           # recompute all runs (8 workers)

Run time (Apple M2 Ultra, 8 worker processes): the fresh full run of 105 runs took 3035 s of
wall time (`run.log`); it was dominated by three runs at cutoff 67 with N = 440, 540, 560 at 8192
bits (2346 s, 2779 s, 3019 s each on one core). Three cheap runs (cutoff 13, N = 20, 30, 40) failed
in that run because of a bug in the reporting code for N < 50 (visible in `run.log`); they and
five runs added afterwards (cutoff 100 with N = 100, 150, 200, 250; cutoff 67 with N = 150) were
computed in a second invocation of 416 s (`run_extra.log`). Sum over all 110 runs: 15532 s of
single-core time. The acceptance part alone (`--quick --fresh`: all checks, the precision ladder
and the five runs at cutoffs 12, 13, 14) took 88 s (console output of that invocation; not stored
in a file); one N = 120 run at 1024 bits takes about 20 s with the full eigen-decomposition and 4 s
with the fast method (`seconds` in `summary.json`).

Files: `summary.json` (all runs: precision, matrix sizes, series settings, lowest eigenvalues,
50 approximate zeros with true values, errors and certified radii; checks; acceptance),
`errors_by_cutoff.csv`, `errors_by_cutoff_largeN.csv`, `n_convergence.csv`,
`comparison_published.csv`, `tables.md`, `runs/` (one JSON per run, the cache), `run.log`,
`run_extra.log` and `run_final.log` (console output of the fresh run, of the second invocation and
of the final regeneration from the cache).
