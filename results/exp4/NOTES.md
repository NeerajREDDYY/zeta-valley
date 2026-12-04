# Experiment 4: negative control for the CCM construction

Script: `experiments/exp4_negative_control.py`. Code: `src/zv/ccm_general.py` (new), which reuses
the assembly routines of `src/zv/ccm.py` (unchanged). Every number below comes from
`summary.json` / `tables.md` written by that script, unless it is explicitly marked as arithmetic
done by hand on those numbers. Tables in this file are copied by a throw-away script from
`tables.md` (column selection only). No figures.

Question. Is the extreme small-cutoff accuracy of the CCM construction specific to functions
with an Euler product and all zeros on the line, or does the same machine give "tiny positive
eigenvalue + real zeros close to the zeros on the line" for any function with a functional
equation?

## 0. Result in brief

1. **The small-cutoff accuracy does not discriminate.** The Davenport-Heilbronn function (a
   functional equation, no Euler product, 21 quadruples of zeros off the line below height 790, the
   first at 0.8085 + 85.699 i) was run through the same code path as zeta. At every cutoff tested
   up to 30.5 it gives a certified positive, simple, even lowest eigenvalue and certified real
   zeros that match its zeros on the line at the same rate as a genuine L-function of the same
   conductor. Cutoff 30, N = 240: lowest eigenvalue 8.85e-29 and first zero to 1.8e-27; for the
   real character mod 5 at the same cutoff: 1.04e-30 and 2.4e-28. For zeta, three characters and
   Davenport-Heilbronn alike, the small eigenvalue has about 5 digits per unit of
   cutoff/conductor and zeros are resolved (to 1e-3) up to a height of about 10.5 x
   cutoff/conductor (section 5.5).
2. **What discriminates is positivity at larger cutoff.** From a cutoff between 30.5 and 30.75 the
   Davenport-Heilbronn matrix has a negative eigenvalue (certified, N = 120 and 240). At that
   cutoff the test functions resolve zeros only up to height 62; the first off-line zero is at
   85.7. The negative eigenvalue is -4.6e-30 at cutoff 30.75, -1.9e-18 at 34, -2.6e-2 at 40,
   -0.95 at 60, -3.4 at 200 (N = 240). The three characters stay positive with an even simple
   ground state and certified real zeros at every cutoff tested (up to 100 for mod 3 and mod 4,
   up to 150 for mod 5).
3. **All three outcomes of exp3 section 8.3 occur, in this order.** (i) The lowest eigenvalue is
   negative from a cutoff in (30.5, 30.75]. (ii) The ground state is odd at cutoff 31.5 and then
   intermittently (33, 36, 44, 50, 55 at N = 240): the lowest even and the lowest odd eigenvalue
   are both negative and their order changes with the cutoff. (iii) While the negative eigenvalue
   is tiny (cutoffs 30.75 to 36) the zeros of the lowest even eigenvector still sit on the true
   on-line zeros, but the error now grows with the cutoff (first zero: 9.3e-29 at 30.75, 1.8e-18
   at 34, 1.4e-11 at 36); at cutoff 40 the first zero is off by 1.1e-2 and from there on no zero is
   matched to 1e-3, although the ground state is again certified even and simple with certified
   real zeros at most of these cutoffs.
4. **The accuracy survives in another eigenvector, and it then finds the off-line zeros.** When
   the matrix is indefinite, the eigenvector of the smallest positive even eigenvalue behaves
   as the ground state does for zeta. Cutoff 200, N = 240: 5 negative even and 5 negative odd
   eigenvalues (certified), smallest positive even eigenvalue 3.4e-189 (certified simple and
   isolated); the Fourier transform of its eigenvector has first zero within 8.0e-188 of the first
   on-line zero and 5 certified pairs of non-real zeros that agree with the first five off-line
   zeros of Davenport-Heilbronn to 1.1e-137, 9.9e-120, 2.5e-88, 2.9e-83 and 1.9e-46. So the
   finite matrix encodes the zeros of the input function to high accuracy whether or not they are
   on the line; what is tied to positivity is the CCM prescription "take the minimum" and the
   theorem that the zeros of xihat are real.
5. **Damaged zeta.** The accuracy is destroyed in proportion to the damage. All prime weights
   times 1.01 at cutoff 13: lowest eigenvalue -3.0e-2, first zero off by 8.4e-3 (undamaged:
   2.8e-59 and 2.0e-55). Times 1 + 1e-10: -2.6e-10 and 1.4e-10. One prime removed or replaced by a
   neighbouring composite: lowest eigenvalue between -0.26 and -1.4, zeros off by 1e-3 to 0.6.
   One caveat is described in section 5.4: when the damage only touches the largest prime below
   the cutoff, a zeta-quality vector is still present in the spectrum (it is the ground state of
   a smaller cutoff), but it is no longer the ground state.

## 1. What was built

- `src/zv/ccm_general.py` (new): the CCM matrix for a general input (parity, conductor, pole,
  coefficients of -L'/L), ground-state and eigenvalue certificates that also work when the lowest
  eigenvalue is negative or odd, certified complex zeros of xihat, and the tools for the true
  zeros of a function with periodic coefficients (Hurwitz zeta in Arb).
- `experiments/exp4_negative_control.py` (new): true zeros, checks, runs (cached, at most 8
  worker processes), tables.
- `src/zv/ccm.py` was not modified. The general module calls its assembly routines
  (`weil_matrix`, `parity_blocks`, `ccm_zeros`) with tables it fills itself, so all inputs go
  through one code path, zeta included.

No third-party code was downloaded or run. The only external material used is the TeX source of
the papers already in `papers/` (read as data); one table of Groskin is quoted in section 5.2.

## 2. The generalised matrix

Notation as in `results/exp3/NOTES.md` section 2: cutoff c, L = log c, basis V_n (|n| <= N) of
L^2([-L/2, L/2]), w_n = 2 pi n / L, G(x) = F(e^x).

### 2.1 Input and form

Input: parity a in {0, 1}, conductor q, pole in {0, 1}, and the coefficients c_L(k) of
-L'/L(s) = sum_k c_L(k) k^(-s), for a function with real coefficients whose completed function
(q/pi)^(s/2) Gamma((s + a)/2) L(s) is invariant under s -> 1 - s. The explicit formula (no Euler
product is needed for it) gives the matrix

    tau = pole * W_{0,2} - W_R^(q,a) - sum over 1 < k <= c of c_L(k) k^(-1/2) q(U_n, U_m)(log k)

where W_{0,2} and q(U_n, U_m)(.) are exactly the exp3 objects. For zeta, c_L = von Mangoldt,
a = 0, q = 1, pole = 1. For a real character, c_L(k) = chi(k) Lambda(k). Without Euler product,
c_L(k) is computed from the Dirichlet coefficients by a(n) log n = sum over d | n of c_L(d) a(n/d)
and is in general non-zero at every k, so the "prime" sum runs over all integers up to the cutoff.

### 2.2 Archimedean term for general (q, a)

Definition on the Fourier side (from the logarithmic derivative of the gamma factor on the
critical line):

    -W_R^(q,a)(F) = (1/2 pi) int Ghat(t) [ log(q/pi) + Re psi(s2 + i t/2) ] dt,   s2 = (1 + 2a)/4.

Gauss's integral psi(z) = int_0^inf [e^(-u)/u - e^(-z u)/(1 - e^(-u))] du, the identity
(1/2 pi) int Ghat(t) cos(t u/2) dt = (G(u/2) + G(-u/2))/2, the substitution u = 2x and
int_0^inf [2 e^(-x)/(e^x - e^(-x)) - e^(-2x)/x] dx = gamma_E give

    W_R^(q,a)(F) = (gamma_E + log(pi/q)) G(0)
                   + int_0^inf [ (G(x) + G(-x)) e^((1/2 - a) x) - 2 G(0) e^(-x) ] / (e^x - e^(-x)) dx.

For G = the correlation of V_m with V_n, expanding 1/(e^x - e^(-x)) = sum_k e^(-(2k+1)x) and
integrating term by term over [0, L] (the functions vanish beyond L) gives, with
c_k = 2k + 1/2 + a and e_k = e^(-c_k L):

    W_R(n, m) = (alpha(m) - alpha(n)) / (n - m)                                   (n != m)
    alpha(n)  = (1/pi) [ (1/2) Im psi(s2 + i pi n/L) - sum_k e_k w_n / (c_k^2 + w_n^2) ]
    W_R(n, n) = log(pi/q) - Re psi(s2 + i pi n/L) - 2 sum_k e_k c_k / (c_k^2 + w_n^2) - 2 beta(n)
    beta(n)   = (1/L) [ (1/4) Re psi'(s2 + i pi n/L)
                        - sum_k e_k ( (c_k^2 - w_n^2)/(c_k^2 + w_n^2)^2 + L c_k/(c_k^2 + w_n^2) ) ]

The series are truncated with the tail bound (4 + 2L) e^(-(2K + 1/2 + a) L)/(1 - e^(-2L)) added to
the ball radius. For (q, a) = (1, 0) these formulas reduce to the exp3 ones. Compared with zeta:
the digamma argument moves from 1/4 to (1 + 2a)/4, the exponents from 2k + 1/2 to 2k + 1/2 + a,
and the conductor adds log q to every diagonal entry of tau and nothing off the diagonal. This
derivation was marked "untested" in exp3 section 8.2; it is now tested three ways (section 4).

### 2.3 Zero side

tau[n, m] = sum over all zeros rho = 1/2 + i g of Vhat_n(g) Vhat_m(g), with
Vhat_n(s) = 2 L^(-1/2) sin(s L/2)/(s - w_n); g is real for a zero on the line and complex
(quadruple g, -g, conj g, -conj g) for a zero off it. For a real vector xi of one parity,
tau(xi, xi) = sum over zeros on the line of xihat(g)^2 (each >= 0) plus, for every off-line
quadruple, 4 Re(xihat(g)^2) = 4 (Re xihat(g))^2 - 4 (Im xihat(g))^2. So each off-line quadruple
contributes a term of signature (1, 1) to each parity block: it can produce at most one negative
direction per block, and it does so once the test functions can make Im xihat(g) large while
keeping xihat small at the other zeros. This is the reading used in section 5.3. It is an
argument, not something computed here.

### 2.4 Downstream

Parity blocks, ground state and zeros of xihat use the exp3 routines. Additions needed for the
control:

- `ground_state_general`: approximate spectra of both blocks, Rayleigh-quotient polish, rigorous
  residual, and positive-definiteness certificates (LDL^T in ball arithmetic) of the shifted
  matrices, so that "the lowest eigenvalue of the whole matrix is simple and belongs to the even
  block" is certified also when that eigenvalue is negative or not tiny. If the lowest eigenvalue
  belongs to the odd block this is reported, and the lowest even eigenvector is used
  (approximate, flagged) for the zeros.
- `smallest_positive_even`: when the matrix has negative eigenvalues, the eigenvector of the
  smallest positive eigenvalue of the even block. Inertia counts (number of negative pivots of
  LDL^T in ball arithmetic) at 0, at half that eigenvalue and at the midpoint to the next one
  certify the number of negative even eigenvalues and that the chosen eigenvalue is simple and
  isolated; the eigenvector enclosure follows from the residual and the gap.
- `certified_complex_zeros`: zeros of xihat when they need not be real. With w = z^2 the function
  g(w) = 1 + sum_n c_n/(w - p_n) has exactly N zeros; each is enclosed by an interval Newton step
  on a complex disc, discs are checked to be pairwise disjoint, and a disc that meets the real
  axis is replaced by a certified real zero.

## 3. Inputs

| name | function | a | q | pole | weights c_L(k) |
|---|---|---|---|---|---|
| zeta | Riemann zeta | 0 | 1 | yes | Lambda(k) |
| chi3 | L(s, chi), chi the real primitive character mod 3 (values 1, -1, 0) | 1 | 3 | no | chi(k) Lambda(k) |
| chi4 | same mod 4 (values 1, 0, -1, 0) | 1 | 4 | no | chi(k) Lambda(k) |
| chi5 | same mod 5 (values 1, -1, -1, 1, 0), an even character | 0 | 5 | no | chi(k) Lambda(k) |
| dh | Davenport-Heilbronn function | 1 | 5 | no | recursion, all integers k |
| zeta_dropP | zeta with all powers of the prime P removed | 0 | 1 | yes | Lambda(k), k not a power of P |
| zeta_scaleA_B | zeta with every prime weight multiplied by A/B | 0 | 1 | yes | (A/B) Lambda(k) |
| zeta_PtoM | zeta with the prime P replaced by the integer M (weight log M at the powers of M) | 0 | 1 | yes | as described |

**Choice of the positive control.** The primary one is the character mod 3: it has the odd
gamma factor (same archimedean term type as Davenport-Heilbronn), the smallest conductor, and it
is the one Groskin ran, so his unrefereed table and his question about negative eigenvalues at
cutoffs 23 and 29 can be checked (section 5.2). Two more were added because they cost little:
mod 4 (second odd character), and mod 5, which is even but has the same conductor as
Davenport-Heilbronn. The mod-5 character and Davenport-Heilbronn at the same cutoff use the same
L and the same list of integers, so that pair is the closest like-for-like comparison of "Euler
product" against "no Euler product".

### 3.1 Davenport-Heilbronn function: definition and verification

f(s) = 5^(-s) [ zeta(s, 1/5) + kappa zeta(s, 2/5) - kappa zeta(s, 3/5) - zeta(s, 4/5) ], i.e. the
Dirichlet series with coefficients of period 5: (1, kappa, -kappa, -1, 0), and
kappa = (sqrt(10 - 2 sqrt 5) - 2)/(sqrt 5 - 1). The definition was written down from memory;
every property used is then verified in Arb by `check_dh_function` (stage `checks`):

| property | how | result |
|---|---|---|
| value of kappa | closed form | 0.2840790438404122960282918323931261690911 |
| kappa is forced by the functional equation | solve Lambda(s) = Lambda(1 - s) for kappa (the equation is linear in kappa) at three points s, compare with the closed form | differences <= 1.1e-74 |
| functional equation: (5/pi)^(s/2) Gamma((s+1)/2) f(s) is invariant under s -> 1 - s | five points, including 0.81 + 85.7 i and 0.5 + 300 i | relative difference <= 2.2e-72 |
| Hurwitz form equals the Dirichlet series | partial sums at s = 20 + 3i (3000 terms) and 12 - 5i (20000 terms) | 1.9e-70 and 1.6e-52, below the tail bounds 4.5e-68 and 4.4e-49 |
| no Euler product | c(6) from the recursion equals (1 + kappa^2) log 6; for chi3 the same recursion gives c(6) = 0 | difference <= 2.5e-76 |
| the recursion gives -f'/f | sum of c(n) n^(-s), n <= 400, at s = 9 + 2i against a difference quotient of f | 6.3e-24 (truncation of the series is of this order) |

So this is a function with the functional equation of an odd character of conductor 5 and root
number 1 (a = 1, q = 5, entire), and its -f'/f has non-zero coefficients at integers that are
not prime powers. First coefficients c(2), c(3), ...: 0.19691, -0.31209, -1.44223, 0, 1.93636,
0.55279, 0.01589, -2.28588, 0, 2.39790, -0.76288, -0.72865, -2.85203. The largest |c(n)|/log n for
n <= 400 is 1.377 (at n = 252). All c(n) for n <= 60 are in `dh_coefficients.csv`.

### 3.2 True zeros

For chi3, chi4, chi5 and dh (stage `zeros`, `zeros/*.json`): the strip 0 < Im s <= 790.3 is cut
into windows of height 10. In each window

1. zeros on the line are found as sign changes of the real function Z(t) = e^(i theta(t)) L(1/2 + i t)
   on a grid of step 0.02 (0.002 if the count does not match), refined by bisection;
2. the total number of zeros of the completed function in the rectangle -1.2 <= Re s <= 2.2 is
   computed by the argument principle (numerically, adaptive step);
3. if the two numbers differ, zeros off the line are searched by Newton iteration from a grid of
   starting points in 1/2 < Re s <= 2 until (on-line) + 2 x (off-line pairs) equals the total.

No zero of these functions lies outside that rectangle: the coefficients are bounded by 1, so
|L(s) - 1| <= zeta(sigma) - 1, which is <= 0.9975 at sigma = 1.73 (computed), and the functional
equation mirrors the zero-free half-plane.

| function | located up to height | on the line | off-line pairs | all 80 windows consistent with the argument principle |
|---|---|---|---|---|
| chi3 | 790.3 | 621 | 0 | yes |
| chi4 | 790.3 | 657 | 0 | yes |
| chi5 | 790.3 | 685 | 0 | yes |
| dh | 790.3 | 643 | 21 | yes |

The first 60 zeros on the line of each character and the first 110 of Davenport-Heilbronn (up to
height 185) were refined to 2048 bits, each with a certified sign change of Z in ball arithmetic.
The 8 off-line zeros below height 400 were refined to 1024 bits by Newton iteration (not
certified; |f(rho)| <= 9.0e-318 at the returned points). Zeta zeros come from Arb
(`acb.zeta_zeros`) as in exp3.

Davenport-Heilbronn zeros off the line below height 790.3, rho with Re rho > 1/2 (each stands
for the quadruple rho, conj rho, 1 - rho, 1 - conj rho):

| Re s | Im s |
| --- | --- |
| 0.8085171825 | 85.6993484854 |
| 0.6508300806 | 114.1633427308 |
| 0.5743560505 | 166.4793059132 |
| 0.7242576946 | 176.7024612429 |
| 0.8695305796 | 240.4046723514 |
| 0.8195495921 | 320.8764896688 |
| 0.7682231236 | 331.0502594079 |
| 0.6285081083 | 366.6409075762 |
| 0.8158736778 | 411.7967375490 |
| 0.7088822243 | 440.4845107397 |
| 0.5159183144 | 520.9438010351 |
| 0.8469538031 | 531.2797268965 |
| 0.7295334000 | 548.9067937778 |
| 0.7865590820 | 566.5097129115 |
| 0.5828556698 | 595.0233780278 |
| 0.6282519827 | 611.7750976388 |
| 0.6107646088 | 646.9868231962 |
| 0.7605971626 | 657.1083708212 |
| 0.7887031379 | 692.8924905623 |
| 0.7773600578 | 737.7669967546 |
| 0.8530014501 | 783.6530069799 |

All 21 have real part between 0.51 and 0.87. **No zero with real part > 1 exists below height
790.3** (it would have been counted in step 2). Such zeros are known to exist for this function
(from memory, not checked), but none is in the range that the cutoffs used here can reach, and none is needed for the
coefficients: the recursion for c(n) is exact, and the form only uses c(n) for n <= cutoff. The
first four off-line zeros agree with the values I remembered from the literature (0.8085 + 85.699 i,
0.6508 + 114.163 i, 0.5744 + 166.479 i, 0.7243 + 176.702 i); I did not look the literature up, so
that agreement is not a check.

## 4. Checks

All computed by `--stage checks`, stored in `checks.json` and `summary.json`.

| check | what is compared | result |
|---|---|---|
| regression of the matrix | general code with zeta input against `zv.ccm.weil_matrix`, cutoffs 13, 30 (N = 40) and 27/2 (N = 25), 600 bits | all entries overlap; max difference <= 4.2e-173 |
| regression of the pipeline | general pipeline, zeta, cutoff 13, N = 120 against the exp3 run | lowest eigenvalue 3.48398819933128e-59 in both; the 50 zero errors agree to all 12 printed digits |
| archimedean term, formula | x-space formula of section 2.2 against the Fourier-side digamma definition, Gaussian test functions, 10 combinations of (q, a) and width | max difference 3.5e-46 (30-digit arithmetic) |
| archimedean term, closed forms | closed forms against tanh-sinh quadrature of the x-space integral, 40 entries (chi3, chi4, chi5, dh; several cutoffs; diagonal and off-diagonal) | max difference 4.3e-70 |
| zero side, zeta | matrix entries against the sum over 2000 zeros (height 2515) plus mean-density tail; cutoffs 13, 27/2, 40; N = 8 | max difference 5.4e-7 |
| zero side, chi3 / chi4 / chi5 | same with 621 / 657 / 685 zeros up to height 790.3 | 7.1e-6 / 6.9e-6 / 6.8e-6 |
| zero side, dh | same with 643 zeros on the line and the 21 off-line quadruples | 5.3e-6 |
| zero side, dh, sensitivity | same sum with the off-line zeros left out; with the off-line zeros moved onto the line | 1.8e-3; 2.1e-4 |

The zero-side check validates each assembled matrix as a whole (signs, normalisations, the
conductor term, the coefficients c_L, the off-line zeros). It is limited to about 1e-5 by the
truncation of the zero sum (the tail estimate itself is about 2e-3), so it checks correctness, not
precision. For Davenport-Heilbronn it includes cutoff 40, where the matrix is already indefinite,
and the last row shows that it does distinguish the true off-line zeros from a list without them
or with them on the line.

## 5. Results

Conventions. "Lowest eigenvalue" is a certified enclosure of the lowest eigenvalue of the whole
matrix, and "even, simple" means certified. "d k" is the distance from the k-th true zero on the
critical line to the nearest zero of xihat (with a certified radius below 1e-6 of the value
whenever the zeros themselves are certified). "Resolved"
is the number of consecutive true zeros on the line, from the lowest, that have a zero of xihat
within 1e-3, and the height of the last one. Each run starts at a precision chosen from the
cutoff and doubles it until all certificates succeed (256 to 4096 bits were used). 213 runs,
none failed.

### 5.1 Regression: zeta through the general code

| input | cutoff | ground state | lowest eigenvalue | 2nd even | lowest odd | zeros real | d 1 | d 10 | d 40 | resolved zeros (height) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| zeta | 13 | even, simple | 2.819e-59 | 1.117e-51 | 2.478e-55 | certified | 1.97e-55 | 3.24e-37 | 1.71e-7 | 47 (138) |
| zeta | 20 | even, simple | 1.342e-96 | 3.950e-88 | 2.966e-92 | certified | 1.15e-92 | 2.45e-73 | 1.33e-36 | >= 50 (143) |
| zeta | 30 | even, simple | 3.274e-150 | 4.731e-141 | 1.715e-145 | certified | 3.20e-146 | 3.19e-126 | 1.43e-85 | >= 50 (143) |

Cutoff 13, N = 120 (not in this N = 240 table; see `tables.md` section A) reproduces exp3 exactly:
lowest eigenvalue 3.484e-59, first zero error 2.436e-55.

### 5.2 Positive controls: three real characters

| input | cutoff | ground state | lowest eigenvalue | 2nd even | lowest odd | zeros real | d 1 | d 10 | d 40 | resolved zeros (height) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| chi3 | 3 | even, simple | 9.668e-3 | 1.183e0 | 2.595e-1 | certified | 4.43e-1 | 1.56e0 | 2.24e0 | 0 (0) |
| chi3 | 5 | even, simple | 7.626e-6 | 1.051e-1 | 1.511e-3 | certified | 1.12e-3 | 7.34e-1 | 7.11e-1 | 0 (0) |
| chi3 | 7 | even, simple | 3.075e-9 | 3.980e-4 | 1.726e-6 | certified | 7.22e-7 | 1.15e0 | 8.55e-1 | 3 (16) |
| chi3 | 10 | even, simple | 1.763e-14 | 2.060e-8 | 3.184e-11 | certified | 5.75e-12 | 2.65e-2 | 2.61e-1 | 7 (27) |
| chi3 | 13 | even, simple | 1.236e-19 | 3.107e-13 | 2.863e-16 | certified | 4.80e-17 | 1.09e-5 | 5.16e-1 | 13 (39) |
| chi3 | 17 | even, simple | 1.063e-26 | 8.531e-20 | 4.247e-23 | certified | 4.71e-24 | 1.57e-11 | 4.00e-1 | 20 (54) |
| chi3 | 20 | even, simple | 4.173e-32 | 9.517e-25 | 2.771e-28 | certified | 1.97e-29 | 2.26e-16 | 6.15e-1 | 27 (67) |
| chi3 | 23 | even, simple | 2.046e-37 | 7.267e-30 | 1.602e-33 | certified | 1.02e-34 | 2.88e-21 | 1.63e-1 | 34 (80) |
| chi3 | 26 | even, simple | 8.222e-43 | 6.021e-35 | 9.990e-39 | certified | 4.23e-40 | 2.38e-26 | 6.60e-4 | 40 (90) |
| chi3 | 29 | even, simple | 3.935e-48 | 3.422e-40 | 4.867e-44 | certified | 2.09e-45 | 2.01e-31 | 4.03e-7 | 49 (105) |
| chi3 | 30 | even, simple | 5.702e-50 | 7.125e-42 | 9.052e-46 | certified | 3.05e-47 | 3.42e-33 | 2.20e-8 | >= 50 (106) |
| chi3 | 37 | even, simple | 1.809e-62 | 4.080e-54 | 3.761e-58 | certified | 1.01e-59 | 2.64e-45 | 7.81e-18 | >= 50 (106) |
| chi3 | 45 | even, simple | 7.418e-77 | 4.122e-68 | 2.248e-72 | certified | 4.30e-74 | 2.12e-59 | 5.08e-30 | >= 50 (106) |
| chi3 | 60 | even, simple | 4.491e-104 | 8.041e-95 | 2.600e-99 | certified | 2.71e-101 | 2.77e-86 | 8.46e-55 | >= 50 (106) |
| chi3 | 100 | even, simple | 1.183e-171 | 7.885e-162 | 1.287e-166 | certified | 7.50e-169 | 1.93e-153 | 2.35e-119 | >= 50 (106) |
| chi4 | 7 | even, simple | 1.978e-6 | 8.711e-2 | 7.701e-4 | certified | 5.23e-5 | 8.21e-1 | 8.72e-1 | 1 (6) |
| chi4 | 13 | even, simple | 3.532e-14 | 5.993e-8 | 7.417e-11 | certified | 1.36e-12 | 5.84e-3 | 9.80e-1 | 8 (26) |
| chi4 | 20 | even, simple | 2.082e-23 | 2.812e-16 | 1.107e-19 | certified | 9.30e-22 | 2.94e-10 | 2.66e-1 | 19 (48) |
| chi4 | 30 | even, simple | 1.073e-36 | 6.797e-29 | 1.170e-32 | certified | 5.24e-35 | 1.85e-22 | 1.42e-2 | 36 (77) |
| chi4 | 45 | even, simple | 6.774e-57 | 2.185e-48 | 1.722e-52 | certified | 3.51e-55 | 5.81e-42 | 4.80e-16 | >= 50 (99) |
| chi4 | 60 | even, simple | 4.464e-77 | 5.257e-68 | 2.135e-72 | certified | 2.38e-75 | 8.46e-62 | 2.83e-33 | >= 50 (99) |
| chi4 | 100 | even, simple | 4.794e-131 | 4.453e-121 | 6.188e-126 | certified | 2.65e-129 | 2.34e-115 | 7.25e-84 | >= 50 (99) |
| chi5 | 7 | even, simple | 4.899e-6 | 1.142e-1 | 1.298e-3 | certified | 4.29e-4 | 9.60e-1 | 1.33e0 | 1 (7) |
| chi5 | 13 | even, simple | 2.103e-12 | 1.844e-6 | 2.976e-9 | certified | 3.31e-10 | 1.72e-1 | 3.05e-1 | 7 (22) |
| chi5 | 20 | even, simple | 7.820e-20 | 3.756e-13 | 2.538e-16 | certified | 1.54e-17 | 1.50e-6 | 5.64e-1 | 14 (36) |
| chi5 | 30 | even, simple | 1.044e-30 | 3.843e-23 | 8.241e-27 | certified | 2.37e-28 | 3.66e-16 | 2.96e-1 | 28 (61) |
| chi5 | 34 | even, simple | 4.461e-35 | 2.866e-27 | 4.616e-31 | certified | 1.04e-32 | 3.00e-20 | 7.15e-2 | 35 (72) |
| chi5 | 40 | even, simple | 1.925e-41 | 1.926e-33 | 2.557e-37 | certified | 4.67e-39 | 2.74e-26 | 1.05e-4 | 45 (87) |
| chi5 | 50 | even, simple | 2.893e-52 | 6.940e-44 | 6.118e-48 | certified | 7.31e-50 | 9.41e-37 | 3.16e-12 | >= 50 (93) |
| chi5 | 60 | even, simple | 3.787e-63 | 2.217e-54 | 1.199e-58 | certified | 9.84e-61 | 2.12e-47 | 4.52e-21 | >= 50 (93) |
| chi5 | 80 | even, simple | 7.467e-85 | 1.264e-75 | 4.112e-80 | certified | 2.01e-82 | 8.25e-69 | 2.51e-40 | >= 50 (93) |
| chi5 | 100 | even, simple | 1.662e-106 | 6.987e-97 | 1.473e-101 | certified | 4.56e-104 | 2.76e-90 | 1.53e-60 | >= 50 (93) |
| chi5 | 150 | even, simple | 2.694e-157 | 2.348e-147 | 3.288e-152 | certified | 7.61e-155 | 7.91e-141 | 2.41e-109 | >= 50 (93) |

All 78 character runs (cutoffs 3 to 150, N = 50 to 400): lowest eigenvalue positive, ground state
even and simple, all zeros of xihat real, all certified. N = 120 against N = 240 (and 400 for
chi5 at cutoffs 60 and 100) changes the numbers at small cutoff by a few per cent; at cutoffs
above about 8 x conductor the N = 120 values are not converged, as for zeta in exp3 (for example
chi3 at cutoff 100: 4.5e-134 at N = 120, 1.2e-171 at N = 240; chi5 at cutoff 100: 4.9e-99, 1.66e-106,
1.19e-106 at N = 120, 240, 400).

The conductor rescales the cutoff: the size of the eigenvalue and the number of resolved zeros
depend on cutoff/conductor (section 5.5): chi3 at cutoff 13 (cutoff/conductor 4.3) has its first
zero to 4.8e-17, where zeta at cutoff 13 has 2.0e-55.

**Groskin's table for the character mod 3** (arXiv:2605.20224, unrefereed; archimedean integral
truncated at T = 400). His text is ambiguous about N for this table, so N = 50 and N = 100 are
both shown ("ours/Groskin" is the ratio of the first-zero errors).

| cutoff | sign Groskin | first-zero error Groskin | N | lowest eigenvalue ours | ground state ours | first-zero error ours | ours/Groskin |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 13 | + | 4.180e-17 | 50 | 1.554e-19 | even, simple | 6.018e-17 | 1.44 |
| 13 | + | 4.180e-17 | 100 | 1.416e-19 | even, simple | 5.485e-17 | 1.31 |
| 17 | + | 7.090e-25 | 50 | 1.386e-26 | even, simple | 6.142e-24 | 8.66 |
| 17 | + | 7.090e-25 | 100 | 1.159e-26 | even, simple | 5.140e-24 | 7.25 |
| 23 | - | 2.000e-23 | 50 | 3.441e-37 | even, simple | 1.707e-34 | 8.54e-12 |
| 23 | - | 2.000e-23 | 100 | 2.351e-37 | even, simple | 1.166e-34 | 5.83e-12 |
| 29 | - | 5.370e-18 | 50 | 1.411e-46 | even, simple | 7.545e-44 | 1.4e-26 |
| 29 | - | 5.370e-18 | 100 | 4.863e-48 | even, simple | 2.576e-45 | 4.8e-28 |
| 37 | + | 7.300e-29 | 50 | 3.096e-55 | even, simple | 1.806e-52 | 2.47e-24 |
| 37 | + | 7.300e-29 | 100 | 2.792e-62 | even, simple | 1.561e-59 | 2.14e-31 |

At cutoff 13 the two computations agree in order of magnitude; at 17 his error is 7 to 9 times
smaller than the one found here, which the same matrix cannot give. At 23, 29 and 37 the
closed-form computation is 11 to 31 orders of magnitude more accurate than his numbers, and the
lowest eigenvalue is certified positive: the negative eigenvalues he reports at cutoffs 23 and
29 (-6.5e-23 and -5.8e-17) and his non-monotonic errors are artefacts of his truncation, which
is also the explanation he gives. (I did not run his code.)

### 5.3 Davenport-Heilbronn

Ground state, N = 240 ("neg." = number of negative eigenvalues of the even + odd block, certified;
"lowest even" and "lowest odd" from the approximate spectrum):

| cutoff | ground state | lowest eigenvalue | lowest even | lowest odd | neg. | zeros real | d 1 | d 10 | d 40 | resolved (height) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 3 | even, simple | 2.087e-1 | 2.087e-1 | 1.368e0 | 0 + 0 | certified | 1.32e0 | 1.29e0 | 1.71e0 | 0 (0) |
| 5 | even, simple | 5.971e-3 | 5.971e-3 | 4.298e-1 | 0 + 0 | certified | 5.02e-2 | 6.23e-2 | 4.34e-1 | 0 (0) |
| 7 | even, simple | 8.581e-5 | 8.581e-5 | 2.362e-2 | 0 + 0 | certified | 9.96e-4 | 9.73e-1 | 6.32e-1 | 1 (5) |
| 10 | even, simple | 8.140e-8 | 8.140e-8 | 5.525e-5 | 0 + 0 | certified | 1.19e-6 | 1.05e0 | 1.14e0 | 3 (12) |
| 13 | even, simple | 8.058e-11 | 8.058e-11 | 1.056e-7 | 0 + 0 | certified | 1.32e-9 | 1.16e-1 | 8.95e-1 | 6 (19) |
| 16 | even, simple | 3.401e-14 | 3.401e-14 | 8.652e-11 | 0 + 0 | certified | 5.97e-13 | 9.27e-4 | 4.30e-2 | 10 (28) |
| 20 | even, simple | 3.578e-18 | 3.578e-18 | 1.312e-14 | 0 + 0 | certified | 6.69e-17 | 1.11e-6 | 6.38e-1 | 14 (36) |
| 24 | even, simple | 2.243e-22 | 2.243e-22 | 1.337e-18 | 0 + 0 | certified | 4.36e-21 | 2.99e-10 | 7.35e-2 | 19 (45) |
| 28 | even, simple | 5.828e-27 | 5.828e-27 | 6.958e-23 | 0 + 0 | certified | 1.17e-25 | 2.05e-14 | 5.85e-1 | 25 (55) |
| 30 | even, simple | 8.853e-29 | 8.853e-29 | 6.036e-25 | 0 + 0 | certified | 1.79e-27 | 4.73e-16 | 5.92e-1 | 28 (60) |
| 30.25 | even, simple | 3.678e-29 | 3.678e-29 | 4.054e-25 | 0 + 0 | certified | 7.45e-28 | 2.01e-16 | 4.89e-1 | 29 (62) |
| 30.5 | even, simple | 7.616e-30 | 7.616e-30 | 2.561e-25 | 0 + 0 | certified | 1.54e-28 | 3.58e-17 | 5.69e-1 | 29 (62) |
| 30.75 | even, simple | -4.562e-30 | -4.562e-30 | 1.283e-25 | 1 + 0 | certified | 9.35e-29 | 3.68e-17 | 5.87e-1 | 28 (60) |
| 31 | even, simple | -7.823e-30 | -7.823e-30 | 4.448e-26 | 1 + 0 | certified | 1.60e-28 | 5.69e-17 | 5.91e-1 | 28 (60) |
| 31.5 | odd | -1.372e-26 | -8.555e-30 | -1.372e-26 | 1 + 1 | not certified | 1.75e-28 | 6.15e-17 | 5.92e-1 | 28 (60) |
| 32 | even, simple | -2.576e-24 | -2.576e-24 | -1.801e-26 | 1 + 1 | certified | 8.82e-25 | 7.33e-16 | 6.02e-1 | 27 (58) |
| 32.5 | even, simple | -1.903e-23 | -1.903e-23 | -3.182e-26 | 1 + 1 | certified | 6.30e-24 | 2.89e-15 | 6.08e-1 | 26 (57) |
| 33 | odd | -7.038e-21 | -2.097e-23 | -7.038e-21 | 1 + 1 | not certified | 6.94e-24 | 3.15e-15 | 6.09e-1 | 26 (57) |
| 33.5 | even, simple | -7.438e-19 | -7.438e-19 | -7.962e-21 | 1 + 1 | certified | 6.90e-19 | 9.86e-14 | 6.16e-1 | 25 (55) |
| 34 | even, simple | -1.918e-18 | -1.918e-18 | -2.855e-20 | 1 + 1 | certified | 1.80e-18 | 2.27e-13 | 6.19e-1 | 24 (54) |
| 35 | even, simple | -4.296e-11 | -4.296e-11 | -8.982e-16 | 1 + 1 | certified | 1.18e-12 | 1.11e-10 | 6.23e-1 | 25 (55) |
| 36 | odd | -5.115e-9 | -6.522e-10 | -5.115e-9 | 1 + 1 | not certified | 1.42e-11 | 1.76e-9 | 6.25e-1 | 26 (57) |
| 38 | even, simple | -1.478e-4 | -1.478e-4 | -8.007e-6 | 1 + 1 | certified | 3.35e-5 | 5.28e-6 | 6.43e-1 | 15 (37) |
| 40 | even, simple | -2.600e-2 | -2.600e-2 | -5.297e-3 | 1 + 1 | certified | 1.14e-2 | 4.14e-3 | 6.36e-1 | 0 (0) |
| 42 | even, simple | -1.448e-1 | -1.448e-1 | -9.571e-2 | 1 + 1 | certified | 1.68e-1 | 6.95e-3 | 5.40e-1 | 0 (0) |
| 44 | odd | -2.473e-1 | -2.095e-1 | -2.473e-1 | 2 + 1 | not certified | 1.65e-1 | 5.13e-4 | 4.95e-1 | 0 (0) |
| 46 | even, simple | -3.111e-1 | -3.111e-1 | -3.082e-1 | 2 + 2 | certified | 1.39e-1 | 1.50e-1 | 4.24e-1 | 0 (0) |
| 48 | even, simple | -4.050e-1 | -4.050e-1 | -3.699e-1 | 2 + 2 | certified | 8.66e-2 | 3.74e-2 | 3.57e-1 | 0 (0) |
| 50 | odd | -4.998e-1 | -4.559e-1 | -4.998e-1 | 2 + 2 | not certified | 1.11e-1 | 6.01e-2 | 3.21e-1 | 0 (0) |
| 55 | odd | -7.706e-1 | -7.483e-1 | -7.706e-1 | 2 + 2 | not certified | 1.62e-1 | 3.63e-2 | 1.25e-1 | 0 (0) |
| 60 | even, simple | -9.500e-1 | -9.500e-1 | -9.251e-1 | 2 + 2 | certified | 5.86e-2 | 5.28e-2 | 1.25e-2 | 0 (0) |
| 70 | even, simple | -1.129e0 | -1.129e0 | -1.106e0 | 5 + 5 | certified | 3.48e-2 | 2.72e-1 | 8.87e-2 | 0 (0) |
| 80 | even, simple | -1.253e0 | -1.253e0 | -1.231e0 | 6 + 6 | certified | 6.69e-3 | 1.28e-2 | 2.82e-1 | 0 (0) |
| 100 | even, simple | -1.434e0 | -1.434e0 | -1.408e0 | 6 + 6 | certified | 8.29e-2 | 3.28e-3 | 1.04e-1 | 0 (0) |
| 150 | even, simple | -2.462e0 | -2.462e0 | -2.425e0 | 5 + 5 | certified | 3.05e-1 | 1.01e-1 | 1.82e-1 | 0 (0) |
| 200 | even, simple | -3.374e0 | -3.374e0 | -3.359e0 | 5 + 5 | certified | 9.88e-2 | 8.55e-2 | 1.02e-1 | 0 (0) |

Dependence on N (lowest eigenvalue, parity of the ground state, negative even + odd eigenvalues):

| cutoff | N = 60 | N = 120 | N = 240 | N = 400 |
| --- | --- | --- | --- | --- |
| 3 |  | 2.09e-1, even, 0 + 0 | 2.09e-1, even, 0 + 0 |  |
| 5 |  | 5.97e-3, even, 0 + 0 | 5.97e-3, even, 0 + 0 |  |
| 7 |  | 8.59e-5, even, 0 + 0 | 8.58e-5, even, 0 + 0 |  |
| 10 |  | 8.18e-8, even, 0 + 0 | 8.14e-8, even, 0 + 0 |  |
| 13 | 8.67e-11, even, 0 + 0 | 8.18e-11, even, 0 + 0 | 8.06e-11, even, 0 + 0 |  |
| 16 |  | 3.54e-14, even, 0 + 0 | 3.40e-14, even, 0 + 0 |  |
| 20 |  | 3.91e-18, even, 0 + 0 | 3.58e-18, even, 0 + 0 |  |
| 24 |  | 2.56e-22, even, 0 + 0 | 2.24e-22, even, 0 + 0 |  |
| 28 |  | 6.50e-27, even, 0 + 0 | 5.83e-27, even, 0 + 0 |  |
| 30 | 1.37e-28, even, 0 + 0 | 9.63e-29, even, 0 + 0 | 8.85e-29, even, 0 + 0 | 8.17e-29, even, 0 + 0 |
| 30.25 |  | 4.11e-29, even, 0 + 0 | 3.68e-29, even, 0 + 0 |  |
| 30.5 |  | 9.80e-30, even, 0 + 0 | 7.62e-30, even, 0 + 0 |  |
| 30.75 |  | -3.48e-30, even, 1 + 0 | -4.56e-30, even, 1 + 0 |  |
| 31 |  | -7.38e-30, even, 1 + 0 | -7.82e-30, even, 1 + 0 |  |
| 31.5 |  | -1.11e-26, odd, 1 + 1 | -1.37e-26, odd, 1 + 1 |  |
| 32 |  | -1.79e-26, odd, 1 + 1 | -2.58e-24, even, 1 + 1 | -4.95e-24, even, 1 + 1 |
| 32.5 |  | -1.85e-23, even, 1 + 1 | -1.90e-23, even, 1 + 1 |  |
| 33 |  | -6.17e-21, odd, 1 + 1 | -7.04e-21, odd, 1 + 1 |  |
| 33.5 |  | -4.41e-19, even, 1 + 1 | -7.44e-19, even, 1 + 1 |  |
| 34 | -1.25e-18, even, 1 + 1 | -1.88e-18, even, 1 + 1 | -1.92e-18, even, 1 + 1 | -1.92e-18, even, 1 + 1 |
| 35 |  | -3.14e-11, even, 1 + 1 | -4.30e-11, even, 1 + 1 |  |
| 36 |  | -4.89e-9, odd, 1 + 1 | -5.11e-9, odd, 1 + 1 |  |
| 38 |  | -1.24e-4, even, 1 + 1 | -1.48e-4, even, 1 + 1 |  |
| 40 | -1.09e-3, odd, 1 + 1 | -2.46e-2, even, 1 + 1 | -2.60e-2, even, 1 + 1 | -2.62e-2, even, 1 + 1 |
| 42 |  | -1.37e-1, even, 1 + 1 | -1.45e-1, even, 1 + 1 |  |
| 44 |  | -2.45e-1, odd, 2 + 1 | -2.47e-1, odd, 2 + 1 |  |
| 46 |  | -3.09e-1, even, 2 + 2 | -3.11e-1, even, 2 + 2 |  |
| 48 |  | -4.00e-1, even, 2 + 2 | -4.05e-1, even, 2 + 2 |  |
| 50 |  | -4.85e-1, odd, 2 + 2 | -5.00e-1, odd, 2 + 2 | -5.04e-1, odd, 2 + 2 |
| 55 |  | -7.70e-1, odd, 2 + 2 | -7.71e-1, odd, 2 + 2 |  |
| 60 | -8.42e-1, odd, 1 + 1 | -9.47e-1, even, 2 + 2 | -9.50e-1, even, 2 + 2 | -9.51e-1, even, 2 + 2 |
| 70 |  | -1.13e0, even, 3 + 3 | -1.13e0, even, 5 + 5 |  |
| 80 |  | -1.25e0, even, 3 + 3 | -1.25e0, even, 6 + 6 |  |
| 100 |  | -1.43e0, even, 3 + 3 | -1.43e0, even, 6 + 6 | -1.43e0, even, 7 + 7 |
| 150 |  | -1.89e0, odd, 2 + 2 | -2.46e0, even, 5 + 5 |  |
| 200 |  | -2.33e0, odd, 2 + 2 | -3.37e0, even, 5 + 5 |  |

**Cutoffs up to 30.5: indistinguishable from a character.** Positive, even, simple ground state,
certified real zeros, errors that fall at the same rate as for the character of the same
conductor:

| cutoff | dh lowest eigenvalue | dh d 1 | dh resolved | chi5 lowest eigenvalue | chi5 d 1 | chi5 resolved |
|---|---|---|---|---|---|---|
| 13 | 8.058e-11 | 1.32e-9 | 6 (19) | 2.103e-12 | 3.31e-10 | 7 (22) |
| 20 | 3.578e-18 | 6.69e-17 | 14 (36) | 7.820e-20 | 1.54e-17 | 14 (36) |
| 30 | 8.853e-29 | 1.79e-27 | 28 (60) | 1.044e-30 | 2.37e-28 | 28 (61) |

(rows copied by hand from the two tables above). By hand: the eigenvalue of Davenport-Heilbronn
is about 40 to 85 times larger than that of chi5 and the first-zero error 4 to 8 times larger; the number of
resolved zeros is the same. Nothing in these numbers shows that one function has an Euler product
and satisfies RH as far as is known, and the other has neither property. At these cutoffs the
zeros are resolved only up to heights 19 to 62, well below the first off-line zero at 85.7.

**The sign change.** At cutoff 30.5 the lowest eigenvalue is +7.6e-30, at 30.75 it is -4.6e-30
(N = 240; +9.8e-30 and -3.5e-30 at N = 120). The lowest eigenvalue can only decrease when N
grows, because the bases are nested, so negativity at N = 120 holds for every larger N;
positivity at 30.5 is established only for N <= 240 (and at cutoff 30 for N <= 400, where the
value changes by 8 per cent between N = 240 and 400). No integer enters the sum between 30 and
31, so this is a continuous effect of the support length, not of a particular coefficient. The
odd block follows between 31 and 31.5. A second negative even eigenvalue appears between
cutoffs 42 and 44, a second odd one between 44 and 46. By hand from these numbers: the first
off-line zero (height 85.7) is felt at cutoff/conductor 6.1 to 6.15, the second (114.2) at 8.4
to 8.8, i.e. at a height of 13 to 14 x cutoff/conductor, about 1.3 times the height resolved to
1e-3.

**After the sign change.**

- Cutoffs 30.75 to 36: the negative eigenvalue is tiny (-4.6e-30 to -5e-9). The ground state is
  even and simple at 30.75, 31, 32, 32.5, 33.5, 34, 35 and odd at 31.5, 33, 36 (N = 240). The
  zeros of the lowest even eigenvector are still on the true on-line zeros, about as many
  resolved as at cutoff 30 (24 to 28), but the first-zero error stops improving and grows:
  1.6e-28 at 31, 8.8e-25 at 32, 1.8e-18 at 34, 1.4e-11 at 36. For comparison chi5 improves from
  2.4e-28 at cutoff 30 to 1.0e-32 at 34 and 4.7e-39 at 40.
- Cutoff 38: lowest eigenvalue -1.5e-4, first zero off by 3.3e-5, 15 zeros resolved.
- Cutoff 40 and above: lowest eigenvalue -2.6e-2 and growing in size to -3.4 at cutoff 200; the
  first zero of the ground state is 7e-3 to 0.3 away from the true first zero and the count of
  consecutively resolved zeros is 0.
  The ground state is nevertheless certified even and simple, with all zeros certified real, at
  cutoffs 40, 42, 46, 48, 60, 70, 80, 100, 150, 200 (N = 240). The theorem of CCM / CvS applies
  and its conclusion holds: the zeros are real. They are just not the zeros of the function.
- The number of negative eigenvalues is the same in the two blocks (from cutoff 46) and grows
  with the cutoff and with N: 1 + 1 from cutoff 31.5 to 42, 2 + 2 from 46 to 60; at cutoff 100:
  3 + 3, 6 + 6, 7 + 7 for N = 120, 240, 400. Counting by hand in the zero list: at cutoffs 150
  and 200 the count per block equals the number of off-line quadruples below the largest basis
  frequency 2 pi N / L (2 at N = 120, 5 at N = 240); at cutoff 100 it is 3, 6, 7 against 2, 6, 12
  such quadruples. This is compatible with "at most one negative eigenvalue per block per
  off-line quadruple, present once the quadruple is within reach" (section 2.3), but the count is
  not converged in N at cutoffs 70 and above, and which eigenvalue belongs to which quadruple was
  not determined.
- Each new negative eigenvalue is born tiny and grows quickly (approximate spectrum, N = 240):
  the first is -4.6e-30 at cutoff 30.75, -1.9e-18 at 34, -2.6e-2 at 40; the second even one is
  -2.4e-44 at cutoff 44, -1.3e-37 at 46, -2.9e-9 at 60.

**The eigenvector of the smallest positive even eigenvalue** (N = 240; all rows: negative counts
certified, the eigenvalue certified simple and isolated, all zeros certified, real or complex;
"off-line h" = distance in the complex plane from the true off-line zero at height h to the
nearest zero of the Fourier transform, "(r)" when that nearest zero is a real one, i.e. when the
off-line zero is not found):

| cutoff | smallest positive even eigenvalue | non-real zeros | d 1 | d 10 | d 40 | d 80 | resolved (height) | off-line 85.7 | off-line 114.2 | off-line 166.5 | off-line 176.7 | off-line 240.4 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 30.75 | 4.188e-22 | 0 | 1.37e-22 | 4.15e-14 | 6.44e-1 | 5.80e-1 | 26 (57) | 3.10e-1 (r) | 3.49e-1 (r) | 3.76e-1 (r) | 2.25e-1 (r) | 4.05e-1 (r) |
| 31 | 3.033e-22 | 0 | 9.90e-23 | 3.13e-14 | 6.52e-1 | 7.12e-1 | 26 (57) | 3.10e-1 (r) | 1.53e-1 (r) | 1.33e-1 (r) | 3.18e-1 (r) | 4.55e-1 (r) |
| 31.5 | 9.817e-23 | 0 | 3.22e-23 | 1.11e-14 | 4.47e-2 | 2.29e-1 | 27 (58) | 3.10e-1 (r) | 1.52e-1 (r) | 7.65e-2 (r) | 2.67e-1 (r) | 3.90e-1 (r) |
| 32 | 5.350e-29 | 0 | 1.13e-27 | 3.40e-15 | 6.02e-1 | 3.17e-1 | 27 (58) | 3.10e-1 (r) | 1.54e-1 (r) | 1.80e-1 (r) | 2.24e-1 (r) | 3.77e-1 (r) |
| 32.5 | 1.027e-30 | 2 | 2.11e-29 | 9.38e-18 | 6.49e-1 | 5.14e-1 | 29 (62) | 3.10e-1 (r) | 1.58e-1 (r) | 1.69e-1 (r) | 3.74e-1 (r) | 3.91e-1 (r) |
| 33 | 1.754e-31 | 2 | 3.61e-30 | 1.65e-18 | 7.95e-1 | 6.80e-1 | 31 (65) | 3.10e-1 (r) | 1.76e-1 (r) | 7.44e-2 (r) | 2.59e-1 (r) | 3.70e-1 (r) |
| 33.5 | 3.503e-32 | 2 | 7.22e-31 | 3.47e-19 | 5.82e-1 | 4.44e-1 | 32 (67) | 3.10e-1 (r) | 2.95e-1 (r) | 1.35e-1 (r) | 2.25e-1 (r) | 3.92e-1 (r) |
| 34 | 7.671e-33 | 2 | 1.58e-31 | 8.05e-20 | 2.13e-1 | 1.62e-1 | 32 (67) | 3.09e-1 (r) | 1.56e-1 (r) | 2.39e-1 (r) | 4.37e-1 (r) | 3.70e-1 (r) |
| 35 | 4.576e-34 | 2 | 9.48e-33 | 5.41e-21 | 3.66e-2 | 6.10e-1 | 35 (71) | 3.09e-1 (r) | 1.51e-1 (r) | 1.04e-1 (r) | 2.25e-1 (r) | 3.70e-1 (r) |
| 36 | 3.665e-35 | 0 | 7.62e-34 | 4.91e-22 | 9.86e-3 | 1.39e-1 | 37 (74) | 3.20e-1 (r) | 1.56e-1 (r) | 7.82e-2 (r) | 2.39e-1 (r) | 3.70e-1 (r) |
| 38 | 2.033e-37 | 2 | 4.25e-36 | 3.41e-24 | 5.35e-4 | 9.32e-2 | 40 (79) | 4.75e-2 | 1.51e-1 (r) | 7.50e-2 (r) | 2.25e-1 (r) | 3.74e-1 (r) |
| 40 | 1.672e-39 | 2 | 3.52e-38 | 3.48e-26 | 3.58e-5 | 4.16e-1 | 43 (83) | 5.73e-3 | 1.53e-1 (r) | 7.92e-2 (r) | 2.29e-1 (r) | 5.12e-1 (r) |
| 42 | 8.278e-42 | 2 | 1.75e-40 | 2.06e-28 | 9.97e-7 | 5.26e-1 | 45 (89) | 2.52e-4 | 1.51e-1 (r) | 7.62e-2 (r) | 2.37e-1 (r) | 3.81e-1 (r) |
| 44 | 8.641e-36 | 2 | 2.99e-36 | 4.32e-27 | 6.41e-7 | 6.70e-1 | 47 (92) | 1.34e-4 | 1.51e-1 (r) | 1.43e-1 (r) | 2.29e-1 (r) | 3.76e-1 (r) |
| 46 | 1.643e-45 | 4 | 3.52e-44 | 5.97e-32 | 8.20e-9 | 5.16e-2 | 48 (94) | 5.86e-6 | 1.51e-1 (r) | 7.47e-2 (r) | 3.96e-1 (r) | 3.88e-1 (r) |
| 48 | 5.035e-48 | 4 | 1.08e-46 | 2.05e-34 | 5.90e-11 | 5.19e-1 | 53 (101) | 4.53e-8 | 1.52e-1 (r) | 7.65e-2 (r) | 2.25e-1 (r) | 3.73e-1 (r) |
| 50 | 3.038e-50 | 4 | 6.55e-49 | 1.41e-36 | 1.10e-12 | 4.09e-1 | 57 (107) | 1.08e-9 | 1.57e-1 | 8.62e-2 (r) | 2.24e-1 (r) | 3.76e-1 (r) |
| 55 | 9.148e-56 | 4 | 1.99e-54 | 5.65e-42 | 4.16e-17 | 5.25e-1 | 64 (119) | 7.03e-14 | 2.91e-4 | 7.47e-2 (r) | 2.26e-1 (r) | 3.76e-1 (r) |
| 60 | 4.144e-61 | 4 | 9.08e-60 | 3.26e-47 | 1.49e-21 | 2.85e-2 | 72 (131) | 3.85e-18 | 1.91e-7 | 7.46e-2 (r) | 2.25e-1 (r) | 3.76e-1 (r) |
| 70 | 1.854e-71 | 8 | 4.11e-70 | 2.15e-57 | 1.78e-30 | 1.31e-6 | 86 (149) | 9.01e-27 | 1.83e-14 | 7.44e-2 (r) | 2.25e-1 (r) | 3.77e-1 (r) |
| 80 | 1.572e-82 | 12 | 3.51e-81 | 2.38e-68 | 1.39e-40 | 2.66e-14 | 108 (182) | 1.08e-36 | 2.10e-23 | 2.15e-5 | 6.02e-4 | 3.83e-1 (r) |
| 100 | 3.520e-104 | 12 | 7.96e-103 | 7.90e-90 | 7.81e-61 | 4.70e-31 | >= 110 (185) | 1.14e-56 | 5.54e-42 | 1.08e-19 | 5.49e-17 | 3.42e-2 |
| 150 | 5.787e-155 | 10 | 1.33e-153 | 2.25e-140 | 1.11e-109 | 2.39e-75 | >= 110 (185) | 3.75e-105 | 1.34e-88 | 4.25e-61 | 4.82e-57 | 1.10e-29 |
| 200 | 3.431e-189 | 10 | 7.98e-188 | 2.01e-174 | 1.79e-142 | 9.61e-105 | >= 110 (185) | 1.14e-137 | 9.93e-120 | 2.49e-88 | 2.92e-83 | 1.90e-46 |

- From cutoff 32 on, this eigenvector takes over the role that the ground state has for zeta:
  its eigenvalue continues the sequence of the positive regime (8.9e-29 at 30, 7.7e-33 at 34,
  1.7e-39 at 40, 4.1e-61 at 60, 3.5e-104 at 100, 3.4e-189 at 200) and so do the errors of the
  on-line zeros. Exceptions are the cutoffs just after an even eigenvalue has crossed zero
  (30.75 to 31.5, and 44): there the accurate vector is the one with the tiny negative eigenvalue
  (-4.6e-30 to -8.6e-30, and -2.4e-44), and the smallest positive one is a less accurate
  neighbour (1e-22 to 4e-22, and 8.6e-36). In all N = 240 runs the even eigenvalue closest to zero
  would be the consistent choice; the code analyses the smallest positive one.
- Its zeros are not all real. From cutoff 38 one conjugate pair of zeros approaches the first
  off-line zero: distance 4.8e-2 at 38, 2.5e-4 at 42, 1.1e-9 at 50, 3.9e-18 at 60, 1.1e-56 at 100,
  1.1e-137 at 200. The second off-line zero (114.16) is found from cutoff 55 (2.9e-4), the third
  and fourth (166.48, 176.70) from cutoff 80, the fifth (240.40) from cutoff 100 (3.4e-2) and to
  1.9e-46 at cutoff 200.
- Counting: at cutoff 200, 10 non-real zeros = 5 conjugate pairs, one pair per off-line quadruple
  with height below 285 (the largest frequency in the basis); the zeros of the eigenvector up to
  height 185 are then in one-to-one correspondence with the 118 true zeros up to that height
  (110 on the line, 4 off-line pairs counted twice), none unmatched (`tables.md` section C2,
  last-but-one column).
- At cutoffs 32.5 to 35 the vector also has one pair of non-real zeros, but not at a true zero
  (72.38 +- 7.63 i at cutoff 32.5, 77.67 +- 5.21 i at 33, 83.63 +- 0.34 i at 35, N = 240; the
  off-line zero is 85.70 +- 0.31 i in this normalisation): the pair moves towards the off-line
  zero as the cutoff grows, and is meaningful only once that height is resolved.

**Which outcome of exp3 section 8.3.** All three, in the order: the lowest eigenvalue goes
negative (cutoff in (30.5, 30.75]); the ground state stops being even-simple (first at 31.5,
then intermittently; it is even-simple again at most larger cutoffs); the real zeros of the
ground state stop converging (errors grow from cutoff 32, nothing is matched from cutoff 40).
Below cutoff 30.5 the control behaves like zeta.

### 5.4 Zeta with damaged arithmetic

Distances are to the true zeta zeros. N = 240 (N = 120 gives the same picture, `tables.md`
section D). "sp" = eigenvector of the smallest positive even eigenvalue.

| input | cutoff | ground state | lowest eigenvalue | neg. | d 1 | d 5 | d 10 | resolved | sp eigenvalue | sp certified | sp: non-real zeros | sp d 1 | sp d 10 | sp resolved (height) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| zeta | 13 | even, simple | 2.819e-59 | 0 + 0 | 1.97e-55 | 5.77e-46 | 3.24e-37 | 47 | - | - | - | - | - | - |
| zeta | 20 | even, simple | 1.342e-96 | 0 + 0 | 1.15e-92 | 9.04e-83 | 2.45e-73 | 50 | - | - | - | - | - | - |
| zeta | 30 | even, simple | 3.274e-150 | 0 + 0 | 3.20e-146 | 4.56e-136 | 3.19e-126 | 50 | - | - | - | - | - | - |
| zeta_11to10 | 13 | odd | -6.008e-1 | 8 + 7 | 3.38e-1 | 3.84e-1 | 3.25e-2 | 0 | 2.573e-26 | yes | 14 | 1.07e-24 | 4.42e-11 | 18 (72) |
| zeta_11to10 | 20 | even, simple | -8.454e-1 | 13 + 12 | 6.10e-1 | 6.03e-1 | 1.24e-1 | 0 | 1.126e-11 | yes | 23 | 3.16e-10 | 9.66e-1 | 5 (33) |
| zeta_11to10 | 30 | odd | -1.044e0 | 17 + 16 | 1.22e-1 | 3.16e-1 | 1.03e-2 | 0 | 1.058e-6 | yes | 27 | 4.08e-6 | 2.41e-1 | 2 (21) |
| zeta_7to6 | 13 | even, simple | -7.698e-1 | 8 + 7 | 5.62e-1 | 1.53e-1 | 5.23e-1 | 0 | 8.961e-4 | yes | 14 | 8.95e-3 | 4.26e-1 | 0 (0) |
| zeta_7to6 | 20 | even, simple | -1.079e0 | 12 + 11 | 1.55e-1 | 2.10e-1 | 5.80e-1 | 0 | 5.689e-2 | yes | 12 | 5.62e-1 | 8.66e-1 | 0 (0) |
| zeta_7to6 | 30 | odd | -1.355e0 | 16 + 15 | 6.48e-2 | 5.01e-2 | 3.07e-1 | 0 | 2.871e-2 | yes | 22 | 5.66e-1 | 1.71e-1 | 0 (0) |
| zeta_drop11 | 13 | odd | -5.455e-1 | 7 + 7 | 2.51e-1 | 2.46e-1 | 7.34e-2 | 0 | 8.490e-35 | yes | 13 | 4.13e-33 | 2.27e-18 | 26 (92) |
| zeta_drop19 | 20 | odd | -3.085e-1 | 6 + 6 | 9.01e-3 | 2.37e-1 | 1.60e-1 | 0 | 1.750e-87 | yes | 12 | 1.45e-83 | 1.97e-64 | >= 50 (143) |
| zeta_drop2 | 13 | odd | -5.553e-1 | 5 + 6 | 6.97e-2 | 4.24e-2 | 2.76e-1 | 0 | 2.965e-1 | yes | 3 | 2.86e-1 | 2.71e-2 | 0 (0) |
| zeta_drop2 | 20 | even, simple | -5.593e-1 | 9 + 9 | 8.42e-2 | 8.88e-2 | 1.37e-1 | 0 | 1.379e-1 | yes | 5 | 1.54e-1 | 1.46e-1 | 0 (0) |
| zeta_drop2 | 30 | even, simple | -5.629e-1 | 14 + 14 | 9.34e-4 | 1.29e-2 | 1.75e-2 | 1 | 7.795e-2 | yes | 15 | 8.48e-2 | 2.72e-2 | 0 (0) |
| zeta_drop29 | 30 | odd | -2.578e-1 | 7 + 7 | 6.73e-3 | 6.38e-3 | 1.79e-2 | 0 | 3.828e-141 | yes | 14 | 3.68e-137 | 3.06e-117 | >= 50 (143) |
| zeta_drop3 | 13 | even, simple | -7.180e-1 | 4 + 5 | 3.55e-1 | 3.13e-3 | 1.04e-1 | 0 | 3.660e-2 | yes | 3 | 4.45e-2 | 3.74e-1 | 0 (0) |
| zeta_drop5 | 13 | odd | -7.198e-1 | 5 + 5 | 6.15e-3 | 1.21e-2 | 1.47e-1 | 0 | 1.561e-1 | yes | 9 | 1.97e-2 | 3.09e-1 | 0 (0) |
| zeta_drop7 | 13 | odd | -7.327e-1 | 6 + 6 | 6.06e-1 | 3.50e-1 | 5.89e-1 | 0 | 2.787e-11 | yes | 10 | 5.08e-8 | 2.43e-1 | 3 (25) |
| zeta_scale10000000001_10000000000 | 13 | even, simple | -2.595e-10 | 7 + 7 | 1.37e-10 | 7.87e-10 | 2.58e-10 | 22 | 7.600e-12 | yes | 2 | 8.30e-12 | 3.96e-10 | 26 (92) |
| zeta_scale1000001_1000000 | 13 | even, simple | -2.773e-6 | 8 + 8 | 5.44e-6 | 4.18e-7 | 8.65e-7 | 14 | 9.030e-8 | yes | 2 | 1.94e-7 | 3.06e-7 | 21 (79) |
| zeta_scale10001_10000 | 13 | even, simple | -2.918e-4 | 9 + 8 | 1.22e-4 | 2.13e-5 | 4.26e-5 | 18 | 1.320e-5 | yes | 1 | 1.56e-4 | 2.01e-4 | 18 (72) |
| zeta_scale101_100 | 13 | even, simple | -2.989e-2 | 10 + 9 | 8.42e-3 | 9.09e-3 | 5.17e-3 | 0 | 1.537e-3 | yes | 3 | 1.82e-2 | 1.84e-2 | 0 (0) |
| zeta_scale101_100 | 20 | even, simple | -4.169e-2 | 17 + 15 | 9.18e-3 | 1.48e-2 | 8.78e-3 | 0 | 3.155e-3 | yes | 3 | 2.24e-2 | 9.69e-3 | 0 (0) |
| zeta_scale101_100 | 30 | even, simple | -5.451e-2 | 26 + 25 | 2.03e-2 | 4.20e-3 | 4.70e-3 | 0 | 5.853e-4 | yes | 9 | 1.00e-2 | 3.58e-3 | 0 (0) |
| zeta_scale99_100 | 13 | odd | -1.909e-2 | 2 + 2 | 3.31e-2 | 4.99e-3 | 2.71e-3 | 0 | 2.434e-3 | yes | 1 | 4.20e-2 | 2.03e-3 | 0 (0) |

- **Rescaling all prime weights** (cutoff 13). The lowest eigenvalue becomes negative, of the
  size of the relative change, and the zeros move by about the same amount:

  | relative change | lowest eigenvalue | d 1 | d 10 |
  |---|---|---|---|
  | 0 | 2.819e-59 | 1.97e-55 | 3.24e-37 |
  | +1e-10 | -2.595e-10 | 1.37e-10 | 2.58e-10 |
  | +1e-6 | -2.773e-6 | 5.44e-6 | 8.65e-7 |
  | +1e-4 | -2.918e-4 | 1.22e-4 | 4.26e-5 |
  | +1e-2 | -2.989e-2 | 8.42e-3 | 5.17e-3 |
  | -1e-2 | -1.909e-2 (odd ground state) | 3.31e-2 | 2.71e-3 |

  (rows copied by hand from the table above). So the 1e-55 of cutoff 13 requires the
  arithmetic side to be right to 55 digits: a relative error eps in the weights gives errors of
  order eps. The smallest-positive eigenvector does not help here (errors within one to two
  orders of magnitude of those of the ground state).
- **Removing one prime.** Lowest eigenvalue -0.26 to -0.73, 4 to 14 negative eigenvalues per
  block, zeros of the ground state off by 1e-3 to 0.6. This holds also for the largest prime below
  the cutoff (11 at cutoff 13, 19 at 20, 29 at 30), whose term sits near the edge of the support.
- **Replacing a prime by a neighbouring composite** (7 by 6, 11 by 10): lowest eigenvalue -0.60
  to -1.36, zeros off by 0.06 to 0.6.
- **Caveat: damage near the edge leaves a zeta-quality vector in the spectrum.** With the largest
  prime removed, the smallest positive even eigenvalue is 1.8e-87 at cutoff 20 and 3.8e-141 at
  cutoff 30, and the zeros of its eigenvector match the zeta zeros to 1.5e-83 and 3.7e-137 (apart
  from 12 to 14 non-real zeros). The same happens, less strongly, for 11 replaced by 10 at cutoff
  13 (1.1e-24) and for 11 removed at cutoff 13 (4.1e-33). The probable reason (not verified): for
  test functions supported in an interval shorter than log p, the term of p vanishes identically,
  so on that subspace the damaged form is the true zeta form of cutoff p, and its ground state
  survives as an eigenvector of the larger matrix. It is not the ground state of the damaged
  matrix, so the CCM prescription does not find it. Damage at a small prime (2, 3, 5) or at all
  primes leaves no such vector.

### 5.5 Up to which height the test functions resolve zeros

Largest N available for each cutoff. "vector" is the ground state, or (sp) the eigenvector of the
smallest positive even eigenvalue when the matrix is indefinite. ">=" means that all compared
zeros (50; 110 for dh) are matched, so the true value is larger.

| input | cutoff | c/q | N | vector | eigenvalue | -log10(eigenvalue)/(c/q) | dist 1 | resolved zeros | resolved height | height/(c/q) | 2 pi e c/q | basis |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| zeta | 13 | 13 | 240 | ground | 2.819e-59 | 4.50 | 1.972e-55 | 47 | 138.1 | 10.6 | 222 | 588 |
| zeta | 20 | 20 | 240 | ground | 1.342e-96 | 4.79 | 1.155e-92 | 50 | >= 143.1 | 7.2 | 342 | 503 |
| zeta | 30 | 30 | 240 | ground | 3.274e-150 | 4.98 | 3.197e-146 | 50 | >= 143.1 | 4.8 | 512 | 443 |
| chi3 | 7 | 2.33 | 240 | ground | 3.075e-9 | 3.65 | 7.219e-7 | 3 | 15.7 | 6.7 | 40 | 775 |
| chi3 | 13 | 4.33 | 240 | ground | 1.236e-19 | 4.36 | 4.795e-17 | 13 | 39.5 | 9.1 | 74 | 588 |
| chi3 | 20 | 6.67 | 240 | ground | 4.173e-32 | 4.71 | 1.974e-29 | 27 | 66.6 | 10.0 | 114 | 503 |
| chi3 | 26 | 8.67 | 240 | ground | 8.222e-43 | 4.86 | 4.232e-40 | 40 | 89.6 | 10.3 | 148 | 463 |
| chi3 | 29 | 9.67 | 240 | ground | 3.935e-48 | 4.90 | 2.085e-45 | 49 | 104.8 | 10.8 | 165 | 448 |
| chi3 | 37 | 12.3 | 240 | ground | 1.809e-62 | 5.01 | 1.012e-59 | 50 | >= 106.2 | 8.6 | 211 | 418 |
| chi3 | 60 | 20 | 240 | ground | 4.491e-104 | 5.17 | 2.707e-101 | 50 | >= 106.2 | 5.3 | 342 | 368 |
| chi3 | 100 | 33.3 | 240 | ground | 1.183e-171 | 5.13 | 7.500e-169 | 50 | >= 106.2 | 3.2 | 569 | 327 |
| chi4 | 13 | 3.25 | 240 | ground | 3.532e-14 | 4.14 | 1.362e-12 | 8 | 25.7 | 7.9 | 56 | 588 |
| chi4 | 30 | 7.5 | 240 | ground | 1.073e-36 | 4.80 | 5.240e-35 | 36 | 76.7 | 10.2 | 128 | 443 |
| chi4 | 60 | 15 | 240 | ground | 4.464e-77 | 5.09 | 2.381e-75 | 50 | >= 98.8 | 6.6 | 256 | 368 |
| chi4 | 100 | 25 | 240 | ground | 4.794e-131 | 5.21 | 2.649e-129 | 50 | >= 98.8 | 4.0 | 427 | 327 |
| chi5 | 13 | 2.6 | 240 | ground | 2.103e-12 | 4.49 | 3.312e-10 | 7 | 22.2 | 8.5 | 44 | 588 |
| chi5 | 30 | 6 | 240 | ground | 1.044e-30 | 5.00 | 2.366e-28 | 28 | 61.1 | 10.2 | 102 | 443 |
| chi5 | 40 | 8 | 240 | ground | 1.925e-41 | 5.09 | 4.673e-39 | 45 | 86.8 | 10.9 | 137 | 409 |
| chi5 | 60 | 12 | 400 | ground | 3.360e-63 | 5.21 | 8.732e-61 | 50 | >= 93.4 | 7.8 | 205 | 614 |
| chi5 | 100 | 20 | 400 | ground | 1.193e-106 | 5.30 | 3.273e-104 | 50 | >= 93.4 | 4.7 | 342 | 546 |
| chi5 | 150 | 30 | 240 | ground | 2.694e-157 | 5.22 | 7.608e-155 | 50 | >= 93.4 | 3.1 | 512 | 301 |
| dh | 7 | 1.4 | 240 | ground | 8.581e-5 | 2.90 | 9.965e-4 | 1 | 5.1 | 3.6 | 24 | 775 |
| dh | 13 | 2.6 | 240 | ground | 8.058e-11 | 3.88 | 1.321e-9 | 6 | 19.3 | 7.4 | 44 | 588 |
| dh | 20 | 4 | 240 | ground | 3.578e-18 | 4.36 | 6.688e-17 | 14 | 35.9 | 9.0 | 68 | 503 |
| dh | 30 | 6 | 400 | ground | 8.168e-29 | 4.68 | 1.654e-27 | 28 | 59.8 | 10.0 | 102 | 739 |
| dh | 30.5 | 6.1 | 240 | ground | 7.616e-30 | 4.77 | 1.538e-28 | 29 | 61.7 | 10.1 | 104 | 441 |
| dh | 32 | 6.4 | 400 | sp | 2.495e-29 | 4.47 | 5.193e-28 | 27 | 58.4 | 9.1 | 109 | 725 |
| dh | 34 | 6.8 | 400 | sp | 7.191e-33 | 4.73 | 1.485e-31 | 32 | 66.7 | 9.8 | 116 | 713 |
| dh | 40 | 8 | 400 | sp | 1.627e-39 | 4.85 | 3.427e-38 | 43 | 83.1 | 10.4 | 137 | 681 |
| dh | 50 | 10 | 400 | sp | 2.775e-50 | 4.96 | 5.985e-49 | 58 | 108.2 | 10.8 | 171 | 642 |
| dh | 60 | 12 | 400 | sp | 3.546e-61 | 5.04 | 7.768e-60 | 72 | 130.6 | 10.9 | 205 | 614 |
| dh | 70 | 14 | 240 | sp | 1.854e-71 | 5.05 | 4.109e-70 | 86 | 149.1 | 10.7 | 239 | 355 |
| dh | 80 | 16 | 240 | sp | 1.572e-82 | 5.11 | 3.513e-81 | 108 | 182.2 | 11.4 | 273 | 344 |
| dh | 100 | 20 | 400 | sp | 2.593e-104 | 5.18 | 5.860e-103 | 110 | >= 185.0 | 9.2 | 342 | 546 |
| dh | 200 | 40 | 240 | sp | 3.431e-189 | 4.71 | 7.981e-188 | 110 | >= 185.0 | 4.6 | 683 | 285 |

For cutoff/conductor between 4 and 16 and wherever the count is not capped, the resolved height is
9 to 11.4 times cutoff/conductor for every input, and the small eigenvalue has 4.4 to 5.3 digits
per unit of cutoff/conductor (less at the Davenport-Heilbronn cutoffs just after an eigenvalue
has crossed zero, see section 5.3). A rule of thumb from these data: **zeros are resolved to 1e-3 up to
height about 10.5 x cutoff/conductor**, provided N is large enough (the basis must reach that
frequency: 2 pi N / L well above it). The heuristic 2 pi e x cutoff/conductor (height at which
the number of zeros equals the number of degrees of freedom of functions of duration L
band-limited to that height) is 1.6 times larger; an off-line zero starts to make the form
indefinite at about 13 to 14 x cutoff/conductor (section 5.3). These are empirical statements
about the range tested.

Consequences, by hand from the rule: zeta at cutoff 13 resolves zeros up to height about 138
(47 zeros, measured); a positive lowest eigenvalue at cutoff 13 therefore says nothing about
zeros above height roughly 180. For Davenport-Heilbronn the whole positive regime (cutoff <= 30.5)
resolves only heights below 62.

## 6. Answer

- The same machine gives "tiny positive eigenvalue, even simple ground state, real zeros very
  close to the zeros on the line" for a function with a functional equation but no Euler product
  and with zeros off the line, as long as the cutoff is small enough that the test functions do
  not yet feel the first off-line zero (cutoff <= 30.5 for Davenport-Heilbronn, i.e.
  cutoff/conductor <= 6.1 for a first violation at height 85.7). In that range the accuracy is as
  good as for a genuine L-function of the same conductor. So the small-cutoff accuracy is not
  evidence that the input satisfies RH or has an Euler product, and neither is the fact that the
  approximating zeros are real.
- The construction is not blind to off-line zeros. Positivity fails once cutoff/conductor exceeds
  about (height of the first off-line zero)/14, the CCM ground state then loses its meaning within
  a short range of cutoffs, and the information moves to the eigenvector of the smallest positive
  eigenvalue, whose non-real zeros converge to the off-line zeros. For genuine L-functions
  (three characters) nothing of the kind happens up to cutoff/conductor 30 to 33.
- The accuracy does depend on the arithmetic being exactly right for the function at hand: an
  error of relative size eps in the prime weights gives errors of order eps. What it does not
  depend on is the function being "arithmetic" in the sense of having an Euler product: the
  Davenport-Heilbronn coefficients c(n), which live on all integers, serve just as well.

## 7. What was verified, and what was not

Verified (how):

- General archimedean closed form: against the Fourier-side definition, against quadrature, and
  through the zero-side check of every assembled matrix (section 4).
- Regression to exp3 for zeta, at the level of matrix entries and of the full pipeline.
- Davenport-Heilbronn: coefficients, functional equation, absence of an Euler product, the
  recursion for c(n) (section 3.1); its zeros up to height 790.3 with a zero count in every window
  (section 3.2); the zero side of its matrix including the off-line zeros (section 4).
- In every run: enclosure of the lowest eigenvalue and its sign; "even and simple" when stated;
  reality of the zeros of xihat when stated; for the smallest-positive eigenvector the number of
  negative eigenvalues of both blocks, simplicity and isolation of the eigenvalue, and every zero
  (real or complex) by interval Newton. All distances have certified radii. Two values of N at
  every cutoff, three or four at selected ones.

Not verified, or limits of what was done:

- The zero counts by the argument principle are numerical (double-precision accumulation of
  argument changes of a 96-bit evaluation), not rigorous. The off-line zeros are Newton limits
  (1024 bits below height 400, about 1e-9 above), not certified enclosures; distances to them
  below about 1e-290 would not be meaningful (none is that small).
- The zero-side check has a resolution of about 1e-5 only.
- Positivity of the Davenport-Heilbronn matrix at cutoffs <= 30.5 is established for N <= 240
  (N <= 400 at cutoff 30), not for all N. The location of the sign change, (30.5, 30.75], is
  therefore an upper bound that is rigorous for the matrices computed and a lower bound that is
  empirical.
- The number of negative eigenvalues at cutoffs >= 70 depends on N and is not converged. Which
  off-line quadruple belongs to which negative eigenvalue was not determined.
- The columns "lowest even", "2nd even", "lowest odd" and the "# neg." column of the sweep tables
  in `tables.md` come from the approximate spectrum at the working precision of the run. In 4
  of 101 indefinite runs (zeta_drop19 and zeta_drop29, where eigenvalues far below the working
  precision of the first pass exist) the approximate count differs from the certified one; the
  condensed tables here use the certified counts.
- When the ground state is odd, the zeros reported in the ground-state columns are those of the
  lowest even eigenvector, computed without certificate.
- The explanations offered (signature (1, 1) per off-line quadruple; survival of a smaller-cutoff
  ground state when the largest prime is damaged; the rule 10.5 x cutoff/conductor; the factor
  13 to 14) are readings of the data, not proofs, and rest on one function without Euler product,
  three characters and cutoffs up to 200.
- The damaged-zeta forms are not the forms of any L-function; they are compared with the zeta
  zeros only because nothing else is available.
- Not done: other functions without Euler product (for example Epstein zeta functions, or
  linear combinations with zeros of real part > 1 at low height), complex characters or
  higher-degree L-functions, Davenport-Heilbronn beyond cutoff 200 or N = 400, cutoffs between
  the grid points other than the three quarter steps between 30 and 31.
- Groskin's code was not run; the value of N behind his chi3 table is not stated unambiguously.
- Numbers obtained by hand from table values (ratios such as 85.7/6.1, "40 to 90 times larger")
  are marked as such in the text.

## 8. Reproducing

    cd <repo>
    PYTHONPATH=src .venv/bin/python experiments/exp4_negative_control.py --stage zeros    # true zeros (cached)
    PYTHONPATH=src .venv/bin/python experiments/exp4_negative_control.py --stage checks   # recompute the checks, about 1 minute
    PYTHONPATH=src .venv/bin/python experiments/exp4_negative_control.py                  # everything; cached runs are reused
    PYTHONPATH=src .venv/bin/python experiments/exp4_negative_control.py --fresh          # recompute everything
    ... --only REGEX   compute only the uncached runs whose key matches;  --workers K (at most 8)

Run time (Apple M2 Ultra shared with other jobs, 8 worker processes): true zeros 128 s in total
(sum of the four wall times in `zeros/*.json`); checks 71 s; the first invocation computed 197 runs in 2124 s of wall time
(`run.log`), 18 more runs were added afterwards (`run_extra.log`, `run_extra2.log`: 16 new ones,
and 2 recomputed with a higher precision cap for the secondary analysis). Sum over the 213 runs:
17215 s of single-core time; the longest are N = 400 at 1024 to 2048 bits (about 1500 s each).

Files in `results/exp4/`:

- `NOTES.md` (this file), `tables.md` (all generated tables, sections A to K),
- `summary.json` (all runs with every compared zero, checks, true-zero metadata, run groups),
- `checks.json` (stage `checks`), `runs.csv` (one line per run), `online_errors.csv` (distance for
  every compared true zero and every run), `smallest_positive.csv` (the secondary analysis),
  `dh_offline.csv` (zeros of xihat nearest to each off-line zero, ground state),
  `dh_coefficients.csv` (c(n), n <= 60),
- `zeros/` (true zeros: `chi3.json`, `chi4.json`, `chi5.json`, `dh.json`, `dh_offline_hp.json`),
- `runs/` (213 JSON files, the cache), `run.log`, `run_extra.log`, `run_extra2.log`,
  `run_checks.log`, `run_zeros.log`.
