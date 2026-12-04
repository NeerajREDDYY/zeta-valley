# Experiment 15: the one-curve law for many more L-functions (3 and 4 December 2026)

Question. Experiment 6c predicted the error of "zeros from primes up to X" from random-matrix (GUE) levels, with
no fitted number, as one curve in u = ln X / ln(q t / 2 pi). Experiment 6e confirmed it within about 10% for
three real characters at heights below 790. Here the test is pushed to (1) high zeros and good statistics,
(2) large moduli at low height, (3) complex characters, (4) a degree-2 L-function.

Everything below was made by the scripts `experiments/exp15_*.py` with the library `src/zv/lfun.py`.
Numbers are in `results/exp15/*.json`, the printed output in `results/exp15/*.log`, tables in `tables.md`.
All analysis steps are run in order by `results/exp15/run_analysis.sh` (about one minute).

Short answer (facts in sections 4 and 5).
* Where the density of zeros is high (L = ln(q t / 2 pi) above 8), every Dirichlet L-function tested follows
  the random-matrix curve within 6% in every bin of u between 0.2 and 2 (one bin 8%: character mod 4 just
  below u = 1), and within 1% on average over 0.6 <= u <= 2. This is measured on high zeros of zeta and of six
  characters (three real, three complex), with errors of 0.1 to 1% per bin. The low zeros of 126 real
  characters of modulus 100 to 100,000 agree with it within their errors of 1 to 5% per bin.
* Only the product q t matters for u: characters of modulus 1000 at heights 16 to 93 give the same ratios as
  zeta at heights 18,700 to 74,900, within the errors of 1.5 to 2%.
* The curve is not exact. The ratio has a fine structure of a few per cent: below 1 for u < 0.6, a bump just
  below u = 1, a dip above it. It shrinks slowly with L. Its size depends on the function (at L 8-9 the small
  moduli differ from zeta by up to 5%, far outside the errors), so the universality in u is a statement at
  the 5% level, not at the 1% level. The cause is identified: the zeros have spectral lines at the frequencies
  ln((a/b) q t / 2 pi), which random-matrix levels do not have (section 5).
* Degree 2 (Ramanujan Delta, 462 zeros; elliptic curve 11a, 378 zeros): the same curve with u = ln X* / (2 pi x
  density), same pattern, but deviations of 10 to 12% (average over 0.6 <= u <= 2: 0.99 and 1.01).

## 1. Formulas used

Notation: s = 1/2 + i t. chi is a primitive character mod q, chi(-1) = (-1)^a (a = 0 even, a = 1 odd).

**Completed function and root number.**
Lambda(s, chi) = (q/pi)^((s+a)/2) Gamma((s+a)/2) L(s, chi) = eps(chi) Lambda(1 - s, conj chi),
eps(chi) = tau(chi) / (i^a sqrt q), tau(chi) = sum over m mod q of chi(m) exp(2 pi i m / q), |eps| = 1.
For a real primitive character eps = 1. Computed values: chi_5(2,.) (order 4, odd): eps = 0.850651 + 0.525731 i,
arg = +0.553574; its conjugate chi_5(3,.): arg = -0.553574; chi_7(2,.) (order 3, even): eps = 0.895953 - 0.444148 i,
arg = -0.460224; chi_7(4,.): arg = +0.460224.

**Theta and the Hardy function.**
theta_chi(t) = (t/2) ln(q/pi) + Im ln Gamma((1/2 + a + i t)/2) - arg(eps)/2, with arg(eps) in (-pi, pi].
Z(t) = exp(i theta_chi(t)) L(1/2 + i t, chi) is real for every real t (positive and negative).
Checked numerically for ten characters: |Im Z| / |Z| below 2e-14.

**Count formula (the one that contains the root number).** For t > 0, zeros with 0 < gamma <= t:

    N(t) = theta_chi(t)/pi + S(t),      S(t) = (1/pi) arg L(1/2 + i t, chi),

arg by continuous variation from sigma = +infinity along the horizontal line. The term -arg(eps)/(2 pi) is a
constant shift between -1/2 and 1/2; it is what makes N(0) = 0 (at t = 0: Z(0) real means arg L(1/2, chi) =
arg(eps)/2 mod pi, and the two are equal, not only mod pi, when L(sigma, chi) has no zero on the real segment
sigma >= 1/2 and |arg L(1/2, chi)| < pi/2, as is the case for all characters used). The zeros with negative t
of L(s, chi) are the mirror images of the positive zeros of L(s, conj chi); the two characters of a conjugate
pair were therefore run as two data sets with t > 0. For zeta (q = 1) the pole adds +1: N = theta/pi + 1 + S.

**Prime sum.** ln L(s, chi) = sum over prime powers n = p^m of chi(n) n^(-s) / m, hence

    S_X(t) = (1/pi) sum_{n = p^m <= X} Im( chi(n) n^(-i t) ) / (m sqrt n)
           = (1/pi) sum_{n <= X} [ Im chi(n) cos(t ln n) - Re chi(n) sin(t ln n) ] / (m sqrt n).

For a real character this is the formula of experiment 6e. Zero number n is estimated as the solution of
theta_chi(t)/pi (+1 for zeta) + S_X(t) = n - 1/2.

**Density, gap, u.** rho(t) = theta_chi'(t)/pi = [ln(q/pi) + Re psi((1/2 + a + i t)/2)] / (2 pi), which equals
ln(q t / 2 pi) / (2 pi) up to O(1/t^2). Mean gap = 1/rho. Throughout,

    L = 2 pi rho(t)    (= ln(q t / 2 pi) except at very low t),      u = ln X* / L,

where X* = sqrt(n1 n2) is the geometric mean of the largest prime power n1 in the sum and the next prime power
n2 with a non-zero coefficient (the sum is the same for every cut-off between n1 and n2; this is the
definition of u in the paper, eq. (u)). With X = n1 instead ("last"), the ratios below u = 0.6 come out 1 to 6%
lower and nothing changes above u = 0.6 (table "Effect of the definition of u" in `tables.md`; `analysis.json`
keeps both, as `bins` and `bins_u_last`). Errors are in units of the mean gap at the zero.

**Degree 2** (holomorphic newform f of weight k, level N, real coefficients A_n, a_n = A_n / n^((k-1)/2)):
Lambda(s) = (sqrt N / 2 pi)^s Gamma(s + (k-1)/2) L(s, f) = eps Lambda(1 - s), eps = +1 for both forms used.

    (sqrt N / 2 pi)^((k-1)/2) Lambda(s) = sum_n A_n [ F(s + (k-1)/2, n) + eps F(1 - s + (k-1)/2, n) ],
    F(w, n) = x_n^(-w) Gamma(w, x_n),  x_n = 2 pi n / sqrt N      (incomplete gamma function; exact)

theta_f(t) = t ln(sqrt N / 2 pi) + Im ln Gamma(k/2 + i t); Z = exp(i theta_f) L(1/2 + it) real; N(t) = theta_f(t)/pi + S(t);
rho(t) = [ln(sqrt N / 2 pi) + Re psi(k/2 + i t)] / pi (about ln(N t^2 / 4 pi^2) / (2 pi)); L = 2 pi rho; u = ln X / L.
Prime sum: S_X(t) = -(1/pi) sum_{p^m <= X} c(p^m) sin(m t ln p) / (m p^(m/2)), c(p^m) = alpha_p^m + beta_p^m
(recurrence c_m = a_p c_(m-1) - c_(m-2), c_0 = 2, c_1 = a_p; for p | N: c(p^m) = a_p^m).

**Real characters of large modulus** (values of L): Lambda(s) = sum_n chi(n) n^a [G((s+a)/2, pi n^2/q) +
G((1-s+a)/2, pi n^2/q)], G(w, x) = x^(-w) Gamma(w, x) (Mellin transform of the theta function of chi, split at 1).
About sqrt(q) terms, against about q for the Hurwitz-zeta formula inside Arb's Dirichlet L-function.

## 2. Method

**Zeros** (`lfun.find_zeros`, scripts `exp15_zeros.py`, `exp15_zeros_family.py`, `exp15_degree2.py`). Sign changes
of the real Hardy function on a grid of 8 points per mean gap, each refined by Brent's method to about 2e-12.
Values: Arb through python-flint (`dirichlet_char.hardy_z`, 64 bits) for q <= 113; the incomplete-gamma formulas
above (Arb `gamma_upper`) for q near 1000, 10^4, 10^5 and for degree 2. For degree 2 the working precision is
128 + 2.3 t + 8k bits, because Lambda(1/2 + it) is of size exp(-pi t/2).

**Completeness** (argument principle, in every block). The interval is cut into blocks of about 80 zeros (20 to 25
for the large moduli and degree 2). At every block edge T the exact count N(T) = theta(T)/pi + S(T) is computed,
with S(T) from the continuous argument of L(sigma + iT) for sigma from 12 down to 1/2 (step halved until two
successive values differ by less than 0.35 rad). N(T) must be an integer; if it is not within 0.02 the edge is
moved. In each block the number of sign changes must equal N(T_b) - N(T_a); if it is smaller, the grid is refined
where |Z| has a local minimum without a sign change (a hidden close pair), up to 14 rounds. This is numerical, not
a proof (the argument is followed on a finite set of points).

**Prime-sum test** (`lfun.prime_test`, script `exp15_primetest.py`). Uniform grid in t with step 0.02; the sums
for all cut-offs at once by a three-term recurrence in t, restarted from exact values every 256 points (rounding
error about 1e-11); for each zero the upward crossings of count - (n - 1/2) within 1.5 mean gaps, the middle one
taken (the rule of experiments 6c, 6e), located by a cubic through four grid points. About 65 cut-offs: every
prime power up to 32, then a geometric ladder of ratio 1.3 up to X_max (10^7; 3 x 10^6 for zeta; 10^8 for one
sub-range of the mod-3 character and for the two largest families; 10^6 for degree 2).

**Reference curve** (`exp15_reference_curve.py`, `reference_curve.json`). The random-matrix curve of experiment 13
(200 samples of 8000 GUE levels, error about 0.1%), which exists at 24 values of u. Between these values the
shape is taken from a simulation made here (`exp15_gue_curve.py`: recipe of experiment 6c, 48 samples of 2000
levels, 75 values of u): reference(u) = E_here(u) x c(u), where c = E_exp13 / E_here at the 19 common values of u
between 0.1 and 3, interpolated linearly in ln u. So the reference goes exactly through the values of
experiment 13. c lies between 0.994 and 1.010 (rms deviation from 1: 0.34%). Check between the nodes: for u >= 1
the reference differs from the closed formula of experiment 13, E_lin(u) sqrt(1 - 0.05317/u), by -0.6% to +0.3%
at 22 values of u (`reference_curve.log`). So the reference is good to about 0.5% between nodes.

**Comparison** (`lfun.bin_ratios`, `exp15_analysis.py`). Points (zero, cut-off) are binned by u. In a bin,
ratio = sqrt( sum err^2 / sum E(u_i)^2 ), E = reference curve at the u of each point, so the spread of u inside a
bin does not bias the ratio. Statistical error: jackknife over 20 blocks of consecutive zeros (for the families:
over the characters). It accounts for the correlation between neighbouring zeros and between cut-offs.
Windows of "height" are windows of L = 2 pi rho: 4-6, 6-7, 7-8, 8-9, 9-10, ... The lowest 30 zeros of each single
function are left out (as in 6e), the lowest 3 of each member of a family, the lowest 10 for degree 2.

## 3. Data sets

All zero lists were computed here (no tables downloaded), except zeta (the cached list of the project,
`data/zeros_float_100000.npy`). Completeness: every block of the argument-principle check has the right
number of zeros (column "wrong" = 0 everywhere). Full table: `tables.md`, last-but-three section.

| set | function | zeros | heights | blocks checked / refined / wrong | mean of smooth count - (n - 1/2) | X up to |
|---|---|---|---|---|---|---|
| zeta | Riemann zeta | 100,000 | 14 - 74,921 | (cached list) | -0.00001 | 3 x 10^6 |
| chi3 | real character mod 3 | 25,988 | 0 - 20,000 | 323 / 8 / 0 | -0.00001 | 10^7 |
| chi3_x1e8 | the same, zeros at 1000 - 2500 | 1,598 | 1000 - 2500 | (part of chi3) | +0.00007 | 10^8 |
| chi4 | real character mod 4 | 12,349 | 0 - 10,000 | 153 / 6 / 0 | -0.00002 | 10^7 |
| chi5 | real character mod 5 | 12,703 | 0 - 10,000 | 157 / 6 / 0 | +0.00001 | 10^7 |
| chi5c_a | chi_5(2,.), order 4, odd | 12,704 | 0 - 10,000 | 157 / 5 / 0 | -0.00003 | 10^7 |
| chi5c_b | chi_5(3,.) = conjugate | 12,703 | 0 - 10,000 | 157 / 7 / 0 | +0.00001 | 10^7 |
| chi7c_a | chi_7(2,.), order 3, even | 13,239 | 0 - 10,000 | 164 / 3 / 0 | +0.00001 | 10^7 |
| q100 | 8 Legendre symbols, prime q 83 - 113 | 2,852 | 0 - 300 | 40 / 0 / 0 | -0.00018 | 10^7 |
| q1000 | 40 Legendre symbols, prime q 877 - 1151 | 5,098 | 0 - 93 | 241 / 2 / 0 | +0.00093 | 10^7 |
| q10000 | 40 Legendre symbols, prime q 9829 - 10181 | 1,871 | 0 - 30 | 120 / 2 / 0 | +0.00135 | 10^8 |
| q100000 | 38 Legendre symbols, prime q 99623 - 100049 | 1,407 | 0 - 20 | 76 / 2 / 0 | +0.00370 | 10^8 |
| delta | Ramanujan Delta (weight 12, level 1) | 472 | 0 - 450 | 18 / 0 / 0 | -0.00068 | 10^6 |
| e11 | elliptic curve 11a (weight 2, level 11) | 388 | 0 - 300 | 13 / 0 / 0 | +0.00160 | 10^6 |

The zeros of chi_5(3,.) are the mirror images of the negative zeros of chi_5(2,.), so sets chi5c_a and chi5c_b
together are the full (unsymmetric) zero set of one complex character. The conjugate of chi_7(2,.) was not run.
The mean of "smooth count minus (n - 1/2)" at the zeros is the test asked for (as in F6.19): it is 0 within
3e-5 for all single Dirichlet L-functions, including the complex ones, so the count formula with the root
number is right. For the families and degree 2 it is 0 within its statistical error (few zeros per function).

## 4. Results

All ratios are: rms error of the sharp prime sum / random-matrix prediction, error in units of the mean gap.

### 4.1 Main table (`paper_table.log`, `paper_table.json`)

Coarse ranges of u. "low" = L between 4 and 6; "high" = L between 8 and 10. Families and degree 2: all zeros
except the lowest 3 per character (families) or the lowest 10 (degree 2). Error in brackets, last digits.

| set | zeros | heights | L | u 0.2-0.6 | u 0.6-0.9 | u 0.9-1.0 | u 1.0-1.3 | u 1.3-2.0 | u 0.6-2.0 |
|---|---|---|---|---|---|---|---|---|---|
| zeta, low | 1,853 | 345 - 2,534 | 4.0-6.0 | 0.919(12) | 0.972(14) | 1.026(13) | 1.009(11) | 0.968(9) | 0.981(10) |
| zeta, high | 79,132 | 18,731 - 74,921 | 8.0-9.4 | 0.963(1) | 0.992(2) | 1.025(2) | 1.005(2) | 0.979(2) | 0.997(1) |
| chi3, low | 618 | 116 - 844 | 4.0-6.0 | 0.891(12) | 0.971(14) | 1.117(26) | 0.986(19) | 0.936(11) | 0.983(11) |
| chi3, high | 19,032 | 6,244 - 20,000 | 8.0-9.2 | 0.958(3) | 0.994(3) | 1.054(4) | 0.985(3) | 0.960(2) | 0.996(2) |
| chi4, high | 7,133 | 4,683 - 10,000 | 8.0-8.8 | 0.960(5) | 1.003(7) | 1.080(8) | 0.977(5) | 0.962(7) | 1.003(5) |
| chi5, high | 8,529 | 3,747 - 9,999 | 8.0-9.0 | 0.960(5) | 1.006(6) | 1.055(5) | 1.001(4) | 0.963(5) | 1.006(4) |
| chi_5(2,.), high | 8,531 | 3,746 - 10,000 | 8.0-9.0 | 0.962(5) | 1.000(5) | 1.056(7) | 0.991(4) | 0.961(4) | 1.000(4) |
| chi_5(3,.), high | 8,529 | 3,747 - 9,999 | 8.0-9.0 | 0.960(4) | 0.995(5) | 1.056(7) | 0.998(5) | 0.965(4) | 0.999(4) |
| chi_7(2,.), high | 10,258 | 2,676 - 10,000 | 8.0-9.3 | 0.958(4) | 0.992(6) | 1.035(7) | 0.994(5) | 0.961(5) | 0.994(4) |
| 8 characters, q near 100 | 2,828 | 5.5 - 300 | 4.5-8.6 | 0.946(10) | 0.987(8) | 1.031(9) | 0.993(6) | 0.964(4) | 0.990(5) |
| 40 characters, q near 1000 | 4,978 | 3.2 - 93 | 6.3-9.7 | 0.975(8) | 0.996(10) | 1.026(10) | 1.006(5) | 0.979(6) | 0.999(7) |
| 40 characters, q near 10^4 | 1,751 | 2.4 - 30 | 8.2-10.8 | 0.959(15) | 1.012(14) | 1.028(14) | 1.018(11) | 0.960(11) | 1.010(10) |
| 38 characters, q near 10^5 | 1,293 | 1.9 - 20 | 10.3-12.7 | 1.006(23) | 1.010(14) | 0.995(18) | 1.000(18) | 1.004(18) | 1.006(11) |
| Ramanujan Delta | 462 | 35 - 450 | 3.5-8.5 | 0.882(28) | 0.995(14) | 1.121(37) | 0.945(20) | 0.888(20) | 0.992(9) |
| elliptic curve 11a | 378 | 22 - 299 | 4.9-10.1 | 0.902(38) | 1.010(31) | 1.056(31) | 0.999(22) | 0.908(26) | 1.007(21) |

(For degree 2, L is 2 pi x density = about ln(N t^2 / 4 pi^2).) The fine tables (18 bins of u, by window of L)
are in `tables.md`; the two most useful ones are repeated in 4.2 and 4.3.

### 4.2 High zeros: approach to the curve with height (priority 1)

Fact. Ratio by window of L for zeta and the character mod 3 (from `tables.md`):

| u | zeta L 4-6 | zeta L 6-7 | zeta L 7-8 | zeta L 8-9 | zeta L 9-10 | chi3 L 4-6 | chi3 L 6-7 | chi3 L 7-8 | chi3 L 8-9 | chi3 L 9-10 |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.20-0.30 | 0.913(7) | 0.937(4) | 0.937(2) | 0.947(1) | 0.955(1) | 0.896(19) | 0.929(9) | 0.925(4) | 0.938(2) | 0.950(8) |
| 0.30-0.40 | 0.909(14) | 0.938(5) | 0.964(2) | 0.968(1) | 0.976(2) | 0.886(15) | 0.931(17) | 0.961(6) | 0.968(3) | 0.975(10) |
| 0.40-0.50 | 0.932(15) | 0.950(7) | 0.962(3) | 0.974(2) | 0.981(3) | 0.900(19) | 0.942(20) | 0.949(8) | 0.967(3) | 0.980(14) |
| 0.50-0.60 | 0.934(21) | 0.952(8) | 0.967(4) | 0.969(2) | 0.977(3) | 0.879(21) | 0.931(19) | 0.948(8) | 0.956(4) | 0.971(14) |
| 0.60-0.70 | 0.958(18) | 0.966(8) | 0.971(6) | 0.978(3) | 0.986(3) | 0.937(24) | 0.977(17) | 0.969(10) | 0.971(4) | 0.991(13) |
| 0.70-0.80 | 0.993(15) | 0.979(6) | 0.992(6) | 0.994(3) | 0.996(4) | 0.996(10) | 1.009(12) | 0.992(8) | 0.999(5) | 1.007(11) |
| 0.80-0.90 | 0.992(12) | 0.999(8) | 1.006(5) | 1.006(2) | 1.008(4) | 1.046(17) | 1.045(9) | 1.025(8) | 1.014(6) | 1.028(9) |
| 0.90-1.00 | 1.026(13) | 1.034(6) | 1.035(5) | 1.026(2) | 1.024(3) | 1.117(26) | 1.112(18) | 1.070(9) | 1.052(5) | 1.061(10) |
| 1.00-1.15 | 1.027(15) | 1.038(7) | 1.024(7) | 1.015(3) | 1.014(3) | 1.049(26) | 1.037(12) | 1.011(10) | 0.992(5) | 0.995(8) |
| 1.15-1.30 | 0.979(14) | 1.001(7) | 0.985(5) | 0.989(3) | 0.991(3) | 0.874(18) | 0.933(14) | 0.963(8) | 0.973(5) | 0.967(10) |
| 1.30-1.50 | 0.994(14) | 0.976(7) | 0.968(4) | 0.980(3) | 0.982(3) | 0.946(21) | 0.970(14) | 0.954(11) | 0.957(3) | 0.983(10) |
| 1.50-1.75 | 0.957(17) | 0.961(6) | 0.961(5) | 0.973(4) | 0.977(4) | 0.914(18) | 0.957(16) | 0.950(7) | 0.957(5) | 0.948(10) |
| 1.75-2.00 | 0.920(10) | 0.963(13) | 0.967(6) | 0.971(5) |  | 0.950(24) | 0.922(22) | 0.943(7) | 0.960(6) | 0.952(12) |

Windows in t: zeta 345-2,534 / 2,536-6,890 / 6,892-18,730 / 18,731-50,912 / 50,913-74,921 (1,853 / 4,563 /
14,287 / 43,957 / 35,175 zeros); chi3 116-844 / 846-2,297 / 2,298-6,243 / 6,244-16,970 / 16,971-20,000
(618 / 1,521 / 4,762 / 14,652 / 4,380 zeros).

Facts.
* The low-u points move towards the curve as the height grows, for both functions and at the same rate in L:
  at u 0.3-0.4, zeta 0.909, 0.938, 0.964, 0.968, 0.976 and chi3 0.886, 0.931, 0.961, 0.968, 0.975. In the bins
  0.2 <= u < 0.5 and for L >= 6 zeta and chi3 agree within 1.3% at the same L.
* The old zeta windows of experiment 6 continue this (same code path, 1000 zeros each, `check_exp6.log`):
  at u 0.2-0.3: 0.921(15) at L = 7.4, 0.945(19) at 9.4, 0.974(31) at 11.5, 0.986(24) at 15.7; at u 0.30-0.45:
  0.950(21), 0.971(31), 1.004(43), 1.001(27). (The window at zero 10^10 is low in all bins, 0.90 to 0.98; it has
  500 zeros and was already known to be a low sample.)
* The approach is slow: from L = 5 to L = 9.5 the deficit at u 0.3-0.4 goes from 9% to 2.4%.
* Above u = 0.6 the structure (bump below u = 1, dip above) also shrinks with L, but it does not go away
  in the range reached: at L 9-10 zeta still has 1.024(3) at u 0.9-1.0 and 0.977(4) at u 1.5-1.75.
* The bump of chi3 just below u = 1 is about twice that of zeta at every L (1.052 against 1.026 at L 8-9).

### 4.3 Large moduli at low height: only q t matters (priority 2)

Fact. All functions in the window L between 8 and 9 (number of zeros in brackets; from `tables.md`):

| u | zeta (43,957), t 18,731-50,912 | chi3 (14,652) | chi4 (7,133) | chi5 (8,529) | chi_5(2,.) (8,531) | chi_5(3,.) (8,529) | chi_7(2,.) (6,280) | q near 100 (1,172), t 166-300 | q near 1000 (1,753), t 16-58 |
|---|---|---|---|---|---|---|---|---|---|
| 0.20-0.30 | 0.947(1) | 0.938(2) | 0.951(4) | 0.949(3) | 0.950(5) | 0.948(3) | 0.939(4) | 0.947(13) | 0.953(14) |
| 0.30-0.40 | 0.968(1) | 0.968(3) | 0.965(6) | 0.968(6) | 0.970(6) | 0.968(4) | 0.970(5) | 0.964(19) | 0.990(22) |
| 0.40-0.50 | 0.974(2) | 0.967(3) | 0.972(7) | 0.968(8) | 0.973(7) | 0.970(8) | 0.966(7) | 0.980(24) | 0.990(24) |
| 0.50-0.60 | 0.969(2) | 0.956(4) | 0.964(8) | 0.959(9) | 0.965(8) | 0.960(8) | 0.958(9) | 0.994(22) | 0.987(20) |
| 0.60-0.70 | 0.978(3) | 0.971(4) | 0.985(8) | 0.991(7) | 0.985(7) | 0.975(6) | 0.975(8) | 0.984(21) | 0.992(18) |
| 0.70-0.80 | 0.994(3) | 0.999(5) | 1.011(9) | 1.013(8) | 1.001(6) | 1.002(6) | 1.003(8) | 1.011(15) | 1.020(19) |
| 0.80-0.90 | 1.006(2) | 1.014(6) | 1.027(8) | 1.023(7) | 1.025(6) | 1.021(7) | 1.012(6) | 1.031(16) | 1.012(18) |
| 0.90-1.00 | 1.026(2) | 1.052(5) | 1.080(8) | 1.055(5) | 1.056(7) | 1.056(7) | 1.032(7) | 1.031(20) | 1.038(16) |
| 1.00-1.15 | 1.015(3) | 0.992(5) | 0.985(6) | 1.018(5) | 1.011(5) | 1.020(6) | 1.005(7) | 1.003(8) | 1.016(15) |
| 1.15-1.30 | 0.989(3) | 0.973(5) | 0.965(6) | 0.973(4) | 0.955(6) | 0.961(6) | 0.959(6) | 0.947(15) | 0.995(14) |
| 1.30-1.50 | 0.980(3) | 0.957(3) | 0.965(8) | 0.968(5) | 0.966(7) | 0.964(5) | 0.967(7) | 0.944(18) | 0.984(15) |
| 1.50-1.75 | 0.973(4) | 0.957(5) | 0.959(7) | 0.957(7) | 0.959(5) | 0.968(7) | 0.960(6) | 0.980(20) | 0.973(15) |
| 1.75-2.00 | 0.971(5) | 0.960(6) | 0.961(9) | 0.961(8) | 0.947(8) | 0.958(8) | 0.940(8) | 0.957(19) | 0.972(16) |

Difference to zeta in the same window of L, 12 to 13 bins with 0.2 <= u < 2 (`paper_table.log`):

| set | window | heights (zeta: 6,892-18,730 / 18,731-50,912 / 50,913-74,921) | rms difference | largest | typical error | chi^2 / bins |
|---|---|---|---|---|---|---|
| q near 100 | L 7-8 | 62 - 226 | 0.022 | 0.044 | 0.017 | 21.0 / 13 |
| q near 100 | L 8-9 | 166 - 300 | 0.020 | 0.042 | 0.019 | 18.8 / 13 |
| q near 1000 | L 7-8 | 6 - 21 | 0.030 | 0.060 | 0.027 | 13.6 / 13 |
| q near 1000 | L 8-9 | 16 - 58 | 0.013 | 0.026 | 0.017 | 5.6 / 13 |
| q near 1000 | L 9-10 | 44 - 93 | 0.015 | 0.032 | 0.014 | 8.4 / 12 |
| q near 10^4 | L 9-10 | 5 - 14 | 0.039 | 0.075 | 0.031 | 17.7 / 12 |
| chi3 | L 8-9 | 6,244 - 16,970 | 0.015 | 0.026 | 0.005 | 121.6 / 13 |
| chi4 | L 8-9 | 4,683 - 10,000 | 0.021 | 0.054 | 0.008 | 92.5 / 13 |
| chi5 | L 8-9 | 3,747 - 9,999 | 0.014 | 0.029 | 0.007 | 62.9 / 13 |
| chi_5(2,.) | L 8-9 | 3,746 - 10,000 | 0.016 | 0.034 | 0.007 | 65.4 / 13 |
| chi_7(2,.) | L 8-9 | 2,676 - 7,273 | 0.014 | 0.030 | 0.007 | 48.0 / 13 |
| Delta | L 7-8 | 208 - 342 | 0.074 | 0.135 | 0.047 | 40.0 / 13 |
| curve 11a | L 9-10 | 171 - 281 | 0.088 | 0.171 | 0.045 | 31.2 / 11 |

Facts.
* Characters of large prime modulus at low height give the same ratios as zeta at the same L, within their
  errors of 1.5 to 3% (chi^2 of 6 to 21 for 12 or 13 bins), although t differs by a factor of 100 to 5000.
  At q near 1000 and L 8-9 (t = 16 to 58) the rms difference to zeta (t = 18,700 to 50,900) is 1.3%.
  So in u = ln X* / ln(q t / 2 pi), only the product q t counts, at the level of 2%.
* The small moduli 3, 4, 5, 7 differ from zeta at the same L by 1.4 to 2.1% rms and up to 5.4% in one bin,
  which is far outside their errors (chi^2 48 to 122 for 13 bins). The differences sit around u = 1 (4.3 table,
  rows 0.9 to 1.3). See section 5: they follow q / phi(q) and the values chi(2), chi(3).
* q near 10^5 (L 10.3 to 12.7, heights below 20), all zeros together: every bin from u = 0.1 to 1.75 is within
  0.96 to 1.03, with errors of 1.6 to 3.3%; the largest deviation from 1 is 2.4 standard errors (0.961(16) at
  u 0.10-0.15). At this density the low-u deficit of 4.2 is no longer visible (0.2 <= u < 0.6: 1.006(23)).
* The very lowest zeros (zero number 1 to 8 of each character, table "Lowest zeros" in `tables.md`):
  for q near 10^4 and 10^5 they follow the curve within their errors of 4 to 9% (0.89 to 1.11). For q near
  100 and 1000 the first zeros are better than the curve for u < 1 (zero number 1: 0.85(6) and 0.84(5) at
  u 0.6-1.0; q near 100, zeros 1 to 8, u 0.3-0.6: 0.66 to 0.96). This is the same sign as the low-L effect in 4.2.

### 4.4 Complex characters (priority 3)

Fact. Count formula: N(t) = theta_chi(t)/pi + S(t) with theta_chi containing -arg(eps)/2 (section 1). Checks:
N(0) = 0 and N(T) integer to 1e-11 at all block edges; exp(i theta) L(1/2 + it) real to 2e-14; mean of
smooth count - (n - 1/2) over 12,704 / 12,703 / 13,239 zeros: -0.00003 / +0.00001 / +0.00001.
Without the term -arg(eps)/2 the mean offset would be arg(eps)/(2 pi) = +0.088 (mod 5) and -0.073 (mod 7)
(computed from the root numbers in section 1, not run as a separate test).

Fact. Ratios (4.1 and 4.3): the two conjugate characters mod 5 and the cubic character mod 7 follow the curve
exactly like the real character mod 5: at L 8-9 all bins of 0.2 <= u < 2 are within 0.939 to 1.056, and the
two conjugates agree with each other within errors in every bin (largest difference 0.011, at u 1.75-2.0,
with errors of 0.008 on each). The average over 0.6 <= u <= 2 is 1.000(4), 0.999(4), 0.994(4).

Reading. The lack of symmetry of the zeros under t -> -t makes no difference for this statistic.

### 4.5 Degree 2 (priority 4, stretch)

Fact. Both functions were computed from scratch (incomplete-gamma formula of section 1 in Arb). Checks:
L(Delta, 6) = 0.792122838646 and L(E, 1) = 0.253841860856 agree with the values I remember from tables
(no network to look them up); first zeros 9.222379, 13.907550, 17.442777 (Delta) and 6.362614, 8.603540,
10.035509 (curve 11a); largest |a_p| = 1.9992 and 1.9982 (Ramanujan-Petersson / Hasse bound 2);
L(2 + 3i) from the formula and from the Dirichlet series (20,000 terms) agree to 1.5e-8;
Lambda on the critical line is real (imaginary part 0, radius 1e-45 or smaller); the count formula gives
integers to 1.2e-13 at all block edges; 472 of 472 and 388 of 388 zeros found, no block refined.

Fact. Ratios (4.1; fine bins in `tables.md`): same pattern as degree 1 at low height, but stronger.
Delta: 0.81 to 0.90 for u < 0.6; 0.98 to 1.02 for 0.6 <= u < 0.9; 1.121(37) at u 0.9-1.0; 0.89 to 0.95 for
1 <= u < 2.6; 0.831(21) at u 2.6-3.0. Curve 11a: 0.74 to 0.93 for u < 0.6; 0.98 to 1.08 for 0.6 <= u < 1.15;
0.89 to 0.93 for 1.15 <= u < 1.75; 0.775(63) at 1.75-2.0. Average over 0.6 <= u <= 2: 0.992(9) and 1.007(21).
Against zeta at the same L the degree-2 functions differ by 7 to 9% rms (chi^2 40 for 13 and 31 for 11 bins).

Reading. The one-curve law with u = ln X* / (2 pi x density) carries over to degree 2 at the 10% level.
The deviations are larger than for degree 1 at the same density of zeros. With 462 and 378 zeros I cannot
say whether they shrink with height.

### 4.6 u above 2

Fact. u > 2.3 was reached only where L < 8 (X is at most 10^7 or 10^8). There the ratios are 0.84 to 0.97:
chi3 with X up to 10^8 at L 6-7 (1,371 zeros): 0.925(15), 0.969(19), 0.965(25) in the bins 2.0-2.3, 2.3-2.6,
2.6-3.0; chi3 at L 4-6: 0.909, 0.884, 0.918; chi4, chi5 and the complex characters at L 4-7: 0.84 to 0.97
(bins with a usable error).
Zeta at L 4-6 goes up instead, 0.998(17) and 1.108(19) at u 2.3-2.6 and 2.6-3.0: this is the pole term of
zeta (experiment 6d), which the characters do not have.

Reading. Without a pole, the error for u > 2 at low height is 3 to 12% below the random-matrix curve.
Not tested at L > 8.

### 4.7 Very small u (X = 2, 3, 5): not one curve

Fact. In the bins u < 0.2 at L 8-9 the ratio depends on the function: zeta 0.931(1) and 0.957(3); chi3
0.851(1) and 0.951(2); the three characters mod 5 0.853 to 0.855 and 0.892 to 0.893; chi_7(2,.) 0.878(3)
and 0.889(4). These bins hold one or two cut-offs (X = 2 or 3), and the result depends on which small
primes have chi(p) = 0 and on the convention for u (table "Effect of the definition of u").

Reading. With one or two primes in the sum there is no universal curve; the law starts at about u = 0.2.

## 5. The fine structure, and why the curve is not exact

### 5.1 Facts

* Seen against X / (q t / 2 pi) instead of u (figure 2, right; `gram.log` part B), the ratio rises slowly and
  then steps down where X passes q t / 2 pi and 2 q t / 2 pi. Sizes of the steps (table "Steps" in `tables.md`):

  | set, L 8-9 | q/phi(q) | at X = (1/2) q t/2 pi | at X = q t/2 pi | at X = 2 q t/2 pi |
  |---|---|---|---|---|
  | zeta | 1 | +0.2 ± 0.9 % | -5.2 ± 0.7 % | -8.6 ± 0.6 % |
  | chi3 | 1.5 | -7.2 ± 1.2 % | -9.8 ± 1.5 % | -17.4 ± 1.5 % |
  | chi4 | 2 | +2.1 ± 2.0 % | -18.1 ± 1.9 % | -1.5 ± 1.9 % |
  | chi5 | 1.25 | -4.0 ± 1.3 % | -4.4 ± 1.7 % | -14.6 ± 1.8 % |
  | chi_5(2,.) | 1.25 | -1.3 ± 1.4 % | -3.0 ± 1.7 % | -12.4 ± 1.8 % |
  | chi_5(3,.) | 1.25 | -0.5 ± 1.9 % | -8.7 ± 2.0 % | -11.3 ± 1.9 % |
  | chi_7(2,.) | 1.17 | -3.7 ± 2.8 % | -5.5 ± 2.3 % | -9.6 ± 1.8 % |

  The character mod 4 has chi(2) = 0 and has no step at 2 q t / 2 pi; its step at q t / 2 pi is the largest.
  In bins of u these steps are smeared (L varies inside a window) into the bump below u = 1 and the dip above.
* The steps are a property of the zeros, not of the prime sum or of the numerics: the estimate from the
  prime sum and the estimate from the staircase of the true zeros cut at the same frequency have the same rms
  error within 1% for u >= 0.5 (ratio 0.991 to 1.015, mean 1.000 to 1.001, for zeta, chi3 and chi_5(2,.) at
  L 8-9, 60 to 63 cut-offs each; `mechanism.log`). For u < 0.5 the prime sum is up to 5.6% better than that
  staircase (ratio 0.944 to 0.999). That the truncated prime sum is the zero staircase with smoothed steps is
  due to Gonek (2012, for his weight, on RH) and Ghosh (2022); see `writeup/novelty_exp13.md`. It is used here
  only as a check; it is not a result of this experiment.
* The zeros have spectral lines that random-matrix levels do not have. Measured (`gram.log` parts A and C):

      L x mean over zeros of exp(2 i theta_chi(gamma)) (a/b)^(i gamma)
          = - (q / phi(q)) mu(a) chi(a) conj(chi(b)) sqrt(a) / (phi(a) sqrt(b))      (0 if the ratio is irrational)

  For a = b = 1 this is L x mean exp(2 i theta(gamma)) = -q/phi(q): measured -0.995(19) and -0.993(21) for
  zeta at L 8-9 and 9-10 (prediction -1), -1.488(41) for chi3 (-1.5), -2.013(56) for chi4 (-2), -1.235(62),
  -1.243(53), -1.256(52) for the three characters mod 5 (-1.25), -1.154(63) for chi_7(2,.) (-1.167); imaginary
  parts 0 within errors; the second harmonic exp(4 i theta) is 0 within errors. For the families
  -0.99(10), -0.93(9), -0.81(22), -0.86(31) (prediction about -1). Other ratios, zeta, all 99,970 zeros:
  a/b = 2: +1.416(11) (prediction +1.414); 1/2: -0.708(11) (-0.707); 3: +0.866(13) (+0.866); 4: -0.001(15) (0);
  6: -1.223(10) (-1.225); 30: +0.686(17) (+0.685); sqrt(e): +0.022(18) (0). The same for chi3, chi4, chi5 and two
  complex characters, 17 ratios each, including the complex phases (for example chi_7(2,.), a/b = 10:
  0.457 - 0.799 i measured, 0.461 - 0.799 i predicted). All 108 values agree with the formula within 1.3
  standard errors (rms deviation 0.42 standard errors, so the quoted errors are on the safe side; largest
  absolute difference 0.071; table "Lines of the zeros" in `tables.md`).
* For degree 2 a bias of the same kind exists for Delta: L x mean exp(2 i theta) = -2.44(28); for the curve 11a
  -1.07(38) with imaginary part -0.33. No formula for the constant was derived here.

### 5.2 Where the formula comes from (argument, not a proof)

On the critical line exp(2 i theta_chi(t)) = L(1/2 - it, conj chi) / L(1/2 + it, chi), which continues to
1/Phi(s), Phi the factor of the functional equation. So the sum over zeros is (1/2 pi i) times the contour
integral of (L'/L)(s, chi) (a/b)^(s - 1/2) / Phi(s). On the right edge L'/L is its Dirichlet series over prime
powers n, and the oscillating factor 1/Phi has a stationary point where n = (a/b) q t / 2 pi (Gonek's lemma,
as in the Landau-Gonek formula). This leaves a sum of Lambda(n) chi(n) exp(-2 pi i n b / (q a)) over
n <= (a/b) q T / 2 pi, which the prime number theorem in progressions evaluates; the result is the formula
above. I did this at the level of main terms, without error terms. I did not search the literature for it
(no network); it is of Landau-Gonek type and may well be known. For a = b = 1 it says that the zeros avoid
the Gram points in a definite way (exp(2 i theta(gamma)) = -exp(-2 pi i S) just to the left of the zero).

### 5.3 Reading

The function exp(2 i theta(t)) (a/b)^(i t) oscillates, near height t, with frequency ln((a/b) q t / 2 pi) in t,
that is, 1 + ln(a/b)/L cycles per mean gap. A non-zero mean over the zeros is a sharp line in the spectrum of
the zero staircase at that frequency. The prime sum contains this line as soon as X passes (a/b) q t / 2 pi.
Just below that point the left-out part of the staircase holds the line and the error is larger than for
random-matrix levels (which have no lines); just above, it is gone and the error steps down. The strongest
lines are a/b = 1 and 2 (and 1/2), which is where the steps are; the line is absent where chi(a) chi(b) = 0,
and so is the step (character mod 4 at a/b = 2 and 1/2). The lines have strength of order 1/L, so the
structure fades with height, but only like a power of 1/L. This is why the approach to the curve is slow,
and why the size of the deviation is not universal: it contains q/phi(q) and the values of chi at 2 and 3.
What was not done: a calculation of the step sizes from the line strengths (the signs and sizes in the table
of 5.1 are not explained in detail, for example the missing step of zeta at 1/2 against -7% for chi3).

## 6. Checks

* Zero lists complete: argument principle in every block, 0 blocks with a wrong count (section 3).
  New lists against the lists of experiment 4 (heights below 790): 621 / 657 / 685 zeros of the characters
  mod 3 / 4 / 5, same number, largest difference 6.8e-13 (`check_exp6.log`).
* Hardy function of the large-modulus characters from the theta-function formula against Arb's Dirichlet
  L-function for q = 1009, at six heights and one point off the line: no difference in double precision
  (`chain_2.log`, lines "check of the approximate functional equation").
* Prime-sum code against experiment 6 for zeta, zero by zero: windows 1001-2000 and 10^4, X = 2 to 50,
  largest difference 1.8e-7 gaps (`check_exp6.log`).
* Reference curve: section 2. The curve made here (48 samples) reproduces the experiment-6c curve exactly
  from the same 12 samples; CUE eigenvalues in place of GUE give the same curve within 1.3% (0.987 to 1.013,
  errors 0.5%; `cue_check.log`).
* Smooth count: mean of theta/pi (+1) minus (n - 1/2) at the zeros, section 3.
* Statistical errors: jackknife over 20 blocks of consecutive zeros (families: over characters). Not checked
  against an independent method.
* No zero without a crossing in the +-1.5 gap window in any set: 0 of 12.7 million (zero, cut-off) pairs
  (column `no_crossing` in `analysis.json`).

## 7. Not verified, limits

* Completeness is numerical: the argument of L is followed on a finite set of points. No interval arithmetic
  proof that no pair of zeros was missed (the smallest gap found is 0.014 mean gaps, chi_7(2,.)).
* The zeta list is the project's cached list; its completeness was not re-checked here.
* Zeta prime sums go only to X = 3 x 10^6, so at L 9-10 zeta reaches u = 1.75 only.
* u > 2.3 only at L < 8; nothing can be said about large u at high density from this experiment.
* Large moduli: only prime moduli and real (quadratic) characters; at most 300 zeros per character.
  Composite moduli and complex characters of large modulus were not run.
* Degree 2: 462 and 378 zeros, one window each; the deviations of 10% are 3 to 4 standard errors in single
  bins. No test at greater height. The literature values of L(Delta, 6) and L(E, 1) are from memory.
* The formula for the lines (5.1) is verified numerically (errors 0.01 to 0.06 on values of size 0.3 to 2) for
  six functions; its derivation
  (5.2) is a main-term argument; its novelty was not checked. The link "line -> step of the error" (5.3) is
  qualitative.
* The reference curve between the nodes of experiment 13 relies on the shape of my 48-sample simulation
  (about 0.5%); differences of the ratios from 1 below 1% should not be read as real.
* The jackknife errors of bins at the edge of a window (few zeros, cells without ±) are meaningless.
* The conjugate of chi_7(2,.) was not run (the two characters mod 5 show that conjugates agree).

## 8. What went wrong, and deviations from the plan

* Degree 2, first version: wrong values (L(Delta, 6) = 3.3e-5): normalised coefficients in place of the integer
  ones in the incomplete-gamma sum, and a wrong power in the gamma factor. Found by the check against the
  known values; fixed.
* The block finder first made one huge block near t = 0 (density floor too low); the results were right, the
  floor was raised.
* Family sizes: I estimated the number of zeros with T/pi in place of T/(2 pi), so each character has half the
  zeros planned; more characters were added. The q near 10^5 family was stopped at 38 of 64 characters.
* The machine was heavily loaded by other jobs (load 40 to 70). Reduced in consequence: zeta prime sums to
  X = 3 x 10^6 (planned 10^7); characters mod 4 and 5 to height 10,000 (planned 20,000); chi_7(4,.) skipped.
  For short periods 5 processes ran in place of 4.
* A script text said that degree 2 should show no bias of exp(2 i theta); the data showed one (-2.44 ± 0.28);
  the text was corrected.
* The run was stopped by a usage limit on 3 December at about 20:30, after all computations had finished;
  the analysis was repeated on 4 December (one minute) with two changes of convention: (a) reference curve of
  experiment 13 in place of my own 48-sample curve (changes ratios by at most 1%); (b) u defined with X*
  as in the paper in place of the largest prime power used (raises the ratios below u = 0.6 by 1 to 6%,
  no change above). Numbers quoted from earlier, preliminary runs are superseded by the files listed below.
* The step analysis (`gram.log` part B) still evaluates the prediction at u with X = largest prime power used;
  for the cut-offs involved (X > 100) this changes the prediction by less than 0.5%.

## 9. Files

Library: `src/zv/lfun.py` (DirichletL, RealCharAFE, Degree2L, find_zeros, cache_zeros, cut_sums, prime_test,
bin_ratios, staircase_errors).

Scripts (`experiments/`): `exp15_zeros.py` (zeros of one character), `exp15_zeros_family.py` (families of large
modulus), `exp15_degree2.py` (zeros and prime test, degree 2), `exp15_primetest.py` (prime-sum test),
`exp15_gue_curve.py`, `exp15_cue_check.py`, `exp15_reference_curve.py` (reference curve), `exp15_check_exp6.py`,
`exp15_analysis.py`, `exp15_gram.py` (bias, lines, steps), `exp15_mechanism.py` (primes against the staircase of
the true zeros), `exp15_tables.py`, `exp15_paper_table.py`, `exp15_figures.py`.

Results (`results/exp15/`): `NOTES.md` (this file), `tables.md`, `paperI_section.tex` (subsection for paper I),
`paper_table_rows.tex`, `fig1_more_lfunctions.png`, `fig2_fine_structure.png`; json: `analysis.json`,
`paper_table.json`, `gram.json`, `mechanism.json`, `check_exp6.json`, `reference_curve.json`, `gue_curve.json`,
`cue_check.json`; logs: `analysis.log`, `paper_table.log`, `gram.log`, `mechanism.log`, `check_exp6.log`,
`reference_curve.log`, `gue_curve.log`, `cue_check.log`, `zeros_1.log`, `chain_2.log`, `chain_3.log`,
`primetest_*.log`; data: `zeros/*.npz, *.json` (zero lists with their check records), `pred/*.npz` (error of
every zero at every cut-off); run scripts `run_zeros_1.sh`, `run_chain_2.sh`, `run_chain_3.sh`, `run_analysis.sh`.

Figures. `fig1_more_lfunctions.png`: error against u for the character mod 3 (L 8-9), the complex character
mod 5 (L 8-9), the family q near 10^5 and Delta, with the random-matrix curve. `fig2_fine_structure.png`:
left, ratio against u by window of L for zeta (lines) and the character mod 3 (points); right, ratio against
X / (q t / 2 pi) at L 8-9 for zeta and three characters, with the steps at 1 and 2.
