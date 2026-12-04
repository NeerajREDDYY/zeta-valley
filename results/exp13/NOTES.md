# Experiment 13: the random-matrix error curve as a formula, its robustness, the best weight, low zeros

All numbers below come from the scripts `experiments/exp13_*.py` and are stored in this folder
(`*.json`, `*.log`). The tables are collected in `summary.log` / `summary.json`.
Units: errors are in mean gaps between neighbouring zeros. "GUE" = random-matrix levels.

Status labels used below: **[proved]** = follows from a derivation written out here (exact for the
sine-kernel process); **[numerical]** = measured, with error bar; **[argument]** = derived with an
approximation that is not controlled; **[guess]** = interpretation.

---------------------------------------------------------------------------------------------------

## 1. The formula

### 1.1 Setting (same recipe as experiment 6c)

Unfolded levels x_j (mean gap 1). A cut of the prime sum is a weight w(f) on the wave of frequency f
(cycles per mean gap); f = u * ln n / ln X for the prime power n, sharp cut: w = 1 for f < u.
The model staircase replaces every unit step by the smoothed step

    s_w(d) = 1/2 + int_0^inf w(f) sin(2 pi f d) / (pi f) df        (sharp cut: 1/2 + Si(2 pi u d)/pi)

and the estimate of level n is the place where the smoothed staircase crosses n - 1/2.

### 1.2 Linear response

Put h_w(d) = sgn(d)/2 - int_0^inf w(f) sin(2 pi f d)/(pi f) df (the part of the step that the cut
removes; odd in d). At the true position x_n the smoothed staircase equals n - 1/2 - R_n with

    R_n = sum_{j != n} h_w(x_n - x_j),
    T_n = slope there = 2 int_0^inf w df + sum_{j != n} s_w'(x_n - x_j).

One Newton step gives: error of level n ~ R_n / T_n ~ R_n / m_w with m_w = E[T_n]. So

    E_lin = sqrt(Var R) / m_w.

### 1.3 Variance of R [proved]

Seen from one of its points, the sine-kernel process is again determinantal (Palm measure), with kernel
K0(x,y) = S(x-y) - S(x) S(y), S(x) = sin(pi x)/(pi x). K0 is a projection: K0 = P - |S><S|, where P
projects on frequencies |k| < 1/2 and S = P delta_0 has norm 1. For a projection kernel

    Var sum_j h(y_j) = tr(h^2 K0) - tr(h K0 h K0),         E sum_j h(y_j) = int h (1 - S^2) = 0 (h odd).

Expanding with K0 = P - |S><S|, using P S = S and <S|h|S> = 0:

    Var R = int h^2 - tr(h P h P) + ||P (h S)||^2 - ||(1 - P)(h S)||^2.

In Fourier space hhat(f) = (1 - w(|f|)) / (2 pi i f); tr(h P h P) = int |hhat|^2 max(0, 1 - |f|) df;
(hS)^(k) = int_{k-1/2}^{k+1/2} hhat = [J(k+1/2) - J(|k-1/2|)] / (2 pi i), J(x) = int_0^x (1 - w(f))/f df.
Result, for any weight with w(0) = 1:

    Var R = (1/(2 pi^2)) [ int_0^inf min(f,1) (1 - w(f))^2 / f^2 df
                           + int_0^(1/2) DJ(k)^2 dk - int_(1/2)^inf DJ(k)^2 dk ],
    DJ(k) = J(k + 1/2) - J(|k - 1/2|).

Mean slope: m_w = 2 int w + int s_w' (1 - S^2) = 1 + 2 int_0^inf min(f,1) w(f) df.

    E_lin[w] = sqrt(Var R) / m_w                                   (general-weight formula)

Code: `zv.rmt_curve.QuadForm`, `PLWeight` (piecewise-linear weights; Var R is a quadratic form in the
knot values, the matrix is computed once by Gauss-Legendre quadrature).

### 1.4 Sharp cut: closed form [proved]

Write Q(u) = 2 pi^2 Var R, Li2 = dilogarithm.

    u <= 1/2:       Q = ln(1/u) + 1 - pi^2/6 + 2(1-u) ln(1-u) + 2(1+u) ln(1+u) - Li2(u^2)
    1/2 <= u <= 1:  Q = 3 - pi^2/3 + ln u - 4u - 2u ln u + ln^2 u + 2(1+u) ln(1+u) - 2 Li2(-u)
    u >= 1:         Q = 1/u - 2 + 2(1+u) L - L^2 - 2 Li2(1/(1+u)),   L = ln(1 + 1/u)
    slope:          m = 1 + u^2 (u <= 1),   m = 2u (u >= 1)

    E_lin(u) = sqrt(Q(u) / (2 pi^2)) / m(u)

For u >= 1 the formula simplifies because P h P = 0 (h has no frequencies below u >= 1), so
Var R = int (1 - S^2) h^2 exactly: only the pair density enters, no three-point term. Likewise
Var T = 1/3 for u >= 1.

Code: `Q_sharp`, `var_R_sharp`, `mean_slope_sharp`, `E_lin_sharp`.

### 1.5 Asymptotic laws

Large u [proved for E_lin]:  Q = 1/(6u^2) - 1/(18u^3) + 1/(40u^4) - 1/(75u^5) ...

    E_lin = 1/(4 sqrt(3) pi u^2) * (1 - 1/(6u) + 0.0611/u^2 ...) = 0.045944/u^2 * (1 - 0.1667/u ...)

The Monte Carlo guess of experiment 6c, 0.045/u^2, is the leading term 1/(4 sqrt3 pi) = 0.045944.

Small u [proved for E_lin]:  Q = ln(1/u) + 1 - pi^2/6 + u^2 + u^4/12 ...

    E_lin ~ sqrt( (ln(1/u) + 1 - pi^2/6 + u^2) / (2 pi^2) ) / (1 + u^2)

(logarithmic growth: with almost no primes the error is the logarithmic number variance of the levels).

### 1.6 What linearisation misses: the close-pair correction [argument]

The largest errors come from a level with one close neighbour (distance ~ 1/u). Take the two levels
alone; in the scaled variable z = 2 pi u d the exact crossing zeta = 2 pi u * error solves

    Si(zeta) + Si(zeta - z) = -pi/2,

while linear response gives zeta_lin = -pi H(z), H(z) = 1/2 - Si(z)/pi. Close pairs have density
pi^2 d^2 / 3. Replacing the linear by the exact two-level response:

    E^2 = E_lin^2 (1 + c/u + O(1/u^2)),   c = I/pi,   I = int_0^inf z^2 [zeta(z)^2 - pi^2 H(z)^2] dz

    I = -0.16704 +- 0.00003,  c = -0.05317         (formula.log; integral cut at 4 values of Z, tail added)

    E(u) ~ 0.045944/u^2 * (1 - 0.193/u ...)        (both 1/u terms: -1/6 from E_lin, -0.0266 from pairs)

By-product: two coincident levels are estimated 0.2594/u gaps apart (the recipe cannot merge them).
The claim that everything else is O(1/u^2) is not proved.

"Corrected formula" used in the table: E_lin(u) sqrt(1 + c/u), for u >= 1.

### 1.7 Cluster formula for general weights [argument, checked numerically]

For tapered weights the slope T_n fluctuates strongly and E_lin is poor (see 3.1). Replacement: treat one
neighbour at distance d exactly, all other levels through their mean slope mu(d):
x1(d) = root of g(x) + mu(d) x + 1/2 + g(x - d) = 0, g = s_w - 1/2,
mu(d) = 1 - [lam0 + lam(d) - 2 S(d) nu(d)] / (1 - S(d)^2), and with eta(d) = h(-d)/m

    E_cluster^2 = Var R / m^2 + int rho1 (x1^2 - eta^2) - int int K0(x,y)^2 [x1(x) x1(y) - eta(x) eta(y)],
    rho1 = 1 - S^2.

Code: `cluster_E`. This is a heuristic; it has no error estimate of its own.

---------------------------------------------------------------------------------------------------

## 2. Numerical method

* Recipe: as in exp6c (Fourier modes of the window, crossing of n - 1/2, middle upward crossing within
  +-1.5 gaps, 15 % dropped at each edge, 64 grid points per gap), reimplemented in `zv.rmt_curve.analyse_sample`
  with two changes: (a) the grid crossing is refined with a cubic Hermite step; (b) "band rule": mode m
  stands for the frequency band [(m-1/2)/L, (m+1/2)/L] and gets the share of it below u. The original rule
  (modes m <= floor(uL), linear interpolation) is kept as set `gue2000_floor` and reproduces the old curve
  (0.1922, 0.0916, 0.0542, 0.0392, 0.0183, 0.0104, 0.0069, 0.0049, 0.0028, 0.0018 at the ten old u values).
* Generators: GUE (tridiagonal model, `zv.surrogate.gue_unfolded`, middle third of a 3n matrix) and,
  independently, CUE: eigenvalue angles of Haar unitary matrices (QR of a complex Gaussian matrix with
  phase fix, `cue_unfolded`), which are exactly periodic.
* Error bars: jackknife over samples. Hold-out: bootstrap over blocks of 20 zeros.
* For every level the code also stores R_n and T_n, so the linearised quantity rms(R)/m is measured on the
  same samples.
* Prime sums of the hold-out: non-uniform FFT (Gaussian gridding) instead of the direct sum (3.5e11 sines
  at X = 10^8), because the machine was heavily loaded by other jobs. Check: largest difference to the
  direct sum 3.7e-10 at 120 random grid points; for X = 10^6 the per-zero errors agree with the direct
  version (`holdout_1e6.npz` against `holdout_1e6_nufft.npz`) to 2e-10; the exp6d values are reproduced
  (sharp 0.02764 / 0.01596, a = 0.25: 0.02421 / 0.01339).

---------------------------------------------------------------------------------------------------

## 3. Results

### 3.1 Formula against Monte Carlo (sharp cut)

Monte Carlo: GUE, 200 samples of 8000 levels (1,120,000 levels used). `summary.log`.

      u     E (MC)     +-        E_lin      MC/E_lin   corrected   MC/corrected
     0.10  0.290650  0.000204   0.287785    1.0100
     0.15  0.252480  0.000192   0.248531    1.0159
     0.20  0.220792  0.000189   0.216924    1.0178
     0.25  0.191076  0.000173   0.189970    1.0058
     0.30  0.163567  0.000163   0.166447    0.9827
     0.40  0.119159  0.000124   0.127766    0.9326
     0.50  0.090916  0.000092   0.099249    0.9160
     0.60  0.074067  0.000070   0.079966    0.9262
     0.70  0.062775  0.000050   0.066616    0.9423
     0.80  0.053960  0.000042   0.056488    0.9552
     0.90  0.046351  0.000035   0.047984    0.9660
     1.00  0.039051  0.000029   0.040209    0.9712    0.039125     0.9981
     1.50  0.018221  0.000013   0.018574    0.9810    0.018241     0.9989
     2.00  0.010536  0.000010   0.010671    0.9874    0.010528     1.0008
     3.00  0.004797  0.000005   0.004851    0.9888    0.004808     0.9977
     4.00  0.002742             0.002762    0.9929    0.002743
     5.00  0.001771  0.000002   0.001781    0.9947    0.001771     1.0000
    10.00  0.000450             0.000452

(u = 1.1, 1.25, 1.75, 2.5, 6, 8 are in summary.log.) [numerical]

* The linear formula is within 1.8 % for u <= 0.3 and for u >= 1.5, within 3 % for u >= 1, and up to 8.4 %
  too high around u = 0.5.
* With the close-pair correction the formula is within 0.25 % of the Monte Carlo for all u >= 1.
* Very small u (60 x 8000 levels): MC/E_lin = 0.9929 +- 0.0017 (u = 0.01), 0.9984, 1.0002, 1.0024,
  1.0048 +- 0.0015 (u = 0.07).
* The linearised quantity itself agrees with the formula: rms(R) MC / sqrt(Var R) between 0.9967 and 1.0009
  (GUE 8000, weighted mean 0.9998); CUE 1000 against the exact finite-N value 0.9969 to 1.0007 (mean 0.9994).
  Mean slope / formula between 0.99967 and 1.00055; Var T = 0.3325 for u >= 1 (formula 1/3).
  So the whole difference MC/E_lin in the table is non-linearity, not an error of the variance formula.
* Close-pair coefficient measured from (E m / rms R)^2 - 1 = c/u + d/u^2: c = -0.043 +- 0.003 (GUE 8000 and
  CUE 1000, two-parameter fit), -0.047 +- 0.002 (one-parameter fit, u >= 2), -0.062 +- 0.003 (GUE 2000);
  theory -0.0532. The fit errors ignore the correlation between the u values. So the coefficient is confirmed
  only to about 20 %; the corrected curve itself is confirmed to 0.25 %.

### 3.2 Robustness of the Monte Carlo curve [numerical]

* Sample size and ensemble: E / E(GUE 8000), mean over the 24 values of u: 1.0017 (GUE 2000, 400 samples),
  1.0008 (GUE 500, 800 samples), 1.0000 (CUE 1000, 1000 samples), 1.0005 (CUE 300, 1500 samples; for CUE
  the exactly known finite-N factor of Var R is divided out). Largest single deviations 0.3 to 0.7 %.
* Grid: with 64 points per gap the plain linear interpolation of exp6c is biased low by 0.05 % (u = 1),
  0.2 % (u = 2), 0.46 % (u = 3), 1.3 % (u = 5), 4.2 % (u = 10). The Hermite-refined value is stable: relative
  to 256 points per gap, 32 points per gap give 0.9999 (u = 3) and 0.9992 (u = 5), 128 points give 1.0000;
  the 64 points used for the table lie in between. At u = 10 the 32-point value is 1.2 % low, so the
  64-point value at u = 10 may be a few 0.1 % low.
* Cut rule: the band rule and the floor rule differ only by where the cut sits within one mode spacing 1/L.
  For CUE with integer uN the band rule biases Var R by about -2/N; the table compares CUE with the exact
  finite-N value.
* Multiple crossings inside the +-1.5 window: 0 to 4 per million levels; no level without a crossing.
  The error distribution gets heavier tails with u (kurtosis 2.8 at u = 1, about 8 at u = 10).
* Old curve (12 x 2000 levels): correct within its own errors (about 1 %), slightly low at large u (grid).
* Seed check (`seed_check.log`): eight ranges of 400 GUE-2000 samples. Var R / formula has mean
  0.9994 +- 0.0010 at u = 1 and 1.0010 at u = 3; at u = 3 the scatter between ranges (0.0074) is larger than
  the quoted error per range (0.0044), chi^2 = 20.8 for 7. Not explained. Using the scatter, the mean is
  1.0010 +- 0.0026. Consequence: treat differences below about 0.4 % between 400-sample sets as noise.

Final curve: the Monte Carlo column of 3.1, or equally the corrected formula for u >= 1.

### 3.3 The best weight

Objective: E_cluster (1.7), because E_lin ranks tapers wrongly (E_lin / MC between 1.01 and 1.50 over 60
weight/u_max combinations; E_cluster / MC between 0.990 and 1.025). For tapers the variance formula
itself is checked less sharply than for the sharp cut: rms(R) MC / formula between 0.958 +- 0.018 and
0.998 +- 0.002, all on the low side by up to 2.3 standard errors (one set of 240 samples, the same seeds
that are low for the sharp cut in the seed check; R has heavy tails for tapers). Weights piecewise linear with 10 knots
on [0, u_max]; variants: monotone and ending at zero; monotone with free end value (jump at u_max); no
constraint. `best_weight.json`.

Findings [numerical]:
* The optimum is a smooth dome that ends with a jump: the weight should not go to zero at u_max.
  Removing the monotonicity constraint changes nothing; 20 knots give no further gain.
* Values at f/u_max = 0.1 ... 1.0 (free end):

      u_max 1.2:  0.992 0.966 0.924 0.866 0.795 0.712 0.621 0.522 0.421 0.324
      u_max 1.6:  0.992 0.964 0.920 0.861 0.784 0.691 0.587 0.477 0.365 0.257
      u_max 2.0:  0.993 0.963 0.917 0.854 0.774 0.679 0.569 0.450 0.329 0.213
      u_max 3.0:  0.993 0.961 0.912 0.845 0.760 0.659 0.545 0.414 0.277 0.149

  Forced to end at zero (the form asked for in the task):

      u_max 1.2:  0.992 0.964 0.920 0.859 0.785 0.698 0.610 0.486 0.474 0
      u_max 1.6:  0.992 0.962 0.917 0.854 0.773 0.675 0.572 0.443 0.398 0
      u_max 2.0:  0.992 0.961 0.913 0.847 0.764 0.663 0.551 0.416 0.348 0
      u_max 3.0:  0.992 0.959 0.908 0.837 0.749 0.644 0.526 0.381 0.278 0

  (the optimiser imitates the jump as well as it can with its last piece).
* Two-parameter fit, practically as good: w(r) = 1 - (1 - j) r^p, r = f/u_max = ln n / ln X, with
  (j, p) = (0.298, 1.791), (0.228, 1.852), (0.187, 1.875), (0.130, 1.897) for u_max = 1.2, 1.6, 2, 3.
  Roughly p ~ 1.85 and j ~ 0.37/u_max [guess for other u_max].
* Monte Carlo on GUE (240 x 2000 levels, new seeds): error and gain over the sharp cut

      u_max   sharp     a = 0.25          ends at zero      free end                 power family
      1.2     0.02777   0.02454 (11.7 %)  0.01816 (34.6 %)  0.01711 (38.4 +- 0.2 %)  0.01715
      1.6     0.01613   0.01331 (17.4 %)  0.00961 (40.4 %)  0.00905 (43.9 +- 0.3 %)  0.00909
      2.0     0.01052   0.00845 (19.7 %)  0.00580 (44.9 %)  0.00547 (48.0 %)         0.00549
      3.0     0.00479   0.00361 (24.7 %)  0.00224 (53.3 %)  0.00212 (55.8 +- 0.5 %)  0.00213

### 3.4 Hold-out on real primes

1000 zeros near zero number 10^6; weights fixed before this test (found from random-matrix formulas only).
`holdout.json`, `holdout_table.log`. Errors: block bootstrap.

      X = 10^6 (u_max = 1.2047)      measured            gain over sharp     predicted gain
      sharp cut                      0.02764
      a = 0.25                       0.02421             12.4 +- 5.7 %       11.7 %
      optimised, ends at zero        0.01838             33.5 +- 4.4 %       34.7 %
      optimised, free end            0.01735 +- 0.0014   37.2 +- 4.2 %       38.4 %
      power family                   0.01736

      X = 10^8 (u_max = 1.6063)
      sharp cut                      0.01596
      a = 0.25                       0.01339             16.1 +- 7.5 %       17.4 %
      optimised, ends at zero        0.00981             38.5 +- 6.6 %       40.5 %
      optimised, free end            0.00928 +- 0.0011   41.8 +- 6.5 %       43.9 %
      power family                   0.00932

The predicted gain is confirmed on real primes. In absolute terms the optimised weight with primes up to
10^6 (0.0174) is close to the sharp cut with primes up to 10^8 (0.0160).

Caveat: the optimised weight has a much better typical error but heavier tails. X = 10^8: median |error|
0.00405 against 0.01092 (sharp), 95 % point 0.0128 against 0.031, but largest error 0.086 against 0.054,
kurtosis 34 against 2.9. The rare large errors sit at close pairs of zeros.

### 3.5 Low zeros (Task 4)

Explanation tested: the pair correlation of the zeros at finite height differs from the GUE limit
(Bogomolny-Keating formula, `bk_pair_correlation`); feed it into the formula of section 1.
Decomposition: Var R = int R2 h^2 (diagonal, pair term) + off-diagonal term.
`low_zeros.json`, `low_zeros.log`, `low_zeros_tapers.log`, aggregates in `summary.log`.
Seven windows of true zeros (101-1000 ... 80001-99000, and 1000 zeros near 10^6), u = 0.25 ... 3.

* Pair term: measured change relative to GUE = (1.009 +- 0.027) x Bogomolny-Keating prediction, 49 points
  (chi^2 71 against slope 1). The pair term behaves as predicted. [numerical]
* u >= 1.5 (where the formula contains only the pair term): E_zeros / E_GUE measured 0.959 +- 0.005,
  predicted 0.951; chi^2 52 for 21 points against the prediction, 208 against "no effect". Explained in
  size and trend, not perfectly within the error bars. [numerical]
* u <= 1: not explained. Measured 0.972, predicted 0.947 (pair term only; chi^2 343 for 28). At u = 1 the
  zeros are not better than GUE at all (1.003 on average), although the pair term is lower as predicted:
  the off-diagonal term (which involves three-point statistics) compensates. Adding the remaining two-point
  term makes it worse (chi^2 509). The three-point function of the zeros at finite height was not computed.
* Tapered weights (the 10 to 30 % cases of F6.13/F6.16): prediction = pair term of the cluster formula with
  R2_BK in place of 1 - S^2. Zeros 101-1000, mean over u_max = 1.6, 2, 3: measured / predicted =
  0.947 / 0.931 (sharp), 0.841 / 0.820 (a = 0.5), 0.770 / 0.787 (a = 0.25), 0.700 / 0.736 (optimised
  weight); zeros 80001-99000: 0.977 / 0.972, 0.955 / 0.933, 0.969 / 0.922, 0.986 / 0.912.
  All 72 cases: chi^2 166 against the prediction, 1029 against "no effect". So the size of the deficit and
  the fact that tapers show it more strongly are reproduced; the detailed height dependence is not (window
  9001-11000 is far below, the two highest windows are above the prediction).
* Control: the same code on GUE levels gives ratios 0.997 to 1.011.

Reading [guess]: low zeros repel each other more than GUE levels at short distance (the finite-height
correction to the pair correlation), and close pairs are what limits the recipe, most of all for tapers.

---------------------------------------------------------------------------------------------------

## 4. Checks

1. Closed form against quadrature of its pieces: 3e-15; against the general-weight code: 5e-13.
2. Independent route: exact finite-N formula for the circular ensemble as Fourier sums against brute-force
   real-space quadrature of tr(h^2 K0) - tr(h K0 h K0): e.g. N = 40, M = 20: 0.0147996903 against
   0.0147996755 (extrapolated); the finite-N values tend to the closed form (ratio 0.9992 at N = 40,
   0.9998 at N = 80). The same for tapered weights (`taper_check.log`: a = 0.25, a = 0, both optimised
   weights, u_max = 1.6 and 3): Fourier sums and real-space quadrature agree to 3e-8 to 6e-8 (relative
   2e-5 to 4e-4, the accuracy of the quadrature), and finite N / infinite-N formula = 1.00000 at N = 800
   for continuous weights, 0.9998 to 0.9999 at N = 3200 for the weights with a jump (1/N approach).
3. Monte Carlo of the linearised quantity (3.1): 0.1 % agreement, two ensembles.
4. Reproduction of old numbers: exp6c curve (set gue2000_floor), exp6d real-prime errors (2.).
5. Two generators (GUE, CUE), three sample sizes, five grids, two cut rules (3.2).
6. Weight optimum: three constraint variants, 10 and 20 knots, a two-parameter family, fresh seeds for the
   Monte Carlo, then real primes.

## 5. Not verified / limits

* The O(1/u) close-pair coefficient is an argument, not a proof; measured only to about 20 %.
* The cluster formula is a heuristic. It is worse than the linear formula for the sharp cut below
  u = 0.75 (-5 % at 0.5, -8 % at 0.25); use E_lin there. No formula here is better than 8 % for
  0.3 < u < 1 with the sharp cut; the Monte Carlo table is the reference in that range.
* The optimum was searched with a local optimiser on a heuristic objective; "best" means best found among
  piecewise-linear weights with 10 or 20 knots, for the rms error only. A criterion that punishes large
  errors would give a different weight (heavier tails, 3.4).
* Hold-out: one height, 1000 zeros, two values of X; the gains carry +-4 to 7 %. u_max = 2 and 3 were not
  tested on real primes (would need X = 10^10 and more at this height, or lower zeros).
* Seed scatter at u = 3 (3.2) unexplained. For strongly tapered weights the Monte Carlo confirms the
  variance formula only to 1 to 2 % (3.3); the sharper confirmation for tapers is the quadrature check
  (section 4, item 2), not the Monte Carlo.
* Task 4: the Bogomolny-Keating formula is itself a conjecture and is used here at low heights; only
  two-point information was used; u <= 1 is not explained.
* No literature search was possible (no network): whether the closed form of 1.4 is already published is
  not known to me.

## 6. What went wrong on the way

* `mpmath` has no polynomial fit; the series coefficients are now taken with `mp.taylor`.
* The linear formula with the mean slope fails for tapers (20 to 50 % too high, wrong ranking). The cluster
  formula was built for that reason.
* A column "rms(R/T)" blew up because the slope T can be close to zero; replaced by E m / rms(R).
* The half-weight boundary mode biases Var R for CUE by about -2/N; fixed by comparing with the exact
  finite-N value.
* Machine load about 70 from other jobs: pool reduced to 4 processes; X = 10^8 done by non-uniform FFT.
* First version of the low-zero test counted the whole off-diagonal term as three-point; the second
  version separates the two-point part (`low_zeros_first_version.log` is kept).
* `seed_check.log` was produced by a scratch copy of `exp13_seed_check.py` (same code).

## 7. Files

Library: `src/zv/rmt_curve.py`.
Scripts: `experiments/exp13_formula.py`, `exp13_montecarlo.py`, `exp13_best_weight.py`,
`exp13_holdout_primes.py`, `exp13_low_zeros.py`, `exp13_seed_check.py`, `exp13_taper_check.py`,
`exp13_summary.py`,
`exp13_figures.py`.
Results (this folder): `formula.json/.log`; `mc_*.npz/.log`, `montecarlo.json/.log`, `run_mc.sh`;
`best_weight.json`, `best_weight_after_optimise.json`, `best_weight_optimise.log`, `best_weight_refine.log`,
`best_weight_mc.json/.log`; `holdout_1e6*.npz/.log`, `holdout_1e8.npz/.log`, `holdout.json`,
`holdout_table.log`; `low_zeros.json/.log`, `low_zeros_tapers.json/.log`; `seed_check.log`; `taper_check.json/.log`;
`summary.json/.log`.
Figures: `fig1_formula_vs_mc.png` (curve, formula, what the formula misses), `fig2_best_weight.png`
(weights and hold-out), `fig3_low_zeros.png` (low zeros against the pair-correlation prediction).
