# Experiment 12 ("Dig C"): the second-order part of the valley

All numbers below come from the scripts `experiments/exp12*.py` and are stored in this folder
(json + log). `summary.log` / `summary.json` collect the tables.

## 1. Question

To first order the wiggle of the valley is a sum of waves, one per level,

    W1(x) = sum_n 2 delta_n sin(theta_n(x)),   theta_n = pi N_s(E_n) - 2 Phi_n(x),   delta_n = level - smooth level.

Three things were left unexplained (F5.8 combination bumps, F7.9 slow drift, F10.x "the coarse part is
second order"). Questions: (1) how big is the residual R = W_true - W1, how does it scale, where does it
live; (2) is there a second-order formula, and does it work for zeta and for a control; (3) are the
combination bumps second-order mixing, with heights given by products of prime amplitudes; (4) is the
drift the non-oscillating second-order term, and does it stop.

## 2. Method

### 2.1 Measuring the orders directly (exp12a)

Levels E_n(eps) = E_ref,n + eps * delta_n. Valleys are built (dressing construction, same builder and
grid rule as Experiment 7) for eps = 0, +-0.15, +-0.30 and 1 on one grid. Then

    V(eps) = V(0) + eps W1 + eps^2 W2 + eps^3 W3 + eps^4 W4 + ...
    W1 = (4 odd(e1) - odd(e2)) / 3,   odd(e)  = (V(e) - V(-e)) / 2e
    W2 = (4 even(e1) - even(e2)) / 3, even(e) = (V(e) + V(-e) - 2 V(0)) / 2e^2
    W3, W4 from the same two pairs (Richardson).

This measures W1, W2, W3, W4 without any theory. "full" = V(1) - V(0).

### 2.2 What theory says about W2 (exact part)

Perturbation theory for the level n of V(0) + eps W1 + eps^2 W2:

    E_n(eps) = E_ref,n + eps <n|W1|n> + eps^2 ( <n|W2|n> - sum_{m != n} <n|W1|m>^2 / (E_m - E_n) ) + ...

The levels are exactly linear in eps, so

    <n|W1|n> = delta_n                                           (first order)
    <n|W2|n> = d_n := sum_{m != n} <n|W1|m>^2 / (E_m - E_n)      (second order: cancels level repulsion)

A valley of this family is fixed by its levels, and the map "level moments -> valley" is the same linear
map at every order:  W_j(x) = sum_n (moment_j)_n K_n(x), with one kernel K_n per level (dual to psi_n^2).
So **the second-order part is the first-order law again, with the level shifts delta_n replaced by the
second-order amplitudes d_n**:

    W2(x) = sum_n d_n K_n(x),      K_n = d g_n / dx,   g_n = cos(theta_n) / k_n  (inside),  1/kappa_n (outside)

K_n = 2 sin(theta_n) + (small term); the form used in the code is uniform through the turning point
(Airy: g = 2 pi sqrt(zeta) Ai(-zeta) Bi(-zeta) / k). Checks (N <= 2000, sinc-DVR eigenfunctions): moments
of the measured W1 equal delta_n, moments of the measured W2 equal the perturbation sum (section 4).

### 2.3 The formula for d_n (approximate part)

Matrix elements: the wave of level l, 2 delta_l sin(theta_l), couples the levels n and m only when
l is half-way, l = (n+m)/2, and then <n|W1|m> = +- delta_l (each wave is a Bragg mirror for one pair).
Inserted in d_n:

    d_n = sum_{l != n} F(n,l) delta_l^2 / (2 (E_l - E_n))                    ("the formula")

F = 1 for l > n. For l < n the wave of level l lives only inside the turning point of level l, and
F(n,l) = fraction of its period that level n spends there (classical time fraction). Without F the
formula is called H in the files, with F it is called F. No number is fitted.

Meaning: every level is pushed up by the ripples of the levels above it and down by those below
(level repulsion, to second order), and the valley has to undo this.

### 2.4 Consequences that are tested

Drift. For a level n far below the new levels l, d_n grows by sum delta_l^2 / (2 (E_l - E_n)) when the
levels N1 < l <= N2 are added. Near the centre the blurred valley rises by about

    drift(N1 -> N2) = sum_{N1 < l <= N2} delta_l^2 / (2 E_l)                 ("simple formula")

Product rule. Write pi * density * delta = sum over prime powers n of A1(n) sin(E ln n),
A1(p^a) = 1 / (a p^(a/2)). Then delta^2 contains cos of sum and difference frequencies, and the sum
over l in the formula is a Hilbert transform, which turns cos into -+ sin:

    pi * density * d  contains   + (1/2) A1(n1) A1(n2) sin(E (ln n1 + ln n2))
                                 - (1/2) A1(n1) A1(n2) sin(E (ln n2 - ln n1))
                                 + (1/4) A1(n)^2 sin(2 E ln n)

So second order puts lines at tau = ln p + ln q and |ln p - ln q| with amplitude (1/2) x product of the
two prime amplitudes, opposite signs for sum and difference.

### 2.5 Stored valleys (exp12b, exp12c, exp12d)

exp12b: R = W_true - W1 for the stored valleys of Experiment 7, and the prediction W2 = sum d_n K_n.
exp12c: (i) second-order amplitude of each level read from the valley, m_n - delta_n with
m_n = integral of W_true psi_n^2 (uniform WKB psi_n^2), Fourier-analysed at the combination frequencies;
(ii) travel-time spectra (estimator of Experiment 5) of W_true, W1, R, W2.
exp12d: mean of the blurred difference of valleys with N1 and N2 levels against the formula.

### 2.6 Controls and decisions taken

* **picket** (evenly spaced levels, delta = 0): everything second order must vanish.
* **transplant** (zeros 50,001+ moved down). Its level count is offset by a constant +0.15 levels
  (the first level is pinned). This is a slow shift 0.15/density, not a ripple; it is put into the
  reference (Wu-Sprung valley with the bottom moved from 9.74 to 11.54, closed form). Without this the
  formula fails for the transplant (see section 6).
* **random-matrix levels**. The raw lists of Experiment 7 have a large slow part in the level shifts
  (mean about 0.7, rms about 0.9 level spacings of slow wandering). For these an expansion around the
  smooth valley does not converge (W2, W3, W4 equally large) and neither the plain law nor the formula
  works (section 6). The control used instead is **guefast**: smooth level + fast part of the
  random-matrix shifts (slow part = Gaussian low-pass in energy with cut-off frequency 0.25, removed
  from the levels themselves before building).
* A constant shift of all levels is an exact symmetry (valley + constant); the mean shift always goes
  into the reference.
* eps = 0.15 and 0.30; blur widths 0, 0.05, 0.1, 0.2; windows x 2-10, 10-30, 30-60 and 0.1-0.5 of the
  turning point. At most 4 threads.

## 3. Results

Numbers are for zeta zeros unless a control is named. "rd" = rms of (level shift x level density):
zeta 0.25-0.28, guefast 0.29-0.33, transplant 0.31. "Share" = 1 - (mean square of the misfit) / (mean
square of the target).

### 3.1 The first-order law itself is exact as a linear law (exp12a)

Measured W1 against the law, N = 500 to 5,000: correlation 0.9998-1.0000 unblurred (plain law) and
0.9994-1.0000 blurred (uniform law; left-over 0.03 of 5.0 at blur 0.05). The plain law is better
unblurred, the uniform law better blurred (plain law at blur 0.2: 0.994-0.999).
So the known misfit of the first-order law (F5.1, F10.3) is not an error of the law. It is
non-linear in the level shifts.

### 3.2 Question 1: the residual R = W_true - W1 (exp12b, stored valleys)

Zeta, rms R / rms W in percent (mean R in brackets):

    N        x 2-10, blur 0   blur 0.05      blur 0.2       x 10-30, blur 0   blur 0.05   blur 0.2
    500      16.4 (+0.207)    20.4           61.7 (+0.189)   29.7              35.2        87.8
    2,000    10.9 (+0.253)    20.3           66.3 (+0.236)   22.0              34.4        90.7
    10,000    6.7 (+0.295)    20.5           71.3 (+0.277)   14.3              34.4        94.7
    20,000    5.3 (+0.313)    20.6           73.4 (+0.294)   11.6              34.4        96.3
    50,000    3.8 (+0.332)    20.7           76.0 (+0.314)    8.7              34.4        98.5

* At a fixed place and no blur the absolute size of R hardly changes with N (rms 1.97 -> 2.47 at
  x 2-10 from N = 500 to 50,000) while the wiggle grows (12 -> 64): the ratio falls.
* At a fixed place and a fixed blur everything has converged in N: R is 20.5 % of W at blur 0.05
  (x 2-10) for every N. Only the mean of R keeps rising (the drift, 3.5).
* More blur, larger share: at blur 0.2 the residual is 62-76 % of what is left near the centre and
  88-98 % at x 10-30. The coarse part of the valley is almost entirely beyond first order.
* Where: R / W rises steadily from the centre to the edge and depends mainly on x / x_turn.
  Unblurred, in ten bins from 0.02 to 0.85 of the turning point:
  N = 500: 0.12 0.15 0.20 0.23 0.26 0.24 0.35 0.34 0.37 0.48;
  N = 50,000: 0.12 0.21 0.27 0.32 0.36 0.40 0.44 0.46 0.49 0.52.
* Order by order (exp12a, N = 5,000, x 10-30): rms of W1, W2, W3, W4 = 26.9, 3.29, 3.56, 1.11
  unblurred; 4.76, 1.43, 1.24, 0.73 at blur 0.05; 0.104, 0.315, 0.263, 0.228 at blur 0.2.
  **Third order is as large as second order, fourth is a third to two thirds of it.** The series in
  the level shifts converges slowly (rd is about 0.27, the phase shift pi x rd about 0.85).
  Everything beyond first order has rms 4.88 (unblurred); after removing the measured W2: 3.70;
  W2 + W3: 0.99; W2 + W3 + W4: 0.79.
* Controls: picket R is the numerical floor only (rms 0.016 at blur 0.05, mean -0.015 at x 2-10,
  the same for N = 500, 2,000, 10,000). guefast behaves like zeta with larger numbers (beyond first
  order 3.09 of 5.81 at blur 0.05, x 10-30, N = 5,000).

### 3.3 Question 2: the second-order formula

(a) The structure "W2 = first-order law applied to second-order amplitudes" is confirmed essentially
exactly. With the exact second-order level shifts (sinc-DVR perturbation sum, N = 500, 1,000, 2,000)
put through the kernel, the measured W2 is reproduced with correlation 0.99996-0.999998 at blur
0.05 and 0.2 (unblurred 0.976-0.995: the kernel has about 1 % amplitude error in the finest ripples).
Moments of the measured W1 equal delta_n to rms 1e-4, moments of W2 equal the perturbation sum.

(b) The formula for d_n against the exact second-order level shifts (all levels below 0.8 N):

    kind, N            correlation   rms difference / rms   mean difference (without F)
    zeta 500           0.985         0.022 / 0.158          -0.016  (-0.093)
    zeta 1,000         0.990         0.017 / 0.151          -0.011  (-0.088)
    zeta 2,000         0.993         0.013 / 0.144          -0.007  (-0.082)
    transplant 2,000   0.978         0.036 / 0.195          +0.006  (-0.113)
    guefast 2,000      0.979         0.036 / 0.209          +0.003  (-0.107)

The orbit-fraction factor F removes a uniform offset of about -0.09; it does not change the
correlation. For the lowest 10 levels the formula is poor (the semiclassical argument fails there):
mean second-order shift exact / formula = 0.33 / 0.23, 0.35 / 0.26, 0.37 / 0.28 for zeta
N = 500, 1,000, 2,000 (too small), 0.40 / 0.58 for the transplant N = 2,000 (too large).

(c) The formula for the valley, against the measured W2 (correlation / share):

    zeta       x 2-10: blur 0   0.05         0.2          x 10-30: blur 0   0.05         0.2          x 30-60, blur 0.05
    N = 500    0.946/0.897     0.976/0.952  0.975/0.964  0.991/0.981       0.996/0.991  0.996/0.990  -
    N = 2,000  0.943/0.892     0.975/0.950  0.970/0.967  0.989/0.979       0.995/0.989  0.995/0.991  0.998/0.997
    N = 5,000  0.937/0.881     0.970/0.943  0.965/0.966  0.988/0.975       0.994/0.988  0.995/0.989  0.998/0.996
    guefast
    N = 5,000  0.927/0.863     0.958/0.914  0.958/0.897  0.983/0.966       0.986/0.971  0.977/0.950  0.994/0.987
    transplant
    N = 2,000  0.912/0.833     0.913/0.836  0.904/0.833  0.983/0.966       0.979/0.958  0.975/0.950  0.996/0.991

Mean of W2 (blur 0.2, x 2-10), measured / formula: N = 500: 0.188 / 0.173; 1,000: 0.212 / 0.201;
2,000: 0.232 / 0.227; 5,000: 0.257 / 0.260. No fitted number anywhere.

(d) What the formula does for the residual of the stored zeta valleys (exp12b). Correlation of R
with the prediction / reduction of rms R:

    blur      x 2-10                x 10-30
    0         0.46-0.52 /  9-15 %   0.57-0.61 / 18-21 %
    0.05      0.68-0.70 / 28-32 %   0.71-0.73 / 29-31 %
    0.2       0.79-0.81 / 50-58 %   0.78      / 37-44 %

Share of the wiggle explained, first order alone -> with the second-order formula (N = 50,000):
blur 0.05: 0.957 -> 0.980 (x 2-10), 0.882 -> 0.944 (x 10-30); blur 0.2: 0.423 -> 0.897 (x 2-10),
0.031 -> 0.696 (x 10-30).
With second order the shares are the same within 0.01 for N = 2,000 to 50,000.
Transplant (N = 500 to 50,000, the same numbers at every N): correlation of R with the prediction
0.56 / 0.70 (blur 0.05) and 0.50 / 0.79 (blur 0.2) at x 2-10 / x 10-30; share of the wiggle
0.80 -> 0.87 and 0.76 -> 0.88 (blur 0.05), 0.63 -> 0.73 and 0.47 -> 0.80 (blur 0.2).
The formula cannot do better than the measured W2 itself, which is 37-55 % of the mean square of
"everything beyond first order" at blur 0 and 0.05 and 37-85 % at blur 0.2 (rest: third and fourth
order, 3.2).

(e) Pair terms (observation, not derived). What the formula leaves over in W2 follows the cross
part of G^2, G = sum delta_n g_n (cross part = G^2 minus the squares). Zeta, N = 500 to 5,000:
correlation 0.75-0.81 unblurred and 0.86-0.92 at blur 0.05, fitted coefficient 0.86-1.01. Adding it
with the fitted coefficient lifts the share of W2 explained from 0.88-0.90 to 0.96 (x 2-10,
unblurred) and from 0.988-0.991 to 0.998 (x 10-30, blur 0.05). At blur 0.2 the coefficient drops to
0.4-0.5, and the mean of the cross part (about -0.5) is not in W2. So the formula is a "squares
only" (diagonal) approximation and pair terms are the next piece; a closed form was found only for
the coarse rise (3.5).

(f) Matrix model (levels = eigenvalues of diag(E) + a_((n+m)/2), same Bragg approximation, solved
exactly): second-order coefficients correlate 0.99 with the exact ones, third order 0.79, fourth
0.92 (zeta). In the valley it explains 0.78-0.91 of everything beyond first order at x 10-30
(N = 500) but only 0.3 near the centre unblurred, and the solver failed at N = 1,000. Not pursued.

### 3.4 Question 3: the combination bumps (exp12c, N = 50,000)

(a) Level by level. The second-order amplitude of each level, m_n - delta_n, was read from the
stored valley for the levels 5,000 to 30,000 and projected on sin(E tau) at 142 frequencies
tau = ln n1 +- ln n2 that are not prime powers. Noise level of one line: 0.002.

    line        tau     product rule   refined rule   measured   formula   in the shifts (rule x tau u / measured)
    ln3 - ln2   0.405   -0.204         -0.183         -0.134     -0.180    -0.021 / -0.021
    ln2 + ln3   1.792   +0.204         +0.110         +0.069     +0.078    +0.094 / +0.083
    ln5 - ln2   0.916   -0.158         -0.121         -0.102     -0.120    -0.037 / -0.037
    ln2 + ln5   2.303   +0.158         +0.065         +0.038     +0.040    +0.093 / +0.081
    ln7 - ln2   1.253   -0.134         -0.091         -0.077     -0.089    -0.043 / -0.043
    ln2 + ln7   2.639   +0.134         +0.043         +0.024     +0.024    +0.090 / +0.077
    ln5 - ln3   0.511   -0.129         -0.112         -0.099     -0.108    -0.017 / -0.016
    ln3 + ln5   2.708   +0.129         +0.040         +0.023     +0.022    +0.090 / +0.078

* Signs are as predicted for every strong line: sums positive, differences negative.
* The plain product rule is too large (slope 0.42, correlation 0.83). Reason: the sum over discrete
  levels is not a continuous Hilbert transform. For a line at frequency tau it gives the factor
  (1 - tau u), u = 1 / (pi x level density) (= 0.256 here). The missing part, rule x tau u, is in the
  level shifts themselves (the prime sum is evaluated at the shifted level), so it is already in
  the first-order law. **Refined rule: valley part = +-(1/2) A1 A1' (1 - tau u); shift part =
  +-(1/2) A1 A1' tau u; the two add up to the plain product rule.**
* Over the 142 lines: shifts against rule x tau u: correlation 0.994, slope 0.92. Formula against
  rule x (1 - tau u): 0.985, slope 0.90. Measured valley part against rule x (1 - tau u): 0.952,
  slope 0.77. Measured against formula: 0.960, slope 0.85. Total against the plain rule: 0.979,
  slope 0.83.
* So the heights do follow the product of the two prime amplitudes (about 1/sqrt(pq)), times a known
  factor, and the measured lines are 15-25 % weaker than predicted (third and higher order are in
  m_n - delta_n too; not separated).
* Consequence: difference lines are several times stronger than sum lines in the valley's
  second-order part (factor 1 - tau u is 0.9 at ln 3/2 but 0.54 at ln 6). This is why F5.8 saw
  ln3-ln2, ln5-ln2, ln7-ln2 most clearly.
* Controls: transplant correlation -0.04 with the rule (rms line amplitude 0.006), random-matrix
  levels +0.18 (rms 0.019; zeta 0.028). No combination lines at these positions.
* At the primes themselves second order lowers the wave: at ln 2 by -0.088 of 0.685 (13 %), ln 3
  -0.078 of 0.555, ln 5 -0.062 of 0.425, ln 7 -0.048 of 0.355 (formula: -0.138, -0.102, -0.076,
  -0.062). The prime ridges of the true valley are lower than the first-order law says
  (travel-time spectrum: 8.8 against 10.7 at ln 2).

(b) Travel-time spectrum (estimator of Experiment 5; unit = median of the true zeta spectrum).

    line        true    first-order law   residual R   formula W2   left over
    ln3 - ln2   0.42    0.006             0.34         0.43         0.10
    ln5 - ln2   0.85    0.05              0.53         0.51         0.12
    ln7 - ln2   0.86    0.09              0.42         0.44         0.13
    ln5 - ln3   0.36    0.005             0.29         0.22         0.07
    ln 6        2.03    0.51              0.61         0.55         0.22
    ln 10       1.79    0.71              0.36         0.25         0.15

* The whole residual spectrum against the whole formula spectrum, 196 bins between tau 0.2 and 3.3
  with the prime powers cut out: correlation 0.93 (0.91 below ln 2). Peak heights at 45 combination
  lines: correlation 0.86, slope 1.19. Mean power: residual 0.225, formula 0.150, left over 0.091.
* Below ln 2 the first-order law has nothing (0.002 of a median); the true valley has 0.17, the
  residual 0.15, the formula 0.11. The bumps below ln 2 are purely second order.
* The random-matrix valley is flat at all these positions (0.97-1.24 of its own median), the
  transplant shows no pattern there.

### 3.5 Question 4: the drift (exp12d, exp12e)

Measured rise of the blurred valley (x 2-10, blur 0.2; blur 0.05 gives the same to 0.001) per step:

    step                zeta: measured   squares only   pair terms kept   one-number law
    500 -> 1,000        +0.0258          +0.0270        +0.0239           +0.0234
    1,000 -> 2,000      +0.0202          +0.0256        +0.0192           +0.0216
    2,000 -> 5,000      +0.0253          +0.0323        +0.0248           +0.0261
    5,000 -> 10,000     +0.0160          +0.0235        +0.0162           +0.0181
    10,000 -> 20,000    +0.0163          +0.0228        +0.0159           +0.0169
    20,000 -> 50,000    +0.0203          +0.0292        +0.0198           +0.0207
    50,000 -> 100,000   +0.0137          +0.0214        +0.0140           +0.0146

The last line was computed on 4 December with the 100,000-level valley of Experiment 7, after the
law and the number P had been fixed on the steps up to 50,000: it is a test, not a fit.

* "Squares only" is the simple formula sum delta_l^2 / (2 E_l) (and the formula of 3.3, which gives
  the same to 0.002). Right sign and size, but about a third too large (measured / predicted 0.75 on average).
* "Pair terms kept": rise = blur[(sum over the new levels of delta_l g_l)^2]. This is the exact
  second-order effect of fast ripples on slow waves (the fast ripple acts as the potential -G^2, and
  the valley cancels it). Measured / predicted = 1.02 on average, every step within 8 %.
  No fitted number.
* Controls. Picket: -0.0001 and 0.0000 (no drift). Transplant: +0.047, +0.040, +0.038 measured against
  +0.045, +0.040, +0.037 (ratio 1.03; squares only 0.66). guefast: +0.027, +0.034, +0.027, +0.018,
  +0.019 against +0.025, +0.031, +0.026, +0.017, +0.019 (ratio 1.05; squares only 0.71). The raw
  random-matrix valleys drift by the same amounts as guefast (+0.026, +0.034, +0.027, +0.018, +0.019).
  So the drift is not special to zeta: any ripple does it, and it is the same law.
* It is the second-order term: mean of the measured W2 (exp12a) rises by +0.024, +0.020, +0.025 for
  N = 500 -> 1,000 -> 2,000 -> 5,000, the means of W3 (-0.02) and W4 (+0.03) do not move.
* Absolute height (mean of the blurred wiggle, x 2-10): 0.184, 0.209, 0.230, 0.255, 0.271, 0.287,
  0.307, 0.321 for N = 500 ... 50,000, 100,000.

How far. Near the centre the new waves alternate in sign from level to level, so the mean of
(sum delta_l g_l)^2 is  sum_l P / (2 density_l^2 E_l), where P is the power of u_n = density x shift
at the alternating frequency (P = sum_j C(j) (-1)^j, C = correlation of u_n and u_(n+j)); "squares
only" has C(0) instead of P. Measured on 100,000 zeros (blocks of 200 levels, Hann window):

    levels             mean square of u   P               P / mean square
    3,000-10,000       0.087              0.055 +- 0.010   0.64
    10,000-30,000      0.094              0.065 +- 0.008   0.69
    30,000-100,000     0.099              0.068 +- 0.005   0.68

The mean square of u grows slowly (as known, like ln ln E); P does not grow visibly. With P constant
the rise is  P pi ln ln(E / 2 pi) + constant ("one-number law", P = 0.068: last column above;
the constant implied by each measured step is 0.075, 0.064, 0.066, 0.060, 0.066, 0.067, 0.064).
Then there is no limit, but the growth is extremely slow: after N = 50,000 (height 0.31) the law
gives +0.06 by N = 10^6, +0.15 by 10^9, +0.22 by 10^12, +0.36 by 10^22, +0.70 by 10^100
(kapitza_N50000_run.json; counted from N = 100,000: +0.04, +0.14, +0.21, +0.35, +0.68); per doubling
of N: 0.014 at 10^6, 0.006 at 10^12, 0.003 at 10^22. (Squares only, with the known ln ln growth of
the mean square, would give more: +0.09 by 10^6, +0.40 by 10^12, +0.74 by 10^22; exp12d.)

### 3.6 Comparison with Experiment 7b (F7b.2, F7b.14, new F5.8)

* Drift (F7b.2: 0.18 at N = 500, 0.31 at N = 50,000; per doubling 0.026, 0.020, 0.019, 0.016, 0.016,
  0.015). Agreement: the heights here are 0.184 and 0.307, and the rises per step divided by the
  number of doublings are 0.0258, 0.0202, 0.0191, 0.0160, 0.0163, 0.0154 (the per-doubling figures
  for the two steps of a factor 2.5 are not printed by a script; they are the step values above
  divided by 1.32). New here: the law behind it (3.5), the controls, the step to 100,000 (+0.0137,
  that is 0.014 per doubling), and the statement that the first-order law has no such term is
  confirmed (first-order part of the mean: -0.003, constant in N).
* Region below ln 2 (F5.8: 0.15-0.17 of the median in the full spectrum, 0.002 in the one-wave sum,
  0.12-0.15 in the rest). Agreement: 0.173, 0.002, 0.149 here; the formula gives 0.113.
* Which bumps are real (F5.8: only ln3 - ln2 and ln5 - ln2 stand out of their local background;
  ln 6, ln7 - ln2, ln7 - ln5 at the edge; ln5 - ln3, ln7 - ln3, ln 10, ln 14, ln 15 show nothing).
  Partly different, and the reason is the method. A bump test against the local background of the
  spectrum cannot see most of them, because the second-order lines are dense and the background is
  made of other lines (the same problem appeared here, section 6). The level-by-level projection
  has a noise of 0.002 per line and finds ln5 - ln3 at -0.099, ln7 - ln2 at -0.077, ln7 - ln3 at
  -0.057, ln 6 at +0.069, ln 10 at +0.038, ln 14 at +0.024, ln 15 at +0.023, all with the predicted
  sign and close to the formula. So these lines are there as amplitudes of the levels, although
  they do not stand out as bumps of the spectrum. Agreement: ln3 - ln2 and ln5 - ln2 are the two
  strongest lines here too (-0.134, -0.102), and the sum lines (ln 10, ln 14, ln 15) are weak in the
  valley's second-order part because of the factor (1 - tau u); most of their strength is in the
  level shifts themselves, that is in the first-order law. Not checked here: ln7 - ln5 and
  ln4 - ln3 individually in the spectrum (they are among the 142 lines of the projection:
  ln7 - ln5 measured -0.079 against -0.072 from the formula, table in bumps.log).
* First-order share near the centre (F7b.4: 0.973 ... 0.999 for x 2-10): the same numbers here
  (0.973, 0.988, 0.996, 0.997, 0.999 for N = 500, 2,000, 10,000, 20,000, 50,000, unblurred).

## 4. Checks

* Step size of the order separation (exp12f): a second run with eps = +-0.10, +-0.20 instead of
  +-0.15, +-0.30 (N = 500 and 1,000) gives the same W1 and W2 (rms difference 0.0001-0.001 of
  0.3-15, correlation 1.00000) and W3, W4 to 1-5 % (correlation 0.9998-0.99998).
* Grid: V(eps = 1) of exp12a against the stored valleys of Experiment 7: rms difference 0.003-0.014
  for a wiggle of rms 11-28 (N = 500 to 5,000; for N <= 2,000 exp12a uses half the grid step).
* Kernel (exp12f): a constant shift of all levels must move the valley by that constant, so all
  kernels must add up to 1. N = 2,000, x from 2 to 0.8 of the turning point: mean 1.0002, rms
  deviation 0.015 at blur 0.05 (unblurred there is a ripple of rms 1.4 at the cut-off wavelength
  of the last level; the plain wave law gives a mean of 8.6 instead of 1). Also: moments of the
  measured W1 equal delta_n (rms 1e-4 to 4e-4, sinc-DVR), W2 rebuilt from exact level shifts (3.3 a).
* Level moments read with the uniform WKB psi_n^2 (the tool of exp12c) against the exact sinc-DVR
  ones (exp12f, N = 500, 1,000, 2,000): moments of W2 differ by rms 0.0004-0.0005 of 0.14-0.16,
  moments of W1 by 0.002-0.004 of 0.34-0.40.
* Controls are listed with each result: picket (nothing), transplant and guefast (same laws, no
  prime combination lines), raw random-matrix valleys (same drift).
* Cut grids (exp12d, exp12e use x <= 45 and x <= 22): the phase of the waves is then counted
  from the centre. Against the full grid at N = 2,000 (exp12f): rms difference 0.09 of 19.0 for the
  first-order field and 0.015 of 2.83 for the second-order field (correlation 0.99999).

## 5. What was not verified, and limits

* The formula for d_n is a "squares only" approximation. Pair terms exist (3.3 e) and are derived
  only for the coarse rise near the centre (3.5). A complete second-order formula with pair terms
  for the fine structure was not found.
* Third and fourth order are as large as second order. No formula for them was tested apart from
  the matrix model, which was not convincing. So the first-order law plus the second-order formula
  explains only part of R (3.3 d). The expansion in the level shifts is not a good one: a
  resummed form would be needed.
* The measured combination lines are 15-25 % below the refined rule; the formula is 10 % below.
  Not explained (higher orders are in the measured amplitude).
* "The drift never stops" rests on P staying constant above level 100,000. P was measured with
  errors of 7-18 % on three ranges of levels; a slow change cannot be excluded. Random-matrix
  theory suggests a constant (the alternating frequency is half the Heisenberg time, where the
  spectrum of the fluctuations is universal), but this was not checked against a formula.
* The drift law was tested near the centre (x 2-10, and x 10-20 where it is within 10 % for
  N >= 5,000 but 20 % low for the step 500 -> 1,000).
* Random-matrix control: only with the slow part of the shifts removed (guefast, one list, cut-off
  0.25). Other cut-offs and other seeds were not run. The raw lists were not explained beyond the
  drift.
* One zeta list, one transplant list. No error bars from repeated samples except where stated.
* The 100,000-level valleys of Experiment 7 arrived after the main runs. Only the two drift scripts
  (exp12d, exp12e) were run again with the zeta one (queue4.sh; the earlier outputs are kept as
  drift_N50000_run.* and kapitza_N50000_run.*). The residual (exp12b) and the combination lines
  (exp12c) were not repeated at N = 100,000 (about 80 and 40 minutes); the random-matrix
  100,000-level valley was not used.
* Order-by-order runs (exp12a) stop at N = 5,000. The two runs at N = 10,000 in queue2.sh were
  skipped on purpose (the fields at fixed x and blur had converged in N; see the table in 3.3 c).
* Travel-time spectra depend on the estimator of Experiment 5 (window 2.0, bins of 0.01); other
  settings were not tried.

## 6. What went wrong on the way

* Raw random-matrix lists. Their shifts have a slow part of about 0.9 level spacings (mean 0.74).
  The expansion around the smooth valley does not converge for them, the plain first-order law is
  wrong for slow shifts, and a reference "smooth valley + first-order slow part" was too inaccurate
  (residual_gue_*.json and residual_gue_*_split.json show the failure: R as large as W). Replaced by
  guefast.
* Plain law and slow shifts: a constant shift c of all levels gives about 12 c in the plain wave
  law instead of c. This led to the uniform kernel (with the part under the barrier). Unblurred the
  uniform kernel is 1 % worse than the plain law in the finest ripples; blurred it is better.
* Transplant. Its level count is offset by +0.15 levels. With only the mean energy shift removed,
  the formula failed (R explained: correlation 0.3 near the centre; W2: 0.66) and predicted the
  wrong sign of the mean. With the offset in the reference (Wu-Sprung valley with moved bottom) it
  works like zeta. The first runs are overwritten; the old lines remain in orders.log and
  residual.log, the final ones are in orders_rerun.log and residual_rerun.log.
* Formula without the orbit fraction: uniform offset of -0.09 in d_n. Fixed by F (2.3).
* Matrix-model solver (Newton) diverged at N = 1,000; replaced by a continuation in four steps,
  which still fails at N = 1,000 (NaN in the json) and works at 500 and 2,000.
* First version of the product rule ignored the discreteness of the levels: slope 0.42. The
  factor (1 - tau u) repairs it (3.4).
* The "squares only" drift formula was 23 % too large; the pair terms repair it (3.5).
* exp12d on a cut grid first used a wrong phase for levels whose turning point is outside the
  grid; fixed in second_order.py before the reported runs.
* Background levels of single bumps in the travel-time spectrum could not be defined cleanly
  (the second-order lines are dense); the comparison uses whole curves and peak heights instead.
* Early runs of exp12a for N = 500 to 2,000 lacked the pair-term statistics; they were rerun
  (orders_rerun.log) and the json files hold the final version.
* The work was interrupted by a usage limit on 3 December at about 20:30 and finished on
  4 December; the background jobs ran to the end in between. Nothing was lost.

## 7. Files

Scripts (experiments/): exp12a_orders.py, exp12b_residual.py, exp12c_bumps.py, exp12d_drift.py,
exp12e_kapitza.py, exp12f_checks.py, exp12_summary.py, exp12_figures.py. Library: src/zv/second_order.py.

Results (this folder): orders_<kind>_<N>.json/.npz, residual_<kind>_<N>.json, fields_<kind>_<N>.npz,
bumps_N50000.json, spectra_N50000.npz, drift.json, drift_valley_<kind>_<N>.npz, kapitza.json,
checks.json, summary.json; logs orders.log, orders_rerun.log, residual.log, residual_rerun.log,
bumps.log, drift_build.log, drift.log, kapitza.log, checks.log, summary.log; queue1.sh, queue2.sh,
queue3.sh, queue4.sh (job lists as run); orders_check_e0.2_<N>.log and orders_zeros_<N>_e0.2.*
(step-size check); drift_N50000_run.*, kapitza_N50000_run.* (drift outputs before the 100,000-level
valley was added). Figures: fig1_second_order_term.png, fig2_combination_bumps.png, fig3_drift.png.
Text for the paper: paperA_section.tex.
