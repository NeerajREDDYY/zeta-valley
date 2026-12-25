# Phase 3: the wave formula (F33.19), an independent check

Theory helper report, 25 December 2026. Scripts and outputs: `results/exp33_theory/` (all new; nothing else was changed).

Every statement carries one label:

- **[PROVED]**: a proof is given here.
- **[DERIVED]**: derived inside a model (heuristic: stationary phase, WKB, sums over zeros replaced by integrals). Not a proof.
- **[NUMERICAL]**: computed; the script and the output file are named.
- **[GUESS]**: a reading or a conjecture.

Notation: cut-off c (for a character c = conductor x d, the TRUE cut-off), end of the method at height 4 pi d, x = gamma/(4 pi d) = cosh w,
family constant C (7/8 zeta, +1/8 odd, -1/8 even character), a_q = 1/(m p^(m/2)) for q = p^m,
"the law" = F33.19 without any factor: weight x A(x*, d) cos(2 pi (d (n - 1/n) + phi(x*))), A = (sqrt2/pi)/(sqrt d x* (x*^2-1)^(1/4)), x* = (n + 1/n)/2.
"Size" of a wave always means: measured (or computed) amplitude divided by the law with the stated weight.

## 0. The short version

1. **Confirmed.** Rhythm n - 1/n, the height x* = (n + 1/n)/2, the -pi/4, the phase constant, the sign rules (single wave +, pair wave -): all re-derived, and checked against the model integral done by quadrature (phase within 0.005 cycles for n = 2, 3, 4).
2. **Corrected: the size.** The weights a_q of F33.19 are only the first term of a series that does not converge. Carried further, the zero model gives something else: for one prime alone the exact factor (1 - 1/p) (tested on synthetic zeros to 2%); with the true zeros the wave of n has weight (1/sqrt n) / ln(2 c x*) and so dies out slowly as c grows (tested at c = 40 to 60 and 200 to 220). So the zero model does not explain the factor 0.7; its sizes are of the measured order only for c below about 9.
3. **An explanation of the size that works: the trial function of Connes and Kastoris, summed over the zeros.** Every whole number n (not only prime powers) makes a wave with weight chi(n)/sqrt(n) and the factor
   **kappa_n(c) = ln(c (1 + n^-2)) / M(c)**, M(c) given in section 3. No fitted number. It gives 0.55 to 0.74 for the main waves (measured 0.59 to 0.74), explains why q = 4 looked "too large" (weight 1/2, not 1/4), and falls towards small cut-offs as the new measurements do (0.35 to 0.44 for zeta at c = 1.5 to 3; measured 0.30 to 0.48).
4. **No gap above the cut-off.** Neither derivation needs n below the cut-off anywhere. My numerical model of the trial function has the waves of 5 to 13 at cut-offs below those numbers (script run before the coordinator's correction arrived). What IS proved: below c = q the form does not contain the prime power q at all, so these waves are not caused by "the prime n"; they come from the whole numbers in the Poisson sum.
5. **One relation ties the two pictures together** (checked zero by zero, agreement 0.985 to 1.000): the zero model is the trial-function picture with a short sum over the numbers n up to about c replaced by its first term 1.
6. **Not explained** (stated plainly): the pair waves (the trial function has none; the zero model has them, about twice too strong), the phase shift r0, the sizes of the higher numbers (n = 5: 0.25 measured, 0.47 from kappa), the slow waves (Task 4: negative result).

## 1. Task 1: the derivation, piece by piece

Model (F33.4): P(c) = sum over zeros above the end of w_k 2 sin^2(pi d_k), d_k = gamma_k L/(2 pi) - k - m(x_k), m from F29.7.

**1.1 [PROVED] (algebra).** With Nbar(gamma) = (gamma/2 pi)(ln(f gamma/2 pi) - 1) + C and S_k = k - 1/2 - Nbar(gamma_k):
2 sin^2(pi d_k) = 1 + cos(Phi(gamma_k) - 2 pi S_k), Phi = 2 pi [2 d g(x) - C + (C + 1/4)(2/pi) arcsin(1/x) - r0], g(x) = sqrt(x^2-1) - x arcosh x.
Proof: gamma L/2 pi - Nbar - m = 2d [x - x ln 2x - I(x)] - C + (C + 1/4)(2/pi) arcsin(1/x) - r0, and with x = cosh w, ln 2x = w + ln(1 + e^-2w), I = e^-w - cosh w ln(1 + e^-2w): x - x ln 2x - I = sinh w - w cosh w = g. Then d_k = Phi/2 pi - S_k - 1/2. Also g' = -arcosh x, so d Phi/d gamma = -w + O(1/d).

**1.2 [DERIVED] First order.** With S = -(1/pi) sum_q chi(q) a_q sin(gamma ln q): 2 pi S sin Phi = sum_q chi(q) a_q [cos(Phi + gamma ln q) - cos(Phi - gamma ln q)]. The first term is stationary where w = ln q, i.e. x* = (q + 1/q)/2; there g + x ln q = sqrt(x*^2 - 1) = (q - 1/q)/2, so the rhythm is q - 1/q per unit d; the second derivative is -4 pi d / sqrt(x*^2 - 1) < 0, which gives -pi/4 (-1/8 cycle) and the size A(x*, d). Sign +chi(q) a_q. **I agree with every piece of F33.19 at this order.**

**1.3 [DERIVED] Second order.** -(2 pi S)^2/2 cos Phi gives for two different prime powers -chi chi a_q1 a_q2 cos(Phi + gamma ln(q1/q2)): the pair wave, sign minus, constants at the height of the ratio. **Agreed.** Two things are missing in F33.19 at the same order: the PRODUCT q1 q2 gets +a_q1 a_q2 (this is the wave of 6 with weight 1/sqrt 6), and the square of a prime gets +a_p^2/2 (so q = 4 has a_4 + a_2^2/2 = 1/4 + 1/4 = 1/2 = 1/sqrt 4).

**1.4 [NUMERICAL] The integral against the formula** (`tw1_integral_check.py` -> `tw1_integral_check.txt`). K_q(c) = integral of rho_w cos(Phi + gamma ln q) by quadrature, fitted with two rhythms. Wave q - 1/q: phase differs from F33.19 by -0.003 (q = 2), -0.005 (q = 3), -0.005 (q = 4) at c = 4 to 12 and by +0.0002, -0.001 at c = 20 to 60; size ratio 1.26, 1.05, 1.02 at c = 4 to 12 and 1.03, 1.01 at c = 20 to 60. So the next terms in 1/c (which I did not work out by hand) are below 0.005 cycles here.

**1.5 [NUMERICAL] A piece the formula leaves out: the end.** The same integral has a second critical point, the end x = 1 (in w the phase is stationary at w = 0). It makes an "end wave" with rhythm 2 ln q (1.386 for q = 2; this is the failed first guess of F33.3) that is as strong as the main one: amplitude x sqrt c = 0.44 against 0.53 (q = 2, c = 4 to 12; same file). The measured curves do not show it. **So the model's own integral is wrong near the end; the plain formula is better than the model it came from.** Reason [NUMERICAL, `tw3_zero_by_zero.py` -> `tw3_zero_by_zero.txt`]: zero by zero on the stored true states (c = 4 to 7.5, 4074 zeros) the zero model correlates 0.72 with the true weights at x = 2 to 3 but only 0.14 at x = 1 to 1.1: the true weights rise smoothly from the end, the model jumps.

**1.6 The sum against the integral.** [DERIVED] Replacing the sum over zeros by an integral costs a factor that depends on how the weights are defined: 1 - nu for weights that depend on the zero's own place, 1 - nu + sin(2 pi nu)/(2 pi) for the cell weights of exp33c, nu = ln q / ln(2 c x*). [NUMERICAL, `tw2_synthetic.py` -> `tw2_synthetic.txt`] On synthetic zeros with a small wobble of one prime (c = 20 to 60, cell weights): coefficient / cell factor = 0.0710 against 0.0705 expected (prime 2), 0.0575 against 0.0576 (prime 3); phase within 0.002. So the cell factor is right at first order (it is 0.92 for q = 2 at c = 7; not the 0.65 to 0.82 quoted in F33.19, which is 1 - nu).

## 2. What the zero model really gives for the size

**2.1 [PROVED] One prime, all orders.** For |z| < 1: exp(2i sum_{m>=1} z^m sin(m t)/m) = (1 - z e^{-it}) / (1 - z e^{it}), with Fourier coefficients e_0 = 1 - z^2, e_j = z^j (1 - z^2) (j >= 1), e_{-1} = -z, e_j = 0 (j <= -2).
Proof: sum z^m e^{imt}/m = -ln(1 - z e^{it}), so the exponent is ln(1 - z e^{-it}) - ln(1 - z e^{it}); expand 1/(1 - z e^{it}) as a geometric series and multiply.
With z = chi(p)/sqrt p this is the whole wobble of one prime. So inside the model the wave of p^j has weight p^(-j/2) (1 - 1/p): **(1 - 1/p)/sqrt(p) for the prime (half of a_2 for p = 2), (1 - 1/p)/p for p^2 (not 1/(2p))**. In a pair the lower number must be a single prime (e_{-2} = 0).

**2.2 [NUMERICAL] Tested** (`tw2_synthetic.py` -> `tw2_synthetic.txt`, synthetic zeros carrying the full wobble of one prime, c = 20 to 60, cell weights): prime 2: wave of 2: 0.3604 (expected 0.3536), wave of 4: 0.3085 (0.25; the cell factor is not right at second order), wave of 8: 0.09 (0.18; poor). Prime 3: 0.3959 (0.3849). A wobble with only the first harmonic gives the Bessel number J_1(2 eta z): 0.5462 against 0.5445. So for the prime 2 alone the zero model gives 0.51 of F33.19 at c = 20 to 60 (0.77 at c = 4 to 12, where c is too small for the limit).

**2.3 [DERIVED] All primes: the series does not converge.** e^{-2 pi i S} is formally L(1/2 - i gamma)/L(1/2 + i gamma) = sum over n and m of chi(n) mu(m) chi(m) (n/m)^{i gamma}/sqrt(nm) (the coordinator's reading (i); I agree with it as a formal statement). A ratio r = A/B in lowest terms collects all pairs (jA, jB): weight mu(B) chi(A) chi(B)/sqrt(AB) times sum over j prime to B of mu(j) chi(j)^2 / j. For zeta that last sum is the product of (1 - 1/p) over all primes not dividing B, which is 0: each further prime "dilutes" every wave by (1 - 1/p), and all of them together dilute it to nothing. So the first-order weights a_q are not a controlled approximation; the Euler product does not converge on the critical line and the model inherits that.

**2.4 [PROVED] With the true zeros the model is a plain sum over zeros of a smooth function.** At a true zero S_k = k - 1/2 - Nbar(gamma_k) exactly, so e^{-2 pi i S_k} = -e^{2 pi i Nbar(gamma_k)} and 1 + cos(Phi - 2 pi S_k) = 1 - cos(Psi(gamma_k)), Psi = Phi + 2 pi Nbar = gamma L - 2 pi m, a smooth function with Psi' = ln(c (1 + e^{-2w})).

**2.5 [DERIVED] The resummed law.** Apply the explicit formula to that sum (weights that depend on the zero's own place): sum_k h(gamma_k) = integral of h Nbar' - (1/pi) sum_n Lambda(n) n^(-1/2) integral of h(gamma) cos(gamma ln n). Since Psi' lies between ln c and ln 2c, only prime powers n BETWEEN c AND 2c have a stationary point: with the true zeros the model's waves formally come from prime powers just above the cut-off. Writing Lambda(n) by its mean over residue classes (weights mu(B)/phi(B) for the additive character of denominator B) and doing the sum over n by Poisson summation, the stationary point is n = gamma/(2 pi r) and the phase becomes exactly Phi + gamma ln r + 2 pi C + pi/4. Result:
**the wave of the ratio r = A/B has weight (mu(B)/phi(B)) / (sqrt(r) ln(2 c x*))**; for a whole number n: (1/sqrt n)/ln(2 c x*).
So all whole numbers appear (also 6), pairs carry mu(B)/phi(B) (3/2: -1; 5/3 and 4/3: -1/2; 5/4: none; 7/5: -1/4), and everything shrinks like 1/ln c.

**2.6 [NUMERICAL] Tested** (`tw10_true_zero_model.py` -> `tw10_true_zero_model.txt`; zero model with the true zeros; coefficient = amplitude / A; two kinds of weights "cell / own"):

| wave | F33.19 first order | c = 4 to 12: resummed, found | c = 40 to 60: resummed, found | c = 200 to 220: resummed, found |
|---|---|---|---|---|
| 2 | +0.707 | +0.236, +0.548 / +0.356 | +0.146, +0.139 / +0.127 | +0.113, +0.077 / +0.097 |
| 3/2 | -0.408 | -0.286, -0.329 / -0.272 | -0.174, -0.194 / -0.158 | -0.133, -0.175 / -0.154 |
| 5/2 | -0.316 | -0.201, -0.184 / -0.151 | -0.127, -0.169 / -0.144 | -0.099, -0.158 / -0.121 |
| 5/3 | -0.258 | -0.134, -0.082 / -0.146 | -0.082, -0.120 / -0.107 | -0.063, -0.114 / -0.086 |
| 6 | 0 | +0.105, -0.105 / +0.286 | +0.071, +0.225 / +0.127 | +0.057, +0.125 / +0.046 |

The signs and the fall with c are as derived. From c = 40 on the wave of 2 and the pair 3/2 agree with the resummed law within about 30%; the weaker pairs come out 20 to 80% stronger than derived; at c = 4 to 12 the wave of 2 is 1.5 to 2.3 times the resummed value (c is too small for the limit there). The waves of 3, 4, 5 are erratic in these fits (they are in the file). The first-order weights are 3 to 9 times too large from c = 40 on. In 2.5 the constant 2 pi C + pi/4 is a full turn for zeta, so the phase is the law's; for characters the root number must take its place (not written out).

**2.7 [NUMERICAL] Consequence for the measured factor** (`tw12_size_vs_cutoff.py` -> `tw12_size_vs_cutoff.txt`): size of the wave of 2 in the zero model with the true zeros (cell weights), window by window: 1.08 (c = 4 to 6.67), 0.81 (6.67 to 9.33), 0.38 (9.33 to 12; phase 0.17 off), 0.35 (12 to 20), 0.34 (20 to 30), 0.21 (40 to 60), 0.11 (200 to 220). Measured in the first three windows: 0.68, 0.62, 0.79 (phase 0.014 off in the third). **So the zero model does not hold the size: it starts too high, falls like 1/ln(2 c x*), and already in the window 9.33 to 12 it is at half the measured wave.** [GUESS] For the characters (true cut-offs 16 to 108) the same law, with the extra factor conductor/phi(conductor) that I expect but did not write out, would give 0.2 to 0.5 of the law, against 0.59 to 0.74 measured. Not testable here: no zeros of these L-functions are stored.

**2.8 Task 2(d), weights.** [NUMERICAL, same files] With "own" weights instead of cell weights the sizes change by up to 35% at c = 4 to 12 (0.356 against 0.548 for the wave of 2). The arcsec law itself is supported; what is not fixed by the model is how the weight depends on the neighbours of a zero, and the size is sensitive to that. My first coding of own-place weights without regularising the end gave spikes each time a zero crosses the end (lines "weights lin" in `tw2_synthetic.txt`: unusable; reported as a failed attempt).

## 3. The trial function of Connes and Kastoris, re-derived on my own

Source for the set-up: Connes-Kastoris, arXiv:2612.11934, Remark 10.2 (read as text). Their trial vector is k = E(f) cut to the window, E(f)(u) = u^(1/2) sum_n chi(n) f(nu), f = b (h_4 - (h_4(0)/h_0(0)) h_0) built from prolate functions; for a character f is limited to lambda in u and to lambda/conductor in frequency, so the prolate parameter is 2 pi d.

**3.1 [standard, not re-proved here]** The transform of E(f) vanishes at every zero, so Q(k) = sum over zeros of |transform of the part of E(f) OUTSIDE the window|^2. Below the window Poisson summation gives that part as a sum of "aliases" T_a(u) = chi-bar(a) u^(-1/2) f-hat(a/(conductor u)), one for EVERY whole number a >= 1, each one a piece of the leakage tail of the prolate function, starting at the scaled place x = a.

**3.2 [DERIVED] (WKB tail of the prolate function + stationary phase; my own calculation).** At a zero at height x = cosh w the tail's transform is R(gamma) = G(gamma) [e^{i Phi} + D_N(gamma)], D_N = sum_{n <= N} chi(n) n^(-1/2 - i gamma), N = whole part of sqrt(1 + e^{2w}), |G|^2 proportional to 1/sinh 2w. The phase Phi here is **identical to the Phi of 1.1 with r0 = 0**: the two WKB branches of alias 1 give the "1" and the e^{i Phi}; alias a enters at the height X_a = a^2/(2 sqrt(a^2 - 1)).
Consequences: the cross term of alias 1 (lower branch) with alias a is stationary at w = ln a (their x = sqrt(1 + a^-2)): **rhythm a - 1/a, phase constant of F33.19 with r0 = 0, weight chi(a)/sqrt(a), for every whole number a.** This reproduces the other helper's reading; I confirm it independently. In the L2 version (no zeros) the factor is 1 / sum_n chi(n)^2 (2/(pi n)) arcsin(1/n) = 0.7041 for zeta, which is the same number as (8/11)/C* [NUMERICAL: `tw4_norm_k.py` -> `tw4_norm_k.txt`; I did not re-run the other helper's numerical integral].

**3.3 [DERIVED] The size when the sum runs over the zeros (the improved formula).** The sum over zeros is done with the explicit formula: density of zeros ln(2 c x)/(2 pi) minus prime terms. For the cross term of alias 1 with alias n the density gives ln(2 c x*) and the primes give -sum of Lambda(m) over the divisors m of n = -ln n. For the mean level the same bookkeeping gives ln(2 c X / n^2) for alias n. Result:

> wave of n = kappa_n(c) x chi(n)/sqrt(n) x A(x*, d) cos(2 pi (d (n - 1/n) + phi)),
> **kappa_n(c) = ln(c (1 + n^-2)) / M(c)**,
> M(c) = ln(4c) + (1/2) sum over n >= 2 with chi(n) != 0 of (1/n) integral over X >= X_n of rho_w(X) ln(2 c X / n^2) dX, rho_w = (2/pi)/(X sqrt(X^2 - 1)), c = TRUE cut-off.

**3.4 [NUMERICAL] The bookkeeping is right inside the model** (`tw5_alias_model.py` -> `tw5_alias_model.txt`: the WKB tail transformed by FFT and summed over the true zeta zeros, c = 4 to 12, nothing fitted). With alias 1 alone the waves of 2, 3, 4 are there with the OPPOSITE sign (that is the "-ln n" part): ratio to the full model -0.37 for n = 2 (derived: -0.30); with aliases 1 and 2 only, n = 4: -0.61 (derived -0.65). With all aliases the model's own sizes are 0.73, 0.70, 0.68 for n = 2, 3, 4 (my conversion of the fitted amplitudes), about a third above kappa (0.55, 0.52, 0.51). Most of that is the mean level, not the cross term: the model's mean level is 3.27 on average, the formula's M(c) is about 4.1 over the same range (3.18 to 4.74). [GUESS for the reason] A quarter of the weight sits within 10% of the end, where the smooth-density estimate is too high at such small c. Relative to M the model's cross terms are 0.58, 0.56, 0.54, within 5 to 8% of kappa. So kappa is the large-cut-off form; at c = 4 to 12 the full model gives about 0.7. (The entering edge of each alias adds a little; my hand estimate of that factor is 1.17, 1.14, 1.08; not scripted.)

**3.5 [NUMERICAL] kappa against the measured sizes** (`tw4_norm_k.py` -> `tw4_norm_k.txt`, `tw9_kappa_small.py` -> `tw9_kappa_small.txt`; measured values from FINDINGS and the coordinator's messages; the small-cut-off rows were computed AFTER I knew the measured values, so they are not blind):

| family, window | n | kappa (middle of window) | measured |
|---|---|---|---|
| zeta, c = 4 to 10 | 2 | 0.55 | 0.65 |
| chi3, d = 4 to 9 | 2 | 0.62 | 0.68 |
| chi4, d = 4 to 9 | 3 | 0.67 | 0.70 |
| chi7 | 2 | 0.61 | 0.59 |
| chi12 | 5 | 0.74 | 0.71 |
| chi5 | 2 | 0.61 | 0.74 |
| chi8m | 3 | 0.70 | 0.71 |
| zeta, c = 4 to 10 | 3, 4, 5 | 0.52, 0.51, 0.50 | 0.47, 0.445, 0.43 |
| zeta, c = 1.5 to 3 | 2, 3, 4, 5, 6, 7 | 0.44, 0.39, 0.37, 0.36, 0.35, 0.35 | 0.48, 0.41, 0.33, 0.40, 0.30, 0.41 |
| zeta, c = 2 to 4 | 2, 3, 4 | 0.48, 0.43, 0.42 | 0.57, 0.43, 0.35 |
| chi4, d = 1.5 to 3 | 3 | 0.61 | 0.66 |
| chi4, d = 1.5 to 4 | 5 | 0.61 | 0.54 |
| chi4, d = 1 to 2.25 | 9, 11, 13 | 0.55 | 0.40 to 0.48 |
| zeta, c = 2 to 5 and 5 to 8 | 5 | 0.43, 0.49 | 0.25, 0.25 |

Reading: no fitted number; the main waves come out within about 20% (measured/kappa between 0.96 and 1.21; the full numerical model of 3.4 gives 0.73 for the wave of 2 of zeta, so the measured 0.65 lies between the formula and the full model); the fall towards small cut-offs is reproduced (it is the ratio of two logarithms); the L2 factor 0.704 is a constant and cannot give that fall, and it is too large for the characters (0.87 for chi4, 0.94 for chi12 against 0.70, 0.71 measured). Failures: the wave of 5 in zeta (0.25 in the coordinator's newest joint fit, 0.43 in the older fit of `phase_checks.txt`, against 0.43 to 0.50) and the numbers 9 to 13 in chi4 (15 to 30% too high).
"The higher value at q = 4": in units of 1/sqrt(n) the measured 4 (0.445) and 9 in chi4 (0.405) sit in line with their neighbours; the weight is 1/sqrt(n), not a_q. [NUMERICAL, from `results/exp33/phase_checks.txt`]

**3.6 [NUMERICAL] The trial function against the true wave** (same `tw5` file, zeta c = 4 to 12, 113 cut-offs): correlation of the model's wave with the measured wave of ln rho: +0.60; measured/model size: 0.95 (n = 2), 0.74 (3), 0.65 (4), 1.5 (5), 0.47 (6); model phases 0.08 to 0.10 cycles off, all in the same direction. With the phase r0 of F29.7 put by hand into the lower branch: correlation +0.73, phases within 0.006 to 0.04, sizes unchanged; with -r0: 0.37. **Pair waves are absent in the trial function**: 3/2 is 13 times, 7/5 is 29 times, 5/3 and 5/2 are 3 to 4 times smaller than measured. Level: the true rho is 0.58 (+-0.05) of the trial function's estimate (8/11) M(c)/||k||^2 (`tw4_norm_k.txt`; ||k||^2 = 0.2192 is the large-cut-off value, so this ratio is rough). A trial vector is an upper bound, so a ratio below 1 is expected.

## 4. The two pictures in one statement

**4.1 [NUMERICAL] The relation** (`tw11_duality.py` -> `tw11_duality.txt`). At every zero above the end,

> D_N(gamma_k) = e^{2 pi i S_k} x (1 + sum over 2 <= n <= M of n^(-1/2 + i gamma_k)), M = c sqrt(1 + e^{-2w}) (between c and 1.41 c).

This is the approximate functional equation of zeta read at a zero, with e^{2 pi i S_k} = -e^{-2 pi i Nbar} [PROVED, 2.4] in the place of the gamma factor [DERIVED]. Check on all zeros with 1.02 <= x < 25: correlation of the two sides 0.985, 0.989, 0.993, 0.996, 0.998 at c = 5, 7, 10, 20, 50 with sharp ends of the sums, and 1.000 (rms difference 0.012 to 0.018 on a size of 1.3 to 1.5) with the usual smooth ends.

So, per zero: **trial function: |e^{i Phi} + e^{2 pi i S_k} (1 + sum_{2 <= n <~ c} n^(-1/2 + i gamma_k))|^2; zero model: |e^{i Phi} + e^{2 pi i S_k}|^2.** The zero model is the trial-function picture with the short sum over the numbers up to the (true) cut-off cut down to its first term. Same file: keeping only the 1 is a poor approximation of D_N and gets worse with c (correlation 0.61 at c = 5, 0.55 at 7, 0.34 at 50). This is where the cut-off enters: as the LENGTH of the short sum (the aliases whose main part lies inside the window), not as a condition on which waves exist.

**4.2 Which numbers and pairs, with what weight** (the coordinator's question (i)):

| | zero model, first order (F33.19) | zero model, true zeros (2.5) | trial function (3.3) | measured |
|---|---|---|---|---|
| prime power q | chi a_q | chi/sqrt(q) / ln(2 c x*) | chi/sqrt(q) kappa_q | 0.6 to 0.7 of chi/sqrt q for the main waves |
| whole number, not a prime power (6) | none (appears at second order, +1/sqrt 6) | chi/sqrt(n) / ln(2 c x*) | chi/sqrt(n) kappa_n | found by the coordinator, phase 0.03 off |
| pair A/B | -chi chi a_A a_B, prime powers only | mu(B)/phi(B) / (sqrt(A/B) ln(2 c x*)) for zeta | none | present, 0.4 to 0.9 of the first-order size |
| phase r0 | put in from F29.7 | same | absent (and needed: 3.6) | present |
| does it need n below the cut-off? | no | no | no | no gap (F33.33 to F33.36) |

**4.3 Can they be reconciled?** (question (ii)) Partly.
- [DERIVED + NUMERICAL] The factor 0.704, the all-plus signs and the weights 1/sqrt(n) belong together: they come from the short sum in 4.1. The "sum of mu(k)/k -> 0" of the zero model is the statement 2.3 that its series does not converge; with the true zeros it becomes the 1/ln(2 c x*) of 2.5. The two are not the same function, so they do not have to agree, and at c = 40 they differ by a factor 3 in the wave of 2 (`tw12`).
- [NUMERICAL] Neither is the true state. Zero by zero on the stored states (`tw3_zero_by_zero.txt`, `tw6_even_zero_by_zero.txt`): correlation with the true weights 0.64 (zero model), 0.66 (trial function), 0.68 (trial function made even under u -> 1/u); near the end (x < 1.1): 0.14, 0.54, 0.47. With r0 = 0 all three drop by about 0.11: the true state carries the phase r0, the trial function does not.
- [GUESS] The true state is "between" the two: it has the single waves of the trial function (size, all whole numbers) and the pair waves and r0 of the zero model. In the language of 4.1 it would be a sum over n <~ c with weights that fall off instead of a sharp full sum; I have no derivation. The measured pair waves of zeta (c = 4 to 12, my conversion of the fits in `tw5_alias_model.txt`: coefficients about -0.16 (3/2), -0.12 (5/3), -0.15 (5/2), -0.11 (7/5)) are about half of what the zero model gives with the true zeros (-0.33, -0.08, -0.18 with cell weights) and far above the trial function (about -0.01).
- [GUESS] r0: the true ground state differs from the trial function by a smooth factor whose phase on the lower branch is r0; its form arctan(pi/(2 ln(gamma/2 pi))) looks like the argument of (digamma(1/4 + i gamma/2) - ln pi), i.e. of the archimedean term. Not derived.

## 5. Numbers above the cut-off (Task 3, as corrected by the coordinator)

**5.1 [PROVED] Below c = q the form does not know the prime power q.** For g supported in the window [1/lambda, lambda] the prime part of the Weil form is -sum_n Lambda(n) n^(-1/2) (A_g(n) + A_g(1/n)) with A_g(y) = integral of g(u) conj g(u/y) d*u. The supports of g(u) and g(u/y) are disjoint when y > lambda^2 = c, so every term with n > c is zero (the project's matrix sums over `prime_powers(cutoff)` only). Hence for c < q the lowest eigenvalue is exactly the same as for a function without the prime power q. For c < 2 (zeta) the form is purely archimedean.

**5.2 [PROVED] How the term of q acts once it is there.** Let eps(t) be the lowest eigenvalue when Lambda(q) is replaced by t Lambda(q). It is a minimum of functions linear in t, hence concave, and where it is simple its derivative is -(2 Lambda(q)/sqrt q) A_xi(q) (xi the unit ground state at that t). Therefore
2 (Lambda(q)/sqrt q) A_{xi_0}(q) <= eps(without q) - eps(with q) <= 2 (Lambda(q)/sqrt q) A_{xi_1}(q).
Just above c = q the two copies of the window overlap only in a strip of width ln(c/q), so the effect of the new term starts from zero. [GUESS] The curve eps(c) therefore has a small feature (a kink) each time c passes a PRIME POWER, and none at 6, 10, 12: this may help with the coordinator's caution (law versus "a feature at every whole number"). I could not derive the shape: the state is not regular enough at the edge for the simple estimate I tried (jump of the slope by 1 + Lambda(q)/sqrt q), and the slopes of ln eps at matrix 180 across c = 2 and 3 show no clean jump (-10.7, -10.5, -9.5, -7.5 | -8.1, -8.5 per unit c in the steps around c = 2, from the column ln eps(180) of `results/exp33/small_cutoffs.txt`; a zero crosses the end at c = 1.99 and blurs it). **Negative result; no switch-on formula.** The test with the stored ground states (the bracket above) was not done.

**5.3 Does either derivation need n below the cut-off?** [DERIVED] No. Zero model: the stationary height x* = (n + 1/n)/2 exists for every n at every c. Trial function: alias a exists in the tail for every a (the published norm C* is a sum over ALL n >= 1); it enters at X_a < x*_a, whatever c is.
[NUMERICAL] `tw7_above_cutoff.py` -> `tw7_above_cutoff.txt` (run before the correction arrived): in the trial-function model with the true zeros the wave of q is present at cut-offs below q: sizes 0.79 (q = 5, c = 4 to 4.95), 0.72 (7, c = 4 to 6.95), 0.75 (9, c = 4 to 8.95), 0.58 and 0.90 (11), 0.70 (13), against 0.24 to 1.1 above; phases 0.03 to 0.2 cycles from the law. (These window fits of small waves scatter a lot.) On the stored small scan (zeta, c = 1.25 to 4) the model's wave correlates +0.86 with the measured one for c = 2 to 4 and +0.43 to +0.51 for c below 2, where the model's wave is 2.6 to 4.7 times too strong (WKB is not good at such small c).

**5.4 How this fits "the alias with a > c lies outside the window".** [DERIVED] Two descriptions of one vector. INSIDE the window, the main part of alias n (argument nu below lambda) is present only for n <= c: that is the published statement, and it is the short sum of 4.1. But the waves are made by the leakage tails: below the window every alias a >= 1 has its tail, and by 4.1 the full set of tails and the short sum over n <~ c are the same thing at a zero. So the picture never said that numbers above the cut-off make no wave; I agree with the new measurements (F33.33, F33.35, F33.36). Together with 5.1: **the wave of n is not caused by the prime n in the form. It comes from the whole numbers in the Poisson sum, which the archimedean part of the form already knows.** (For c < 2 the form has no prime at all and the waves of 2 to 9 are there with the law's phases: `results/exp33/which_cutoff_zeta_above.txt`.)

**5.5 The true cut-off, not d.** [DERIVED] In the derivation d enters only through the prolate parameter 2 pi d (so the rhythm is n - 1/n per unit d), and c = conductor x d enters through the density of zeros (the logarithms in kappa) and the length of the short sum in 4.1. There is no condition n < d or n < c. This agrees with F33.33 (waves of n as large where n > d as where n < d).

**5.6 Sizes fall towards small cut-offs.** [DERIVED + NUMERICAL] kappa_n(c) does this by itself (table in 3.5: 0.35 to 0.44 at c = 1.5 to 3, 0.55 at c = 7, 0.59 at c = 20 for zeta). So the "common factor" is not a constant; it is a slowly rising function of the true cut-off, and it depends a little on n and on which numbers the character switches off.

## 6. Slow waves (Task 4): negative result

[NUMERICAL] `tw8_slow_pairs.py` -> `tw8_slow_pairs.txt`. For a ratio r near 1 the stationary point w = ln r and the end w = 0 merge (leading form: an incomplete Airy integral with the parameter a = ln r (4 pi d)^(1/3), which is 0.7 to 1.8 for the pairs in question). I did the model integral exactly and treated it like the measurement (scan d = 4 to 9, cubic trend removed, fit at the fixed rhythm). Uniform / plain formula:

| pair | size | phase shift | measured / plain |
|---|---|---|---|
| zeta 3/2 | 1.05 | +0.143 | phase -0.002 |
| zeta 5/3 | 1.62 | +0.107 | phase -0.004 |
| chi12 7/5 | 1.09 | +0.072 | size 0.78, phase +0.026 |
| chi8p 7/5 | 1.09 | +0.072 | size 0.73, phase 0.032 off (sign not recorded) |
| chi8p 5/3 | 1.61 | +0.001 | size 0.63, phase 0.069 off (sign not recorded) |
| chi7 4/3 | 0.95 | +0.089 | phase 0.22 off |
| chi5 4/3 | 1.00 | +0.071 | phase 0.36 off |

**The exact model integral is further from the measurement than the plain formula** (zeta 3/2: 0.143 against 0.002). The reason is 1.5: the integral's end is not the true end. Cutting the end away by hand gives sizes 0.61 to 0.70 and phase shifts +0.06 to +0.09 (same file); the size then looks like the measured 0.73 to 0.78 for 7/5, but the cut is my choice, so this is not a derivation. The proper tool would be the trial function (its end is a smooth Airy turn, and `tw5` treats it without approximation), but it has no pair waves at all (3.6). **So I have no uniform formula for slow waves, and no explanation of the slow wave of chi7 near 0.35 or of the 4/3 offsets.** Rhythms below 0.4 for chi7 that the plain formula would contain: 13/11 (0.336), 11/9 (0.404), and with whole numbers 6/5 (0.367); not tested against the data.

## 7. What was not done

- No derivation of the pair waves in an exact setting, of r0, or of the 0.58 level ratio.
- The switch-on at c = q (5.2): no formula; the bracket with the stored states was not computed.
- The trial-function model was run for zeta only; for the characters only kappa (no zeros of these L-functions are stored).
- The entering-edge (Fresnel) factor of each alias: hand estimate only.
- The other helper's numerical cross-term integral was read, not re-run; I reproduce its factor 0.704 from the closed form. The Carachalios-Fox text was not read.
- The resummed law 2.5 for characters (I expect an extra factor conductor/phi(conductor)) was not written out or tested.
- Own-place weights without regularisation ("lin") failed; only the cell and the regularised own-place weights are usable.

## 8. Two checks that would separate the pictures [GUESS]

1. Size of the wave of 2 for zeta at c = 12 to 20: trial function kappa_2 = 0.57 to 0.59 with the law's phase; zero model with the true zeros 0.35 (`tw12`).
2. Features of eps(c) at whole numbers: 5.2 says a kink at prime powers only; the law says a wave for every whole number. Whole numbers that are not prime powers (6, 10, 12) carry only the wave.

## 9. Files (all in `/Users/saras/zeta-valley/results/exp33_theory/`)

`tw_core.py` (tools); `tw1_integral_check.py/.txt`; `tw2_synthetic.py/.txt/.json`; `tw3_zero_by_zero.py/.txt`; `tw4_norm_k.py/.txt`; `tw5_alias_model.py/.txt/.json`; `tw6_even_zero_by_zero.py/.txt`; `tw7_above_cutoff.py/.txt`; `tw8_slow_pairs.py/.txt`; `tw9_kappa_small.py/.txt`; `tw10_true_zero_model.py/.txt`; `tw11_duality.py/.txt`; `tw12_size_vs_cutoff.py/.txt`.
Run: `cd /Users/saras/zeta-valley && PYTHONPATH=src:experiments:results/exp33_theory ./.venv/bin/python results/exp33_theory/<script>` (each under 20 seconds, well under 1 GB).
