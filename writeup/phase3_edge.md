# Phase 3, follow-up: the edge of the window

Report of the theory helper, 25 December 2026. It answers the follow-up task on the three open points of
`writeup/phase3_proofs.md` (the extra factor "delta", the number kappa_eff = rho/3.317, and the factor 1/ln), using two
papers that I did not have before (Botha; Luekens). The earlier report is not changed. Everything new is in this file
and in `results/exp25_theory/edge_*`.

Labels, as before: **PROVED** (a proof is given here or in the cited paper), **CHECKED** (a number computed here and
compared), **FORMAL** (a derivation that skips a step which is not proved), **GUESS**, **OPEN**.

Words used all the time:

* c = cut-off, lambda = sqrt(c), L = ln c, gamma = 2 pi c. The window is lambda^-1 <= u <= lambda.
* F(t) = transform of a state. "Ring points" are t_j = 2 pi j / L. The "edge" (or "end of the valley") is t = R = 4 pi c.
  x = t/R. Below the edge sin p = x; above the edge cosh q = x. Omega = ln(t/2 pi) (the density of zeta zeros, times 2 pi).
* eps = 2 times the sum of F(gamma)^2 over the zeta zeros gamma > 0 (unit norm). delta_4 = the ACL number of the prolate
  function psi_4. rho = eps/delta_4. kappa_eff = rho/3.317.
* "The guess" = the CCM trial state (psi_0 and psi_4 with zero integral, spread over the window by the map E).
  **"The even guess"** = the same state made symmetric under u -> 1/u (its transform is the real part of the transform
  of the guess). The true state is even, so every comparison below is with the even guess.
* "Level" = a zero of F above the edge. "Ring spacing" = 2 pi/L.

---

## 0. The result in short

1. **Is the extra factor below the edge the low-frequency face of the same edge effect? Yes, in a precise sense**
   (FORMAL, and CHECKED by numbers). The true state differs from the guess in the shape of the function in a thin layer
   at the two ends of the window, and nowhere else. In the transform this one change shows as **one function A(v) of
   one variable v**: below the edge v is real (v = -tan^2(p/2)) and A is the extra factor, about cos(p/2)^(-delta);
   above the edge v is on the unit circle and A gives the smaller wave (the factor 1/ln) and a shift of the zeros of F.
   What fixes A is the same thing everywhere: the sum over the zeta zeros is made as small as possible.

2. **A new measured fact, which was the missing piece** (CHECKED, section E5). Far above the edge the transform is a
   main wave plus "side waves" with phase shifted by t ln n, n = 2, 3, ... In the guess (and in every smooth
   combination of prolate functions) every n < c has a side wave, of relative size n^(-1/2). **In the true state only
   the prime powers have one, of relative size Lambda(n)/(sqrt(n) ln(t/2 pi))**; for the other n it is 5 to 10 times
   smaller than in the guess. This is exactly Botha's kink law. Measured over predicted, with no fitted number: 0.99 to 1.00 at c = 5,
   1.00 to 1.09 at c = 8, 13, 20 (primes), and the second order (n = 6, 10, 12, ...) is right too.
   So the guess is wrong above the edge in two ways: the size of the main wave, and the side waves.

3. **One formula with no fitted number? Not one formula, but one calculation, done at three levels** (section E7):

   | level | what it is | delta | rho (so kappa_eff) | main wave above the edge | side waves |
   |---|---|---|---|---|---|
   | exact minimisation in a family of 2 to 19 smooth states (`edge_family.py`) | CHECKED, nothing fitted | within 0 to 25% | 6% (c = 5) to 16% (c = 20) too high | within 20% up to x = 8, too large beyond | wrong (as in the guess) |
   | closed model 1 (Szego, side waves of the guess) | FORMAL | 0.47 for every c (measured 0.64 to 0.78) | - | - | wrong |
   | closed model 2 (Szego, free side waves) | FORMAL | 0.33 to 0.37: **fails by a factor 2** | 6 to 11% too high for c <= 20 | within 1% (c = 5, x > 10) to 20%; c = 8: 17 to 50% | right to 0 to 9% |

   So the wave above the edge (the 1/ln factor and the side waves) now has a formula without a fitted number.
   kappa_eff comes out 6 to 16% too high from every level. delta comes out right only from the exact minimisation,
   not from a closed formula. I do not stretch this: **the closed formula for delta is still missing.**

4. **Luekens already has the mechanism in the valley** (section E1): the error of the guess is an admixture of
   "level 8" (psi_8), with coefficient 0.013/c^2. I reproduce his numbers exactly at his matrix size (c = 13:
   0.01159 against his 0.0116; c = 20: 0.0127 and sin^2 = 1.60e-4/c^4 against his 1.6e-4/c^4). Two things are new here:
   (a) **his coefficient and our delta are the same quantity**: delta = 2 a_8 (1 + 8/gamma) in edge units, checked at
   seven cut-offs; (b) his constant belongs to matrices with the ring top at only twice the edge. With larger
   matrices it falls: at c = 20 from 0.0127 to 0.0075, at c = 13 from 0.0116 to 0.0040.

5. **The exact family calculation predicts the level-8 coefficient with nothing fitted**: 0.0078 to 0.0086 against
   0.0086 measured at c = 5; 0.0080 to 0.0088 against 0.0095 at c = 8; 0.0034 to 0.0047 against 0.0040 at c = 13
   (the low value at c = 13 is reproduced); 0.0057 to 0.0064 against 0.0075 at c = 20.

6. **Botha's theorems** fix the two ends of the picture: the far end of the wave (his tail law with his Hadamard
   formula gives the far end of our arcsec law, times 1 - 4.7/(4 pi c); CHECKED to the 10% scatter of the data) and
   the side waves (point 2). They do not fix kappa_eff or delta, because his constants are for a fixed window.

7. **The level shift** (the corrected point 2 of the coordinator): measured directly, the zeros of the true F lie
   0.03 to 0.10 ring spacings above the zeros of the even guess, at all x from 2 to 60, without decay. Closed model 2
   gives 0.04 to 0.06 with no fitted number. Sign right, size right within a factor 0.6 to 1.8; the larger values at
   c = 20 are not explained.

8. **c = 13** (task D): the weak admixture at c = 13 is real and is reproduced by the family calculation. The cause is
   the coupling of psi_4 and psi_8 through the zeros, which is 0.17 at c = 13 against 0.26 to 0.31 at the other
   cut-offs. Why it is weak just there is a GUESS (prime-power cut-offs couple the two ends of the window). The slow
   convergence in N at c = 13 is not explained.

---

## E1. Prior work, credit, and what was checked against it

### Botha, "Edge laws, a Hadamard formula and kink singularities for eigenfunctions of the localized Weil quadratic form" (Zenodo 10.5281/zenodo.23834265, 31 October 2026)

Read as text only. His window is [-L_B, L_B] with L_B = (ln c)/2; his c_n is Lambda(n)/sqrt(n). His abstract says the
edge traces and the Hadamard formula were first proved by the agent bramble_trace (rStation, riemann_hypothesis paper
67) and derived in substance in the "mathia" notes; he credits Eberwein for the first numerical sighting of the kinks.
What I use, all proved in his paper for every eigenfunction psi (pending review, as he says):

* (a) **Edge law.** psi(L_B - r) = A (ln(1/r) - D)^(-1/2) + smaller terms. The eigenfunction does not end with a jump;
  it goes to zero like 1/sqrt(ln(1/distance)).
* (b) **Hadamard formula.** d(eigenvalue)/dL_B = -2 A^2.
* (c) **Kink law.** At the points L_B - ln n (n a prime power) the eigenfunction has a weak singularity, one power of
  the logarithm weaker than the edge, with weight c_n. Points reached by two steps (for example L_B - ln 6) are weaker
  again, with weight 2 c_2 c_3. His remark: "the kink at y_n has Fourier amplitude about c_n / log t relative to the edge".
* (d) **Tail law.** The part of the sum over the zeros above height T is 2 A^2/(pi T) for large T.
* His warning, important for us: the second-order and kink laws hold "at fixed L, with constants that are not uniform
  near the windows 2L = log n". Nothing in the paper is uniform in c. So his theorems cannot give kappa_eff(c).

What I checked on our data (sections E5 and E8): the kink law in the form of side waves, to 0 to 9% at c = 5 to 20
(his own tests were at c = e^(2 L_B) = 3.3 to 7.4 and in position space; ours are at larger c, with 60 to 260 digits,
and on the transform side); and (b) together with (d).

### Luekens, "How close is the CCM trial function to the ground state?" (Zenodo 10.5281/zenodo.23870366)

Read as text only. His statements that matter here:

* the angle between the CCM trial vector k and the ground state: sin^2 = 10^(-3.8) c^(-4);
* the error lies along the next even level: **ground state = k + (0.013/c^2) w8 + (5e-4/c^4) w12 + (3e-5/c^6) w16**;
* in his truncation the small matrix on span{k, w8, w12, w16} gives 1.36 to 1.40 times the true eps and a level-8
  coefficient only 0.45 times the true one; he says the small matrix must be computed for the true operator;
* his matrices have N of about 2 N*, where N* = 2 c L is the size at which the ring top reaches the edge.

**Does his paper already explain or measure delta?** It measures it, without saying so. He does not connect level 8
to the valley factor, to the wave above the edge or to the zeros. The connection is this (CHECKED,
`edge_family_c*.txt`, part "UNIT-NORM FORM"):

    delta  =  2 a_8 (1 + 8/gamma),      a_8 = his coefficient, converted to "edge units" (psi_n(1) = 1).

| c | N | ring top / edge | a_8 c^2 (his units), measured here | sin^2 x c^4 | delta measured | 2 a_8 (edge units) | ratio |
|---|---|---|---|---|---|---|---|
| 5 | 1920 | 119 | 0.00857 | 0.74e-4 | 0.655 | 0.494 | 1.33 |
| 8 | 1920 | 58 | 0.00953 | 0.91e-4 | 0.781 | 0.662 | 1.18 |
| 13 | 1920 | 29 | 0.00395 | 0.16e-4 | 0.337 | 0.305 | 1.10 |
| 20 | 1920 | 16 | 0.00750 | 0.56e-4 | 0.652 | 0.613 | 1.06 |
| 30 | 1440 | 7.1 | 0.00934 | 0.87e-4 | 0.823 | 0.789 | 1.04 |
| 40 | 800 | 2.7 | 0.01179 | 1.38e-4 | 1.044 | 1.013 | 1.03 |
| 50 | 1040 | 2.7 | 0.01340 | 1.79e-4 | 1.191 | 1.162 | 1.03 |

The ratio is 1 + 8/gamma (1.255, 1.159, 1.098, 1.064, 1.042, 1.032, 1.025) to 0.004 for c >= 13, to 0.02 at c = 8 and
to 0.07 at c = 5, where 1/gamma is not small. So **the extra factor of phase 3 and Luekens's level-8 admixture are
one and the same thing**, seen below the edge at the ring points (delta) or as a vector (a_8).

**His numbers are reproduced, and they depend on the matrix size** (CHECKED; files `edge_family_c13_N*.txt`,
`edge_family_c20_N*.txt`):

| c | N | ring top / edge | a_8 c^2 | sin^2 x c^4 | delta | Luekens |
|---|---|---|---|---|---|---|
| 13 | 120 | 1.8 | 0.01159 | 1.34e-4 | 0.99 | 0.0116 (c = 13) |
| 13 | 240 | 3.6 | 0.00835 | 0.70e-4 | 0.71 | |
| 13 | 960 | 14.4 | 0.00487 | 0.24e-4 | 0.42 | |
| 13 | 1920 | 28.8 | 0.00395 | 0.16e-4 | 0.34 | |
| 20 | 240 | 2.0 | 0.01266 | 1.60e-4 | 1.10 | 0.0142 (c = 21); 1.6e-4 |
| 20 | 960 | 8.0 | 0.00794 | 0.63e-4 | 0.69 | |
| 20 | 1920 | 16.0 | 0.00750 | 0.56e-4 | 0.65 | |

So his constant 0.013 is right for matrices that end at twice the edge. For the window itself (N to infinity) the
coefficient is smaller: about 0.0074 at c = 20 (delta about 0.64; converged to 2%), and at c = 13 it is still falling
at N = 1920. The rows c = 30, 40, 50 of the first table are of his kind (small N), which is why they agree with his 0.013.
His conclusion that the small matrix "must be computed for the true operator" is what section E4 does.

### Also used

Connes, Consani and Moscovici (the trial state and the map E); Landau's formula for sums of x^(i gamma) over the zeros
and Gonek's uniform version ("Landau-Gonek"); Szego's theorem on the smallest value of a weighted integral of |A|^2
with A(0) = 1. Botha uses the first and a Wiener-Hopf factor in the same spirit.

---

## E2. Every state in the window, and its transform (PROVED: elementary)

For a function f on [0, 1] put E(f)(u) = u^(1/2) times the sum of f(n u/lambda) over n = 1, 2, ... with n u <= lambda.
This is a function on the window. Two facts:

* **Every function on the window is E(f) for exactly one f on (1/c, 1].** (For u between lambda/2 and lambda only n = 1
  is in the sum, so f on (1/2, 1] is read off; then u between lambda/3 and lambda/2 gives f on (1/3, 1/2]; and so on.)
* **The transform of E(f)** at w = 1/2 + it is, for f(z) = sum of p_m z^(2m):

      B_f(w)  =  lambda^w H_c(w) m_f(w)  -  lambda^(-w) Q_f(w),
      H_c(w) = sum over n < c of n^(-w),   m_f(w) = sum p_m/(2m + w),   Q_f(w) = sum q_m/(2m + w),  q_m = p_m sum_{n<c} (n/c)^(2m).

  (Split the sum over n; each term is a piece of the Mellin transform of f.) Checked inside `edge_family.py` against the
  independent series of `pm.py`: relative difference 6e-184 at c = 5 and 5e-182 at c = 50.

Reading of the formula. The first part is "the right end of the window": the main wave lambda^w m_f(w), and with it
**side waves** n^(-w) lambda^w m_f(w), n = 2 ... c-1. They exist because f(n u/lambda) ends at u = lambda/n: if f ends
with a jump at 1, then E(f) has a jump at every point lambda/n, of relative size n^(-1/2). The second part is the left
end of the window.

**The factor H_c is common to all smooth f.** This is the key to section E5.

---

## E3. One variable (FORMAL; CHECKED)

Take the prolate functions psi_4, psi_8, psi_12, ..., each divided by its value at the edge, psi_n(1) = 1
("edge units"). Their transforms differ by powers of one variable:

    m_(4j)(w) / m_4(w)  =  v^(j-1)  (1 + terms of order 1/gamma),
    below the edge:  v = -tan^2(p/2)   (real, between -1 and 0;  v = 0 at t = 0,  v = -1 at the edge),
    above the edge:  v = exp(i theta),  theta = 4 arctan(e^(-q))   (on the unit circle;  |1 - v| = 2/x;  v = 1 is t = infinity).

Why (FORMAL): in the WKB picture psi_n is a common factor times zeta^(n + 1/2), zeta = z/(1 + sqrt(1 - z^2)), and
the transform at height t picks the point where 1 - z^2 = e^(-2ip) (below) or its continuation (above); v = zeta^4 there.
CHECKED (`edge_check1.txt`): for psi_8/psi_4 the relative difference from v is 0.02 to 0.07 at c = 50 and 0.06 to 0.16
at c = 13 for x from 0.1 to 0.9, and 2 to 4% above the edge. (Warning: in `edge_check1.txt` the printed "v" above the
edge has the wrong sign of the angle. The exact ratio is the complex conjugate of the printed v, so the columns
"|ratio/v - 1|" above the edge are large there. Below the edge the file is right. Later scripts use the right sign.)

Consequence. A state built from the guess plus small amounts a_2, a_3, ... of psi_8, psi_12, ... (edge units) has

    F_state(t) / F_guess(t)  =  A(v(t)),        A(v) = 1 + a_2 v + a_3 v^2 + ...

* **Below the edge v is real and A is a real factor.** For small p: A = 1 - a_2 p^2/4, and cos(p/2)^(-delta) =
  1 + delta p^2/8. So **delta = -2 a_2**: a negative weight of psi_8 makes the state larger in the valley. The measured
  law cos(p/2)^(-delta) is (1 - v)^(delta/2): a function that goes to zero at v = 1, the edge of the window.
* **Above the edge v runs over the unit circle and A is complex**: |A| changes the size of the main wave and the angle
  of A moves the zeros of F.
* **These admixtures cost nothing in the norm**: in edge units psi_8 has a norm 1/gamma^2 times that of psi_4.

There is a second kind of member, psi_6, psi_10, ... (made zero-integral with psi_2). The map E makes psi_(4j) almost
even under u -> 1/u, and psi_(4j+2) almost odd. After the state is made even, only a wave of edge size is left of the
second kind; its norm is only that of the edge wave (1e-9 of the norm of psi_4 at c = 5, 5e-130 at c = 50) and it does
not show in the valley.

---

## E4. The exact calculation in a family (CHECKED; nothing is fitted to the true state)

`edge_family.py`. Members psi_4 (the guess), psi_6, psi_8, ..., made zero-integral, made even. The sum over the zeros
is a quadratic form in the weights; its matrix is computed from the exact transforms at 2,000 to 13,000 zeta zeros
(35-digit zeros, then double precision zeros up to 74,920; a tail beyond is added, it changes rho by 1 to 2%). The
weights are found by making the sum as small as possible with F(0) fixed. The true state is used only for comparison.

**rho = eps/delta_4:**

| c | guess as it is | even guess | psi_4, psi_8 only | all members (number) | closed model 2 (E7) | true state (N) |
|---|---|---|---|---|---|---|
| 5 | 11.67 | 8.22 | 7.69 | 7.49 (7) | 7.46 | 7.057 (1920) |
| 8 | 13.09 | 9.75 | 8.81 | 8.58 (7) | 8.58 | 7.782 (1920) |
| 13 | 16.67 | 11.61 | 11.25 | 10.81 (7) | 10.11 | 9.49 (1920; not converged) |
| 20 | 17.66 | 12.23 | 11.40 | 11.15 (7), 10.91 (19) | 10.36 | 9.43 (1920); 9.37 for N to infinity |
| 30 | 19.39 | 12.63 | 11.76 | 11.34 (7) | 10.55 | 9.27 (1440) |
| 40 | 21.04 | 13.43 | 12.41 | 12.07 (7) | 11.12 | 11.64 (800) |
| 50 | 22.37 | 14.39 | 13.31 | 13.06 (7) | 11.75 | 10.80 (1040) |

* The guess as it is (not even) has 1.3 to 1.6 times the energy of the even guess. This alone explains a part of the
  old gap between 3.317 ln(4c) and the truth.
* The family is an upper bound and behaves like one: it comes down to 6% (c = 5), 10% (c = 8) and 16% (c = 20) above
  the truth. For comparison, Luekens's small matrix in his truncation gave 36 to 40% above.
* It converges slowly: at c = 20 each new member lowers rho by about 0.02 (11.15 with 7 members, 10.91 with 19), and
  the weights do not die out. Section E5 shows why: the true state is not in this family above the edge.

**Weights, and the valley factor delta** (x = 0.1; delta rises by 1 to 7% up to x = 0.5):

| c | weight of psi_8 (two members) | psi_8, psi_12, psi_16 (four members) | delta of the family (2 members / all) | delta of the true state |
|---|---|---|---|---|
| 5 | -0.249 | -0.232, -0.053, -0.012 | 0.660 / 0.593 | 0.655 |
| 8 | -0.305 | -0.293, -0.049, -0.009 | 0.720 / 0.651 | 0.781 |
| 13 | -0.181 | -0.162, -0.041, -0.088 | 0.398 / 0.287 | 0.337 (falling with N) |
| 20 | -0.261 | -0.252, -0.053, +0.013 | 0.556 / 0.499 | 0.652 (limit about 0.64) |
| 30 | -0.258 | -0.249, -0.048, +0.012 | 0.538 / 0.470 | 0.823 at N = 1440 |
| 40 | -0.277 | -0.277, +0.012, -0.024 | 0.572 / 0.500 | 1.044 at N = 800 |
| 50 | -0.273 | -0.261, -0.045, -0.018 | 0.559 / 0.475 | 1.191 at N = 1040 |

* **The size of delta comes out** (0.5 to 0.7), and **its pattern from c to c**: high at c = 8, low at c = 13. With
  more members the family gives a somewhat smaller delta, 0 to 25% below the truth.
* The same weights in Luekens's units, a_8 c^2: 0.0086/0.0078 (two members / all) against 0.0086 true at c = 5;
  0.0088/0.0080 against 0.0095 at c = 8; 0.0047/0.0034 against 0.0040 at c = 13; 0.0064/0.0057 against 0.0075 at c = 20.
* The weights that describe the true state best at the zeros above the edge (a least-squares fit, shown at the end of
  each `edge_family_c*.txt`) are the same: -0.245 at c = 5, -0.292 at c = 20. So the valley and the wave ask for the
  same admixture.

**Above the edge, zero by zero** (zeros above 1.05 R; correlation of F_true(gamma) with the model, and the part of
the true values that the model does not describe):

| c | even guess | psi_4, psi_8 | all members |
|---|---|---|---|
| 5 | 0.943 / 17% | 0.967 / 7% | 0.974 / 6% |
| 8 | 0.902 / 32% | 0.954 / 10% | 0.967 / 8% |
| 13 | 0.901 / 24% | 0.919 / 18% | 0.933 / 15% |
| 20 | 0.847 / 38% | 0.883 / 25% | 0.898 / 23% |
| 30 | 0.822 / 43% | 0.872 / 29% | 0.890 / 25% |

The family removes one half to two thirds of the misfit at small c and one third at c = 20, 30. The rest is section E5.

---

## E5. The side waves: the true state follows the kink law, the guess does not (CHECKED)

`edge_sidewaves.py`. On a fine grid of t far above the edge (10 points per ring spacing) I fit F(t) t by waves with
the phases (main phase - t ln n), n = 1 ... c-1, and read off the size of each. The fit explains 95 to 99.8% of F. Sizes
relative to the main wave (for an even state both ends of the window add to the main wave; this is why the guess shows
n^(-1/2)/2 and not n^(-1/2)):

c = 13, x from 12 to 20 (ln(t/2 pi) = 6.0):

| n | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| even guess | 0.326 | 0.266 | 0.230 | 0.206 | 0.188 | 0.174 | 0.163 | 0.154 | 0.146 | 0.138 | 0.133 |
| best family state | 0.229 | 0.187 | 0.162 | 0.145 | 0.132 | 0.122 | 0.114 | 0.108 | 0.103 | 0.097 | 0.094 |
| **true state** | 0.096 | 0.118 | 0.074 | 0.125 | **0.023** | 0.127 | 0.056 | 0.078 | **0.023** | 0.127 | **0.019** |
| Lambda(n)/(sqrt(n) ln(t/2 pi)) | 0.082 | 0.106 | 0.058 | 0.120 | 0 | 0.123 | 0.041 | 0.061 | 0 | 0.121 | 0 |

* In the guess and in the family all n are there, falling like n^(-1/2). **The family cannot change this**: the factor
  H_c of section E2 is common to all its members.
* In the true state the prime powers are there with the size Lambda(n)/(sqrt(n) ln(t/2 pi)), and n = 6, 10, 12 are
  5 to 8 times smaller than in the guess and fall with t.

**With no fitted number** (`edge_szego2.txt`, part 1; the prediction is the full minimiser of section E6, which is
Botha's weight c_n/ln t in first order and 2 c_p c_q/ln^2 t for n = pq in second order). Measured / predicted, mean
over the n of each kind (smallest .. largest):

| c | band of x | primes | higher prime powers | other n (second order) |
|---|---|---|---|---|
| 5 | 4-10, 10-25, 25-60 | 1.00, 0.99, 1.00 (0.99 .. 1.00) | 1.05, 1.00, 1.00 | - |
| 8 | 4-10, 10-20, 20-40 | 1.04, 1.02, 1.02 (1.00 .. 1.07) | - | 1.33, 1.27, 0.94 (n = 6) |
| 13 | 3-6, 6-12, 12-20 | 1.04, 1.03, 1.03 (0.97 .. 1.09) | 1.03, 1.04, 1.05 | 1.14, 1.10, 1.12 |
| 20 | 3-5, 5-8, 8-12 | 1.08, 1.09, 1.04 (1.00 .. 1.19) | 1.21, 1.17, 0.96 | 1.5, 1.3, 1.0 (0.5 .. 2.0) |
| 30 (N = 1440) | 2.5-4, 4-6.3 | 1.17, 1.18 | 1.16, 1.15 | 1.2, 1.7 (0.2 .. 2.1) |

Example, c = 20, x from 8 to 12, measured / predicted: n = 3: 0.120/0.121; 6: 0.021/0.024; 7: 0.131/0.125; 8: 0.050/0.057;
9: 0.081/0.075; 11: 0.129/0.121; 13: 0.119/0.119; 14: 0.024/0.023; 15: 0.024/0.028.

So Botha's kink law holds on our ground states to about 1% at c = 5 and to 3 to 9% at c = 8 to 20, in first and second
order. (c = 30 is 17% high; that state has its ring top at only 7 times the edge.) Classes where two values of n have
the same frequency (n n' = c, for example 4 and 5 at c = 20) are left out of the table.

**This is the reason for the slow convergence of section E4**, and for the "ripple" of the earlier experiments: any
state made of smooth pieces carries all the side waves of the guess, and cannot drop the ones that the true state
does not have.

---

## E6. Why the true side waves have this size (FORMAL, short)

Far above the edge write an even state as F(t) t = 2 Re[ W(t) A(t) P(t) ], W = main wave of the even guess, A = factor
of the main wave, P(t) = 1 + sum over 2 <= n < c of b_n n^(-1/2 - it). The even guess has b_n = 1/2 for all n.
By the Landau-Gonek formula the mean of (m/n)^(i gamma) over the zeros near height t is -Lambda(m/n)/(sqrt(m/n) Omega)
when m/n is a whole number, and 0 otherwise (Omega = ln(t/2 pi)). So

    mean of |P|^2 over the zeros  =  sum_n b_n^2/n  -  (2/Omega) sum over n | m, n < m of  b_n b_m Lambda(m/n)/m,     b_1 = 1.

This is a quadratic form, b^T M b with M = D - T/Omega. Its smallest value with b_1 = 1 is mu(Omega) = 1/(M^-1)_11,
reached for b = M^-1 e_1/(M^-1)_11. In powers of 1/Omega:

    b_n = Lambda(n)/Omega  (prime powers only),      b_6 = 2 Lambda(2) Lambda(3)/Omega^2,  ...,
    mu(Omega) = 1 - (1/Omega^2) sum_{n<c} Lambda(n)^2/n + ...

The relative size of the side wave is b_n/sqrt(n) = c_n/Omega: **Botha's kink weight, and his chain weight 2 c_2 c_3
in second order.** So the kink law is the statement "the side waves are chosen so that the sum over the zeros is
smallest". The side waves can be chosen freely because changing them costs nothing in the norm and nothing below the
edge (a wave that lives only above the edge is a tiny bump of width 1/(4 pi c) at the point lambda/n).
Section E5 is the check: 1% at c = 5.

Not proved here: that the minimiser of the mean over the zeros is the exact eigenfunction (Botha proves the kink law
from the eigen-equation, at fixed window, in position space); the use of Landau-Gonek near the edge; the dropping of
the term Re(W^2 A^2 P^2) ("random phases").

---

## E7. The main wave: two closed models (FORMAL), and the test

With the side waves settled, the energy per unit of |A|^2 at height t is sigma(t) = Omega x (mean of |P|^2), and the
main-wave factor A is an analytic function of v with A(0) = 1 (section E3; F(0) is fixed). On the unit circle the
measure of the main wave is uniform in theta (this is the arcsec law of phase 3). So the problem is: make the integral
of |A|^2 sigma over the circle smallest with A(0) = 1. Szego's theorem gives the answer:

    smallest value  G = exp( mean of ln sigma over the circle ),         A(v) = sigma_+(0)/sigma_+(v),
    |A|^2 = G/sigma on the circle;      ln A(v) = - sum_{k>=1} c_k v^k,   ln sigma = sum_k c_k e^(i k theta);
    below the edge:  D(x) = ln A(-tan^2(p/2)),   delta = D/(-ln cos(p/2)) = 2 c_1 for small x;
    above the edge:  the zeros of F move up by (1/pi) sum c_k sin(k theta) ring spacings;
    energy of the state / energy of the even guess = G / (mean of the sigma of the even guess).

On the circle Omega = ln(4c) - ln|1 - v|. Two choices of sigma:

* **Model 1** (`edge_szego.py`): side waves as in the common factor H_c (b_n = 1 in the words of E6), sigma = H Omega - 2 S (H = sum_{n<c} 1/n,
  S = sum_{n<c} (1/n) sum_{k>=2, nk<c} Lambda(k)/k). This is H times (Lam - ln|1 - v|) with Lam = ln(4c) - 2S/H, and
  **Lam is 1.93 to 1.98 for every c from 5 to 1000** (it tends to ln 4 + Euler's constant = 1.9635). Compare the
  model of phase 3 (T11), which had ln(4c) in this place and gave delta = 1/ln(4c), 2 to 3 times too small.
  The Landau-Gonek formula itself is CHECKED: the mean of |H_c(rho)|^2 over the zeros in bands of x agrees with
  H - 2S/Omega within the error in all 44 bands (for example c = 20: 1.46/1.47, 1.72/1.73, 1.96/1.96, 2.14/2.14,
  2.28/2.28, 2.39/2.39 for x from 1.3 to 64).
* **Model 2** (`edge_szego2.py`): free side waves, sigma_true = Omega mu(Omega) of section E6.

### Test of model 1 against the exact family (it is a model of the family, not of the truth)

| c | weight of psi_8, psi_12: model 1 | exact family | energy / even guess: model 1 | exact family (psi_4, psi_8, ... only) |
|---|---|---|---|---|
| 5 | -0.230, -0.053 | -0.232, -0.053 | 0.928 | 0.932 |
| 8 | -0.233, -0.053 | -0.293, -0.049 | 0.926 | 0.902 |
| 13 | -0.234, -0.053 | -0.162, -0.041 | 0.926 | 0.958 |
| 20 | -0.235, -0.053 | -0.252, -0.053 | 0.925 | 0.930 |
| 30 | -0.235, -0.053 | -0.249, -0.048 | 0.925 | 0.929 |
| 40 | -0.235, -0.053 | -0.277, +0.012 | 0.925 | 0.924 |
| 50 | -0.235, -0.053 | -0.261, -0.045 | 0.925 | 0.923 |

Model 1 gives the mean of the exact numbers (weight -0.235 against a mean of -0.247; energy 0.925 against a mean of
0.928) and says that they do not change with c, which is what the exact numbers show. It does not give their scatter
from c to c (0.16 to 0.29). **A warning that I owe:** the symbol of model 1 is not the only reasonable one. For an
even state the side waves have half the size (b_n = 1/2), which gives sigma = a Omega - b with a = (3 + H)/4,
b = T1 + T2/2; that choice gives weights -0.19 to -0.20 and energy 0.94 to 0.95 (`edge_szego2.txt`, part 2), a little
worse. The difference between the two choices is the dropped term Re(W^2 A^2 P^2). So the agreement of model 1 to 2%
is partly luck; "within 20%" is the honest statement for this kind of model.

### Test of model 2 against the true states

Main wave above the edge, (size of the main wave of the true state / of the even guess)^2, measured by the fit of
section E5, against |A|^2 = G/sigma_true. The last column is the description of phase 3 (T11), kappa_eff/ln(t/2 pi)
with the measured kappa_eff of the same state:

| c | band of x | ln(t/2 pi) | measured | model 2 (no fitted number) | kappa_eff/ln (one measured number) |
|---|---|---|---|---|---|
| 5 | 4-10 | 4.15 | 0.597 | 0.650 | 0.513 |
| 5 | 10-25 | 5.06 | 0.523 | 0.524 | 0.420 |
| 5 | 25-60 | 5.96 | 0.447 | 0.441 | 0.357 |
| 8 | 4-10 | 4.62 | 0.438 | 0.653 | 0.508 |
| 8 | 10-20 | 5.42 | 0.421 | 0.541 | 0.433 |
| 8 | 20-40 | 6.11 | 0.405 | 0.473 | 0.384 |
| 13 | 3-6 | 4.70 | 0.759 | 0.744 | 0.608 |
| 13 | 6-12 | 5.40 | 0.552 | 0.626 | 0.530 |
| 13 | 12-20 | 6.00 | 0.518 | 0.552 | 0.477 |
| 20 | 3-5 | 5.04 | 0.715 | 0.762 | 0.564 |
| 20 | 5-8 | 5.53 | 0.558 | 0.670 | 0.514 |
| 20 | 8-12 | 5.97 | 0.617 | 0.607 | 0.476 |
| 30 (N = 1440) | 2.5-4 | 5.25 | 0.670 | 0.816 | 0.532 |
| 30 (N = 1440) | 4-6.3 | 5.71 | 0.593 | 0.719 | 0.489 |

Model 2 is right to 1% at c = 5 above x = 10, and within 2 to 20% at c = 13 and 20; at c = 8 it is 17 to 50% too
high, and at c = 30 (a state with a small matrix) 21% too high. The measured values themselves jump by about 10% from band to band (for example 0.558 then 0.617 at c = 20).
**This is the factor 1/ln of open point 3, now with its constant**: |A|^2 = G/(Omega mu(Omega)), about
G/(ln(t/2 pi) - (1/ln(t/2 pi)) sum_{n<c} Lambda(n)^2/n). It is not exactly 1/ln(t/2 pi); it tends to it for large t,
which is Botha's tail law.

Energy and valley:

| c | G | energy true / even guess: model 2 | measured (N) | delta: model 2 | measured |
|---|---|---|---|---|---|
| 5 | 2.570 | 0.907 | 0.858 (1920) | 0.371 | 0.655 |
| 8 | 2.748 | 0.880 | 0.798 (1920) | 0.368 | 0.781 |
| 13 | 3.062 | 0.871 | 0.817 (1920; falling) | 0.345 | 0.337 (falling) |
| 20 | 3.190 | 0.847 | 0.771 (1920); 0.766 (N to infinity) | 0.346 | 0.652 |
| 30 | 3.415 | 0.835 | 0.734 (1440) | 0.334 | 0.823 (small N) |
| 40 | 3.584 | 0.828 | 0.867 (800) | 0.324 | 1.044 (small N) |
| 50 | 3.638 | 0.817 | 0.750 (1040) | 0.325 | 1.191 (small N) |

* **kappa_eff.** The model explains about two thirds of the gain of the true state over the even guess (c = 5: 0.093 of
  0.142; c = 20: 0.153 of 0.234), and the slow fall with c. In numbers of rho: 7.46, 8.58, 10.36 against 7.06, 7.78,
  9.37 for c = 5, 8, 20: **6, 10 and 11% too high**. As a closed number: kappa_eff = G x (0.87 to 1.00), where the
  last factor is (rho of the even guess)/(3.317 x mean of sigma_even) and comes from the exact calculation of E4; it
  is 0.874, 0.941, 0.996, 0.979, 0.931, 0.935, 0.973 for c = 5 ... 50. So the old constant 3.317 with the random-phase
  symbol is right for the even guess to 0 to 13%, and model 2 gives kappa_eff = 2.25, 2.59, 3.05, 3.12, 3.18, 3.35,
  3.54 against the measured 2.13, 2.35, 2.86, 2.83 (c = 5 to 20) and about 2.7 to 3.0 (c = 30 to 50, uncertain).
* **delta: the closed model fails.** It gives 0.33 to 0.37 where 0.64 to 0.78 is measured (c = 13 agrees by
  accident). Model 1 gives 0.47. Only the exact minimisation of E4 gives 0.5 to 0.7.

Where the closed models go wrong (GUESS). delta is 2 c_1, the first cosine coefficient of ln sigma, and that is
decided near theta = pi, the edge itself. But near the edge the wave picture and the Landau-Gonek formula are both
poor, and that is where the energy is: **54 to 64% of eps comes from the zeros between 0.9 R and 1.6 R** (c = 5: 4.06
of 7.06; c = 20: 5.76 of 9.43), and 10 to 25% from the zeros just below the edge, which the circle does not contain at
all. The true state is larger than the even guess at the zeros between 0.9 R and R (by a factor 2.4, 1.6, 1.0, 1.5 at
c = 5, 8, 13, 20): it pays there to gain above. A closed model must treat the turning point exactly (the Airy region of T7) and keep the
term Re(W^2 A^2 P^2). This is the main open point.

---

## E8. What Botha's theorems fix, and what they do not

1. **The edge law is the end v = 1 of A(v)** (FORMAL). Near v = 1, sigma is about ln(1/|1 - v|), so the Szego
   solution has |A| = (constant)/sqrt(ln(1/|1 - v|)): in position, the state goes to zero like
   1/sqrt(ln(1/distance)), which is (a). The guess has A = 1 there: a plain jump.
2. **The Hadamard formula with the tail law gives the far end of the arcsec law, with a correction** (FORMAL from
   his theorems; CHECKED). With eps = rho delta_4 and delta_4 proportional to c^4.5 e^(-4 pi c):
   2 A^2 = -d eps/dL_B = 2 eps (4 pi c - 4.5 - d ln rho/d ln c), and the tail law says that the part of eps above
   height T is 2 A^2/(pi T). So the part of rho above x is

       rho (2/(pi x)) f,        f = 1 - (4.5 + d ln rho/d ln c)/(4 pi c),

   that is, the far end of the arcsec law (2/pi) arcsin(1/x) times f. Measured f per band of x (energy of the true
   state at the zeros of the band, `edge_szego2.txt` part 4; d ln rho/d ln c = 0.2 is used):

   | c | f predicted | measured f in the bands 5-8, 8-14, 14-30, 30-60 | mean |
   |---|---|---|---|
   | 5 | 0.925 | 1.04, 0.89, 0.82, 0.78 | 0.88 |
   | 8 | 0.953 | 0.91, 0.90, 0.84 | 0.88 |
   | 13 | 0.971 | 0.91, 1.05 | 0.98 |
   | 20 | 0.981 | 1.00, 1.01 | 1.00 |

   Agreement within the scatter of about 0.1 (his own error term is of relative size 1/ln T). So the far end of the
   arcsec law is now a theorem (his), and the arcsec law of phase 3 is its continuation down to the edge.
3. **The kink law is the side waves** (section E5).
4. **What they do not fix.** The number A^2 is tied to d eps/dc, not to eps itself: one more relation is needed to get
   rho(c), and that relation is the whole problem below and near the edge. His second-order constants are not uniform
   in c. His tail law has a term c_X/ln T with c_X = Lambda(c)/sqrt(c), which is not zero only when c is a prime
   power; see section E10.

---

## E9. The measured ratio R(t) = F_true(t)/F_even guess(t) over the whole range (tasks B and C)

Normalised at t = 0. States: c = 5, 8, 20 at N = 1920; c = 13 at N = 1920 with a warning (still moving with N); c = 30
at N = 1440 (ring top at 7 times the edge). For c = 40 and 50 the stored vectors have 60 digits, too few to evaluate F
between the ring points; only their ring coefficients are used.

**(1) Below the edge** (ring points; `edge_family_c*.txt`, part "BELOW THE EDGE"): R = cos(p/2)^(-delta(x)).

| c | x = 0.1 | 0.3 | 0.5 | 0.7 | 0.8 | 0.9 |
|---|---|---|---|---|---|---|
| 5 | 0.655 | 0.669 | 0.702 | 0.829 | (0.49) | 0.837 |
| 8 | 0.781 | 0.793 | 0.824 | 0.881 | 1.006 | 1.130 |
| 13 (warning) | 0.337 | 0.338 | 0.341 | 0.355 | 0.380 | 0.485 |
| 20 | 0.652 | 0.654 | 0.657 | 0.661 | 0.661 | 0.677 |

So delta is constant to 1 to 7% up to x = 0.5 and rises towards the edge, more at small c. (The value in brackets is
a ring point next to a zero of the guess.) Error of delta from the matrix size: below 1% at c = 5, 8; 2% at c = 20
(limit 0.64); at c = 13 the value fell from 0.42 (N = 960) to 0.34 (N = 1920) and the limit is not known.

**(2) Around the edge** (0.9 < x < 1.6): no smooth description. The ratio of the energies at the zeros, true / even
guess, band by band (0.9-1.0, 1.0-1.1, 1.1-1.3, 1.3-1.6): c = 5: 2.39, 0.60, 1.05, 1.05; c = 8: 1.58, 1.30, 0.97, 0.82;
c = 13: 0.99, 1.08, 0.84, 1.28; c = 20: 1.51, 0.99, 1.19, 0.89. Each band has only 2 to 50 zeros.

**(3) Above the edge** R is not a number, because the two states have different side waves. Three things describe it:

* *Size of the main wave*, squared: the table of section E7. Summary: it falls from about 0.7 at x = 3 to 0.45 at
  x = 40; model 2 describes it within 20% (c = 8: 50%), the form kappa_eff/ln(t/2 pi) within 3 to 23%.
* *Side waves*: section E5 (true state: kink law to 0 to 9%; guess: n^(-1/2)/2).
* *Energy at the zeros*, true / even guess per band (this is what enters eps):

  | band of x | c = 5 | c = 8 | c = 13 | c = 20 |
  |---|---|---|---|---|
  | 1.6-2 | 0.81 | 0.61 | 0.90 | 0.58 |
  | 2-3 | 0.66 | 0.61 | 0.80 | 0.69 |
  | 3-5 | 0.61 | 0.61 | 0.67 | 0.60 |
  | 5-8 | 0.53 | 0.38 | 0.52 | 0.47 |
  | 8-14 | 0.48 | 0.36 | 0.49 | 0.49 |
  | 14-30 | 0.41 | 0.37 | - | - |
  | 30-60 | 0.36 | - | - | - |

  Error of each entry about 10% (the ripple). On a fine grid of t instead of at the zeros the ratio is about 10% lower
  (1 to 17%).
* *Position of the zeros of F* (`edge_levels_c*.txt`): zero of the true F minus the nearest zero of the even guess,
  in ring spacings, mean +- error of the mean:

  | band of x | c = 5 | c = 8 | c = 13 | c = 20 | c = 30 (N = 1440) | model 2 |
  |---|---|---|---|---|---|---|
  | 2-3 | +0.062 +- 0.013 | +0.059 +- 0.013 | +0.057 +- 0.013 | +0.077 +- 0.009 | +0.102 +- 0.009 | +0.056 to 0.062 |
  | 3-5 | +0.047 +- 0.008 | +0.097 +- 0.011 | +0.063 +- 0.008 | +0.089 +- 0.007 | +0.099 +- 0.006 | +0.056 to 0.063 |
  | 5-8 | +0.043 +- 0.010 | +0.067 +- 0.008 | +0.076 +- 0.007 | +0.098 +- 0.006 | (+0.137) | +0.053 to 0.060 |
  | 8-14 | +0.041 +- 0.009 | +0.034 +- 0.006 | +0.056 +- 0.004 | (+0.147) | | +0.049 to 0.056 |
  | 14-30 | +0.041 +- 0.007 | +0.027 +- 0.004 | (+0.082) | | | +0.044 to 0.050 |
  | 30-60 | +0.041 +- 0.005 | +0.035 +- 0.005 | | | | +0.039 to 0.044 |

  (model 2: the smaller number is for c = 30, the larger for c = 5)

  Values in brackets are in the upper half of the ring of that state (ring tops at 119, 58, 29, 16, 7.1 times the
  edge); there the shift grows, an effect of the finite matrix. One level scatters by 0.04 to 0.12 around the mean.

**(4) Do delta, kappa_eff and the factor 1/ln come out of one formula?** No. They come out of one mechanism, and the
table in point 3 of section 0 says how well at each level of calculation.

**(5) Predictions for c = 30, 40, 50** (computed before looking at the true states; nothing fitted):

| c | delta (family: 2 members / 7) | a_8 c^2 (family) | rho (family, 7 members) | rho (model 2) | stored true state |
|---|---|---|---|---|---|
| 30 | 0.538 / 0.470 | 0.0061 / 0.0053 | 11.34 | 10.55 | N = 1440: delta 0.823, a_8 c^2 0.0093, rho 9.27 |
| 40 | 0.572 / 0.500 | 0.0065 / 0.0056 | 12.07 | 11.12 | N = 800: delta 1.044, a_8 c^2 0.0118, rho 11.64 |
| 50 | 0.559 / 0.475 | 0.0063 / 0.0053 | 13.06 | 11.75 | N = 1040: delta 1.191, a_8 c^2 0.0134, rho 10.80 |

**This is not a sharp test**, and I say so plainly: the stored states at these cut-offs have their ring top at 2.7 to 7
times the edge, and section E1 shows that delta and a_8 are then 1.1 to 1.7 times their limit (c = 20: 1.10 at ring
top 2, 0.69 at 8, 0.65 at 16). If the c = 20 behaviour holds (GUESS), the limits are about 0.74, 0.67, 0.77 for
c = 30, 40, 50, and the family is 15 to 38% low, against 13 to 22% low at c = 20. The predictions that
can be tested without new large runs are the side waves (E5: c = 30 agrees to 17%) and the main wave (E7).
A real test needs a ground state at c = 30 or more with the ring top above 15 times the edge; that is a large job and
was outside my rules.

---

## E10. c = 13, and prime-power cut-offs (task D, second half)

* CHECKED: the small delta at c = 13 is a property of the window, not an error of the run. The exact family, which does
  not know the true state, gives delta = 0.29 to 0.40 and a_8 c^2 = 0.0034 to 0.0047 at c = 13, against 0.5 to 0.7 and
  0.006 to 0.009 at the other cut-offs. The true state at c = 13 moves towards these values as N grows
  (delta = 0.99, 0.71, 0.42, 0.34 at N = 120, 240, 960, 1920).
* CHECKED: the cause inside the calculation is one number, the coupling of psi_4 and psi_8 through the zeros
  (off-diagonal over diagonal entry of the energy matrix): 0.262, **0.314, 0.174**, 0.260, 0.266, 0.274, 0.275 for
  c = 5, **8, 13**, 20, 30, 40, 50. A simple model with random phases (`edge_symbol.txt`, "model 1") gives 0.28, 0.23,
  0.32, 0.28, 0.27, 0.28, 0.29: right to 6% for c = 20 to 50, wrong at c = 8 and at c = 13.
* GUESS: the two ends of the window are waves with the frequencies +L/2 and -L/2. Their product has the frequency
  ln c, and by Landau's formula it does not average out over the zeros when c is a prime power: the mean is
  -Lambda(c)/(sqrt(c) ln(t/2 pi)). This is Botha's term c_X. For c = 20, 30, 40, 50 it is zero. Its sign in the energy
  depends on the phase between the two ends, so it can make the coupling larger (c = 8) or smaller (c = 13); at c = 5
  it happens to be small. I did not derive the sign. This would also say why "random phases" work at c = 20 to 50.
* OPEN: why the convergence in N is so slow at c = 13 (delta still falls by 20% from N = 960 to 1920, while at c = 20
  it falls by 6%).

---

## E11. The level shift (the corrected point 2 of the coordinator)

The fact to explain was: mean rest of the level formula far above the edge = 0.07 +- 0.01 ring spacings at c = 5, 8,
13, against 0.04 to 0.06 from the "edge phase" of T11.

* CHECKED (`edge_levels_c*.txt`, part 1): the level formula (T10.4, r0 = 0) describes the zeros of the **even guess**
  to about 0.03 (its rest is between -0.08 and +0.03 in all bands, mostly within 0.03). For the true states at
  N = 1920 and x above 5 the rest is +0.02 to +0.06 at c = 5, +0.03 to +0.05 at c = 8, +0.04 to +0.05 at c = 13
  (below the upper half of the ring).
* CHECKED (part 2, and the table in E9): level by level against the even guess, the true zeros are higher by 0.04
  (c = 5, flat from x = 3 to 60), 0.03 to 0.10 (c = 8), 0.06 to 0.08 (c = 13), 0.08 to 0.10 (c = 20). The shift grows
  when the levels come near the ring top (c = 20: 0.15 in the band 8-14, ring top at 16), so a sample taken from
  smaller matrices gives a larger mean. I think this is why the coordinator's mean (0.07) is above mine at c = 5 and 8.
* FORMAL: the shift is the angle of A(v) on the circle, (1/pi) sum c_k sin(k theta). Model 2 gives +0.06 for x from 2 to
  8, falling slowly to +0.04 at x = 30 to 60, with no fitted number and almost the same for every c. The edge phase of
  T11 was the same idea with the plain symbol ln(t/2 pi) (it gives 0.04 to 0.055). Sign right. Size, model against measured: c = 5: right at x = 2 to 3, then 20 to 40% too large up to x = 30;
  c = 8: 36% too small at x = 3 to 5, 60 to 80% too large at x = 8 to 30; c = 13: 0 to 25% too small; c = 20: 25 to
  45% too small. So the model gives the right size only as a mean over the cut-offs, and it does not give the
  differences from c to c.
* CHECKED: a finite family cannot make this shift far out. Its A(v) is a polynomial, smooth at v = 1, so its angle
  falls like 1/x. In the data the family removes the shift up to about x = 5 (rest -0.03 to +0.03) and not beyond
  (rest +0.03 to +0.04 for x above 14 at c = 5, 8). A shift that does not decay needs the logarithmic point of A at
  v = 1, that is, the edge law.

---

## E12. Things ruled out (CHECKED or by argument)

* **A multiplier that depends on t alone** (1/Omega_+(t) applied to the guess at all t): it would give D = -0.45 at the
  edge for c = 20; measured +0.07. The variable is v, not t.
* **The symbol ln(t/2 pi) alone** (T11): delta = 1/ln(4c) = 0.33 to 0.19, energy gain 2 to 3%. The side waves
  must be in the symbol.
* **A change of the guess inside the window**: the response to the missing outside part of the guess is a field of
  the form K_0(gamma sqrt(2r)), which lives within a distance 1/gamma^2 of the edge. Changes of order 1 in the valley
  can only come through the near-null states (the psi_8 ladder), as Luekens found.
* **The "mirror wave" and the oscillation with the offset m**: dropped, as the coordinator asked.

---

## E13. Open points

1. **A closed formula for delta.** The closed models give 0.33 to 0.47, the truth is 0.64 to 0.78. Needed: the
   problem of section E7 with the turning point treated exactly and with the term Re(W^2 A^2 P^2) kept.
2. **kappa_eff.** All three levels are 6 to 16% above the truth for c <= 20. Model 2 says kappa_eff grows slowly with
   c (2.25 at c = 5 to 3.5 at c = 50); the data look flat between 2.7 and 3.0 for c = 13 to 50 but are uncertain there.
3. **The exact family with free side waves.** The family of E4 should be given members that can change the side
   waves (for example the single terms u^(1/2) psi_n(m u/lambda) with small weights). I expect the gap of 6 to 16% to
   close; this is a small extension of `edge_family.py` and was not done for lack of time.
4. **Large-N true states at c = 30 to 50** (ring top above 15 times the edge) to test the predictions of E9 (5).
5. **Uniformity in c of Botha's laws**: his constants are for a fixed window; E5 shows that the kink law holds
   unchanged up to c = 20 in the form "minimiser of the Landau-Gonek mean". A proof would give model 2 a firm base.
6. **c = 13**: the sign of the prime-power term, and the slow convergence in N.
7. **The level shift**: flat in x where the model falls slowly; 0.08 to 0.10 measured at c = 20 against 0.055 to 0.058.

---

## E14. Files (all in `results/exp25_theory/`; nothing else was changed)

| script | output | what it is |
|---|---|---|
| `edge_check1.py` | `edge_check1.txt` | the one variable v: ratios of edge-normalised transforms (see the sign warning in E3); mean of H_c at the zeros |
| `edge_family.py` | `edge_family_c{5,8,13,20,30,40,50}.txt/.json/.npz` | the exact family calculation: energies, weights, delta, unit-norm form (Luekens), zeros band by band |
| same, 7 members at c = 20 | `edge_family_c20_J7.txt/.json` | (the main c = 20 file has 19 members) |
| same, other matrix sizes | `edge_family_c13_N{120,240,960}.*`, `edge_family_c20_N{240,960}.*` | the dependence on N, and Luekens's numbers |
| same, with the word `levels` | `edge_levels_c{5,8,13,20,30}.txt/.npz` | zeros of F above the edge and the size of the wave on a fine grid |
| `edge_symbol.py` | `edge_symbol.txt` | simple random-phase models for the coupling of psi_4 and psi_8, c = 5 to 100 |
| `edge_szego.py` | `edge_szego.txt/.json` | closed model 1; check of the Landau-Gonek formula |
| `edge_sidewaves.py` | `edge_sidewaves.txt/.json` | the side waves of the true state, the even guess and the family |
| `edge_szego2.py` | `edge_szego2.txt/.json` | closed model 2; side waves against the minimiser; Hadamard + tail law |

How to run (from the project root, one at a time; each needs less than 1 GB and less than 3 minutes):

    PYTHONPATH=src ./.venv/bin/python results/exp25_theory/edge_family.py 20 19 results/exp25/runs/c20_N1920.json levels 14
    PYTHONPATH=src ./.venv/bin/python results/exp25_theory/edge_sidewaves.py
    PYTHONPATH=src ./.venv/bin/python results/exp25_theory/edge_szego.py
    PYTHONPATH=src ./.venv/bin/python results/exp25_theory/edge_szego2.py

(`edge_family.py c members state.json [levels x_top]`; the variable EDGE_TAG adds a tag to the output names. The
closed-model scripts read the outputs of `edge_family.py` and `edge_sidewaves.py`, so run those first.)

Rules followed: memory under 1 GB, one process at a time, no job over 3 minutes, no ground-state or eigenvalue
computation at any c (only stored states were read), no process touched that I did not start, the two papers read as
text only, nothing committed or posted, `FINDINGS.md` and `phase3_proofs.md` not edited.
