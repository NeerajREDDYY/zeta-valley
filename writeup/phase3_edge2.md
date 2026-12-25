# Phase 3, second edge follow-up: the family calculation with free side waves

Written 25 December 2026 by the theory helper. This follows open point 3 of `writeup/phase3_edge.md` (section E13).
All numbers come from stored states and stored zeta zeros. No eigenvalue run and no ground-state run was made.
Nothing in this calculation is fitted to the true state: the true state is used only for the comparison.

Labels: **PROVED** (elementary and exact), **CHECKED** (by numbers), **FORMAL** (a derivation with gaps),
**GUESS**, **OPEN**.

Words used here (as in the earlier reports): c = lambda^2 is the cut-off, L = ln c, gamma = 2 pi c, the **edge** is at
R = 4 pi c, x = t/R, and sin p = x below the edge. F(t) is the transform of a state on the line. rho = eps/delta_4 is
the eigenvalue in units of the number delta_4 of the prolate guess; kappa_eff = rho/3.317. "Even guess" is the real
part of the prolate guess (psi_4 made zero-integral). The **extra factor** is D(x) = ln(F_state/F_even guess) at the
ring points below the edge; delta = D/(-ln cos(p/2)) at x = 0.1. "Ring top" is the highest ring point of a matrix
run, 2 pi N/L; in units of R it is N/(2 c L).

---

## 0. The result in short

1. **Yes, the gap closes** (CHECKED). I gave the family of `edge_family.py` new members: for every side wave
   n < c (and for n = 1) a set of free "edge-layer" functions, which are honest functions in the window. Then the
   sum over the zeta zeros was minimised over all weights. Result against the converged matrix runs:

   | c | rho, family | rho, true state (N = 1920) | delta, family | delta, true |
   |---|---|---|---|---|
   | 5 | 7.058 | 7.057 | 0.653 | 0.655 |
   | 8 | 7.767 | 7.782 (limit of the matrix runs about 7.772) | 0.776 | 0.781 (limit about 0.778) |

   So rho agrees to 0.01% (c = 5) and 0.07 to 0.2% (c = 8), delta to 0.3 to 0.6%. Before (smooth members only) the
   gap was 5 to 10% in rho and 8 to 17% in delta at these two cut-offs. The family state is the true state in every
   detail I looked at: the shape of the extra factor up to x = 0.87, the side waves, the size of the main wave, the
   positions of the zeros of F up to x = 30, and F at the zeta zeros one by one (rest 0.13% and 0.35%).

2. **At c = 13 and c = 20 the family comes out BELOW the largest stored matrix runs** (CHECKED as a number;
   the reading is in point 3):

   | c | rho, family | rho, stored state (N = 1920) | delta, family | delta, stored | ring top of the stored state |
   |---|---|---|---|---|---|
   | 13 | 9.354 | 9.493 (1.5% higher) | 0.307 | 0.337 | 28.8 R |
   | 20 | 9.040 | 9.433 (4.3% higher) | 0.562 | 0.652 | 16.0 R |

3. **Reading of point 2: the stored states at c = 13 and c = 20 are not converged in the matrix size; the family
   has no matrix size and gives the limit** (c = 13: CHECKED fairly well; c = 20: a claim that needs a test).
   At c = 13 the stored runs are still moving towards the family values (rho = 9.857, 9.597, 9.493 and delta = 0.415,
   -, 0.337 for N = 960, 1440, 1920), and with the limit 9.354 their excess falls like a clean power of N
   (5.4%, 2.6%, 1.5%). At c = 20 the matrix runs alone can be read in two ways: limit 9.37 (if the fast convergence
   has already begun) or about 9.0 to 9.1 (the family). The family method has one weak point, the rule for the zeros
   above the highest stored one; it could make the family value too low by up to about 1%, not by 4% (section F9).
   A matrix run at c = 20 with N = 2880 or 3840 decides (section F10 gives the numbers to expect).

4. **What was missing in the smooth family** (CHECKED, section F2): (a) the freedom at the two ends of the window
   and at every kink lambda/n, each with its own amplitude; this is the larger part; (b) enough smooth members:
   all prolate functions up to about psi_(4c), not 7 of them; at c = 20 this alone is 3% of rho; (c) the exact norm
   (the rule of T9.4 that `edge_family.py` used is 0.31% off at c = 5).
   The members at prime powers are enough: adding members at the other n changes rho by 0.05 to 0.13% only.
   The minimiser finds the kink law by itself: prime powers get Lambda(n)/(sqrt(n) ln), the other n almost nothing.

5. **Task B: neither simple shape is the true one, and the true shape changes with c** (CHECKED). Written as a
   series in v = -tan^2(p/2), the two shapes differ in one number, c_2/c_1: it is 0.5 for cos(p/2)^(-delta)
   ("form A") and 0 for (cos p)^(-delta/4) ("form B"). The family gives, with nothing fitted,
   **-0.63, -0.26, +0.20, +0.35 for c = 5, 8, 13, 20**; the true states at c = 5 and 8 have -0.63 and -0.26.
   So the true shape is steeper than both forms at c = 5 and 8, close to form B at c = 13, and closer to form A at
   c = 20. The runs also disagree because of the matrix size: small matrices are always nearer to form A, and the
   number falls as N grows (c = 13: 0.42, 0.40, 0.31, 0.23 for N = 240 to 1920; c = 20: 0.50, 0.45, 0.43).
   I agree with the coordinator's table `results/exp32/shape_vs_size.txt`. c = 20 is not special in kind: it is the
   cut-off where the number happens to be nearest to 0.5, and in the limit of a large matrix form A drifts there
   too (3% up to x = 0.8). Why the number changes with c: the calculation gives it, I have no formula for it (OPEN).

6. **Why c = 13 looks slow** (CHECKED numbers, the reason is a GUESS): every cut-off has first a slow part
   (the excess of the eigenvalue falls about like 1/N) and then a fast part (about 1/N^2). The change comes later for
   larger c: at N about 240 for c = 8, about 960 for c = 13, and (if the family is right) above 1920 for c = 20.
   So c = 13 is not an exception; c = 5 and c = 8 were simply fast. The new run c = 13, N = 1440 (rho = 9.597) lies
   on a smooth line between N = 960 and 1920.

7. **The level shift at c = 20 (open point 7 of the first edge report) is a matrix-size effect** (CHECKED in the
   family): the family has a flat shift of 0.05 to 0.06 ring spacings for x from 2 to 14, as the closed model 2 said
   (0.055 to 0.058). The stored state rises from 0.08 to 0.15 towards its ring top.

8. **Task C** (post-diction, section F7): with the right Airy number (Z = 1.58) the closed form gives zero 839 for
   c = 100 (found 835, registered 840). With the eigenvalue of the run the zero-by-zero law gives 829. The run has
   rho = 34.5, three times the eigenvalue of the window, because its ring top is at the edge.

9. **Corrections to my first edge report** are listed in section F8. The main one: its statements that the true
   delta at c = 20 has converged to about 0.64 and rho to 9.37 are not safe any more.

10. **Not done** (section F9): c = 30 (not possible inside the limits with the stored data); two checks of the tail
    rule that I wrote but could not run, because from 05:13 on the memory check refused every new job (a large job
    of the coordinator, c = 30 with N = 1920, holds the memory). The commands are in section F12.

---

## F1. The family (what was added)

The old family (`edge_family.py`): the even guess plus the smooth members psi_6, psi_8, ..., each made zero-integral
and even. All smooth members have the same side waves as the guess (the common factor H_c), so they cannot change
them. That was the reason for open point 3.

**New members** (PROVED: elementary, exact transforms). Every function g on the window [1/lambda, lambda] is allowed
in the Weil form; its energy is 2 x (sum over the zeta zeros of F(gamma)^2) divided by its norm. I use, for a point
n (n = 1 is the end of the window, n >= 2 is the kink at u = lambda/n), a centre s and a width a:

    below the point (1/lambda <= u <= lambda/n):   g(u) = u^(1/2) Re or Im of (n u/lambda)^(a - i s)
        transform:  B(w) = [ lambda^w n^(-w) - lambda^(-w) (n/c)^(a - i s) ] / (a - i s + w)
    above the point (lambda/n <= u <= lambda, n >= 2):   g(u) = u^(1/2) Re or Im of (n u/lambda)^(-(a + i s))
        transform:  B(w) = [ lambda^w n^(-(a + i s)) - lambda^w n^(-w) ] / (w - a - i s)

On the line w = 1/2 + i t each of these is a bump of width a at the height t = s, with the phase of the side wave n.
In the window it is a function that is large only near the point lambda/n (within a relative distance 1/s).
So a set of them with centres s from 0.85 R upwards gives every side wave its own free amplitude at every height.
(For a divisor n of c the "above" member at n is the mirror image of the "below" member at c/n, so it is left out.)

* Centres: from 0.85 R upwards, equally spaced in the slow phase of the edge wave (step 0.5 radian for n = 1 and
  1.0 radian for n >= 2; this is 1.4 or 2.9 in t at the edge and grows with x), up to 0.3 x the highest zero used
  (about 18 R). Width a = 0.75 x step. Numbers of new members: 274 (c = 5), 588 (c = 8), 1766 (c = 13), 3664 (c = 20).
* Families: S = smooth members only; M = members at n = 1; P = members at the prime powers n < c; O = members at the
  other n. "S+M+P" is the smallest set that can make "side waves only at prime powers"; "S+M+P+O" is everything.
* **Smooth members**: psi_4, psi_6, ... up to psi_28 (c = 5), psi_40 (c = 8), psi_64 (c = 13), psi_92 (c = 20).
  That is all prolate functions up to about 4c + 12 (4c is the number of functions that fit in the window).
  `edge_family.py` had 7 members (19 at c = 20). The script now computes them itself (same formulas; the old values
  are reproduced exactly).
* **Zeros**: all zeta zeros from the first one up to 60 R (3239, 5633, 9911, 16281 zeros). The zeros above 60 R are
  counted by a rule (the "tail rule"): the band from 30 R to 60 R is counted 2.27 times. The tail is 1.0 to 1.1% of
  rho. This rule is the weak point of the method; see F9.
* The zeros deep in the valley (3 at c = 13, 27 at c = 20), which `edge_family.py` left out, are now included. For
  this they were computed again with 85 digits, because a smooth member is there a small difference of large
  numbers. They change nothing (c = 20: 9.0398 with them, 9.0398 without).
* **The norm is now exact** (PROVED): for a function on the window, norm^2 = (1/L)(F(0)^2 + 2 x sum over the ring
  points of F(t_j)^2). `edge_family.py` used the rule of T9.4, which is an expansion in 1/c. Its error in rho:
  0.31% at c = 5, 0.07% at c = 8, 0.02% at c = 13, 0.004% at c = 20 (the old values were too high).
* **A penalty on the weights of the new members is needed** (CHECKED). Without it the minimiser takes weights of
  10^14 to 10^17 and builds large smooth functions out of the new members; then "F(0) fixed" no longer fixes the
  norm and rho falls towards zero, which means nothing. With the penalty mu^2 x (sum of squares of the new weights),
  in units where the edge wave of the guess and the peak of each new member are 1, the new part stays of the size
  of the edge wave (largest weight 4 to 22, mean 1). The energy that I report is always the true energy of the
  state found; the penalty is not in it. Reference mu = 0.03. Changing mu by a factor 100 changes rho by 0.1%
  (table in F2).

---

## F2. The eigenvalue and delta

### The main table (reference runs, mu = 0.03; files `edge2_family_c5.txt`, `_c8`, `_c13`, `_c20`)

| c | even guess | S (smooth only) | S+M | S+M+P | S+M+P+O | stored true state, N = 1920 | family / stored |
|---|---|---|---|---|---|---|---|
| 5 | 8.196 | 7.443 | 7.080 | **7.058** | (no other n) | 7.057 | 1.0001 |
| 8 | 9.739 | 8.495 | 7.833 | 7.771 | **7.767** | 7.782 | 0.9981 |
| 13 | 11.612 | 10.616 | 9.529 | 9.362 | **9.354** | 9.493 | 0.9854 |
| 20 | 12.234 | 10.678 | 9.352 | 9.052 | **9.040** | 9.433 | 0.9584 |

kappa_eff of the family: 2.13, 2.34, 2.82, 2.73 for c = 5, 8, 13, 20.

Without the members at n = 1 (S+P+O) rho is 7.064 (S+P), 7.784, 9.402, 9.088: the members at the kinks do most of
the work, the members at the window ends add 0.1 to 0.5%.

| c | delta at x = 0.1: S | full family | stored true state, N = 1920 | a_8 c^2 (Luekens' number): family | stored |
|---|---|---|---|---|---|
| 5 | 0.601 | **0.653** | 0.655 | 0.00855 | 0.00857 |
| 8 | 0.663 | **0.776** | 0.781 | 0.00947 | 0.00953 |
| 13 | 0.294 | **0.307** | 0.337 | 0.00361 | 0.0040 |
| 20 | 0.509 | **0.562** | 0.652 | 0.00646 | 0.0075 |

The limits of the matrix runs at c = 5 and c = 8 (each step in N divides the excess by 4 to 5 there): rho = 7.0563
and 7.772, delta = 0.655 and 0.778. The family is at 7.058 and 7.767, 0.653 and 0.776.

### How the result depends on the choices (CHECKED)

Number of smooth members (full family, mu = 0.03). The last member is psi_(2J+2); 4c = 20, 32, 52, 80.

| c | J = 7 | 13 | 19 | 25 | 31 | 37 | 45 |
|---|---|---|---|---|---|---|---|
| 5 | 7.0583 | 7.0578 | 7.0559 | | | | |
| 8 | 7.7805 | 7.7679 | 7.7665 | 7.7647 | | | |
| 13 | 9.4047 | 9.3858 | 9.3828 | 9.3562 | 9.3543 | | |
| 20 | 9.3227 | 9.2338 | 9.1997 | 9.1288 | 9.0571 | 9.0419 | 9.0398 |

So the fall stops when the members reach psi_(4c): at c = 13 between J = 25 and 31, at c = 20 between J = 37 and 45.
With 7 members (as in my first report) c = 20 is 3% too high. This is new: **the true state needs all the smooth
functions of the window, not a few low ones**. The high members matter more as c grows (0.01%, 0.2%, 0.5%, 3%).

Penalty (full family): mu = 0.3, 0.1, 0.03, 0.01, 0.003 gives 7.0614, 7.0594, 7.0578, 7.0567, 7.0552 (c = 5);
7.7760, 7.7703, 7.7665, 7.7645, 7.7620 (c = 8); 9.3690, 9.3605, 9.3543, 9.3477, 9.3410 (c = 13);
9.0568, 9.0475, 9.0398, 9.0333, 9.0266 (c = 20).

Centres of the new members (coarser: steps 1.0 and 2.0; finer: 0.25 and 0.5, at c = 13: 0.35 and 0.7):

| c | coarser | reference | finer / other |
|---|---|---|---|
| 5 | 7.0556 | 7.0578 | 7.0474 |
| 8 | 7.7710 | 7.7665 | 7.7577 |
| 13 | 9.3638 | 9.3543 | 9.3759 |
| 20 | 9.0535 | 9.0398 | 9.0594 (finer at n = 1), 9.0474 (centres from 0.7 R) |

delta changes by less than 0.005 in all of these runs, and c_2/c_1 by less than 0.01.

**Accuracy of the family values: about 0.2%**, from these tables. Note that the finest sets come out 0.1 to 0.2%
below the limits of the matrix runs at c = 5 and c = 8 (7.047 against 7.056; 7.758 against 7.772). A true upper bound
cannot do that. So at this level the minimiser is using the tail rule (F9). The family values are "upper bounds
for the eigenvalue of the window" only as far as the tail rule is right.

---

## F3. Below the edge: the extra factor and its shape up to x = 0.8

D/s divided by its value at x = 0.1, for the two forms s_A = -ln cos(p/2) and s_B = -(1/4) ln cos p. A good form
gives 1.000 everywhere. "True" is the stored state at N = 1920.

| c | state | A: x = 0.3 | x = 0.6 | x = 0.8 | B: x = 0.3 | x = 0.6 | x = 0.8 |
|---|---|---|---|---|---|---|---|
| 5 | true | 1.021 | 1.145 | 0.748 | 1.010 | 1.078 | 0.652 |
| 5 | family | 1.021 | 1.145 | 0.747 | 1.010 | 1.078 | 0.651 |
| 8 | true | 1.015 | 1.086 | 1.289 | 1.004 | 1.026 | 1.119 |
| 8 | family | 1.015 | 1.086 | 1.290 | 1.004 | 1.027 | 1.120 |
| 13 | true (N = 1920) | 1.004 | 1.027 | 1.130 | 0.993 | 0.972 | 0.992 |
| 13 | family | 1.005 | 1.032 | 1.144 | 0.994 | 0.976 | 1.004 |
| 20 | true (N = 1920) | 1.003 | 1.011 | 1.014 | 0.992 | 0.955 | 0.886 |
| 20 | family | 1.005 | 1.020 | 1.031 | 0.994 | 0.964 | 0.901 |

(The ring points used are the nearest ones: x = 0.124, 0.311, 0.621, 0.808 at c = 5 and so on. At c = 5 the point
x = 0.808 is an irregular one, a zeta zero is close; the family reproduces even that.)

At c = 5 and c = 8 the family and the true state agree at every ring point up to x = 0.87 to better than 1% of D.
At c = 13 and c = 20 the family differs from the stored state in the direction in which the stored states move
when N grows (F5).

The same thing as one number. Fit D = -(c_1 (v + v^3/3) + c_2 v^2) on the ring points with 0.04 < x < 0.62, where
v = -tan^2(p/2). Form A has c_2/c_1 = 0.5, form B has c_2/c_1 = 0. A negative number means: steeper than both.

| c | stored true state, N = 1920 | full family | smooth members only (S) | closed model 1 of the first report | plain symbol (T11) |
|---|---|---|---|---|---|
| 5 | -0.628 | -0.625 | -0.44 | 0.35 | 0.40 |
| 8 | -0.257 | -0.262 | -0.14 | 0.35 | 0.41 |
| 13 | +0.233 | +0.195 | +0.15 | 0.34 | 0.42 |
| 20 | +0.426 | +0.350 | +0.30 | 0.34 | 0.43 |

(Closed models: `edge2_shape_model.txt`. They give the same number for every c.)

---

## F4. Above the edge

### Side waves (same fit as `edge_sidewaves.py`; size relative to the main wave; a star marks a prime power)

| c, band of x | n | even guess | family | true state | kink law Lambda(n)/(sqrt(n) ln(t/2 pi)) |
|---|---|---|---|---|---|
| 5, 4 to 10 | 2* | 0.338 | 0.130 | 0.130 | 0.118 |
| | 3* | 0.276 | 0.151 | 0.152 | 0.153 |
| | 4* | 0.239 | 0.102 | 0.104 | 0.084 |
| 5, 25 to 60 | 2*, 3*, 4* | 0.45, 0.37, 0.32 | 0.086, 0.104, 0.065 | 0.087, 0.106, 0.066 | 0.082, 0.106, 0.058 |
| 8, 4 to 10 | 3* | 0.256 | 0.140 | 0.143 | 0.137 |
| | 5* | 0.196 | 0.153 | 0.159 | 0.156 |
| | 6 | 0.183 | 0.040 | 0.042 | 0 |
| | 7* | 0.174 | 0.159 | 0.170 | 0.159 |
| 13, 6 to 12 | 2*, 3*, 4* | 0.34, 0.27, 0.24 | 0.108, 0.130, 0.082 | 0.109, 0.132, 0.083 | 0.091, 0.118, 0.064 |
| | 5*, 7*, 11* | 0.21, 0.18, 0.14 | 0.135, 0.134, 0.133 | 0.139, 0.141, 0.144 | 0.133, 0.136, 0.134 |
| | 6, 10, 12 | 0.19, 0.15, 0.14 | 0.029, 0.026, 0.022 | 0.029, 0.029, 0.023 | 0 |
| 20, 5 to 8 | 3*, 7*, 11* | 0.28, 0.18, 0.15 | 0.134, 0.135, 0.138 | 0.138, 0.140, 0.144 | 0.115, 0.133, 0.131 |
| | 13*, 17*, 19* | 0.13, 0.12, 0.11 | 0.142, 0.132, 0.124 | 0.146, 0.135, 0.135 | 0.129, 0.124, 0.122 |
| | 6, 12, 14, 15, 18 | 0.20, 0.14, 0.13, 0.12, 0.11 | 0.030, 0.030, 0.031, 0.040, 0.007 | 0.035, 0.035, 0.036, 0.046, 0.014 | 0 |

So the family has the side waves of the true state: 0.92 to 1.01 of it at the prime powers, and the small second-order
waves at the other n too. Nobody told it the kink law: it comes out of the minimisation. (All bands and all n are in
the output files.)

### The size of the main wave (square of the wave, family and true state, each divided by the even guess)

| band of x | c = 5: true / family | c = 8 | c = 13 | c = 20 |
|---|---|---|---|---|
| 1.15 to 1.5 | 1.136 / 1.137 | 1.003 / 1.001 | 1.291 / 1.278 | 1.430 / 1.361 |
| 1.5 to 2 | 0.892 / 0.893 | 0.718 / 0.717 | 0.826 / 0.817 | 0.840 / 0.791 |
| 2 to 3 | 0.552 / 0.552 | 0.567 / 0.565 | 0.790 / 0.782 | 0.620 / 0.604 |
| 3 to 5 | 0.567 / 0.565 | 0.535 / 0.532 | 0.613 / 0.603 | 0.551 / 0.520 |
| 5 to 8 | 0.512 / 0.519 | 0.340 / 0.335 | 0.445 / 0.440 | 0.405 / 0.378 |
| 8 to 14 | 0.453 / 0.451 | 0.323 / 0.329 | 0.422 / 0.447 | 0.431 / 0.387 |
| 14 to 30 | 0.377 / 0.344 | 0.331 / 0.311 | 0.368 / 0.428 | (ring top of the stored state at 16) |
| 30 to 60 | 0.321 / 0.311 | 0.312 / 0.251 | | |

At c = 5 and c = 8 the family has the true main wave to 1% up to x = 14. Beyond the last centre (about 14 to 18 R)
the family has no freedom left and the agreement gets worse (up to 20% at c = 8 in the last band).
At c = 13 the difference is 1 to 2% up to x = 8. At c = 20 the family wave is 3 to 10% smaller than the wave of the
stored state in every band: it is the same wave with a smaller size (this is the 4% in rho).

At the zeta zeros themselves: sum of (true F - family F)^2 over the sum of (true F)^2, for all zeros above 1.05 R:
0.13% (c = 5), 0.35% (c = 8), 0.33% (c = 13), 1.0% (c = 20). For the even guess it is 17 to 38%, for the smooth
family 6 to 20%. The energy in bands of x agrees line by line at c = 5 and 8; for example c = 5, true / family:
1.776 / 1.773 (x from 0.9 to 1), 0.495 / 0.495, 0.592 / 0.592, 1.204 / 1.205, 0.563 / 0.563, 0.697 / 0.698,
0.665 / 0.664, 0.349 / 0.354, 0.214 / 0.214 (x from 8 to 14). At c = 20 the stored state has 4 to 5% more than the
family in every band from x = 0.9 to 14 (1.165 / 1.109, 1.888 / 1.820, 1.553 / 1.490, 1.162 / 1.108, 0.666 / 0.637,
1.036 / 0.991, 0.801 / 0.769, 0.449 / 0.428, 0.326 / 0.299), and the same amount above x = 14 (0.388 / 0.388).

### The level shift (positions of the zeros of F, in ring spacings; mean in bands of x)

| band of x | c = 5: true - guess / family - guess / true - family | c = 8 | c = 13 | c = 20 |
|---|---|---|---|---|
| 1.15 to 1.5 | +0.030 / +0.030 / 0.000 | +0.094 / +0.094 / 0.000 | +0.015 / +0.014 / +0.002 | +0.097 / +0.105 / +0.006 |
| 1.5 to 2 | +0.104 / +0.103 / 0.000 | +0.114 / +0.113 / +0.001 | +0.072 / +0.069 / +0.003 | +0.089 / +0.077 / +0.012 |
| 2 to 3 | +0.062 / +0.062 / 0.000 | +0.059 / +0.058 / +0.001 | +0.057 / +0.052 / +0.005 | +0.077 / +0.062 / +0.016 |
| 3 to 5 | +0.047 / +0.047 / 0.000 | +0.097 / +0.095 / +0.001 | +0.063 / +0.056 / +0.008 | +0.089 / +0.062 / +0.028 |
| 5 to 8 | +0.043 / +0.044 / -0.001 | +0.067 / +0.066 / +0.001 | +0.076 / +0.061 / +0.017 | +0.098 / +0.053 / +0.047 |
| 8 to 14 | +0.041 / +0.038 / +0.003 | +0.034 / +0.035 / -0.001 | +0.056 / +0.032 / +0.025 | +0.147 / +0.061 / +0.102 |
| 14 to 30 | +0.041 / +0.041 / 0.000 | +0.027 / +0.031 / -0.004 | +0.082 / +0.058 / +0.024 | |
| 30 to 60 | +0.041 / -0.014 / +0.055 | +0.035 / -0.055 / +0.090 | | |

(The third number is measured zero by zero, so it is more exact than the difference of the first two.)

* c = 5 and 8: the family has the level shift of the true state to 0.001 to 0.004 ring spacings up to x = 30. Beyond
  the last centre it has not (last line): there the family has no members.
* c = 20: the family has a flat shift of 0.053 to 0.062 for x from 2 to 14. The stored state has 0.08 to 0.15, rising
  towards its ring top at 16 R. The closed model 2 of the first report gave 0.055 to 0.058. So the "unexplained larger
  values at c = 20" (E11 and open point 7 there) are an effect of the finite matrix, if the family is right.
  The same at c = 13 above x = 5, in a weaker form.

---

## F5. The matrix size: the stored states move towards the family

Stored states at all sizes (rho and delta; the family has no matrix size):

| c | N: ring top / R | rho | delta | c_2/c_1 |
|---|---|---|---|---|
| 5 | 120: 7.5 | 7.513 | 0.785 | -0.50 |
| | 240: 14.9 | 7.148 | 0.682 | -0.60 |
| | 960: 59.6 | 7.061 | 0.656 | -0.63 |
| | 1920: 119 | 7.057 | 0.655 | -0.63 |
| | **family** | **7.058** | **0.653** | **-0.63** |
| 8 | 120: 3.6 | 8.799 | 1.081 | +0.03 |
| | 240: 7.2 | 8.441 | 0.968 | -0.07 |
| | 960: 28.9 | 7.812 | 0.789 | -0.25 |
| | 1920: 57.7 | 7.782 | 0.781 | -0.26 |
| | **family** | **7.767** | **0.776** | **-0.26** |
| 13 | 120: 1.8 | 14.017 | 0.988 | +0.13 |
| | 240: 3.6 | 11.341 | 0.711 | +0.42 |
| | 480: 7.2 | 10.231 | 0.505 | +0.40 |
| | 960: 14.4 | 9.857 | 0.415 | +0.31 |
| | 1440: 21.6 | 9.597 (new run of the coordinator; only its eigenvalue was read) | | |
| | 1920: 28.8 | 9.493 | 0.337 | +0.23 |
| | **family** | **9.354** | **0.307** | **+0.20** |
| 20 | 240: 2.0 | 11.960 | 1.101 | +0.47 |
| | 480: 4.0 | 10.380 | 0.839 | +0.50 |
| | 960: 8.0 | 9.617 | 0.690 | +0.45 |
| | 1920: 16.0 | 9.433 | 0.652 | +0.43 |
| | **family** | **9.040** | **0.562** | **+0.35** |

* CHECKED: at c = 5 and c = 8 the family is the end point of the matrix runs in all three numbers.
* CHECKED: at c = 13 all three numbers of the stored states are still moving, in the direction of the family.
  Excess of rho over the family value 9.354: 49.9%, 21.2%, 9.4%, 5.4%, 2.6%, 1.5% for N = 120 to 1920. The local
  power of N is 1.2, 1.2, 0.8, then 1.8 and 2.0 for the last two steps. At c = 5 the power is 2.2 to 2.4 throughout,
  at c = 8 it is 0.6 at first and 2.0 to 2.1 later. So with the family value as the limit, c = 13 behaves like c = 8,
  only later. If I ask instead which limit makes the last two steps a clean power law with the power 2.0 to 2.2 of
  c = 5 and 8, I get 9.36 to 9.37. The family says 9.354. This is the best support the family has at c = 13.
* c = 20: the three stored sizes 480, 960, 1920 are a perfect power law N^(-2.0) **if** the limit is 9.37 (this was
  the extrapolation of my first report). With the family value 9.04 the excess is 32%, 14.8%, 6.4%, 4.3% and the
  power is 1.1, 1.2, 0.6: c = 20 would then still be in its slow part, as c = 13 was up to N = 960. Both readings are
  possible from the matrix runs alone. OPEN until a larger matrix is run.
* CHECKED (but it is not independent support, see F9): in every sequence rho and delta move together along a line.
  Going down the line of the stored states to the delta of the family gives rho = 7.764 (c = 8; family 7.767),
  9.356 (c = 13; family 9.354), 8.99 (c = 20; family 9.04).
* A simple picture of what a finite matrix does to the state at c = 20 (CHECKED, numbers in F4): the stored state at
  N = 1920 is the family state with a larger extra factor (delta 0.65 in place of 0.56). This makes its wave at and
  above the edge larger by the same 4 to 5% in every band. It is not a local error near the ring top.

---

## F6. Task B: which shape, and why the runs disagree

1. **Neither form** (CHECKED). The family, which knows nothing of the true state, gives c_2/c_1 = -0.63, -0.26, +0.20,
   +0.35 for c = 5, 8, 13, 20 (form A: 0.5; form B: 0). The true states at c = 5 and c = 8 have the same numbers.
   In words, for the limit of a large matrix:
   * c = 5 and c = 8: steeper than both forms. D/s rises with x for both (F3).
   * c = 13: close to form B. Form B is flat to 2.4% up to x = 0.8, form A drifts by 14%.
   * c = 20: closer to form A. Form A drifts by 3% up to x = 0.8, form B by 10%.
   So one function of x times delta(c) does not describe the extra factor. I agree with the coordinator on this.

2. **Why the runs disagree among themselves: two reasons** (CHECKED).
   * *The matrix size.* Small matrices are nearer to form A, and c_2/c_1 falls when N grows, at every c (table in
     F5): c = 13 from 0.42 to 0.23 (limit 0.20), c = 20 from 0.50 to 0.43 (limit 0.35), c = 8 from +0.03 to -0.26.
     This is why form A is "flat to 1%" at c = 20 at every stored size: all four stored sizes have 0.43 to 0.50.
     My numbers for the stored states agree with `results/exp32/shape_vs_size.txt` where they can be compared
     (for example c = 20, N = 1920, form A at x = 0.3, 0.6, 0.8: 1.003, 1.011, 1.014 here; 1.003, 1.012, 1.013 there).
     The coordinator is right that the flatness at c = 20 does not go away with N inside the stored sizes. The family
     adds: in the limit the drift of form A at c = 20 is 3%, not 1%, and form A stays the better of the two.
   * *The cut-off itself.* After the matrix size is taken out there is a real change with c: -0.63, -0.26, +0.20,
     +0.35. It is not monotonic in the stored data at larger c: from the coordinator's table, at a ring top near
     7 R the number is about 0.40 (c = 13), 0.45 (c = 20), 0.2 (c = 30). So c = 20 is a local maximum, not the start
     of a trend. I could not run the family at c = 30 (F9).

3. **Is it the prime-power cut-offs 5, 8, 13?** OPEN, with one piece of evidence against "it is the side waves":
   the smooth family alone, which has the side waves of the guess, already shows the same order
   (-0.44, -0.14, +0.15, +0.30). The free side waves move the number by 0.05 to 0.18 only. So the change with c comes
   from the sum over the zeros near the edge acting on the smooth members psi_4, psi_8, psi_12, and not from the
   kink law. GUESS: it is the small number of zeros near the edge. In the picture of the first report (E7) c_2 is a
   mean over a circle, and the quarter of the circle next to the edge is the range 1 < x < 1.08. This range holds 2
   zeta zeros at c = 5, 3 at c = 8, 6 or 7 at c = 13, 12 at c = 20. A mean over 2 to 7 zeros is not a smooth density.
   The closed models, which use a smooth density, give 0.34 to 0.43 for every c. The family at c = 20 gives 0.35.
   Whether the number settles there for larger c is OPEN; the stored data at c = 30 (about 0.2 and falling with N)
   speak against it.

4. **Can the family say why c = 20 is special?** Only this much: it is not special in kind. The family reproduces the
   number at every c where it could be run, and at c = 20 the number happens to be nearest to 0.5. I have no formula
   that gives c_2/c_1 as a function of c. I say this plainly: the calculation predicts the shape, it does not explain it.

5. **Can the family say why c = 13 is slow?** Partly (F5). (a) c = 13 is not slower than c = 20 when the ring top is
   measured in units of the edge: at a ring top of about 15 R the excess of rho is 1.3% (c = 5), 5.4% (c = 13), 4.3%
   (c = 20, if the family is right). c = 13 looks slow because its limit values are unusually small (delta 0.31), so
   the same absolute error is a large relative error. (b) Every cut-off has a slow part first and a fast part later,
   and the change comes at larger N for larger c. GUESS for the slow part: above its ring top a matrix state can only
   have the plain wave of the two window ends; it cannot have side waves there, and it cannot have the kink law there.
   The family can. The energy of the wave above a height T falls only like ln(T)/T. I did not turn this into a
   formula. The small delta at c = 13 itself was explained in E10 of the first report (weak coupling of psi_4 and
   psi_8 through the zeros); the family confirms the value 0.31.

---

## F7. Task C: the last good zero at c = 100, done again (POST-DICTION: the answer was known)

File `edge2_lastzero.txt`. Found by the run (N = 924): zero 835 at 1225.9. Registered before the run: zero 840.

* The Airy number: arctan(Ai(Z)/Bi(Z))/pi = 0.01 at Z = 1.581, as the referee found. The script of phase 3 used 1.5.
  The coefficient is 2.51, not 2.4.
* Closed form with Z = 1.581 and nothing from the run: height 1230.6, **zero 839** (4 too high; with 1.5 it was 840).
* Zero-by-zero law with the eigenvalue of the run (log10 eps = -528.8443): **zero 829** (6 too low), as the referee
  found.
* The run has rho = eps/delta_4 = 34.5. The eigenvalue of the window is about 9 to 12 in these units. The run is
  3 times higher because its ring top is at 1.003 of the edge. This is the reason for the difference between the two
  laws. If the closed form is told that the errors of the run are 34.5/(9 to 12.3) times larger, it gives zero 833 or
  834. If the zero-by-zero law is given the eigenvalue of the window (any rho from 9 to 12.3) it gives zero 835.
* What I conclude, and what not: all four numbers are within 6 zeros (0.5% in height) of the found one, and the
  truth lies between "closed form, no eps" and "zero-by-zero, eps of the run". The two last variants hit 833 to 835,
  but they were made after the answer was known, and they use opposite assumptions, so they prove nothing. A fair
  rule for the next run must be chosen before that run. An extended script for the runs c = 64, 80, 90, 100
  (`edge2_lastzero_runs.py`) is written but was **not run** (memory check, F9); it reads the stored zero files only.

---

## F8. Corrections to `writeup/phase3_edge.md` (that file is not edited)

1. **Norm.** All rho values of the even guess and of the smooth family in the first report (sections 0, E4, E7) are
   too high by 0.31% at c = 5 and 0.07% at c = 8 (0.02% and less from c = 13 on), because the rule of T9.4 was used
   for the norm. Example: even guess at c = 5: 8.196, not 8.221. Nothing else changes.
2. **"The true delta at c = 20 has converged to about 0.64" and "rho = 9.37 for N to infinity"**: not safe. The
   family gives 0.56 and 9.04. See F5 for the two readings.
3. **E10, "the slow convergence in N at c = 13 is not explained"**: now partly explained (F6, point 5); and the limit
   values at c = 13 are rho = 9.35, delta = 0.307, a_8 c^2 = 0.0036.
4. **E11 and open point 7, the level shift at c = 20**: the larger values (0.08 to 0.15) belong to the finite
   matrix. The family has 0.05 to 0.06, as model 2 said.
5. **Open point 2, kappa_eff**: the family gives 2.13, 2.34, 2.82, 2.73 for c = 5, 8, 13, 20. The "6 to 16% too high"
   of all three levels of the first report came from the missing members, not from a missing effect.
6. **Section 0, point 5 and E4** (the level-8 coefficient from the smooth family, "0.0057 to 0.0064 against 0.0075
   at c = 20"): the full family gives 0.00646 at c = 20 and says that 0.0075 is a finite-matrix value.
7. **E4, "the exact family"**: seven smooth members were not enough at c = 13 and c = 20 (F2). The statement of E11
   that "a finite family cannot make the shift far out" stays true for the smooth family; the new members make it.

---

## F9. Checks, limits, and things that went wrong

**Checks that passed** (CHECKED):
* The new script reproduces `edge_family.py` exactly where both apply (same norm rule, 7 members): 8.2211 and 7.4866
  (c = 5), 9.7463 and 8.5836 (c = 8), 11.6139 and 10.8134 (c = 13), 12.2343 and 11.1516 (c = 20).
* The smooth members computed in the new script equal the stored ones (difference exactly 0).
* Two solvers (QR of the tall matrix; energy matrix with Cholesky) give the same numbers to all printed digits.
* The energy of every family state is also summed directly, zero by zero; it agrees with the table.
* The zeros deep in the valley do not matter (F1).

**The weak point: the tail rule** (CHECKED that it matters; its size at 60 R is only bounded, not measured).
The zeros above the highest stored one are counted by a rule: the top half of the stored range is counted
2.27 times. The minimiser can make exactly this band small. One test was run: at c = 20 with the zeros only up
to 20 R (in place of 60 R) the family gives rho = 8.77 and delta = 0.50, against 9.04 and 0.56. So a short list of
zeros gives a value that is 3% too low. With the list up to 60 R the tail is 3.5 times smaller (1.1% of rho in place
of about 4%). In that test the minimiser made the wave between 8 R and 20 R one third smaller (energy 0.20 in place
of 0.30 for x from 8 to 14), which is how it gains. Bounds on the error at 60 R:
* at c = 5 and c = 8 the family agrees with the converged matrix runs to 0.01 to 0.2% (0.1 to 0.2% low for the
  finest sets);
* at c = 13 the family (9.354) agrees with the limit read from the matrix runs (9.36 to 9.37);
* at c = 5 the true state is known far up (ring top 119 R): its real energy above 60 R is 0.060 and the rule
  gives 0.074 for it. So there the rule counts too much, not too little; the family makes up for it with a wave
  that is 11% smaller between 14 R and 30 R (0.125 against 0.141), and the total comes out right;
* in the worst case the whole gain at 20 R scales with the tail: then the value at c = 20 would be 0.9% low,
  that is 9.12 in place of 9.04.
So I give the family value at c = 20 as **9.04, possibly up to 9.13**. It cannot be 9.37 unless the method fails at
c = 20 in a way it does not fail at c = 5, 8, 13. The "line" check of F5 is not independent: the run with the short
list also lies on the line (delta 0.50, rho 8.77). The right test of the method is to repeat the run with the list
cut at 30, 40, 50 R, and to minimise on a short list and count the energy on the long one. I added both options to
the script (E2_XCUT, E2_XSOLVE). E2_XCUT was used once (the test above). **E2_XSOLVE was never run and is untested
code.** Commands in F12.

**c = 30 was not done.** The stored zeros of `edge_family_c30.npz` stop at 20 R, and the test above shows that
20 R is not enough. A proper run needs about 60 smooth members at 26 000 zeros (about 7 minutes) and about
5000 new members (near 1 GB). One attempt with the stored members (7 smooth members, zeros to 20 R,
`edge2_family_c30_J7.txt`) gave rho = 8.96 and delta = 0.62; **this number is not a result** (both the short list
and the 7 members make it wrong) and it used 979 MB.

**The memory rule (under 1 GB, one job at a time).**
* It was broken twice, early in this task, at c = 20: the first version of the solver (QR, 3670 columns) used an
  estimated 2 to 2.6 GB for about 80 seconds, and the next version 1.14 GB for about 8 seconds. The guard did not
  act and the system was fine. I then changed the solver (the energy matrix is built in place). Since then the
  largest use is 811 MB (c = 20, reference run); the c = 30 attempt reached 979 MB. The script prints its own peak.
* From 05:13 on, `tools/memcheck.py 1` answered NO (free 6.5 to 7.6 GB against the reserve of 8 GB), because the
  coordinator's job c = 30, N = 1920 has announced 17.4 GB. I started nothing after that. So these were not run:
  the tests of the tail rule, the extended last-zero script, and a second run of `edge2_shape_model.py` after a
  change of its last three printed lines (its table is unchanged; the three lines in `edge2_shape_model.txt` were
  written by hand in the first version and say "0.38 to 0.45", where the table gives 0.34 to 0.44).
* I touched no process that I did not start. Nothing was committed. No earlier file was edited.

**Other limits.**
* The family has no members above about 18 R, so it does not describe the wave above 30 R (last lines of the tables
  in F4).
* The penalty mu is a choice. Between 0.3 and 0.003 the result moves by 0.1%, and smaller mu always gives a lower
  value. I did not go below 0.003.
* The true state at c = 13 and c = 20 is not known well enough to say how good the family is there. What is
  compared in F3 and F4 for these two cut-offs is the family against a state that is itself 1.5% or 4% off.

---

## F10. Numbers that can be tested (written before any such run; today 25 December 2026, about 05:30)

1. **c = 13, N = 3840** (ring top 57.6 R): rho = 9.39 (between 9.37 and 9.42), delta = 0.315 +- 0.006, c_2/c_1 = 0.20 +- 0.02.
   (Family limit 9.354 plus a quarter of the present excess.) If rho comes out above 9.43, the family is wrong at c = 13.
2. **c = 20, N = 3840** (ring top 32 R): the family says rho between 9.14 and 9.28 and delta between 0.58 and 0.61
   (limit 9.04 to 9.13, and the excess divided by 2 to 4 as at c = 13 between 14 R and 29 R). The old reading (limit
   9.37, power law N^-2) says 9.386 and delta 0.643. These two do not overlap. At N = 2880 (ring top 24 R): family
   9.21 to 9.33, old reading 9.40.
3. **Limits for a very large matrix**: c = 13: rho = 9.35, delta = 0.307, a_8 c^2 = 0.0036, kappa_eff = 2.82.
   c = 20: rho = 9.04 to 9.13, delta = 0.56 to 0.57, a_8 c^2 = 0.0065, kappa_eff = 2.73 to 2.75, level shift 0.05 to
   0.06 for x from 2 to 14, c_2/c_1 = 0.35.
4. The run c = 13, N = 1440 was finished by the coordinator while I worked (file time 05:08). Its rho = 9.597 lies
   between the two simple interpolations of N = 960 and 1920 (9.59 with the family limit and a power law, 9.64 on a
   straight line in ln N). I had not written a number down before the file appeared, so this is not a prediction.

---

## F11. Open points

1. The tail rule of the family at 60 R: measure its error (commands in F12). This decides how firm point 2 of
   section 0 is at c = 20.
2. c = 20: which limit, 9.04 to 9.13 or 9.37. Needs N = 2880 or 3840.
3. A formula for c_2/c_1 (the shape) as a function of c, and for delta. The family gives the numbers; the closed
   models of the first report do not (delta 0.33 to 0.47 against 0.31 to 0.78; shape 0.34 for every c).
4. Why a finite matrix converges slowly at first and like 1/N^2 later, and where the change comes.
5. The family at c = 30 to 50, where the stored states are far from converged (ring top 3 to 7 R). This would give
   kappa_eff and delta there without a large matrix. It needs more than 1 GB or a leaner script.
6. The family describes the true state completely at c = 5 and 8, so every question about the true state can now
   be asked of a small linear problem (a few hundred to a few thousand members) in place of a matrix with
   thousands of digits. I did not use this further.

---

## F12. Files (all in `results/exp25_theory/`; nothing else was changed) and commands

| file | what it is |
|---|---|
| `edge2_family.py` | the family calculation (all of sections F1 to F5). Usage in its first lines. |
| `edge2_run_all.sh` | all runs behind this report, one after the other, with the memory check before each |
| `edge2_family_c5.txt`, `_c8`, `_c13`, `_c20` (+ `.json`, `.npz`) | reference runs (13, 19, 31, 45 smooth members) |
| `edge2_family_c*_J*.txt` | other numbers of smooth members |
| `edge2_family_c*_coarse.txt`, `_fine`, `_mainfine`, `_xlow` | other sets of centres |
| `edge2_family_c20_nolow.txt` | c = 20 without the 27 zeros deep in the valley |
| `edge2_family_c20_x20.txt` | c = 20 with the zeros up to 20 R only (the test of the tail rule) |
| `edge2_family_c30_J7.txt` | the attempt at c = 30; not a result (F9) |
| `edge2_smooth_c*_J*_T*.npz` | stored values of the smooth members (intermediate data, 1 to 12 MB each) |
| `edge2_shape_model.py`, `.txt` | c_2/c_1 of the two closed models |
| `edge2_lastzero.py`, `.txt` | task C |
| `edge2_lastzero_runs.py` | task C for the runs c = 64, 80, 90, 100; **written, not run** |

Every run: from the project root, after `/usr/bin/python3 tools/memcheck.py 1` has printed OK.

    # the reference run at c = 20 (3.5 minutes, 811 MB); the other cut-offs are faster and smaller
    E2_JMAX=45 PYTHONPATH=src ./.venv/bin/python results/exp25_theory/edge2_family.py 20 results/exp25/runs/c20_N1920.json
    # everything:
    zsh results/exp25_theory/edge2_run_all.sh

    # NOT RUN (memory check refused): the tests of the tail rule.  Each takes some seconds; the smooth members are stored.
    # (a) the list of zeros cut at X times R (E2_XCUT was used once, with X = 20):
    for X in 10 30 40 50; do E2_JMAX=45 E2_TAG=_x$X E2_MU=0.03 E2_XCUT=$X PYTHONPATH=src ./.venv/bin/python \
        results/exp25_theory/edge2_family.py 20 results/exp25/runs/c20_N1920.json; done
    #     the same with  "8 results/exp24/theory_helper/extraN_c8_N1920.json"  and E2_JMAX=19, where the truth is known
    # (b) minimise with the zeros below 30 R, then count the energy with all zeros up to 60 R (E2_XSOLVE: untested code):
    E2_JMAX=45 E2_TAG=_h30 E2_MU=0.03 E2_XSOLVE=30 PYTHONPATH=src ./.venv/bin/python \
        results/exp25_theory/edge2_family.py 20 results/exp25/runs/c20_N1920.json
    # (c) the last good zero for four runs:
    PYTHONPATH=src ./.venv/bin/python results/exp25_theory/edge2_lastzero_runs.py

What a result of (a) and (b) would mean: if rho at c = 20 stays within 0.3% from X = 40 to 60, and if the value
counted with all zeros in (b) is within 0.3% of 9.04, the family value at c = 20 stands. If rho still rises with X
at 60, the limit is higher than 9.04 by about the last step.


---

# Fourth task (25 December 2026, 07:07 to 07:45): the four checks, the family against matrix 2400, and cut-off 30

Asked by the coordinator after the run c = 20 with matrix 2400 (FINDINGS F32.15 to F32.23). Rules as before: only stored
states and stored zeta zeros, no eigenvalue run, every job below 1 GB, one job at a time. Labels in this section:
**CHECKED** (by numbers), **HEURISTIC** (a rule read from the numbers, no derivation), **GUESS**.
Words: "cut X" means that only the zeta zeros below X times R are used and the rest is counted by the tail rule;
"centres up to S" means that the new members of the family sit at heights up to S times R.

## G0. In short

1. **All four checks were run. The weak point of section F9 is real, and its size is now measured** (CHECKED).
   The minimiser does gain from the tail rule when the new members sit near the band that the rule counts twice.
   The reference runs (centres up to 18 R, zeros up to 60 R) have a little of this gain in them. With the centres
   kept below 12 R the gain is gone (the value does not depend on the cut any more), and the number is then an
   honest **upper bound**. The truth lies near or between the two family values where it is known:

   | c | safe value of rho (upper bound) | delta | reference value in sections 0 to F10 | truth, where known |
   |---|---|---|---|---|
   | 5 | 7.0625 | 0.6545 | 7.0578, 0.6530 | 7.0563, 0.655 |
   | 8 | 7.7789 | 0.7796 | 7.7665, 0.7761 | 7.772, 0.778 |
   | 13 | 9.3938 | 0.3157 | 9.3543, 0.3072 | not known (matrix 2400: 9.446, 0.327) |
   | 20 | 9.0836 | 0.5714 | 9.0398, 0.5616 | not known (matrix 2400: 9.353, 0.633) |

   At c = 5 and c = 8 the safe value is 0.09% above the truth (it must be above; the rest is the gain from members
   above 12 R, which the safe family does not have). The reference value is 0.02% above the truth at c = 5 and
   0.07% below it at c = 8.

2. **c = 20: the value moves by 0.18% when the cut goes from 60 R to 40 R, and "9.04 to 9.13" still stands**
   (CHECKED for the upper end, HEURISTIC for the lower end). It can now be said more sharply:
   **rho for an infinite matrix at c = 20 is below 9.09** (upper bound), **and most likely between 9.04 and 9.08**
   (between the two family values); delta between 0.56 and 0.57. The old number 9.040 is the low end, not the
   middle. For c = 13: below 9.40, most likely 9.35 to 9.39, delta 0.307 to 0.316 (the coordinator's common curve:
   9.375 and 0.310, in the middle of this range).

3. **Family against matrix 2400 at c = 20** (CHECKED). In every number I looked at, the matrix states 960, 1920, 2400
   move towards the family as the matrix grows: delta 0.690, 0.652, 0.633 (family 0.571); shape number 0.446, 0.426,
   0.410 (family 0.359); coefficients below 8 R (the family follows matrix 2400 to 0.02 to 1.2%, better than it
   follows 1920 and 960). **The last place with no weight: the family has it at 1185 to 1191, that is 2.0 to 2.5%
   above the formula value 1162**, not at 1162 itself; the matrix states have 1304 (matrix 1920) and 1260 (matrix
   2400). The same small excess over the formula is there where the truth is known (c = 5: 0.9%, c = 8: 4.4%, family
   and matrix alike). So the 8.5% excess of matrix 2400 is the matrix size; the limit is about 1188.

4. **c = 30** (section G7; the range is HEURISTIC, the upper bound is CHECKED): **rho for an infinite matrix is below
   8.71 and most likely between 8.57 and 8.67; delta 0.665 to 0.69.** The largest stored state (matrix 1920, rho =
   9.169, delta = 0.802) is at least 5.3% above the limit, most likely 5.8 to 7.0%. The shape number is +0.05 to +0.09
   (close to form B). This rests on less than the values at c <= 20: see G7.

5. The last good zero, done again for the runs c = 64, 80, 90, 100 (post-diction), and the shape of the closed models
   with real output lines: section G5.

6. **What went wrong**: one job (the first at c = 30) reached 945 MB by my watch and 970 MB by its own count, nearer
   to the limit of 1 GB than I had planned (G9). Nothing went above 1 GB. Three jobs were refused by the memory
   check at 07:27 and run two minutes later. Computing time: 15.5 minutes in 117 jobs.

## G1. Check 1: the list of zeros cut at X times R

Final family (all n; at c = 5 all n are prime powers). As in the first test (X = 20), the centres of the new members
stop at 0.3 X R. CHECKED.

| cut X | c = 5 | c = 8 | c = 13 | c = 20 | delta at c = 20 |
|---|---|---|---|---|---|
| 10 R | 6.963 | 7.494 | 8.565 | 8.076 | 0.330 |
| 20 R | 7.008 | 7.700 | 9.211 | 8.767 | 0.502 |
| 30 R | 7.048 | 7.722 | 9.310 | 8.959 | 0.546 |
| 40 R | 7.051 | 7.742 | 9.356 | 9.024 | 0.559 |
| 50 R | 7.049 | 7.772 | 9.361 | 9.031 | 0.560 |
| 60 R (reference) | 7.058 | 7.767 | 9.354 | 9.040 | 0.562 |
| truth | 7.056 | 7.772 | | | |

**Plainly, for c = 20:** from 60 R down to 50 R the value moves by 0.10%, down to 40 R by 0.18%, down to 30 R by
0.9%, down to 20 R by 3.0%. So between 40 R and 60 R the value is steady to 0.2%. This scan alone cannot tell
whether 60 R is enough, because two things change with X at once (the zeros and the members). Sections G2 and G3
separate them.

## G2. Check 2: the held-out test (E2_XSOLVE)

The minimisation sees only the zeros below X R (with the tail rule on its own top band). The energy of the state it
finds is then counted with all zeros up to 60 R. "seen" is what the minimiser reports, "counted" is the second
number. CHECKED. (c = 20: members at prime powers only, to stay small with two matrices.)

| X | c = 8: seen, counted | c = 13: seen, counted | c = 20: seen, counted |
|---|---|---|---|
| 10 R | 7.494, 8.387 (+11.9%) | 8.565, 11.922 (+39%) | 8.114, 14.081 (+74%) |
| 20 R | 7.700, 7.919 (+2.8%) | 9.211, 9.759 (+6.0%) | 8.793, 9.717 (+10.5%) |
| 30 R | 7.722, 7.852 (+1.7%) | 9.310, 9.514 (+2.2%) | 8.979, 9.230 (+2.8%) |
| 40 R | 7.742, 7.804 (+0.8%) | 9.356, 9.424 (+0.7%) | 9.038, 9.126 (+1.0%) |

* The code path was untested before. It ran at the first try, and two things check it: the "seen" values are equal
  to the values of the cut scan (7.7418 at c = 8, X = 40; 8.7926 at c = 20, X = 20, prime powers), and for the
  smooth family alone, which has little room to use the rule, seen and counted agree to 0.1 to 0.3% from 30 R on.
* **The result is a clear yes: the minimiser gains from the rule.** At c = 8, where the truth is 7.772, the "seen"
  value is below the truth at every X and the "counted" value is above it. A value below the truth is not possible
  for an honest count.
* The gain falls by a factor 2 to 4 for every 10 R. Carried on to 60 R this gives 0.1 to 0.3% (HEURISTIC).
* The counted values are honest upper bounds. The clean row is 30 R (there the band that the rule uses, 30 to 60 R,
  was not seen by the minimiser at all): **rho at c = 20 is below 9.23**, from a state that never saw a zero above
  30 R. The matrix 2400 has 9.353.

## G3. Two more tests, which separate the two effects

**(a) All zeros up to 60 R, centres up to S R** (CHECKED). c = 20: prime powers only.

| centres up to (real highest centre) | c = 5 | c = 8 | c = 13 | c = 20 |
|---|---|---|---|---|
| 3 R | 7.0657 | 7.7918 | 9.4374 | 9.1644 |
| 6 R | 7.0640 | 7.7847 | 9.4007 | 9.1154 |
| 9 R | 7.0636 | 7.7829 | 9.3976 | 9.1011 |
| 12 R | 7.0625 | 7.7789 | 9.3938 | 9.0932 |
| reference rule, 18 R (13.5, 16.2, 17.5, 17.8 R) | 7.0578 | 7.7665 | 9.3543 | 9.0516 |
| 24 R (18.3, 21.9, 23.7, 22.8 R) | 7.0421 | 7.7362 | 9.3035 | 9.0098 |
| 30 R (24.7, 29.5 R) | 7.0083 | 7.7059 | | |
| truth | 7.0563 | 7.772 | | |

Up to 12 R the value falls slowly and stays above the truth (c = 5 and 8), as an honest calculation must. When the
centres come near the band above 30 R, which the rule counts 2.27 times, the value falls faster and goes below the
truth: by 0.2% and 0.5% at 24 R, by 0.7% and 0.9% at 30 R. That is the gain from the rule. The reference runs
(centres up to 18 R) sit where this has just begun. The check that the new option changes nothing: "18 R" with
prime powers at c = 20 gives 9.0516, the value of the reference run.

The state shows the same thing (c = 20, energy by bands, all n): with centres up to 18 R the wave is 16% smaller in
the band 30 to 60 R (0.077 against 0.092) and 20% larger between 14 and 30 R (0.213 against 0.177) than with
centres up to 12 R. The minimiser moves weight out of the band that counts twice.

**(b) A fixed set of members, the cut moved** (CHECKED). If the tail rule were exact, a fixed set of members would
give the same value for every cut.

| centres, cut | c = 5 | c = 8 | c = 13 | c = 20 (prime powers) |
|---|---|---|---|---|
| up to 6 R: cut 30, 40, 50, 60 R | 7.0697, 7.0691, 7.0666, 7.0640 | 7.7866, 7.7901, 7.7875, 7.7847 | 9.3910, 9.4088, 9.4053, 9.4007 | 9.0503, 9.1077, 9.1163, 9.1154 |
| up to 12 R: cut 30, 40, 50, 60 R | 6.9962, 7.0511, 7.0618, 7.0625 | 7.6523, 7.7418, 7.7716, 7.7789 | 9.2420, 9.3562, 9.3874, 9.3938 | 8.9139, 9.0384, 9.0808, 9.0932 |

With centres up to 6 R the value is the same to 0.1% from 40 R on. With centres up to 12 R the last step (50 to
60 R) is +0.01%, +0.09%, +0.07%, +0.14%, and the steps shrink by a factor 3 to 5 for every 10 R; what is left above
60 R is less than +0.01%, about +0.03%, +0.02%, and +0.05 to 0.09% (HEURISTIC). So with centres up to 12 R and
zeros up to 60 R the family value is honest to about 0.1% or better.

## G4. What follows: the safe values, and corrections to the sections above

**The safe rule: centres up to 12 R, zeros up to 60 R.** I chose "12 R" after looking at these scans, so the choice
is informed by c = 5 and c = 8, where the truth is known; any choice between 6 R and 12 R gives the same value to
0.1% at c <= 13 and to 0.25% at c = 20. Nothing else is changed, and nothing is fitted to a true state.

| c | rho | delta at x = 0.1 | shape number c_2/c_1 | a_8 c^2 | truth or largest matrix |
|---|---|---|---|---|---|
| 5 | 7.0625 | 0.6545 | -0.623 | 0.00856 | 7.0563; 0.655; -0.628 |
| 8 | 7.7789 | 0.7796 | -0.257 | 0.00952 | 7.772; 0.778; -0.257 |
| 13 | 9.3938 | 0.3157 | +0.208 | 0.00370 | matrix 2400: 9.446; 0.327; +0.222 |
| 20 | 9.0836 (prime powers only: 9.0932) | 0.5714 | +0.359 | 0.00657 | matrix 2400: 9.353; 0.633; +0.410 |

* **These are upper bounds** (CHECKED up to the small rest of G3b): every family state is a real function in the
  window, so its energy cannot be below the lowest eigenvalue. With the rest above 60 R: rho for an infinite matrix
  is below 7.063, 7.781, 9.396 and 9.09 at c = 5, 8, 13, 20.
* **Where the truth is** (HEURISTIC): at c = 8 it lies between the two family values (0.09% below the safe value,
  0.07% above the reference value); at c = 5 it is 0.09% below the safe value and 0.02% below the reference value.
  If c = 13 and c = 20 behave like this, the truth is between the reference and the safe value: **9.35 to 9.39 at
  c = 13 and 9.04 to 9.08 at c = 20**. I cannot say more from the family alone: the step from "6 R" to "12 R" grows
  with c (0.02%, 0.07%, 0.07%, 0.25% at c = 5, 8, 13, 20), so the gain from the members above 12 R may grow too.
  A second route that shares nothing with this one agrees: the coordinator's common curve of the matrix runs gives
  9.375 and 9.04 to 9.10 (F32.21).
* delta: along the family, delta changes by 0.22 for a change of 1 in rho. So delta = 0.307 to 0.316 (c = 13) and
  0.56 to 0.57 (c = 20) (HEURISTIC).
* The new run c = 13 with matrix 2400 (finished 07:07; rho = 9.446, delta = 0.3267, shape number +0.222, last place
  414) lies between matrix 1920 and the family in each of these numbers (family: 9.39, 0.316, +0.208, 413).

**Corrections to the sections above** (the text there is left as it was):

1. Section 0, point 1, and F3: "rho agrees to 0.01% (c = 5) and 0.07 to 0.2% (c = 8)". The numbers are right, but the
   close agreement was partly two errors of about 0.1% that cancel: the reference family lacks members above 18 R
   (too high) and gains from the tail rule (too low). The honest statement: the safe family is 0.09% above the
   truth at both cut-offs; delta agrees to 0.1 to 0.2%; the shape numbers agree as before (-0.623 against -0.628,
   -0.257 against -0.257).
2. Section 0, points 2 and 3, F5, F10 point 3: the limits "9.354 and 0.307" (c = 13) and "9.04 and 0.562"
   (c = 20) are the low ends of the range, not its middle. Now: 9.35 to 9.39 and 0.307 to 0.316; 9.04 to 9.08 (bound
   9.09) and 0.56 to 0.57. The stored states with matrix 1920 are 1.1 to 1.5% (c = 13) and 3.9 to 4.3% (c = 20)
   above the limit.
3. F9, "the weak point": its size is now measured (G2, G3). The sentence there that the family at c = 13 (9.354)
   agrees with the limit read from the matrix runs (9.36 to 9.37) compared two numbers that were both a little low.
4. F4 and section 0, point 7 (level shift at c = 20): with the safe family the shift is 0.058 to 0.070 ring spacings
   for x from 2 to 14 (reference family: 0.053 to 0.062; stored state 0.08 to 0.15). The conclusion stays.
5. F6 (the shape number): with the safe family -0.62, -0.26, +0.21, +0.36 for c = 5, 8, 13, 20, and now
   +0.05 to +0.09 at c = 30 (G7). So c = 20 is a local maximum, as the stored data had suggested.
6. F10, the registered numbers: unchanged. The one for c = 20 with matrix 2400 was tested by the coordinator and held
   (F32.19).

## G5. Checks 3 and 4: the two small scripts

**The last good zero for four runs** (`edge2_lastzero_runs.txt`; a POST-DICTION for every run). The number is the
predicted zero number minus the found one.

| c | matrix | found | closed form, Z = 1.5 | closed form, Z = 1.581 | zero by zero, eps of the run | zero by zero, rho = 9 to 12.3 | closed form with the error times rho_run/10 | rho of the run |
|---|---|---|---|---|---|---|---|---|
| 64 | 544 | 471 | +6 | +5 | -1 | 0 to +5 | +2 | 28.1 |
| 80 | 704 | 627 | +7 | +6 | -1 | 0 to +5 | +2 | 33.0 |
| 90 | 810 | 729 | +7 | +6 | -1 | +2 | +1 | 33.2 |
| 100 | 924 | 835 | +5 | +4 | -6 | 0 | -2 | 34.5 |

So the closed form is 4 to 7 zeros too high in all four runs (the same numbers as the coordinator's table
`results/exp32/last_good_zero_large_c.txt` for Z = 1.581). The zero-by-zero law with the eigenvalue of the run is
one zero low at c = 64, 80, 90 and six low at c = 100. At c = 100 it gives errors 1.6 to 2.3 times the measured
ones near the end (zero 830: 0.0135 of a gap predicted, 0.0073 measured), and with rho = 10 it gives 0.5 to 0.65
of the measured ones. CHECKED as arithmetic; no law here was registered before the runs.

**The shape of the closed models** (`edge2_shape_model.txt`): the script was run again and its last lines are now
real output: c_2/c_1 = 0.34 to 0.35 (model 1) and 0.40 to 0.44 (plain symbol) for every c from 5 to 100. The table
did not change. The family gives -0.62, -0.26, +0.21, +0.36, +0.07 for c = 5, 8, 13, 20, 30, so the closed models
do not describe the shape. CHECKED.

## G6. Task 2: the family state against the stored state with matrix 2400 (c = 20)

Script `edge2_coeffs.py`. The coefficient of a matrix state is its transform at a ring point,
xi_j / xi_0 = (-1)^j F(t_j) / F(0). The family state is a function, so it has such a number for every j. The script
builds the family state again from its stored weights (check: it gives the same delta as the family run, 0.5714)
and compares. "Family" below is the safe family (centres up to 12 R); the reference family gives nearly the same
(file `edge2_coeffs_c20.txt`). All CHECKED.

**(a) The extra factor below the edge.**

| state | delta at x = 0.1 | form A at x = 0.3, 0.6, 0.8 (ratio to x = 0.1) | form B the same | shape number c_2/c_1 |
|---|---|---|---|---|
| matrix 960 | 0.6904 | 1.002, 1.008, 1.009 | 0.992, 0.953, 0.882 | +0.446 |
| matrix 1920 | 0.6524 | 1.003, 1.011, 1.014 | 0.992, 0.955, 0.886 | +0.426 |
| matrix 2400 | 0.6330 | 1.003, 1.013, 1.017 | 0.992, 0.957, 0.889 | +0.410 |
| family | 0.5714 | 1.004, 1.019, 1.029 | 0.994, 0.963, 0.899 | +0.359 |

Every column moves towards the family as the matrix grows. Form A is still flat to 1.7% at matrix 2400; the
family says 2.9% in the limit.

**(b) The coefficients above the edge**, in blocks of x = t_j / R. "Size" is the sum of squares in the block divided
by the same sum for the even guess. "Rest" is sum (family - matrix)^2 / sum matrix^2.

| block | size: matrix 1920 | matrix 2400 | family | rest against matrix 960 | 1920 | 2400 |
|---|---|---|---|---|---|---|
| 1.0 to 1.3 R | 2.555 | 2.534 | 2.466 | 0.08% | 0.03% | 0.02% |
| 1.3 to 2 R | 0.813 | 0.805 | 0.779 | 0.26% | 0.12% | 0.07% |
| 2 to 3 R | 0.600 | 0.597 | 0.588 | 0.39% | 0.16% | 0.10% |
| 3 to 5 R | 0.499 | 0.490 | 0.464 | 2.3% | 1.2% | 0.9% |
| 5 to 8 R | 0.388 | 0.381 | 0.371 | 3.4% | 1.6% | 1.2% |
| 8 to 12 R | 0.359 | 0.312 | 0.253 | | 27% | 18% |
| 12 to 16 R | 0.107 | 0.137 | 0.232 | | 41% | 15% |
| 16 to 20 R | | 0.182 | 0.218 | | | 5% |

Below 8 R the family is the matrix state to about 1%, and the rest shrinks with the matrix in every block. Between
8 R and 16 R, where the last place sits (ring points 1160 to 1300 are 9.7 to 10.8 R), they still differ by 15 to
18%, and this is where the matrix state moves most (27% to 18%, 41% to 15% from matrix 1920 to 2400). The norm
sums agree to 3 parts in a million (3.958379 and 3.958368).

**(c) The places with no weight** (sign changes of the running mean of j^2 xi_j; the functions are copied unchanged
from `experiments/exp32h_sign_places.py`, and for the matrix states the script gives the coordinator's numbers).

| state | k = 3 | k = 2 | k = 1 (the last place) | last place / formula |
|---|---|---|---|---|
| formula | 382 | 572 | 1162 | 1 |
| even guess | 376 | 558 | 1124 | 0.968 |
| matrix 960 | 390 | 593 | | |
| matrix 1920 | 389 | 588 | 1304 | 1.123 |
| matrix 2400 | 389 | 586 | 1260 | 1.085 |
| family, smooth members only | 385 | 580 | 1192 | 1.026 |
| family, centres up to 12 R | 385 | 581 | 1191 | 1.025 |
| family, reference (centres up to 18 R) | 385 | 578 | 1185 | 1.020 |

**Answer to the question: no, not at the formula value, but 2.0 to 2.5% above it (1185 to 1191 against 1162), and
far below the matrix states (1304, 1260).** The same at the other cut-offs:

| c | formula | family | matrix states |
|---|---|---|---|
| 5 | 32 | 1.009 | 1.009 (matrix 1920) |
| 8 | 117 | 1.044 | 1.047, 1.045 (matrix 960, 1920) |
| 13 | 406 | 1.016 (413) | 1.079, 1.040, 1.024, 1.019 (matrix 960, 1440, 1920, 2400: 439, 423, 416, 414) |
| 20 | 1162 | 1.020 to 1.025 | 1.123, 1.085 (matrix 1920, 2400) |

So the small excess over the formula (1 to 4%) belongs to the true state; it is the known small rest of the level
formula. What is above that in a matrix state is the matrix size, and it goes away as the matrix grows (c = 13:
8%, 4%, 2.4%, 1.9% against 1.6%). The place is set by the smooth part of the state: the smooth family alone, with
no free side waves, already has it at 1192.

## G7. Task 3: the family value at cut-off 30

What was done: 65 smooth members (psi_4 to psi_132) at the 25,880 zeta zeros up to 60 R (6.5 minutes in two jobs), then 14
short jobs of 10 to 16 seconds. The memory limit did not allow the full family of the other cut-offs (it would have about 8,000 columns). So
the members sit at prime powers only, and after the first run the side centres are 1.5 rad apart, not 1.0.
All numbers CHECKED as numbers; the readings are labelled.

| centres up to | side spacing | cut | rho | delta | shape number |
|---|---|---|---|---|---|
| 12 R (10.8 R) | 1.0 rad | 40 R | 8.5539 | 0.6639 | +0.051 |
| 12 R | 1.5 | 40 R | 8.5752 | 0.6679 | |
| 12 R | 1.5 | 50 R | 8.6420 | 0.6827 | |
| **12 R** | **1.5** | **60 R** | **8.6681** | **0.6882** | **+0.079** |
| 9 R | 1.5 | 60 R | 8.6825 | 0.6914 | |
| 6 R (5.9 R) | 1.5 | 40 R | 8.6718 | 0.6898 | |
| 6 R | 1.5 | 50 R | 8.7005 | 0.6957 | |
| 6 R | 1.5 | 60 R | 8.7064 | 0.6967 | +0.089 |
| reference rule (15.6 R) | 1.5 | 60 R | 8.6370 | 0.6812 | +0.071 |
| 12 R | 2.0 | 60 R | 8.6772 | 0.6898 | |
| 12 R | 3.0 | 60 R | 8.6922 | 0.6920 | |
| 12 R, all n | 3.0 | 60 R | 8.6476 | 0.6844 | +0.076 |
| 12 R, 55 smooth members | 2.0 | 60 R | 8.6812 | 0.6888 | |
| 12 R, 45 smooth members | 2.0 | 60 R | 8.7925 | 0.6728 | |
| 12 R, 35 smooth members | 2.0 | 60 R | 8.8585 | 0.6586 | |

Penalty mu = 0.3, 0.1, 0.03, 0.01, 0.003 (third bold row): 8.7016, 8.6814, 8.6681, 8.6591, 8.6493.
Held-out test at 30 R (side spacing 2.0, centres up to 9 R): seen 8.485, counted 8.980.
Stored matrix states, N = 560, 960, 1440, 1920: rho = 10.648, 9.659, 9.266, 9.169; delta = 1.074, 0.902, 0.823,
0.802; shape number +0.311, +0.264, +0.214, +0.197.

**The reading.**

1. **Upper bound: rho for an infinite matrix at c = 30 is below 8.71** (CHECKED, with one small step that is
   HEURISTIC). With centres up to 6 R the value is 8.6718, 8.7005, 8.7064 for the cuts 40, 50, 60 R: the steps shrink
   by a factor 5, so the limit is about 8.709. Every such state is a real function, so the lowest eigenvalue cannot be
   above its energy. Even the crudest honest number (held-out test, 8.98) is 2% below matrix 1920.
   **So matrix 1920 (9.169) is at least 5.3% above the limit.**
2. With centres up to 12 R the value at 60 R is 8.668, but here the cut is not yet settled (steps +0.067, +0.026);
   carried on it gives 8.685 to 8.70 (HEURISTIC). This is the main difference from c <= 20, where 60 R was enough.
3. What can still lower the number, each read from a pair of runs above or from the smaller cut-offs:
   finer side spacing, 0.1 to 0.25%; members at all n, 0.1% (as at c = 20) to 0.5% (measured at the wide spacing,
   where it is largest); a smaller penalty, 0.1 to 0.2%; members above 12 R, 0.1 to 0.4% (HEURISTIC: 0.09% at c = 5
   and 8; here the reference rule, which has such members, is 0.36% below the bold row).
4. The smooth members are enough: 55 and 65 members differ by 0.05% (45 members: 1.3% higher). This is the rule
   "all members up to about psi_(4c)" of F2 again.
5. **Range: rho = 8.57 to 8.67** (HEURISTIC: 8.685 to 8.70 from point 2, lowered by the four corrections of point 3,
   all at their small size or all at their large size: 0.4% to 1.35%), **upper bound 8.71; delta = 0.665 to 0.69;
   shape number +0.05 to +0.09; a_8 c^2 = 0.0077; kappa_eff = 2.58 to 2.61.** Matrix 1920 is then 5.8 to 7.0% above
   the limit in rho and 0.11 to 0.14 above in delta.
6. The coordinator's rough guess from the common curve was 5 to 8%. I did not tune to it: the choices (12 R, 60 R,
   65 members, penalty 0.03) are those of the other cut-offs, and the number at the end is what came out.

**What this rests on, and what is weaker than at c <= 20.**
* There is no settled matrix state at c = 30 to compare with. At c = 5 and 8 the same method is within 0.09% of
  the truth; at c = 13 and 20 it agrees with the common curve to 0.2 to 0.5%. That is the whole support.
* The cut is less settled (point 2), the side spacing is wider, and only prime powers carry members. Each costs a
  few tenths of a percent, in known directions; I put them into the range, not into the bound.
* The zero-by-zero comparison printed in `edge2_family_c30_s12.txt` uses the state with matrix 1440 that
  `edge_family.py` had stored; it is far from settled and is no test.

## G8. Numbers that can be tested (written 25 December 2026, about 07:40, before any such run)

1. c = 20, last place with no weight (GUESS for the two matrix sizes, from how the place came down at c = 13 and
   between matrix 1920 and 2400): about 1245 +- 12 with matrix 2880, about 1213 +- 10 with matrix 3840. Limit:
   1188 +- 4 (CHECKED as the value of the family; that the true state has it there is HEURISTIC). The formula
   value 1162 is not reached.
2. c = 20, infinite matrix: rho below 9.09, most likely 9.04 to 9.08; delta 0.56 to 0.57; shape number +0.36;
   level shift 0.06 to 0.07 ring spacings for x from 2 to 14. The numbers of F10 for matrix 2880 and 3840 stay.
3. c = 13, infinite matrix: rho below 9.40, most likely 9.35 to 9.39; delta 0.307 to 0.316; last place 413 +- 2.
4. c = 30, infinite matrix: rho below 8.71, most likely 8.57 to 8.67; delta 0.665 to 0.69; shape number +0.05 to
   +0.09. Any matrix run at c = 30 that gives rho below 8.5, or a settled value above 8.71, would show the family wrong.
5. The run c = 13 with matrix 2400 was finished when I started; I wrote no number for it before, so it is not a test
   of mine. It lies where the family says (G4).

## G9. What went wrong, what I could not do, memory and time

* **Memory.** Before every job the memory check had to print OK, and a watch looked at the job twice a second.
  The first job at c = 30 (zeros to 40 R, side spacing 1.0) had 4,830 columns, not the 3,400 I had expected from
  c = 20, and reached **945 MB by the watch and 970 MB by its own count**. The limit of 1 GB was not passed, but
  the margin was far smaller than planned, and the watch (set to 950 MB then) did not act. After that the script
  got a check of its own: it works out the memory from the number of columns and stops before the matrix is built
  if more than 900 MB is expected; the watch was set to 920 MB. The largest job after that used 692 MB by its own
  count (671 MB by the watch). The second largest job of the whole task was the full safe family at c = 20: 799 MB
  by its own count (776 MB by the watch).
  All jobs with exit code, largest memory and time: `edge2_task4_runs.log`.
* **Refused jobs.** At 07:27:49 the memory check said NO three times (free 8.4 GB, other jobs of the coordinator).
  Nothing was started then; the same jobs ran from 07:29.
* **Changed script.** `edge2_family.py` (my script of the third task) got new options: E2_SMAXX (highest centre),
  E2_SKIP_O (prime powers only), E2_MEMLIMIT_MB, reuse and extension of the stored smooth members, and the right rho
  when another state is given. The defaults give the old runs (checked on one value: 9.0516). The version behind
  sections 0 to F12 is kept as `edge2_family_before_task4.py`.
* **Not done.**
  (1) The zeros above 60 R were not used. The stored list goes up to 198 R at c = 20, but the smooth members there
  cost about 8 minutes for each cut-off. So "what is left above 60 R" in G3b and G7 is read from the trend, not
  counted.
  (2) c = 30 with members at all n at the normal spacing, and the run "centres up to 12 R, spacing 1.0, cut 60 R":
  too large for 1 GB.
  (3) No fine grid at c = 30 (side waves, level shift): left out to save time.
* **Time.** 15.5 minutes of computing in 117 jobs (limit: about 40 minutes). The longest: 245 s and 146 s (smooth
  members at c = 30).
* I touched no process that I did not start. Nothing was committed. No file outside `results/exp25_theory/edge2_*`
  and this report was changed.

## G10. Files of the fourth task (all in `results/exp25_theory/`)

| file | what it is |
|---|---|
| `edge2_task4.sh` | every run of this section, by parts; the memory check and the watch are in it |
| `edge2_task4_runs.log` | one line for every job: exit code, largest memory, seconds |
| `edge2_family.py` | the family calculation with the new options; `edge2_family_before_task4.py` is the old version |
| `edge2_family_c{5,8,13,20}_x{10..50}.txt` | check 1, the cut scan (G1) |
| `edge2_family_c{8,13,20}_h{10..40}.txt` | check 2, the held-out test (G2) |
| `edge2_family_c{5,8,13,20}_s{3..30}.txt`, `_s{6,12}x{20..50}.txt` | the two extra tests (G3) |
| `edge2_family_c{5,8,13}_s12.txt`, `edge2_family_c20_s12full.txt` (+ `.json`, `.npz`) | the safe values (G4) |
| `edge2_lastzero_runs.txt`, `edge2_shape_model.txt` | checks 3 and 4 (G5) |
| `edge2_coeffs.py`, `edge2_coeffs_c{5,8,13}_s12.txt`, `edge2_coeffs_c20_s12full.txt`, `edge2_coeffs_c{5,8,13,20}.txt` | task 2 (G6); the last four use the reference family |
| `edge2_family_c30_s12.txt` (main run), `_T40s12`, `_s12x40`, `_s12x50`, `_s6`, `_s6x40`, `_s6x50`, `_s9`, `_ref`, `_s12side2`, `_s12side3P`, `_s12side3`, `_s12side2_J35`, `_J45`, `_J55`, `_h30side2` | task 3 (G7) |
| `edge2_smooth_c30_J65_T22619.npz` (and `_T15079`) | stored smooth members at c = 30 (intermediate data, 14 MB and 9 MB) |

To repeat one part, from the project root: `zsh results/exp25_theory/edge2_task4.sh cut20` (parts: cut5, cut8, cut13,
cut20, held8, held13, held20, range5, range8, range13, range20, cutrange5 to cutrange20, full20, small, coeffs,
coeffs12, coeffs13b, c30a, c30b, c30c, c30d, c30g).
