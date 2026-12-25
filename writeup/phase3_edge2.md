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
