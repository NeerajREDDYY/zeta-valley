# Experiment 31: the law of experiment 24 at larger cut-offs, and cross-checks with published numbers

Written by the experiment helper on 25 December 2026.
**Status of this file: final (without c = 100).** Finished at about 01:55 on 25 December 2026.
Cut-offs up to 80 are fully analysed. c = 100 is not in this report: the coordinator's run at
8192 bits failed its certification, and a new run at 10240 bits was still going when this was
written. **Section 11 gives the exact commands to add c = 100 when its file appears.**

**How to read this report.** All numbers are measurements made with high-precision arithmetic.
They were checked for stability (same digits at a higher working precision, and with the input
rounded), but the errors of the zeros are **numerical, not certified**, and nothing here is a
proof. I do not claim that anything here is new. Every number below is copied from a file in
`results/exp31/` (mostly `run.log`, which is the printed output of `exp31_analysis.py`, and
`summary.json`, `run_ground.log`, `run_zeros.log`). The only numbers from other folders are the
ten stored ratios at c = 67 in section 5 (their file is named there) and the precisions at which
the coordinator's large runs failed (`results/exp25/runs_large_c.log`). Section 11 also has a few
expected values for c = 100; they are marked as expectations.

Words used: c = cut-off, L = ln c, N = matrix size (basis with |n| <= N), eps = lowest eigenvalue,
xi = its unit ground vector, F = transform of xi, z_k = zeros of F, gamma_k = zeros of zeta,
x = height / (4 pi c), N* = 2 c ln c (the size rule of the project), **u = N / N*** (relative
matrix size), "ring points" = the heights t_j = 2 pi j / L, G(t) = [F(t)/F(0)] / [Xi(t)/Xi(0)],
**rest** = ln G − c g(x) − f1(x) (what the two-term law leaves over), s = t/c = 4 pi x.
delta_4 is the comparison number of the project; **rho_E = eps / (exact delta_4)** and
rho_L = eps / (large-c form of delta_4).

---

## 0. Short answer

1. **Which large cut-offs exist.** c = 64 (N = 544) and c = 80 (N = 704), both from the
   coordinator, are fully analysed. c = 90 was not computed. c = 100 is not in this report (its ground state
   was not ready; section 11 says how to add it). I added c = 49
   (N = 420), c = 25 and c = 35 (nine and seven sizes), c = 9 and c = 16 (nine and seven sizes),
   and many extra sizes for c = 13, 20, 30, 40, 67, on both sides of N* for c = 25, 30, 40.
2. **Factor law (a), leading order: holds at c = 64 and c = 80.** For matrices of equal relative
   size the slope of ln G in c differs from g(x) by at most 0.00098 for x <= 0.8 and 0.00210 at
   x = 0.9 (c = 30, 35, 40, 80), and by at most 0.00050 and 0.00137 (c = 30, 35, 40, 64). The number of
   experiment 24 (0.00032) is reproduced with its own files.
3. **Factor law (a), next order: the rest does NOT fall like 1/c at fixed x.** For matrices with
   N = N* it falls roughly like c^(−0.5) from c = 30 to c = 80. For matrices 2% larger than N* it
   falls like c^(−0.15) (c = 30 … 64). For u = 1.35 and u = 2.7 it does not fall at all
   (c = 30 … 50). Near N* the rest also changes fast and unevenly with the matrix size (at c = 30
   it changes sign between 4% and 7% below N*), so these powers describe the matrices used, not the cut-off.
   So I cannot give a function f2(x) for the measured rest. The rest has two parts:
   - the part of the "prolate guess" (no matrix): it does fall like 1/c, and c times it tends to
     f2_B(x) = 0.0043, 0.0176, 0.0416, 0.0795, 0.1378, 0.2297, 0.3858, 0.6980, 1.6293 at
     x = 0.1 … 0.9;
   - the extra factor exp(kappa s²) of the theory report: **it is still there**, with
     kappa = 6.0e-04 at c = 64 (u = 1.022) and 3.6e-04 at c = 80 (u = 1.004). It depends on the
     matrix size more than on c: 3.6e-04 to 6.9e-04 at N = N*, about 1.0e-03 at N = 1.35 N*, then
     it falls slowly. Brought to an infinite matrix (rough) it is 5e-04 to 6e-04 at c = 5, 8, 20,
     30 and 2.3e-04 at c = 13: no fall with c. At fixed x this part is kappa (4 pi x)². It is 5 to
     20 times larger than the 1/c part at x <= 0.5, and as large as 7% to 19% of f1 at small x.
   Largest |rest| for x <= 0.9: 0.2393 at c = 64 and 0.1472 at c = 80 (both at x = 0.900);
   divided by c: 0.00374 and 0.00184.
4. **Zero-error law (b): holds at c = 64 and c = 80, with the same rest.** All errors below
   4 pi c are positive (494 zeros at c = 64, 653 at c = 80). First zero: error 5.1087e-330 =
   11166.80 × eps at c = 64; 8.0657e-417 = 11432.79 × eps at c = 80. With the limit constant
   0.31975, f1 and the exact C_k, measured/law is exp(+0.0051) at the first zero of c = 80 and
   between exp(−0.146) and exp(+0.0051) for all zeros with x < 0.8 (c = 64: exp(−0.246) to
   exp(+0.0064)). This misfit is exactly ln(Kn/0.31975) − 2 rest(x) (checked to 1.4e-06 at c = 80),
   so tasks A and B show the same thing. The error passes half the gap to the next zero first at
   x = 0.986 (c = 64) and x = 0.988 (c = 80).
5. **The constant at the first zero is now right to 3 parts in 100,000.** With the norm factor
   (1 + 10.2076/(8 pi c)) that the referee of the draft note pointed out, and the exact C_1,
   measured/law at the first zero is 1.00003 at c = 64 and at c = 80 (1.00034 at c = 13). The
   fits of experiment 24's K: K_inf = 0.33968 ± 0.00034 on c = 13 … 80; the law says 0.339357.
   After taking out f1 and C_1: 0.31977 ± 0.00007; the law says 0.319752.
6. **The closed form C_k = I_k + 1/sqrt(1 − x_k²) − 1 (FINDINGS F28.8) at the new cut-offs.**
   The tail term T_k = C_k − I_k is 2.5% to 6% larger than the formula at c = 80 and 4% to 11%
   larger at c = 64, for x < 0.9. In the whole constant this is a factor between exp(−0.020) and 1
   for x < 0.8 at c = 80 (exp(−0.036) at c = 64). The formula is always a little too small. Its
   error is about 7 times smaller than the misfit of point 4.
7. **The eigenvalue depends strongly on the matrix size.** At N = N* rho_E is 22 to 33 and grows
   with c, but not smoothly: 22.3, 25.4, 24.0, 26.1, 27.2, 29.6 at c = 20, 25, 30, 35, 40, 50;
   29 to 30 at c = 64; 33.0 at c = 80. With larger matrices it falls: about 15 at u = 1.35, about
   11 at u = 2.7.
   Extrapolated to an infinite matrix: 7.06 (c = 5), 7.61 (8), 8.25 (9), 9.30 (13), 9.01 (16),
   9.22 (20), and roughly 8.7, 9.6, 8.8 for c = 30, 40, 50 (uncertainties in section 4). So for
   c >= 13 the infinite-matrix rho stays near 9 as far as we can see. For c = 64 and 80 only one
   size near N* exists; no extrapolation is possible.
8. **Published numbers.** ACL's rho = 7.06 at c = 5 is reproduced (7.0571 at N = 1920; limit
   7.057 ± 0.005). At c = 13 our N = 1920 value is 9.4929 (published 9.49), but our values still
   fall with N and the fitted limit is 9.30 ± 0.09: see section 4.4. Oviedo Briones's
   "true ln eps" (−86.2, −171.3, −581) lies between our value at N = N* and our infinite-N value at
   all three cut-offs; it equals our value at N = 65 (c = 9) and N = 119 (c = 16).
9. **Groskin's ratio 18489 at c = 67 is the value of a matrix with N = 100.** This was settled by
   stored runs of experiment 3 (referee's table); my own runs agree: N = 100 gives 18469.908. A
   full-size matrix gives 11226 (stored run, N = 560); the law gives 11215.0. Measured at c = 64
   (N = 544): 11166.80; at c = 80 (N = 704): 11432.79.
10. **Precision.** The rule "3.5 log2(1/eps) + 300 bits" is enough for the zeros (5248 bits at
    c = 80, stable to 2.7e-40), but the certified ground-state routine needs more: it failed at
    3264 bits for c = 49 and (in the coordinator's runs) at 4096 bits for c = 64, at 4096 and
    6144 bits for c = 80, and at 8192 bits for c = 100.

---

## 1. What was run

### 1.1 Ground states

| cut-off | sizes N | who computed | note |
|---|---|---|---|
| 64 | 544 (u = 1.022) | coordinator (`results/exp25/runs/c64_N544.json`, 5120 bits, 700 digits) | converted by me to unit norm, nothing else changed |
| 80 | 704 (u = 1.004) | coordinator (`results/exp25/runs/c80_N704.json`, 7680 bits, 700 digits) | the same |
| 90 | — | — | **not computed** |
| 100 | 924 | coordinator: failed the certification at 8192 bits, restarted at 10240 bits | **not in this report** (see section 11) |
| 49 | 420 (u = 1.101) | me, 3584 bits, 83 s, peak 2.21 GB | 3264 bits failed |
| 35 | 244, 247, 248, 249, 250, 252, 254 | me, 2816 bits | one more cut-off for the families near N* |
| 25 | 155, 158, 160, 161, 162, 164, 168, 177, 217 | me, 2048 bits | the same (added late; shown in the tables, not used in the power fits) |
| 9 | 40, 44, 60, 87, 120, 160, 240, 320, 480 | me, 1024 bits | for Oviedo Briones |
| 16 | 89, 98, 130, 195, 240, 320, 480 | me | for Oviedo Briones |
| 13 | 67 | me | N nearest N* |
| 20 | 120, 160, 200, 300, 360, 420, 600 | me | law in N |
| 30 | 205, 206, 208, 214, 225, 245, 340; and 190, 196, 200, 202, 203 (below N*) | me | law in N near N*, on both sides |
| 40 | 296, 298, 301, 310, 325; and 288, 292, 294 (below N*) | me, 3072 or 2816 bits | law in N near N*, on both sides |
| 67 | 56, 85, 90, 95, 98, 100, 102, 105, 110, 113, 120, 128, 141, 169, 225 (and 282, 338, not used) | me, 4416 bits | small matrices for Groskin's ratio |
| 19, 23 | 100 | me | Osman's table at N = 100 |
| 5, 8, 13, 20, 30, 40, 50 | stored sizes of experiments 19, 24, 25, 28 | earlier experiments | read only |

All my ground states come from the certified routine of the library (`zv.ccm.ground_state_fast`).
Each line of `results/exp31/run_ground.log` gives eps, time and peak memory. The largest peak of
one of my jobs was 2.74 GB (a process that had run many jobs before; after that I used one fresh
process per job, and the largest peak was 2.21 GB).

### 1.2 Zeros

Full runs (all zeros of F, compared with the true zeros, and F at 100,000 zeta zeros for the sum
rule) were made for (c, N) = (9, 240), (13, 67), (16, 240), (20, 120), (49, 420), (64, 544),
(80, 704). The runs of experiment 28 were used again for c = 5, 8, 13, 20, 30, 40, 50. I did not
sample: **all** zeros below 4 pi c are compared. "First zero only" runs were made for the small
matrices at c = 67 and for c = 13, 9, 19, 23.

| c | N | bits used | bits asked by the rule | zeros of F | compared | below 4 pi c | time |
|---|---|---|---|---|---|---|---|
| 80 | 704 | 5248 | 5184 | 704 | 666 | 653 | 309 s |
| 64 | 544 | 4224 | 4175 | 544 | 513 | 494 | 174 s |
| 49 | 420 | 3584 | 3230 | 420 | 397 | 353 | 106 s |
| 20 | 120 | 1536 | 1411 | 120 | 111 | 109 | 34 s |
| 16 | 240 | 1536 | 1166 | 240 | 95 | 79 | 42 s |
| 13 | 67 | 1024 | 977 | 67 | 61 | 60 | 28 s |
| 9 | 240 | 1024 | 736 | 240 | 42 | 35 | 42 s |

The true zeros come from flint (`acb.zeta_zeros`) at the same precision.

### 1.3 Checks that were run, and what they showed

| check | result |
|---|---|
| c = 64: zeros 1, 103, 258, 433, 476 again at 6272 bits instead of 4224 | largest relative change of an error 1.1e-40 (all 40 stored digits equal) |
| c = 64: input vector rounded to 670, 620, 393 digits; to 353 digits | no change at the level 1.1e-40; 3.5e-23 at the first zero |
| c = 80: zeros 1, 139, 344, 573, 629 again at 7296 bits instead of 5248 | largest relative change of an error 2.7e-40 |
| c = 80: input vector rounded to 670, 620, 480 digits; to 440 digits | no change at the level 2.7e-40; 1.1e-23 at the first zero |
| sum rule (eps against the sum of F² over the zeta zeros; independent of the eigenvalue routine) | direct + tail − 1 = +1.22e-08 (c = 64), +1.37e-09 (c = 80) |
| identity C_k = I_k + T_k of experiment 28, all zeros below 4 pi c | largest difference 4.8e-12 (c = 64), 1.4e-12 (c = 80) |
| all other runs: sum rule; identity | at most 1.75e-07; at most 1.3e-11 |
| my exact delta_4 against the theory helper's files at c = 5, 13, 50 | same digits |
| my "prolate guess" at c = 30 against the theory helper's file | largest difference 0 |
| kappa at c = 13, N = 1920 against the theory report (0.00027) | 2.684e-04 |
| slope test of experiment 24 with its own files | 0.00032, as in experiment 24 |
| Task A against Task B: misfit of the zero law = ln(Kn/limit) − 2 rest(x), x < 0.8 | differences 1.4e-06 (c = 80), 3.9e-06 (c = 64), 6.6e-06 to 8.3e-06 (c = 50), up to 3.6e-02 (c = 5) |
| my ratios at c = 67 against the stored runs of experiment 3 (sizes that both have) | N = 100: 18469.908 against 18469.9; N = 120: 15984.892 against 15984.9 |

The rounding tests show that about 23 more digits than the size of the first error are needed in
the input vector (353 digits at c = 64, 440 at c = 80); the files have 700.

One check could **not** be made: the coordinator's files for c = 64 and 80 have vector radius 0.0,
so the bound "error of the zeros from the error of the vector" was not computed. The rounding
tests stand in for it.

---

## 2. Task A: the factor law  ln G = c g(x) + f1(x) + rest

### 2.1 The rest at fixed x

The rest depends on the relative matrix size u, most strongly near u = 1. At c = 30 (N* = 204.1),
rest(x = 0.5) is 0.03008 at N = 204, 0.03143 at N = 205, 0.03720 at N = 208, 0.04133 at N = 214
and 0.04385 at N = 225. So cut-offs must be compared at equal u, and near N* even a difference of
0.005 in u matters (it changes the rest by about 4%).

Below N* the change is faster still, and the rest changes sign: at c = 30, rest(x = 0.5) is
**−0.03206 at N = 190** (u = 0.931), 0.00899 at N = 196 (u = 0.960), 0.02282 at N = 200, 0.02292 at
N = 202, 0.02276 at N = 203, and then 0.03008 at N = 204. So N = N* lies on a steep part of the
curve "rest against matrix size", and the size of the rest at N = N* has no simple meaning: with
4% fewer modes the rest at x = 0.5 is three times smaller, with 7% fewer it has the other sign.
The curve is also a staircase: nothing happens from N = 200 to 203, and then the single mode from
N = 203 to 204 lifts the rest by 0.007 and lowers eps by 9.45%, where the modes next to it lower
eps by 0.6% to 2.4% each (`run.log`, part A2b). At c = 40 (N* = 295.1) it is the same picture:
0.00878 at N = 288, 0.02140 at 292, 0.02144 at 294, 0.02472 at 295, 0.02464 at 296, 0.02849 at
298; the mode from 294 to 295 lowers eps by 4.87% and the next one (295 to 296) by 0.03%. At
c = 25 (N* = 160.9) and c = 35 (N* = 248.9) the steps are more even near N* (c = 25: 0.02764,
0.02897, 0.03039, 0.03219, 0.03323 at N = 158, 160, 161, 162, 164; c = 35: 0.02511, 0.02567,
0.02700, 0.02753, 0.02797 at N = 247, 248, 249, 250, 252; each mode lowers eps by 0.2% to 1.9%).

Family u = 1.000 (N nearest N*):

| c | N | u | x=0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 20 | 120 | 1.0014 | 0.00119 | 0.00488 | 0.01139 | 0.02140 | 0.03615 | 0.05807 | 0.09255 | 0.15511 | 0.33506 |
| 25 | 161 | 1.0003 | 0.00100 | 0.00408 | 0.00954 | 0.01794 | 0.03039 | 0.04899 | 0.07852 | 0.13260 | 0.28908 |
| 30 | 204 | 0.9996 | 0.00100 | 0.00409 | 0.00954 | 0.01787 | 0.03008 | 0.04808 | 0.07602 | 0.12549 | 0.25178 |
| 35 | 249 | 1.0005 | 0.00089 | 0.00365 | 0.00851 | 0.01599 | 0.02700 | 0.04335 | 0.06900 | 0.11495 | 0.23435 |
| 40 | 295 | 0.9996 | 0.00082 | 0.00334 | 0.00780 | 0.01464 | 0.02472 | 0.03968 | 0.06314 | 0.10507 | 0.21241 |
| 50 | 391 | 0.9995 | 0.00077 | 0.00316 | 0.00737 | 0.01380 | 0.02323 | 0.03712 | 0.05863 | 0.09637 | 0.18938 |

Family u = 1.004 (the family of c = 80):

| c | N | u | x=0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 13 | 67 | 1.0047 | 0.00144 | 0.00586 | 0.01375 | 0.02609 | 0.04471 | 0.07337 | 0.12117 | 0.21706 | 0.61925 |
| 16 | 89 | 1.0031 | 0.00115 | 0.00471 | 0.01103 | 0.02085 | 0.03554 | 0.05791 | 0.09448 | 0.16568 | 0.42554 |
| 30 | 205 | 1.0045 | 0.00105 | 0.00427 | 0.00996 | 0.01867 | 0.03143 | 0.05025 | 0.07944 | 0.13102 | 0.26134 |
| 35 | 250 | 1.0045 | 0.00091 | 0.00372 | 0.00868 | 0.01631 | 0.02753 | 0.04419 | 0.07028 | 0.11687 | 0.23693 |
| 40 | 296 | 1.0030 | 0.00082 | 0.00333 | 0.00777 | 0.01459 | 0.02464 | 0.03955 | 0.06290 | 0.10463 | 0.21130 |
| **80** | **704** | 1.0041 | 0.00063 | 0.00255 | 0.00595 | 0.01112 | 0.01867 | 0.02971 | 0.04667 | 0.07609 | 0.14719 |

Family u = 1.02 (the family of c = 64):

| c | N | u | x=0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 25 | 164 | 1.0190 | 0.00109 | 0.00445 | 0.01041 | 0.01960 | 0.03323 | 0.05367 | 0.08617 | 0.14575 | 0.31535 |
| 30 | 208 | 1.0192 | 0.00123 | 0.00503 | 0.01175 | 0.02205 | 0.03720 | 0.05962 | 0.09459 | 0.15648 | 0.31026 |
| 35 | 254 | 1.0206 | 0.00094 | 0.00385 | 0.00899 | 0.01689 | 0.02851 | 0.04575 | 0.07272 | 0.12076 | 0.24336 |
| 40 | 301 | 1.0200 | 0.00098 | 0.00402 | 0.00938 | 0.01763 | 0.02980 | 0.04788 | 0.07620 | 0.12654 | 0.25158 |
| **64** | **544** | 1.0219 | 0.00101 | 0.00414 | 0.00967 | 0.01814 | 0.03057 | 0.04889 | 0.07721 | 0.12619 | 0.23973 |

Family u = 1.35:

| c | N | x=0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 |
|---|---|---|---|---|---|---|---|---|---|---|
| 20 | 160 | 0.00168 | 0.00682 | 0.01580 | 0.02931 | 0.04863 | 0.07601 | 0.11602 | 0.18024 | 0.32836 |
| 25 | 217 | 0.00159 | 0.00648 | 0.01504 | 0.02800 | 0.04666 | 0.07340 | 0.11304 | 0.17777 | 0.32588 |
| 30 | 280 | 0.00172 | 0.00699 | 0.01620 | 0.03008 | 0.04992 | 0.07807 | 0.11915 | 0.18444 | 0.31869 |
| 40 | 400 | 0.00167 | 0.00678 | 0.01571 | 0.02915 | 0.04835 | 0.07551 | 0.11493 | 0.17660 | 0.29700 |
| 50 | 520 | 0.00181 | 0.00738 | 0.01711 | 0.03179 | 0.05278 | 0.08256 | 0.12589 | 0.19383 | 0.32390 |

Family u = 2.7 (the sizes of experiment 24):

| c | N | x=0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 |
|---|---|---|---|---|---|---|---|---|---|---|
| 30 | 560 | 0.00149 | 0.00606 | 0.01399 | 0.02581 | 0.04248 | 0.06575 | 0.09907 | 0.15112 | 0.25856 |
| 40 | 800 | 0.00142 | 0.00576 | 0.01328 | 0.02450 | 0.04031 | 0.06229 | 0.09359 | 0.14169 | 0.23578 |
| 50 | 1040 | 0.00158 | 0.00642 | 0.01481 | 0.02732 | 0.04495 | 0.06948 | 0.10441 | 0.15797 | 0.25975 |

### 2.2 Does the rest fall like 1/c at fixed x? No.

If it did, c × rest would be the same in every row of a family. It is not. At x = 0.5,
c × rest is 0.90, 0.95, 0.99, 1.16 (u = 1.000; c = 30, 35, 40, 50); 0.94, 0.96, 0.99, 1.49 (u = 1.004;
c = 30, 35, 40, 80); 1.12, 1.00, 1.19, 1.96 (u = 1.02; c = 30, 35, 40, 64); 1.50, 1.93, 2.64
(u = 1.35); 1.27, 1.61, 2.25 (u = 2.7).

Power p of a fit rest = const × c^(−p) (p = 1 would mean "falls like 1/c"):

| family | cut-offs | p for x = 0.1 … 0.8 | p at x = 0.9 |
|---|---|---|---|
| u = 1.000 | 30, 35, 40, 50 | 0.50 to 0.52 | 0.57 |
| u = 1.004 | 30, 35, 40, **80** | 0.49 to 0.54 | 0.58 |
| u = 1.02 | 30, 35, 40, **64** | 0.15 to 0.18 | 0.25 |
| u = 1.35 | 30, 40, 50 | −0.10 to −0.09 | −0.02 |
| u = 2.7 | 30, 40, 50 | −0.10 to −0.07 | 0.01 |

The answer is the same at every x from 0.1 to 0.9: there is no range of x where the measured rest
falls like 1/c. At N = N* it falls roughly like one over the square root of c from c = 30 to
c = 80. Two percent above N* it hardly falls (0.02851, 0.02980, 0.03057 at x = 0.5 for c = 35,
40, 64). At larger matrices it does not fall.

The fall at N = N* is not smooth. c = 25 (computed late, not in the fits) has the same rest as
c = 30 at N = N* (0.03039 against 0.03008 at x = 0.5), and in the family u = 1.02 the rest goes
0.03323, 0.03720, 0.02851, 0.02980, 0.03057 for c = 25, 30, 35, 40, 64: up, down, and up again.
Together with the steep and uneven dependence on N near N* (2.1) this means: **the powers in the
table describe these particular matrices; they are not a property of the cut-off alone.**

**So the task "then give f2(x)" cannot be done for the measured rest.** It can be done for one
part of it (2.3).

### 2.3 The rest in two parts

rest = [prolate guess − two-term law] + [measured − prolate guess].

**First part (no matrix is needed for it).** Here c × (ln G_B − c g − f1) is nearly the same for
all c, so this part does fall like 1/c:

| c | x=0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 |
|---|---|---|---|---|---|---|---|---|---|
| 30 | 0.0044 | 0.0180 | 0.0426 | 0.0817 | 0.1419 | 0.2375 | 0.4017 | 0.7393 | 1.8288 |
| 50 | 0.0043 | 0.0179 | 0.0422 | 0.0808 | 0.1403 | 0.2343 | 0.3951 | 0.7220 | 1.7567 |
| 64 | 0.0043 | 0.0178 | 0.0421 | 0.0805 | 0.1397 | 0.2333 | 0.3930 | 0.7166 | 1.7270 |
| 80 | 0.0043 | 0.0178 | 0.0420 | 0.0803 | 0.1393 | 0.2325 | 0.3916 | 0.7128 | 1.7069 |
| 100 | 0.0043 | 0.0177 | 0.0419 | 0.0801 | 0.1390 | 0.2320 | 0.3904 | 0.7099 | 1.6915 |
| 200 | 0.0043 | 0.0177 | 0.0417 | 0.0798 | 0.1384 | 0.2308 | 0.3881 | 0.7041 | 1.6622 |
| **limit f2_B(x)** | 0.0043 | 0.0176 | 0.0416 | 0.0795 | 0.1378 | 0.2297 | 0.3858 | 0.6980 | 1.6293 |

(limit = fit a + b/c over c = 50, 64, 80, 100, 200). Divided by s² this is 0.00271, 0.00278,
0.00292, 0.00315, 0.00349, 0.00404, 0.00499, 0.00691, 0.01274.

**Second part: D = ln G(measured) − ln G(prolate guess), divided by s².** This is the "kappa" of
the theory report, now at each x:

| c | N | u | x=0.1 | 0.3 | 0.5 | 0.7 | 0.8 | 0.9 |
|---|---|---|---|---|---|---|---|---|
| 30 | 204 | 1.000 | 0.000543 | 0.000571 | 0.000642 | 0.000809 | 0.000998 | 0.001492 |
| 35 | 249 | 1.001 | 0.000486 | 0.000513 | 0.000582 | 0.000744 | 0.000930 | 0.001423 |
| 40 | 295 | 1.000 | 0.000449 | 0.000474 | 0.000537 | 0.000688 | 0.000860 | 0.001310 |
| 50 | 391 | 0.999 | 0.000435 | 0.000459 | 0.000517 | 0.000656 | 0.000811 | 0.001206 |
| 30 | 205 | 1.005 | 0.000571 | 0.000601 | 0.000676 | 0.000854 | 0.001053 | 0.001567 |
| 35 | 250 | 1.005 | 0.000498 | 0.000526 | 0.000595 | 0.000761 | 0.000949 | 0.001443 |
| 40 | 296 | 1.003 | 0.000447 | 0.000472 | 0.000535 | 0.000684 | 0.000855 | 0.001302 |
| **80** | **704** | 1.004 | 0.000362 | 0.000382 | 0.000429 | 0.000540 | 0.000665 | 0.000984 |
| 30 | 208 | 1.019 | 0.000688 | 0.000726 | 0.000822 | 0.001049 | 0.001305 | 0.001949 |
| 35 | 254 | 1.021 | 0.000518 | 0.000547 | 0.000620 | 0.000792 | 0.000988 | 0.001493 |
| 40 | 301 | 1.020 | 0.000554 | 0.000586 | 0.000666 | 0.000856 | 0.001072 | 0.001617 |
| **64** | **544** | 1.022 | 0.000600 | 0.000634 | 0.000719 | 0.000918 | 0.001138 | 0.001663 |
| 30 | 280 | 1.372 | 0.000996 | 0.001040 | 0.001145 | 0.001367 | 0.001581 | 0.002015 |
| 40 | 400 | 1.355 | 0.000987 | 0.001031 | 0.001135 | 0.001357 | 0.001567 | 0.001972 |
| 50 | 520 | 1.329 | 0.001094 | 0.001145 | 0.001266 | 0.001525 | 0.001775 | 0.002258 |
| 30 | 560 | 2.744 | 0.000854 | 0.000884 | 0.000956 | 0.001107 | 0.001251 | 0.001545 |
| 40 | 800 | 2.711 | 0.000830 | 0.000860 | 0.000932 | 0.001081 | 0.001222 | 0.001493 |
| 50 | 1040 | 2.658 | 0.000947 | 0.000983 | 0.001068 | 0.001247 | 0.001420 | 0.001756 |

So D is close to kappa × s² for x up to about 0.5 (D/s² changes by less than 20% there) and grows
faster near the edge.

**How the two parts compare** (second part divided by first part, at x = 0.1, 0.5, 0.9):
c = 30, N = 204: 5.9, 5.4, 3.1; c = 50, N = 391: 7.9, 7.3, 4.4; c = 80, N = 704: 10.6, 9.7, 5.9;
c = 64, N = 544: 14.0, 13.0, 7.9; c = 50, N = 520: 19.9, 17.8, 8.2; c = 50, N = 1040: 17.2, 15.0,
6.4. The part that falls like 1/c is the small part everywhere.

### 2.4 Is the extra factor exp(kappa s²) still there? Yes. How large?

kappa = mean of D/s² over the ring points with s < 3 (the definition of the theory report):

| c | N | u | kappa (s < 3) | D/s² at s = 8 | rho_E |
|---|---|---|---|---|---|
| 13 | 67 | 1.00 | 6.883e-04 | 9.991e-04 | 23.56 |
| 20 | 120 | 1.00 | 6.198e-04 | 8.438e-04 | 22.31 |
| 25 | 161 | 1.00 | 5.239e-04 | 7.249e-04 | 25.43 |
| 30 | 204 | 1.00 | 5.454e-04 | 7.386e-04 | 23.98 |
| 35 | 249 | 1.00 | 4.892e-04 | 6.731e-04 | 26.07 |
| 40 | 295 | 1.00 | 4.515e-04 | 6.235e-04 | 27.24 |
| 50 | 391 | 1.00 | 4.379e-04 | 5.967e-04 | 29.64 |
| 30 | 205 | 1.00 | 5.739e-04 | 7.787e-04 | 23.53 |
| 35 | 250 | 1.00 | 5.008e-04 | 6.884e-04 | 25.81 |
| 40 | 296 | 1.00 | 4.500e-04 | 6.209e-04 | 27.23 |
| **80** | **704** | **1.00** | **3.646e-04** | **4.923e-04** | 32.99 |
| 25 | 164 | 1.02 | 5.815e-04 | 8.118e-04 | 25.00 |
| 30 | 208 | 1.02 | 6.921e-04 | 9.532e-04 | 22.38 |
| 35 | 254 | 1.02 | 5.213e-04 | 7.170e-04 | 25.47 |
| 40 | 301 | 1.02 | 5.571e-04 | 7.754e-04 | 25.75 |
| **64** | **544** | **1.02** | **6.036e-04** | **8.341e-04** | 28.05 |
| 25 | 217 | 1.35 | 9.008e-04 | 1.160e-03 | 17.20 |
| 30 | 280 | 1.37 | 1.000e-03 | 1.277e-03 | 14.60 |
| 40 | 400 | 1.36 | 9.912e-04 | 1.267e-03 | 15.60 |
| 50 | 520 | 1.33 | 1.100e-03 | 1.419e-03 | 15.36 |
| 30 | 560 | 2.74 | 8.566e-04 | 1.046e-03 | 10.65 |
| 40 | 800 | 2.71 | 8.330e-04 | 1.021e-03 | 11.64 |
| 50 | 1040 | 2.66 | 9.506e-04 | 1.174e-03 | 10.80 |
| 5 | 1920 | 119.3 | 5.226e-04 | 7.051e-04 | 7.057 |
| 8 | 1920 | 57.7 | 6.236e-04 | 8.120e-04 | 7.782 |
| 13 | 1920 | 28.8 | 2.684e-04 | 3.286e-04 | 9.493 |
| 20 | 1920 | 16.0 | 5.204e-04 | 6.254e-04 | 9.433 |
| 30 | 1440 | 7.06 | 6.566e-04 | 8.122e-04 | 9.266 |

What this shows:

- kappa is between 2.7e-04 and 1.1e-03 everywhere.
- **At N = N* kappa falls slowly with c**: 5.5e-04 (c = 30), 4.9e-04 (35), 4.5e-04 (40), 4.4e-04
  (50), 3.6e-04 (c = 80, with u = 1.004). This is the same slow fall as that of the rest (2.2).
  It is not smooth: c = 25 has 5.2e-04, less than c = 30.
- **At larger matrices it does not fall with c**: about 1.0e-03 at u = 1.35 and 8.3e-04 to 9.5e-04
  at u = 2.7 for c = 30, 40, 50.
- kappa is **not monotone in N**. Below N* it is small or negative (c = 30: −7.36e-04 at N = 190,
  1.04e-04 at 196, 3.91e-04 at 200, 3.95e-04 at 202, 3.92e-04 at 203). It rises quickly through N* (c = 30:
  5.45e-04, 5.74e-04, 6.92e-04, 7.85e-04, 8.44e-04, 9.38e-04, 1.00e-03 at N = 204, 205, 208, 214,
  225, 245, 280), has its top near u = 1.35 to 1.7, and then falls slowly. The rise is not the
  same at every cut-off: at c = 35 it is slow (4.89e-04, 5.01e-04, 5.21e-04 at N = 249, 250, 254).
- For large matrices (u >= 2) kappa and rho fall together when N grows: (change of kappa) /
  (change of rho) is 1.1e-04 to 2.5e-04 in all pairs of neighbouring sizes but one (7.2e-05), for
  c = 5, 8, 13, 20, 30. So the extra factor is tied to the part of eps that depends on the matrix
  size. But at c = 5 and c = 8, where eps has stopped changing with N, kappa has also stopped at
  5.23e-04 and 6.24e-04: there it is not an effect of a small matrix.
- **kappa brought to an infinite matrix does not fall with c.** Using this link between kappa and
  rho and the extrapolated rho of section 4.4 (`run.log`, part C2b): kappa(infinite N) is between
  5.21e-04 and 5.24e-04 (c = 5), 5.55e-04 and 6.08e-04 (c = 8), 2.14e-04 and 2.53e-04 (c = 13),
  4.67e-04 and 5.09e-04 (c = 20), 5.11e-04 and 6.32e-04 (c = 30). So for the limit of large
  matrices kappa is about 5e-04 to 6e-04 at four of the five cut-offs, with c = 13 the odd one
  (2.3e-04), and no trend toward zero between c = 5 and c = 30. These are rough numbers (they
  rest on the extrapolations of section 4.4), and there is no such estimate above c = 30.
- **How large is that?** In units of x² the factor is exp(kappa (4 pi)² x²). kappa (4 pi)² is 0.057
  for kappa = 3.6e-04, 0.079 for 5.0e-04, 0.095 for 6.0e-04 and 0.158 for 1.0e-03, while f1(x)/x²
  is 0.816 at x = 0.1. So the extra factor looks like a change of f1 by 7% to 19% at small x.

### 2.5 The test of experiment 24 again, and the largest difference in its units

Experiment 24 fitted a straight line in c to ln G at fixed x and compared the slope with g(x).

| data | largest \|slope − g\| for x <= 0.9 | for x <= 0.8 |
|---|---|---|
| c = 30, 40, 50 at N = 560, 800, 1040 (files of experiment 24) | 0.00032 | 0.00031 |
| family u = 2.7, c = 30, 40, 50 (the same files) | 0.00032 | 0.00031 |
| family u = 1.35, c = 30, 40, 50 | 0.00046 | 0.00043 |
| family u = 1.02, c = 30, 35, 40, **64** | 0.00137 | 0.00050 |
| family u = 1.004, c = 30, 35, 40, **80** | 0.00210 | 0.00098 |
| family u = 1.000, c = 30, 35, 40, 50 | 0.00317 | 0.00146 |

The slope differences at N near N* are larger and negative, because there the rest falls with c
(2.2). The intercept of these fits is not f1: intercept − f1 = +0.0018 … +0.0028 at x = 0.1,
+0.0360 … +0.0445 at x = 0.5 and +0.25 … +0.35 at x = 0.9. This is the rest of 2.1 seen in
another way.

Largest |rest| on the ring points with x <= 0.9, and the same divided by c:

| c | N | u | largest \|rest\| | at x | divided by c | G > 0 on all ring points below x = |
|---|---|---|---|---|---|---|
| 13 | 240 | 3.60 | 0.3727 | 0.900 | 0.02867 | 0.9747 |
| 20 | 240 | 2.00 | 0.2714 | 0.893 | 0.01357 | 0.9931 |
| 30 | 204 | 1.00 | 0.2452 | 0.897 | 0.00817 | 0.9898 |
| 30 | 280 | 1.37 | 0.3121 | 0.897 | 0.01040 | 0.9996 |
| 40 | 295 | 1.00 | 0.2083 | 0.898 | 0.00521 | 0.9861 |
| 40 | 400 | 1.36 | 0.2931 | 0.898 | 0.00733 | 0.9861 |
| 49 | 420 | 1.10 | 0.2582 | 0.899 | 0.00527 | 0.9675 |
| 50 | 391 | 1.00 | 0.1890 | 0.900 | 0.00378 | 0.9918 |
| 50 | 520 | 1.33 | 0.3235 | 0.900 | 0.00647 | 1.0046 |
| **64** | **544** | 1.02 | **0.2393** | 0.900 | **0.00374** | 0.9862 |
| **80** | **704** | 1.00 | **0.1472** | 0.900 | **0.00184** | 0.9884 |

The largest rest is always at the last ring point below x = 0.9.

**In one sentence:** the two-term law c g + f1 is right at leading order at c = 64 and 80, but
what it leaves over at fixed x is about kappa (4 pi x)², with kappa between 3.6e-04 and 1.1e-03;
this falls only like c^(−0.5) when N = N* and not at all for larger matrices.

---

## 3. Task B: the zero-error law

Law: z_k − gamma_k = K eps exp(−2 c g − 2 f1) C_k / (gamma_k Xi'(gamma_k)²), limit constant 0.31975,
C_k = I_k + T_k (experiment 28).

### 3.1 The first zero

K = error × gamma_1 Xi'(gamma_1)² exp(2 c g(x_1)) / eps (definition of experiment 24: only g is
taken out). "Reduced K" = K exp(2 f1(x_1)) / C_1 (f1 and the exact C_1 also taken out).
Kn = Xi(0)²/F(0)² comes from the vector alone.

| c | N | u | error / eps | K | ln K | C_1 | I_1 | reduced K | Kn | (Kn − 0.319752) × c |
|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 240 | 14.91 | 2628.8965 | 0.350722 | −1.04776 | 1.107022 | 1.075943 | 0.344582 | 0.351361 | 0.1580 |
| 8 | 240 | 7.21 | 4807.4584 | 0.351507 | −1.04553 | 1.081853 | 1.069547 | 0.335608 | 0.338025 | 0.1462 |
| 9 | 240 | 6.07 | 5359.2380 | 0.350718 | −1.04777 | 1.077467 | 1.068498 | 0.333925 | 0.335769 | 0.1442 |
| 13 | 67 | 1.00 | 6996.7564 | 0.348647 | −1.05369 | 1.070237 | 1.066069 | 0.329766 | 0.330470 | 0.1393 |
| 13 | 240 | 3.60 | 6995.9980 | 0.348609 | −1.05380 | 1.069840 | 1.066066 | 0.329853 | 0.330465 | 0.1393 |
| 16 | 240 | 2.71 | 7816.5818 | 0.347244 | −1.05773 | 1.067722 | 1.065109 | 0.327848 | 0.328345 | 0.1375 |
| 20 | 120 | 1.00 | 8604.4055 | 0.346052 | −1.06117 | 1.066012 | 1.064302 | 0.326298 | 0.326543 | 0.1358 |
| 20 | 240 | 2.00 | 8602.4765 | 0.345974 | −1.06139 | 1.066034 | 1.064304 | 0.326218 | 0.326548 | 0.1359 |
| 30 | 204 | 1.00 | 9767.8431 | 0.344070 | −1.06691 | 1.063982 | 1.063265 | 0.324120 | 0.324210 | 0.1338 |
| 30 | 280 | 1.37 | 9765.9549 | 0.344004 | −1.06710 | 1.063979 | 1.063267 | 0.324058 | 0.324214 | 0.1339 |
| 40 | 295 | 1.00 | 10404.3523 | 0.342993 | −1.07004 | 1.063169 | 1.062763 | 0.323029 | 0.323070 | 0.1327 |
| 40 | 400 | 1.36 | 10403.0974 | 0.342952 | −1.07016 | 1.063176 | 1.062764 | 0.322988 | 0.323073 | 0.1328 |
| 49 | 420 | 1.10 | 10770.9123 | 0.342348 | −1.07193 | 1.062756 | 1.062490 | 0.322408 | 0.322451 | 0.1322 |
| 50 | 391 | 1.00 | 10804.7411 | 0.342311 | −1.07204 | 1.062730 | 1.062466 | 0.322370 | 0.322395 | 0.1322 |
| 50 | 520 | 1.33 | 10803.6026 | 0.342274 | −1.07214 | 1.062724 | 1.062467 | 0.322338 | 0.322397 | 0.1322 |
| **64** | **544** | 1.02 | **11166.8031** | **0.341687** | **−1.07386** | 1.062370 | 1.062209 | 0.321789 | 0.321809 | 0.1317 |
| **80** | **704** | 1.00 | **11432.7879** | **0.341242** | **−1.07516** | 1.062128 | 1.062027 | 0.321385 | 0.321393 | 0.1313 |

Note how little the first zero cares about the matrix size: at c = 30 the ratio error/eps is
9767.84 at N = 204 and 9765.95 at N = 280, while eps itself changes by a factor 1.64.

**Limits expected from the law.** Reduced K and Kn must tend to 0.319752. K (experiment 24) must
tend to 0.319752 × (limit of C_1). The limit of C_1 is the integral
∫ Xi(t)² gamma_1²/(gamma_1² − t²) dt / ∫ Xi(t)² dt = **1.061313** (file `runs/constants.json`; the
referee of the draft note found the same number, 1.0613126). Its first two terms,
1 + 10.2076/gamma_1² = 1.051091, are the form that the project used before for the first zero;
they are 1% too small, because gamma_1 = 14.13 is not large against the width of Xi. So K must
tend to **0.339357** (and not to 0.336088).

**Fit K(c) = K_inf + a/c, c = 13 … 80:**

| quantity | points | K_inf | a | largest residual |
|---|---|---|---|---|
| K (exp. 24) | reference sizes, c = 13 … 80 | 0.339989 | +0.1152 | 2.4e-04 |
| K (exp. 24) | same, with a term b/c² | 0.339410 | +0.1522 | 1.8e-05 |
| K (exp. 24) | reference sizes, c = 20 … 80 | 0.339749 | +0.1257 | 7.8e-05 |
| K (exp. 24) | reference sizes, c = 30 … 80 | 0.339620 | +0.1323 | 3.2e-05 |
| K (exp. 24) | N nearest N*, c = 13 … 80 | 0.340010 | +0.1154 | 2.7e-04 |
| K (exp. 24) | same, with a term b/c² | 0.339331 | +0.1587 | 7.9e-06 |
| **K (exp. 24)** | **all six variants** | **0.33968 ± 0.00034** | | expected 0.339357 |
| **reduced K** | six variants | **0.31977 ± 0.00007** (0.319722 … 0.319853) | +0.12 … +0.13 | expected 0.319752 |
| **Kn** | six variants | **0.31967 ± 0.00009** (0.319576 … 0.319759) | +0.13 … +0.14 | expected 0.319752 |

("±" = half of the spread of the variants; it is not a statistical error.) The pure a/c fits of K
lie 0.0003 to 0.0007 above the expected limit and move toward it when small cut-offs are left
out; the two fits with a 1/c² term give 0.33941 and 0.33933. For Kn the fits with a 1/c² term
give 0.319752 and 0.319759. So the limit constant 0.31975 is confirmed to about 4 digits, and
c = 64 and c = 80 lie on the same curve as c = 13 … 50.

**The 1/c term is known.** The referee's point: the constant of the law carries the factor
(1 + <t²>/(8 pi c)) with <t²> = 10.2076, that is 1 + 0.4061/c. Our measured Kn/0.319752 − 1 times
c is 0.412 at c = 64 and 0.411 at c = 80 (from the last column of the table: 0.1317 and 0.1313
divided by 0.319752), and falls toward 0.406. With this factor in the law:

| c | N | measured / law at the first zero, exact C_1 | with the closed form of C_1 (section 3.5) | no matrix at all (C_1 = 1.061313 + closed tail) |
|---|---|---|---|---|
| 5 | 240 | 0.99669 | 1.00101 | 1.01447 |
| 13 | 240 | 1.00034 | 1.00035 | 1.00481 |
| 20 | 240 | 0.99992 | 1.00005 | 1.00287 |
| 30 | 280 | 0.99993 | 0.99994 | 1.00178 |
| 40 | 400 | 0.99997 | 0.99998 | 1.00135 |
| 50 | 520 | 0.99996 | 0.99997 | 1.00106 |
| **64** | **544** | **1.00003** | 1.00003 | 1.00088 |
| **80** | **704** | **1.00003** | 1.00003 | 1.00071 |

So at the first zero the law with nothing fitted gives the error to 0.09% at c = 64 and 0.07% at
c = 80, and to 0.003% when the measured C_1 is used.

### 3.2 All zeros below 4 pi c

misfit = ln[ measured error / law ], law with K = 0.31975, f1 and the exact C_k of each zero.

| c | N | ln K (exp. 24) for x < 0.8 | misfit, x < 0.5 | misfit, x < 0.8 | misfit, x < 0.9 | size of the errors for x < 0.8 (log10) |
|---|---|---|---|---|---|---|
| 13 | 240 | −2.344 to −1.054 | −0.0345 to +0.0311 | −0.2482 to +0.0311 | −0.6109 to +0.0311 | −54.7 to −5.3 |
| 20 | 240 | −2.328 to −1.061 | −0.0678 to +0.0200 | −0.2852 to +0.0200 | −0.5312 to +0.0200 | −91.9 to −9.3 |
| 30 | 204 | −2.337 to −1.067 | −0.0453 to +0.0136 | −0.2308 to +0.0136 | −0.4798 to +0.0136 | −145.4 to −13.7 |
| 30 | 280 | −2.456 to −1.067 | −0.0844 to +0.0134 | −0.3472 to +0.0134 | −0.6134 to +0.0134 | −145.6 to −14.0 |
| 40 | 295 | −2.312 to −1.070 | −0.0390 to +0.0102 | −0.1991 to +0.0102 | −0.4065 to +0.0102 | −199.3 to −17.5 |
| 40 | 400 | −2.446 to −1.070 | −0.0861 to +0.0101 | −0.3420 to +0.0101 | −0.5762 to +0.0101 | −199.5 to −17.8 |
| 49 | 420 | −2.410 to −1.072 | −0.0661 to +0.0083 | −0.2820 to +0.0083 | −0.5081 to +0.0083 | −248.0 to −22.6 |
| 50 | 391 | −2.288 to −1.072 | −0.0382 to +0.0082 | −0.1839 to +0.0082 | −0.3652 to +0.0082 | −253.4 to −21.8 |
| 50 | 520 | −2.506 to −1.072 | −0.0972 to +0.0081 | −0.3784 to +0.0081 | −0.6333 to +0.0081 | −253.6 to −22.2 |
| **64** | **544** | **−2.353 to −1.074** | −0.0546 to +0.0064 | −0.2458 to +0.0064 | −0.4655 to +0.0064 | −329.3 to −29.2 |
| **80** | **704** | **−2.267 to −1.075** | −0.0321 to +0.0051 | −0.1463 to +0.0051 | −0.2891 to +0.0051 | −416.1 to −35.9 |

How to read it: the errors at c = 80 run over 380 orders of magnitude (from 1e-416 to 1e-36 for
x < 0.8), and the law gives each of them within a factor between exp(−0.146) = 0.86 and
exp(+0.0051) = 1.005. The spread of ln K (experiment 24) for x < 0.8 is 1.28 at c = 64 and 1.19
at c = 80; it is the factor exp(−2 f1) C_k of the law, not a misfit.

The misfit is the rest of section 2, seen through the zeros: misfit = ln(Kn/0.319752) − 2 rest(x).
I checked this for every zero with x < 0.8: the two sides differ by at most 1.4e-06 at c = 80,
3.9e-06 at c = 64 (7.8e-06 at c = 49, 2.7e-05 at c = 30, 2.0e-04 at c = 13, 3.6e-02 at c = 5). So
the zero-error law is off exactly where and as much as the factor law is. The misfit is smallest
for the matrices with N = N* (and there it gets smaller with c: −0.23, −0.20, −0.18, −0.15 at
x just below 0.8 for c = 30, 40, 50, 80) and larger for the matrices with u = 1.35 (−0.35, −0.34,
−0.38 for c = 30, 40, 50).

### 3.3 Sign of the errors; where the error passes half a gap

| c | N | zeros below 4 pi c | all errors positive | error larger than half the gap to the next zero, first at x (zero number) |
|---|---|---|---|---|
| 9 | 240 | 35 | yes | 0.9892 (35) |
| 13 | 67 | 60 | yes | 0.9724 (58) |
| 13 | 240 | 60 | yes | 1.0351 (63) |
| 16 | 240 | 79 | yes | 1.0156 (82) |
| 20 | 120 | 109 | yes | 0.9872 (107) |
| 30 | 204 | 187 | yes | 0.9969 (186) |
| 40 | 295 | 272 | yes | 0.9827 (266) |
| 49 | 420 | 353 | yes | 0.9982 (352) |
| 50 | 391 | 361 | yes | 0.9895 (357) |
| 50 | 520 | 361 | yes | 1.0040 (364) |
| **64** | **544** | **494** | **yes** | **0.9859 (486)** |
| **80** | **704** | **653** | **yes** | **0.9880 (644)** |

In every run all errors below 4 pi c are positive (z_k lies above gamma_k), and the error reaches
half a gap between x = 0.97 and x = 1.04.

### 3.4 Sum rule and identity at the new cut-offs

| c | N | sum rule: direct + tail − 1 | largest \|C − I − T\| below 4 pi c | T at x = 0.3, 0.5, 0.7, 0.9 |
|---|---|---|---|---|
| 9 | 240 | −2.54e-08 | 1.1e-13 | 0.0555, 0.1812, 0.4992, 2.3456 |
| 16 | 240 | −5.77e-09 | 6.8e-14 | 0.0511, 0.1655, 0.4401, 1.7403 |
| 49 | 420 | −1.16e-07 | 8.9e-12 | 0.0487, 0.1564, 0.4067, 1.3571 |
| 64 | 544 | +1.22e-08 | 4.8e-12 | 0.0505, 0.1628, 0.4283, 1.4978 |
| 80 | 704 | +1.37e-09 | 1.4e-12 | 0.0495, 0.1592, 0.4158, 1.4092 |

Share of eps carried by the zeta zeros:

| c | below 2 pi c | below 4 pi c | 4 pi c to 8 pi c | above 8 pi c | half of eps lies below x = |
|---|---|---|---|---|---|
| 64 | 3.6e-120 | 0.1147 | 0.5563 | 0.3290 | 1.402 |
| 80 | 1.1e-149 | 0.0871 | 0.5838 | 0.3290 | 1.385 |

These are the same shares as at c = 30 … 50 (experiment 28): about one third above 8 pi c.

### 3.5 The closed form of C_k (FINDINGS F28.8) at c = 64 and c = 80

The coordinator's formula: T_k = 1/sqrt(1 − x_k²) − 1, so C_k = I_k + 1/sqrt(1 − x_k²) − 1.
Median of (measured T_k)/(formula) over the zeros in a range of x:

| c | N | u | x: 0–0.3 | 0.3–0.5 | 0.5–0.7 | 0.7–0.8 | 0.8–0.9 | 0.9–0.95 |
|---|---|---|---|---|---|---|---|---|
| 13 | 240 | 3.60 | 1.003 | 1.006 | 1.016 | 1.042 | 1.120 | 1.222 |
| 20 | 240 | 2.00 | 1.093 | 1.099 | 1.113 | 1.138 | 1.187 | 1.333 |
| 30 | 204 | 1.00 | 1.019 | 1.022 | 1.029 | 1.044 | 1.074 | 1.175 |
| 30 | 280 | 1.37 | 1.012 | 1.015 | 1.022 | 1.038 | 1.068 | 1.169 |
| 40 | 295 | 1.00 | 1.029 | 1.033 | 1.043 | 1.061 | 1.097 | 1.208 |
| 40 | 400 | 1.36 | 1.043 | 1.049 | 1.062 | 1.084 | 1.123 | 1.221 |
| 49 | 420 | 1.10 | 1.009 | 1.010 | 1.013 | 1.019 | 1.031 | 1.070 |
| 50 | 391 | 1.00 | 1.046 | 1.051 | 1.062 | 1.082 | 1.121 | 1.229 |
| 50 | 520 | 1.33 | 1.017 | 1.019 | 1.023 | 1.031 | 1.047 | 1.089 |
| **64** | **544** | 1.02 | 1.043 | 1.048 | 1.059 | 1.079 | 1.114 | 1.202 |
| **80** | **704** | 1.00 | 1.025 | 1.027 | 1.033 | 1.043 | 1.063 | 1.118 |

(The rows for c = 13, 30, 50 with the sizes of experiment 28 repeat the numbers of F28.8: 1.003 …
1.120, 1.012 … 1.068, 1.017 … 1.047.)

What it shows at the new cut-offs:

- The formula holds at c = 64 and c = 80 to a few percent: the measured tail is 4.3% to 11.4%
  above it at c = 64 and 2.5% to 6.3% above it at c = 80, for x < 0.9. It is above the formula in
  every range and at every cut-off, and the gap grows toward the edge.
- The gap does not shrink steadily with c: 1.009 at c = 49, 1.046 and 1.017 at c = 50 (two matrix
  sizes), 1.043 at c = 64, 1.025 at c = 80 (lowest range). It also depends on the matrix size.
  So "the formula is exact in the limit" is not shown by these numbers, and not ruled out.
- In the whole constant C_k the difference is small: ln(C closed / C exact) lies between −0.0199
  and 0 for x < 0.8 at c = 80 (−0.0362 at c = 64; −0.0489 and −0.0832 for x < 0.9).

**The law with nothing measured but eps and I_k** (norm factor, f1, closed form of C_k):

| c | N | misfit, x < 0.5 | misfit, x < 0.8 | misfit, x < 0.9 | the same with the exact C_k, x < 0.8 |
|---|---|---|---|---|---|
| 30 | 204 | −0.0555 to +0.0001 | −0.2233 to +0.0001 | −0.4284 to +0.0001 | −0.2442 to +0.0001 |
| 40 | 295 | −0.0442 to +0.0001 | −0.1802 to +0.0001 | −0.3405 to +0.0001 | −0.2093 to +0.0001 |
| 50 | 391 | −0.0389 to +0.0001 | −0.1544 to +0.0001 | −0.2836 to +0.0001 | −0.1920 to +0.0001 |
| 50 | 520 | −0.1026 to −0.0000 | −0.3718 to −0.0000 | −0.6051 to −0.0000 | −0.3864 to −0.0000 |
| **64** | **544** | −0.0540 to +0.0000 | −0.2159 to +0.0000 | −0.3887 to +0.0000 | −0.2521 to +0.0000 |
| **80** | **704** | −0.0333 to +0.0000 | −0.1314 to +0.0000 | −0.2453 to +0.0000 | −0.1513 to +0.0000 |

With the closed form the misfit is a little smaller than with the exact C_k, because the closed
form is too small and the law is too large: two errors that partly cancel. The real misfit of
the law is the column with the exact C_k, and it is the rest of section 2 (minus 2 × rest).

---

## 4. Task C: the eigenvalue

### 4.1 delta_4: exact value against the large-c form

rho needs delta_4. The task gives the large-c form (2^14 √2 pi^5 / 3) c^4.5 e^(−4 pi c). The exact
delta_4 (from the prolate function, my script `exp31_prolate.py`) is smaller:

| c | 5 | 9 | 13 | 16 | 20 | 30 | 40 | 49 | 50 | 64 | 67 | 80 | 90 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| exact / large-c form | 0.7621 | 0.8642 | 0.9050 | 0.9225 | 0.9378 | 0.9583 | 0.9687 | 0.9744 | 0.9749 | 0.9804 | 0.9812 | 0.9843 | 0.9860 |

(1 − ratio) × c is 1.19 … 1.26, so the ratio is close to 1 − 1.26/c. ACL's published rho uses the
exact delta_4. Below, rho_E uses the exact value and rho_L the large-c form.

### 4.2 eps and rho against the matrix size

| c | N | u | eps | ln eps | rho_L | rho_E |
|---|---|---|---|---|---|---|
| 5 | 120 | 7.46 | 9.754959e-18 | −39.1688 | 5.7256 | 7.5131 |
| 5 | 1920 | 119.3 | 9.162864e-18 | −39.2314 | 5.3781 | 7.0571 |
| 9 | 40 | 1.011 | 5.392744e-38 | −85.8132 | 15.1951 | 17.5819 |
| 9 | 44 | 1.113 | 4.360795e-38 | −86.0256 | 12.2874 | 14.2175 |
| 9 | 60 | 1.517 | 3.774221e-38 | −86.1700 | 10.6346 | 12.3051 |
| 9 | 87 | 2.200 | 3.208629e-38 | −86.3324 | 9.0409 | 10.4611 |
| 9 | 120 | 3.034 | 2.954058e-38 | −86.4151 | 8.3236 | 9.6311 |
| 9 | 160 | 4.046 | 2.781669e-38 | −86.4752 | 7.8379 | 9.0690 |
| 9 | 240 | 6.068 | 2.746807e-38 | −86.4878 | 7.7397 | 8.9554 |
| 9 | 320 | 8.091 | 2.679444e-38 | −86.5126 | 7.5499 | 8.7358 |
| 9 | 480 | 12.137 | 2.572657e-38 | −86.5533 | 7.2490 | 8.3876 |
| 13 | 67 | 1.005 | 5.856795e-59 | −134.0849 | 21.3266 | 23.5642 |
| 13 | 90 | 1.350 | 4.190536e-59 | −134.4197 | 15.2592 | 16.8601 |
| 13 | 240 | 3.599 | 2.818786e-59 | −134.8162 | 10.2642 | 11.3411 |
| 13 | 480 | 7.198 | 2.542938e-59 | −134.9192 | 9.2597 | 10.2312 |
| 13 | 960 | 14.40 | 2.449869e-59 | −134.9565 | 8.9208 | 9.8568 |
| 13 | 1920 | 28.79 | 2.359438e-59 | −134.9941 | 8.5915 | 9.4929 |
| 16 | 89 | 1.003 | 6.287786e-75 | −170.8553 | 21.2071 | 22.9884 |
| 16 | 98 | 1.105 | 4.940034e-75 | −171.0965 | 16.6615 | 18.0610 |
| 16 | 130 | 1.465 | 3.612661e-75 | −171.4094 | 12.1846 | 13.2080 |
| 16 | 195 | 2.198 | 3.037867e-75 | −171.5827 | 10.2460 | 11.1066 |
| 16 | 240 | 2.705 | 2.846311e-75 | −171.6479 | 9.5999 | 10.4062 |
| 16 | 320 | 3.607 | 2.657466e-75 | −171.7165 | 8.9630 | 9.7158 |
| 16 | 480 | 5.410 | 2.553473e-75 | −171.7564 | 8.6122 | 9.3356 |
| 20 | 120 | 1.001 | 2.504714e-96 | −220.1300 | 20.9251 | 22.3135 |
| 20 | 240 | 2.003 | 1.342481e-96 | −220.7536 | 11.2155 | 11.9596 |
| 20 | 480 | 4.006 | 1.165107e-96 | −220.8954 | 9.7337 | 10.3795 |
| 20 | 960 | 8.011 | 1.079509e-96 | −220.9717 | 9.0185 | 9.6169 |
| 20 | 1920 | 16.02 | 1.058802e-96 | −220.9910 | 8.8456 | 9.4325 |
| 25 | 161 | 1.000 | 4.071727e-123 | −281.8139 | 24.1613 | 25.4311 |
| 25 | 164 | 1.019 | 4.002523e-123 | −281.8310 | 23.7507 | 24.9988 |
| 25 | 217 | 1.348 | 2.753654e-123 | −282.2050 | 16.3400 | 17.1987 |
| 30 | 204 | 1.000 | 4.537451e-150 | −343.8754 | 22.9808 | 23.9806 |
| 30 | 208 | 1.019 | 4.234800e-150 | −343.9444 | 21.4480 | 22.3811 |
| 30 | 214 | 1.049 | 3.863063e-150 | −344.0363 | 19.5653 | 20.4164 |
| 30 | 225 | 1.103 | 3.589324e-150 | −344.1098 | 18.1789 | 18.9697 |
| 30 | 245 | 1.201 | 3.124833e-150 | −344.2484 | 15.8263 | 16.5148 |
| 30 | 280 | 1.372 | 2.762419e-150 | −344.3717 | 13.9908 | 14.5995 |
| 30 | 340 | 1.666 | 2.386796e-150 | −344.5178 | 12.0884 | 12.6143 |
| 30 | 560 | 2.744 | 2.014655e-150 | −344.6873 | 10.2036 | 10.6475 |
| 30 | 960 | 4.704 | 1.827559e-150 | −344.7848 | 9.2560 | 9.6587 |
| 30 | 1440 | 7.056 | 1.753160e-150 | −344.8263 | 8.8792 | 9.2655 |
| 35 | 250 | 1.005 | 5.070707e-177 | −405.9341 | 24.8822 | 25.8057 |
| 40 | 295 | 1.000 | 5.057398e-204 | −468.1065 | 26.3822 | 27.2359 |
| 40 | 301 | 1.020 | 4.780981e-204 | −468.1627 | 24.9402 | 25.7473 |
| 40 | 310 | 1.050 | 4.283042e-204 | −468.2727 | 22.3427 | 23.0657 |
| 40 | 325 | 1.101 | 3.791656e-204 | −468.3946 | 19.7794 | 20.4194 |
| 40 | 400 | 1.355 | 2.897646e-204 | −468.6635 | 15.1157 | 15.6049 |
| 40 | 800 | 2.711 | 2.161735e-204 | −468.9564 | 11.2768 | 11.6417 |
| 49 | 420 | 1.101 | 8.460043e-253 | −580.4187 | 23.2109 | 23.8213 |
| 50 | 391 | 0.999 | 4.023034e-258 | −592.6749 | 28.8999 | 29.6444 |
| 50 | 520 | 1.329 | 2.083848e-258 | −593.3327 | 14.9696 | 15.3552 |
| 50 | 1040 | 2.658 | 1.465088e-258 | −593.6850 | 10.5246 | 10.7957 |
| **64** | **544** | 1.022 | **4.574862e-334** | −767.5428 | **27.5012** | **28.0523** |
| **80** | **704** | 1.004 | **7.054872e-421** | −967.4346 | **32.4679** | **32.9869** |

(The full list, with all sizes of c = 5, 8, 20, 25, 35, is in `run.log`, part C1. Sizes below
N* are in part A2b only.)

**The main fact:** eps is far from its large-matrix value at N = N*. rho_E of the matrix nearest
N* divided by the infinite-matrix value is 2.13 (c = 9), 2.53 (13), 2.55 (16), 2.42 (20), 2.75
(30), 2.85 (40), 3.36 (50). And it falls steeply just above N*: at c = 30, rho_E is 23.98 at
N = 204 and 22.38 at N = 208; at c = 40, 27.24 at N = 295 and 25.75 at N = 301. Below N* it is
steeper still: at c = 30 rho_L is 55.86 at N = 190, 31.98 at N = 196, 25.38 at N = 203 and 22.98
at N = 204 (one single mode, from 203 to 204, lowers eps by 9.45%). At c = 40 the mode from 294
to 295 lowers eps by 4.87% and the mode from 295 to 296 by 0.03%.

### 4.3 How rho grows with c

At the same relative matrix size:

| u | c=9 | 13 | 16 | 20 | 25 | 30 | 35 | 40 | 50 | 64 | 80 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1.00 | 17.58 | 23.56 | 22.99 | 22.31 | 25.43 | 23.95 | 26.13 | 27.24 | 29.61 | 28.05 (at u = 1.022) | 32.99 (at u = 1.004) |
| 1.35 | 13.06 | 16.85 | 14.60 | 14.67 | 17.20 | 14.83 | — | 15.69 | 15.27 | — | — |
| 2.70 | 9.96 | 12.61 | 10.41 | 11.06 | — | 10.72 | — | 11.67 | 10.80 | — | — |

Brought to u = 1 with the slopes d ln(rho)/du measured at c = 30, 35, 40 (−3.5 to −1.2):
rho_E = 28.8 to 30.3 at c = 64 and 33.1 to 33.5 at c = 80.

So: **at N = N* rho grows with c** (22.3 at c = 20, 29.6 at c = 50, 29 to 30 at c = 64, 33.1 to
33.5 at c = 80), with scatter (c = 25 lies above c = 30). **At larger matrices it does not grow**
between c = 16 and 50 (14.6 to 17.2 at u = 1.35; 10.4 to 11.7 at u = 2.7; no trend, scatter of
10 to 15%). The growth at N = N* is therefore a growth of the matrix-size effect, not of the
eigenvalue of the limit problem.

### 4.4 Extrapolation to an infinite matrix

eps can only fall when N grows (the spaces are nested), so the value at the largest N is an upper
bound for the limit r. Three laws in u were fitted to the sizes with u >= 1.9:
**P:** rho = r (1 + A u^(−p)); **Q:** rho = r + a/u + b/u²; **L:** a straight line in 1/u through
the two largest sizes. The value given is the middle one of the three, and "±" is half of their
spread (not a statistical error).

| c | sizes used | largest u | rho_E there | P: r (p) | Q: r | L: r | **r** |
|---|---|---|---|---|---|---|---|
| 5 | 120 … 1920 (5 sizes) | 119.3 | 7.0571 | 7.0567 (2.32) | 7.0636 | 7.0536 | **7.057 ± 0.005** |
| 8 | 120 … 1920 (5) | 57.7 | 7.7815 | 7.5541 (0.70) | 7.6095 | 7.7515 | **7.61 ± 0.10** |
| 9 | 87 … 480 (6) | 12.1 | 8.3876 | 8.3108 (1.42) | 8.2535 | 7.6913 | **8.25 ± 0.31** |
| 13 | 240 … 1920 (4) | 28.8 | 9.4929 | 9.2979 (1.04) | 9.3070 | 9.1291 | **9.30 ± 0.09** |
| 16 | 195 … 480 (4) | 5.4 | 9.3356 | 9.0088 (2.11) | 9.0636 | 8.5752 | **9.01 ± 0.24** |
| 20 | 240 … 1920 (8) | 16.0 | 9.4325 | 9.2221 (1.30) | 9.1341 | 9.2480 | **9.22 ± 0.06** |

For c = 30, 40, 50 there are fewer than four sizes above u = 1.9. There I divided rho at the
largest N by the ratio eps(N)/eps(infinite) of law P of c = 9, 13, 16, 20 at the same u (and for
c = 30 I added its own law L):

| c | largest N (u) | rho_E there | values of r | **r (rough)** |
|---|---|---|---|---|
| 30 | 1440 (7.06) | 9.2655 | 8.835, 8.360, 9.084, 8.763, 8.479 | **8.72 ± 0.36** |
| 40 | 800 (2.71) | 11.6417 | 9.789, 9.002, 10.119, 9.705 | **9.56 ± 0.56** |
| 50 | 1040 (2.66) | 10.7957 | 9.037, 8.309, 9.333, 8.961 | **8.82 ± 0.51** |

**For c = 49, 64 and 80 only one matrix near N* exists, so there is no extrapolation.** If one
divides rho_E by the measured ratio rho(same u)/rho(infinite) of the other cut-offs, one gets the
ranges 8.7 to 11.8 (c = 49), 8.7 to 11.9 (c = 64) and 9.9 to 13.7 (c = 80). The lower ends come
from c = 50 and the upper ends from c = 16 and 20. Since that ratio grows with c (2.42 at c = 20,
3.36 at c = 50), the lower ends are the more likely ones. These ranges only say that c = 64 and
c = 80 are not in conflict with a limit near 9 to 10.

**Which law in N.** Law P is the best single description. Its ratio eps(N)/eps(infinite) at
u = 2, 4, 8, 16 is 1.297, 1.120, 1.049, 1.020 at c = 20 (1.291, 1.109, 1.041, 1.015 at c = 9;
1.403, 1.196, 1.095, 1.046 at c = 13; 1.286, 1.066, 1.015, 1.004 at c = 16). Experiment 26 found
1.326, 1.142, 1.060, 1.014 for characters at the same relative sizes. So the size of the effect is
the same as for characters, but the power p is not the same at every cut-off (0.70 to 2.32), and
the points do not lie on a smooth curve (c = 9: rho_E = 9.069, 8.955, 8.736, 8.388 at N = 160, 240,
320, 480). **The uncertainties above are therefore lower limits of the true uncertainty.**

**Warning for c = 13.** From N = 480 to 960 rho_E falls by 0.374 and from 960 to 1920 by 0.364.
A series that has nearly converged would show a much smaller second step. So at c = 13 the
limit is not pinned down: the three laws say 9.13 to 9.31, and all one can say safely is "below
9.4929".

### 4.5 Published numbers

**ACL** (rho with the exact delta_4):

| c | published | ours at the largest N | ours, infinite N |
|---|---|---|---|
| 5 | 7.06 | 7.0571 (N = 1920) | 7.057 ± 0.005 |
| 13 | 9.49 | 9.4929 (N = 1920) | 9.30 ± 0.09 (see the warning in 4.4) |

At c = 5 the three agree. At c = 13 our value at N = 1920 equals the published value to its three
digits, but our series is still falling there. Either ACL's number belongs to a matrix of about our
largest size, or our series stops falling just after N = 1920 and the fitted laws over-shoot. I
cannot decide this: the next size (N = 3840) would need about 51 GB with the library routine.

**Oviedo Briones** ("true ln eps_zeta"; lambda = 3, 4, 7 means c = 9, 16, 49):

| c | published | ours at N nearest N* | ours at the largest N | ours, infinite N | ours equals the published value at |
|---|---|---|---|---|---|
| 9 | −86.2 | −85.813 (N = 40) | −86.553 (N = 480) | −86.569 ± 0.038 | N = 65 (u = 1.64) |
| 16 | −171.3 | −170.855 (N = 89) | −171.756 (N = 480) | −171.792 ± 0.027 | N = 119 (u = 1.34) |
| 49 | −581 | −580.419 (N = 420, u = 1.10) | the same | between −581.43 and −581.12 (very rough) | no stored size |

In all three cases the published value lies between our value for a matrix near N* and our
infinite-matrix value. It is 0.37 (c = 9) and 0.49 (c = 16) above our infinite-matrix value, which
is a factor 1.4 to 1.6 in eps; this is the size of the matrix effect at u = 1.3 to 1.6. So the
agreement is "to the digits printed, if the published numbers belong to matrices of moderate size".
I do not know which size Oviedo Briones used.

Osman's table was compared in experiment 28 and is not repeated here (but see section 5).

---

## 5. Groskin's ratio (error of the first zero) / (lowest eigenvalue)

Groskin writes that this ratio "ranges from approximately 6999 at c = 13 to 18489 at c = 67".

**The question is settled by runs that the project already had** (the coordinator told me this
while I was working). The referee of the draft note read the stored runs of experiment 3 at
c = 67 (`results/exp3/runs/c67_N*_fast.json`; table in
`results/noteD_referee/check3_c67_stored.txt`). **These ten numbers are copied from that file,
they were not computed in this experiment:**

| N | 100 | 120 | 150 | 160 | 200 | 280 | 360 | 440 | 540 | 560 |
|---|---|---|---|---|---|---|---|---|---|---|
| ratio | 18469.9 | 15984.9 | 14021.5 | 13624.3 | 12569.4 | 11697.9 | 11387.5 | 11268.4 | 11226.8 | 11226.0 |

So Groskin's 18489 is the value of a matrix with N = 100 (the coordinator adds that his paper
calls the table a "15-point c-sweep at N=100, T=800"), and a full-size matrix (N = 560, N* = 563.4)
gives 11226.0.

**My own runs at c = 67**, made before I knew of the stored ones, are one more set of rows. The
ratio uses the eps_N of the same small matrix:

| N | u | eps_N | ratio | C_1 |
|---|---|---|---|---|
| 56 | 0.099 | 1.8100e-119 | 41662.503 | 1.062365 |
| 85 | 0.151 | 9.7565e-157 | 21715.301 | 1.062131 |
| 90 | 0.160 | 6.2432e-162 | 20472.379 | 1.061523 |
| 95 | 0.169 | 1.6767e-167 | 19365.856 | 1.061761 |
| 98 | 0.174 | 1.0425e-170 | 18799.002 | 1.061903 |
| **100** | 0.177 | 1.1378e-172 | **18469.908** | 1.061743 |
| 102 | 0.181 | 9.9960e-175 | 18149.788 | 1.061803 |
| 105 | 0.186 | 7.2669e-178 | 17694.887 | 1.061747 |
| 110 | 0.195 | 8.4278e-183 | 17045.355 | 1.061818 |
| 113 | 0.201 | 9.9835e-186 | 16695.812 | 1.061908 |
| 120 | 0.213 | 2.0040e-192 | 15984.892 | 1.061910 |
| 128 | 0.227 | 6.8656e-200 | 15313.628 | 1.061960 |
| 141 | 0.250 | 3.4118e-211 | 14480.127 | 1.061977 |
| 169 | 0.300 | 1.6845e-233 | 13303.408 | 1.062249 |
| 225 | 0.399 | 3.2376e-269 | 12187.021 | 1.062325 |

They agree with the stored runs at the two sizes that both have (N = 100: 18469.908 against
18469.9; N = 120: 15984.892 against 15984.9), and they add the fine steps around N = 100: the
ratio equals 18489 at N = 99.9, N = 100 gives 0.10% less than 18489, N = 98 gives 1.7% more and
N = 102 gives 1.8% less. With N = 100 at c = 13 the ratio is 6992.374, which is 0.09% below
"approximately 6999" (at c = 13 this is no test of N: the ratio is 6992 to 7012 for every N from
60 to 480). The remaining 0.10% (same sign at both cut-offs) is not explained.

The factor C_1 is 1.0615 to 1.0624 for every N in the table. So the large ratio of a small matrix
does not come from C_1; it comes from the shape of F_N (its slope at the zero).

**The law for a full-size matrix:**

| c | measured (N) | law, old form (C_1 = 1 + 10.2076/gamma_1²) | law with the full C_1 = 1.061313 | law with the full C_1 and the norm factor | measured / last column |
|---|---|---|---|---|---|
| 13 | 6996.00 (240) | 6662.9 | 6727.7 | 6937.9 | 1.00837 |
| 50 | 10803.60 (520) | 10599.6 | 10702.7 | 10789.6 | 1.00129 |
| **64** | **11166.80 (544)** | 10978.3 | 11085.1 | 11155.4 | 1.00102 |
| 67 | 11226.0 (560; stored run) | 11040.0 | 11147.4 | 11215.0 | — |
| **80** | **11432.79 (704)** | 11256.5 | 11366.0 | 11423.7 | 1.00080 |
| 100 | — | — | — | 11642.5 | — |
| infinity | — | 12436.5 | 12557.4 | 12557.4 | — |

The old form was 1.7% (c = 64) and 1.5% (c = 80) below the measurement; the corrected law is 0.10%
and 0.08% below. The rest of the gap is that C_1 is not yet at its limit (1.062370 at c = 64,
1.062128 at c = 80, limit 1.061313); with the measured C_1 the gap is 0.003% (section 3.1). For
c → infinity the ratio tends to 12557, so **no cut-off gives 18489 with a full-size matrix.**

**With N = 100 at Osman's cut-offs:** c = 17: 8041.675 (published 8052.033, −0.13%); c = 19:
8450.335 (published 8441.326, +0.11%); c = 23: 9254.913 (published 9097.646, **+1.7%**). So at
c = 23 Osman's matrix is not N = 100 (experiment 28 used N = 120 there).

Two more ground states at c = 67 (N = 282 and 338) were computed before the coordinator's
message; I did not use them.

---

## 6. Summary table and figure

One row per cut-off for the matrix whose zeros were computed ("reference"), and for c = 13 … 50
also the matrix nearest to N*.

| c | N | u | eps | rho_L | rho_E | rho_E, infinite N | K at zero 1 | largest \|rest\|, x <= 0.9 (and /c) | zeros below 4 pi c | error > half a gap at x |
|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 240 | 14.91 | 9.2810e-18 | 5.45 | 7.15 | 7.057 ± 0.005 | 0.35072 | 0.4843 (0.09686) | 14 | 0.968 |
| 8 | 240 | 7.21 | 4.2871e-33 | 7.16 | 8.44 | 7.61 ± 0.10 | 0.35151 | 0.4241 (0.05301) | 29 | 1.032 |
| 9 | 240 | 6.07 | 2.7468e-38 | 7.74 | 8.96 | 8.25 ± 0.31 | 0.35072 | 0.4552 (0.05058) | 35 | 0.989 |
| 13 | 67 | 1.00 | 5.8568e-59 | 21.33 | 23.56 | 9.30 ± 0.09 | 0.34865 | 0.6127 (0.04713) | 60 | 0.972 |
| 13 | 240 | 3.60 | 2.8188e-59 | 10.26 | 11.34 | 9.30 ± 0.09 | 0.34861 | 0.3727 (0.02867) | 60 | 1.035 |
| 16 | 89 | 1.00 | 6.2878e-75 | 21.21 | 22.99 | 9.01 ± 0.24 | — | 0.3622 (0.02264) | 79 | — |
| 16 | 240 | 2.71 | 2.8463e-75 | 9.60 | 10.41 | 9.01 ± 0.24 | 0.34724 | 0.2907 (0.01817) | 79 | 1.016 |
| 20 | 120 | 1.00 | 2.5047e-96 | 20.93 | 22.31 | 9.22 ± 0.06 | 0.34605 | 0.3076 (0.01538) | 109 | 0.987 |
| 20 | 240 | 2.00 | 1.3425e-96 | 11.22 | 11.96 | 9.22 ± 0.06 | 0.34597 | 0.2714 (0.01357) | 109 | 0.993 |
| 30 | 204 | 1.00 | 4.5375e-150 | 22.98 | 23.98 | 8.72 ± 0.36 (rough) | 0.34407 | 0.2452 (0.00817) | 187 | 0.997 |
| 30 | 280 | 1.37 | 2.7624e-150 | 13.99 | 14.60 | 8.72 ± 0.36 (rough) | 0.34400 | 0.3121 (0.01040) | 187 | 0.997 |
| 40 | 295 | 1.00 | 5.0574e-204 | 26.38 | 27.24 | 9.56 ± 0.56 (rough) | 0.34299 | 0.2083 (0.00521) | 272 | 0.983 |
| 40 | 400 | 1.36 | 2.8976e-204 | 15.12 | 15.60 | 9.56 ± 0.56 (rough) | 0.34295 | 0.2931 (0.00733) | 272 | 1.005 |
| 49 | 420 | 1.10 | 8.4600e-253 | 23.21 | 23.82 | none (8.7 to 11.8, see 4.4) | 0.34235 | 0.2582 (0.00527) | 353 | 0.998 |
| 50 | 391 | 1.00 | 4.0230e-258 | 28.90 | 29.64 | 8.82 ± 0.51 (rough) | 0.34231 | 0.1890 (0.00378) | 361 | 0.989 |
| 50 | 520 | 1.33 | 2.0838e-258 | 14.97 | 15.36 | 8.82 ± 0.51 (rough) | 0.34227 | 0.3235 (0.00647) | 361 | 1.004 |
| **64** | **544** | 1.02 | **4.5749e-334** | 27.50 | 28.05 | none (8.7 to 11.9, see 4.4) | 0.34169 | 0.2393 (0.00374) | 494 | 0.986 |
| **80** | **704** | 1.00 | **7.0549e-421** | 32.47 | 32.99 | none (9.9 to 13.7, see 4.4) | 0.34124 | 0.1472 (0.00184) | 653 | 0.988 |
| 90 | | | not computed | | | | | | | |
| 100 | 924 | | not in this report (section 11) | | | | | | | |

**Figure:** `results/exp31/fig1_large_cutoffs.png`, six panels.
(a) rest/s² against x for c = 30, 40, 50, 64, 80 at N nearest N*, and the prolate guess alone;
(b) c × rest of the prolate guess for c = 30, 64, 100, 200 (the curves fall on each other);
(c) log10(measured error / law) for every zero, c = 30, 40, 50, 64, 80;
(d) K at the first zero against 1/c, with the straight-line fit and the expected limit 0.3394;
(e) rho_E against the relative matrix size u for c = 9, 13, 20, 30, 50, and the single points of
c = 64 and c = 80;
(f) the ratio of section 5 against u at c = 67: my runs, the stored runs of experiment 3,
Groskin's 18489 and the law for a full-size matrix.

---

## 7. What passed and what failed

**Passed**

- Leading order of the factor law at c = 64 and c = 80: |slope − g| <= 0.00050 and 0.00098 for
  x <= 0.8.
- Zero-error law at c = 64 and c = 80: all 494 and 653 errors positive; the first zero is given
  to 0.003% with the norm factor and the measured C_1; the constant 0.31975 is confirmed by the
  fits (reduced K: 0.31977 ± 0.00007; Kn: 0.31967 ± 0.00009).
- Identity of experiment 28 and the sum rule at c = 9, 16, 49, 64, 80.
- Stability of the errors at c = 64 and c = 80 (1.1e-40 and 2.7e-40 relative at 2048 more bits).
- The closed form of C_k at c = 64 and c = 80: within 0.036 and 0.020 in ln C for x < 0.8.
- ACL's rho at c = 5 (7.0571 against 7.06).
- Groskin's 18489 (N = 100), by two independent sets of runs.
- Reproductions: kappa of the theory report at c = 13; 0.00032 of experiment 24; the theory
  helper's delta_4 and prolate guess; the numbers of F28.8 for c = 13, 30, 50.

**Failed, or did not come out as the task expected**

- "The rest falls like 1/c at fixed x": **no.** Power 0.5 (N = N*, c = 30 … 80), 0.15 (u = 1.02),
  −0.1 (u = 1.35, 2.7) in place of 1. Size: rest(x = 0.5) is 0.019 at c = 80 and 0.031 at c = 64,
  where the 1/c part alone (the prolate guess) gives 0.1393/80 and 0.1397/64, about 0.002.
- The misfit of the zero-error law at fixed x is that same rest: −0.15 to −0.38 at x just below
  0.8 for all runs with c = 30 … 80.
- Pure a/c fits of K (experiment 24) end 0.0003 to 0.0007 above the expected 0.339357; a 1/c²
  term is needed (then 0.33941 and 0.33933).
- The closed form of C_k is a few percent too small everywhere, and the gap does not shrink
  steadily with c.
- ACL's rho at c = 13: our N = 1920 value agrees (9.4929), our extrapolation does not (9.30 ± 0.09).
  Open.
- Extrapolation to infinite N: rough for c = 30, 40, 50 (± 0.4 to 0.6); none for c = 49, 64, 80.
- c = 90 was not computed; c = 100 is not in this report (the certified routine failed at 8192
  bits for c = 100, N = 924; line in `results/exp25/runs_large_c.log`).
- First try of c = 49 at 3264 bits (the rule asks 3230): the routine could not certify the
  eigenvalue. 3584 bits worked.

---

## 8. Surprises

1. **The eigenvalue at N = N* is 2.4 to 3.4 times its large-matrix value (c = 13 … 50), and this
   factor grows with c.** The rule N* is good for the zeros (the ratio error/eps at the first
   zero changes by 0.02% between N = 204 and N = 280 at c = 30) but not for eps itself. Any
   comparison of eps or rho with a published number must name N.
2. **The extra factor exp(kappa s²) is not a 1/c effect.** At fixed x it is nearly a fixed factor.
   It is the main part of what the two-term law leaves over. It moves together with the
   size-dependent part of eps, and it is still there at c = 5 and 8 where eps has converged in N.
3. **The matrix with N = N* sits on a steep and uneven part of every curve.** A few more modes
   change kappa and the rest quickly (c = 30: kappa goes from 5.5e-04 at N = 204 to 8.4e-04 at
   N = 225 while rho falls from 24.0 to 19.0), a few fewer modes make them small or negative
   (kappa = −7.4e-04 at N = 190), and one single mode can matter (N = 203 to 204 at c = 30: eps
   falls by 9.45%, kappa rises from 3.9e-04 to 5.5e-04). The speed of the change is not the same
   at every cut-off (slow at c = 25 and c = 35). So numbers "at N = N*" for different cut-offs are
   not on one smooth curve, and the fall like c^(−0.5) seen there should not be read as a law.
4. **The limit of C_1 is 1.0613, not 1.0511.** The short form 1 + <t²>/gamma² is fine for higher
   zeros (1.0171 against 1.0163 at the third zero) but 1% low at the first zero. The referee found
   the same, at the same time.
5. **Groskin's 18489 is the ratio of a matrix with N = 100.**
6. **Precision of the certificate.** The certified routine needs clearly more bits than the rule of
   the project at c >= 49 (failed at 3264 for c = 49; in the coordinator's runs at 4096 for c = 64,
   at 4096 and 6144 for c = 80, and at 8192 for c = 100: `results/exp25/runs_large_c.log`). The
   zeros themselves were fine at the rule's precision.
7. **The series in N is bumpy** at some cut-offs (c = 9: steps of 0.11, 0.22, 0.35 in rho between
   N = 160, 240, 320, 480; c = 13: two equal steps of 0.37 and 0.36). These two are prime powers,
   but c = 5 is one too and its series is smooth. I did not study why.

---

## 9. Limits

- Not certified. The errors of the zeros are differences of numbers computed at 1024 to 5248 bits;
  in this experiment they were checked for stability at c = 64 and c = 80 only (five zeros each),
  and in experiment 28 for the older cut-offs.
- c = 64 and c = 80 have one matrix size each, and not the same relative size (u = 1.022 and
  1.004). Near N* the rest and kappa change quickly with u, so each of them can only be compared
  with its own family, and the families have three to six cut-offs.
- A power law fitted to three or four points is a description, not a law. The scatter between
  neighbouring cut-offs at the same u is 5 to 20% near N* (see c = 35 against c = 30 and 40).
- The laws in N (P, Q, L) are fits without a theory behind them; the "±" is the spread of the
  three, and the bumpy series show that the true uncertainty is larger.
- kappa is defined with the "prolate guess" of the theory helper; I recomputed that guess with my
  own script for c = 35, 64, 80 (and checked it at c = 30), but I did not check the guess itself.
- I could not use more than 4 GB (and less than 1 GB while the coordinator's large runs were
  going), so no ground state above c = 50 was computed by me except the small matrices at c = 67.
- The published numbers were taken from the task text and the project's notes; I did not read the
  papers.
- Runs that I had planned and did not make, because my jobs had to stay under 1 GB while the
  coordinator's large runs were going: c = 45 (N = 343, 344, 350) and c = 50 (N = 393, 399) for
  the families near N*; larger matrices for the extrapolations at c = 9, 16 and 20; c = 49 at
  N = 382 and 520. They would add points to the tables of sections 2 and 4; I do not expect them
  to change a conclusion.

---

## 10. Files

| file | what it is |
|---|---|
| `experiments/exp31_common.py` | paths, g, f1, N*, loading of ground states from all experiments |
| `experiments/exp31_ground.py` | ground states (with the memory check) and conversion of the coordinator's files |
| `experiments/exp31_prolate.py` | the prolate guess on the ring points and the exact delta_4 |
| `experiments/exp31_factor.py` | Task A numbers for one (c, N); the limit constants |
| `experiments/exp31_zeros.py` | zeros of F and their errors (uses the code of experiment 28), the stability check, first-zero runs |
| `experiments/exp31_analysis.py` | all tables of this report, `summary.json`, the figure |
| `results/exp31/run.log` | printed output of the analysis: every table of this report |
| `results/exp31/summary.json` | the same numbers in machine form |
| `results/exp31/run_ground.log`, `run_zeros.log` | one line per run: precision, time, memory |
| `results/exp31/runs/*.json` | ground states (`gs_`), factor data (`factor_`), zeros (`zeros_`, `weights_`, `far_`, `first_`), checks, constants |
| `results/exp31/fig1_large_cutoffs.png` | the figure |

To make the tables again:
`PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp31_analysis.py > results/exp31/run.log`


---

## 11. How to add c = 100 when `results/exp25/runs/c100_N924.json` appears

Nothing has to be written: the scripts already know c = 100 (N = 924). The prolate guess and the
exact delta_4 for c = 100 are already stored (`results/exp31/runs/modelB_c100.json`, and the entry
"100" of `runs/delta4_exact.json`: delta_4 = 4.14492634034127e-531). Run these five commands from
the project root, one after the other (one process each):

```
cd .
PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp31_ground.py convert 100:924
PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp31_factor.py 100:924
PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp31_zeros.py run 100:924
PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp31_zeros.py check 100:924
PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp31_analysis.py > results/exp31/run.log
```

| step | what it does | what it writes | time | memory |
|---|---|---|---|---|
| `exp31_ground.py convert 100:924` | reads the coordinator's file, divides the vector by its norm, sets the precision for the zeros by the rule | `results/exp31/runs/gs_c100_N924.json`; one line in `run_ground.log` | a few seconds | below 0.2 GB |
| `exp31_factor.py 100:924` | Task A numbers on the ring points | `runs/factor_c100_N924.json` | a few seconds | below 0.2 GB |
| `exp31_zeros.py run 100:924` | all zeros of F, their errors, F at 100,000 zeta zeros | `runs/zeros_c100_N924.json`, `weights_c100_N924.npy`, `far_c100_N924.npz`; one line in `run_zeros.log` | **not measured; I expect 10 to 15 minutes** (c = 64: 174 s, c = 80: 309 s) | **I expect about 0.15 GB** (c = 64: 0.08 GB, c = 80: 0.11 GB) |
| `exp31_zeros.py check 100:924` | five zeros again at 2048 more bits, and with the input rounded | `runs/check_c100_N924.json`; one line in `run_zeros.log` | I expect about 1 minute (c = 64: 11 s, c = 80: 22 s) | small |
| `exp31_analysis.py > results/exp31/run.log` | all tables again, `summary.json`, the figure | `run.log`, `summary.json`, `fig1_large_cutoffs.png` | 2 seconds measured without c = 100 (0.2 GB); a little more with it | 0.2 GB |

What to look at afterwards:

- First line of `run.log` must say "c=100: yes". The last line must be "done".
- The precision is chosen by the script. From delta_4 above and rho of about 35 I expect eps of
  about 1.5e-529 and a working precision of about 6464 bits (this is an expectation, not a
  measurement). The check then runs at 2048 bits more.
- The input vector must carry about 23 digits more than the size of the first error (section
  1.3). The first error should be near 1e-525, so about 550 digits are needed; the coordinator's
  files so far had 700.
- **The check line in `run_zeros.log` must show a relative change near 1e-40 or smaller at the
  higher precision, and "no change" for the input rounded to 670 and 620 digits.** If it does
  not, the c = 100 zeros must not be used.
- N = 924 has u = 1.0032, so c = 100 goes into the family u = 1.004 with c = 30, 35, 40, 80
  (`run.log` parts A1, A2, A3, A5). The other places where c = 100 appears by itself: A4 (kappa),
  A6, B1 to B6, C1, the rough range in C2, C3, G1 and G2, and part D (summary table). The figure
  gets c = 100 in panels (a), (c), (d), (e).
- What the law says in advance for c = 100 (so it is a real test): the ratio (error of the first
  zero)/eps should be near 11642.5 (section 5, corrected law with the limit value of C_1; the
  measured ratio was 0.10% and 0.08% above this kind of number at c = 64 and 80). All errors
  below 4 pi c should be positive. Kn should be near 0.319752 × (1 + 0.4061/100).
- The numbers in this report that will change when c = 100 is added: the powers p and the slope
  test of the family u = 1.004 (sections 2.2 and 2.5, point 2 and 3 of section 0), and the fits
  K_inf of section 3.1 (they then run over c = 13 … 100).
