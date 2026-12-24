# Experiment 28: the sum rule, the constant C_k, truncated matrices, and self-correction of the zeros

Written by the experiment helper on 24 December 2026 (final version).

**How to read this report.** All numbers are numerical results. They were checked for stability
(same digits at twice the working precision), but they are **not certified** and nothing here is a
proof. Where an identity is called "verified to n digits", it means only that: the two sides agreed
to n digits in the cases that were run. Every number below is copied from a file in
`results/exp28/` (mostly `run.log`, `run_steps.log`, `summary.json`, `checks.json`,
`public_compare.json`).

Words used: c = cut-off, L = ln c, N = matrix size (basis V_n with |n| <= N), eps = lowest
eigenvalue, xi = its unit even eigenvector, F = transform of xi with (1/2pi) ∫F² = 1,
z_k = zeros of F, gamma_k = zeros of zeta, delta_k = z_k − gamma_k, x = height / (4 pi c),
N* = 2 c ln c (the size rule of the project). "Digits" of a zero = −log10 |z_k − gamma_k|.

---

## 0. Short answer

1. **Sum rule E1 (eps = sum of F(gamma)² over all zeta zeros).** It holds in every case that was
   run. For test vectors whose transform falls fast it is verified to 22 digits. For the seven
   ground vectors (c = 5, 8, 13, 20, 30, 40, 50) it is verified to 7 digits; the limit is the
   estimate of the part above the 100,000th zero (0.14% to 0.92% of eps), not the identity.
2. **Where eps comes from.** Almost nothing comes from the zeros that the method finds well:
   zeros below 2 pi c give 3.3e-25 of eps at c = 13 and 4.8e-94 at c = 50. For c >= 13, zeros
   below 4 pi c give 3% to 14%, zeros between 4 pi c and 8 pi c give 52% to 65%, zeros above
   8 pi c give 29% to 34%. The curve "share below x" is roughly the same for all c, but it is a
   staircase with a few big steps near x = 1, so it is not a smooth universal curve.
3. **Identity E2 (C_k = I_k + T_k).** I derived it again. In the form written at the zero z_k of F
   it is exact **for every matrix size N**: the test vector that is needed lies inside the truncated
   space. So there is **no truncation residual R_k**. Numerically |R_k| <= 1.3e-11 in all 1032
   zeros below 4 pi c of the seven cut-offs, and also for all truncated sizes (down to N = 0.49 N*).
   The size of R_k is the rounding of ordinary (double) arithmetic in the sum, nothing else.
4. **The growth of C_k is the tail term T_k.** The integral part I_k is 1 + (a small number that
   falls like 1/z²). T_k is, zero by zero, the sum-rule weights of all other zeros seen from
   height z_k. At a fixed x it is nearly the same for c = 13 to 50 (within about 10% for
   x <= 0.7). The fitted value S ≈ 16 of experiment 24 is a middle value: the true "place" of the
   tail is S = 17.0 to 17.75 at low zeros (c >= 13) and falls to 14.3 to 14.9 at x = 0.9. No single
   S fits.
5. **Truncated matrices (ACL's sentence).** The error of a zero is always
   eps_N × C_k / (z_k F_N'(z_k)²), with the eps_N **of the truncated matrix** and no extra term.
   In that sense ACL's sentence is right. But "the error is eps_N times a constant that does not
   depend on N" is true only when N >= N* (then the loss of digits equals log10(eps_N/eps_ref) to
   within 0.14 digit up to x = 0.9). For N < N* the low zeros still follow eps_N, but higher zeros
   lose many more digits because F_N itself changes shape (for example about 7.6 more digits at
   x = 0.4 for c = 30, N = 100). This extra loss, scaled to c = 256 and N = 1500, gives 0.41,
   1.12, 2.07, 3.24 digits at zeros 50, 100, 150, 200; ACL's published table shows 0.39, 1.13,
   2.10, 3.30.
6. **Self-correction.** With only the method's own output one gains about 2 to 3 digits at the
   lowest zeros (which already have 55 to 254 digits) and 0.1 to 0.7 digit near the edge. A
   calibrated curve T(x) gains up to 3.8 digits. The number of digits doubles only if the exact
   C_k is used, and that needs the true zeros. So self-correction works, but it is a small gain.
7. **What is already public.** The sum rule (also for the truncated matrix) and the split of the
   error into an integral part and a sum over the other zeros are public (section 2). My numbers
   agree with the two public tables that I could compare: Osman's constant for the first zero is
   reproduced to 0.11% – 0.18% (not exactly), rStation paper 80's table lies between my values
   for c = 8 and c = 13 … 20.

---

## 1. What was run

Scripts (all in `experiments/`; run from the project root with
`PYTHONPATH=src:experiments ./.venv/bin/python experiments/<script>`):

| script | what it does |
|---|---|
| `exp28_common.py` | shared tools: the ground state, F, F', F'', the closed form of I_k, a scan for the zeros of F |
| `exp28_ground.py` | step 1: ground state (project library `ground_state_fast`) at high precision, stored with all digits |
| `exp28_zeros.py` | step 2: zeros of F, the true zeros, C_k, I_k, and F at the first 100,000 zeta zeros |
| `exp28_checks.py` | step 3: independent checks (sum rule on test vectors, test function in the span, closed form of I_k, doubled precision, zero finder) |
| `exp28_grid.py` | step 4: F(t)² on a fine grid of heights (needed for the self-correction) |
| `exp28_second_order.py` | step 5: what is left after the first-order correction with the exact C_k |
| `exp28_public.py` | step 6: comparison with two public tables |
| `exp28_analysis.py` | all tables of parts A to D, `summary.json`, `run.log`, the figure |

Cut-offs and sizes. "Converged" size means N well above N* = 2 c ln c.

| c | converged N | eps | bits used | bits asked by the rule 3.5·log2(1/eps)+300 |
|---|---|---|---|---|
| 5 | 240 | 9.2810421922e-18 | 1024 | 498 |
| 8 | 240 | 4.2871013071e-33 | 1024 | 676 |
| 13 | 240 | 2.8187863319e-59 | 1024 | 980 |
| 20 | 240 | 1.3424805384e-96 | 1536 | 1414 |
| 30 | 280 | 2.7624191296e-150 | 2304 | 2038 |
| 40 | 400 | 2.8976458174e-204 | 3072 | 2666 |
| 50 | 520 | 2.0838480646e-258 | 3584 | 3295 |

Other sizes (same bits as in the table): c = 13 with N = 40, 60, 90, 100, 120, 480; c = 20 with
N = 63; c = 30 with N = 100, 108, 150, 204; c = 40 with N = 150, 156, 220, 295; c = 50 with
N = 200, 207, 300, 391. For the comparison with Osman: (c, N) = (17, 100) and (19, 120) at 1536
bits, (23, 120) at 2048 bits. For the precision check: c = 13, N = 240 again at 2048 bits and
c = 30, N = 280 again at 4608 bits. In all, 31 ground states. Every run used at least the bits
asked by the rule.

The true zeta zeros: full precision (`flint`) up to 1.6 × 4 pi c, 128-bit zeros up to zero number
6000, the project's double-precision list (`data/zeros_float_100000.npy`) above that, up to zero
number 100,000 (height 74,920.8). Newton's method for the zeros of F ran at the full precision.

Time and memory (from `run_steps.log`): ground states took 0 to 151 seconds; the largest
(c = 50, N = 520, 3584 bits) had a peak of 3.65 GB. The zeros step took 25 to 174 seconds and at
most 0.16 GB, except two runs with the library zero finder that were very slow (c = 40, N = 400:
1069 s; c = 50, N = 200: 1910 s). For c = 50 I therefore wrote my own scan for the zeros of F and
checked it against the library (section 4, check e). `tools/memcheck.py` printed OK before every
run above 1 GB. No job of mine was killed by the guard. I stopped one job of my own (the first try of
c = 50, N = 300 with the slow finder).

Figure: `results/exp28/fig1_sum_rule.png`, four panels: (a) share of eps from zeta zeros below x,
(b) C_k measured against I_k + T_k, (c) loss of digits of truncated matrices that eps_N does not
explain, (d) digits added by the self-correction.

---

## 2. What is already public, and how my numbers compare

The literature helper's note `writeup/lit_update_dec24.md` (sections 2, 3.3, 3.4) lists what is
public. I did not read the sources myself; quotations below are from that note.

**Already public, so parts A and B repeat it:**

- The sum rule E1, also for the truncated matrix: the classical explicit formula; Groskin,
  arXiv:2607.02828 ("every value of the truncated form is an exact sum over the zeros");
  rStation paper 80, eq. (2.1), "Q(c) = (2/L) sum_{gamma>0} F(gamma)²"; Oviedo Briones (Zenodo
  10.5281/zenodo.25493904, 17–21 December 2026); Farinez (Zenodo, 30 November 2026).
- The split of the error of a zero into an integral part and a sum over the other zeros:
  rStation paper 80, eq. (3.1) and (3.2′), "eps_k = (S_k + |lambda I_k|)/F'(gamma_k)²", with the
  remark "S_k is negligible only for u <~ 0.5. Near the edge it is as large as the integral term."
  (their u = gamma/(2 pi d) is 2x in my units).
- A table of the ratio (error of the first zero)/(lowest eigenvalue): M. Osman, GitHub report of
  14 August 2026.

**Names.** To match paper 80 with this report (up to the normalisation of F and of the eigenvalue,
which I could not check):

| this report | rStation paper 80 |
|---|---|
| eps | L·mu_1 |
| T_k (sum over the other zeros) | S_k · gamma_k / (L mu_1) |
| I_k (integral part, close to 1) | \|lambda I_k\| · gamma_k / (L mu_1) |
| C_k = I_k + T_k | their "actual / (3.2)" |
| R_k | their R_k in eq. (3.1) (see the remark below) |

Careful: `run.log` has a column called "S_k". That is the place of the tail, S = (z/c)·sqrt(1 + 1/T_k)
(section 6.3). It is **not** the S_k of paper 80.

Remark on R_k. Paper 80 writes its relation at the true zero gamma_k and keeps a remainder R_k.
I write the relation at the zero z_k of F. There the remainder is exactly zero (section 3).

**Comparison 1: Osman's table** (C = |error of gamma_1| / lambda_min, even state). In my letters
this is delta_1/eps = C_1/(z_1 F'(z_1)²). It is not my C_1 (which is 1.0699 at c = 13).

| c | N | eps (mine) | delta_1 (mine) | ratio (mine) | Osman | mine/Osman − 1 |
|---|---|---|---|---|---|---|
| 13 | 100 | 3.720900e-59 | 2.601792e-55 | 6992.3738 | 7005.193 | −1.83e-03 |
| 17 | 100 | 2.846235e-80 | 2.288849e-76 | 8041.6749 | 8052.033 | −1.29e-03 |
| 19 | 120 | 5.774888e-91 | 4.869127e-87 | 8431.5531 | 8441.326 | −1.16e-03 |
| 23 | 120 | 7.835923e-111 | 7.121233e-107 | 9087.9310 | 9097.646 | −1.07e-03 |

So the conventions agree in the main (same quantity, no factor 2 or L between us), but
**7005.193 is not reproduced exactly**: my values are lower by 0.18%, 0.13%, 0.12%, 0.11%. I do
not know the reason. It is not the matrix size in my computation: at c = 13 my ratio is 6992.21
(N = 90), 6992.37 (N = 100), 6992.83 (N = 120), 6996.00 (N = 240), 6998.26 (N = 480); only below
N* it is larger (7012.43 at N = 60, 7595.97 at N = 40). The literature note says that Osman cuts
off the archimedean term at a height T; that could be the cause, but I did not test it.
For the other cut-offs my ratio is 2628.90 (c = 5), 4807.46 (c = 8), 8602.48 (c = 20), 9765.95
(c = 30), 10403.10 (c = 40), 10803.60 (c = 50).

**Comparison 2: rStation paper 80, table "actual / (3.2)"**, which is my C_k. Paper 80 is for real
odd Dirichlet characters with an effective cut-off d; mine is for zeta with cut-off c. C_k is
taken at the same x by straight-line interpolation between neighbouring zeros.

| u | x | paper 80 | c=5 | c=8 | c=13 | c=20 | c=30 | c=40 | c=50 |
|---|---|---|---|---|---|---|---|---|---|
| 0.40 | 0.200 | 1.04 | – | 1.0591 | 1.0312 | 1.0268 | 1.0227 | 1.0226 | 1.0216 |
| 1.00 | 0.500 | 1.18 | 1.2044 | 1.2022 | 1.1579 | 1.1717 | 1.1577 | 1.1632 | 1.1580 |
| 1.40 | 0.700 | 1.47 | 1.5643 | 1.5552 | 1.4125 | 1.4519 | 1.4126 | 1.4300 | 1.4113 |
| 1.58 | 0.790 | 1.77 | 1.9616 | 1.9547 | 1.6691 | 1.7281 | 1.6602 | 1.6912 | 1.6536 |
| 1.65 | 0.825 | 2.00 | 2.2370 | 2.2410 | 1.8355 | 1.9010 | 1.8137 | 1.8534 | 1.8013 |

Paper 80's values lie between my columns c = 8 and c = 13 … 20. That is what one expects if their
effective cut-offs d are small, but I do not know their d, so this is agreement in size and
shape, not a digit-by-digit check. Paper 80 takes the integral part as 1 "to within 0.5%"; my I_k
at these places is 1.0105 (c = 13, x = 0.2) and below 1.005 everywhere else for c >= 13
(for example 1.001637 at c = 13, x = 0.5; 1.000105 at c = 50, x = 0.5).

**Where the numbers of this report go beyond what the literature note found.** The note found no
source for the following (this is a statement about that search, not a claim that they are new):

- the share of eps carried by each range of heights as a curve, its quantiles, and the far-tail
  law (section 5);
- the split written at the zero z_k of F, where it has no remainder for any N, and the closed
  form of I_k (section 3);
- the description of C_k by the tail of the sum rule and by one number, the place of the tail
  (section 6);
- part C: truncated matrices, the three-part split of the loss of digits, and the scaling to
  ACL's c = 256 (section 7);
- part D: self-correction, with tables of digits before and after (section 8).

---

## 3. The derivation of E2, as I checked it

Notation: t_j = 2 pi j / L (the "ring points"), S(z) = sum over |j| <= N of xi_j/(z − t_j),
F(z) = 2 L^(-1/2) sin(zL/2) S(z), xi of unit norm, z_k a zero of S (so of F).

1. xi is an eigenvector: (matrix) xi = eps xi. So for every vector eta of the truncated space,
   (form of xi and eta) = eps (xi · eta).
2. The sum rule for two vectors: (form of xi and eta) = sum over all zeta zeros gamma (both
   signs) of F(gamma) F_eta(gamma), where F_eta is the transform of eta.
3. Take eta with entries eta_j = xi_j/(t_j² − z_k²). By partial fractions, and because
   S(z_k) = S(−z_k) = 0, the transform of eta is **exactly** F(t)/(t² − z_k²).
   **This vector lies inside the truncated space for every N.** So steps 1 and 2 apply to it
   without any truncation residual. (Check b in section 4: the two functions agree to 260 digits.)
4. Put eta into steps 1 and 2:
   sum over gamma of F(gamma)²/(gamma² − z_k²) = eps · sum over j of xi_j²/(t_j² − z_k²).
5. Multiply by −z_k²/eps and move the two terms gamma = ±gamma_k to the left:

       C_k(exact) := 2 z_k² F(gamma_k)² / ( eps (z_k² − gamma_k²) )  =  I_k + T_k
       I_k = sum over j of xi_j² z_k² / (z_k² − t_j²)
           = −z_k² (1/2pi) ∫ F(t)² / (t² − z_k²) dt        (the same number; check c)
       T_k = (z_k²/eps) · sum over gamma other than ±gamma_k of F(gamma)² / (gamma² − z_k²)

   The integral needs no principal value, because F² has a double zero at ±z_k.
6. To first order in delta_k = z_k − gamma_k one has F(gamma_k) = −F'(z_k) delta_k, and the left
   side becomes the measured constant of the brief,
   C_k(measured) = delta_k z_k F'(z_k)²/eps. The next term is
   C_k(exact)/C_k(measured) = 1 − delta_k (F''(z_k)/F'(z_k) − 1/(2 z_k)).

Signs and factors as checked: with these definitions I_k > 1, T_k > 0 for the zeros well below the
edge, delta_k > 0 (F's zero lies above the true zero), and the factor 2 in C_k(exact) comes from the
pair ±gamma_k. The brief's formula E2 is right as written; the only change is that R_k = 0.

Two by-products of the same lines:

- The weight of a well-found zero in the sum rule is w_k = 2F(gamma_k)²/eps ≈ 2 C_k delta_k/z_k.
  This is why the found zeros give almost nothing to eps.
- I_k ≈ 1 + <t²>/z_k², where <t²> = sum of xi_j² t_j² (10.86 at c = 13, 10.37 at c = 50). Example
  c = 13: I_1 = 1.0660664 against 1.054336; I_11 = 1.0039126 against 1.003869.

---

## 4. Checks of precision and of the programs (`checks.json`, `run_steps.log`)

| check | result |
|---|---|
| (a) sum rule on test vectors, c = 13 and 20, two vectors with coefficient sum 0 | relative difference 1.65e-23, 8.99e-24 (c = 13), −1.27e-22, −2.59e-23 (c = 20). Without the tail estimate: −9.4e-19 to −1.8e-19 |
| (a) sum rule on the constant vector V_0 (transform falls only like 1/t) | 2.64e-09 (c = 13), −2.84e-08 (c = 20). Without the tail estimate: −8.11e-04, −1.08e-03 |
| (b) transform of eta against F(t)/(t² − z_k²), c = 13, zeros 1, 10, 30, 50 | worst relative difference 2.0e-260 |
| (c) closed form of I_k against direct integration, zeros 1, 10, 30 | differences 0.0, 2.2e-16, 0.0; (1/2pi) ∫F² = 1.000000000000000 |
| (d) doubled precision: c = 13, N = 240, 1024 against 2048 bits, 60 zeros | delta, C_meas, C_exact, I, F', F'': worst relative difference 0.0 in the 40 stored digits; eps the same; the weights of all 100,000 zeros the same |
| (d) doubled precision: c = 30, N = 280, 2304 against 4608 bits, 187 zeros | the same: all differences 0.0 |
| (e) my scan for the zeros of F against the library | the scan finds exactly N zeros (240, 150, 200); worst relative difference 9.5e-269 (c = 13, N = 240, 71 zeros), 0.0 (c = 40, N = 150, 139 zeros; c = 50, N = 200, 186 zeros) |
| double-precision zeta zeros in place of exact ones (stored in every `zeros_*.json`) | above 1.6 × 4 pi c a single weight changes by at most 2.2e-08 (relative; the median is at most 4.5e-13); the weighted sum above the edge changes by at most 1.8e-14. Below the edge double zeros are useless (relative changes up to 4.9e+15 between x = 0.8 and 1), so full-precision zeros are used up to 1.6 × 4 pi c |

All of these passed. The brief asked that numbers keep their first 6 digits at double the
precision: they keep all 40 stored digits.

---

## 5. Part A: the sum rule and where eps comes from

### 5.1 The sum rule for the ground vectors

Direct sum over the first 100,000 zeros, plus an estimate of the rest. The estimate uses the
smooth density of zeros (1/2pi) ln(t/2pi), the exact F² above the ring points, and one prime term
kappa = Lambda(c)/sqrt(c), which is not zero when c is a prime power (0.7198, 0.2451, 0.7114 for
c = 5, 8, 13).

| c | N | direct sum / eps | tail estimate | total − 1 | mean of (total − 1) over 5001 cut places (spread of one cut) |
|---|---|---|---|---|---|
| 5 | 240 | 0.998634077881 | 1.365915e-03 | −7.36e-09 | +7.95e-11 (1.5e-08) |
| 8 | 240 | 0.997450428680 | 2.549609e-03 | +3.74e-08 | −5.09e-11 (3.9e-08) |
| 13 | 240 | 0.996348332851 | 3.651679e-03 | +1.19e-08 | +2.62e-10 (4.5e-08) |
| 20 | 240 | 0.995224719129 | 4.775157e-03 | −1.24e-07 | +9.57e-11 (1.3e-07) |
| 30 | 280 | 0.992970549522 | 7.029562e-03 | +1.12e-07 | −6.01e-10 (3.0e-07) |
| 40 | 400 | 0.991580758433 | 8.419310e-03 | +6.86e-08 | +1.61e-10 (2.7e-07) |
| 50 | 520 | 0.990843773864 | 9.156051e-03 | −1.75e-07 | −6.88e-11 (1.2e-07) |

Reading: E1 is verified to 7 digits for every cut-off. The mean over many cut places is below
1e-9, but the cut places are not independent, so I claim 7 digits only. Without the prime term the
misfit is −8.85e-05 (c = 5), −5.87e-05 (c = 8), −2.34e-04 (c = 13): the prime term is needed.
A test of the tail formula on blocks of zeros that were also summed directly gave relative errors
of 2.3e-06 to 1.1e-04, with one worse case (−1.2e-03 at c = 40, block from zero 10,001).
The sum rule was also run for every truncated size: total − 1 is between −1.7e-07 and +1.1e-07.

### 5.2 Share of eps by height

| c | below 2 pi c | below 4 pi c | 4 pi c to 8 pi c | above 8 pi c |
|---|---|---|---|---|
| 5 | 5.481e-09 | 0.28662 | 0.40297 | 0.31041 |
| 8 | 1.555e-14 | 0.19081 | 0.51263 | 0.29657 |
| 13 | 3.315e-25 | 0.11279 | 0.55402 | 0.33319 |
| 20 | 7.042e-38 | 0.12949 | 0.57978 | 0.29073 |
| 30 | 1.232e-56 | 0.14338 | 0.52439 | 0.33223 |
| 40 | 2.686e-75 | 0.09977 | 0.56320 | 0.33702 |
| 50 | 4.794e-94 | 0.02837 | 0.64995 | 0.32168 |

The share below 4 pi c comes almost only from the last few zeros under the edge: below x = 0.9 it
is 4.6e-04 (c = 13), 5e-05 (c = 20) and less than 1e-06 for c >= 30.

The curve (share of eps from zeros below x · 4 pi c):

| x | c=5 | c=8 | c=13 | c=20 | c=30 | c=40 | c=50 |
|---|---|---|---|---|---|---|---|
| 0.90 | 0.03465 | 0.00920 | 0.00046 | 0.00005 | 0.00000 | 0.00000 | 0.00000 |
| 0.95 | 0.16939 | 0.08872 | 0.01460 | 0.00437 | 0.00211 | 0.00017 | 0.00004 |
| 1.00 | 0.28662 | 0.19081 | 0.11279 | 0.12949 | 0.14338 | 0.09977 | 0.02837 |
| 1.05 | 0.33129 | 0.40192 | 0.22800 | 0.25000 | 0.21302 | 0.22703 | 0.23232 |
| 1.10 | 0.35605 | 0.41755 | 0.26466 | 0.32483 | 0.26853 | 0.31937 | 0.28358 |
| 1.20 | 0.37546 | 0.50255 | 0.34850 | 0.42221 | 0.37669 | 0.39678 | 0.36341 |
| 1.50 | 0.59310 | 0.62068 | 0.52498 | 0.57876 | 0.52659 | 0.54913 | 0.54128 |
| 2.00 | 0.68959 | 0.70343 | 0.66681 | 0.70927 | 0.66777 | 0.66298 | 0.67832 |
| 3.00 | 0.78697 | 0.81200 | 0.79308 | 0.79501 | 0.78595 | 0.78761 | 0.78397 |
| 5.00 | 0.87886 | 0.88463 | 0.85899 | 0.88618 | 0.87427 | 0.87394 | 0.87584 |
| 10.00 | 0.93881 | 0.93096 | 0.95128 | 0.94215 | 0.93560 | 0.93716 | 0.93695 |
| 20.00 | 0.95596 | 0.94519 | 0.95607 | 0.97228 | 0.97537 | 0.96819 | 0.96470 |
| 50.00 | 0.97726 | 0.97227 | 0.97457 | 0.97913 | 0.98129 | 0.98514 | 0.98819 |

Heights (in units of 4 pi c) below which a given part of eps is found:

| c | 1% | 10% | 25% | 50% | 75% | 90% |
|---|---|---|---|---|---|---|
| 5 | 0.843 | 0.945 | 0.968 | 1.349 | 2.565 | 5.950 |
| 8 | 0.920 | 0.954 | 1.032 | 1.182 | 2.308 | 5.875 |
| 13 | 0.924 | 0.987 | 1.092 | 1.420 | 2.543 | 6.376 |
| 20 | 0.959 | 0.993 | 1.057 | 1.313 | 2.413 | 5.377 |
| 30 | 0.976 | 0.998 | 1.072 | 1.433 | 2.555 | 6.794 |
| 40 | 0.981 | 1.004 | 1.051 | 1.395 | 2.561 | 6.467 |
| 50 | 0.987 | 1.004 | 1.073 | 1.402 | 2.536 | 6.231 |

**Is the curve the same for all c?** In its main form yes: half of eps is found below
x = 1.31 to 1.43 (c >= 13), three quarters below x = 2.41 to 2.56, and the start of the curve
moves towards x = 1 as c grows (the 1% point goes from 0.924 at c = 13 to 0.987 at c = 50).
But it is a staircase: single zeros near the edge carry several percent each, so the value at a
fixed x jumps from c to c (at x = 1.0 it is between 0.028 and 0.143 for c >= 13; at x = 2 between
0.663 and 0.709; at x = 10 between 0.931 and 0.951).

**F stays partly dark above the edge.** If every zero carried the weight that the smooth density
predicts, each range of heights would give "density integral". The true share is much smaller up
to about x = 1.5:

| range of x | c = 30: true share / density integral | c = 50 |
|---|---|---|
| 1.00 to 1.10 | 0.2049 | 0.1331 |
| 1.10 to 1.25 | 0.1530 | 0.1765 |
| 1.25 to 1.50 | 0.3690 | 0.4544 |
| 1.50 to 2.00 | 0.9761 | 0.9840 |
| 2.00 to 3.00 | 1.0317 | 0.9927 |
| 3.00 to 5.00 | 1.0205 | 1.0054 |
| 5.00 to 8.00 | 1.0042 | 0.9948 |

So between 4 pi c and about 1.5 × 4 pi c the zeros of F still sit near zeta zeros and F is small
there; above 1.5 × 4 pi c the zeta zeros see F like random points. (c = 13 is more noisy: the
ratios are 0.19, 0.56, 0.49, 0.71, 0.64, 0.94, 1.14 for the same ranges.)

### 5.3 The far tail

Above the ring points F² = (4/L) sin²(tL/2) [t S(t)]²/t², and t S(t) tends to the sum of the xi_j.
This gives the law

    share of eps above height T  ≈  Jc · (ln(T/2pi) + 1 + kappa) / T,     Jc = 2 (sum of xi_j)² / (pi L eps).

So the far tail falls like (ln T)/T.

| c | (sum xi_j)²/eps | Jc | Jc/(4 pi c) | law / true tail at the 100,000th zero | last zero of F / (4 pi c) | the same / c |
|---|---|---|---|---|---|---|
| 5 | 23.2959 | 9.215 | 0.14666 | 1.00004 | 15.08 | 3.016 |
| 8 | 58.6948 | 17.969 | 0.17874 | 1.00010 | 9.27 | 1.159 |
| 13 | 99.3904 | 24.669 | 0.15101 | 1.00065 | 13.48 | 1.037 |
| 20 | 162.6807 | 34.571 | 0.13755 | 1.00365 | 20.78 | 1.039 |
| 30 | 275.9814 | 51.657 | 0.13702 | 1.01872 | 31.24 | 1.041 |
| 40 | 373.2992 | 64.423 | 0.12817 | 1.06077 | 41.86 | 1.047 |
| 50 | 468.2391 | 76.199 | 0.12127 | 1.15371 | 52.44 | 1.049 |

The law is the limit of large T. It holds only well above the **last zero of F**, which lies very
high: at about 1.04 · c × 4 pi c for c >= 13. For c = 50 that is x = 52.44, while the 100,000th
zeta zero is at x = 119; there the law is still 15% too large. For the tables above I therefore did
not use the law but the exact [t S(t)]² on a stored grid.

### 5.4 The "place" of the tail

Gamma2 = (sum over zeros of w/gamma²)^(−1/2), with w the shares of the sum rule; S = Gamma2/c.

| c | Gamma2/(4 pi c) | S = Gamma2/c | where the sum of w/gamma² comes from: below 4 pi c / 4 pi c to 8 pi c / above |
|---|---|---|---|
| 5 | 1.3062 | 16.414 | 55.0% / 40.7% / 4.3% |
| 8 | 1.2787 | 16.068 | 34.8% / 60.9% / 4.3% |
| 13 | 1.4127 | 17.752 | 24.1% / 70.0% / 5.9% |
| 20 | 1.3537 | 17.012 | 24.5% / 71.1% / 4.4% |
| 30 | 1.4061 | 17.670 | 28.8% / 65.6% / 5.7% |
| 40 | 1.3854 | 17.409 | 19.5% / 74.8% / 5.7% |
| 50 | 1.4026 | 17.625 | 5.7% / 88.9% / 5.3% |

---

## 6. Part B: the constant C_k

### 6.1 The identity C_k = I_k + T_k

R_k := C_k(exact) − I_k − T_k, for every zero below 4 pi c:

| c | N | zeros below 4 pi c | largest \|R_k\| | <t²> |
|---|---|---|---|---|
| 5 | 240 | 14 | 2.4e-14 | 12.1565 |
| 8 | 240 | 29 | 7.5e-14 | 11.3209 |
| 13 | 240 | 60 | 9.7e-14 | 10.8558 |
| 20 | 240 | 109 | 1.4e-12 | 10.6172 |
| 30 | 280 | 187 | 3.0e-12 | 10.4759 |
| 40 | 400 | 272 | 3.2e-12 | 10.4071 |
| 50 | 520 | 361 | 1.3e-11 | 10.3664 |

**Verified to 11 digits or better, for 1032 zeros.** The sum T_k is added up in ordinary double
arithmetic over 100,000 zeros plus a tail estimate; R_k is of the size of that rounding. There is
no sign of any other term.

Examples, c = 13 (N = 240):

| k | gamma_k | x | log10 delta_k | C_k (measured) | C_k (exact) | I_k | T_k | R_k |
|---|---|---|---|---|---|---|---|---|
| 1 | 14.135 | 0.087 | −54.705 | 1.0698395240 | 1.0698395240 | 1.0660664052 | 0.0037731188 | −5.2e-16 |
| 16 | 67.080 | 0.411 | −28.267 | 1.0997475088 | 1.0997475088 | 1.0024293858 | 0.0973181230 | −9.4e-15 |
| 36 | 114.320 | 0.700 | −9.805 | 1.4120158883 | 1.4120158884 | 1.0008326246 | 0.4111832638 | −2.7e-14 |
| 46 | 134.757 | 0.825 | −4.221 | 1.8347448731 | 1.8346476482 | 1.0005988320 | 0.8340488162 | −3.7e-14 |
| 51 | 146.001 | 0.894 | −2.124 | 2.5333768020 | 2.5583979857 | 1.0005099625 | 1.5578880232 | −4.0e-14 |
| 56 | 156.113 | 0.956 | −0.937 | 4.7595516838 | 5.2984581911 | 1.0004453412 | 4.2980128499 | −1.8e-15 |

Examples, c = 30 (N = 280):

| k | gamma_k | x | log10 delta_k | C_k (measured) | C_k (exact) | I_k | T_k | R_k |
|---|---|---|---|---|---|---|---|---|
| 1 | 14.135 | 0.037 | −145.569 | 1.0639786909 | 1.0639786909 | 1.0632669065 | 0.0007117843 | −4.0e-15 |
| 61 | 165.537 | 0.439 | −64.452 | 1.1152181875 | 1.1152181875 | 1.0003827186 | 0.1148354689 | −5.5e-13 |
| 106 | 247.137 | 0.656 | −30.193 | 1.3328434953 | 1.3328434953 | 1.0001716056 | 0.3326718897 | −1.2e-12 |
| 151 | 321.160 | 0.852 | −8.136 | 1.9734322219 | 1.9734322559 | 1.0001015960 | 0.9733306600 | −2.1e-12 |
| 166 | 344.662 | 0.914 | −4.281 | 2.6777301338 | 2.6778907672 | 1.0000882098 | 1.6778025574 | −2.4e-12 |

The measured (first-order) constant and the exact one are the same to 10 digits as long as delta_k
is small, and separate near the edge (x > 0.9), where delta_k is no longer small. In the last two
or three zeros under the edge delta_k is of order 1 and the pairing "zero of F ↔ zeta zero" loses
its meaning (for example c = 13, k = 58: measured 6.14, exact 2.41). The identity itself still
holds there.

### 6.2 Does T_k explain the growth of C_k?

Yes, completely: C_k − I_k = T_k, and I_k − 1 is small and falls with height. T_k at a fixed x
(interpolated between zeros):

| x | c=13 | c=20 | c=30 | c=40 | c=50 | form with S = 16: x²/(X² − x²), X = 16/(4 pi) |
|---|---|---|---|---|---|---|
| 0.10 | 0.00525 | 0.00551 | 0.00510 | 0.00525 | 0.00513 | 0.00621 |
| 0.30 | 0.04850 | 0.05291 | 0.04894 | 0.05049 | 0.04914 | 0.05878 |
| 0.50 | 0.15629 | 0.17099 | 0.15744 | 0.16301 | 0.15785 | 0.18233 |
| 0.70 | 0.41162 | 0.45151 | 0.41246 | 0.42994 | 0.41129 | 0.43319 |
| 0.80 | 0.70997 | 0.77145 | 0.69920 | 0.73246 | 0.69139 | 0.65230 |
| 0.90 | 1.68708 | 1.64663 | 1.44427 | 1.51261 | 1.38095 | 0.99860 |

T is nearly a function of x alone: for x <= 0.7 the five cut-offs agree within about 10% (c = 20
is the highest; c = 13, 30, 50 agree within 3%). For c = 5 and 8 it is larger (0.19153 and 0.19770
at x = 0.5). Near the edge the cut-offs differ more (1.38 to 1.69 at x = 0.9), because T then
depends on the few heavy zeros just above the edge.

### 6.3 The fitted S ≈ 16, and a closed description of C_k

Closed description, from section 3:

    C_k = I_k + T_k,
    I_k = sum_j xi_j² z_k²/(z_k² − t_j²)  ≈  1 + <t²>/z_k²,
    T_k = z_k² · sum over the other positive zeros of  w(gamma) / (gamma² − z_k²),

where w(gamma) = 2F(gamma)²/eps are the shares of the sum rule of part A (they add up to 1). So
C_k is the tail curve of part A, looked at from the height z_k. Three consequences:

- If all the weight sat at one height Gamma, T_k would be exactly z²/(Gamma² − z²), which is the
  fitted form s²/(S² − s²) with s = z/c and S = Gamma/c. This is where the form of experiment 24
  comes from.
- For low zeros T_k ≈ (z_k/Gamma2)², with Gamma2 of section 5.4: S = 17.0 to 17.75 for c >= 13
  (16.07 and 16.41 for c = 8 and 5).
- The weight is spread out, so the S that one reads from each T_k falls with height:

| x | c=13 | c=20 | c=30 | c=40 | c=50 |
|---|---|---|---|---|---|
| 0.10 | 17.727 | 16.991 | 17.646 | 17.386 | 17.603 |
| 0.30 | 17.532 | 16.819 | 17.455 | 17.196 | 17.419 |
| 0.50 | 17.098 | 16.446 | 17.037 | 16.783 | 17.017 |
| 0.70 | 16.290 | 15.773 | 16.278 | 16.042 | 16.295 |
| 0.80 | 15.604 | 15.235 | 15.672 | 15.461 | 15.724 |
| 0.90 | 14.279 | 14.345 | 14.714 | 14.578 | 14.851 |

So S ≈ 16 is a middle value of a quantity that runs from about 17.7 down to about 14.3. With
S = 16 the form is 13% to 22% too large in T at low zeros (0.00621 against 0.0051 – 0.0055 at
x = 0.1), about right near x = 0.7, and too small at x = 0.9 (0.99860 against 1.38 – 1.69).
**No single S fits all zeros.**

---

## 7. Part C: truncated matrices

### 7.1 The identity holds for every N

For every size, including the small ones, R_k is at the rounding level (zeros below the ring top
and below 4 pi c): c = 13: 7.8e-15 to 1.2e-13 (N = 40 … 480); c = 30: 4.0e-13 to 3.0e-12
(N = 100 … 280); c = 40: 5.6e-13 to 3.2e-12; c = 50: 2.5e-12 to 1.3e-11. So the answer to "is there
a residual R_k for a truncated matrix" is **no** – as the derivation says.

### 7.2 What changes with N

| c | N | N/N* | eps_N | log10(eps_N/eps_ref) | share of eps below 4 pi c | S = Gamma2/c |
|---|---|---|---|---|---|---|
| 13 | 40 | 0.60 | 9.4628098482e-54 | 5.571 | 0.6001 | 11.01 |
| 13 | 60 | 0.90 | 1.0135629071e-58 | 0.601 | 0.2716 | 16.47 |
| 13 | 90 | 1.35 | 4.1905358555e-59 | 0.217 | 0.1404 | 17.18 |
| 13 | 120 | 1.80 | 3.4839881993e-59 | 0.137 | 0.1222 | 17.67 |
| 13 | 240 | 3.60 | 2.8187863319e-59 | 0.045 | 0.1128 | 17.75 |
| 13 | 480 (ref) | 7.20 | 2.5429378852e-59 | 0.000 | 0.1087 | 17.85 |
| 30 | 100 | 0.49 | 2.4687232615e-126 | 23.951 | 0.6479 | 9.14 |
| 30 | 150 | 0.74 | 1.5829680508e-144 | 5.758 | 0.4794 | 13.04 |
| 30 | 204 | 1.00 | 4.5374511221e-150 | 0.216 | 0.1252 | 17.61 |
| 30 | 280 (ref) | 1.37 | 2.7624191296e-150 | 0.000 | 0.1434 | 17.67 |
| 40 | 150 | 0.51 | 2.6168345387e-174 | 29.956 | 0.6422 | 9.43 |
| 40 | 220 | 0.75 | 3.7797663631e-197 | 7.115 | 0.4563 | 13.42 |
| 40 | 295 | 1.00 | 5.0573980254e-204 | 0.242 | 0.1260 | 17.53 |
| 40 | 400 (ref) | 1.36 | 2.8976458174e-204 | 0.000 | 0.0998 | 17.41 |
| 50 | 200 | 0.51 | 5.6979465487e-221 | 37.437 | 0.6496 | 9.43 |
| 50 | 300 | 0.77 | 8.4469254056e-251 | 7.608 | 0.4414 | 13.73 |
| 50 | 391 | 1.00 | 4.0230337153e-258 | 0.286 | 0.1136 | 17.38 |
| 50 | 520 (ref) | 1.33 | 2.0838480646e-258 | 0.000 | 0.0284 | 17.63 |

When the matrix is too small, the ring points end below 4 pi c, F_N is no longer small between
the ring top and 4 pi c, and the zeta zeros there carry a large part of eps_N (44% to 65% below
4 pi c for N between 0.49 and 0.77 N*, instead of 3% to 14%). The tail moves down (S from about
17.5 to 9 – 14), so T_k and C_k grow.

### 7.3 Digits lost, split into three parts

Digits lost against the reference size = log10(delta_N/delta_ref). By definition this is the sum of
[eps] = log10(eps_N/eps_ref), [C] = log10(C_N/C_ref) and
[shape] = −log10( z F_N'(z)² / (z F_ref'(z)²) ), each taken at its own zero.
Rows are "total = eps + C + shape".

c = 13 (reference N = 480):

| zero (x) | N = 40 | N = 60 | N = 90 | N = 240 |
|---|---|---|---|---|
| 1 (0.087) | 5.606 = 5.571+0.002+0.033 | 0.601 = 0.601+0.000+0.001 | 0.217 = 0.217+0.000−0.001 | 0.045 = 0.045+0.000−0.000 |
| 10 (0.305) | 6.112 = 5.571+0.039+0.502 | 0.613 = 0.601+0.004+0.008 | 0.212 = 0.217+0.002−0.007 | 0.043 = 0.045+0.000−0.002 |
| 22 (0.508) | 7.831 = 5.571+0.168+2.092 | 0.641 = 0.601+0.013+0.027 | 0.200 = 0.217+0.006−0.022 | 0.039 = 0.045+0.001−0.006 |
| 36 (0.700) | above the ring top | 0.703 = 0.601+0.039+0.063 | 0.177 = 0.217+0.014−0.054 | 0.033 = 0.045+0.002−0.014 |
| 44 (0.802) | above the ring top | 0.785 = 0.601+0.083+0.101 | 0.153 = 0.217+0.023−0.087 | 0.027 = 0.045+0.003−0.021 |
| 52 (0.902) | above the ring top | above the ring top | 0.101 = 0.217+0.049−0.165 | 0.017 = 0.045+0.006−0.034 |

c = 30 (reference N = 280):

| zero (x) | N = 100 (0.49 N*) | N = 150 (0.74 N*) | N = 204 (1.00 N*) |
|---|---|---|---|
| 2 (0.056) | 24.043 = 23.951+0.002+0.090 | 5.771 = 5.758+0.001+0.012 | 0.216 = 0.216+0.000+0.000 |
| 19 (0.201) | 25.276 = 23.951+0.027+1.298 | 5.936 = 5.758+0.008+0.170 | 0.218 = 0.216+0.000+0.003 |
| 54 (0.400) | 31.590 = 23.951+0.165+7.473 | 6.586 = 5.758+0.038+0.790 | 0.226 = 0.216+0.000+0.011 |
| 116 (0.699) | above the ring top | 11.596 = 5.758+0.323+5.515 | 0.254 = 0.216+0.001+0.037 |
| 163 (0.902) | above the ring top | above the ring top | 0.275 = 0.216+0.002+0.057 |

c = 50 (reference N = 520):

| zero (x) | N = 200 (0.51 N*) | N = 300 (0.77 N*) | N = 391 (1.00 N*) |
|---|---|---|---|
| 4 (0.048) | 37.541 = 37.437+0.001+0.103 | 7.620 = 7.608+0.000+0.012 | 0.286 = 0.286+0.000+0.000 |
| 41 (0.198) | 39.338 = 37.437+0.024+1.878 | 7.823 = 7.608+0.006+0.210 | 0.290 = 0.286+0.000+0.004 |
| 109 (0.400) | 48.316 = 37.437+0.141+10.738 | 8.630 = 7.608+0.029+0.993 | 0.302 = 0.286+0.001+0.016 |
| 229 (0.700) | above the ring top | 14.003 = 7.608+0.223+6.172 | 0.350 = 0.286+0.006+0.058 |
| 316 (0.898) | above the ring top | above the ring top | 0.425 = 0.286+0.023+0.116 |

(c = 40 behaves the same way; see `run.log`.)

C_k itself for each size, c = 13: zero 1: 1.075303 (N = 40), 1.070439 (60), 1.070103 (90),
1.069879 (120), 1.069840 (240), 1.069794 (480); zero 22 (x = 0.508): 1.712098, 1.198042,
1.176538, 1.165818, 1.163693, 1.161683.

### 7.4 ACL's sentence, in numbers

ACL say that the accuracy "is governed by the eigenvalue of the truncated form, not by its distance
to the limit". Two readings, and what the numbers say:

- **Reading 1: the error formula contains eps_N of the truncated matrix and no extra term for the
  distance to the limit.** Right. delta_k = eps_N C_k / (z_k F_N'(z_k)²) to first order for every
  N, with C_k = I_k + T_k and R_k = 0 (section 7.1).
- **Reading 2: the error is eps_N times a factor that does not depend on N**, so the loss of
  digits is exactly log10(eps_N/eps_ref). Right only for N >= N*: there the loss differs from
  log10(eps_N/eps_ref) by at most 0.14 digit up to x = 0.9 (largest: +0.139 at c = 50, N = 391,
  x = 0.898; −0.116 at c = 13, N = 90, x = 0.902). For N < N* it is right only for the lowest
  zeros. Higher zeros lose much more, mostly through the shape of F_N (the [shape] part) and a
  little through C_k. At x = 0.4 the [shape] part alone is 7.473 digits for c = 30, N = 100 and
  10.738 digits for c = 50, N = 200; at x = 0.7 it is 5.515 and 6.172 digits for N ≈ 0.75 N*.

### 7.5 Scaling to ACL's case (c = 256, N = 1500 = 0.528 N*)

ACL's matrix is small against N*. I ran four cut-offs at the same N/N* and fitted the loss beyond
eps (the [C] + [shape] parts), divided by c:

| c | N | N/N* | extra loss / c | worst misfit of the fit |
|---|---|---|---|---|
| 20 | 63 | 0.526 | 0.7246 x² + 1.803 x⁴ | 0.002 digit |
| 30 | 108 | 0.529 | 0.7508 x² + 1.803 x⁴ | 0.002 digit |
| 40 | 156 | 0.529 | 0.7702 x² + 1.829 x⁴ | 0.003 digit |
| 50 | 207 | 0.529 | 0.7769 x² + 1.837 x⁴ | 0.005 digit |

The extra loss is proportional to c at a fixed x. Carried to c = 256 (the published digits of ACL
and the comparison law are copied from FINDINGS.md, F24.5):

| zero | gamma | x | drift seen in ACL's table (digits) | from the c = 50 coefficients | coefficients extrapolated in 1/c (0.8057, 1.850) |
|---|---|---|---|---|---|
| 10 | 49.77 | 0.0155 | 0.02 | 0.04 | 0.05 |
| 50 | 143.11 | 0.0445 | 0.39 | 0.39 | 0.41 |
| 100 | 236.52 | 0.0735 | 1.13 | 1.09 | 1.12 |
| 150 | 318.85 | 0.0991 | 2.10 | 2.00 | 2.07 |
| 200 | 396.38 | 0.1232 | 3.30 | 3.12 | 3.24 |

So the drift in ACL's table has the size that a matrix of 0.53 N* gives. This is an extrapolation
from c <= 50 to c = 256 (a factor 5), with a misfit of up to 0.06 digit at zero 200.

---

## 8. Part D: self-correction

Corrected zero = z_k − eps (I_k + T~_k)/(z_k F'(z_k)²). I_k is known exactly from xi. The question
is what to put for T~_k.

| version | T~_k | uses only the method's own output? |
|---|---|---|
| V0 | 0 | yes |
| V1 | s²/(S² − s²), s = z/c, S = 16 | the number 16 was fitted once with true zeros |
| VU | the true T(x) of another cut-off at the same x (13 ← 20, 30 ← 40, 50 ← 40) | no: shows what one calibrated curve could give at best |
| V2 | smooth density of zeros above a height H, weighted with F²; H chosen so that the sum rule gives 1 | yes |
| V3 | as V2, and the zeros below H are counted with their own predicted weights (iterated) | yes |
| TT | the true T_k (sum over true zeros, in double arithmetic) | no |
| EX | the exact C_k | no (limit of the method) |

H came out at 1.1735 and 1.1847 × 4 pi c (c = 13), 1.1999 and 1.2002 (c = 30), 1.2020 and 1.2022
(c = 50) for V2 and V3.

Digits before and after, c = 13 (N = 240):

| k | x | before | V0 | V1 | VU | V2 | V3 | TT | EX |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 0.087 | 54.71 | 57.16 | 57.80 | 58.21 | 57.64 | 57.66 | 70.06 | 109.37 |
| 9 | 0.294 | 37.47 | 38.83 | 39.50 | 39.87 | 39.29 | 39.32 | 51.81 | 74.63 |
| 21 | 0.486 | 23.10 | 23.99 | 24.76 | 25.02 | 24.41 | 24.44 | 37.04 | 46.68 |
| 33 | 0.656 | 12.32 | 12.93 | 13.98 | 13.94 | 13.28 | 13.31 | 25.37 | 25.29 |
| 41 | 0.761 | 6.74 | 7.18 | 8.95 | 8.21 | 7.47 | 7.50 | 13.54 | 13.54 |
| 49 | 0.864 | 2.57 | 2.85 | 3.46 | 4.12 | 3.04 | 3.09 | 5.55 | 5.55 |
| 53 | 0.919 | 0.98 | 1.17 | 1.55 | 1.98 | 1.31 | 1.39 | 1.65 | 1.65 |

c = 30 (N = 280):

| k | x | before | V0 | V1 | VU | V2 | V3 | TT | EX |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 0.037 | 145.57 | 148.74 | 149.40 | 150.26 | 149.42 | 149.43 | 159.99 | 291.07 |
| 40 | 0.326 | 84.92 | 86.18 | 86.88 | 87.67 | 86.82 | 86.82 | 97.47 | 169.69 |
| 92 | 0.587 | 39.47 | 40.19 | 41.09 | 41.61 | 40.72 | 40.73 | 51.58 | 78.73 |
| 131 | 0.764 | 16.95 | 17.39 | 19.19 | 18.73 | 17.80 | 17.80 | 28.93 | 34.91 |
| 157 | 0.875 | 6.04 | 6.31 | 6.95 | 7.62 | 6.59 | 6.60 | 12.25 | 12.25 |
| 170 | 0.929 | 2.67 | 2.85 | 3.20 | 4.34 | 3.03 | 3.04 | 5.76 | 5.76 |

c = 50 (N = 520):

| k | x | before | V0 | V1 | VU | V2 | V3 | TT | EX |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 0.022 | 253.65 | 257.26 | 257.93 | 258.86 | 257.99 | 257.99 | 267.88 | 507.23 |
| 101 | 0.378 | 127.58 | 128.70 | 129.43 | 130.24 | 129.37 | 129.37 | 139.36 | 255.23 |
| 201 | 0.633 | 57.11 | 57.75 | 58.75 | 59.15 | 58.30 | 58.30 | 68.53 | 115.71 |
| 276 | 0.810 | 21.43 | 21.80 | 22.95 | 23.01 | 22.20 | 22.21 | 32.76 | 42.67 |
| 326 | 0.922 | 5.97 | 6.17 | 6.62 | 7.11 | 6.40 | 6.41 | 11.77 | 11.77 |

Mean number of digits gained, by range of x:

| range of x | c = 13: V0 / V1 / VU / V2 / V3 | c = 30 | c = 50 |
|---|---|---|---|
| 0.0 – 0.2 | 2.06 / 2.70 / 3.11 / 2.54 / 2.56 | 2.18 / 2.84 / 3.69 / 2.85 / 2.86 | 2.21 / 2.89 / 3.81 / 2.93 / 2.93 |
| 0.2 – 0.4 | 1.34 / 2.02 / 2.38 / 1.80 / 1.82 | 1.34 / 2.04 / 2.84 / 1.99 / 1.99 | 1.33 / 2.04 / 2.89 / 2.02 / 2.02 |
| 0.4 – 0.6 | 0.87 / 1.66 / 1.89 / 1.28 / 1.31 | 0.87 / 1.68 / 2.32 / 1.45 / 1.45 | 0.86 / 1.69 / 2.35 / 1.49 / 1.49 |
| 0.6 – 0.8 | 0.54 / 1.88 / 1.56 / 0.86 / 0.89 | 0.54 / 1.93 / 1.91 / 1.00 / 1.00 | 0.53 / 1.92 / 1.87 / 1.03 / 1.04 |
| 0.8 – 0.9 | 0.30 / 1.04 / 1.66 / 0.51 / 0.55 | 0.31 / 1.13 / 1.62 / 0.63 / 0.63 | 0.31 / 1.16 / 1.45 / 0.66 / 0.66 |
| 0.9 – 1.0 | 0.14 / 0.48 / 0.90 / 0.26 / 0.26 | 0.13 / 0.38 / 1.24 / 0.26 / 0.26 | 0.14 / 0.44 / 0.86 / 0.31 / 0.31 |

Why the gain is what it is: after the correction the error is delta_k × |T_k − T~_k|/C_k. So the
gain is −log10 of the relative error of the guess of the whole constant. With T~ = 0 the gain is
−log10(T_k/C_k): large where T_k is small (low zeros), almost nothing near the edge. The relative
error of T~ itself is 0.19 to 0.35 at low zeros and 0.45 to 0.74 near the edge for V2 and V3; 0.20
to 0.23 at low zeros and 0.06 in the range 0.6 – 0.8 for V1; 0.025 to 0.074 for VU at c = 30 and
50 (0.060 to 0.096 at c = 13) for x below 0.9.

Why V2 and V3 are not better: they assume that above the height H every zeta zero sees F at
random. In truth F is still partly dark up to 1.5 × 4 pi c (section 5.2), and the weight is in a
few heavy zeros. The method's own output does not tell where those zeros are.

**Is the remainder second order when the exact C_k is used?** Yes. The error left is
delta_k² (F''/F' − 1/(2 z_k)), and the measured remainder divided by this prediction is 1.000000
at the first and at the middle zero for c = 13, 30, 40, 50. The digits double: 54.7 → 109.4 and
13.3 → 26.4 (c = 13); 145.6 → 291.1 and 38.6 → 77.3 (c = 30); 199.5 → 399.0 (c = 40);
253.6 → 507.2 and 68.1 → 135.8 (c = 50). For the last zeros under the edge the prediction fails
(ratio 1.43, −0.35, −6.0, 0.32 at the last zero), because delta_k is not small there.
The column TT gains only 10 to 15 digits, not a doubling: there T_k was summed in double arithmetic,
so the limit is the arithmetic of my sum, not the method.

**What is gained, plainly.**

- Gained with nothing but the method's own output (V0, V2, V3): 2.1 to 2.9 digits for the lowest
  fifth of the zeros, about 1 digit in the middle, 0.1 to 0.7 digit above x = 0.8. The zeros that
  gain most are the ones that already have 50 to 250 digits.
- With a curve T(x) calibrated once on another cut-off (VU): 3.1 to 3.8 digits at the low zeros,
  1.5 to 2.4 in the middle, 0.9 to 1.7 near the edge.
- Not gained: a doubling of the digits. That needs C_k to as many digits as the zero has, and C_k
  depends on the true zeros above the edge, which the method does not give.
- V0, V1, V2 and V3 made no zero worse (by more than 0.02 digit) at c = 13, 30, 50. VU made two
  zeros worse, both just under the edge: by 0.26 digit at x = 0.987 (c = 13) and by 0.02 digit at
  x = 0.982 (c = 30).

---

## 9. What passed and what failed

Passed:

- E1 on test vectors: 22 digits. E1 on the seven ground vectors and on all truncated sizes: 7
  digits (misfit at most 1.75e-07).
- E2 in its exact form: 11 digits or better for all zeros below 4 pi c, all cut-offs, all sizes.
- Closed form of I_k: 15 digits against direct integration.
- Second-order law of the remainder: ratio 1.000000 away from the edge.
- Stability at doubled precision: all 40 stored digits the same (two cases).
- My zero finder against the library: at least 268 digits.

Failed, or did not come out as the brief supposed:

- **A truncation residual R_k does not exist.** The brief supposed one; the derivation and the
  numbers (|R_k| <= 1.3e-11 at N from 0.49 N* to 7.2 N*) say it is zero.
- **A single S does not fit.** S read from T_k runs from about 17.7 to about 14.3; T from S = 16
  is too large by 13% to 22% at x = 0.1 and too small by 28% to 41% at x = 0.9.
- **"The share curve is the same for all c"** holds only roughly: at x = 1 it is between 0.028 and
  0.143 for c >= 13.
- **The simple far-tail law** is not yet reached at the 100,000th zero for c >= 30 (1.9%, 6.1%,
  15.4% too large at c = 30, 40, 50).
- **Osman's 7005.193** is reproduced only to 0.18% (I get 6992.37); the reason is not known.
- **Self-contained self-correction** gains at most about 3 digits, not a doubling.
- The first-order constant C_k(measured) is not usable in the last few zeros under the edge
  (delta_k of order 1).

---

## 10. Surprises

1. The test function F(t)/(t² − z_k²) belongs to the truncated space for every N. So E2 is exact
   at every matrix size, and all the effect of a small matrix is inside eps_N, C_k and F_N'.
2. I_k has a closed form in the eigenvector alone: sum of xi_j² z_k²/(z_k² − t_j²).
3. A well-found zero carries the weight 2 C_k delta_k/z_k of the sum rule – practically nothing.
   86% to 97% of eps (c >= 13) comes from zeta zeros above 4 pi c, which the method does not find.
4. For prime-power cut-offs (5, 8, 13) the sum rule closes only with the prime term kappa in the
   tail; without it the misfit is 5.9e-05 to 2.3e-04.
5. F stays partly dark at the zeta zeros up to about 1.5 × 4 pi c.
6. The last zero of F lies at about 1.04 · c × 4 pi c (c >= 13), far above the ring points; the
   simple tail law starts only above it.
7. The drift in ACL's table (c = 256, N = 1500) has the size of the "shape" loss of a matrix of
   0.53 N*, and this loss is proportional to c at a fixed x.
8. eps_N keeps falling slowly with N even far above N* (c = 13: 2.8188e-59 at N = 240, 2.5429e-59
   at N = 480), but delta_1/eps_N stays fixed (6996.00 and 6998.26).
9. The slowness of the library zero finder at c = 50 (1910 s for N = 200) – a practical point, not
   mathematics.

---

## 11. Limits

- Numerical, not certified. Ball arithmetic was used for single numbers, but the sums over 100,000
  zeros, the tail estimates, the interpolations and the fits are ordinary floating point.
- Cut-offs only up to c = 50. The statements "for c >= 13" rest on five cut-offs.
- The part of the sum rule above the 100,000th zero (0.14% to 0.92%) is an estimate with a smooth
  density; its error limits E1 to 7 digits.
- The share curve is lumpy; quantiles and shares at fixed x are given as ranges, not as a law.
- eps_N is not converged in N to better than about 10% at the "converged" sizes (0.045 digit
  between N = 240 and 480 at c = 13). Ratios like delta_k/eps_N and C_k are converged much better.
- Part C at c = 256 is an extrapolation by a factor 5 in c; ACL's digits were copied from
  FINDINGS.md (F24.5), not read from their paper by me.
- The two public tables (Osman, rStation paper 80) were copied from `lit_update_dec24.md`; I did
  not read the sources. Paper 80 treats Dirichlet characters, so the comparison is of size and
  shape only. The dictionary of names in section 2 is up to normalisations that I could not check.
- "Not found in the literature note" is not the same as "new". Nothing in this report is claimed
  as new or as proved.
- For c = 50 the zeros of F were found with my own scan, checked against the library in three
  cases only.
- VU uses the true T of a neighbouring cut-off; it is an upper mark for a calibrated curve, not a
  self-contained method.
- One log line was lost when I merged the step logs (zeros step of c = 13, N = 60); its numbers
  are in `runs/zeros_c13_N60.json` and a note is in `run_steps.log`.

---

## 12. Files

- Scripts: `experiments/exp28_common.py`, `exp28_ground.py`, `exp28_zeros.py`, `exp28_checks.py`,
  `exp28_grid.py`, `exp28_second_order.py`, `exp28_public.py`, `exp28_analysis.py`.
- `results/exp28/run.log` – all tables of parts A to D (output of `exp28_analysis.py`).
- `results/exp28/run_steps.log` – the logs of steps 1 to 6 (times, memory, checks, public tables).
- `results/exp28/summary.json` – the same numbers in machine form (parts A, B, C, C2, D, checks).
- `results/exp28/checks.json`, `results/exp28/public_compare.json`.
- `results/exp28/fig1_sum_rule.png`.
- `results/exp28/runs/`: `gs_*.json` (eigenvector with all digits), `zeros_*.json` (zeros of F,
  delta, C, I with 40 digits), `weights_*.npy` (ln of 2F(gamma)²/eps for 100,000 zeros),
  `far_*.npz`, `grid_*.npz` (F² on grids), `second_*.json` (second-order check).
