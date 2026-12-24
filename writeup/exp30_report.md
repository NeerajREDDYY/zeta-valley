# Experiment 30: is the curve a property of the window or of the primes?

Date: 24 December 2026. Status: done. Everything below is a measurement with high-precision arithmetic. Nothing is proved, nothing is certified, and no claim is made that anything here is new (no literature check was part of this job).

Files:

- scripts: `experiments/exp30_runs.py` (one run = one matrix) and `experiments/exp30_analysis.py` (tables, summary, figure);
- results: `results/exp30/runs/*.json` (174 runs), `results/exp30/summary.json` (all numbers of this report; the printed tables are in its field `tables_text`), `results/exp30/run.log`, `results/exp30/fig1_window_or_primes.png`.

Every measured number in this report was copied by a program from `summary.json`, from the run files or from `run.log`.

## 1. The question

Experiment 24 found, for zeta, that the transform F of the lowest state of the Weil matrix is Riemann's function Xi times one fixed factor:

    F(t) / F(0)  =  [ Xi(t) / Xi(0) ]  x  exp( c g(x) + f1(x) ),      x = t / (4 pi c)
    g(x)  = 2 pi ( x arcsin x + sqrt(1 - x^2) - 1 )
    f1(x) = -(n + 1/2) ln cos(p/2) - (1/2) ln cos p,   sin p = x      (n = 4 for zeta)

Here c is the cut-off. The question of this experiment: does the factor exp(c g + f1) belong to the **window** (the cut-off, the box) or to the **primes** (true arithmetic)? To find out, the same program was fed with inputs that are less and less "true", and each time the transform was divided by the completed function Lambda of the input.

## 2. The short answer

1. **The curve belongs to the window.** The main curve d g(x) (d = c / conductor) came out for every input that has a completed function Lambda behind it: true L-functions, the fake zeta of Davenport and Heilbronn (no Euler product, zeros off the line), and the members of the true-to-fake family at modulus 7. Away from a sign change of the form, the misfit of the fake against d g + f1 (n = 1) was 0.069 to 0.163 for x <= 0.8; for the true character mod 4 at the same d it was 0.092 to 0.148.
2. **But one must look at the right state.** While the form is positive it is the lowest state. After the form has gone negative it is the even state whose eigenvalue is closest to zero. The lowest state of a negative form has nothing to do with Lambda (misfit 7 to 88).
3. **The state closest to zero knows the zeros off the line.** At c = 80 the first two off-line zero pairs of the fake zeta are complex zeros of F, less than 1e-12 away from the true ones, and all 95 of the 95 zeros on the line below x = 0.8 are there too.
4. **Close to a sign change the law fails.** For the fake zeta the lowest eigenvalue changes sign between c = 30.5 and c = 30.75. At c = 32 the misfit is 7.2 (lowest state) and 2.75 (state closest to zero); each of these two states has one false zero low down. By c = 35 the law is back (misfit 0.041).
5. **Damaged primes (zeta, c = 13).** The factor does not change (less than 0.01) while the relative error eta of the prime weights is 1e-56 or smaller, that is up to about 320 times the lowest eigenvalue 3.12e-59. For larger errors the lowest state is still Xi times the window factor times a polynomial with a few false zeros: the number of false zeros was equal to the rule F21.1 in 37 of 42 cases and within one of it in all 42, and all 30 zeta zeros below height 101.5 were kept up to eta = 1e-12.
6. **No arithmetic: no factor and no Xi.** With no primes, or with random (Cramer) primes, the lowest eigenvalue is of order one and negative, and the transform does not fall like Xi at all: at x = 0.8 its logarithm is -7.8 where the law gives -65.0. It falls like a power of the height (t^-1.29) and its zeros sit on the plain ring. No smooth function takes the place of Xi; the Gamma factor alone fits even worse (misfit 68 against 57).
7. **In one sentence:** the curve is the window's; what the arithmetic has to give is a state whose eigenvalue is many powers of ten below 1, and in these runs such a state was there for every input built from a function with a functional equation, true or fake, and for none of the inputs without arithmetic. An Euler product and zeros on the line were not needed for the curve. (One input sits in between: the true primes with the pole term taken out still have such a state, with one false zero at s = 0 and s = 1; see section 9.)

Honest limits of this answer are in section 12. The most important: the correction f1 could only be tested to about 0.1, because the true L-functions themselves miss it by that much in this code (section 5).

## 3. What is measured

- One run = one matrix: the even block of the Weil matrix for one input, one cut-off c and one size N (basis V_n, |n| <= N). L = ln c.
- A state = a unit eigenvector xi of the even block. Its transform at the ring points t_j = 2 pi j / L is F(t_j), proportional to (-1)^j xi_j. So ln|F(t_j) / F(0)| and its sign are read off the eigenvector directly.
- **PHI** ("the factor") = ln|F(t_j) / F(0)| - ln|Lambda(1/2 + i t_j) / Lambda(1/2)|, with Lambda the completed function of the input (Xi for zeta).
- **Misfit** = largest |PHI - d g(x) - f1_n(x)| over the ring points with 0 < x <= 0.8, where d = c / conductor and x = t / (4 pi d). Natural-log units. "x <= 0.5" means the same over the lower part only.
- **Predicted n**: 4 for zeta (pole), otherwise the parity of the character: 0 (even) or 1 (odd). **Fitted n**: the n that fits best (least squares).
- **Away from the zeros**: only ring points farther than 0.25 from every zero of Lambda on the line. (A ring point that sits almost on a zero makes the logarithm jump.)
- **Lowest** state = lowest even eigenvalue. **Closest** state = the even eigenvalue closest to zero. They are the same state while the form is positive.
- Signs: "signs 35/35" means F(t_j)/F(0) has the sign of Lambda at all 35 ring points with x <= 0.8.
- For damaged primes: **D0** = largest change of ln|F(t_j)/F(0)| against the exact (undamaged) lowest state; a **false zero** = a zero of the damaged state that the exact state does not have; **D1** = D0 after dividing by the polynomial of the false zeros, that is after subtracting the sum over false zeros z of ln|1 - t^2/z^2|. **x_keep**: all zeros of the exact state below x_keep are still there (within 0.01).

## 4. What was run

| group | what | runs | matrix size N | working precision (bits) |
|---|---|---|---|---|
| C | controls: zeta, characters mod 3, 4, 5 | 26 | 240 | 448 to 1600 |
| K | checks: matrix size, doubled precision | 34 | 40, 80, 120, 160, 240 | 576 to 2304 |
| T1 | fake zeta (Davenport-Heilbronn) | 22 | 240 | 448 to 1344 |
| T2 | family at modulus 7, c = 35 and 56 | 20 | 240 | 640 to 832 |
| T3 | zeta with damaged prime weights, c = 13 | 61 | 160 | 1152 |
| T4 | no arithmetic, c = 13 and 20 | 11 | 160, 240 | 1152 to 1600 |

In all: 174 runs. Precision rule: about 3.5 x 4 pi d / ln 2 + 300 bits, rounded up to a multiple of 64 (so that the smallest components of the eigenvector, about exp(-4 pi d), still have about 300 good bits).

Inputs:

- zeta at c = 5, 8, 13, 20; the true characters mod 3 (odd), mod 4 (odd) and mod 5 (even) at d = 2 to 16;
- T1: the Davenport-Heilbronn function (conductor 5, odd, first zero pair off the line at height 85.6993) at 22 cut-offs from c = 10 to c = 80;
- T2: the family f_t = (L + t g) / (1 + t) at modulus 7 for t = 0 (true), 1/100, -1/100, -1/20, 1/10, 1/4, 1/2, 1, 2 and infinity (pure fake), at c = 35 (d = 5) and c = 56 (d = 8);
- T3: zeta at c = 13, N = 160, with every prime weight multiplied by (1 + eta), by (1 - eta), or by (1 + eta times a random number, two seeds), for eta from 1e-70 to 1e-2;
- T4: no primes and no pole; no primes but the pole; the true primes without the pole; six draws of Cramer random primes (each n is a "prime" with chance 1 / ln n).

Machine notes.

- At most 4 compute processes at a time. The largest job (N = 240 at 2176 bits) was run a second time under `/usr/bin/time -l`: peak memory 371 MB, 395 s; its result file came out identical to the first one in every stored number. Four such jobs at once need about 1.4 GB, inside the budget of 3 GB.
- The sum of the run times stored in the run files is 16581 s (4.6 hours). This is too large: the Mac was asleep from 21:44 to 22:32 and again from 22:59 to 23:31 (system power log, noted in `run.log`), and the clock kept running for the jobs that were open during the first sleep (groups K and T4). No job of this experiment was running during the second sleep (it began when a driver had ended). From 22:33 on the drivers were started under `caffeinate -is`, which keeps the Mac awake while they run.
- No job of this experiment was stopped by the memory guard. Nothing outside the files named above was changed.

## 5. Checks and controls: how good is the law for TRUE L-functions in this code?

This section sets the scale. A difference between a fake and a true input means something only if it is larger than the numbers here.

**Precision.** Four cases were run again with twice the bits (K_dh_c30_N120: 704 to 1408 bits; K_zeta_c13_N120: 1152 to 2304 bits; T3_noisy_s1_1e-30_c13_N160: 1152 to 2304 bits; T1_dh_c60_N240: 1088 to 2176 bits). In all six state comparisons the eigenvalue, every stored ln|F(t_j)/F(0)| (up to x = 1.6) and every sign came out equal in every stored digit. So rounding is not an issue.

**Ordinary double precision (64-bit floats, numpy).** The same matrix as floats:

| case | lowest eigenvalue, high precision | lowest eigenvalue, floats | largest change of ln\|F(t_j)/F(0)\|, x <= 0.5 | x <= 0.8 |
|---|---|---|---|---|
| T1_dh_c10_N240 | 8.140e-08 | 8.140e-08 | 1.2e-12 | 4.4e-12 |
| T1_dh_c15_N240 | 3.804e-13 | 3.786e-13 | 2.6e-07 | 1.9e-06 |
| T1_dh_c20_N240 | 3.578e-18 | -2.080e-15 | 2.1e-02 | 2.1e-01 |
| C_zeta_c5_N240 | 9.281e-18 | -4.643e-16 | 1.3e-02 | 4.9e-02 |

So floats are fine while the lowest eigenvalue is well above 1e-16, and useless below (the eigenvalue then comes out as rounding noise, even with the wrong sign).

**Matrix size.** N* = 2 d ln c is the size rule of experiment 17. The factor still moves a little when N grows:

| input | c | N | N / N* | lowest eigenvalue | fitted n | misfit, predicted n | largest \|PHI - PHI(N = 240)\|, x <= 0.8 | x <= 0.5 |
|---|---|---|---|---|---|---|---|---|
| zeta | 13 | 40 | 0.60 | 9.463e-54 | -72.106 | 5.8952 | 5.9520 | 2.2054 |
| zeta | 13 | 80 | 1.20 | 4.483e-59 | 5.713 | 0.2118 | 0.0700 | 0.0147 |
| zeta | 13 | 120 | 1.80 | 3.484e-59 | 5.498 | 0.1810 | 0.0392 | 0.0101 |
| zeta | 13 | 160 | 2.40 | 3.123e-59 | 5.345 | 0.1623 | 0.0206 | 0.0057 |
| zeta | 13 | 240 | 3.60 | 2.819e-59 | 5.166 | 0.1418 | - | - |
| fake zeta | 30 | 40 | 0.98 | 1.911e-28 | 2.273 | 0.1708 | 0.1772 | 0.0346 |
| fake zeta | 30 | 80 | 1.96 | 1.137e-28 | 1.741 | 0.0951 | 0.1016 | 0.0239 |
| fake zeta | 30 | 120 | 2.94 | 9.628e-29 | 1.180 | 0.0277 | 0.0342 | 0.0086 |
| fake zeta | 30 | 160 | 3.92 | 9.347e-29 | 1.094 | 0.0173 | 0.0238 | 0.0063 |
| fake zeta | 30 | 240 | 5.88 | 8.853e-29 | 0.885 | 0.0106 | - | - |
| character mod 4 | 24 | 40 | 1.05 | 2.074e-28 | 2.386 | 0.1752 | 0.0800 | 0.0163 |
| character mod 4 | 24 | 80 | 2.10 | 1.358e-28 | 2.113 | 0.1340 | 0.0388 | 0.0113 |
| character mod 4 | 24 | 120 | 3.15 | 1.185e-28 | 1.924 | 0.1121 | 0.0168 | 0.0055 |
| character mod 4 | 24 | 160 | 4.20 | 1.165e-28 | 1.880 | 0.1074 | 0.0122 | 0.0040 |
| character mod 4 | 24 | 240 | 6.29 | 1.107e-28 | 1.765 | 0.0952 | - | - |
| family, t = 0 (true) | 56 | 120 | 1.86 | 1.200e-39 | 2.616 | 0.1908 | 0.0308 | 0.0086 |
| family, t = 0 (true) | 56 | 160 | 2.48 | 1.109e-39 | 2.527 | 0.1801 | 0.0201 | 0.0060 |
| family, t = 0 (true) | 56 | 240 | 3.73 | 1.009e-39 | 2.345 | 0.1600 | - | - |
| family, t = inf (fake), closest state | 56 | 120 | 1.86 | 3.341e-39 | 1.594 | 0.0796 | 0.0668 | 0.0187 |
| family, t = inf (fake), closest state | 56 | 160 | 2.48 | 1.346e-39 | 0.521 | 0.0461 | 0.0577 | 0.0145 |
| family, t = inf (fake), closest state | 56 | 240 | 3.73 | 2.317e-39 | 1.006 | 0.0127 | - | - |

Reading: a matrix below the size rule is useless (zeta, N = 40). Above it, going from N = 160 to N = 240 still moves the factor by 0.021 (zeta), 0.012 (character mod 4), 0.024 (fake zeta), 0.020 (family, true member) and 0.058 (family, pure fake). The eigenvalue and the fitted n also keep drifting. So in this experiment differences of about 0.02 or less (0.06 for the pure fake member) are below what the matrix size allows us to see.

**Controls (all at N = 240, lowest state).**

| function | c | d | lowest eigenvalue | ring points | misfit, g only | misfit, predicted n | same, x <= 0.5 | fitted n | misfit, fitted n | signs | k |
|---|---|---|---|---|---|---|---|---|---|---|---|
| character mod 3 (n = 1) | 12 | 4 | 5.81e-18 | 15 | 0.458 | 0.106 | 0.025 | 2.07 | 0.008 | 15/15 | 0.00103 |
| character mod 3 (n = 1) | 18 | 6 | 1.61e-28 | 27 | 0.480 | 0.093 | 0.023 | 1.80 | 0.010 | 27/27 | 0.00078 |
| character mod 4 (n = 1) | 8 | 2 | 9.88e-08 | 6 | 0.689 | 0.381 | 0.042 | 4.42 | 0.095 | 6/6 | 0.00322 |
| character mod 4 (n = 1) | 12 | 3 | 7.65e-13 | 11 | 0.458 | 0.128 | 0.018 | 2.06 | 0.034 | 11/11 | 0.00100 |
| character mod 4 (n = 1) | 16 | 4 | 4.69e-18 | 17 | 0.405 | 0.178 | 0.031 | 1.21 | 0.198 | 17/17 | 0.00026 |
| character mod 4 (n = 1) | 20 | 5 | 2.08e-23 | 23 | 0.463 | 0.092 | 0.022 | 1.83 | 0.009 | 23/23 | 0.00080 |
| character mod 4 (n = 1) | 20.8 | 5.2 | 1.84e-24 | 25 | 0.490 | 0.115 | 0.026 | 1.94 | 0.024 | 25/25 | 0.00093 |
| character mod 4 (n = 1) | 21.6 | 5.4 | 1.61e-25 | 26 | 0.543 | 0.148 | 0.035 | 2.28 | 0.014 | 26/26 | 0.00125 |
| character mod 4 (n = 1) | 22.4 | 5.6 | 1.48e-26 | 27 | 0.499 | 0.116 | 0.026 | 1.97 | 0.018 | 27/27 | 0.00094 |
| character mod 4 (n = 1) | 23.2 | 5.8 | 1.33e-27 | 29 | 0.547 | 0.133 | 0.027 | 1.97 | 0.026 | 29/29 | 0.00096 |
| character mod 4 (n = 1) | 24 | 6 | 1.11e-28 | 30 | 0.496 | 0.095 | 0.022 | 1.77 | 0.014 | 30/30 | 0.00075 |
| character mod 4 (n = 1) | 28 | 7 | 5.29e-34 | 37 | 0.530 | 0.119 | 0.030 | 1.98 | 0.012 | 37/37 | 0.00097 |
| character mod 4 (n = 1) | 28.8 | 7.2 | 3.93e-35 | 38 | 0.489 | 0.090 | 0.024 | 1.77 | 0.009 | 38/38 | 0.00076 |
| character mod 4 (n = 1) | 30.4 | 7.6 | 3.15e-37 | 41 | 0.506 | 0.101 | 0.024 | 1.84 | 0.011 | 41/41 | 0.00082 |
| character mod 4 (n = 1) | 32 | 8 | 2.17e-39 | 44 | 0.523 | 0.111 | 0.028 | 1.93 | 0.010 | 44/44 | 0.00092 |
| character mod 4 (n = 1) | 40 | 10 | 3.98e-50 | 59 | 0.564 | 0.142 | 0.035 | 2.17 | 0.012 | 59/59 | 0.00115 |
| character mod 4 (n = 1) | 48 | 12 | 7.35e-61 | 74 | 0.523 | 0.107 | 0.028 | 1.89 | 0.009 | 74/74 | 0.00088 |
| character mod 4 (n = 1) | 64 | 16 | 1.95e-82 | 106 | 0.551 | 0.134 | 0.037 | 2.15 | 0.007 | 106/106 | 0.00113 |
| character mod 5 (n = 0) | 10 | 2 | 3.31e-09 | 7 | 0.403 | 0.139 | 0.023 | 1.25 | 0.019 | 7/7 | 0.00122 |
| character mod 5 (n = 0) | 20 | 4 | 7.82e-20 | 19 | 0.422 | 0.120 | 0.022 | 0.99 | 0.012 | 19/19 | 0.00098 |
| character mod 5 (n = 0) | 30 | 6 | 1.04e-30 | 32 | 0.414 | 0.123 | 0.035 | 1.11 | 0.006 | 32/32 | 0.00109 |
| character mod 5 (n = 0) | 40 | 8 | 1.93e-41 | 47 | 0.421 | 0.114 | 0.029 | 0.95 | 0.010 | 47/47 | 0.00093 |
| zeta (n = 4) | 5 | 5 | 9.28e-18 | 12 | 0.849 | 0.236 | 0.058 | 6.19 | 0.036 | 12/12 | 0.00210 |
| zeta (n = 4) | 8 | 8 | 4.29e-33 | 26 | 0.922 | 0.217 | 0.049 | 5.84 | 0.026 | 26/26 | 0.00179 |
| zeta (n = 4) | 13 | 13 | 2.82e-59 | 53 | 0.884 | 0.142 | 0.035 | 5.17 | 0.014 | 53/53 | 0.00115 |
| zeta (n = 4) | 20 | 20 | 1.34e-96 | 95 | 0.893 | 0.156 | 0.044 | 5.38 | 0.007 | 95/95 | 0.00135 |

(k: the misfit with the predicted n, fitted by k (t/d)^2. Experiment 24 called this the "extra factor" and gave 0.0003 to 0.001 for zeta.)

What the controls say:

- The main curve is right everywhere: with g alone the misfit is 0.40 to 0.69 for the characters and 0.85 to 0.92 for zeta, and all signs agree in all 26 runs.
- With f1 and the predicted n the misfit is 0.090 to 0.148 for the characters with d >= 5 (x <= 0.8) and 0.022 to 0.037 for x <= 0.5. For zeta: 0.142 to 0.236 and 0.035 to 0.058.
- The fitted n is larger than the predicted n in every run: by 0.77 to 1.28 for the characters with d >= 5 and by 1.17 to 2.19 for zeta. This is the unexplained extra factor already seen in experiments 24 to 26; here k = 0.00075 to 0.00125 (characters, d >= 5) and 0.00115 to 0.00210 (zeta).
- The fitted n is not a sharp number. For one and the same true character mod 4, at fixed N = 240, it moves between 1.77 and 2.28 when only the cut-off changes (d = 5 to 16), and it falls when N grows (table above). The same band holds on the ring points away from the zeros (1.77 to 2.28).
- At d of 4 or less the x <= 0.8 numbers are spoiled by single ring points next to a badly placed zero. Example: character mod 4 at c = 16: the worst ring point is 0.013 away from a zero of Lambda, and the zero of F near it is off by 3.6e-03; misfit 0.178, but 0.031 for x <= 0.5.

Two true L-functions at the same d against each other (after taking f1 with the predicted n away from each):

| pair | d | largest difference, x <= 0.8 | x <= 0.5 | away from the zeros |
|---|---|---|---|---|
| character mod 3 against character mod 4 | 4 | 0.2535 | 0.0001 | 0.0033 |
| character mod 3 against character mod 4 | 6 | 0.0039 | 0.0021 | 0.0043 |
| character mod 5 against character mod 4 | 4 | 0.2275 | 0.0035 | 0.0181 |
| character mod 5 against character mod 4 | 6 | 0.0299 | 0.0133 | 0.0299 |
| character mod 5 against character mod 4 | 8 | 0.0019 | 0.0008 | 0.0019 |

**The scale, in short.** For true L-functions in this code (d >= 5): the law with the predicted n misses by 0.090 to 0.236 at x <= 0.8 and by 0.022 to 0.058 at x <= 0.5; two true L-functions at the same d (d >= 6) differ by 0.002 to 0.030 (x <= 0.8); the matrix size alone is worth about 0.02. A fake input can be told from a true one only above these numbers.

## 6. T1: the fake zeta of Davenport and Heilbronn

The function has conductor 5 and is odd, so d = c / 5 and the predicted n is 1. It has no Euler product. Its first zero pairs off the line are at heights 85.70, 114.16, 166.48, 176.70. The form is positive for small c; the lowest even eigenvalue changes sign between c = 30.5 and c = 30.75.

| c | d | negative eigenvalues (even, odd) | state | eigenvalue | signs | zeros on the line found, x <= 0.8 | misfit, g only | misfit, n = 1 | same, x <= 0.5 | fitted n | misfit, fitted n |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 10 | 2 | (0, 0) | lowest | 8.14e-08 | 7/7 | 3 of 6 | 0.831 | 0.472 | 0.046 | 4.82 | 0.104 |
| 15 | 3 | (0, 0) | lowest | 3.80e-13 | 12/12 | 8 of 10 | 0.486 | 0.156 | 0.032 | 2.31 | 0.039 |
| 20 | 4 | (0, 0) | lowest | 3.58e-18 | 19/19 | 14 of 16 | 0.780 | 0.369 | 0.022 | 2.75 | 0.180 |
| 25 | 5 | (0, 0) | lowest | 1.28e-23 | 25/25 | 21 of 22 | 0.453 | 0.069 | 0.022 | 1.65 | 0.003 |
| 26 | 5.2 | (0, 0) | lowest | 1.25e-24 | 27/27 | 21 of 23 | 0.580 | 0.163 | 0.038 | 2.40 | 0.016 |
| 27 | 5.4 | (0, 0) | lowest | 1.09e-25 | 28/28 | 23 of 24 | 0.505 | 0.105 | 0.022 | 1.84 | 0.016 |
| 28 | 5.6 | (0, 0) | lowest | 5.83e-27 | 29/29 | 25 of 25 | 0.493 | 0.108 | 0.030 | 1.99 | 0.007 |
| 29 | 5.8 | (0, 0) | lowest | 6.36e-28 | 31/31 | 26 of 26 | 0.693 | 0.281 | 0.071 | 3.39 | 0.021 |
| 30 | 6 | (0, 0) | lowest | 8.85e-29 | 32/32 | 28 of 28 | 0.390 | 0.011 | 0.004 | 0.89 | 0.006 |
| 30.5 | 6.1 | (0, 0) | lowest | 7.62e-30 | 33/33 | 28 of 28 | 0.100 | 0.358 | 0.050 | -1.50 | 0.089 |
| 30.75 | 6.15 | (1, 0) | lowest = closest | -4.56e-30 | 33/33 | 28 of 29 | 0.084 | 0.424 | 0.057 | -1.85 | 0.126 |
| 31 | 6.2 | (1, 0) | lowest = closest | -7.82e-30 | 34/34 | 28 of 29 | 0.109 | 0.512 | 0.039 | -1.81 | 0.201 |
| 32 | 6.4 | (1, 1) | lowest | -2.58e-24 | 0/35 | 27 of 30 | 7.477 | 7.152 | 6.589 | 109.30 | 4.746 |
| 32 | 6.4 | (1, 1) | closest | 5.35e-29 | 14/35 | 27 of 30 | 2.697 | 2.750 | 2.750 | 10.83 | 2.897 |
| 33 | 6.6 | (1, 1) | lowest | -2.10e-23 | 0/36 | 26 of 31 | 8.819 | 8.429 | 6.789 | 116.15 | 4.695 |
| 33 | 6.6 | (1, 1) | closest | 1.75e-31 | 36/36 | 31 of 31 | 0.037 | 0.427 | 0.103 | -2.47 | 0.067 |
| 34 | 6.8 | (1, 1) | lowest | -1.92e-18 | 29/38 | 24 of 33 | 16.776 | 16.366 | 11.378 | 200.04 | 7.259 |
| 34 | 6.8 | (1, 1) | closest | 7.67e-33 | 38/38 | 32 of 33 | 0.230 | 0.180 | 0.038 | -0.51 | 0.016 |
| 35 | 7 | (1, 1) | lowest | -4.30e-11 | 35/39 | 25 of 34 | 30.187 | 29.792 | 19.705 | 370.43 | 10.838 |
| 35 | 7 | (1, 1) | closest | 4.58e-34 | 39/39 | 34 of 34 | 0.399 | 0.041 | 0.004 | 0.75 | 0.029 |
| 36 | 7.2 | (1, 1) | lowest | -6.52e-10 | 37/41 | 26 of 35 | 31.041 | 30.687 | 21.180 | 388.28 | 13.672 |
| 36 | 7.2 | (1, 1) | closest | 3.66e-35 | 41/41 | 35 of 35 | 0.431 | 0.019 | 0.010 | 1.22 | 0.007 |
| 38 | 7.6 | (1, 1) | lowest | -1.48e-04 | 34/44 | 17 of 38 | 38.467 | 38.052 | 25.834 | 478.26 | 14.367 |
| 38 | 7.6 | (1, 1) | closest | 2.03e-37 | 44/44 | 38 of 38 | 0.458 | 0.042 | 0.016 | 1.43 | 0.005 |
| 40 | 8 | (1, 1) | lowest | -2.60e-02 | 11/47 | 4 of 41 | 42.376 | 41.960 | 28.900 | 532.12 | 16.488 |
| 40 | 8 | (1, 1) | closest | 1.67e-39 | 47/47 | 41 of 41 | 0.560 | 0.144 | 0.036 | 2.20 | 0.011 |
| 50 | 10 | (2, 2) | lowest | -4.56e-01 | 34/62 | 1 of 52 | 61.172 | 60.783 | 37.563 | 736.03 | 25.240 |
| 50 | 10 | (2, 2) | closest | 3.04e-50 | 62/62 | 52 of 52 | 0.477 | 0.073 | 0.023 | 1.65 | 0.006 |
| 60 | 12 | (2, 2) | lowest | -9.50e-01 | 42/78 | 0 of 64 | 67.587 | 67.323 | 48.913 | 898.81 | 32.552 |
| 60 | 12 | (2, 2) | closest | 4.14e-61 | 78/78 | 64 of 64 | 0.540 | 0.128 | 0.034 | 2.08 | 0.010 |
| 80 | 16 | (6, 6) | lowest | -1.25e+00 | 42/112 | 0 of 95 | 88.794 | 88.385 | 64.796 | 1169.02 | 42.481 |
| 80 | 16 | (6, 6) | closest | 1.57e-82 | 112/112 | 95 of 95 | 0.514 | 0.093 | 0.023 | 1.76 | 0.009 |

("found" = a zero of F within 0.001 of the true zero.)

The fake next to the true character mod 4 at the same d (fake: the state closest to zero; both at N = 240):

| c (fake) | d | eigenvalue, fake (log10) | eigenvalue, true (log10) | fitted n, fake | fitted n, true | misfit n = 1, fake | misfit n = 1, true | largest \|PHI(fake) - PHI(true)\|, x <= 0.8 | x <= 0.5 | away from the zeros |
|---|---|---|---|---|---|---|---|---|---|---|
| 10 | 2 | -7.09 | -7.01 | 4.82 | 4.42 | 0.472 | 0.381 | 0.0733 | 0.0113 | 0.1015 |
| 15 | 3 | -12.42 | -12.12 | 2.31 | 2.06 | 0.156 | 0.128 | 0.0272 | 0.0113 | 0.0128 |
| 20 | 4 | -17.45 | -17.33 | 2.75 | 1.21 | 0.369 | 0.178 | 0.3709 | 0.0037 | 0.2320 |
| 25 | 5 | -22.89 | -22.68 | 1.65 | 1.83 | 0.069 | 0.092 | 0.0255 | 0.0034 | 0.0255 |
| 26 | 5.2 | -23.90 | -23.73 | 2.40 | 1.94 | 0.163 | 0.115 | 0.0764 | 0.0129 | 0.0376 |
| 27 | 5.4 | -24.96 | -24.79 | 1.84 | 2.28 | 0.105 | 0.148 | 0.0513 | 0.0120 | 0.0439 |
| 28 | 5.6 | -26.23 | -25.83 | 1.99 | 1.97 | 0.108 | 0.116 | 0.0098 | 0.0051 | 0.0060 |
| 29 | 5.8 | -27.20 | -26.88 | 3.39 | 1.97 | 0.281 | 0.133 | 0.1479 | 0.0458 | 0.1628 |
| 30 | 6 | -28.05 | -27.96 | 0.89 | 1.77 | 0.011 | 0.095 | 0.1007 | 0.0254 | 0.1008 |
| 35 | 7 | -33.34 | -33.28 | 0.75 | 1.98 | 0.041 | 0.119 | 0.1415 | 0.0324 | 0.1410 |
| 36 | 7.2 | -34.44 | -34.41 | 1.22 | 1.77 | 0.019 | 0.090 | 0.0785 | 0.0127 | 0.0778 |
| 38 | 7.6 | -36.69 | -36.50 | 1.43 | 1.84 | 0.042 | 0.101 | 0.0623 | 0.0085 | 0.0402 |
| 40 | 8 | -38.78 | -38.66 | 2.20 | 1.93 | 0.144 | 0.111 | 0.0312 | 0.0080 | 0.0312 |
| 50 | 10 | -49.52 | -49.40 | 1.65 | 2.17 | 0.073 | 0.142 | 0.0695 | 0.0137 | 0.0540 |
| 60 | 12 | -60.38 | -60.13 | 2.08 | 1.89 | 0.128 | 0.107 | 0.0226 | 0.0057 | 0.0226 |
| 80 | 16 | -81.80 | -81.71 | 1.76 | 2.15 | 0.093 | 0.134 | 0.0423 | 0.0141 | 0.0423 |

**Which n fits.** The predicted n = 1 with the same extra as for the true characters. For the state closest to zero at c = 60 the misfit is 0.237 with n = 0, 0.128 with n = 1, 0.019 with n = 2 and 0.199 with n = 4; for the true character mod 4 at the same d (c = 48) it is 0.217, 0.107, 0.009 and 0.224. Away from the sign change the fitted n of the fake is 1.65 to 2.40 (c = 25 to 28) and 1.65 to 2.20 (c = 40 to 80); the true character gives 1.77 to 2.28. So the fake cannot be told from a true odd character by its n. The zeta value n = 4 does not fit.

**The factor is the same curve, within what we can see.** Away from the sign change the difference between the fake's factor and the true character's factor at the same d is 0.010 to 0.076 for x <= 0.8 and 0.003 to 0.014 for x <= 0.5 (c = 25 to 28 and 40 to 80). Two true L-functions differ by up to 0.030, so over most of the range the fake is at most a few times further away than a second true function; the largest differences are next to the sign change (0.148 at c = 29, 0.141 at c = 35).

**When c passes the sign change.**

- Before (c = 29 to 30.5) the factor bends: the fitted n goes 3.39, 0.89, -1.50 for c = 29, 30, 30.5, and the misfit with n = 1 is 0.281, 0.011, 0.358. The signs are still right at all ring points (31/31, 32/32, 33/33) and the zeros on the line are still found (26 of 26, 28 of 28, 28 of 28).
- c = 30.75 and 31: one even eigenvalue is negative (-4.56e-30 and -7.82e-30). The lowest state is still the closest one; misfit 0.42 and 0.51; signs still all right.
- c = 32: the lowest state (eigenvalue -2.58e-24) has the wrong sign at every ring point (0 of 35 right) because it has one false zero at height 1.511; misfit 7.2. The state closest to zero (eigenvalue 5.35e-29) has a false zero at 26.386; 14 of 35 signs right; misfit 2.75. Neither state follows the law.
- c = 33 to 38, state closest to zero: the law comes back. Misfit 0.43, 0.18, 0.041, 0.019, 0.042 for c = 33, 34, 35, 36, 38; all signs right from c = 33 on.
- From c = 32 on the lowest state is a different object: misfit 7 to 88, and at c = 60 and 80 it has 0 and 0 of the true zeros below x = 0.8.

**The zeros off the line.** In the state closest to zero they are complex zeros of F:

| c | complex zero of F (height + i distance from the line) | x | true zero off the line | distance between the two |
|---|---|---|---|---|
| 33 | 77.673 + 5.205 i | 0.94 | (no true zero there: the pair is still on its way in) | - |
| 34 | 82.046 + 1.833 i | 0.96 | (no true zero there: the pair is still on its way in) | - |
| 35 | 83.631 + 0.343 i | 0.95 | (no true zero there: the pair is still on its way in) | - |
| 38 | 85.653864 + 0.294800 i | 0.90 | 85.699348 + 0.308517 i | 4.8e-02 |
| 40 | 85.693816 + 0.307045 i | 0.85 | 85.699348 + 0.308517 i | 5.7e-03 |
| 50 | 85.699348 + 0.308517 i | 0.68 | 85.699348 + 0.308517 i | 1.1e-09 |
| 50 | 114.028 + 0.071 i | 0.91 | (no true zero there: the pair is still on its way in) | - |
| 60 | 85.699348 + 0.308517 i | 0.57 | 85.699348 + 0.308517 i | below 1e-12 |
| 60 | 114.163343 + 0.150830 i | 0.76 | 114.163343 + 0.150830 i | 1.9e-07 |
| 80 | 85.699348 + 0.308517 i | 0.43 | 85.699348 + 0.308517 i | below 1e-12 |
| 80 | 114.163343 + 0.150830 i | 0.57 | 114.163343 + 0.150830 i | below 1e-12 |
| 80 | 166.479285 + 0.074355 i | 0.83 | 166.479306 + 0.074356 i | 2.1e-05 |
| 80 | 176.701874 + 0.224124 i | 0.88 | 176.702461 + 0.224258 i | 6.0e-04 |

So the pair at height 85.70 comes in through the upper edge as a complex pair as soon as the form is negative (c = 33, when its height is still at x = 1.03), and then becomes exact at the same speed as an ordinary zero. Once it is well inside, the factor runs through that height without any mark: the residual at the ring points within 4 of height 85.7 is 0.0005 (c = 50), 0.0034 (c = 60) and 0.0024 (c = 80).

## 7. T2: the family at modulus 7, from true to fake

f_t = (L + t g) / (1 + t): t = 0 is a true L-function (odd, conductor 7), t = infinity is a pure fake. "Against t = 0" is the largest |PHI_t - PHI_0| at the same ring points. For members whose form is negative both states are shown.

| c | t | negative eigenvalues (even, odd) | state | eigenvalue | signs | zeros on the line found, x <= 0.8 | misfit, n = 1 | same, x <= 0.5 | fitted n | against t = 0, x <= 0.8 | x <= 0.5 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 35 | 0 | (0, 0) | lowest = closest | 8.88e-24 | 28/28 | 23 of 24 | 0.182 | 0.027 | 2.20 | - | - |
| 35 | 1/100 | (0, 0) | lowest = closest | 9.05e-24 | 28/28 | 23 of 24 | 0.153 | 0.026 | 2.08 | 2.9e-02 | 1.3e-03 |
| 35 | -1/100 | (0, 0) | lowest = closest | 8.58e-24 | 28/28 | 23 of 24 | 0.306 | 0.033 | 2.73 | 1.2e-01 | 5.5e-03 |
| 35 | -1/20 | (1, 1) | lowest | -1.23e-05 | 4/28 | 12 of 24 | 22.093 | 14.711 | 281.04 | 2.2e+01 | 1.5e+01 |
| 35 | -1/20 | (1, 1) | closest | 8.12e-24 | 28/28 | 23 of 24 | 0.073 | 0.023 | 1.74 | 1.1e-01 | 3.9e-03 |
| 35 | 1/10 | (0, 0) | lowest = closest | 1.01e-23 | 28/28 | 23 of 24 | 0.119 | 0.024 | 1.95 | 6.3e-02 | 2.8e-03 |
| 35 | 1/4 | (0, 0) | lowest = closest | 1.09e-23 | 28/28 | 23 of 24 | 0.123 | 0.025 | 2.00 | 5.9e-02 | 1.9e-03 |
| 35 | 1/2 | (0, 0) | lowest = closest | 1.14e-23 | 28/28 | 23 of 24 | 0.147 | 0.029 | 2.19 | 3.5e-02 | 2.3e-03 |
| 35 | 1 | (0, 0) | lowest = closest | 1.04e-23 | 28/28 | 23 of 25 | 0.246 | 0.048 | 2.97 | 8.7e-02 | 2.1e-02 |
| 35 | 2 | (2, 2) | lowest | -4.48e-02 | 17/28 | 1 of 23 | 27.233 | 20.276 | 345.37 | 2.7e+01 | 2.0e+01 |
| 35 | 2 | (2, 2) | closest | -2.36e-22 | 28/28 | 21 of 23 | 3.017 | 1.384 | 33.79 | 2.8e+00 | 1.4e+00 |
| 35 | inf | (5, 5) | lowest | -2.38e+00 | 15/28 | 0 of 21 | 28.832 | 19.931 | 366.76 | 2.9e+01 | 2.0e+01 |
| 35 | inf | (5, 5) | closest | 1.84e-23 | 28/28 | 21 of 21 | 1.156 | 0.039 | -2.47 | 1.3e+00 | 6.6e-02 |
| 56 | 0 | (0, 0) | lowest = closest | 1.01e-39 | 51/51 | 45 of 45 | 0.160 | 0.041 | 2.34 | - | - |
| 56 | 1/100 | (0, 0) | lowest = closest | 1.02e-39 | 51/51 | 45 of 45 | 0.157 | 0.040 | 2.33 | 3.2e-03 | 3.2e-04 |
| 56 | -1/100 | (0, 0) | lowest = closest | 9.94e-40 | 51/51 | 45 of 45 | 0.162 | 0.041 | 2.36 | 2.1e-03 | 3.5e-04 |
| 56 | -1/20 | (1, 1) | lowest | -4.75e-01 | 26/51 | 0 of 43 | 42.703 | 33.832 | 582.42 | 4.3e+01 | 3.4e+01 |
| 56 | -1/20 | (1, 1) | closest | 9.20e-40 | 51/51 | 43 of 43 | 0.170 | 0.043 | 2.42 | 1.0e-02 | 2.2e-03 |
| 56 | 1/10 | (0, 0) | lowest = closest | 1.12e-39 | 51/51 | 45 of 45 | 0.156 | 0.038 | 2.28 | 7.9e-03 | 2.4e-03 |
| 56 | 1/4 | (0, 0) | lowest = closest | 1.20e-39 | 51/51 | 45 of 45 | 0.148 | 0.037 | 2.22 | 1.4e-02 | 4.0e-03 |
| 56 | 1/2 | (0, 0) | lowest = closest | 1.19e-39 | 51/51 | 45 of 45 | 0.160 | 0.041 | 2.34 | 2.4e-03 | 1.0e-04 |
| 56 | 1 | (1, 1) | lowest | -6.80e-32 | 0/51 | 45 of 45 | 8.878 | 7.521 | 129.62 | 8.7e+00 | 7.5e+00 |
| 56 | 1 | (1, 1) | closest | 3.03e-39 | 51/51 | 45 of 45 | 1.389 | 0.213 | -8.28 | 1.5e+00 | 2.5e-01 |
| 56 | 2 | (4, 4) | lowest | -7.69e-02 | 25/51 | 3 of 41 | 42.091 | 29.822 | 544.13 | 4.2e+01 | 3.0e+01 |
| 56 | 2 | (4, 4) | closest | -3.50e-40 | 51/51 | 41 of 41 | 0.103 | 0.012 | 0.32 | 2.6e-01 | 5.3e-02 |
| 56 | inf | (10, 10) | lowest | -3.18e+00 | 22/51 | 0 of 39 | 42.044 | 31.706 | 556.66 | 4.2e+01 | 3.2e+01 |
| 56 | inf | (10, 10) | closest | 2.32e-39 | 51/51 | 39 of 39 | 0.013 | 0.003 | 1.01 | 1.5e-01 | 4.4e-02 |

Is the factor the same curve all along the family?

- **c = 56 (d = 8), form still positive** (t = 1/100, -1/100, 1/10, 1/4, 1/2): yes. The factor differs from the true member's by 0.0021 to 0.0139 (x <= 0.8) and 0.0001 to 0.0040 (x <= 0.5). This is at or below the scale of section 5.
- **c = 56, form negative, state closest to zero**: t = -1/20: 0.010 (yes). t = infinity (10 + 10 negative eigenvalues): 0.147; t = 2: 0.263. These are small against the curve itself but larger than the scale of section 5, so here the factor is the same curve only to about 0.2. t = 1 sits just after its sign change and fails (1.55), like the fake zeta at c = 32.
- **c = 35 (d = 5), form still positive**: 0.029 to 0.124 for x <= 0.8 but only 0.0013 to 0.0210 for x <= 0.5. At this small d the top of the range is spoiled by the last zeros (even for the true member only 23 of the 24 zeros below x = 0.8 are in place within 0.001).
- **c = 35, form negative, state closest to zero**: t = -1/20: 0.114 (x <= 0.5: 0.0039). t = infinity: 1.34 (x <= 0.5: 0.066). t = 2: 2.83, the law fails there (its closest eigenvalue is itself negative, -2.36e-22).
- The zeros off the line are again complex zeros of the state closest to zero. Pure fake at c = 56: 31.58036 + 0.53570 i (distance to the true zero below 1e-12); 49.59733 + 0.11665 i (distance to the true zero below 1e-12); 59.11419 + 0.24538 i (distance to the true zero 8.2e-11).
- A warning about the pure fake at c = 56: its fitted n is 1.01, almost exactly the predicted 1, with a misfit of only 0.0127. This looks better than any true L-function here, but it is not stable: with N = 120 and N = 160 the fitted n was 1.59 and 0.52.

## 8. T3: zeta with damaged prime weights (c = 13, N = 160)

The exact matrix has the lowest even eigenvalue 3.1235e-59. Its next even eigenvalues are 10^-50.9, 10^-44.0, 10^-37.7, 10^-32.0, ... (a ladder with steps of 3.5 to 7.6 powers of ten). Against the law the exact state gives misfit 0.162 (n = 4), fitted n 5.34.

A fact of the construction, used below: every transform here is sin(tL/2) times a rational function with the same poles (the ring points). So the ratio of two transforms from the same matrix size is exactly a ratio of two polynomials, fixed by their zeros.

**First, the higher states of the exact matrix.** State k has exactly k false zeros, and keeps the zeros of the lowest state up to x_keep:

| k | eigenvalue (log10) | x_keep | false zeros (heights) | D0, x <= 0.5 | D1, x <= 0.5 | D0, x <= 0.8 | D1, x <= 0.8 |
|---|---|---|---|---|---|---|---|
| 1 | -50.92 | 0.864 | 1: 3.30 | 6.56 | 0.165 | 7.93 | 0.582 |
| 2 | -44.02 | 0.855 | 2: 2.39, 7.31 | 12.17 | 0.330 | 14.91 | 1.174 |
| 3 | -37.68 | 0.817 | 3: 1.98, 5.98, 10.08 | 17.28 | 0.514 | 21.48 | 1.857 |
| 4 | -31.95 | 0.793 | 4: 1.79, 5.38, 9.07, 14.84 | 21.45 | 0.694 | 27.11 | 2.530 |
| 5 | -26.43 | 0.753 | 5: 1.61, 4.84, 8.09, 11.39, 17.93 | 25.82 | 0.910 | 32.99 | 3.474 |
| 6 | -21.59 | 0.743 | 6: 1.52, 4.56, 7.61, 10.70, 16.89, 22.97 | 29.09 | 1.131 | 38.20 | 4.689 |
| 7 | -16.87 | 0.680 | 7: 1.44, 4.33, 7.23, 10.19, 14.75, 18.60, 27.22 | 32.56 | 1.401 | 44.01 | 6.134 |
| 8 | -12.68 | 0.645 | 8: 1.39, 4.16, 6.95, 9.79, 13.16, 17.85, 24.77, 31.35 | 35.44 | 1.694 | 49.33 | 7.776 |
| 9 | -8.73 | 0.579 | 9: 1.33, 3.99, 6.65, 9.33, 12.09, 17.31, 21.46, 27.84, 36.89 | 38.31 | 2.056 | 53.66 | 8.539 |
| 10 | -5.24 | 0.535 | 10: 1.29, 3.87, 6.45, 9.04, 11.64, 16.90, 20.02, 26.89, 33.82, 43.25 | 40.44 | 2.448 | 56.94 | 9.069 |

So each higher state is Xi times the window factor times a polynomial of degree k in t^2, up to a smooth rest D1 (it comes from the zeros above x_keep, which have moved).

**Every prime weight times (1 + eta), lowest state.**

| eta | eigenvalue | rule F21.1 | false zeros | x_keep | zeta zeros kept below 101.5 | D0, x <= 0.5 | D1, x <= 0.5 | D0, x <= 0.8 | D1, x <= 0.8 |
|---|---|---|---|---|---|---|---|---|---|
| 1e-70 | 3.12e-59 | 0 | 0 | 1.000 | 30 of 30 | 0.00e+00 | 0.00e+00 | 0.00e+00 | 0.00e+00 |
| 1e-62 | 3.12e-59 | 0 | 0 | 1.000 | 30 of 30 | 1.26e-09 | 1.26e-09 | 4.91e-09 | 4.91e-09 |
| 1e-60 | 3.12e-59 | 0 | 0 | 1.000 | 30 of 30 | 1.26e-07 | 1.26e-07 | 4.91e-07 | 4.91e-07 |
| 1e-59 | 3.06e-59 | 0 | 0 | 1.000 | 30 of 30 | 1.26e-06 | 1.26e-06 | 4.91e-06 | 4.91e-06 |
| 1e-58 | 2.51e-59 | 0 | 0 | 1.000 | 30 of 30 | 1.26e-05 | 1.26e-05 | 4.91e-05 | 4.91e-05 |
| 1e-57 | -3.01e-59 | 0 | 0 | 1.000 | 30 of 30 | 1.26e-04 | 1.26e-04 | 4.91e-04 | 4.91e-04 |
| 1e-56 | -5.82e-58 | 0 | 0 | 0.978 | 30 of 30 | 1.26e-03 | 1.26e-03 | 4.92e-03 | 4.92e-03 |
| 1e-54 | -6.14e-56 | 0 | 0 | 0.855 | 30 of 30 | 1.34e-01 | 1.34e-01 | 6.76e-01 | 6.76e-01 |
| 1e-50 | -4.92e-51 | 1 | 1: 4.57 | 0.864 | 30 of 30 | 5.91e+00 | 1.65e-01 | 7.28e+00 | 5.81e-01 |
| 1e-45 | -5.93e-46 | 1 | 2: 4.35, 27.37 | 0.855 | 30 of 30 | 8.21e+00 | 3.30e-01 | 1.10e+01 | 1.18e+00 |
| 1e-40 | -1.01e-40 | 2 | 2: 3.60, 7.96 | 0.743 | 30 of 30 | 1.08e+01 | 4.47e-02 | 1.28e+01 | 2.39e+00 |
| 1e-35 | -1.37e-35 | 3 | 3: 3.18, 6.91, 10.79 | 0.845 | 30 of 30 | 1.59e+01 | 4.77e-01 | 1.99e+01 | 1.69e+00 |
| 1e-30 | -1.67e-30 | 4 | 4: 2.92, 6.32, 9.77, 16.07 | 0.793 | 30 of 30 | 1.98e+01 | 6.82e-01 | 2.54e+01 | 2.48e+00 |
| 1e-25 | -1.93e-25 | 5 | 5: 2.74, 5.91, 9.11, 12.87, ... | 0.753 | 30 of 30 | 2.38e+01 | 8.99e-01 | 3.09e+01 | 3.40e+00 |
| 1e-20 | -2.19e-20 | 6 | 6: 2.58, 5.55, 8.50, 11.48, ... | 0.743 | 30 of 30 | 2.70e+01 | 1.11e+00 | 3.60e+01 | 4.52e+00 |
| 1e-16 | -2.39e-16 | 7 | 7: 2.48, 5.32, 8.15, 11.00, ... | 0.680 | 30 of 30 | 3.01e+01 | 1.39e+00 | 4.15e+01 | 6.09e+00 |
| 1e-12 | -2.56e-12 | 8 | 8: 2.40, 5.16, 7.90, 10.67, ... | 0.645 | 30 of 30 | 3.27e+01 | 1.69e+00 | 4.66e+01 | 7.74e+00 |
| 1e-10 | -2.59e-10 | 8 | 8: 2.38, 5.13, 7.85, 10.61, ... | 0.535 | 24 of 30 | 3.14e+01 | 4.80e-01 | 4.75e+01 | 8.50e+00 |
| 1e-8 | -2.72e-08 | 9 | 9: 2.33, 5.02, 7.68, 10.39, ... | 0.620 | 29 of 30 | 3.53e+01 | 2.03e+00 | 5.08e+01 | 8.60e+00 |
| 1e-6 | -2.77e-06 | 9 | 10: 2.31, 4.97, 7.61, 10.29, ... | 0.535 | 23 of 30 | 3.53e+01 | 2.47e+00 | 5.26e+01 | 9.14e+00 |
| 1e-5 | -2.86e-05 | 10 | 10: 2.27, 4.89, 7.48, 10.11, ... | 0.544 | 24 of 30 | 3.73e+01 | 2.43e+00 | 5.38e+01 | 9.01e+00 |
| 1e-4 | -2.92e-04 | 10 | 10: 2.25, 4.85, 7.41, 10.01, ... | 0.535 | 26 of 30 | 3.75e+01 | 2.31e+00 | 5.33e+01 | 8.65e+00 |
| 1e-3 | -2.94e-03 | 10 | 10: 2.25, 4.83, 7.39, 9.97, ... | 0.463 | 18 of 30 | 3.47e+01 | 7.07e-01 | 5.63e+01 | 1.09e+01 |
| 1e-2 | -2.99e-02 | 11 | 6: 2.23, 4.79, 7.33, 9.88, ... | 0.129 | 17 of 30 | 3.89e+01 | 1.04e+01 | 5.78e+01 | 2.36e+01 |

**A random error of size eta on every prime weight (seed 1), lowest state.**

| eta | eigenvalue | rule F21.1 | false zeros | x_keep | zeta zeros kept below 101.5 | D0, x <= 0.5 | D1, x <= 0.5 | D0, x <= 0.8 | D1, x <= 0.8 |
|---|---|---|---|---|---|---|---|---|---|
| 1e-70 | 3.12e-59 | 0 | 0 | 1.000 | 30 of 30 | 0.00e+00 | 0.00e+00 | 0.00e+00 | 0.00e+00 |
| 1e-62 | 3.12e-59 | 0 | 0 | 1.000 | 30 of 30 | 8.54e-10 | 8.54e-10 | 3.34e-09 | 3.34e-09 |
| 1e-60 | 3.13e-59 | 0 | 0 | 1.000 | 30 of 30 | 8.54e-08 | 8.54e-08 | 3.34e-07 | 3.34e-07 |
| 1e-59 | 3.17e-59 | 0 | 0 | 1.000 | 30 of 30 | 8.54e-07 | 8.54e-07 | 3.34e-06 | 3.34e-06 |
| 1e-58 | 3.55e-59 | 0 | 0 | 1.000 | 30 of 30 | 8.54e-06 | 8.54e-06 | 3.34e-05 | 3.34e-05 |
| 1e-57 | 7.44e-59 | 0 | 0 | 1.000 | 30 of 30 | 8.54e-05 | 8.54e-05 | 3.34e-04 | 3.34e-04 |
| 1e-56 | 4.63e-58 | 0 | 0 | 1.000 | 30 of 30 | 8.54e-04 | 8.54e-04 | 3.34e-03 | 3.34e-03 |
| 1e-54 | 4.31e-56 | 0 | 0 | 0.903 | 30 of 30 | 8.20e-02 | 8.20e-02 | 2.88e-01 | 2.88e-01 |
| 1e-50 | -6.07e-52 | 0 | 1: 4.17i | 0.864 | 30 of 30 | 6.10e+00 | 1.65e-01 | 7.46e+00 | 5.81e-01 |
| 1e-45 | -1.09e-46 | 1 | 2: 2.91i, 22.28 | 0.855 | 30 of 30 | 9.48e+00 | 3.30e-01 | 1.23e+01 | 1.18e+00 |
| 1e-40 | -4.23e-41 | 2 | 2: 1.14, 9.02 | 0.845 | 30 of 30 | 1.31e+01 | 2.53e-01 | 1.56e+01 | 7.98e-01 |
| 1e-35 | -4.40e-36 | 3 | 3: 1.20, 8.91, 14.39 | 0.855 | 30 of 30 | 1.67e+01 | 4.69e-01 | 2.08e+01 | 1.65e+00 |
| 1e-30 | -7.37e-31 | 4 | 4: 1.47, 5.99, 9.23, 18.13 | 0.793 | 30 of 30 | 2.12e+01 | 6.94e-01 | 2.68e+01 | 2.53e+00 |
| 1e-25 | -7.42e-26 | 5 | 4: 1.47, 5.98, 9.23, 18.11 | 0.727 | 30 of 30 | 2.12e+01 | 7.36e-01 | 2.73e+01 | 3.00e+00 |
| 1e-20 | -9.99e-21 | 6 | 6: 1.51, 5.32, 8.16, 9.74, ... | 0.743 | 30 of 30 | 2.83e+01 | 1.13e+00 | 3.74e+01 | 4.71e+00 |
| 1e-16 | -1.02e-16 | 7 | 7: 29.27i, 1.51, 5.30, 8.17, ... | 0.680 | 30 of 30 | 3.07e+01 | 1.39e+00 | 4.19e+01 | 6.05e+00 |
| 1e-12 | -1.10e-12 | 8 | 8: 0.54, 1.81, 5.49, 8.57, ... | 0.645 | 30 of 30 | 3.95e+01 | 1.69e+00 | 5.34e+01 | 7.77e+00 |
| 1e-10 | -1.13e-10 | 8 | 8: 1.46, 3.82, 5.78, 8.75, ... | 0.620 | 29 of 30 | 3.56e+01 | 1.40e+00 | 4.85e+01 | 6.76e+00 |
| 1e-8 | -1.14e-08 | 9 | 9: 1.47, 4.14, 5.93, 8.82, ... | 0.579 | 27 of 30 | 3.67e+01 | 2.07e+00 | 5.22e+01 | 8.51e+00 |
| 1e-6 | -1.14e-06 | 9 | 9: 1.47, 4.18, 5.96, 8.83, ... | 0.579 | 27 of 30 | 3.68e+01 | 2.07e+00 | 5.23e+01 | 8.50e+00 |
| 1e-5 | -1.14e-05 | 10 | 9: 1.47, 4.18, 5.96, 8.83, ... | 0.579 | 27 of 30 | 3.69e+01 | 2.11e+00 | 5.22e+01 | 8.39e+00 |
| 1e-4 | -1.14e-04 | 10 | 9: 1.47, 4.18, 5.96, 8.83, ... | 0.620 | 29 of 30 | 3.72e+01 | 2.44e+00 | 5.20e+01 | 8.88e+00 |
| 1e-3 | -1.15e-03 | 10 | 10: 1.47, 4.18, 5.98, 8.84, ... | 0.463 | 18 of 30 | 3.94e+01 | 1.78e+00 | 5.75e+01 | 9.86e+00 |
| 1e-2 | -1.19e-02 | 11 | 10: 1.47, 4.19, 6.02, 8.86, ... | 0.399 | 14 of 30 | 3.98e+01 | 2.18e+00 | 5.91e+01 | 1.14e+01 |

(Rule F21.1: the number of even states of the exact matrix whose eigenvalue lies below the shift of the lowest eigenvalue, minus 1. A false zero written like "4.17i" lies on the imaginary axis.)

The other two kinds of damage (weights times (1 - eta); random errors with seed 2), lowest state:

| damage | eta | eigenvalue | rule F21.1 | false zeros | x_keep | zeta zeros kept below 101.5 | D0, x <= 0.5 | D1, x <= 0.5 |
|---|---|---|---|---|---|---|---|---|
| times (1 - eta) | 1e-58 | 3.74e-59 | 0 | 0 | 1.000 | 30 of 30 | 1.26e-05 | 1.26e-05 |
| times (1 - eta) | 1e-50 | -7.62e-52 | 0 | 1 | 0.864 | 30 of 30 | 5.94e+00 | 1.65e-01 |
| times (1 - eta) | 1e-30 | -5.29e-31 | 4 | 4 | 0.793 | 30 of 30 | 2.08e+01 | 6.78e-01 |
| times (1 - eta) | 1e-12 | -7.43e-13 | 8 | 8 | 0.645 | 30 of 30 | 3.35e+01 | 1.68e+00 |
| times (1 - eta) | 1e-6 | -7.82e-07 | 9 | 10 | 0.535 | 23 of 30 | 3.68e+01 | 2.46e+00 |
| times (1 - eta) | 1e-3 | -8.12e-04 | 10 | 4 | 0.087 | 14 of 30 | 3.81e+01 | 1.51e+01 |
| random, seed 2 | 1e-58 | 2.60e-59 | 0 | 0 | 1.000 | 30 of 30 | 1.07e-05 | 1.07e-05 |
| random, seed 2 | 1e-50 | -4.06e-51 | 1 | 1 | 0.864 | 30 of 30 | 5.89e+00 | 1.65e-01 |
| random, seed 2 | 1e-30 | -1.15e-30 | 4 | 4 | 0.793 | 30 of 30 | 2.20e+01 | 6.90e-01 |
| random, seed 2 | 1e-12 | -1.54e-12 | 8 | 8 | 0.635 | 30 of 30 | 3.34e+01 | 1.71e+00 |
| random, seed 2 | 1e-6 | -1.59e-06 | 9 | 10 | 0.535 | 23 of 30 | 3.69e+01 | 2.47e+00 |
| random, seed 2 | 1e-3 | -1.67e-03 | 10 | 5 | 0.087 | 14 of 30 | 4.03e+01 | 1.23e+01 |

Answers.

- **Where the law breaks.** Below the break the change of the factor grows in proportion to eta: D0 (x <= 0.8) = 4.9e-09, 4.9e-07, 4.9e-05, 4.9e-03 for eta = 1e-62, 1e-60, 1e-58, 1e-56 (all weights scaled), and 3.3e-03 at 1e-56 for random errors. It passes 0.01 between eta = 1e-56 and 1e-54 for both kinds, that is between 320 and 32016 times the lowest eigenvalue. At eta = 1e-54 it is already 0.68 and 0.29.
- **Compared with eps.** So the lowest state survives errors a few hundred times larger than its own eigenvalue. The first false zero comes later, between eta = 1e-54 and 1e-50, when the eigenvalue shift passes the second even eigenvalue (10^-50.9).
- **Is it still Xi times window factor times a polynomial?** Yes, up to eta = 1e-12. The plain change D0 is large (5.9 at eta = 1e-50, 19.8 at 1e-30, 32.7 at 1e-12, for x <= 0.5), but after dividing by the polynomial of the false zeros only D1 = 0.165, 0.682, 1.686 is left. Over all 42 lowest states with eta <= 1e-12 the rest is 0.022 to 0.214 per false zero (x <= 0.5) and 0.40 to 1.20 per false zero (x <= 0.8). All 30 zeta zeros below 101.5 are kept in every one of them. The damaged lowest state looks like the k-th state of the exact matrix with k = the number of false zeros.
- **Compared with rule F21.1.** Over the same 42 states the number of false zeros is equal to the rule in 37 and within one of it in all 42.
- **The melting.** From eta = 1e-10 on the true zeros go: 24, 23, 18, 17 of 30 kept at eta = 1e-10, 1e-6, 1e-3, 1e-2 (all weights scaled), x_keep falls to 0.129 at 1e-2, and the polynomial picture ends (D1 = 10.4 at x <= 0.5).

## 9. T4: no arithmetic

Reference functions: Riemann's Xi (law with n = 4) and the Gamma factor alone (law with n = 0). H is 0.62 x 4 pi c (101 for c = 13, 156 for c = 20).

| input | c | state | eigenvalue | lowest odd eigenvalue | misfit against the Xi law | against the Gamma law | ln\|F/F(0)\| at x = 0.8 | the law there | best power t^-p (rms) | sign changes between ring points | zeros below H | ring points below H | zeta zeros below H | zeta zeros hit (within 0.05) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| no primes, no pole | 13 | lowest | -2.96e+00 | -1.299e+00 | 57.2 | 67.8 | -7.8 | -65.0 | 1.29 (0.00) | 100% | 41 | 41.3 | 29 | 1 |
| Cramer primes, draw 1 | 13 | lowest | -1.36e+00 | -1.226e+00 | 61.5 | 72.0 | -3.6 | -65.0 | 3.10 (0.76) | 87% | 41 | 41.3 | 29 | 4 |
| Cramer primes, draw 2 | 13 | lowest | -9.08e-01 | -9.239e-01 | 63.1 | 73.6 | -2.0 | -65.0 | 2.36 (1.49) | 69% | 40 | 41.3 | 29 | 0 |
| Cramer primes, draw 3 | 13 | lowest | -1.62e+00 | -1.454e+00 | 59.7 | 70.3 | -5.3 | -65.0 | 1.79 (1.02) | 71% | 40 | 41.3 | 29 | 3 |
| Cramer primes, draw 4 | 13 | lowest | -1.74e+00 | -1.653e+00 | 60.2 | 70.8 | -4.8 | -65.0 | 3.10 (0.81) | 83% | 40 | 41.3 | 29 | 3 |
| Cramer primes, draw 5 | 13 | lowest | -1.02e+00 | -1.128e+00 | 62.3 | 72.8 | -3.0 | -65.0 | 1.93 (1.18) | 62% | 39 | 41.3 | 29 | 0 |
| Cramer primes, draw 6 | 13 | lowest | -7.31e-01 | -7.220e-01 | 56.9 | 67.5 | -8.1 | -65.0 | 2.19 (1.02) | 87% | 41 | 41.3 | 29 | 2 |
| true primes, no pole | 13 | lowest | -5.85e+00 | 1.408e-48 | 58.2 | 68.7 | -6.9 | -65.0 | 1.49 (1.09) | 52% | 41 | 41.3 | 29 | 1 |
| true primes, no pole | 13 | closest | 7.70e-52 | 1.408e-48 | 11.9 | 23.5 | -53.1 | -65.0 | 34.04 (1.36) | 63% | 29 | 41.3 | 29 | 29 |
| no primes, with the pole | 13 | lowest | -8.48e-01 | -1.986e+00 | 59.6 | 70.1 | -5.4 | -65.0 | 1.39 (0.00) | 98% | 40 | 41.3 | 29 | 0 |
| no primes, no pole | 20 | lowest | -3.17e+00 | -1.488e+00 | 95.0 | 107.1 | -8.5 | -101.9 | 1.26 (0.00) | 100% | 74 | 74.3 | 55 | 1 |
| no primes, with the pole | 20 | lowest | -1.03e+00 | -2.639e+00 | 97.3 | 109.4 | -6.2 | -101.9 | 1.35 (0.00) | 99% | 73 | 74.3 | 55 | 1 |

Answers.

- **What is the transform divided by exp(c g + f1)?** Nothing like Xi. With no primes and no pole the lowest even eigenvalue is -2.955 (c = 13) and -3.172 (c = 20). At the last ring point below x = 0.8, ln|F/F(0)| is -7.79 (c = 13) and -8.53 (c = 20). The window factor c g + f1 there is 28.27 and 42.86, so after dividing by it -36.06 and -51.39 are left. Xi itself gives -93.28 and -144.72 there, the Gamma factor alone -103.38 and -158.01. Neither is close.
- **Is any smooth function left playing the role of Xi?** No. F changes sign between 100% of neighbouring ring points and has 41 zeros below height 101, where the plain ring has 41.3 points and zeta has 29 zeros (1 of them hit, which is chance). The size of F falls like a power, t^-1.29 (c = 13) and t^-1.26 (c = 20), not like exp(-pi t / 4).
- **What the eigenvector is instead.** Without primes the matrix is almost diagonal in the ring basis, with diagonal w(t) = Re digamma(1/4 + i t / 2) - ln pi. The eigenvector is then close to 1 / (j (w(t_j) - eigenvalue)): ln|F| changes by 1.72 between x = 0.2 and x = 0.8, and after adding ln j + ln|w(t_j) - eigenvalue| only by 0.14 (no primes, no pole, c = 13; 1.74 and 0.13 at c = 20; 1.86 and 0.11 with the pole at c = 13).
- **Random primes.** Six draws: lowest even eigenvalue -1.74 to -0.73, misfit against the Xi law 57 to 63, zeros below 101: 39 to 41 (ring: 41.3), zeta zeros hit: 0 to 4 of 29.
- **The true primes without the pole** (a surprise). The lowest even eigenvalue is -5.851 and that state is ring-like as above. But the even state closest to zero has eigenvalue 7.70e-52, has the sign of Xi at 53 of 53 ring points, and hits 29 of the 29 zeta zeros below 101. Against the zeta ground state it keeps all zeros up to x = 0.864 and has exactly one false zero, at t = 0.50000000 i. That is s = 0 and s = 1, the place of the missing pole. After dividing by that one factor the rest is D1 = 0.165 (x <= 0.5) and 0.582 (x <= 0.8), the same as for the first higher state of the zeta matrix (table in section 8).

**What is "box" and what is "primes".**

- Box (window): the ring points 2 pi j / L; the ring-like zeros when there is no arithmetic; the reciprocal-symbol shape of the state without primes; and the curve exp(d g + f1), whenever a state with an eigenvalue near zero exists.
- Primes (arithmetic): whether such a nearly-null state exists at all, and which function it carries (Xi for the true primes, the fake's own Lambda with its off-line zeros for the fake). With no primes or random primes there is no such state and the curve does not appear.

## 10. T5: one number per case

The number: largest |PHI - (d g + f1_n)| over the ring points with 0 < x <= 0.8, with the predicted n. The full list (144 rows) is in appendix A. By class:

| class | cases | misfit, x <= 0.8 | misfit / d | misfit, x <= 0.5 |
|---|---|---|---|---|
| true L-functions, d >= 5 (zeta: c >= 5) | 20 | 0.090 to 0.236 | 0.0078 to 0.0471 | 0.022 to 0.058 |
| true L-functions, d < 5 | 6 | 0.106 to 0.381 | 0.0266 to 0.1903 | 0.018 to 0.042 |
| fake zeta, form positive, c = 25 to 28 | 4 | 0.069 to 0.163 | 0.0138 to 0.0313 | 0.022 to 0.038 |
| fake zeta, next to the sign change, c = 29 to 34 (lowest state up to 31, then closest) | 8 | 0.011 to 2.750 | 0.0018 to 0.4297 | 0.004 to 2.750 |
| fake zeta, form negative, closest state, c = 35 to 80 | 7 | 0.019 to 0.144 | 0.0026 to 0.0180 | 0.004 to 0.036 |
| fake zeta, form negative, lowest state, c = 32 to 80 | 10 | 7.152 to 88.385 | 1.1176 to 6.0783 | 6.589 to 64.796 |
| family, c = 56, form positive (t = 0, 1/100, -1/100, 1/10, 1/4, 1/2) | 6 | 0.148 to 0.162 | 0.0185 to 0.0203 | 0.037 to 0.041 |
| family, c = 56, form negative, closest state (t = -1/20, 2, inf) | 3 | 0.013 to 0.170 | 0.0016 to 0.0213 | 0.003 to 0.043 |
| family, c = 56, t = 1 (just after its sign change), closest state | 1 | 1.389 | 0.1737 | 0.213 |
| family, c = 35, form positive (t = 0, 1/100, -1/100, 1/10, 1/4, 1/2, 1) | 7 | 0.119 to 0.306 | 0.0239 to 0.0612 | 0.024 to 0.048 |
| family, c = 35, form negative, closest state (t = -1/20, 2, inf) | 3 | 0.073 to 3.017 | 0.0147 to 0.6034 | 0.023 to 1.384 |
| damaged zeta, eta <= 1e-56, lowest state | 14 | 0.157 to 0.166 | 0.0121 to 0.0127 | 0.040 to 0.042 |
| damaged zeta, eta = 1e-54, lowest state | 2 | 0.451 to 0.513 | 0.0347 to 0.0395 | 0.093 to 0.123 |
| damaged zeta, eta >= 1e-50, lowest state (plain law, no polynomial) | 32 | 7.438 to 59.231 | 0.5721 to 4.5563 | 5.951 to 39.825 |
| no arithmetic, lowest state, against Xi | 11 | 56.911 to 97.342 | 4.3778 to 4.8671 | 36.007 to 66.978 |

In the units of experiment 24 (misfit divided by c, for zeta): 0.0109 at c = 13 and 0.0078 at c = 20 with the predicted n = 4, and 0.0011 and 0.0003 with the fitted n. The brief quotes 0.00032 x c for experiment 24 at leading order; that number was for the limit of large c, and the numbers here are at finite c and N = 240, with the extra factor still in.

## 11. What passed, what failed, and the surprises

Passed (the law holds to the accuracy this code reaches for true L-functions):

- fake zeta, form positive, c = 25 to 28: misfit 0.069 to 0.163;
- fake zeta, form negative, state closest to zero, c = 35 to 80: misfit 0.019 to 0.144, all signs right, all zeros on the line found, off-line zeros found;
- family at c = 56, all members with a positive form, and t = -1/20: the factor of the true member within 0.014;
- damaged zeta up to eta = 1e-56: unchanged; up to 1e-12: Xi times window factor times polynomial.

Passed only roughly:

- family at c = 56, t = 2 and t = infinity, closest state: within 0.26 and 0.15 of the true member's factor;
- everything at d of 5 or less for x between 0.5 and 0.8 (family at c = 35; fake zeta at c = 10 to 20): the last zeros below the edge are not yet in place.

Failed:

- the lowest state of every negative form (misfit 7 to 88 for the fake zeta, 9 to 43 for the family);
- next to a sign change: fake zeta at c = 30.5 to 34 (misfit 0.18 to 2.75, closest state), family t = 1 at c = 56 (1.39), family t = 2 at c = 35 (3.02);
- the plain law for damaged zeta from eta = 1e-54 on (misfit 0.51 at 1e-54, 7.4 at 1e-50);
- every input without arithmetic (misfit 57 to 97);
- the correction f1 with the predicted n, as an exact statement: it misses by about 0.1 for true and fake inputs alike (section 5). This is not a failure of the fake; it is the known extra factor.

Surprises:

1. After the sign change the law does not die, it moves to another state: the even state closest to zero. Its eigenvalue is as small as that of a true L-function at the same d (10^-38.78 against 10^-38.66 at d = 8; 10^-81.80 against 10^-81.71 at d = 16).
2. That state carries the zeros off the line as complex zeros of F, and the off-line pair comes in through the upper edge before its height is inside the range (table in section 6).
3. At the sign change the failure has a clean form: one false zero, and in the lowest state all signs turned over (c = 32: 0 of 35 right).
4. The fitted n is not a sharp number at these sizes, even for a true character (1.77 to 2.28 at fixed N; falling with N). So this experiment cannot say whether the fake has "the same n" to better than about 0.5.
5. The true primes without the pole still have a nearly-null even state (7.70e-52), with one false zero exactly at s = 0 and s = 1.
6. Without primes the state is the reciprocal of the archimedean symbol (section 9).
7. The higher states of the exact zeta matrix are Xi times window factor times a polynomial with k false zeros, and a damaged lowest state looks like one of them.
8. A note on FINDINGS F21.5 ("with no primes at all the lowest energy is -1.98"): this is the lowest ODD eigenvalue (-1.986 here, with the pole). The lowest EVEN eigenvalue is -0.848 with the pole and -2.955 without it. No conflict, but the two should not be mixed up.

## 12. Limits

- Numbers only. High precision, residuals of the eigenpairs checked, precision doubled in four cases, but no certified enclosures and no proofs.
- Matrix size N <= 240. The factor is not converged in N at the level of about 0.02 (0.06 for the pure fake member of the family), and the fitted n drifts with N. Larger matrices were not run.
- Small sizes: d from 2 to 16 for the characters and the fakes, c up to 20 for zeta. Only ring points, only x <= 0.8.
- One fake zeta (Davenport-Heilbronn) and one family (modulus 7), the family at two cut-offs only. Other fakes may behave differently.
- "The state closest to zero" is picked by its eigenvalue alone. Next to a sign change two states compete and neither follows the law; how wide this zone is was only mapped for the fake zeta (c = 30.5 to 34).
- The test of f1 is weak: for true L-functions (d >= 5) the fitted n is above the predicted n by 0.77 to 2.19 in this code, so a fake can only be compared with a true function, not with the formula.
- The differences between the fake's factor and the true character's factor (0.010 to 0.148 for d >= 5) are larger than between two true functions (0.002 to 0.030) in most rows. Whether this is a real small difference or an effect of the cut-off not being the same number (c = 5 d for the fake, 4 d for the character) was not settled.
- T3: one cut-off (c = 13, N = 160), two random seeds, four kinds of damage. T4: six Cramer draws at c = 13, one size.
- The true zeros of the fake zeta were taken from `results/exp4/zeros/dh.json`; those of the family were found by sign changes on the line and Newton steps off it. A missed true zero would show up as an "extra" zero of F; none was seen in the good regimes.
- No literature check was done for anything in this report.

## 13. The figure

`results/exp30/fig1_window_or_primes.png`, six panels.

- (a) What is left of the factor after the main curve d g(x): zeta, an even and an odd true character, and the fake zeta at d = 6, with the curves f1 for n = 0, 1, 4.
- (b) Family at modulus 7: largest difference between the factor of member t and that of the true member, for both cut-offs. Filled marks: form positive. Open marks: form negative, state closest to zero.
- (c) Fake zeta with a negative form, state closest to zero: what is left after d g + f1 (n = 1) against the height, for c = 40, 50, 60, 80. The dotted line is the height of the first zero off the line.
- (d) Damaged primes: largest change of ln|F| (x <= 0.5) against the size of the error, before and after dividing out the false zeros. A change of exactly zero is drawn at 1e-14.
- (e) Number of false zeros against the size of the error, with the rule F21.1.
- (f) ln|F(t_j)/F(0)| for zeta, for the true primes without the pole (state closest to zero), for no primes, and for random primes; the dashed line is the law.

## Appendix A: one number per case (T5, full list)

Misfit = largest |PHI - (d g + f1_n)|, 0 < x <= 0.8, natural-log units. For T3 and T4 the reference function is Xi.

| case | d | n | eigenvalue (sign, log10) | misfit | misfit / d | misfit, x <= 0.5 | away from the zeros | fitted n | misfit, fitted n |
|---|---|---|---|---|---|---|---|---|---|
| control chi3, c = 12 | 4 | 1 | + -17.24 | 0.1064 | 0.02660 | 0.0249 | 0.1064 | 2.07 | 0.0081 |
| control chi3, c = 18 | 6 | 1 | + -27.79 | 0.0929 | 0.01548 | 0.0234 | 0.0929 | 1.80 | 0.0104 |
| control chi4, c = 8 | 2 | 1 | + -7.01 | 0.3806 | 0.19028 | 0.0417 | 0.0862 | 4.42 | 0.0952 |
| control chi4, c = 12 | 3 | 1 | + -12.12 | 0.1281 | 0.04271 | 0.0181 | 0.1281 | 2.06 | 0.0344 |
| control chi4, c = 16 | 4 | 1 | + -17.33 | 0.1776 | 0.04441 | 0.0314 | 0.0623 | 1.21 | 0.1980 |
| control chi4, c = 20 | 5 | 1 | + -22.68 | 0.0916 | 0.01832 | 0.0217 | 0.0916 | 1.83 | 0.0094 |
| control chi4, c = 104/5 | 5.2 | 1 | + -23.73 | 0.1146 | 0.02204 | 0.0258 | 0.0633 | 1.94 | 0.0244 |
| control chi4, c = 108/5 | 5.4 | 1 | + -24.79 | 0.1476 | 0.02734 | 0.0351 | 0.1476 | 2.28 | 0.0138 |
| control chi4, c = 112/5 | 5.6 | 1 | + -25.83 | 0.1161 | 0.02074 | 0.0259 | 0.1161 | 1.97 | 0.0175 |
| control chi4, c = 116/5 | 5.8 | 1 | + -26.88 | 0.1325 | 0.02285 | 0.0265 | 0.1043 | 1.97 | 0.0258 |
| control chi4, c = 24 | 6 | 1 | + -27.96 | 0.0952 | 0.01587 | 0.0222 | 0.0952 | 1.77 | 0.0140 |
| control chi4, c = 28 | 7 | 1 | + -33.28 | 0.1186 | 0.01695 | 0.0295 | 0.1186 | 1.98 | 0.0117 |
| control chi4, c = 144/5 | 7.2 | 1 | + -34.41 | 0.0904 | 0.01256 | 0.0238 | 0.0904 | 1.77 | 0.0086 |
| control chi4, c = 152/5 | 7.6 | 1 | + -36.50 | 0.1005 | 0.01323 | 0.0236 | 0.1005 | 1.84 | 0.0105 |
| control chi4, c = 32 | 8 | 1 | + -38.66 | 0.1111 | 0.01389 | 0.0277 | 0.1111 | 1.93 | 0.0098 |
| control chi4, c = 40 | 10 | 1 | + -49.40 | 0.1419 | 0.01419 | 0.0348 | 0.1419 | 2.17 | 0.0116 |
| control chi4, c = 48 | 12 | 1 | + -60.13 | 0.1065 | 0.00888 | 0.0278 | 0.1065 | 1.89 | 0.0086 |
| control chi4, c = 64 | 16 | 1 | + -81.71 | 0.1340 | 0.00837 | 0.0370 | 0.1251 | 2.15 | 0.0072 |
| control chi5, c = 10 | 2 | 0 | + -8.48 | 0.1395 | 0.06974 | 0.0230 | 0.1395 | 1.25 | 0.0194 |
| control chi5, c = 20 | 4 | 0 | + -19.11 | 0.1197 | 0.02993 | 0.0223 | 0.1197 | 0.99 | 0.0121 |
| control chi5, c = 30 | 6 | 0 | + -29.98 | 0.1227 | 0.02045 | 0.0347 | 0.1227 | 1.11 | 0.0064 |
| control chi5, c = 40 | 8 | 0 | + -40.72 | 0.1144 | 0.01431 | 0.0291 | 0.1144 | 0.95 | 0.0103 |
| control zeta, c = 5 | 5 | 4 | + -17.03 | 0.2356 | 0.04713 | 0.0581 | 0.2356 | 6.19 | 0.0358 |
| control zeta, c = 8 | 8 | 4 | + -32.37 | 0.2171 | 0.02714 | 0.0493 | 0.2171 | 5.84 | 0.0259 |
| control zeta, c = 13 | 13 | 4 | + -58.55 | 0.1418 | 0.01091 | 0.0352 | 0.1418 | 5.17 | 0.0143 |
| control zeta, c = 20 | 20 | 4 | + -95.87 | 0.1565 | 0.00782 | 0.0440 | 0.1565 | 5.38 | 0.0069 |
| Davenport-Heilbronn, c = 10.00, lowest | 2 | 1 | + -7.09 | 0.4717 | 0.23583 | 0.0459 | 0.1650 | 4.82 | 0.1043 |
| Davenport-Heilbronn, c = 15.00, lowest | 3 | 1 | + -12.42 | 0.1558 | 0.05194 | 0.0317 | 0.0771 | 2.31 | 0.0390 |
| Davenport-Heilbronn, c = 20.00, lowest | 4 | 1 | + -17.45 | 0.3695 | 0.09237 | 0.0221 | 0.3695 | 2.75 | 0.1798 |
| Davenport-Heilbronn, c = 25.00, lowest | 5 | 1 | + -22.89 | 0.0688 | 0.01377 | 0.0217 | 0.0688 | 1.65 | 0.0027 |
| Davenport-Heilbronn, c = 26.00, lowest | 5.2 | 1 | + -23.90 | 0.1628 | 0.03131 | 0.0382 | 0.1628 | 2.40 | 0.0158 |
| Davenport-Heilbronn, c = 27.00, lowest | 5.4 | 1 | + -24.96 | 0.1046 | 0.01936 | 0.0223 | 0.1046 | 1.84 | 0.0156 |
| Davenport-Heilbronn, c = 28.00, lowest | 5.6 | 1 | + -26.23 | 0.1082 | 0.01932 | 0.0301 | 0.0939 | 1.99 | 0.0068 |
| Davenport-Heilbronn, c = 29.00, lowest | 5.8 | 1 | + -27.20 | 0.2810 | 0.04846 | 0.0714 | 0.2810 | 3.39 | 0.0207 |
| Davenport-Heilbronn, c = 30.00, lowest | 6 | 1 | + -28.05 | 0.0106 | 0.00177 | 0.0040 | 0.0106 | 0.89 | 0.0056 |
| Davenport-Heilbronn, c = 30.50, lowest | 6.1 | 1 | + -29.12 | 0.3584 | 0.05875 | 0.0501 | 0.3584 | -1.50 | 0.0885 |
| Davenport-Heilbronn, c = 30.75, lowest = closest | 6.15 | 1 | - -29.34 | 0.4245 | 0.06902 | 0.0574 | 0.4245 | -1.85 | 0.1256 |
| Davenport-Heilbronn, c = 31.00, lowest = closest | 6.2 | 1 | - -29.11 | 0.5122 | 0.08261 | 0.0388 | 0.5122 | -1.81 | 0.2006 |
| Davenport-Heilbronn, c = 32.00, lowest | 6.4 | 1 | - -23.59 | 7.1524 | 1.11756 | 6.5892 | 7.1524 | 109.30 | 4.7461 |
| Davenport-Heilbronn, c = 32.00, closest | 6.4 | 1 | + -28.27 | 2.7501 | 0.42970 | 2.7501 | 2.7501 | 10.83 | 2.8971 |
| Davenport-Heilbronn, c = 33.00, lowest | 6.6 | 1 | - -22.68 | 8.4293 | 1.27717 | 6.7887 | 7.3230 | 116.15 | 4.6954 |
| Davenport-Heilbronn, c = 33.00, closest | 6.6 | 1 | + -30.76 | 0.4266 | 0.06463 | 0.1035 | 0.3385 | -2.47 | 0.0672 |
| Davenport-Heilbronn, c = 34.00, lowest | 6.8 | 1 | - -17.72 | 16.3661 | 2.40678 | 11.3784 | 16.3661 | 200.04 | 7.2586 |
| Davenport-Heilbronn, c = 34.00, closest | 6.8 | 1 | + -32.12 | 0.1797 | 0.02642 | 0.0384 | 0.1797 | -0.51 | 0.0161 |
| Davenport-Heilbronn, c = 35.00, lowest | 7 | 1 | - -10.37 | 29.7915 | 4.25593 | 19.7054 | 26.1014 | 370.43 | 10.8382 |
| Davenport-Heilbronn, c = 35.00, closest | 7 | 1 | + -33.34 | 0.0407 | 0.00582 | 0.0043 | 0.0407 | 0.75 | 0.0291 |
| Davenport-Heilbronn, c = 36.00, lowest | 7.2 | 1 | - -9.19 | 30.6868 | 4.26206 | 21.1804 | 28.6647 | 388.28 | 13.6725 |
| Davenport-Heilbronn, c = 36.00, closest | 7.2 | 1 | + -34.44 | 0.0190 | 0.00264 | 0.0099 | 0.0183 | 1.22 | 0.0067 |
| Davenport-Heilbronn, c = 38.00, lowest | 7.6 | 1 | - -3.83 | 38.0516 | 5.00680 | 25.8343 | 34.4339 | 478.26 | 14.3665 |
| Davenport-Heilbronn, c = 38.00, closest | 7.6 | 1 | + -36.69 | 0.0421 | 0.00554 | 0.0159 | 0.0375 | 1.43 | 0.0051 |
| Davenport-Heilbronn, c = 40.00, lowest | 8 | 1 | - -1.59 | 41.9600 | 5.24500 | 28.8997 | 41.9600 | 532.12 | 16.4883 |
| Davenport-Heilbronn, c = 40.00, closest | 8 | 1 | + -38.78 | 0.1438 | 0.01797 | 0.0363 | 0.1438 | 2.20 | 0.0113 |
| Davenport-Heilbronn, c = 50.00, lowest | 10 | 1 | - -0.34 | 60.7833 | 6.07833 | 37.5629 | 53.2369 | 736.03 | 25.2404 |
| Davenport-Heilbronn, c = 50.00, closest | 10 | 1 | + -49.52 | 0.0729 | 0.00729 | 0.0230 | 0.0596 | 1.65 | 0.0057 |
| Davenport-Heilbronn, c = 60.00, lowest | 12 | 1 | - -0.02 | 67.3229 | 5.61024 | 48.9134 | 65.6890 | 898.81 | 32.5524 |
| Davenport-Heilbronn, c = 60.00, closest | 12 | 1 | + -60.38 | 0.1276 | 0.01064 | 0.0339 | 0.1276 | 2.08 | 0.0102 |
| Davenport-Heilbronn, c = 80.00, lowest | 16 | 1 | - 0.10 | 88.3851 | 5.52407 | 64.7958 | 87.2145 | 1169.02 | 42.4807 |
| Davenport-Heilbronn, c = 80.00, closest | 16 | 1 | + -81.80 | 0.0930 | 0.00581 | 0.0234 | 0.0930 | 1.76 | 0.0088 |
| family mod 7, t = 0, c = 35, lowest = closest | 5 | 1 | + -23.05 | 0.1821 | 0.03642 | 0.0271 | 0.1273 | 2.20 | 0.0544 |
| family mod 7, t = 1/100, c = 35, lowest = closest | 5 | 1 | + -23.04 | 0.1530 | 0.03060 | 0.0259 | 0.1135 | 2.08 | 0.0381 |
| family mod 7, t = -1/100, c = 35, lowest = closest | 5 | 1 | + -23.07 | 0.3060 | 0.06120 | 0.0326 | 0.1889 | 2.73 | 0.1222 |
| family mod 7, t = -1/20, c = 35, lowest | 5 | 1 | - -4.91 | 22.0933 | 4.41866 | 14.7113 | 22.0933 | 281.04 | 7.9109 |
| family mod 7, t = -1/20, c = 35, closest | 5 | 1 | + -23.09 | 0.0735 | 0.01469 | 0.0232 | 0.0735 | 1.74 | 0.0109 |
| family mod 7, t = 1/10, c = 35, lowest = closest | 5 | 1 | + -23.00 | 0.1194 | 0.02389 | 0.0243 | 0.0994 | 1.95 | 0.0184 |
| family mod 7, t = 1/4, c = 35, lowest = closest | 5 | 1 | + -22.96 | 0.1232 | 0.02465 | 0.0252 | 0.1057 | 2.00 | 0.0170 |
| family mod 7, t = 1/2, c = 35, lowest = closest | 5 | 1 | + -22.94 | 0.1474 | 0.02948 | 0.0294 | 0.1282 | 2.19 | 0.0202 |
| family mod 7, t = 1, c = 35, lowest = closest | 5 | 1 | + -22.98 | 0.2464 | 0.04929 | 0.0481 | 0.2139 | 2.97 | 0.0368 |
| family mod 7, t = 2, c = 35, lowest | 5 | 1 | - -1.35 | 27.2332 | 5.44663 | 20.2759 | 23.0017 | 345.37 | 13.9243 |
| family mod 7, t = 2, c = 35, closest | 5 | 1 | - -21.63 | 3.0168 | 0.60337 | 1.3838 | 2.1375 | 33.79 | 0.4762 |
| family mod 7, t = inf, c = 35, lowest | 5 | 1 | - 0.38 | 28.8325 | 5.76649 | 19.9309 | 28.1706 | 366.76 | 11.1150 |
| family mod 7, t = inf, c = 35, closest | 5 | 1 | + -22.74 | 1.1558 | 0.23117 | 0.0387 | 1.1558 | -2.47 | 0.7866 |
| family mod 7, t = 0, c = 56, lowest = closest | 8 | 1 | + -39.00 | 0.1600 | 0.02000 | 0.0407 | 0.1498 | 2.34 | 0.0144 |
| family mod 7, t = 1/100, c = 56, lowest = closest | 8 | 1 | + -38.99 | 0.1568 | 0.01960 | 0.0404 | 0.1488 | 2.33 | 0.0126 |
| family mod 7, t = -1/100, c = 56, lowest = closest | 8 | 1 | + -39.00 | 0.1621 | 0.02026 | 0.0411 | 0.1509 | 2.36 | 0.0153 |
| family mod 7, t = -1/20, c = 56, lowest | 8 | 1 | - -0.32 | 42.7030 | 5.33788 | 33.8316 | 42.1359 | 582.42 | 21.0745 |
| family mod 7, t = -1/20, c = 56, closest | 8 | 1 | + -39.04 | 0.1700 | 0.02125 | 0.0430 | 0.1571 | 2.42 | 0.0168 |
| family mod 7, t = 1/10, c = 56, lowest = closest | 8 | 1 | + -38.95 | 0.1556 | 0.01945 | 0.0383 | 0.1419 | 2.28 | 0.0176 |
| family mod 7, t = 1/4, c = 56, lowest = closest | 8 | 1 | + -38.92 | 0.1482 | 0.01853 | 0.0367 | 0.1359 | 2.22 | 0.0161 |
| family mod 7, t = 1/2, c = 56, lowest = closest | 8 | 1 | + -38.92 | 0.1597 | 0.01997 | 0.0408 | 0.1362 | 2.34 | 0.0149 |
| family mod 7, t = 1, c = 56, lowest | 8 | 1 | - -31.17 | 8.8776 | 1.10970 | 7.5211 | 8.8776 | 129.62 | 5.0435 |
| family mod 7, t = 1, c = 56, closest | 8 | 1 | + -38.52 | 1.3894 | 0.17368 | 0.2129 | 1.3894 | -8.28 | 0.3854 |
| family mod 7, t = 2, c = 56, lowest | 8 | 1 | - -1.11 | 42.0906 | 5.26132 | 29.8219 | 40.1523 | 544.13 | 18.6339 |
| family mod 7, t = 2, c = 56, closest | 8 | 1 | - -39.46 | 0.1031 | 0.01289 | 0.0121 | 0.1031 | 0.32 | 0.0297 |
| family mod 7, t = inf, c = 56, lowest | 8 | 1 | - 0.50 | 42.0439 | 5.25548 | 31.7058 | 42.0439 | 556.66 | 20.6707 |
| family mod 7, t = inf, c = 56, closest | 8 | 1 | + -38.64 | 0.0127 | 0.00159 | 0.0033 | 0.0127 | 1.01 | 0.0121 |
| damaged zeta (weights x (1 + eta)), eta = 1e-70, lowest | 13 | 4 | + -58.51 | 0.1623 | 0.01249 | 0.0409 | 0.1623 | 5.34 | 0.0153 |
| damaged zeta (weights x (1 + eta)), eta = 1e-62, lowest | 13 | 4 | + -58.51 | 0.1623 | 0.01249 | 0.0409 | 0.1623 | 5.34 | 0.0153 |
| damaged zeta (weights x (1 + eta)), eta = 1e-60, lowest | 13 | 4 | + -58.51 | 0.1623 | 0.01249 | 0.0409 | 0.1623 | 5.34 | 0.0153 |
| damaged zeta (weights x (1 + eta)), eta = 1e-59, lowest | 13 | 4 | + -58.51 | 0.1623 | 0.01249 | 0.0409 | 0.1623 | 5.34 | 0.0153 |
| damaged zeta (weights x (1 + eta)), eta = 1e-58, lowest | 13 | 4 | + -58.60 | 0.1623 | 0.01248 | 0.0409 | 0.1623 | 5.34 | 0.0152 |
| damaged zeta (weights x (1 + eta)), eta = 1e-57, lowest | 13 | 4 | - -58.52 | 0.1619 | 0.01245 | 0.0408 | 0.1619 | 5.34 | 0.0152 |
| damaged zeta (weights x (1 + eta)), eta = 1e-56, lowest | 13 | 4 | - -57.23 | 0.1574 | 0.01211 | 0.0397 | 0.1574 | 5.30 | 0.0148 |
| damaged zeta (weights x (1 + eta)), eta = 1e-54, lowest | 13 | 4 | - -55.21 | 0.5135 | 0.03950 | 0.0933 | 0.5135 | 0.30 | 0.1086 |
| damaged zeta (weights x (1 + eta)), eta = 1e-50, lowest | 13 | 4 | - -50.31 | 7.4378 | 0.57214 | 5.9506 | 7.4378 | 107.30 | 3.8631 |
| damaged zeta (weights x (1 + eta)), eta = 1e-45, lowest | 13 | 4 | - -45.23 | 11.1963 | 0.86126 | 8.2557 | 11.1963 | 152.08 | 5.0046 |
| damaged zeta (weights x (1 + eta)), eta = 1e-40, lowest | 13 | 4 | - -40.00 | 12.9646 | 0.99728 | 10.8429 | 12.9646 | 179.95 | 6.7928 |
| damaged zeta (weights x (1 + eta)), eta = 1e-35, lowest | 13 | 4 | - -34.86 | 20.0974 | 1.54595 | 15.9049 | 20.0974 | 281.31 | 10.2410 |
| damaged zeta (weights x (1 + eta)), eta = 1e-30, lowest | 13 | 4 | - -29.78 | 25.6072 | 1.96978 | 19.8548 | 25.6072 | 353.19 | 12.5960 |
| damaged zeta (weights x (1 + eta)), eta = 1e-25, lowest | 13 | 4 | - -24.72 | 31.0526 | 2.38866 | 23.8348 | 31.0098 | 425.99 | 15.1570 |
| damaged zeta (weights x (1 + eta)), eta = 1e-20, lowest | 13 | 4 | - -19.66 | 36.1438 | 2.78030 | 27.0554 | 34.9904 | 485.41 | 18.4397 |
| damaged zeta (weights x (1 + eta)), eta = 1e-16, lowest | 13 | 4 | - -15.62 | 41.6500 | 3.20385 | 30.1408 | 41.6500 | 547.87 | 17.8510 |
| damaged zeta (weights x (1 + eta)), eta = 1e-12, lowest | 13 | 4 | - -11.59 | 46.7423 | 3.59556 | 32.7125 | 46.7423 | 603.21 | 18.8135 |
| damaged zeta (weights x (1 + eta)), eta = 1e-10, lowest | 13 | 4 | - -9.59 | 47.6947 | 3.66883 | 31.4569 | 47.6947 | 601.42 | 17.6651 |
| damaged zeta (weights x (1 + eta)), eta = 1e-8, lowest | 13 | 4 | - -7.57 | 50.9363 | 3.91817 | 35.3322 | 50.9363 | 655.25 | 20.3126 |
| damaged zeta (weights x (1 + eta)), eta = 1e-6, lowest | 13 | 4 | - -5.56 | 52.8072 | 4.06209 | 35.3537 | 52.8072 | 673.06 | 20.3909 |
| damaged zeta (weights x (1 + eta)), eta = 1e-5, lowest | 13 | 4 | - -4.54 | 53.9476 | 4.14981 | 37.3306 | 53.9476 | 698.02 | 21.9805 |
| damaged zeta (weights x (1 + eta)), eta = 1e-4, lowest | 13 | 4 | - -3.54 | 53.4101 | 4.10847 | 37.5624 | 53.2532 | 695.22 | 25.8426 |
| damaged zeta (weights x (1 + eta)), eta = 1e-3, lowest | 13 | 4 | - -2.53 | 56.4195 | 4.33996 | 34.7390 | 56.4195 | 716.02 | 21.4777 |
| damaged zeta (weights x (1 + eta)), eta = 1e-2, lowest | 13 | 4 | - -1.52 | 57.9981 | 4.46139 | 38.9305 | 57.9981 | 740.32 | 22.5576 |
| damaged zeta (random errors), eta = 1e-70, lowest | 13 | 4 | + -58.51 | 0.1623 | 0.01249 | 0.0409 | 0.1623 | 5.34 | 0.0153 |
| damaged zeta (random errors), eta = 1e-62, lowest | 13 | 4 | + -58.51 | 0.1623 | 0.01249 | 0.0409 | 0.1623 | 5.34 | 0.0153 |
| damaged zeta (random errors), eta = 1e-60, lowest | 13 | 4 | + -58.50 | 0.1623 | 0.01249 | 0.0409 | 0.1623 | 5.34 | 0.0153 |
| damaged zeta (random errors), eta = 1e-59, lowest | 13 | 4 | + -58.50 | 0.1624 | 0.01249 | 0.0409 | 0.1624 | 5.34 | 0.0153 |
| damaged zeta (random errors), eta = 1e-58, lowest | 13 | 4 | + -58.45 | 0.1624 | 0.01249 | 0.0409 | 0.1624 | 5.34 | 0.0153 |
| damaged zeta (random errors), eta = 1e-57, lowest | 13 | 4 | + -58.13 | 0.1627 | 0.01251 | 0.0410 | 0.1627 | 5.35 | 0.0153 |
| damaged zeta (random errors), eta = 1e-56, lowest | 13 | 4 | + -57.33 | 0.1657 | 0.01275 | 0.0418 | 0.1657 | 5.37 | 0.0155 |
| damaged zeta (random errors), eta = 1e-54, lowest | 13 | 4 | + -55.37 | 0.4507 | 0.03467 | 0.1229 | 0.4507 | 7.87 | 0.0269 |
| damaged zeta (random errors), eta = 1e-50, lowest | 13 | 4 | - -51.22 | 7.6225 | 0.58635 | 6.1393 | 7.6225 | 110.30 | 4.0066 |
| damaged zeta (random errors), eta = 1e-45, lowest | 13 | 4 | - -45.96 | 12.4271 | 0.95593 | 9.5170 | 12.4271 | 172.06 | 5.9595 |
| damaged zeta (random errors), eta = 1e-40, lowest | 13 | 4 | - -40.37 | 15.7596 | 1.21228 | 13.1905 | 15.7596 | 228.80 | 8.8347 |
| damaged zeta (random errors), eta = 1e-35, lowest | 13 | 4 | - -35.36 | 20.9224 | 1.60941 | 16.7474 | 20.9224 | 294.52 | 10.8618 |
| damaged zeta (random errors), eta = 1e-30, lowest | 13 | 4 | - -30.13 | 27.0026 | 2.07712 | 21.2106 | 27.0026 | 375.02 | 13.5881 |
| damaged zeta (random errors), eta = 1e-25, lowest | 13 | 4 | - -25.13 | 27.4777 | 2.11367 | 21.2555 | 27.4777 | 371.09 | 12.6837 |
| damaged zeta (random errors), eta = 1e-20, lowest | 13 | 4 | - -20.00 | 37.5989 | 2.89222 | 28.3269 | 36.3322 | 505.95 | 19.7079 |
| damaged zeta (random errors), eta = 1e-16, lowest | 13 | 4 | - -15.99 | 42.0797 | 3.23690 | 30.7475 | 42.0797 | 557.28 | 18.4511 |
| damaged zeta (random errors), eta = 1e-12, lowest | 13 | 4 | - -11.96 | 53.5931 | 4.12254 | 39.5143 | 53.5931 | 711.79 | 23.8419 |
| damaged zeta (random errors), eta = 1e-10, lowest | 13 | 4 | - -9.95 | 48.6930 | 3.74562 | 35.6721 | 48.1627 | 642.42 | 23.5034 |
| damaged zeta (random errors), eta = 1e-8, lowest | 13 | 4 | - -7.94 | 52.3639 | 4.02799 | 36.6964 | 52.3639 | 677.81 | 21.3529 |
| damaged zeta (random errors), eta = 1e-6, lowest | 13 | 4 | - -5.94 | 52.4706 | 4.03620 | 36.8573 | 52.4706 | 680.12 | 21.4994 |
| damaged zeta (random errors), eta = 1e-5, lowest | 13 | 4 | - -4.94 | 52.3622 | 4.02786 | 36.8946 | 52.3622 | 679.31 | 21.5196 |
| damaged zeta (random errors), eta = 1e-4, lowest | 13 | 4 | - -3.94 | 52.1289 | 4.00991 | 37.2236 | 52.1080 | 687.25 | 23.9806 |
| damaged zeta (random errors), eta = 1e-3, lowest | 13 | 4 | - -2.94 | 57.6785 | 4.43681 | 39.4412 | 57.6785 | 739.89 | 22.8305 |
| damaged zeta (random errors), eta = 1e-2, lowest | 13 | 4 | - -1.93 | 59.2313 | 4.55626 | 39.8246 | 59.2313 | 760.88 | 23.5746 |
| no arithmetic: arch_only, c = 13, lowest (against Xi) | 13 | 4 | - 0.47 | 57.2161 | 4.40124 | 36.0068 | 57.2161 | 716.44 | 20.7273 |
| no arithmetic: cramer_s1, c = 13, lowest (against Xi) | 13 | 4 | - 0.13 | 61.4560 | 4.72738 | 41.6016 | 61.4560 | 781.81 | 23.6389 |
| no arithmetic: cramer_s2, c = 13, lowest (against Xi) | 13 | 4 | - -0.04 | 63.0538 | 4.85029 | 41.6130 | 63.0538 | 803.36 | 24.3992 |
| no arithmetic: cramer_s3, c = 13, lowest (against Xi) | 13 | 4 | - 0.21 | 59.7114 | 4.59319 | 40.4494 | 59.7114 | 765.78 | 23.6304 |
| no arithmetic: cramer_s4, c = 13, lowest (against Xi) | 13 | 4 | - 0.24 | 60.2446 | 4.63420 | 40.7701 | 60.2446 | 767.92 | 23.3313 |
| no arithmetic: cramer_s5, c = 13, lowest (against Xi) | 13 | 4 | - 0.01 | 62.3239 | 4.79415 | 41.7185 | 61.9797 | 794.73 | 24.5286 |
| no arithmetic: cramer_s6, c = 13, lowest (against Xi) | 13 | 4 | - -0.14 | 56.9110 | 4.37777 | 37.0457 | 56.9110 | 709.23 | 20.2440 |
| no arithmetic: no_pole, c = 13, lowest (against Xi) | 13 | 4 | - 0.77 | 58.1585 | 4.47373 | 36.6631 | 58.1585 | 717.02 | 19.8486 |
| no arithmetic: no_primes, c = 13, lowest (against Xi) | 13 | 4 | - -0.07 | 59.5917 | 4.58397 | 38.4299 | 59.5917 | 754.66 | 22.5337 |
| no arithmetic: arch_only, c = 20, lowest (against Xi) | 20 | 4 | - 0.50 | 95.0017 | 4.75008 | 64.5961 | 95.0017 | 1239.04 | 40.8167 |
| no arithmetic: no_primes, c = 20, lowest (against Xi) | 20 | 4 | - 0.01 | 97.3417 | 4.86709 | 66.9779 | 97.3417 | 1277.31 | 42.6348 |
