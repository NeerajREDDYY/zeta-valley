# Experiment 17: checks and corrections for the Weil-form paper (technical notes)

Date: 3 and 4 December 2026. Written by the helper agent that prepared `writeup/paperB2_weilform.tex`.
Nothing in `src/zv/ccm.py`, `src/zv/ccm_general.py`, `results/exp3`, `exp4`, `exp11`, `exp14` or
`writeup/paperB_primes.tex` was changed. No third-party code was run.

Short plain-language version (new section for FINDINGS.md and the list of old -> new sentences for
Experiments 3, 4 and 11): there is no `FINDINGS_section.md` in this folder; the file tool refused to
write it, so the text was handed to the lead agent in the final report.

## 1. Files

Code (all new):

| file | what it does |
|---|---|
| `src/zv/ccm_checks.py` | helpers: parity blocks for any input, inverse iteration with a rigorous Rayleigh/residual enclosure, certified inertia (LDL^T in ball arithmetic), Fourier transform of a basis vector at a complex point, the rank-two matrix of an off-line quadruple, the zeta matrix split term by term |
| `experiments/exp17_nsweep.py` | `sweep` (smallest eigenvalue of each block at given cut-offs and sizes, with or without the inertia certificate), `cstar` (cut-off of the sign change at fixed N, regula falsi on certified signs), `inertia` (certified numbers of negative eigenvalues) |
| `experiments/exp17_decomp.py` | zero-by-zero decomposition (parts A to D) |
| `experiments/exp17_controls.py` | thresholds of indefiniteness for prime weights, archimedean term, pole term, identity, random symmetric matrices, composite positions, position of the prime 2 |
| `experiments/exp17_checks.py` | formula checks (closed forms against quadrature, general code against zeta code, the CCM constants) |
| `experiments/exp17_durm.py` | the window of Durmagambetov's abstract (c = e^2.6) |
| `experiments/exp17_zeta_largeN.py` | one full certified zeta run (c = 67, N = 640) |
| `experiments/exp17_analysis.py` | fits and tables -> `summary.json`, `tables_for_paper.txt` |
| `experiments/exp17_figures.py` | `fig1_matrix_size.png` ... `fig5_two_regimes.png` |

Data: `runs/` (one json per run: `sweep_<input>_c<cutoff>_N<N>.json`, `cstar_dh_N<N>.json`,
`inertia_dh_c<cutoff>_N<N>.json`, `zetafull_*.json`), `checks.json`, `controls.json` (+ `controls_jobs/`),
`decomp_A_N240.json` ... `decomp_D_N240.json`, `durmagambetov_window.json`, `summary.json`.
Logs: `log_*.txt`. Job lists: `queue1.sh` ... `queue5.sh`.

Run: `cd <repo> && PYTHONPATH=src ./.venv/bin/python experiments/exp17_<name>.py ...`

## 2. What "certified" means in these runs

- Entries of the matrix are Arb balls (closed forms, series tail inside the ball).
- Sign of an eigenvalue: Rayleigh quotient mu and residual r of an exact vector, in ball arithmetic;
  an eigenvalue of every matrix in the ball lies in [mu - r, mu + r].
- "Positive definite" / "k negative eigenvalues": LDL^T of the block in ball arithmetic without pivoting,
  all pivots with a definite sign (Sylvester).
- Runs marked "eigenvalue only" (`--nocert`) have the enclosure of ONE eigenvalue of the even block
  (found by inverse iteration at shift 0, so in practice the one closest to zero) but no proof that it is
  the lowest. Near the sign change the certified runs at N = 60, 120, 240, 1920 confirm that it is.
- Nested bases: a negative eigenvalue at (c, N) persists for all larger N. Positive definiteness at
  (c, N) says nothing about larger N.

LDL^T in pure Python is the slow step: N = 1920 at 320 bits takes about 20 to 30 minutes per cut-off on
the shared machine; the eigenvalue alone takes 3 to 4 minutes.

## 3. Formula checks (referee item M19) -> `checks.json`

| check | result |
|---|---|
| general code against zeta code, all 241 x 241 entries, N = 120, 600 bits, c = 13, 27/2, 30 | all balls overlap; largest radius of a difference 4.9e-173 |
| closed forms of the archimedean term against quadrature of the defining integral; zeta, chi3, DH; c = 13 and 123/4; entries (0,0), (3,3), (40,40), (1,5), (-17,30) | largest difference 4.3e-65 |
| identity psi(1/4) + 2 sum_k e^(-c_k L)/c_k + 2 (c(L)+w(L)) = log pi | 1.7e-179 |
| CCM constants at L = log 13 | printed integral c(L) = 0.376008520244; required 0.653688280594; w(L) = 1.47704461602; printed closed form of c + w = 2.13073289662 = required sum; printed c + w = 1.85305313627 |

The earlier regression "to 4e-173" (experiment 4) had been run at N = 40 and 25 only; it is now repeated
at N = 120. The derivations (Gauss's integral -> the general archimedean term -> digamma/trigamma closed
forms; equivalence with the CCM form; the three misprints) are written out in Appendices A and B of the
paper and were compared with `ccm_general.general_tables` line by line.

## 4. Davenport-Heilbronn: the cut-off of the sign change (M12)

Even eigenvalue closest to zero, in units of 1e-30 (signs certified; "PD" = both blocks certified
positive definite):

| N | c = 30 | 30.25 | 30.5 | 30.57 | 30.75 | c*(N) bracket |
|---|---|---|---|---|---|---|
| 60 | +137.4952 PD |  | +24.5668 PD |  | +6.7077 PD | (30.989380, 30.989548] |
| 120 | +96.2816 PD |  | +9.8023 PD |  | -3.4837 | (30.652756, 30.652832] |
| 240 | +88.5306 PD |  | +7.6160 PD | +2.6806 | -4.5617 | (30.619320, 30.619446] |
| 480 | +80.2177 | +32.0344 | +5.1072 | +0.8530 | -5.2507 | (30.587128, 30.587189] |
| 960 | +77.7092 | +30.4846 | +4.3045 | +0.2398 | -5.4986 | (30.574936, 30.574997] |
| 1920 | +77.1271 PD | +30.1222 PD | +4.1206 PD | +0.1029 PD | -5.5550 | (30.572128, 30.572174] |
| 2880 | +77.0175 (not cert.) |  | +4.0876 (not cert.) | +0.0782 (not cert.) |  | about 30.57162 (linear interpolation, not certified) |
| inf (extrapolated) | +76.931 (76.896 to 76.958) | +30.000 (29.977 to 30.016) | +4.058 (4.045 to 4.069) | +0.057 (0.047 to 0.064) | -5.574 (-5.578 to -5.571) | 30.5694 to 30.5719 |

Fits lambda(N) = lambda_inf + a N^(-p) on N >= 400, 560, 720, 800 (p free and p = 2), Richardson on
the two largest sizes: p comes out between 2.0 and 2.2.

c*(N) fits (N <= 1920): {"fits": [{"model": "free p", "limit": 30.569724566463826, "p": 1.5419073067095184, "max_residual": 0.0006552468929648114}, {"model": "p fixed, three largest N", "p": 1.5, "limit": 30.569432128608042, "max_residual": 0.0006863503637397628}, {"model": "p fixed, three largest N", "p": 2.0, "limit": 30.571033989927965, "max_residual": 0.00011295119385579255}, {"model": "p fixed, three largest N", "p": 2.5, "limit": 30.571923446856182, "max_residual": 0.000319204928363348}, {"model": "Richardson p=2, two largest N", "limit": 30.571192121599328}], "limit_range": [30.569432128608042, 30.571923446856182]}

c*(inf) from lambda_inf(c0) / slope: {"N_of_slope": 1920, "slope_dlambda_dc": -5.415974061155383e-29, "points_for_slope": 6, "estimates": {"3057/100": {"lambda_inf_range": [4.70173464148987e-32, 6.389055151971599e-32], "cstar_inf_range": [30.570868123552366, 30.571179668713295], "note": "linear in c with the slope at c*(N); only meaningful for c0 close to c*"}, "61/2": {"lambda_inf_range": [4.044848940474244e-30, 4.069454937080225e-30], "cstar_inf_range": [30.574683683762167, 30.575138006407144], "note": "linear in c with the slope at c*(N); only meaningful for c0 close to c*"}}}

Test at N = 2880 (computed after the fits; eigenvalue only, not certified):

- c = 30: observed 7.7017e-29; predicted from N = 960, 1920 with p = 2: 7.7019e-29, with p = 2.2: 7.7032e-29
- c = 61/2: observed 4.0876e-30; predicted from N = 960, 1920 with p = 2: 4.0865e-30, with p = 2.2: 4.0904e-30
- c = 3057/100: observed 7.8185e-32; predicted from N = 960, 1920 with p = 2: 7.7552e-32, with p = 2.2: 8.0428e-32
- lambda(30.572, N = 2880) = -1.8328e-32, so c*(2880) = 30.57162 by linear interpolation; predicted from c*(960), c*(1920): 30.57163 (p = 2), 30.57145 (p = 1.5), 30.57177 (p = 2.5)
- limit from c*(1920), c*(2880): 30.57120 (p = 2), 30.57099 (p = 1.5), 30.57132 (p = 2.5)

So: c* <= 30.572175 is rigorous (certified negative eigenvalue at c = 30.572174072265625, N = 1920).
Positive definite for all N <= 1920 at c = 30.57 (certified). c* = 30.571 with an uncertainty of about
0.0005 is an EXTRAPOLATION in N (it passed the test at N = 2880 above).

## 5. Zero-by-zero decomposition (M13) -> `decomp_A..D_N240.json`

Zero side: tau[n,m] = sum over zeros of Vhat_n(g) Vhat_m(g), Vhat_n(z) = 2 L^(-1/2) sin(zL/2)/(z - w_n),
rho = 1/2 + i g. A pair on the line gives 2 xhat(gamma)^2 >= 0; a quadruple off the line gives
4 Re(xhat(g)^2), g = gamma - i (beta - 1/2), which is a rank-two form of signature (1,1) in each block.

Part A (lowest even eigenvector, N = 240; zeros below 790.3: 643 on the line, 21 quadruples):

| c | lambda | on the line | off the line (first quadruple) | remainder |
|---|---|---|---|---|
| 30 | +8.853e-29 | 1.165e-28 | -3.750e-29 (-3.473e-29) | 9.53e-30 |
| 30.5 | +7.616e-30 | 1.344e-28 | -1.296e-28 (-1.283e-28) | 2.77e-30 |
| 30.75 | -4.562e-30 | 1.179e-28 | -1.232e-28 (-1.224e-28) | 7.59e-31 |
| 31 | -7.823e-30 | 9.852e-29 | -1.065e-28 (-1.061e-28) | 1.57e-31 |
| 32 | -2.576e-24 | 3.549e-22 | -3.609e-22 (-3.589e-22) | 3.43e-24 |
| 32.5 | -1.903e-23 | 2.953e-22 | -3.144e-22 (-3.135e-22) | 9.2e-26 |
| 33.5 | -7.438e-19 | 4.886e-17 | -4.988e-17 (-4.976e-17) | 2.73e-19 |
| 34 | -1.918e-18 | 5.285e-17 | -5.477e-17 (-5.469e-17) | 1.54e-21 |

At c = 30.75, on the line by band of height: 0-62: 9.1e-34; 62-85.7: 4.36e-29; 85.7-114.2: 6.77e-29;
114.2-200: 4.4e-30; 200-790: 2.3e-30. Largest single terms: zeros 41 to 47 (heights 80 to 92), 1.2 to
1.6e-29 each. xhat at the first off-line zero: real part 3.3e-16, imaginary part 5.5e-15. Rayleigh
quotient without the first quadruple: +1.179e-28; with it moved onto the line: +1.191e-28.

Part D: the remainder equals the contribution of the zeros above 790.3 predicted from the mean density
(integral of 2 xhat(t)^2 against (1/2pi) log(5t/2pi)) to 0.01% - 0.2% at all eight cut-offs (ratios
0.9998, 0.9990, 0.9980, 0.9999, 0.9991, 0.9999, 0.9988, 1.0011). So the zero-side identity closes to
about 1e-33 at c = 30.75.

Part B (certified inertia, even + odd, of tau with the first k quadruples removed, and with the first
quadruple moved onto the line), N = 240:

| c | tau | k=1 | k=2 | k=3 | k=4 | k=5 | k=6 | moved |
|---|---|---|---|---|---|---|---|---|
| 30.5 | 0+0 | | | | | | | 0+0 |
| 30.75, 31 | 1+0 | 0+0 | | | | | | 0+0 |
| 31.5, 32, 33, 34, 35, 36, 38 | 1+1 | 0+0 | | | | | | 0+0 |
| 40 | 1+1 | 1+0 | 0+0 | | | | | 0+0 |
| 42 | 1+1 | 1+1 | 0+0 | | | | | 1+0 |
| 44 | 2+1 | 1+1 | 0+0 | | | | | 1+1 |
| 46, 48, 50, 55 | 2+2 | 1+1 | 0+0 | | | | | 1+1 |
| 60 | 2+2 | 2+2 | 2+2 | 2+1 | 1+1 | 0+0 | | 1+1 |
| 70 | 5+5 | 4+4 | 3+3 | 2+2 | 1+1 | 0+0 | | 4+4 |
| 80, 100 | 6+6 | 5+5 | 4+4 | 3+3 | 2+2 | 1+1 | 0+0 | 5+5 |

Part C: log10 |xhat(t)| on the line, t <= 200, step 0.02, cut-offs 30, 30.75, 32, 34 (used in fig3).

Reading: for 30.75 <= c <= 38 the first off-line quadruple (0.8085 + 85.699 i) alone makes the matrix
indefinite. "Resolved" (matched to 1e-3) stops at height 62; the sign reacts to contributions of 1e-30.
The negative eigenvalues are not attached one to one to quadruples (c = 60).

## 6. Thresholds and the non-arithmetic control (M14) -> `controls.json`

c = 13, N = 80, lambda_min = 4.483e-59, lowest odd eigenvalue 3.96e-55. s = <xi, D xi>, threshold on the
side where the ground state goes down / on the other side:

| D | norm | s | threshold | other side |
|---|---|---|---|---|
| identity | 1 | 1 | 4.482e-59 | none |
| pole term | 5.89 | +1.512 | 2.965e-59 | 1.139e-53 |
| archimedean term (-W_R) | 3.49 | -1.450 | 3.091e-59 | 3.02e-50 |
| position of 2 | 276 | +0.520 | 8.623e-59 | 2.92e-55 |
| 2 -> 2(1+e) everywhere (Connes-Consani) | 276 | +0.463 | 9.693e-59 | 3.77e-55 |
| weight of 2 | 1.21 | -0.0608 | 7.376e-58 | 1.229e-54 |
| weight of 3 | 1.10 | -5.58e-4 | 8.038e-56 | 3.142e-53 |
| weight of 5 | 0.72 | -2.39e-9 | 1.873e-50 | 1.599e-48 |
| weight of 7 | 0.74 | -5.82e-16 | 7.689e-44 | 2.357e-42 |
| weight of 11 | 0.72 | -6.38e-35 | 6.768e-25 | 3.638e-24 |
| random 1..5 (norm 1) | 1 | 0.0270, -0.0149, 0.0317, 0.0066, -0.0101 | 1.66, 3.00, 1.42, 6.78, 4.44 e-57 | 3.5e-53, 1.4e-53, 1.3e-46, 1.1e-54, 2.2e-53 |
| weight at composite 6, 10, 12 | 0.73 | -1.7e-12, -5.1e-29, -1.1e-42 | 2.64e-47, 8.66e-31, 3.72e-17 | 1.3e-45, 7.3e-30, 1.2e-16 |

All first-order-side thresholds equal lambda_min/|s| to the 0.1% resolution of the bisection, except
p = 11 (6.77e-25 against 7.03e-25) and the composite 12. N = 160: lambda_min 3.123e-59; weight of 2:
5.138e-58; archimedean 2.153e-59; pole 2.066e-59; random 1: 1.273e-57.
c = 8 (N = 60, 5.211e-33): 9.95e-32, 1.67e-29, 4.12e-23, 5.62e-13 for p = 2, 3, 5, 7.
c = 20 (N = 120, 2.505e-96): 3.83e-95, 3.42e-93, 3.27e-88, 1.98e-82, 9.72e-69, 1.49e-60, 3.58e-39, 6.82e-22.
c = 3 (Connes-Consani 2023, Sect. 2.3): lambda_min 5.58e-8 (N = 80), 5.54e-8 (N = 240); 2 -> 2(1+e):
negative eigenvalue for e < -2.41e-7 or e > 1.17e-5 (N = 80); e < -2.39e-7 or e > 1.11e-5 (N = 240).

Conclusion (this weakens the old claim of experiment 11): the primes are not special. The archimedean and
pole terms are pinned 24 times more sharply than the weight of 2; a random symmetric matrix of norm 1
breaks positivity at 1.4e-57 to 6.8e-57. What is special to the primes is the hierarchy of s_p.

Comparison with Durmagambetov's abstract (window half-length 1.3, taken as c = e^2.6 = 13.4637):
lambda_min 9.73e-62 (N = 120), 8.02e-62 (N = 240) [his interval 5.0e-62 .. 8.2e-62]; threshold for the
weight at n = 2 in his absolute units 6.4e-61 [his 6.6e-61]; n = 13: certified between 5.9e-12 and
1.15e-11 [his 9.4e-12]. The conventions therefore seem to agree; only his abstract was read.

## 7. Dependence on N for zeta (M11) and large cut-offs (M15)

Zeta, eigenvalue-only sweeps of the even block. N* = first size of the sweep from which lambda stays within a factor 2 of lambda(N_max).

| c | N_max | lambda(N_max) | N* (factor 2) | N* (factor 1.4) | 2 c ln c | ratio of the two largest N |
|---|---|---|---|---|---|---|
| 12 | 640 | 4.0456663e-54 | (60, 80] | (80, 100] | 60 | 1.017 (N = 480 -> 640) |
| 13 | 640 | 2.5234081e-59 | (70, 80] | (100, 120] | 67 | 1.008 (N = 480 -> 640) |
| 14 | 640 | 1.1076202e-64 | (60, 80] | (100, 120] | 74 | 1.005 (N = 480 -> 640) |
| 20 | 480 | 1.1651070e-96 | (120, 140] | (160, 200] | 120 | 1.076 (N = 320 -> 480) |
| 30 | 640 | 1.9584202e-150 | (200, 220] | (280, 320] | 204 | 1.070 (N = 480 -> 640) |
| 40 | 640 | 2.2962476e-204 | (300, 320] | (360, 400] | 295 | 1.114 (N = 480 -> 640) |
| 50 | 800 | 1.5964323e-258 | (400, 450] | (450, 500] | 391 | 1.153 (N = 600 -> 800) |
| 67 | 960 | 1.3217861e-350 | (560, 600] | (640, 720] | 563 | 1.138 (N = 800 -> 960) |
| 100 | 1200 | 7.7591265e-530 | (900, 950] | (950, 1000] | 921 | 1.292 (N = 1000 -> 1200) |

Slope of -log10 lambda(N_max) against c (cut-offs 12, 13, 14, 20, 30, 40, 50, 67, 100): 5.405 digits per unit cut-off; local slopes 5.21, 5.36, 5.33, 5.38, 5.39, 5.42, 5.42, 5.43.

Test of the rule at c = 100. The rule N* ~ 2 c ln c was read off from c <= 67 while the sweep at c = 100
was still running. It gives 921. Sweep at c = 100 (2816 bits): 3.88e-334 (N = 250), 6.13e-423 (400),
9.56e-464 (500), 3.00e-493 (600), 3.44e-513 (700), 4.86e-520 (750), 5.65e-525 (800), 4.82e-528 (850),
1.97e-529 (900), 1.18e-529 (950), 1.00e-529 (1000), 7.76e-530 (1200). N* (factor 2 against N = 1200)
is in (900, 950]. The value still falls by 29% from N = 1000 to 1200.

Zeta c = 67, N = 640, full certified run (8192 bits, 7594 s): lambda_min = 1.9405e-350 (simple, even
ground state, other eigenvalues above 1.94e-348), first-zero error 2.178e-346, error of zero 50 1.463e-269.
At N = 560 (experiment 3): 2.98e-350, 3.3e-346, 2.3e-269.

Characters (all certified positive definite, simple even ground state) and Davenport-Heilbronn counts:

- chi3 c=60: 1.148e-99 (N = 120), 4.491e-104 (N = 240), 3.436e-104 (N = 480)
- chi3 c=100: 4.505e-134 (N = 120), 1.182e-171 (N = 240), 2.480e-176 (N = 480), 1.883e-176 (N = 960)
- chi4 c=100: 5.343e-113 (N = 120), 4.794e-131 (N = 240), 2.770e-131 (N = 480)
- chi5 c=60: 5.933e-63 (N = 120), 3.787e-63 (N = 240), 3.359e-63 (N = 400), 3.247e-63 (N = 480)
- chi5 c=100: 4.920e-99 (N = 120), 1.662e-106 (N = 240), 1.192e-106 (N = 400), 1.130e-106 (N = 480)
- chi5 c=150: 1.356e-123 (N = 120), 2.693e-157 (N = 240), 4.803e-161 (N = 480), 3.617e-161 (N = 960)
- DH c = 70, negative eigenvalues even + odd: 3+3 (N = 120), 5+5 (N = 240)
- DH c = 80, negative eigenvalues even + odd: 3+3 (N = 120), 6+6 (N = 240)
- DH c = 100, negative eigenvalues even + odd: 3+3 (N = 120), 6+6 (N = 240), 7+7 (N = 400), 7+7 (N = 480), 7+7 (N = 960)
- DH c = 150, negative eigenvalues even + odd: 2+2 (N = 120), 5+5 (N = 240)
- DH c = 200, negative eigenvalues even + odd: 2+2 (N = 120), 5+5 (N = 240), 13+13 (N = 480), 19+19 (N = 960)

Rule seen in all cases: sizes below 2 (c/q) ln c are far from converged, sizes above are within a factor 2 of the largest size. Empirical; no derivation.

-log10(lambda_min) per unit of c/q between c = 13 and 30 at N = 240: zeta 5.349, chi3 5.353, chi4 5.298, chi5 5.384, dh 5.282

## 8. Prior work read for this experiment

- Connes, Consani, "Spectral triples and zeta-cycles", Enseign. Math. 69 (2023): PDF read. Same window
  and form; Corollary 2.4 (the N -> infinity limit of the smallest eigenvalue is the lower bound of the
  form); Sect. 2.3 (2 replaced by p at c = 3: negative at p = 1.9999 and 2.0005); Sect. 2.5 (exponential
  decay of the smallest eigenvalue, linear in c, for c <= 9).
- Groskin arXiv 2607.02828, Zhu 2608.24827, Andrews-Connes-La Gatta 2611.13129, Caceres (Zenodo),
  Durmagambetov (two Preprints.org items): abstracts only.
- Bibliographic details verified on the web for: Spira (Math. Comp. 63 (1994) 747-748), Balanzario and
  Sanchez-Ortiz (Math. Comp. 76 (2007) 2045-2049), Connes-Consani (Selecta Math. 27 (2021) Paper 77),
  Bombieri (Rend. Lincei (9) 11 (2000) 183-233), Yoshida (Adv. Stud. Pure Math. 21 (1992) 281-325).
  Weil 1952: secondary sources only (CHECK note in `refs.bib`).

## 9. Not done / open

- The limit N -> infinity was not reached at any cut-off. Only "c* <= 30.572175" is rigorous for the Davenport-Heilbronn function.
- The rule N* ~ 2 c ln c (and 2 (c/q) ln c for conductor q) is empirical.
- Complex characters (the natural controls for Davenport-Heilbronn at modulus 5) need Hermitian matrices: not implemented.
- Zero-by-zero decomposition: N = 240 only; zeros numerical (argument-principle counts, Newton), not certified; zeros above height 790.3 through the mean density.
- Five random matrices only in the non-arithmetic control; thresholds at c = 13, N = 80 (they scale with lambda_min, hence depend on N).
- Experiment 14 (family at modulus 7) had only `results/exp14/tables.md` (3 December, 19:28) when the paper was written; the subsection that uses it carries a `%%EXP14-PENDING%%` comment line in the tex source.
- Preprints of 2026 by others: abstracts only.
- All queued runs finished (queues 1 to 6 and the full run at c = 67, N = 640); nothing was left running.
