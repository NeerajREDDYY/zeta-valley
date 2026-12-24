# Experiment 26: the "one curve" law tested on Dirichlet L-functions

Date: 24 December 2026.
Status: **measurements only.** Nothing here is proved. Nothing here is called new.
All numbers in this report come from the files in `results/exp26/` (mainly `summary.json` and `run_analysis.log`). The few numbers that come from somewhere else are marked.

---

## 1. Summary in plain words

Experiment 24 found, for the Riemann zeta function, that the lowest state of the Weil matrix follows one curve. This experiment asks: **is the same true for Dirichlet L-functions, with the cut-off c replaced by d = c/q?** Five real characters were used (three odd: mod 3, 4, 7; two even: mod 5, 8), and zeta again as a control through the same code.

What the data say:

1. **The main curve g(x) with d = c/q: yes**, for odd and for even characters. The measured curve and the formula agree to 0.1–0.3 % (0.9 % for the character mod 3). The scaling exponent in d = c/q^α comes out as α = 0.999 to 1.006.
2. **The next term f1_n: only partly.** Its form is right and the three families are ordered as predicted, but the index that fits best is **not a whole number** at these cut-offs: about 1.6–1.8 for odd characters (predicted 1), 0.5–0.6 for even characters (predicted 0), and 5.1 for zeta (the known value is 4). So all three families, **the control included**, sit about 0.5 to 1.1 above the prediction. The differences between the families are as predicted: odd − even = 1.11 ± 0.17 (predicted 1), zeta − odd = 3.31 ± 0.26 (3), zeta − even = 4.42 ± 0.20 (4).
3. **The lowest eigenvalue: yes.** The power of d is 1.36 ± 0.12, 1.62 ± 0.08, 1.54 ± 0.07 for the odd characters (predicted 3/2), 0.54 ± 0.07 and 0.53 ± 0.09 for the even ones (predicted 1/2), and 4.71 ± 0.07 for zeta (9/2). This chooses the index 1 for odd and 0 for even characters.
4. **The identity for the zero errors and their sign: yes.** All errors have the same sign up to the first flip, which lies between 0.954 and 1.108 times 4πd.
5. **The end of the method at 4πd: yes** (between 0.95 and 1.14 times 4πd in all 24 runs).
6. **The constant N2 in the size of the errors: yes.** At the first zero, measured/predicted = 1 + b/d, with a limit between 1.0000 and 1.0018 for the six functions.
7. **The check asked by the coordinator (rStation paper 80: power 9/2 and C = −11.4).** Their number is about the lowest state of the **odd block** of the matrix. That is a different state from the lowest state of the whole matrix, which is in the even block in every run here. I computed that state too. Our numbers reproduce theirs in the range d = 5 to 13 (C = −11.5 ± 0.3 and −11.2 ± 0.2), and our free fit gives the same answer as their free fit (power 3.72 ± 0.04, they have 3.8). But with d up to 20 the "constant" C drifts from −12.1 to −10.3, so the power 9/2 does not fit. The power is close to 7/2, which is the index 3 = 1 + 2. Details in section 7.7.
8. **Two things had to be handled first**, and both were missed in the first version of the analysis: the lowest eigenvalue and the shape of the lowest state depend on the matrix size (33 % at the size used for the big runs), and ring points that lie next to a zero must be taken out.
9. **Surprises** (section 9): the constant in the eigenvalue law is not smooth in d (it jumps by 7–13 % from one cut-off to the next, often in an even/odd pattern); the character mod 3 has cut-offs (17, 19, 20) where the shape is clearly different.

---

## 2. What was tested

For zeta (experiment 24), with cut-off c, L = ln c, lowest eigenvalue eps and lowest state F:

- (a) F(t)/F(0) = [Ξ(t)/Ξ(0)] · exp(c·g(x) + f1(x)), x = t/(4πc), g(x) = 2π(x·arcsin x + √(1−x²) − 1), f1 = −(n + 1/2)·ln cos(p/2) − (1/2)·ln cos p, sin p = x, with n = 4.
- (b) (z_k − γ_k)·z_k·F′(z_k)² = eps·C_k, C_k ≈ 1 + ⟨t²⟩/γ_k², all errors of the same sign.
- (c) the method ends at t = 4πc.

Predictions for a real primitive character χ with conductor q (d = c/q, x = t/(4πd), Λ = completed L-function):

| | prediction |
|---|---|
| (a′) | the same curve with Λ in place of Ξ and d in place of c; index n = 1 for odd, n = 0 for even characters (a guess; the data must choose) |
| (b′) | the same identity; same sign below 4πd |
| (c′) | the method ends at 4πd |
| (d′) | eps ≈ const · d^(n+1/2) · e^(−4πd) |
| (e′) | z − γ = N2·eps·C/(γ·G(γ)²·Λ′(γ)²), G = exp(d·g + f1_n), N2 = (1/2π)∫Λ(1/2+it)² dt |

The functions:

| name | conductor q | parity | predicted n |
|---|---|---|---|
| zeta (control) | 1 | even, has a pole | 4 |
| chi3 | 3 | odd | 1 |
| chi4 | 4 | odd | 1 |
| chi7 | 7 | odd | 1 |
| chi5 | 5 | even | 0 |
| chi8 | 8 | even | 0 |

Words used below. **N** is the matrix size (modes −N to N). **κ = N/(d·ln c)** says how large the matrix is compared with the problem. **δ_n(d)** = (1/2)·2^(3n+2)·√π·(2πd)^(n+1/2)·e^(−4πd)/n! is the known size of the "prolate" deficit of index n. **± se** means a standard error taken from the scatter of the points around the fitted line.

---

## 3. What was run

All runs are in `results/exp26/runs/`. Three kinds:

| kind | what it computes | how many | sizes | time and memory |
|---|---|---|---|---|
| full runs | lowest state, all its zeros, the true zeros, the errors, C_k | 24 (six functions × d = 5, 8, 13, 20) + 2 at twice the precision + 3 with a larger matrix = 29 files | N = 160 to 407, 640 to 2304 bits, κ from 4.0 to 19.9 | 6424 s in total; d = 20: 187 s (zeta) to 1084 s (chi8); largest measured peak 0.66 GB |
| eps runs (`eps_*`) | only the lowest eigenvalue and its vector | 310 | N = 23 to 1737; κ = 4, 8, 16, 32, 64 (some 6 to 128); every whole d from 4 to 20 at κ = 8 and 16 | largest peak 2.51 GB; 4614 s in total (about 1900 s of this is one job during which the machine slept) |
| odd-block runs (`odd_*`) | lowest eigenvalue of the odd block and its vector | 277 | N = 23 to 813; every whole d from 4 to 20 at κ = 4 and 8, larger κ for small d | largest peak 0.95 GB; 642 s in total |

Of these, the runs of 17 December (the earlier helper) are 22 full runs + 2 precision checks + 1 larger-matrix check + 1 eps run. Made on 24 December: the two missing full runs at d = 20 (chi7: 1073 s, 0.62 GB; chi8: 1084 s, 0.66 GB), two larger-matrix checks (chi5 and zeta at d = 8, N = 320: 191 s and 173 s, 0.31 and 0.30 GB), 309 eps runs and all 277 odd-block runs.

Machine safety: at most 4 processes, estimated memory of all running jobs below 3.6 GB, `tools/memcheck.py` asked before every start above 1 GB (it said NO once, the script waited). No run was stopped by the guard.

---

## 4. Review of the earlier scripts: bugs found, and what was changed

1. **The cause of the crash on 17 December.** `exp26_runs.py` used 8 workers and had no memory limit, and its eps mode queued 111 jobs with matrix sizes up to N = 3300 (about 16 GB for one job by the memory rule now written in the script). Fixed: 4 workers, a memory estimate for every job (measured with `/usr/bin/time -l`), a scheduler that keeps the sum of the estimates below the budget and asks `tools/memcheck.py`, N ≤ 1750 for eps runs, and a lean path that builds only the even block above N = 420.
2. **The matrix size was mixed.** The full runs use N = max(160, 4·d·ln c), so κ runs from 19.9 (zeta, d = 5) down to 4.0 (d = 20). But eps and the shape of the lowest state depend on κ (section 6.1). The earlier analysis fitted the index n and the power of d directly on these runs. This biased both: its powers were 5.05 (zeta), 1.54, 1.80, 1.79 (chi3, chi4, chi7), 0.62, 0.78 (chi5, chi8), and its index came out one unit too high (2 for odd, 1 for even, 5 for zeta) partly for this reason. Fixed: a separate set of runs at fixed κ, and a correction to the limit of a large matrix.
3. **J_k was an asymptotic series.** The script stored J_k = 1 + ⟨t²⟩/z² + ⟨t⁴⟩/z⁴ + ⟨t⁶⟩/z⁶. This series is poor for low zeros: with it the identity gave 0.9817 at the first zero of chi7 (d = 5). The analysis now uses the exact finite sum J_k = u_0² + 2·Σ u_n²·z²/(z² − t_n²) (u = unit lowest vector); the identity is then 1.0000 to 1.0003 at the first zero of every run.
4. **`z_radius` was stored as a float and became 0.0** (the radii are near 1e−250 and smaller). In the new runs it is stored as text. The 25 old files still have 0.0; nothing in the analysis uses this field.
5. **Ring points next to a zero were not taken out** (section 6.2). They spoil the fits of the curve near the top of the range.
6. **The eigenvalue law (d′) was fitted on eps values that were not corrected for the matrix size**, and with errors that ignored the scatter from one cut-off to the next. Now: corrected values, plain least squares, errors from the scatter.

Nothing was found wrong in the normalisations: Λ, N2, the unit-norm transform, the matching of zeros, the counts of zeros, and K all check (next section).

Added to `exp26_runs.py`: the memory-safe scheduler; the modes `--eps` (rewritten) and `--odd` (new); `--job` and `--list`. `exp26_analysis.py` was rewritten.

---

## 5. Checks of the numerics

| check | result |
|---|---|
| twice the precision, chi3 d = 13 (1152 against 2304 bits) | eps, all 104 zero errors (also those above 4πd) and all C_k are equal in **all 25 stored digits** |
| twice the precision, chi5 d = 8 (832 against 1664 bits) | the same: all 65 errors equal in all 25 stored digits |
| zero counts | in all 24 runs the count by the argument principle equals the number of zeros found |
| lowest state | even and certified in all 24 full runs; in the 146 eps runs that also computed the odd block, the even block is lower every time |
| the same eigenvalue from a full run and from an eps run of the same size | 11 cases, largest relative difference 1.9e−30 |
| odd-block runs against the "lowest_odd" value of the eps runs | 128 cases, largest relative difference 4.0e−20 |
| N2 of zeta | 0.319752 (the value from the theory note of experiment 24 is 0.31975) |
| control: zeta, K at the first zero with g only | 0.3505, 0.3514, 0.3485, 0.3460 for d = 5, 8, 13, 20 (ln K = −1.0483, −1.0459, −1.0541, −1.0614). Experiment 24 reported 0.342 to 0.351 (that range is from the task brief, not from `results/exp26/`) |
| larger matrix, zero errors | chi4 d = 13, N = 206 against 309: eps changes by 11.4 %, but (error/eps) at the first zero changes by 0.005 %, and by 0.15 %, 0.65 %, 1.7 %, 3.7 % at x = 0.2, 0.4, 0.6, 0.8. The same picture for chi5 and zeta at d = 8 (N = 160 against 320) |

So the zero errors are stable to all stored digits against the precision. Divided by eps, they hardly depend on the matrix size for low zeros. eps itself does (next section).

---

## 6. Two effects that the analysis must handle

### 6.1 The matrix size

eps and the shape of the lowest state still change when the matrix grows. Steps from κ to 2κ, mean over all cases that have both sizes:

| κ | 4 | 8 | 16 | 32 | 64 | 128 |
|---|---|---|---|---|---|---|
| eps(κ)/eps(large matrix) | 1.3257 | 1.1422 | 1.0595 | 1.0139 | 1.0024 | 1.0006 |
| its relative error | 0.0415 | 0.0214 | 0.0102 | 0.0038 | 0.0011 | 0.0006 |
| fitted index n(κ) − n(large matrix) | 0.508 | 0.263 | 0.116 | 0.027 | 0.005 | 0.001 |
| its error | 0.094 | 0.052 | 0.021 | 0.007 | 0.002 | 0.001 |

So at κ = 4 (the size of the big full runs) eps is 33 % too large and the fitted index is 0.5 too high. The convergence is fast beyond κ = 16 (panel A of figure 2). The step from 8 to 16 was measured in 102 cases (mean 0.0752 in ln eps, sd 0.0188).

All results below for eps and for the index n are **corrected to the limit of a large matrix** with this table, starting from the largest κ of each case (κ = 16 or more for every case). Test of the correction: the limit predicted from κ = 16 against the limit from κ ≥ 64, 15 cases: eps ratio between 0.976 and 1.020, n difference between −0.049 and +0.045.

### 6.2 Ring points next to a zero

The curve is read at the ring points t_j = 2πj/L, where F(t_j) is a component of the lowest vector. The zeros of F are not exactly the zeros of Λ. So at a ring point that lies very close to a zero, F/Λ is not a smooth number, and it can even have the wrong sign. Example (chi3, d = 8): the ring point 96.8757 lies between the true zero 96.8743 and the zero of F at 96.9566 *(these three numbers come from a scratch check, not from `results/exp26/`)*.

Such points show as spikes. The analysis takes them out: 35 of 19773 ring points with x ≤ 0.8. At all points that are kept (x ≤ 0.8), F and Λ have the same sign. Wrong signs were seen at 60 ring points with x ≤ 0.97, the lowest at x = 0.876. Because the errors of the zeros grow towards 4πd, the curve cannot be read cleanly above x ≈ 0.85; all fits use x ≤ 0.8.

---

## 7. Results

### 7.1 (a′) The leading curve, and the scaling d = c/q — PASS

Write ln[(F/F(0))/(Λ/Λ(0))] = d·g(x) + R(x). At fixed x, the coefficient of d was fitted over the cut-offs d = 5 … 20 (κ = 8 for all) and called G(x).

| function | largest \|G − g\|/g for x ≤ 0.8 | best scale D/d | exponent α in d = c/q^α |
|---|---|---|---|
| zeta | 0.15 % | 0.99916 | — |
| chi3 (odd) | 0.92 % | 0.99309 | 1.00631 |
| chi4 (odd) | 0.18 % | 1.00135 | 0.99903 |
| chi7 (odd) | 0.25 % | 0.99852 | 1.00076 |
| chi5 (even) | 0.17 % | 0.99869 | 1.00082 |
| chi8 (even) | 0.26 % | 0.99792 | 1.00100 |

Example, chi5: G = 0.03147, 0.12620, 0.28518, 0.51018, 0.80397, 1.17065, 1.61652, 2.15153 at x = 0.1 … 0.8, against g = 0.03144, 0.12609, 0.28492, 0.50970, 0.80315, 1.16930, 1.61428, 2.14782.

At d = 20 the measured [ln ratio]/d differs from g(x) by at most 1.1 % to 2.5 % for x ≤ 0.9; that difference is the next term (section 7.2). Panel A of figure 1 shows all six functions on the curve.

So **d = c/q is the right scaling** within 0.1–0.2 % for four characters and 0.6 % for chi3. The larger number for chi3 comes from its odd cut-offs 17, 19, 20 (section 9). A fit with both the scale D and the index n free for each run is not useful: the two trade against each other (D/d from 1.002 to 1.060 while n goes from 1.4 to 16.8), so it is not used.

### 7.2 (a′) The next term: which index n do the data choose? — PARTLY

R(x) was fitted with f1_n(x) for 0.1 ≤ x ≤ 0.8, n free, and corrected to a large matrix.

Fitted index n at each cut-off:

| d | zeta | chi3 | chi4 | chi7 | chi5 | chi8 |
|---|---|---|---|---|---|---|
| 4 | 6.41 | 1.99 | 2.02 | 3.35 | 0.91 | 0.81 |
| 5 | 6.16 | 2.25 | 1.73 | 1.93 | 1.00 | 0.85 |
| 6 | 5.63 | 1.65 | 1.57 | 1.85 | 0.93 | 0.55 |
| 7 | 5.31 | 2.06 | 1.75 | 1.99 | 1.49 | 0.87 |
| 8 | 5.66 | 1.69 | 1.70 | 2.10 | 0.72 | 0.57 |
| 9 | 5.62 | 1.69 | 1.60 | 1.70 | 0.48 | 0.21 |
| 10 | 5.40 | 1.59 | 1.85 | 1.73 | 0.61 | 0.40 |
| 11 | 5.15 | 1.79 | 2.20 | 1.59 | 0.78 | 0.45 |
| 12 | 5.13 | 1.55 | 1.46 | 1.75 | 0.66 | 0.56 |
| 13 | 4.83 | 1.61 | 1.58 | 1.74 | 0.73 | 0.47 |
| 14 | 5.01 | 1.59 | 1.61 | 1.71 | 0.45 | 0.75 |
| 15 | 5.04 | 1.56 | 1.57 | 1.58 | 0.50 | 0.56 |
| 16 | 5.00 | 1.43 | 1.51 | 1.73 | 0.86 | 0.46 |
| 17 | 4.82 | 1.98 | 1.45 | 1.63 | 0.74 | 0.43 |
| 18 | 5.03 | 1.59 | 1.36 | 1.66 | 0.47 | 0.79 |
| 19 | 4.73 | 2.11 | 1.48 | 1.64 | 0.46 | 0.40 |
| 20 | 4.85 | 2.75 | 1.51 | 1.87 | 0.73 | 0.52 |

(Error of the matrix-size correction: 0.02 where the largest κ is 16, less for larger κ.)

Summary for d ≥ 8 (13 cut-offs):

| function | predicted n | mean of n | sd over d | n extrapolated to d → ∞ with n(d) = n_inf + s/d | best whole n (how many of the 13 cut-offs) |
|---|---|---|---|---|---|
| zeta | 4 | 5.10 | 0.30 | 4.21 ± 0.12 | 5 (11), 6 (2) |
| chi3 | 1 | 1.76 | 0.35 | 2.21 ± 0.33 | 2 (11), 1 (1), 3 (1) |
| chi4 | 1 | 1.60 | 0.22 | 1.23 ± 0.19 | 2 (9), 1 (4) |
| chi7 | 1 | 1.73 | 0.14 | 1.52 ± 0.12 | 2 (13) |
| chi5 | 0 | 0.63 | 0.14 | 0.60 ± 0.15 | 1 (8), 0 (5) |
| chi8 | 0 | 0.51 | 0.15 | 0.67 ± 0.15 | 0 (7), 1 (6) |

The extrapolation depends on where the fit starts: from d ≥ 10 it gives 4.35 ± 0.17 (zeta), 2.60 ± 0.48 (chi3), 0.87 ± 0.23 (chi4), 1.73 ± 0.12 (chi7), 0.53 ± 0.21 (chi5), 0.65 ± 0.19 (chi8).

What this means, in plain words:

- **The index is not a whole number at these cut-offs.** It sits above the prediction: by about 0.6–0.8 for the odd characters, 0.5–0.6 for the even ones and 1.1 for zeta.
- **The control has the same excess.** For zeta the index 4 is the known one, and the fit still gives 5.1 (4.85 at d = 20). Experiment 24 already had an unexplained extra factor for zeta. So this test, at d ≤ 20, **reads too high**, and its "best whole number" (2 for odd, 0 or 1 for even, 5 for zeta) cannot be taken as the index.
- **For zeta the excess falls with d** (6.4 at d = 4, 4.85 at d = 20; extrapolated 4.2–4.4). For the characters it falls little or not at all in this range.
- **The differences between the families are as predicted.** From the limit values, mean and sd over the 11 cut-offs with d ≥ 10: odd − even = 1.11 ± 0.17 (predicted 1), zeta − odd = 3.31 ± 0.26 (predicted 3), zeta − even = 4.42 ± 0.20 (predicted 4).
- **How big is the disagreement?** Small in absolute terms. At d = 20 and x = 0.8 the leading term d·g is 42.96 and the whole next term R is between 0.39 (chi8) and 0.87 (zeta). The rms difference between R and f1 with the predicted n (0.1 ≤ x ≤ 0.8, d = 20) is 0.040 (zeta), 0.085 (chi3), 0.024 (chi4), 0.042 (chi7), 0.035 (chi5), 0.025 (chi8).

So: the form of f1_n and the order of the families pass; the exact value n = 1 / n = 0 is **not** confirmed by the shape alone. The eigenvalue (section 7.5) decides better.

### 7.3 (b′) The identity and the sign of the errors — PASS

- **Identity.** C_k against (J_k + sum over the other zeros), with the exact J_k: ratio 1.00000 to 1.00033 at the first zero of all 24 runs. For all zeros with x < 0.8 the ratio is between 1.0000 and 1.0039 in 23 runs, and between 0.979 and 1.013 for zeta at d = 5 (only 14 zeros, large errors). The sum over the other zeros is cut at 3 × 4πd; cutting at 2 × changes C by up to 0.95 %.
- **Size of C.** At the first zero, C_1 against 1 + ⟨t²⟩/γ_1²: for example 1.06603 against 1.05314 (zeta, d = 20), 1.10423 against 1.07898 (chi4, d = 20). At d = 20 the ratio is 1.012 to 1.025 for the six functions.
- **Sign.** In every run all errors z − γ are positive up to the first flip. The first flip lies at x = 0.954 to 1.108 (x = height/4πd). In 15 runs it is at or above 4πd; in 9 runs it is a little below (0.954 to 0.993). Counted over the 24 runs: 2010 zeros before the first flip; 1998 zeros lie below 4πd.
- **Size.** At d = 20 the error of the first zero is 10^−91.9 (zeta), 10^−100.6 (chi3), 10^−101.7 (chi4), 10^−102.5 (chi7), 10^−103.5 (chi5), 10^−104.5 (chi8); at x = 0.8 the errors are still near 10^−9 to 10^−10 (panel D of figure 1).

### 7.4 (c′) Where the method ends — PASS

Three marks, in units of 4πd:

| mark | zeta (4 runs) | characters (20 runs) |
|---|---|---|
| the error first passes half the distance to the next zero | 0.993 to 1.036, mean 1.024 | 0.971 to 1.136, mean 1.041 (19 runs; in one run, chi4 d = 5, not reached below 1.15) |
| first sign flip | 0.954 to 0.993, mean 0.972 | 0.977 to 1.108, mean 1.020 |
| first zero matched to a zero of F with another number | 0.954 to 0.993 | 0.977 to 1.108 |

So the method ends at t = 4πd with d = c/q, within about 5 % below and 14 % above (panel E of figure 1).

### 7.5 (d′) The lowest eigenvalue — PASS

Fit of ln eps = −4πd + β·ln d + const (eps in the limit of a large matrix; every whole d):

| function | predicted β = n + 1/2 | β, d ≥ 5 (16 cut-offs) | β, d ≥ 8 (13) | β, d ≥ 10 (11) | rms scatter of ln eps (d ≥ 8) | constant: eps/δ_n(d) with the predicted n (d ≥ 8) |
|---|---|---|---|---|---|---|
| zeta | 4.5 | 4.81 ± 0.05 | 4.71 ± 0.07 | 4.65 ± 0.11 | 0.067 | 7.79 |
| chi3 | 1.5 | 1.45 ± 0.07 | 1.36 ± 0.12 | 1.22 ± 0.17 | 0.114 | 13.34 |
| chi4 | 1.5 | 1.63 ± 0.05 | 1.62 ± 0.08 | 1.68 ± 0.11 | 0.073 | 9.28 |
| chi7 | 1.5 | 1.58 ± 0.05 | 1.54 ± 0.07 | 1.50 ± 0.09 | 0.066 | 3.94 |
| chi5 | 0.5 | 0.63 ± 0.07 | 0.54 ± 0.07 | 0.56 ± 0.10 | 0.066 | 32.96 |
| chi8 | 0.5 | 0.55 ± 0.06 | 0.53 ± 0.09 | 0.62 ± 0.14 | 0.087 | 17.32 |

- **The power of d chooses n = 1 for the odd characters and n = 0 for the even ones** (β − 1/2 = 0.86, 1.12, 1.04 and 0.04, 0.03 from the column d ≥ 8). The characters agree with n + 1/2 within about 1.5 se. The next allowed values (7/2 for an odd character, 5/2 for an even one) are more than 15 se away.
- zeta gives 4.71 ± 0.07, which is 3 se above 9/2 (1.4 se for d ≥ 10). A small excess of the same sign is seen in most rows.
- **The rate 4π.** With the rate left free (d ≥ 5): rate/(4π) = 1.0034 ± 0.0018 (zeta), 1.0063 ± 0.0023 (chi3), 1.0009 ± 0.0018 (chi4), 1.0010 ± 0.0019 (chi7), 1.0003 ± 0.0026 (chi5), 0.9994 ± 0.0022 (chi8). But the free rate and the free power trade against each other (the power then moves to 5.27, 2.33, 1.75, 1.72, 0.68, 0.47), so the fit with the rate fixed is the better test.
- **The constant.** The fitted constants in eps·e^(4πd) = const·d^β (d ≥ 8) are 1.056e7 (zeta), 8473 (chi3), 3070 (chi4), 1580 (chi7), 264.7 (chi5), 143.9 (chi8). With the predicted power, eps/δ_n(d) is given in the last column; its scatter (sd of the logarithm) is 0.07 to 0.13. I have no formula for these constants.

### 7.6 (e′) The constant in the zero errors — PASS at the first zero

K = (z − γ)·γ·G²·Λ′(γ)²/eps with the predicted n. Prediction: K = N2·C.

N2: 0.319752 (zeta), 0.278082 (chi3), 0.522705 (chi4), 1.578982 (chi7), 0.619345 (chi5), 1.644873 (chi8).

K/(N2·C_1) at the first zero:

| function | d = 5 | d = 8 | d = 13 | d = 20 | limit of the fit r + b/d | b | b from the norm, ⟨t²⟩/(8π) |
|---|---|---|---|---|---|---|---|
| zeta | 1.0771 | 1.0491 | 1.0313 | 1.0202 | 1.0018 | 0.377 | 0.406 |
| chi3 | 1.0301 | 1.0197 | 1.0121 | 1.0077 | 1.0006 | 0.149 | 0.160 |
| chi4 | 1.0222 | 1.0139 | 1.0086 | 1.0056 | 1.0000 | 0.111 | 0.113 |
| chi7 | 1.0130 | 1.0081 | 1.0051 | 1.0033 | 1.0001 | 0.065 | 0.067 |
| chi5 | 1.0215 | 1.0138 | 1.0086 | 1.0056 | 1.0004 | 0.106 | 0.115 |
| chi8 | 1.0140 | 1.0090 | 1.0056 | 1.0036 | 1.0003 | 0.069 | 0.074 |

So the constant is N2 within 0.2 % in the limit, for odd and even characters alike. The 1/d term has a simple reason: the norm of the lowest state. If K is divided also by (1 + ⟨t²⟩/(8πd)), the ratio at d = 20 is 0.9991 (zeta), 0.9996, 0.9999, 0.9999, 0.9998, 0.9999.

Because the first zero lies at small x, this test does **not** depend on the index n (ln K changes by less than 0.001 between "g only" and "with f1_n" at d = 20 for the characters).

**Along the zeros** K/(N2·C_k) falls below 1 as x grows (panel C of figure 1): ln(K/C) minus its value at the first zero is −0.322 (zeta), −0.561 (chi3), −0.233 (chi4), −0.331 (chi7), −0.276 (chi5), −0.249 (chi8) at x = 0.8, d = 20. This is the same excess as in section 7.2 seen from the other side (the error goes like 1/F²), plus the matrix size (these full runs have κ = 4; a larger matrix changes error/eps by −3.7 % at x = 0.8). So (e′) holds with the same limits as (a′): exact constant, and a slow drift with x that the predicted f1_n does not fully describe.

### 7.7 The odd block, and the numbers of rStation paper 80

*This section answers the check asked by the coordinator. The quotations of paper 80 are taken from `writeup/lit_update_dec24.md`, section 3.4b; I did not read the paper itself.*

Paper 80 reports, for real odd characters, "−ln μ_1 ≈ 4πd − (9/2)·ln d + C with C = −11.4 ± 0.3" over ten runs "in the odd sector", and a free fit with the power 3.8 (and +0.4·ln q), with the remark that their values of d "do not pin" the power.

**Which state is that?** The matrix splits into an even block and an odd block. In all our runs the lowest state of the whole matrix is in the **even** block, also for odd characters. Its eigenvalue is eps (section 7.5; power 3/2 for odd characters). The lowest state of the **odd block** is another state, with a larger eigenvalue; I call it μ. I computed μ for every whole d from 4 to 20 (277 runs). μ also depends on the matrix size: μ(κ)/μ(large matrix) = 1.291 ± 0.043 at κ = 4, 1.094 ± 0.032 at κ = 8, 1.029 ± 0.011 at κ = 16. The values below are corrected.

**1. Their constant is reproduced where they probably measured, but it is not a constant.** C(d) = −ln μ − 4πd + (9/2)·ln d:

| d | 4 | 8 | 12 | 16 | 20 |
|---|---|---|---|---|---|
| chi3 | −12.06 | −11.60 | −11.29 | −11.10 | −10.44 |
| chi4 | −12.03 | −11.51 | −11.28 | −11.00 | −10.77 |
| chi7 | −11.14 | −11.12 | −10.88 | −10.60 | −10.34 |

Mean and sd over the three odd characters: −11.52 ± 0.27 for d = 5 to 10; −11.23 ± 0.23 for d = 8 to 13; −10.93 ± 0.28 for d = 10 to 20; −11.16 ± 0.43 over all d (from −12.06 to −10.34). At a small matrix (κ = 4, not corrected) the same numbers are −11.77 ± 0.25, −11.50 ± 0.23 and −11.42 ± 0.42. So their −11.4 ± 0.3 is what we see too, in a middle range of d. But C rises steadily with d (panel A of figure 3): the power 9/2 is too large.

**2. The power.** With the power 7/2 the same quantity is flat: −13.55 ± 0.24 over all d (panel B of figure 3). Free fit of −ln μ − 4πd = α·ln d + β·ln q + C over the three odd characters:

| range of d | α | β | paper 80 |
|---|---|---|---|
| 4 to 20 (51 values) | −3.72 ± 0.04 | 0.47 ± 0.05 | α = −3.8, β = +0.4 |
| 5 to 10 (18) | −3.68 ± 0.07 | 0.46 ± 0.05 | |
| 8 to 20 (39) | −3.61 ± 0.06 | 0.44 ± 0.05 | |
| 10 to 20 (33) | −3.56 ± 0.09 | 0.42 ± 0.05 | |

So our free fit agrees with their free fit, and with the wider range of d it now fixes the power: between 3.6 and 3.7, error below 0.1. The power 9/2 is excluded. One character at a time (d ≥ 8): 3.39 ± 0.12 (chi3), 3.78 ± 0.07 (chi4), 3.64 ± 0.05 (chi7).

**3. Which index is that?** The power m + 1/2 ≈ 3.5 to 3.7 means an index m near 3 (7/2), a little above it, in the same way as the lowest state is a little above its own prediction. A cleaner test is the ratio μ/eps at the same matrix size, where e^(−4πd) drops out. If the two states have the indices n and n + 2, the ratio grows like d²:

| function | power of d in μ/eps (d ≥ 8) | predicted | (μ/eps) / (δ_(n+2)/δ_n) |
|---|---|---|---|
| zeta | 2.24 ± 0.04 | 2 | 0.636 |
| chi3 | 1.96 ± 0.06 | 2 | 0.354 |
| chi4 | 2.09 ± 0.05 | 2 | 0.494 |
| chi7 | 2.02 ± 0.10 | 2 | 0.838 |
| chi5 | 2.01 ± 0.07 | 2 | 0.167 |
| chi8 | 1.96 ± 0.05 | 2 | 0.264 |

So the lowest odd-block state is **two index steps above** the lowest state, for all six functions. With n = 1 for an odd character this gives 3, power 7/2.

**4. All tests side by side.**

| | lowest state (even block) | | | lowest state of the odd block | | |
|---|---|---|---|---|---|---|
| function | predicted index | from the power of d (β − 1/2, d ≥ 8) | from the shape (mean, d ≥ 8) | predicted index | from the power of d (d ≥ 8) | from the shape (mean, d ≥ 8) |
| zeta | 4 | 4.21 ± 0.07 | 5.10 | 6 | 6.50 ± 0.06 | 7.46 |
| chi3 | 1 | 0.86 ± 0.12 | 1.76 | 3 | 2.89 ± 0.12 | 3.96 |
| chi4 | 1 | 1.12 ± 0.08 | 1.60 | 3 | 3.28 ± 0.07 | 3.84 |
| chi7 | 1 | 1.04 ± 0.07 | 1.73 | 3 | 3.14 ± 0.05 | 3.96 |
| chi5 | 0 | 0.04 ± 0.07 | 0.63 | 2 | 2.12 ± 0.06 | 2.79 |
| chi8 | 0 | 0.03 ± 0.09 | 0.51 | 2 | 2.07 ± 0.07 | 2.69 |

(The "power" columns are the fitted powers minus 1/2: 4.71, 1.36, 1.62, 1.54, 0.54, 0.53 and 7.00, 3.39, 3.78, 3.64, 2.62, 2.57. The shape of the odd-block state was fitted with t·Λ(t)·exp(d·g + f1_m).)

**Answer to the question "which n do both tests choose, and do they agree?"**

- **The power of d** chooses 1 (odd characters), 0 (even characters), 4 (zeta) for the lowest state, and 3, 2, 6 (to 6.5) for the lowest odd-block state. For the characters this agrees with the prediction within 0.3.
- **The shape** gives numbers that are 0.5 to 1.1 higher than the power test, in every one of the 12 cells, the two zeta cells included (where 4 and 6 are the published indices).
- So the two tests **do not agree with each other as they stand**: the shape reads higher. They agree on the order and on the steps: +2 from the even block to the odd block, +1 from even to odd characters, +3 from odd characters to zeta.
- **Against the allowed lists** (steps of 4 inside one block): for an odd character the lowest state can be 1 or 3 or 5 …; the power (0.86 to 1.12) and the shape (1.6 to 1.8) both say 1, not 3. For an even character, 0 or 2 …; the power (0.03, 0.04) and the shape (0.5, 0.6) both say 0, not 2. The lowest odd-block state is 3 for odd characters and 2 for even ones.
- **Against rStation paper 80:** their −11.4 ± 0.3 and their free power 3.8 are both reproduced. Their fixed power 9/2 is not supported once d goes up to 20; the data give 3.6 to 3.7, nearest to 7/2. And that number belongs to the odd-block state, not to the lowest state of the matrix, whose power is 3/2.

**5. The first four levels.** The full runs store the lowest levels of both blocks. In order of size they are: even, odd, even, odd. The ratios of neighbours, divided by δ_(m+2)/δ_m with m = n, n + 2, n + 4, are for example 0.481, 0.863, 0.966 (chi4, d = 13) and 0.527, 0.929, 0.917 (chi4, d = 20); over all six functions at d = 13 and 20 they lie between 0.16 and 1.36 and change little from d = 13 to d = 20. This fits a ladder n, n + 2, n + 4, n + 6 that alternates between the blocks, so steps of 4 inside one block: 1, 5 (even block) and 3, 7 (odd block) for an odd character; 0, 4 and 2, 6 for an even character; 4, 8 and 6, 10 for zeta.

---

## 8. Pass / fail

| | prediction | verdict | by how much |
|---|---|---|---|
| (a′) leading | curve g(x) with d = c/q | **PASS** | 0.15–0.26 % for x ≤ 0.8 (0.92 % for chi3); α = 0.999 to 1.006 |
| (a′) next term | f1_n with n = 1 (odd), 0 (even) | **PARTLY** | form and family differences pass (1.11 ± 0.17, 3.31 ± 0.26, 4.42 ± 0.20 against 1, 3, 4); the fitted index is 0.5–0.8 too high for the characters and 1.1 too high for zeta |
| (b′) | identity; same sign below 4πd | **PASS** | identity 1.0000–1.0003 at the first zero; all errors positive up to x = 0.954–1.108 |
| (c′) | method ends at 4πd | **PASS** | 0.95 to 1.14 |
| (d′) | eps ∝ d^(n+1/2)·e^(−4πd) | **PASS** | powers 1.36 ± 0.12, 1.62 ± 0.08, 1.54 ± 0.07 (odd), 0.54 ± 0.07, 0.53 ± 0.09 (even); zeta 4.71 ± 0.07 |
| (e′) | K = N2·C | **PASS** at the first zero | limit 1.0000–1.0018; along the zeros the same drift as in (a′) |
| control | zeta reproduces experiment 24 | **PASS** | K = 0.3460–0.3514; ln K = −1.046 to −1.061 |

---

## 9. Surprises

1. **The matrix size matters much more than expected** (section 6.1): 33 % in eps and 0.5 in the index at κ = 4. The earlier conclusions "n = 2 for odd, n = 1 for even" came partly from this.
2. **The shape test reads too high for every state, the control included** (sections 7.2, 7.7). This is the "unexplained extra factor" of experiment 24 again. It is the same size for the lowest state and for the odd-block state. I did not find its cause.
3. **The constant in the eigenvalue law is not smooth in d.** eps/δ_n(d) jumps by 7–13 % (sd of the logarithm) from one whole d to the next, and often up-down-up. Example, chi5, d = 10 … 20: 32.2, 35.6, 29.7, 33.7, 30.5, 34.3, 30.0, 36.8, 32.8, 35.8, 32.3. The step of ln eps from κ = 8 to κ = 16 is the same for all 102 cases within 0.019 (sd), so these jumps are not an effect of the matrix size. They limit how well any power of d can be fitted.
4. **chi3 is different at d = 17, 19, 20.** Its fitted index jumps to 1.98, 2.11, 2.75 (1.4–1.6 at the cut-offs nearby), its eps falls below the trend (eps/δ_1 = 11.05 and 9.94 at d = 19, 20 against 13–16 before), and its zero errors drift twice as fast with x (panel C of figure 1). Smaller jumps: chi4 at d = 11 (2.20), chi5 at d = 7 (1.49), chi7 at d = 4 (3.35). The numerics look sound there: the full run at 1600 bits and the eps run of the same matrix size at 640 bits are among the 11 pairs that agree to 1.9e−30, and the index stays high at κ = 4, 8 and 16 (3.26, 3.01, 2.86 at d = 20). Not explained.
5. **K/(N2·C_1) = 1 + ⟨t²⟩/(8πd)**: the 1/d term of the constant has a clean reason (the norm), and the measured b agrees with it within 2–8 %.
6. **Ring points next to a zero** (section 6.2) spoil the curve above x ≈ 0.85.
7. **The odd-block eigenvalue of paper 80 fits the power 7/2 better than 9/2** (section 7.7).

---

## 10. What overlaps with published work

Stated plainly, from the project's own literature notes (`writeup/quote_check_phase2.md`, `writeup/lit_update_dec24.md`):

- **rStation paper 80 (30 October 2026) already states a conjecture for real ODD Dirichlet characters**: the leading exponent of the zero error and the effective cut-off d = c/q, with zeta as a numerical control (after the fact, c = 13). **The closed form of the curve is in rStation paper 81.**
- So these tests of this experiment are **on ground that paper 80/81 already covers**, and should be read as an independent numerical check of it: the leading curve g and the scaling d = c/q for chi3, chi4, chi7 (7.1); the end of the method at 4πd for these characters (7.4); the leading size of their zero errors (7.3). Paper 80 also has the sum rule and the formula for the error of a zero.
- These tests concern things that the two papers, as far as the project's notes go, do not state: **even characters** (chi5, chi8), **the next-order term f1_n** and its index, **the constant N2**, and **the power of d for the lowest (even-block) state**. The literature update of 24 December lists "the term f1 with index 0 or 1" and "even characters" as not found. That is a statement about that search. It is not a claim that these are new.
- Paper 80's eigenvalue formula (power 9/2, C = −11.4 ± 0.3, free power 3.8) is about the odd block; section 7.7 compares with it.
- Nothing in this report is a proof.

---

## 11. Limits

- **The zero errors are numerical, not certified.** The lowest vector is certified as a ball in the full runs, but the zeros are computed for its midpoint. They are stable in all 25 stored digits when the precision is doubled.
- **eps runs above N = 420 and all odd-block runs use midpoint matrices and give a residual bound, not a certificate** that the eigenvalue is the lowest one. Largest relative residual: 2.6e−12 (eps runs), 1.0e−14 (odd-block runs). Where both blocks were computed (146 eps runs), the even block was always lower.
- **The limit of a large matrix is a statistical correction** (mean steps over many cases), not a computed limit for each case. Its error is 1 % in eps and 0.02 in n from κ = 16. For the odd block, most cut-offs above d = 10 have only κ ≤ 8 (errors 3 % in μ, 0.07 in the index).
- **Small range:** d ≤ 20 (c ≤ 160), five real characters with q ≤ 8, 17 whole values of d. The powers of d have errors of 0.05 to 0.17 because of the jumps of section 9, point 3. Half-integer powers that differ by 1 are told apart clearly; a difference of 0.2 is not.
- **The curve cannot be read above x ≈ 0.85** (section 6.2); every statement about the next term is for 0.1 ≤ x ≤ 0.8.
- **The index from the shape is not understood** (too high for every state). So the statement "n = 1 for odd, n = 0 for even" rests on the eigenvalue power and on the family differences, not on the shape alone.
- **The zero-error tests along the zeros** (7.6, second part) use the full runs at κ = 4 to 20 and are not corrected for the matrix size.
- **Paper 80** was not read by me; I do not know its ten values of d or its matrix sizes. The comparison uses only the quoted formula.
- The machine went to sleep several times during the runs; the seconds stored for a few jobs include sleep.

---

## 12. Files

- `experiments/exp26_runs.py`: the runs. Modes: default (full runs), `--eps`, `--odd`, with `--list` and `--job <tag>`.
- `experiments/exp26_analysis.py`: the analysis; it reads only `results/exp26/runs/` and writes the files below.
- `results/exp26/runs/`: 29 full runs, 310 `eps_*` runs, 277 `odd_*` runs.
- `results/exp26/summary.json`: every number of this report.
- `results/exp26/run_analysis.log`: the same as readable text (sections 1 to 9).
- `results/exp26/run.log`, `run_eps.log`, `run_odd.log`: logs of the runs (time, memory).
- `results/exp26/ring_lambda.json`: cached values of Λ at the ring points.
- `results/exp26/fig1_characters.png`: six panels (A curve, B next term as an index, C errors against the full law, D size of the errors, E end of the method, F eigenvalue against d).
- `results/exp26/fig2_matrix_size.png`: eps and the index against the matrix size; the index against d.
- `results/exp26/fig3_odd_sector.png`: the odd-block eigenvalue with the powers 9/2 and 7/2; the ratio of the two lowest levels.

To repeat the analysis: `PYTHONPATH=src ./.venv/bin/python experiments/exp26_analysis.py` (a few seconds, well below 1 GB).
