# Experiment 27: the ladder of low states (report of the experiment helper)

Date: 24 and 25 December 2026. Written by a helper of the coordinator.

Nothing in this report is proved, and nothing is claimed to be new. These are measurements.
Every number comes from a file in `results/exp27/` (see "Files" at the end). The tables are printed
by the script itself (stage `tables`) and are also in `results/exp27/run.log`.

## 0. Short answer

| Hypothesis | Verdict | In one line |
|---|---|---|
| H1 eigenvalue ladder | the index in the brief FAILS; the published index PASSES | k-th even state goes with delta_(4+4k), k-th odd state with delta_(6+4k). The ratio rho is between 1.4 and 12.4 for all 137 low states. With the index 4+2k for the even states the ratio runs over 6 to 54 powers of ten. rho is not converged in the matrix size (too high, see section 2). |
| H2 shape | PARTLY | Each low state number k has exactly k real false zeros (135 of 137 states; the two exceptions are top states). After dividing by Xi, by the false zeros and by G a smooth rest is left. It is small for the first states and grows along the ladder. No fixed index n in G removes it; a freely fitted n is larger than 4+2k and larger than 4+4k. |
| H3 orthogonal polynomials | PASSES, to a stated accuracy | The false zeros are the zeros of the orthogonal polynomials for the weight Xi^2 G^2 to between 0.002% (first states, c = 30) and 6% (top of the ladder). With the weight Xi^2 alone the misfit is 1% to 25%. |
| H4 true zeros in higher states | the identity PASSES; "all errors of one sign" FAILS from k = 3 on | (z - gamma) z F'(z)^2 = eps C holds for every low state, with C between -7.9 and 10.5. For k = 0, 1, 2 all errors are positive (one exception at c = 5). From k = 3 on there are negative errors (4% to 7% of all errors); they sit among or just above the false zeros of the state. Each state follows the zeta zeros to a height that falls along the ladder, down to about 2 pi c. |
| H5 random mixes | a clear rule | A mix of the K lowest even states keeps every zeta zero below 2 pi c as long as its highest state is a low state below the top of the ladder (14 cases, 200 draws each). Its errors are the errors of its highest state. It has between 0 and K - 1 false zeros below 2 pi c, on average 1% to 26% more than (K - 1)/sqrt 3. |
| Extra test (zeros above 4 pi c, formula F29.7) | PASSES for the first states, FAILS for the upper ladder | The zeros of the first quarter of the ladder above 4 pi c give back the index 4 + 4k (c = 30: 4.0, 8.0, 11.4, 15.6, 19.0, 22.8, 26.1). Higher states fall behind (86 for 116 at the top). |

Where these results overlap with public work is said in section 8. In short: H1 is a confirmation of
Andrews, Connes and La Gatta (ACL, arXiv:2611.13129); the count "k false zeros" was seen before by
M. Osman; the structure "Xi times a polynomial, Gram matrix = moments of Xi^2" is in ACL for the limit
of large c.

## 1. What was run

Scripts (all new, nothing else in the project was changed):

- `experiments/exp27_runs.py`: the full spectrum of both parity blocks of the Weil matrix, in ball
  arithmetic, with the eigenvectors of all low states.
- `experiments/exp27_analysis.py`: all tests, one stage at a time (`deltas`, `ladder`, `zeros`, `shape`,
  `ortho`, `mix`, `check2x`, `ndep`, `above`, `summary`, `tables`, `figure`).
- `results/exp27/prolate.py`: prolate functions of every index (a copy of the helper file of experiment 24,
  made general). `results/exp27/probe_time.py`: a small timing probe.

Main runs (table T1 of the log):

| c | N | 4 c ln c | bits | wall time (s) | peak memory (MB) | negative eigenvalues | largest relative radius of a low eigenvalue |
|---|---|---|---|---|---|---|---|
| 5 | 240 | 32 | 1024 | 85 | 634 | 0 | 2.9e-273 |
| 8 | 240 | 67 | 1024 | 86 | 847 | 0 | 7.1e-258 |
| 13 | 240 | 133 | 1024 | 89 | 1087 | 0 | 1.4e-231 |
| 20 | 240 | 240 | 1536 | 2937 | 1444 | 0 | below 1e-300 |
| 30 | 360 | 408 | 2048 | 1675 | 2075 | 0 | below 1e-300 |

Notes on this table.

- The memory of the first four runs is the memory of one process that did eight runs in a row; it grew
  from run to run. One run alone is smaller (c = 20, N = 240: 1061 MB).
- The two long wall times are not real cost. The Mac went to sleep several times that evening (the power
  log shows sleeps of about 15 minutes), and the jobs were paused. The same c = 20 run, done again, took
  150 s. The c = 30 run used 733 s of processor time.
- For c = 30 the size is N = 360, a little below 4 c ln c = 408. N = 408 would have needed about 3.8 GB,
  too close to the 4 GB budget. Section 7 (limits) says what this costs.
- Check runs with other sizes: N = 120, 120, 140, 160, 240 for c = 5, 8, 13, 20, 30, and a third size
  N = 400 for c = 13 (372 s, 1603 MB). One run with twice the precision (c = 8, N = 120, 2048 bits).
- The eigenvalues are midpoints of certified balls. Everything after that (zeros, errors, fits) is
  numerical: computed with 1024 to 2048 bits and checked for stability (section 5), not certified.
- Before every run above 1 GB `tools/memcheck.py` was asked and said OK. No run was stopped by the guard.

Words used below.

- Low state: a state with eigenvalue below 0.01 (the limit ACL use).
- k: the number of a state inside its parity block, k = 0, 1, 2, ... (k = 0 is the lowest).
  m: the place of a state in the list of all low states of both blocks, m = 0, 1, 2, ...
  The two blocks alternate (even, odd, even, ...), so m = 2k for even states and m = 2k + 1 for odd states.
- delta_n: the deficit of the prolate function of index n, delta_n = 1 - |chi_n|, where chi_n is the
  eigenvalue of the Fourier transform cut to the window [-lambda, lambda], c = lambda^2. This is the
  definition of ACL (section 2.3). I computed the exact values from the prolate functions (Legendre series,
  240 to 290 digits), not from the leading formula. Check: for c = 5 my values of -ln delta_n for
  n = 4, 8, 6, 10 are 41.185, 27.235, 33.833, 21.261, the same as the four numbers ACL print.
- x = t / (4 pi c): the height in units of 4 pi c. So 2 pi c is x = 0.5.
- False zero: a real zero of the transform F of a state that is not a zeta zero.
- "Follows a zeta zero": F has a zero near it, and the distance is less than 1% of the gap to the next zeta zero.

## 2. H1: the eigenvalue ladder

Result. The index in the brief (k-th even state with delta_(4+2k)) does not work. The pairing that works
is the published one (ACL; also Carachalios, Zenodo 10.5281/zenodo.25004106, who proves upper bounds):

    k-th even state  <->  delta_(4+4k)        k-th odd state  <->  delta_(6+4k)        (k = 0, 1, 2, ...)

In one line: the m-th low state of the whole matrix goes with delta_(4+2m). So "4 + 2k" is right if k
counts all states, even and odd in turn, and wrong if k counts only the even ones.

Spread of the ratio eigenvalue / deficit over all low states, in powers of ten (T3). A good pairing has a small spread.

| pairing | c = 5 | c = 8 | c = 13 | c = 20 | c = 30 |
|---|---|---|---|---|---|
| even: 4+4k (published) | 0.6 | 0.6 | 0.9 | 0.8 | 0.9 |
| even: 4+2k (the brief) | 5.7 | 11.7 | 21.1 | 34.7 | 53.9 |
| odd: 6+4k (published) | 0.2 | 0.4 | 0.7 | 0.7 | 0.8 |
| odd: 5+2k | 4.0 | 9.7 | 19.3 | 32.5 | 51.6 |
| odd: 3+2k | 3.3 | 8.5 | 17.6 | 30.4 | 49.1 |
| odd: 2+4k | 2.6 | 4.3 | 5.8 | 7.1 | 8.1 |

The ratio rho = eigenvalue / deficit with the published pairing (T2):

| c | low even states | low odd states | rho, first even | rho, first odd | rho, second even | rho even: min to max | rho odd: min to max | even and odd alternate |
|---|---|---|---|---|---|---|---|---|
| 5 | 4 | 3 | 7.15 | 5.05 | 3.29 | 1.77 to 7.15 | 3.05 to 5.05 | yes |
| 8 | 7 | 6 | 8.44 | 5.41 | 4.31 | 2.07 to 8.44 | 2.09 to 5.41 | yes |
| 13 | 12 | 11 | 11.34 | 7.79 | 5.33 | 1.44 to 11.34 | 1.70 to 7.79 | yes |
| 20 | 19 | 18 | 11.96 | 8.39 | 6.80 | 1.74 to 11.96 | 1.67 to 8.39 | yes |
| 30 | 29 | 28 | 12.40 | 9.07 | 6.93 | 1.60 to 12.40 | 1.47 to 9.07 | yes |

How rho depends on the place in the ladder and on c (T4; place = m / 2c):

| c | place 0 | place 0.25 | place 0.5 | place 0.75 |
|---|---|---|---|---|
| 5 | 7.15 | 3.20 | 3.05 | 1.77 |
| 8 | 8.44 | 3.48 | 2.64 | 2.20 |
| 13 | 11.34 | 3.38 | 3.09 | 1.82 |
| 20 | 11.96 | 4.58 | 2.67 | 2.56 |
| 30 | 12.40 | 4.52 | 2.97 | 1.99 |

So rho is largest for the lowest state, falls quickly over the first tenth of the ladder, and then
slowly to about 1.5 to 2 at the top. Plotted against m / 2c the five cut-offs lie on nearly one curve
(figure, top right). The first value grows with c. All values for every state are in T8 of the log
(for example c = 13: 11.34, 7.79, 5.33, 4.17, 4.22, 4.58, 3.91, 2.85, ... , 1.94, 2.51, 1.44).

Number of low states: c - 1 even and c - 2 odd, at every cut-off (4+3, 7+6, 12+11, 19+18, 29+28).
There is no negative eigenvalue in any run.

Counts (T5), even + odd:

| c | 2c | below 1e-12 | below 1e-3 | below 1e-2 | below 0.1 | first even / odd eigenvalue above the ladder |
|---|---|---|---|---|---|---|
| 5 | 10 | 2 | 6 | 7 | 8 | 0.606 / 0.083 |
| 8 | 16 | 8 | 12 | 13 | 14 | 0.456 / 0.095 |
| 13 | 26 | 17 | 22 | 23 | 24 | 0.428 / 0.096 |
| 20 | 40 | 30 | 36 | 37 | 37 | 0.335 / 0.107 |
| 30 | 60 | 50 | 56 | 57 | 57 | 0.321 / 0.108 |

- Against 2c: the number below 0.1 is 2c - 2 for c = 5, 8, 13 and 2c - 3 for c = 20, 30. The number below
  1e-2 is 2c - 3 everywhere.
- Against F23.2 (grid model, c = 13: 17 states below 1e-12, and 22, 23, 24 below 1e-3, 1e-2, 0.1):
  the exact matrix gives 17, 22, 23, 24. The four numbers agree.
- At every level the number of low even states is one less than the number of deficits delta_n with
  n = 0, 4, 8, ... below that level, and the same for odd states and n = 2, 6, 10, ...
  (for example c = 13, level 1e-2: 12 even states for 13 deficits, 11 odd states for 12 deficits). ACL say this too.

The two gaps (T6). The step from the first to the second even eigenvalue is a little smaller than the step
from delta_4 to delta_8, and the same for the first odd eigenvalue and delta_6:

| c | ln(eps_even(1)/eps_even(0)) | ln(delta_8/delta_4) | difference | ln(eps_odd(0)/eps_even(0)) | ln(delta_6/delta_4) | difference |
|---|---|---|---|---|---|---|
| 5 | 13.174 | 13.950 | 0.776 | 7.005 | 7.353 | 0.348 |
| 8 | 15.462 | 16.134 | 0.672 | 7.969 | 8.415 | 0.446 |
| 13 | 17.495 | 18.250 | 0.755 | 9.081 | 9.458 | 0.376 |
| 20 | 19.500 | 20.065 | 0.565 | 10.003 | 10.357 | 0.354 |
| 30 | 21.159 | 21.742 | 0.582 | 10.878 | 11.191 | 0.313 |

Comparison with the published numbers.

- ACL print for c = 5 and N = 240: -ln eps = 39.219 (first even) and 32.214 (first odd). Mine, same c and N:
  39.219 and 32.214. For the second even and odd state ACL print 26.052 and 20.175 at N = 960; mine at
  N = 240 are 26.045 and 20.128.
- ACL's ranges for c up to 50: "1.40 <= eps(j)/delta_4j <= 11.2" and "1.51 <= eps_odd(j)/delta_(4j+2) <= 8.2",
  largest for the first state and falling to about 1.5, "as essentially the same function of j/lambda^2".
  Mine: 1.44 to 12.40 and 1.47 to 9.07, same shape. My largest values (c = 20 and 30) are above ACL's
  largest. This is an effect of the matrix size, see the next point.
- ACL print the ratio for the first even state: 7.06 at c = 5 (N = 960) and 9.49 at c = 13 (N = 1920).
  Mine: 7.15 at c = 5 (N = 240); at c = 13: 12.84 (N = 140), 11.34 (N = 240), 10.28 (N = 400).
  So my values come down towards ACL's as N grows, but slowly.
- ACL: the second even eigenvalue is above delta_8 by a factor "between 3.3 (c = 5) and 6.2 (c = 50)".
  Mine: 3.29 (c = 5), 4.31, 5.33, 6.80, 6.93 (c = 30). The last two are too high for the same reason.

Dependence on the matrix size N (T7). This is the main weakness of the rho values.

| c | smaller N | main N | eps(smaller N) / eps(main N), lowest state | the same, all low states | rho of the lowest state at the two sizes |
|---|---|---|---|---|---|
| 5 | 120 | 240 | 1.051 | 1.005 to 1.051 | 7.51, 7.15 |
| 8 | 120 | 240 | 1.042 | 1.016 to 1.130 | 8.80, 8.44 |
| 13 | 140 | 240 | 1.132 | 1.020 to 1.184 | 12.84, 11.34 |
| 20 | 160 | 240 | 1.235 | 1.043 to 1.268 | 14.77, 11.96 |
| 30 | 240 | 360 | 1.395 | 1.056 to 1.395 | 17.30, 12.40 |

Third size for c = 13: eps(N = 240) / eps(N = 400) is 1.103 for the lowest state and between 1.013 and
1.103 for all low states. So even at N = 400 (three times 4 c ln c) the eigenvalues still fall.
In plain words: the low eigenvalues go down slowly as the matrix grows, and my rho values are too high,
by about 1% at c = 5, by about 20% at c = 13 (against ACL's N = 1920) and probably by more at c = 20
and 30. The pairing itself is not touched by this: it is a matter of tens of powers of ten, the size
effect is a factor below 1.4.

Verdict for H1. The ladder exists and is the published one. rho is not a constant: it depends on the
place in the ladder (about 12 at the bottom, about 1.5 to 2 at the top), only weakly on c at a fixed
place, and it still depends on N at the sizes used here.

## 3. H2: the shape of the higher states

What was tested. For every low state the values of its transform F at the ring points t_j = 2 pi j / ln c
are exact numbers (they are the components of the eigenvector). I divided them by Xi(t_j), by the
product of (1 - t^2/z_i^2) over the false zeros z_i of the state (for odd states also by t), and by a
model G = exp(c g(x) + f1_n(x)) with
g(x) = 2 pi (x arcsin x + sqrt(1 - x^2) - 1) and f1_n(x) = -(n + 1/2) ln cos(p/2) - (1/2) ln cos p, sin p = x.
What is left should be a constant. "Rest" below means: the natural logarithm of what is left, set to 0 at
the first ring point. A rest of 0.05 is a misfit of 5% in size; a rest of 1 is a factor e.
The range is x up to where the state still follows the zeta zeros.

Result 1: the number of false zeros. A low state number k has exactly k real false zeros and no complex zero
in the range, for 135 of the 137 low states. The two exceptions are at the very top of a ladder:
the top even state at c = 13 (k = 11: 10 real false zeros and 2 complex zeros) and the top odd state at
c = 30 (k = 27: 26 and 2). (Complex zeros are counted in the variable t^2; 2 means one pair.) The states
above the ladder (eigenvalue of order 0.1 to 1; 37 of them were looked at) are different: they have 2 to 34
complex zeros and follow at most 3 zeta zeros, most of them none.
(M. Osman saw the count 0, 1, 2, 3, 4 for the first five states at c = 100, see section 8.)

Result 2: the sign. F / (Xi x product x G) has one sign over the whole range for every low state with the
right count, with one harmless exception (c = 30, odd k = 11: near height 295.58 a ring point lies between
a zeta zero and the zero of the state, which are 0.002 apart there).

Result 3: the rest, and which index n fits. Even states, rest at x = 0.5 (that is at height 2 pi c).
"Same G" uses n = 4 for all states; "brief" uses n = 4 + 2k; "top index" uses n = 4 + 4k, the prolate index
that goes with the state in H1. Last rows: the index that a free fit chooses (least squares for n and a
constant on x <= 0.5), and the largest rest that is left with that n.

c = 13 (T9):

| k | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| same G (n = 4) | 0.036 | 0.207 | 0.374 | 0.559 | 0.743 | 0.970 | 1.200 | 1.472 | 1.765 | 2.133 | 2.542 |
| brief (n = 4 + 2k) | 0.036 | 0.138 | 0.235 | 0.351 | 0.466 | 0.623 | 0.783 | 0.987 | 1.210 | 1.509 | 1.849 |
| top index (n = 4 + 4k) | 0.036 | 0.068 | 0.097 | 0.143 | 0.188 | 0.276 | 0.367 | 0.501 | 0.656 | 0.884 | 1.155 |
| n fitted freely | 5.0 | 9.9 | 14.7 | 20.0 | 25.3 | 31.8 | 38.3 | 46.0 | 54.2 | 64.5 | 75.6 |
| 4 + 4k | 4 | 8 | 12 | 16 | 20 | 24 | 28 | 32 | 36 | 40 | 44 |
| rest with the fitted n | 0.000 | 0.001 | 0.002 | 0.004 | 0.005 | 0.009 | 0.013 | 0.019 | 0.028 | 0.044 | 0.070 |

c = 30, some states (T9):

| k | 0 | 1 | 2 | 5 | 10 | 15 | 20 | 27 |
|---|---|---|---|---|---|---|---|---|
| same G (n = 4) | 0.049 | 0.192 | 0.349 | 0.819 | 1.715 | 2.787 | 4.105 | 7.110 |
| brief (n = 4 + 2k) | 0.049 | 0.123 | 0.210 | 0.472 | 1.021 | 1.746 | 2.718 | 5.238 |
| top index (n = 4 + 4k) | 0.049 | 0.053 | 0.071 | 0.126 | 0.328 | 0.706 | 1.331 | 3.366 |
| n fitted freely | 5.4 | 9.5 | 14.0 | 27.6 | 53.3 | 83.9 | 121.2 | 203.8 |
| 4 + 4k | 4 | 8 | 12 | 24 | 44 | 64 | 84 | 112 |
| rest with the fitted n | 0.000 | 0.001 | 0.001 | 0.003 | 0.010 | 0.026 | 0.059 | 0.254 |

The same pattern holds at c = 5, 8, 20 and for the odd states (T9 in the log). For the lowest state the
rest at x = 0.5 with n = 4 is 0.059, 0.054, 0.036, 0.046, 0.049 for c = 5, 8, 13, 20, 30, and the free fit
gives n = 5.7, 5.5, 5.0, 5.3, 5.4.

In words:

- "Same G for all k" is the worst, the index of the brief (4 + 2k) is in the middle, the top index
  (4 + 4k for even, 6 + 4k for odd states) is the best of the three, at every k and every c.
- But none of the three removes the rest. With the top index the rest at 2 pi c is about 0.05 for the
  first two or three states and grows along the ladder to more than 1.
- A freely fitted index is always larger than the top index: about 1.2 times at the bottom of the ladder
  and about 1.8 times at the top (c = 30: 27.6 for 24, 53.3 for 44, 203.8 for 112). With it the rest on
  x <= 0.5 is below 0.03 for the lower half of the ladder. So the form "Xi times a polynomial with k real
  roots times a smooth factor of the type exp(c g + f1_n)" describes the states well, but the number n in
  it is not the prolate index of the state. It is an effective number, and it grows faster than 4k.
- Putting the factor cos(p/2)^(-4) into the variable instead (polynomials in U = t^2 / cos(p/2)^4, same G
  for all k) gives the same rest as the top index to within 1%. This is the form used in H3.

Result 4: is the polynomial part really a polynomial of degree k? I fitted a polynomial in U to
F / (Xi G) on the ring points with x <= 0.6 (relative least squares; T9, last rows). Degree k - 1 always
fails (largest relative rest 1.0 to 1.7). Degree k leaves 0.04 to 0.06 for k = 0, grows to 0.75 (c = 13,
k = 10) and to 0.97 (c = 30, k = 27). Degree k + 1 is 10 to 70 times better for the first states
(c = 30, k = 0: 0.00077; k = 5: 0.010) and no better at the top. So "degree k" is the right count of
roots, but F / (Xi G) is not exactly a polynomial: a slowly varying extra factor is left.

Verdict for H2: PARTLY. The count and the reality of the false zeros hold. The factor G_k of the brief
(n = 4 + 2k) is not right: n = 4 + 4k is better, and the data ask for an even larger effective n.
The misfit grows along the ladder.

## 4. H3: the false zeros and orthogonal polynomials

What was tested. For a weight w(t) on 0 < t < 0.9 x 4 pi c, build the polynomials in u = t^2 that are
orthogonal for w (even family), and the same with the weight t^2 w(t) (odd family). Compare the k zeros
of the polynomial of degree k with the k false zeros of state k. Four weights:

1. Xi(t)^2 alone. This is the limit of large c in ACL (their Gram matrix is the matrix of moments of Xi^2).
2. Xi(t)^2 G(t)^2 with G = exp(c g + f1_4) (f1_6 for the odd family), polynomials in t^2.
3. The same weight, polynomials in the stretched variable U = t^2 / cos(p/2)^4, zeros mapped back to t.
4. The measured lowest state squared, polynomials in t^2 (no model at all).

The method is the discretised Stieltjes procedure on a Gauss-Legendre grid, in ball arithmetic. Cutting the
weight at 0.75 x 4 pi c instead of 0.9 changes no printed digit.

Largest relative difference between predicted and measured false zeros (T10). Even states:

| c | weight | k = 1 | k = 2 | k = 3 | k = 5 | k = 10 | top state compared |
|---|---|---|---|---|---|---|---|
| 5 | 1. Xi^2 | 8.5e-2 | 8.5e-2 | 1.4e-1 | | | 1.4e-1 (k = 3) |
| 5 | 2. Xi^2 G^2, t^2 | 3.1e-3 | 7.3e-3 | 3.0e-2 | | | 3.0e-2 |
| 5 | 3. Xi^2 G^2, stretched | 1.6e-3 | 3.2e-3 | 1.6e-2 | | | 1.6e-2 |
| 8 | 1. Xi^2 | 5.1e-2 | 4.9e-2 | 6.7e-2 | 1.3e-1 | | 2.5e-1 (k = 6) |
| 8 | 2. Xi^2 G^2, t^2 | 9.8e-4 | 2.2e-3 | 5.6e-3 | 3.1e-2 | | 4.2e-2 |
| 8 | 3. Xi^2 G^2, stretched | 4.6e-4 | 7.0e-4 | 1.8e-3 | 1.3e-2 | | 1.9e-2 |
| 13 | 1. Xi^2 | 3.1e-2 | 2.9e-2 | 3.7e-2 | 4.8e-2 | 1.8e-1 | 1.8e-1 (k = 10) |
| 13 | 2. Xi^2 G^2, t^2 | 3.2e-4 | 7.2e-4 | 1.6e-3 | 4.8e-3 | 5.2e-2 | 5.2e-2 |
| 13 | 3. Xi^2 G^2, stretched | 1.3e-4 | 1.9e-4 | 3.7e-4 | 1.2e-3 | 2.1e-2 | 2.1e-2 |
| 20 | 1. Xi^2 | 2.0e-2 | 1.8e-2 | 2.3e-2 | 2.7e-2 | 1.3e-1 | 2.5e-1 (k = 18) |
| 20 | 2. Xi^2 G^2, t^2 | 1.3e-4 | 2.8e-4 | 5.8e-4 | 1.4e-3 | 1.6e-2 | 1.0e-1 |
| 20 | 3. Xi^2 G^2, stretched | 5.2e-5 | 6.3e-5 | 1.1e-4 | 2.6e-4 | 4.0e-3 | 4.8e-2 |
| 30 | 1. Xi^2 | 1.3e-2 | 1.2e-2 | 1.5e-2 | 1.7e-2 | 7.4e-2 | 2.5e-1 (k = 28) |
| 30 | 2. Xi^2 G^2, t^2 | 5.9e-5 | 1.2e-4 | 2.4e-4 | 5.0e-4 | 5.8e-3 | 9.6e-2 |
| 30 | 3. Xi^2 G^2, stretched | 2.4e-5 | 2.7e-5 | 4.0e-5 | 7.1e-5 | 9.9e-4 | 6.1e-2 |

- Weight 4 (measured lowest state squared) gives nearly the same numbers as weight 2
  (c = 30: 3.5e-5, 1.0e-4, 2.2e-4 for k = 1, 2, 3; 9.6e-2 at the top).
- Odd states: the same picture (c = 30, weight 3: 2.4e-5 for k = 1, 3.0e-5 for k = 2, up to 3.5e-2 for k = 26).
- Over all 125 states with k >= 1 that have the right number of false zeros, weight 3 is off by between
  2.4e-5 and 6.1e-2, weight 2 by between 5.5e-5 and 1.0e-1, weight 1 by between 1.2e-2 and 2.5e-1.
- In height (absolute), weight 3, c = 30, even: 0.00008 for k = 1, 0.0009 for k = 5, 0.024 for k = 10,
  0.97 for k = 21, 8.1 for k = 28 (the largest false zero of that state is at 139.3).
- The predicted zeros are a little below the measured ones.

Example, the one false zero of the second even state (k = 1): measured 3.4936, 3.3667, 3.2956, 3.2587,
3.2368 for c = 5, 8, 13, 20, 30. The polynomial for Xi^2 alone gives 3.1949 for every c (this is the
limit of large c). Weight 3 gives 3.4879, 3.3651, 3.2951, 3.2585, 3.2367.

How the misfit scales (read off the table, not a fit): for the first states the misfit of weight 1 falls
like 1/c (0.085, 0.051, 0.031, 0.020, 0.013), and the misfit of weights 2 and 3 falls like 1/c^2.
Along the ladder it grows, and near the top all weights are off by several percent.

Is this an effect of the matrix size? No. The false zeros hardly depend on N (stage `ndep`):

| c | N compared | relative change of the false zeros, all low states | state even k = 1 |
|---|---|---|---|
| 5 | 120, 240 | 3.7e-5 to 1.9e-4 | 6.0e-5 |
| 8 | 120, 240 | 1.3e-5 to 5.1e-4 | 4.5e-5 |
| 13 | 140, 240 | 2.0e-5 to 5.5e-4 | 2.2e-5 |
| 13 | 240, 400 | 1.0e-5 to 2.3e-4 | 1.8e-5 |
| 20 | 160, 240 | 3.3e-6 to 7.5e-4 | 3.3e-6 |
| 30 | 240, 360 | 1.2e-7 to 5.9e-4 | 4.9e-7 |

At c = 20 the first false zero moves by 3.3e-6 with N, and the misfit of weight 3 there is 5.2e-5
(c = 30: 4.9e-7 against 2.4e-5). So the
misfits in the table are real differences between the states and the model, not truncation.
At every cut-off the change with N is several times smaller than the misfit of weight 3
(c = 13, k = 1: 2e-5 against 1.3e-4; c = 13, k = 10: 2e-4 to 6e-4 against 2.1e-2).

Verdict for H3: PASSES, to the stated accuracy. The false zeros are, to between 0.002% and 6%, the zeros
of the orthogonal polynomials for the weight Xi^2 G^2. The finite-c factor G matters: without it the
misfit is 1% to 25%. The agreement is best for the first states and large c and breaks down slowly
towards the top of the ladder: in the middle of the ladder (k near c/2) it is 0.3% to 0.4% at every
cut-off from 8 to 30, at the top 2% to 6%.

## 5. H4: the true zeros in the higher states

What was tested. For every low state I computed all zeros of its transform F: first as the eigenvalues of
a small matrix, then polished with Newton's method at the full working precision (1024, 1536 or 2048 bits).
Each zeta zero gamma below 1.15 x 4 pi c was paired with the nearest zero z of F. The error is z - gamma.
Then two numbers were computed separately:

- C = (z - gamma) z F'(z)^2 / eps, from the measured error (the left side of the identity);
- J + A, the right side. J is a sum over the ring points, made from the eigenvector; each of its terms
  changes sign at its ring point. A is a sum over the other zeta zeros gamma' with weights 2 F(gamma')^2 / eps,
  cut after 3000 zeros.

Precision. The rule "bits at least 3.5 log2(1/eps_0) + 300" asks for 498, 676, 981, 1415, 2040 bits
(log10 of the lowest eigenvalue: -17.03, -32.37, -58.55, -95.87, -149.63). Used: 1024, 1024, 1024, 1536, 2048.
Stability check (file `h4_check2x.json`): c = 8, N = 120, done with 1024 and with 2048 bits. 562 errors
compared; none changed in its first 6 digits; the largest relative change is 0.0, which means that the two
runs give the same stored digits for every error (12 digits are stored) and every eigenvalue (20 digits). So the errors
below, down to 10^-146, are real properties of the matrices and not rounding. They are numerical,
stability-checked numbers; they are not certified.

Result 1: the identity holds for every low state (T11).

| c | low states | zeta zeros followed, all states | C: min to max | C for k = 0, 1, 2 | worst misfit between C and J + A | Newton failures |
|---|---|---|---|---|---|---|
| 5 | 7 | 45 | -0.91 to 2.66 | -0.02 to 2.35 | 0.024 | 0 |
| 8 | 13 | 213 | -1.41 to 3.82 | 0.77 to 2.45 | 0.017 | 0 |
| 13 | 23 | 842 | -3.91 to 5.85 | 1.03 to 2.72 | 0.023 | 0 |
| 20 | 37 | 2654 | -5.54 to 8.62 | 1.02 to 3.30 | 0.020 | 0 |
| 30 | 57 | 7271 | -7.91 to 10.45 | 1.01 to 3.86 | 0.023 | 0 |

The two sides agree to 0.017 to 0.024 at worst (difference divided by the larger of 1 and |C|). The worst
cases are all at the top of the followed range, where the error is almost 1% of the gap: the identity is
exact only for small errors. For the zeros with an error below one millionth of the gap the two sides agree
much better (c = 20: 2132 such zeros, largest misfit 4.9e-05, median 5.4e-06; c = 30: 6296 zeros, largest
1.1e-04, median 2.4e-05). What is left there comes from cutting the sum A: the weights of the first 3000
zeta zeros add up to 0.917 to 1.000 instead of 1.
So C is of order 1 in size (at most 10.5) for all 11025 followed zeros. But C is not always positive, and it
can be close to 0.

Result 2: the sign of the errors. The error has the sign of C.

| c | negative errors | of followed zeros | share | of these, below the largest false zero of their state | lowest k with a negative error | highest negative error / largest false zero, at most |
|---|---|---|---|---|---|---|
| 5 | 2 | 45 | 4.4% | 0 | 2 | 1.52 |
| 8 | 9 | 213 | 4.2% | 2 | 3 | 1.36 |
| 13 | 47 | 842 | 5.6% | 23 | 3 | 1.40 |
| 20 | 175 | 2654 | 6.6% | 112 | 3 | 1.42 |
| 30 | 519 | 7271 | 7.1% | 377 | 3 | 1.43 |

- For k = 0, 1, 2 every error is positive (the zero of the state lies above the zeta zero), in both blocks
  and at every cut-off. The one exception is the odd state k = 2 at c = 5, which is the top state of that ladder.
- The even state k = 3 has exactly one negative error at every cut-off: at the first zeta zero 14.13,
  which lies just above its largest false zero (11.33, 10.40, 10.08, 9.94, 9.86). Its C there is
  -0.91, -0.75, -0.40, -0.18, -0.04 for c = 5, 8, 13, 20, 30. So this negative value shrinks as c grows.
  k = 4 has no negative error at c = 13, 20, 30.
- From k = 5 on every state has negative errors, and more of them the higher the state
  (c = 30, even k = 5, 10, 15, 20, 25: 1, 7, 6, 16, 22 negative errors; T13).
- All negative errors lie among the false zeros of their state or a little above them: never higher than
  1.36 to 1.52 times the largest false zero. Above that every error is positive.

So "all errors of one sign" holds for the first three states of each block and fails from k = 3 on.
The rule that replaces it: negative errors only in the stretch where the state has its false zeros
(up to about 1.5 times the largest one).

Why, in simple words. At low heights A is small and C is nearly J. Each term of J changes sign at a ring
point. For the lowest states the terms add up smoothly to a number a little above 1. A higher state has
false zeros in the lower part of the range, and there J swings between negative and positive values.
Above the false zeros J settles a little above 1, and C then grows slowly through A, as for the lowest state.

One state in full, as an example (c = 20, even k = 10, eps = 2.95e-33; file `zeros_c20_N240.json`).
Its false zeros are at 1.252, 3.756, 6.264, 8.779, 11.311, 16.309, 18.975, 25.521, 29.998, 38.145.

| zeta zero | 14.13 | 21.02 | 25.01 | 30.42 | 32.94 | 37.59 | 40.92 | 43.33 | 48.01 | 49.77 | 59.35 | 77.14 | 101.32 | 143.11 | 182.21 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| error | 4.1e-34 | -6.6e-34 | 5.3e-33 | -9.9e-33 | -1.9e-33 | 6.8e-33 | -1.8e-33 | -1.6e-33 | 3.8e-33 | 3.6e-33 | 7.7e-32 | 7.3e-28 | 6.1e-22 | 5.2e-11 | 1.4e-03 |
| C | 0.170 | -0.354 | 0.204 | -0.141 | -1.016 | 0.372 | -1.236 | -3.758 | 5.621 | 3.056 | 2.086 | 1.441 | 1.325 | 1.491 | 2.486 |
| J | 0.168 | -0.359 | 0.196 | -0.152 | -1.030 | 0.354 | -1.257 | -3.782 | 5.591 | 3.024 | 2.040 | 1.360 | 1.170 | 1.076 | 1.045 |
| A | 0.002 | 0.005 | 0.008 | 0.011 | 0.013 | 0.018 | 0.021 | 0.024 | 0.029 | 0.032 | 0.046 | 0.081 | 0.155 | 0.415 | 1.442 |

Two things to see. In the stretch of the false zeros the error stays about as large as the eigenvalue itself
(10^-34 to 10^-32) and changes sign. Above it the error is positive and grows with height, as it does
for the lowest state. The last column (182.21) is the last zero this state follows to 1% of the gap.

Result 3: how far up each state follows the zeta zeros (T12). "Follows" = error below 1% of the gap to the
next zeta zero. Heights in units of 4 pi c (x = 0.5 is 2 pi c).

| c | lowest state | state in the middle of the ladder | last low state but one | the same, in units of 2 pi c | top low state | fall of the limit per unit of k/c |
|---|---|---|---|---|---|---|
| 5 | 0.764 | 0.690 (k = 1) | 0.598 | 1.20 | 0.398 | 0.41 |
| 8 | 0.843 | 0.717 (k = 3) | 0.561 | 1.12 | 0.431 | 0.45 |
| 13 | 0.894 | 0.727 (k = 6) | 0.566 | 1.13 | 0.202 | 0.43 |
| 20 | 0.913 | 0.736 (k = 9) | 0.550 | 1.10 | 0.330 | 0.43 |
| 30 | 0.944 | 0.774 (k = 14) | 0.518 | 1.04 | 0.100 | 0.47 |

(even states; the odd states give the same picture, all values are in T12.)

- The limit falls step by step along the ladder, nearly on a straight line: about 0.41 to 0.47 for each
  step of k/c by one. Example c = 30, even k = 0, 5, 10, 15, 20, 25, 27: 0.944, 0.879, 0.823, 0.749, 0.680, 0.581, 0.518.
- Every low state except the top one follows the zeta zeros to above 2 pi c. The last state but one
  stops at 1.04 to 1.20 times 2 pi c, and this number comes down towards 1 as c grows.
- The top even state is different: it follows only a few zeros (c = 30: 6 zeros, up to x = 0.100; c = 13: 5 zeros,
  up to 0.202). The top odd state follows to x = 0.524, 0.527, 0.508, 0.483, 0.348.
- Number of zeta zeros followed by one state: the lowest state 9, 23, 51, 96, 173 (c = 5 to 30); at c = 30 the
  state k = 27 still follows 77.
- With the looser test "error below half the gap" the lowest state follows to x = 0.945, 0.942, 0.965, 0.983, 0.992
  (F24.4 measured the same thing for the lowest state and found the end near x = 1).

Size of the errors (T13, c = 30). For the lowest state the error of the first zero is 10^-145.6 for an
eigenvalue of 10^-149.6. Going up the ladder the two come together: k = 10: 10^-78.5 and 10^-78.0;
k = 20: 10^-29.0 and 10^-29.1; k = 27: 10^-7.1 and 10^-4.6. The error of the last followed zero is
always between 10^-1.9 and 10^-3.3, by the definition of "followed".

Where the false zeros are (T12, last lines).

| c | largest false zero of any low state | in units of 2 pi c | ring points below 2 pi c | zeta zeros below 2 pi c | difference | low even states |
|---|---|---|---|---|---|---|
| 5 | 11.33 | 0.361 | 8 | 4 | 4 | 4 |
| 8 | 25.98 | 0.517 | 16 | 10 | 6 | 7 |
| 13 | 46.07 | 0.564 | 33 | 21 | 12 | 12 |
| 20 | 85.66 | 0.682 | 59 | 41 | 18 | 19 |
| 30 | 139.33 | 0.739 | 102 | 73 | 29 | 29 |

- All false zeros of all low states are below 2 pi c: the largest is at 0.36 to 0.74 times 2 pi c, and this
  share grows with c.
- The number of low even states is the number of ring points below 2 pi c minus the number of zeta zeros
  below 2 pi c, exactly at c = 5, 13, 30 and one more at c = 8, 20. This is the count of F23.2
  (and of ACL, as quoted in FINDINGS.md: "Below gamma the zeros undersample ... by exactly lambda^2 modes per sector").
- In the top even state the false zeros below the first zeta zero are nearly evenly spaced, with a spacing
  close to the ring spacing 2 pi / ln c: mean spacing 4.571, 3.170, 2.531, 2.138, 1.870 against
  3.904, 3.022, 2.450, 2.097, 1.847 (3, 4, 5, 6, 7 false zeros below 14.13). So at the top of the ladder
  the states look like the plain ring at low heights, with the zeta zeros added.

Comparison with M. Osman's report (c = 13, first odd state): he found 29 roots for the 29 zeta zeros
below 100, no extra root, errors from 10^-52 to 10^-15. Mine: 29 real zeros for 29 zeta zeros below 100,
0 false zeros, error of the first 10^-51.97, of the 29th 10^-14.57.

A second comparison with his report: the error of the first zero divided by the eigenvalue. He prints,
for c = 13 and N = 100, 7005.193 for the lowest even state and 432.425 for the lowest odd state (quotient 16.200).
Mine at c = 13: 6993.8, 6996.0, 6998.1 (even) and 431.8, 432.0, 432.1 (odd) for N = 140, 240, 400; quotient
16.196, 16.195, 16.197. For the other cut-offs (main N): 2628.9 and 179.8 (c = 5), 4807.5 and 309.3 (c = 8),
8602.5 and 518.9 (c = 20), 9766.1 and 580.7 (c = 30). This ratio changes by at most 0.14% between my two
sizes, while the eigenvalue itself changes by 4% to 40%.

Result 4: dependence on the matrix size N (T15; file `h4_ndep.json`).

| c | the two sizes | low states | relative change of the false zeros | the same, even state k = 1 | states with another number of false zeros | states with another number of followed zeros | largest change of that number |
|---|---|---|---|---|---|---|---|
| 5 | 120, 240 | 7 | 3.7e-05 to 1.9e-04 | 6.0e-05 | 0 | 0 | 0 |
| 8 | 120, 240 | 13 | 1.3e-05 to 5.1e-04 | 4.5e-05 | 0 | 0 | 0 |
| 13 | 140, 240 | 23 | 2.0e-05 to 5.5e-04 | 2.2e-05 | 1 | 2 | 3 |
| 13 | 240, 400 | 23 | 1.0e-05 to 2.3e-04 | 1.8e-05 | 0 | 1 | 3 |
| 20 | 160, 240 | 37 | 3.3e-06 to 7.5e-04 | 3.3e-06 | 0 | 5 | 3 |
| 30 | 240, 360 | 57 | 1.2e-07 to 5.9e-04 | 4.9e-07 | 1 | 6 | 6 |

- The false zeros hardly move with N: by less than 0.08% everywhere, and by less than 0.001% for the first
  states at c = 20 and 30.
- The errors move with the eigenvalue. When N grows, the eigenvalue of a state falls by some factor, and the
  error of every followed zero of that state falls by the same factor (c = 30, change of ln eps and largest
  change of ln error: k = 0: 0.333 and 0.334; k = 5: 0.274 and 0.274; k = 10: 0.224 and 0.233). Near the top of
  the ladder the two differ more (k = 22: 0.160 and 0.632). So the ratio error / eigenvalue does not depend
  on N for the lower part of the ladder.
- The follow limits of single states near the top do depend on N. At c = 30 the last even state but one
  (k = 27) follows 71 zeta zeros at N = 240 and 77 at N = 360, that is to 0.98 and to 1.04 times 2 pi c.
- The top states. The top even state at c = 30 has 27 real false zeros and 2 complex zeros at N = 240, and
  28 real false zeros and no complex zero at N = 360. So whether a top state has its full count can depend
  on N. The two exceptions of H2 do not go away with N: the top even state at c = 13 has 9, 10, 10 real false
  zeros and 2 complex zeros at N = 140, 240, 400, and the top odd state at c = 30 has 26 real false zeros and
  2 complex zeros at N = 240 and at N = 360.

Extra test, asked by the coordinator: the zeros ABOVE 4 pi c against the formula of F29.7 (T16; file `h6_above.json`).
The formula says where zero number j of a state sits above 4 pi c, from the prolate index n of the state:
ring position = j + 2c [e^(-w) - cosh w ln(1 + e^(-2w))] - ((2n + 1)/(4 pi)) arcsin(1/x) + r0, with x = cosh w.
My stored zeros reach x = 1.3, so the test uses 1.05 < x < 1.30 only (8 to 9 zeros per state at c = 8,
17 to 18 at c = 13, 29 to 32 at c = 20, 51 to 56 at c = 30; c = 5 has too few). Nothing is fitted in the main term.
From each state I fitted the one number n. For the even states I used r0 = 1/8, as F29.7 does.

| c = 30, even k | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 8 | 10 | 15 | 20 | 28 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| published index 4 + 4k | 4 | 8 | 12 | 16 | 20 | 24 | 28 | 36 | 44 | 64 | 84 | 116 |
| index fitted from the zeros above 4 pi c | 4.0 | 8.0 | 11.4 | 15.6 | 19.0 | 22.8 | 26.1 | 33.3 | 39.9 | 55.2 | 69.2 | 86.4 |
| misfit of the positions, published index (ring spacings) | 0.21 | 0.20 | 0.22 | 0.21 | 0.25 | 0.28 | 0.37 | 0.50 | 0.72 | 1.52 | 2.50 | 4.97 |
| the same with the index of the brief, 4 + 2k | 0.21 | 0.38 | 0.59 | 0.95 | 1.18 | 1.47 | 1.68 | 2.20 | 2.64 | 3.48 | 4.14 | 4.32 |
| the same with index 4 for all states | 0.21 | 0.68 | 1.24 | 1.93 | 2.50 | 3.12 | 3.66 | 4.84 | 5.95 | 8.45 | 10.76 | 13.58 |
| more zeros than the lowest state, below 4 pi c | 0 | 1 | 2 | 3 | 4 | 4 | 5 | 7 | 8 | 11 | 14 | 17 |
| more zeros than the lowest state, below 1.3 x 4 pi c | 0 | 0 | 1 | 1 | 2 | 2 | 3 | 4 | 5 | 7 | 9 | 12 |
| the formula predicts there (0.559 k) | 0.0 | 0.6 | 1.1 | 1.7 | 2.2 | 2.8 | 3.4 | 4.5 | 5.6 | 8.4 | 11.2 | 15.6 |

- For the first states the zeros above 4 pi c give back the published index, 4, 8, 12, 16, ..., and the
  positions fit as well as for the lowest state (0.2 ring spacings). The index of the brief (4, 6, 8, ...)
  and "one index for all" fit clearly worse. The fitted index is within 2 of the published one for the even
  states k = 0 to 3 (c = 8), 0 to 4 (c = 13), 0 to 5 (c = 20), 0 to 6 (c = 30). This is a second, independent
  reading of the pairing of H1, from zeros in a range that H1 to H5 did not use.
- For the higher states the fitted index falls behind (c = 30: 39.9 for 44, 69.2 for 84, 86.4 for 116), and
  the misfit grows to 5 ring spacings. The formula is a first-order formula in n/c, and for the upper states
  n is not small against c (n goes up to 4c). The range x < 1.3 is also the zone where F29.7 says the formula
  is weakest.
- Counting: state k has k more zeros than the lowest state below 4 pi c, for k up to 3 or 4 at c = 13, 20, 30
  (at c = 8 one fewer); higher states have fewer (c = 30: 8 for k = 10, 17 for k = 28). Below 1.3 x 4 pi c the count is the whole part of the
  predicted 0.559 k for k up to 14 at c = 30, and 1 to 4 less above that.
- Odd states. With the same constant r0 = 1/8 the fitted index of the odd states comes out about 3 too low
  (c = 30: 3.1, 6.4, 10.4, 14.3 for the published 6, 10, 14, 18). An odd state has one more zero, at t = 0,
  that is not in the count j. If it is counted as one half (r0 = 1/8 + 1/2), the fit gives 6.2, 9.5, 13.5,
  17.4, 20.9, 24.5 for 6, 10, 14, 18, 22, 26, and is within 2 of the published index for the odd states
  k = 0 to 2, 0 to 3, 0 to 4, 0 to 5 at c = 8, 13, 20, 30. I chose this half step after seeing the data, so
  for the odd states this is a description and not a test. With r0 fitted freely together with n the index is
  not sharp (c = 30, even: 8.1, 6.9, 13.4, 16.2, 19.8, 22.9), because arcsin(1/x) changes little over this range.

Verdict for H4. The identity (z - gamma) z F'(z)^2 = eps C holds for all low states, with |C| at most 10.5.
"All errors of one sign" holds only for the first three states of each block. From k = 3 on there are
negative errors (4% to 7% of all followed zeros), and they sit where the state has its false zeros. Each state follows the zeta zeros
up to a height that falls nearly on a straight line along the ladder, from 0.76 to 0.94 times 4 pi c for the
lowest state down to about 2 pi c for the last state but one.

## 6. H5: random mixes of the lowest states (the link to experiments 21 and 23)

What was tested. For K = 2, 4, 8, 16 I took the K lowest even states and mixed their transforms with
random numbers: F_mix = a_0 F_0 + ... + a_(K-1) F_(K-1), the a_k independent normal numbers, then scaled to
unit length. 200 draws for every c and K (random seed 27000 + c). Two tests:

- False zeros: the sign changes of F_mix on a grid of step 0.02 that are not within 0.01 of a zeta zero.
- Kept: a zeta zero gamma is "kept" when the first Newton step from gamma, |F_mix(gamma) / F_mix'(gamma)|,
  is below 0.01. This number is also the error of the zero of the mix (to first order).

In 14 of the 18 cases the highest state of the mix is a low state below the top of the ladder. In one case
(c = 5, K = 4) it is the top state of the ladder. In three cases (c = 5, K = 8; c = 8, K = 8; c = 13, K = 16)
the mix contains states above the ladder.

Table (T14; file `h5_mix.json`). "Alone" means: the highest state of the mix, taken alone (from H4).

| c | K | zeta zeros below 2 pi c kept: mean (smallest) | false zeros below 2 pi c: mean (min to max) | (K-1)/sqrt 3 | height of the false zeros / 2 pi c: 10%, 50%, 90% of them below | first lost zero / 2 pi c: mix, alone | log10 error below 2 pi c, median: mix, alone | the same, worst zero: mix, alone | log10 sqrt(eps_K) |
|---|---|---|---|---|---|---|---|---|---|
| 5 | 2 | 4.00 (4) of 4 | 0.69 (0 to 1) | 0.58 | 0.078, 0.143, 0.255 | 1.379, 1.379 | -7.45, -7.45 | -5.05, -5.05 | -5.66 |
| 5 | 4 | 2.73 (1) of 4 | 3.06 (1 to 6) | 1.73 | 0.096, 0.449, 0.970 | 0.968, 0.796 | -2.27, -2.28 | -1.34, -1.34 | -1.32 |
| 5 | 8 | 0.04 (0) of 4 | 4.64 (1 to 8) | 4.04 | 0.110, 0.488, 0.863 | 0.450, - | -0.01, - | 0.40, - | 0.06 |
| 8 | 2 | 10.00 (10) of 10 | 0.72 (0 to 1) | 0.58 | 0.048, 0.086, 0.161 | 1.649, 1.578 | -16.21, -16.21 | -10.38, -10.38 | -12.83 |
| 8 | 4 | 10.00 (10) of 10 | 1.93 (0 to 3) | 1.73 | 0.047, 0.143, 0.264 | 1.384, 1.434 | -10.67, -10.67 | -6.32, -6.32 | -7.23 |
| 8 | 8 | 1.46 (0) of 10 | 10.71 (3 to 16) | 4.04 | 0.121, 0.508, 0.956 | 0.281, 0.281 | -0.83, -0.34 | 0.52, 0.57 | -0.17 |
| 13 | 2 | 21.00 (21) of 21 | 0.73 (0 to 1) | 0.58 | 0.022, 0.052, 0.108 | 1.711, 1.711 | -32.35, -32.35 | -20.88, -20.88 | -25.48 |
| 13 | 4 | 21.00 (21) of 21 | 1.95 (0 to 3) | 1.73 | 0.024, 0.087, 0.161 | 1.634, 1.605 | -26.42, -26.42 | -16.55, -16.55 | -18.86 |
| 13 | 8 | 21.00 (21) of 21 | 4.10 (0 to 7) | 4.04 | 0.031, 0.135, 0.342 | 1.359, 1.312 | -14.75, -14.75 | -8.47, -8.46 | -8.44 |
| 13 | 16 | 1.98 (0) of 21 | 23.10 (13 to 31) | 8.66 | 0.127, 0.573, 0.933 | 0.173, - | -0.82, - | 0.65, - | -0.05 |
| 20 | 2 | 41.00 (41) of 41 | 0.69 (0 to 1) | 0.58 | 0.018, 0.035, 0.072 | 1.840, 1.825 | -54.12, -54.12 | -33.35, -33.35 | -43.70 |
| 20 | 4 | 41.00 (41) of 41 | 1.78 (0 to 3) | 1.73 | 0.018, 0.056, 0.105 | 1.756, 1.743 | -48.01, -48.01 | -28.98, -28.98 | -36.25 |
| 20 | 8 | 41.00 (41) of 41 | 4.37 (0 to 7) | 4.04 | 0.020, 0.087, 0.219 | 1.611, 1.602 | -36.02, -36.02 | -20.62, -20.62 | -23.95 |
| 20 | 16 | 41.00 (41) of 41 | 8.91 (4 to 15) | 8.66 | 0.031, 0.159, 0.448 | 1.194, 1.173 | -11.52, -11.37 | -5.72, -5.72 | -5.73 |
| 30 | 2 | 73.00 (73) of 73 | 0.64 (0 to 1) | 0.58 | 0.013, 0.025, 0.050 | 1.889, 1.875 | -85.92, -85.92 | -52.13, -52.13 | -70.22 |
| 30 | 4 | 73.00 (73) of 73 | 1.89 (0 to 3) | 1.73 | 0.011, 0.037, 0.068 | 1.809, 1.803 | -79.64, -79.64 | -47.65, -47.65 | -62.00 |
| 30 | 8 | 73.00 (73) of 73 | 4.41 (0 to 7) | 4.04 | 0.012, 0.057, 0.141 | 1.746, 1.737 | -67.26, -67.26 | -38.92, -38.92 | -48.07 |
| 30 | 16 | 73.00 (73) of 73 | 9.10 (5 to 15) | 8.66 | 0.021, 0.107, 0.287 | 1.527, 1.499 | -43.04, -43.03 | -22.60, -22.60 | -25.77 |

The rule, in numbers.

1. True zeros. In all 14 cases where the highest state is a low state below the top of the ladder, every
   zeta zero below 2 pi c is kept, in every one of the 200 draws (10 of 10, 21 of 21, 41 of 41, 73 of 73).
   The mix keeps the zeta zeros up to where its highest state alone follows them: the first lost zero is at
   1.19 to 1.89 times 2 pi c for the mix and at 1.17 to 1.88 for the highest state alone (the two differ by
   at most 0.07). The first lost zero changes little from draw to draw (c = 30, K = 16: between 1.50 and
   1.56 times 2 pi c over all 200 draws; c = 13, K = 2, 4, 8: the same zero in every draw).
2. Accuracy. The errors of the mix are the errors of its highest state: the median and the worst error
   below 2 pi c agree with those of the highest state alone to within 0.15 of a power of ten (most to 0.01).
   In the worst single draw the worst error is 0.1 to 2.3 powers of ten larger than in the middle draw
   (largest: c = 20, K = 8: 10^-18.3 against 10^-20.6).
3. The bound. For a unit mix of states with eigenvalues up to eps_K the squares 2 F_mix(gamma)^2 over all
   zeta zeros add up to at most eps_K. Measured: F_mix(gamma)^2 / eps_K for the zeros below 2 pi c is at most
   10^-6.4 (c = 5, K = 2), 10^-7.9 (c = 8, K = 4), 10^-10.4 (c = 13, K = 8), 10^-8.0 (c = 20, K = 16),
   10^-25.0 (c = 30, K = 16). So the bound holds with 6 to 25 powers of ten to spare, and with up to 54 for
   K = 2 at c = 30. The bound is not what sets the error. The position error is also not sqrt(eps_K):
   the median error is far smaller (c = 30, K = 16: 10^-43.0 against 10^-25.8) and the error of the worst
   zero below 2 pi c is larger or about equal (c = 30, K = 2: 10^-52.1 against 10^-70.2).
   The rule that fits is point 2: take the errors of the highest state from H4.
4. False zeros. A mix of K low states has between 0 and K - 1 false zeros below 2 pi c, never more
   (14 cases, 2800 draws). The mean is 0.64 to 0.73 for K = 2, 1.78 to 1.95 for K = 4, 4.10 to 4.41 for K = 8,
   8.91 and 9.10 for K = 16. That is 1% to 26% above (K - 1)/sqrt 3 = 0.58, 1.73, 4.04, 8.66, closer for large K.
   (K - 1)/sqrt 3 is the known large-degree rule for the number of real zeros of a random sum of orthogonal
   polynomials. I quote it from memory and did not check the source again.
5. Where the false zeros are. Low: half of them lie below 0.025 to 0.16 times 2 pi c at c = 13, 20, 30,
   and nine tenths of them below 0.05 to 0.45 times 2 pi c. A few reach almost to 2 pi c.
6. When the rule breaks. If the mix contains a state above the ladder, nearly all zeros are lost
   (0.04 of 4, 1.46 of 10, 1.98 of 21 kept) and the limit K - 1 no longer holds (up to 8 false zeros for K = 8
   at c = 5, up to 16 for K = 8 at c = 8, up to 31 for K = 16 at c = 13).
   If the highest state is the top state of the ladder (c = 5, K = 4) some zeros are lost (2.73 of 4 kept),
   because that state alone follows the zeros only to 0.80 times 2 pi c.

The link to experiment 21. The rule of F21.1 for the number of false lines is "number of even states of
the exact system whose energy lies below the energy shift, minus 1". Here this number, K - 1, is the largest number a mix of K states can have, and it has exactly this
meaning: the mix is Xi times G times a polynomial of degree K - 1 in t^2 (to the accuracy of H2 and H3), and
a polynomial of degree K - 1 has at most K - 1 positive roots. A uniform random mix has fewer on average,
about (K - 1)/sqrt 3. F21.2 ("In this first stage no true zero is lost") is point 1.

The link to experiment 23. F23.1: a random mix of the whole low sector shows every zeta zero below 2 pi c
and none above, with a sharp edge. The ladder explains the edge in numbers: the low states follow the zeta
zeros to a height that falls along the ladder, from 0.76 to 0.94 times 4 pi c for the lowest state to
1.04 to 1.20 times 2 pi c for the last state but one (section 5). A mix of all of them keeps only what all
of them have, so it stops just above 2 pi c. The count of F23.2 (about 2c states in the sector) is in
section 2 (2c - 3 states below 0.01), and the count "ring points minus zeta zeros below 2 pi c" is in section 5.
The cavity of experiment 23 also mixes in states above the ladder with small weights; this experiment did
not test weighted mixes.

Limit of the grid test: when a false zero and a zeta zero fall into the same grid cell the grid test loses
both. This happened in at most 2.5% of the draws of a case (c = 20, K = 16: on average 40.975 of 41 zeta
zeros found by the grid test). So single counts of false zeros can be too small by one. The "kept" test
does not have this problem.

## 7. Surprises and limits

Surprises (things I did not expect when I started).

1. The index. "4 + 2k" for the k-th even state is off by tens of powers of ten; the published pairing
   (4 + 4k even, 6 + 4k odd) is right. The same index comes out a second time from the zeros above 4 pi c.
2. rho is not one number. It is about 12 at the bottom of the ladder and 1.5 to 2 at the top, and against
   m / 2c the five cut-offs lie nearly on one curve. ACL say the same.
3. The low eigenvalues converge slowly with the matrix size. Between my two sizes they change by 4% to 40%,
   and at c = 13 still by 10% between N = 240 and N = 400. My rho values for c = 13, 20, 30 are therefore too
   high. (F29.7 of the project gives a possible reason: F^2 falls only like 1/t^2 above 4 pi c, so the zeros
   above the top of the matrix still carry a share of the eigenvalue.) The zeros behave much better: the false
   zeros move by less than 0.08%, and the ratio error / eigenvalue by at most 0.14% for the first zero.
4. Exactly k false zeros, all real, for 135 of 137 low states, and all of them below 2 pi c
   (the largest at 0.36 to 0.74 times 2 pi c).
5. The index in the smooth factor G. A free fit asks for an index 1.2 to 1.8 times larger than the prolate
   index 4 + 4k. So the simple form Xi P_k G_k with G_k = exp(c g + f1_n) is good only for the first states.
   (The coordinator notes that experiment 26 saw an index that reads too high for Dirichlet characters as well.)
6. The orthogonal polynomials work better than the shape fit suggests: with the weight Xi^2 G^2 they give
   the false zeros to 0.002% to 0.1% in the lower third of the ladder at c = 30. The model weight in the
   stretched variable is even a little better than the measured lowest state squared in the plain variable.
7. Negative errors. From k = 3 on some zeros of a state lie below their zeta zero. They are all in the
   stretch of the false zeros. There the error is flat, about the size of the eigenvalue. For the state k = 3
   the one negative value of C shrinks with c (-0.91, -0.75, -0.40, -0.18, -0.04).
8. The follow limit falls on a straight line along the ladder, and the last state but one stops just above
   2 pi c. This is the edge of experiment 23 seen state by state.
9. The top state of each ladder is a different kind of state: it follows few zeros, and at low heights its
   false zeros are spaced like the plain ring.
10. A mix has the errors of its highest state. The bound from the eigenvalue is true but far from sharp
    (6 to 54 powers of ten to spare), and sqrt(eps) is not the right size either.
11. The half step for the odd states above 4 pi c (section 5, extra test).
12. A practical one: the Mac went to sleep during two long runs, which made one of them look 20 times slower
    than it is. After that I started my long jobs with `caffeinate -i`, which keeps the Mac awake while the job runs.

Limits.

- Matrix size. N = 240 for c = 5 to 20 and N = 360 for c = 30 (0.88 times 4 c ln c; N = 408 did not fit the
  memory budget). The eigenvalues are not converged in N: the lowest one changes by 5%, 4%, 13%, 24%, 40%
  between the two sizes used for c = 5, 8, 13, 20, 30. What depends on this: every rho value (too high; at
  c = 30 probably by more than a third), the two gaps of T6 a little, single follow limits near the top of the
  ladder (up to 6 zeros), and the zero count of a top state. What does not: the pairing, the counts of low
  states, the false zeros (below 0.08%), the ratio error / eigenvalue, the signs.
- Certified against numerical. Only the eigenvalues are certified (ball arithmetic). The zeros, the errors,
  the constants C, the fits and the polynomial zeros are numerical. They were checked for stability at one
  case (c = 8, N = 120, twice the precision: no change in the 12 stored digits) and by the identity C = J + A.
- "Low state" means eigenvalue below 0.01. The top state of a ladder is close to this line
  (10^-2.0 to 10^-3.3 at c = 30), and its properties depend on N.
- "Follows" means 1% of the gap to the next zeta zero. Another level moves the limits (half the gap: the
  lowest state follows to x = 0.94 to 0.99 instead of 0.76 to 0.94).
- H2: the "rest" is measured from the first ring point and up to the follow limit; the free index is a least
  squares fit on x <= 0.5; the polynomial fits use x <= 0.6. Other ranges give other numbers. The model G
  has no free number, but it is a leading formula and has no error bound.
- H3: weights on 0 < t < 0.9 x 4 pi c; index 4 (even) and 6 (odd) in the weight; no error bound.
- H4: the sum A is cut after 3000 zeta zeros (their weights add up to 0.917 to 1.000). The identity is a
  first-order statement; near the follow limit the two sides differ by up to 0.024.
- H5: 200 draws per case, even states only, uniform random mixes only (no weights as in a real cavity),
  K up to 16, grid step 0.02; "kept" is a first-order Newton estimate; the rule (K - 1)/sqrt 3 is quoted
  from memory.
- Extra test above 4 pi c: only 1.05 < x < 1.30, at most 56 zeros per state, c = 5 left out; the half step
  for the odd states was chosen after seeing the data.
- Cut-offs 5 to 30 only. No error bars: every number is one computation, not a mean over runs
  (except the 200 draws of H5).
- I did no literature search of my own. Section 8 rests on the coordinator's note and on
  `writeup/lit_update_dec24.md` (section S7, 3.2, 3.3) and `FINDINGS.md`.

## 8. What is already public, and where this experiment overlaps

Nothing in this report is claimed to be new, and nothing is proved. The overlaps I know of:

- H1 (the ladder). Andrews, Connes and La Gatta (ACL, arXiv:2611.13129) have the pairing of the even states
  with delta_4j and of the odd states with delta_(4j+2), the ranges "1.40 <= eps(j)/delta_4j <= 11.2" and
  "1.51 <= eps_odd(j)/delta_(4j+2) <= 8.2", and the remark that the ratio is "essentially the same function
  of j/lambda^2 for all lambda". I. Carachalios (Zenodo 10.5281/zenodo.25004106) proves upper bounds for the
  whole ladder; for the full form without parity his index is 2j + 2, which is the "4 + 2k" of the brief when
  k counts all states. My H1 is a confirmation of these, with my own numbers for c = 5 to 30 and with the
  dependence on N. Where the same number exists on both sides it agrees (c = 5: -ln eps = 39.219 and 32.214).
- H2, the count of false zeros. M. Osman (GitHub report, 14 August 2026) found 0, 1, 2, 3, 4 unmatched roots
  for the first five states at c = 100 in two of his three cells (0, 1, 3, 3, 13 in the third) and writes
  "no quantitative law is claimed". ACL have, for the limit of large c, "xi(s+1/2) q_h(s^2) with q_h a
  polynomial of degree <= K-1". What my runs add as a measurement: the count k for 135 of 137 low states at
  c = 5 to 30, that the false zeros are real, and where they are.
- H3. ACL: in the same limit the Gram matrix is the Hankel matrix of the even moments of Xi^2, and the second
  even eigenvector is xi times a polynomial of degree one in s^2. This is the structure of orthogonal
  polynomials for the weight Xi^2, although ACL do not use these words and say nothing about the zeros of
  the higher states. What my runs add as a measurement: the factor G in the weight (Xi^2 G^2 instead of Xi^2
  brings the misfit of the false zeros from 1% to 25% down to 0.002% to 6%), and the comparison of the
  positions. The factor G itself is the project's F24 (see `FINDINGS.md` for what is public about it).
- H4. The error identity for the lowest state is F24.7 of the project; its leading form is public
  (Chehda, Zenodo 10.5281/zenodo.24659397, and rStation paper 80, as noted in `FINDINGS.md`). Osman has
  "The error tracks the eigenvalue" for the lowest even and odd state, and his two numbers for c = 13 agree
  with mine to 0.2% (section 5). He also notes that the second-lowest vectors give the first zero. What my
  runs add as a measurement: the identity for all low states, the sign rule, the follow limits along the ladder.
- H5. That every near-null vector shares the zeros, and that the whole low sector should be used, is public
  (Joubert, Abdullah; see the table in `FINDINGS.md`). The counts and the edge at 2 pi c are the project's
  F21 and F23. What my runs add as a measurement: the rule "errors of the highest state", the limit K - 1 and
  the mean near (K - 1)/sqrt 3 for the false zeros of a random mix.
- The formula for the zeros above 4 pi c is the project's F29.7 (heuristic, not proved). Experiment 26 of the
  project found the same alternation of the index between the even and the odd block for Dirichlet
  characters (coordinator's note); I did not look at characters.

The literature helper of the project did not find, in public work: the factor G in the weight, the words
"orthogonal polynomials" for these states, or any formula for the positions of the false zeros. "Not found"
means not found by that search.

## 9. Files

Scripts:

- `experiments/exp27_runs.py`: the spectra. One run: `python experiments/exp27_runs.py <c> <N> <bits>`.
- `experiments/exp27_analysis.py <stage> [cut-offs]`: stages `deltas`, `ladder`, `zeros`, `shape`, `ortho`,
  `mix`, `check2x`, `ndep`, `above`, `summary`, `tables`, `figure`.
- `results/exp27/prolate.py`, `results/exp27/probe_time.py`: support files.

Always from the project root, with `PYTHONPATH=src ./.venv/bin/python`.

Results, all in `results/exp27/`:

- `runs/c<c>_N<N>.json`: certified eigenvalues of both blocks and the eigenvectors of the low states
  (c5_N120, c5_N240, c8_N120, c8_N240, c8_N120_b2048, c13_N140, c13_N240, c13_N400, c20_N160, c20_N240,
  c30_N240, c30_N360).
- `deltas.json`: the deficits delta_n. `h1_ladder.json`: H1.
- `zeros_c<c>_N<N>.json`: all zeros of every low state, the pairing with the zeta zeros, errors, C, J, A.
- `h2_shape.json` (H2), `h3_ortho.json` (H3), `h4_check2x.json` (stability), `h4_ndep.json` (dependence on N),
  `h5_mix.json` (H5), `h6_above.json` (zeros above 4 pi c).
- `summary.json`: all numbers of this report in one file.
- `run.log`: the output of every stage in the order it was run, with dates; the tables T1 to T16 are at the end.
- `fig1_ladder.png`: four panels. (a) eigenvalues and deficits along the ladder; (b) rho against the place in
  the ladder; (c) the false zeros of the even states at c = 30 against the zeros of the orthogonal polynomials;
  (d) how far each even state follows the zeta zeros.
