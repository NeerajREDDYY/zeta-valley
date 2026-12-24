# Experiment 29: the valley of the Connes object

Date: 24 December 2026 (the final run ended just after midnight).
Script: `experiments/exp29_connes_valley.py`. Results: `results/exp29/`.
Every number in this report is in `results/exp29/run.log` or in `results/exp29/summary.json`.

## 1. The question

The project has two pictures of the zeta zeros.

- The **valley** (experiments 1, 7, 10, 12). This is a curve V(x). A quantum particle in this valley has a given list of numbers as its energy levels.
- The **Connes operator** at a cut-off c (experiments 3, 18, 19, 24). It is a matrix made from a ring of length L = ln c and the primes up to c. Its eigenvalues are the zeta zeros, to many digits, up to the height 4πc. Above this height they are something else.

This experiment joins the two pictures. It builds the valley whose levels are the eigenvalues of the Connes operator, and compares it with two other valleys:

- (a) the valley of the same number of true zeros,
- (b) the valley of equally spaced levels with the spacing 2π/L (the "plain ring").

**One warning for the whole report.** A valley built from a list of levels has these levels by construction. So a valley can never test the levels. The only content is in how the shapes compare. Section 10 says which results are trivial for this reason and which are not.

## 2. The short answer

1. **Below the height 4πc the Connes valley is the zeta valley.** After a light blur, the two valleys have the same width to 0.002 - 0.003 in x for c = 30, 40, 50. (At the join the valley is about 22 to 32 wide, measured from the centre.) This is expected, because the levels are the same there.
2. **Above 4πc the Connes valley leaves the zeta valley and runs along the ring parabola.** The ring valley is exactly a parabola: V(x) = π/L + (πx/L)². The Connes valley is a little wider than this parabola: by about 0.2 in x just above the join, and by 0.03 at six times the join (c = 13).
3. **The place where they part scales like 4πc, and it gets sharper as c grows.** The widths differ by more than 0.1 from the height 0.958 x 4πc on for c = 13, from 0.974 for c = 30, from 0.990 for c = 50.
4. **The smooth shape has a closed form** (section 7). It needs one extra term, because of point 6 below. With this term it follows the built valley to 0.01 - 0.04 in x for c up to 13. For c = 30 to 50 it is off by 0.2 - 0.3 near the join, because the real join is rounded and the formula has a sharp corner.
5. **Simple relations with L = ln c.** In the zeta valley, the time of one full swing is exactly L at the energy 2πc, and L + ln 2 at 4πc. The half-width at 4πc is close to 2·sqrt(c/π)·(L + 0.079). The ring parabola has the half-width 2·sqrt(c/π)·L there. So at the join the two curves have almost the same width (ratio 1.04, 1.03, 1.02 for c = 13, 30, 50). The Connes valley changes from one curve to the other almost without a step. Only its steepness changes.
6. **A surprise in the level lists: above the join the levels are not the plain ring.** Level number n does not sit at ring position n. It sits at position n + m. The offset m is largest at the join (about 0.61·c) and then falls slowly, roughly like 1/E. On top of this there is a small ripple, and this ripple is made of waves with the frequencies ln q for the prime powers q below c (figure 3b).
7. **Fine structure.** The slow ripples of the Connes valley and of the zeta valley are the same inside the join (the difference holds less than 0.001 of the ripple power for c from 20 on). The fastest ripples are different everywhere, also near the centre, because they are made by the levels above the join. Above the join the ripple of the Connes valley does not die out. It is weaker: about half of the zeta ripple for c = 50.
8. **Damaged systems (small test, c = 13).** If the prime weights get random errors, the valley moves from the zeta valley toward the ring parabola. Even errors of size 1e-40 move it 12% of the way; errors of size 1e-12 move it 65% of the way. This mostly repeats what experiment 21 found, in another language (section 9).

Nothing here is proved, and I did not check the literature. These are measurements.

## 3. Words used

- **Half-width x(V)**: the distance from the centre at which the valley reaches the height V. The valley is symmetric, so its full width is twice this.
- **Join**: the height 4πc.
- **x_join**: the half-width of the smooth zeta valley at the join.
- **Ring spacing**: 2π/L, the distance between two levels of the plain ring.
- **Kept levels**: the stored eigenvalues that are not above the highest ring mode of the matrix, 2πN/L (N is the matrix size). Section 5.1 says why the others are dropped.
- **Blur**: the valley averaged over a small window in x (a Gaussian). All half-widths are read from valleys blurred over 0.3. A raw valley is full of ripples and goes up and down, so it has no clean half-width.
- **Offset m**: level number n sits at the height (n + m) x ring spacing. So m counts how many ring levels are "missing" below this level.
- **m_J = 2c(1 - ln 2) - 11/8**: the offset at the join that follows from the smooth counting formulas (ring count minus zeta count at 4πc).
- **Root mean square**: the usual measure for the typical size of a difference (square it, take the average, take the root).
- **Wavenumber**: how fast a ripple goes up and down along x (2π divided by the length of one wave).

## 4. What was run

**Input.** The eigenvalue lists stored by experiment 24 (`results/exp24/runs/c*_N*.json`, key `all_zeros_of_transform`) for the seven cut-offs c = 5, 8, 13, 20, 30, 40, 50. The true zeros from `data/zeros_float_100000.npy`.

**Extra input made here (part `ncheck`).** Experiment 19 stored the ground state of the operator (60 digits) for two matrix sizes, 240 and 480. From these I computed the eigenvalue lists again with the project's certified routine `zv.ccm.ccm_zeros`. For N = 240 they agree with the stored lists of experiment 24 (largest difference 0 for c = 5, 8, 13 and 4.67e-10 for c = 20). For N = 480 this gives lists that reach much higher, and it shows what depends on the matrix size. It works only for c = 5, 8, 13, 20. For c = 30 and more, 60 digits are not enough.

**Method.** The dressing method of experiment 7, in the form `zv.dress_ode.dressing_valley_ode` (grid step 2.5e-4). It adds the levels one by one to a flat valley. The finished valley has all numbers of the list except the last one as bound levels. Far out it becomes flat at the height of the last number.

**Valleys built.** For each of the seven cut-offs: the Connes valley (kept levels), the zeta valley (the same number of true zeros), the ring valley (the same number of ring levels). For c = 13, 30, 50 also the valley from all stored eigenvalues. For c = 13 also the Connes valley and the zeta valley with 478 levels (matrix size 480).

**Checks.**

- The levels of every finished valley were computed again by shooting (`zv.shoot`). Largest error: between 4.9e-07 and 7.2e-06 for the 21 valleys of the kept lists, 1.7e-05 for the Connes valley with 478 levels.
- For c = 13, 30, 50 an independent solver (the sinc matrix solver `zv.solver`) found all bound levels of the Connes valley again to 1.1e-06, 6.1e-07 and 3.0e-05.
- The zeta valley follows the Wu-Sprung formula of the project to 0.013 - 0.015 in x, and the ring valley follows the parabola to 0.003 - 0.008 in x (after the blur 0.3).
- The closed form of section 7 was compared with a direct numerical integral: largest difference 1.2e-12 in 24 cases.

**Cost.** Everything is double precision, except `ncheck` (the certified high-precision arithmetic of the project). The parts were run one after another, each as its own process, with 2 threads. Time and largest memory of each part in the final run, measured with `/usr/bin/time -l`: `ncheck` 256 s and 292 MB, `levels` 1 s and 195 MB, `smooth` 1 s and 160 MB, `build` 295 s and 274 MB, `compare` 4 s and 631 MB, `wiggle` 3 s and 501 MB, `noise` 163 s and 281 MB, `figures` 2 s and 392 MB, `summary` 0 s and 118 MB. That is about 12 minutes in all, and never more than 631 MB. The memory guard of the project did not stop any run of this experiment. A second complete run from an empty results folder gave exactly the same numbers.

## 5. Two facts about the level lists

These came out before any valley was built. Both matter for the valley.

### 5.1 A few stored eigenvalues are made by the matrix, not by the object

| c | matrix size N | kept levels | dropped | largest stored eigenvalue | highest ring mode / 4πc | levels below 4πc |
|---|---|---|---|---|---|---|
| 5 | 240 | 239 | 1 | 947.4 | 14.91 | 13 |
| 8 | 240 | 239 | 1 | 932.3 | 7.21 | 29 |
| 13 | 240 | 238 | 2 | 2202.4 | 3.60 | 59 |
| 20 | 240 | 234 | 6 | 5222.8 | 2.00 | 108 |
| 30 | 280 | 267 | 13 | 11778.5 | 1.37 | 186 |
| 40 | 400 | 383 | 17 | 21042.9 | 1.36 | 271 |
| 50 | 520 | 499 | 21 | 32946.9 | 1.33 | 361 |

A matrix of size N holds the ring modes up to the height 2πN/L. A few eigenvalues lie far above this height (for c = 50 up to 32,947, when the highest kept level is at 834). They belong to the edge of the matrix. With the matrix size 480 the same level numbers are ordinary ring levels: for c = 13 the two dropped eigenvalues are 706.9 and 2202.4, and levels 239 and 240 of the larger matrix are at 589.8 and 592.0. The larger matrix has its own far eigenvalues at its own edge (for c = 13: 1175.9 and 2344.4, when its highest ring mode is at 1175.8). So I dropped them.

Question 1 asked for the valley of *all* eigenvalues. I built it for c = 13, 30, 50, and it is not a useful picture. The few far levels force a deep narrow hole in the middle:

| c | top level | V at the centre | lowest V | highest V for x < 2 | flat from x = |
|---|---|---|---|---|---|
| 13 | 2202 | -1371 | -1609 | 1651 | 11.8 |
| 30 | 11778 | -6964 | -11251 | 11320 | 8.1 |
| 50 | 32947 | -19381 | -32116 | 32189 | 9.8 |

(The valleys from the kept levels have V at the centre 5.1, 27.5 and 14.8. The valleys from all eigenvalues do have their levels: 100 levels of each were checked, to 3.6e-07, 1.0e-04 and 4.6e-03.) All results below use the kept levels.

Note also the last-but-one column: for c = 30, 40, 50 the stored lists end at only 1.33 - 1.37 times the join. So for the large cut-offs there is little room above the join.

### 5.2 Above the join the levels are not the plain ring

I expected the levels above 4πc to sit on the ring ladder. They do not, in two ways.

**(a) A slow offset.** At the join, m is close to the formula value m_J:

| c | 5 | 8 | 13 | 20 | 30 | 40 | 50 |
|---|---|---|---|---|---|---|---|
| m_J (formula) | 1.69 | 3.53 | 6.60 | 10.90 | 17.04 | 23.17 | 29.31 |
| m just above the join (measured) | 1.88 | 3.61 | 6.60 | 10.83 | 17.21 | 23.24 | 29.46 |

Above the join m does not stay constant. It falls slowly. Divided by m_J and drawn against E/4πc, it is nearly one curve for all cut-offs (figure 2c):

| E / 4πc | 1.03 | 1.06 | 1.10 | 1.14 | 1.20 | 1.30 | 1.50 | 2.00 | 3.00 |
|---|---|---|---|---|---|---|---|---|---|
| 1 / (E/4πc), for comparison | 0.971 | 0.943 | 0.909 | 0.877 | 0.833 | 0.769 | 0.667 | 0.500 | 0.333 |
| c = 13, N = 240 | - | 0.977 | 0.937 | 0.874 | 0.820 | 0.733 | 0.644 | 0.481 | 0.337 |
| c = 13, N = 480 | - | 0.976 | 0.935 | 0.871 | 0.819 | 0.730 | 0.641 | 0.475 | 0.315 |
| c = 20, N = 240 | 0.977 | 0.942 | 0.884 | 0.854 | 0.803 | 0.737 | 0.620 | - | - |
| c = 20, N = 480 | 0.977 | 0.941 | 0.883 | 0.854 | 0.802 | 0.736 | 0.618 | 0.441 | 0.302 |
| c = 30, N = 280 | 0.974 | 0.929 | 0.890 | 0.836 | 0.787 | 0.719 | - | - | - |
| c = 40, N = 400 | 0.965 | 0.926 | 0.879 | 0.834 | 0.781 | 0.712 | - | - | - |
| c = 50, N = 520 | 0.967 | 0.922 | 0.873 | 0.830 | 0.777 | 0.709 | - | - | - |

So m falls roughly like 1/E, a little faster near the join. In words: above the join the levels are a little denser than the ring, and far up they slowly come back onto the ring ladder. The same is seen in the density of the levels (figure 2a): 2π x density - L follows ln(2E/4πc) below the join (the zeta formula) and about (1 - ln 2)/(E/4πc)² above it, for all seven cut-offs on one curve.

The two matrix sizes give the same m near the join (rows N = 240 and N = 480). Higher up the lists of the two matrix sizes drift apart. In ring spacings, the median difference of the same level for c = 13 is 0.0033 between 0.9 and 1.1 times the join, 0.0105 between 1.1 and 1.5, 0.0202 between 1.5 and 2, 0.0427 between 2 and 3, and 0.1429 between 3 and 5. So near the join the levels belong to the object. Far above the join they still depend on the matrix size.

**(b) A fast ripple, made of prime powers.** After the slow offset is taken away, the levels above the join still move around their places by 0.04 to 0.17 ring spacings (for c = 13, N = 480: 0.149 between 1.15 and 1.5 times the join, falling to 0.084 between 4.5 and 6.5 times the join). The spectrum of this ripple has sharp lines at the frequencies ln q for the prime powers q below c, and no lines at the other whole numbers (figure 3b). Line strength, as a multiple of the median of the spectrum:

- c = 13: q = 2: 44, 3: 66, 4: 19, 5: 58, 7: 43, 8: 8, 9: 12, 11: 36. Not prime powers: 6: 1, 10: 1, 12: 2.
- c = 20: q = 2: 35, 3: 24, 4: 13, 5: 26, 7: 14, 8: 4, 9: 12, 11: 10, 13: 10, 16: 1, 17: 8, 19: 7. Not prime powers: 6: 3, 10: 0, 12: 1, 14: 0, 15: 1, 18: 1.

A sum of waves with only these frequencies explains 0.691 (c = 13) and 0.755 (c = 20) of the variance of the ripple. The same number of random frequencies explains 0.039 and 0.075 on average (largest value in 300 draws: 0.164 and 0.248). (At q = c itself the frequency is L, the period of the ring ladder, where the slow offset leaks in. I do not count this line.) The spectrum also shows weaker mirror lines at L - ln q. These come from sampling: the levels are almost equally spaced, so a frequency and its mirror cannot be fully told apart.

This is what one would guess for an operator made of a ring plus prime terms up to c: each prime power below c shifts the ring levels by a small wave. I did not derive it. Below the join the levels are the zeros, whose ripple contains all primes.

## 6. Question 1: the three valleys

Figure 1 shows the three valleys for c = 13, 30, 50, and for c = 13 with the long list (matrix size 480).

### 6.1 Is the ring valley a parabola?

Yes, exactly. Equally spaced levels are the levels of the harmonic oscillator. With the spacing 2π/L and the first level at 2π/L the valley is V(x) = π/L + (πx/L)², and its half-width is (L/π)·sqrt(V - π/L). The built ring valley (a finite list) follows it to 0.003 - 0.008 in x.

### 6.2 Half-widths

Half-width x of the three blurred valleys at the height V:

| V / 4πc | c = 13: Connes | zeros | parabola | c = 30: Connes | zeros | parabola | c = 50: Connes | zeros | parabola |
|---|---|---|---|---|---|---|---|---|---|
| 0.25 | 2.649 | 2.643 | 5.139 | 6.571 | 6.570 | 10.459 | 10.454 | 10.454 | 15.567 |
| 0.50 | 5.700 | 5.693 | 7.323 | 12.255 | 12.254 | 14.827 | 18.649 | 18.647 | 22.043 |
| 0.75 | 8.393 | 8.381 | 8.992 | 17.137 | 17.134 | 18.175 | 25.635 | 25.635 | 27.009 |
| 0.90 | 9.852 | 9.869 | 9.858 | 19.848 | 19.845 | 19.915 | 29.484 | 29.476 | 29.591 |
| 1.00 | 10.580 | 10.814 | 10.396 | 21.340 | 21.576 | 20.995 | 31.687 | 31.899 | 31.193 |
| 1.05 | 10.857 | 11.289 | 10.655 | 21.913 | 22.402 | 21.515 | 32.489 | 33.065 | 31.965 |
| 1.10 | 11.128 | 11.749 | 10.907 | 22.415 | 23.237 | 22.022 | 33.247 | 34.233 | 32.718 |
| 1.20 | 11.610 | 12.664 | 11.396 | - | - | - | - | - | - |
| 1.50 | 12.908 | 15.247 | 12.749 | - | - | - | - | - | - |
| 2.00 | 14.859 | 19.249 | 14.730 | - | - | - | - | - | - |

Reading:

- **Below the join** the Connes column and the zeros column agree. Over all heights below 0.95 x 4πc the difference of the two half-widths (root mean square) is 0.0170 for c = 13, 0.0065 for c = 20, 0.0023 for c = 30, 0.0028 for c = 40, 0.0027 for c = 50. (For c = 5 and 8 it is 0.0734 and 0.0363: these cut-offs have too few zeros below the join to be clean.)
- **The ring parabola is wider than the zeta valley low down, and it crosses the zeta valley just below the join** (near 0.9 x 4πc). Section 7 gives the exact place.
- **At the join itself** the Connes valley is already narrower than the zeta valley, by 0.234, 0.236 and 0.212 in x for c = 13, 30, 50.
- **Above the join** the zeta valley runs away (it is much flatter), and the Connes valley stays within 0.2 - 0.5 of the ring parabola, on its outer side.

The same at a fixed place x, as a difference of heights (Connes valley minus zeta valley, c = 50): -0.16 at 0.95 x_join, +8.56 at x_join, +31.09 at 1.05 x_join, +59.30 at 1.1 x_join. So inside the join the two blurred valleys have the same height to a fraction of one unit, and outside the Connes valley climbs away fast.

### 6.3 Where they part, and how sharp the join is

The height where the two half-widths start to differ by more than a threshold (and stay so), divided by 4πc:

| threshold in x | c = 5 | 8 | 13 | 20 | 30 | 40 | 50 |
|---|---|---|---|---|---|---|---|
| 0.02 | 0.574 | 0.860 | 0.818 | 0.934 | 0.958 | 0.967 | 0.978 |
| 0.05 | 0.830 | 0.880 | 0.919 | 0.950 | 0.965 | 0.975 | 0.984 |
| 0.1 | 0.863 | 0.911 | 0.958 | 0.970 | 0.974 | 0.984 | 0.990 |

In x, for the threshold 0.1 the parting is at 0.963, 0.975, 0.980, 0.988, 0.992 of x_join for c = 13, 20, 30, 40, 50.

So the place of parting, divided by 4πc, moves toward 1 as c grows. A power law fitted to the seven cut-offs gives: height of parting = 10.17 x c^1.055 for the threshold 0.1 and 9.48 x c^1.071 for the threshold 0.05 (a join exactly at 4πc would be 12.57 x c^1). The power is a little above 1 only because the ratio in the table rises toward 1. The relative width of the zone below the join, 1 - E/4πc, shrinks like c to the power -0.99 (threshold 0.1) and -1.14 (threshold 0.05) for c = 13 to 50. These numbers depend on the chosen thresholds, so they are rough.

The sharpness can also be read from the levels alone, without any valley (figure 2b). The height where the error of a Connes level first passes a given part of the local gap between zeros, divided by 4πc:

| error passes | c = 13 | 20 | 30 | 40 | 50 |
|---|---|---|---|---|---|
| 1e-06 of a gap | 0.793 | 0.849 | 0.885 | 0.905 | 0.915 |
| 0.001 of a gap | 0.864 | 0.913 | 0.929 | 0.946 | 0.957 |
| 0.01 of a gap | 0.919 | 0.920 | 0.947 | 0.961 | 0.970 |
| 0.1 of a gap | 0.965 | 0.987 | 0.979 | 0.981 | 0.989 |
| 0.5 of a gap | 1.040 | 0.993 | 0.998 | 0.999 | 1.004 |

The zone below the join where the levels are already slightly wrong gets narrower as c grows: its relative width scales like c to the power -0.67 (threshold 1e-06), -0.83 (0.001) and -0.77 (0.01). The error curve of experiment 24 gives the power -0.67. The levels are wrong by half a gap at 0.99 - 1.04 times 4πc for all cut-offs from 13 on: this is the join.

**Answer to "does the join scale like 4πc".** Yes, within what seven cut-offs can show. Both the valley and the levels put the join at 4πc, with a transition zone below it whose relative width shrinks as c grows.

### 6.4 Above the join

Far above the join only c = 13 with the matrix size 480 has data (up to 6.5 x 4πc). Half-width of the blurred Connes valley against the ring parabola:

| V / 4πc | Connes | ring parabola | Connes - parabola | refined formula - parabola | ideal formula - parabola |
|---|---|---|---|---|---|
| 0.90 | 9.852 | 9.858 | -0.007 | +0.013 | +0.013 |
| 1.00 | 10.582 | 10.396 | +0.186 | +0.431 | +0.431 |
| 1.05 | 10.861 | 10.655 | +0.207 | +0.196 | -0.021 |
| 1.10 | 11.132 | 10.907 | +0.224 | +0.162 | -0.126 |
| 1.20 | 11.613 | 11.396 | +0.218 | +0.141 | -0.222 |
| 1.50 | 12.915 | 12.749 | +0.166 | +0.130 | -0.299 |
| 2.00 | 14.870 | 14.730 | +0.140 | +0.115 | -0.304 |
| 3.00 | 18.143 | 18.052 | +0.091 | +0.086 | -0.272 |
| 4.00 | 20.905 | 20.851 | +0.054 | +0.066 | -0.243 |
| 5.00 | 23.353 | 23.317 | +0.037 | +0.053 | -0.220 |
| 6.00 | 25.577 | 25.545 | +0.032 | +0.044 | -0.203 |

(The two formulas are explained in section 7.)

So above the join the Connes valley is not the ring parabola exactly. It is wider, and it comes closer to the parabola slowly. This is the valley's picture of section 5.2(a): the levels above the join are a little denser than the ring.

A caution: the valley for c = 13 from the long list and the valley from the stored list agree to 0.012 (in units of V, blurred) below 0.9 x 4πc, to 0.107 between 0.9 and 1.5, to 0.232 between 1.5 and 2.5, and to 0.898 between 2.5 and 3.2 times the join. So the upper part of a valley is only as good as the upper part of its level list.

## 7. Question 2: the smooth picture in closed form

**The idea.** The smooth shape of a valley follows from the smooth count of its levels (Abel inversion, the same step that gives the Wu-Sprung valley): the half-width is x(V) = integral of N'(E)/sqrt(V - E) over the energies E below V, where N'(E) is the density of levels.

**The ideal model.** Take the zeta density (1/2π)·ln(E/2π) up to 4πc and the ring density L/2π above. The integral can be done by hand. With a = sqrt(V - 4πc) and s = sqrt(V), for V above 4πc:

    x_ideal(V) = x_zeta(V) - (1/π) · [ (ln 2 - 2)·a + s·ln((s + a)/(s - a)) ]

Here x_zeta(V) is the Wu-Sprung half-width of the project (`zv.smooth.x_of_V`). Far above the join this tends to the ring parabola, (L/π)·sqrt(V).

**The refined model.** The ideal model is not what the levels do (section 5.2a). If the offset falls like m_J·4πc/E, the density above the join is L/2π + m_J·4πc/E², and the integral gives one more term:

    x_refined(V) = x_ideal(V) + m_J · [ a/V + 4πc·ln((s + a)/(s - a)) / (2·V^1.5) ]

Both closed forms agree with a direct numerical integral to 1.2e-12.

**Test against the built valleys** (root mean square distance in x above 1.05 x 4πc, up to where the list allows):

| c | compared up to | ideal formula | refined formula | ring parabola | zeta valley |
|---|---|---|---|---|---|
| 5 | 6.52 x 4πc | 0.1250 | 0.0221 | 0.0349 | 7.6881 |
| 8 | 4.07 | 0.2503 | 0.0142 | 0.0742 | 5.7945 |
| 13 | 2.50 | 0.4320 | 0.0377 | 0.1559 | 3.8559 |
| 13 (N = 480) | 6.5 | 0.3371 | 0.0236 | 0.0965 | 12.1977 |
| 20 | 1.60 | 0.5958 | 0.0853 | 0.2515 | 2.1003 |
| 30 | 1.18 | 0.6835 | 0.1773 | 0.3865 | 0.9334 |
| 40 | 1.17 | 0.8145 | 0.2261 | 0.4596 | 1.0013 |
| 50 | 1.15 | 0.9133 | 0.2704 | 0.5307 | 1.0046 |

The ideal formula is worse than the plain parabola: it puts the Connes valley on the inner side of the parabola, and the built valley is on the outer side (table in 6.4). The refined formula is the best of the four everywhere. It is good to 0.01 - 0.04 where a long stretch above the join is available (c = 5, 8, 13). For c = 30 to 50 only the stretch right above the join is available, and there it is off by 0.18 - 0.27. Figure 2d shows why: the built valley turns away from the zeta valley in a smooth bend that starts just below the join, and the formula has a sharp corner exactly at the join.

**A defect of both formulas.** Just above the join their half-width first gets smaller before it grows (the wall of the valley leans inward). A real valley cannot do this. It happens because the density of levels drops suddenly at the join in the model. The size of this "overhang", ideal / refined: for c = 13 it covers 4.29 / 1.70 energy units and is 0.2221 / 0.0888 deep in x; for c = 50, 9.23 / 3.03 energy units and 0.3297 / 0.1094 in x. The built valley has a steep step there.

**Width at the join, and relations with L.** These follow from the smooth zeta count alone:

| c | L | half-width at 4πc | 2·sqrt(c/π)·(L + ln 8 - 2) | ring parabola at 4πc | ratio | half-width at 2πc | sqrt(2c/π)·(L + ln 4 - 2) |
|---|---|---|---|---|---|---|---|
| 13 | 2.565 | 10.8267 | 10.7585 | 10.3961 | 1.0414 | 5.7100 | 5.6134 |
| 30 | 3.401 | 21.5566 | 21.5117 | 20.9949 | 1.0267 | 12.2454 | 12.1819 |
| 50 | 3.912 | 31.8820 | 31.8473 | 31.1935 | 1.0221 | 18.6579 | 18.6088 |
| 1000 | 6.908 | 249.3283 | 249.3205 | 246.4814 | 1.0116 | 158.8182 | 158.8072 |

(c = 5, 8, 20, 40, 100, 250 are in `run.log`.)

- **Swing time.** The time of one full swing in the zeta valley at the energy E is ln(E/2π). At E = 2πc this is exactly L, the length of the ring. At E = 4πc it is L + ln 2. (For c = 13: 2.5649 and 3.2581, with L = 2.5649.) A particle on the ring parabola needs the time L for one swing at every height. So 2πc is the height where the two valleys have the same swing time.
- **Half-width at the join.** It is close to 2·sqrt(c/π)·(L + ln 8 - 2), and ln 8 - 2 = 0.0794. The ring parabola has 2·sqrt(c/π)·L there (up to a very small term). So the two widths at the join differ only by about the factor 1 + 0.0794/L: the ratio column.
- **Half-width at 2πc.** Close to sqrt(2c/π)·(L + ln 4 - 2), and ln 4 - 2 = -0.6137.
- **Where the two curves cross.** The zeta valley and the ring parabola have the same half-width at 0.8968, 0.9121, 0.9168 times 4πc for c = 13, 30, 50. For large c this tends to e²/8 = 0.9236. (They hold the same number of levels at 1.3052, 1.3360, 1.3453 times 4πc; limit e/2 = 1.3591.)

The last point explains the look of figure 1: the two curves cross just below the join, so the Connes valley can change from one to the other there with almost no step in x. What changes at the join is the steepness.

**Shape above the join as a function of c.** In the refined model the Connes valley is wider than the ring parabola by an amount that grows slowly with c and dies out slowly with the height. At 1.5, 3 and 10 times the join: +0.130, +0.086, +0.025 for c = 13; +0.199, +0.141, +0.041 for c = 30; +0.257, +0.187, +0.055 for c = 50. (The ideal model gives the other sign: -0.299, -0.272, -0.160 for c = 13.)

## 8. Question 3: the fine structure

**In the levels** (figure 3a). Below the join the ripple of the Connes levels is the ripple of the zeros: between 0.3 and 0.9 times the join the levels are shifted from the smooth count by 0.206, 0.233, 0.248 mean gaps (c = 13, 30, 50), the same for both lists (they differ by 6.5e-04, 8.8e-07, 2.6e-09 gaps). Above the join the ripple (around the slow offset) is 0.118, 0.177, 0.208, 0.185, 0.219 ring spacings for c = 13, 20, 30, 40, 50. So it gets smaller at the join, but it does not stop. With the long list for c = 13 it goes on falling slowly, to 0.084 between 4.5 and 6.5 times the join. Its content changes at the join: above, only the prime powers below c are in it (section 5.2b).

**In the valley** (figure 3c). "Ripple" here means the valley minus its own blur over 0.5.

- Size. For c = 50 the ripple of the Connes valley, as a part of the ripple of the zeta valley at the same places, is 0.95 in the inner half (x between 0.1 and 0.5 of x_join), 0.91 between 0.5 and 0.8, 0.79 between 0.8 and 0.95, 0.81 around the join and 0.52 outside (1.05 to 1.2).
- Is it the same ripple? Partly. The two ripples move together with a correlation of +0.80 in the inner half, +0.64 and +0.46 further out, +0.24 around the join and +0.04 outside (c = 50). Without any blur the two valleys differ, inside the join, by 7 to 9 units of V, when the ripple itself is 9.5 to 12 units. So the raw valleys are not the same curve.
- What is the same. The slow part of the ripple. On the stretch x = 2 to 10, the ripples slower than 0.8 times the wavenumber of the join are the same: the difference holds 7.6e-05 of the ripple power for c = 50, 1.3e-04 for c = 40, 9.1e-05 for c = 30, 2.2e-04 for c = 20 (2.5e-03 for c = 13, on a shorter stretch). The same is seen after a blur over 0.1: the difference of the two valleys is then 0.0115 (c = 50), 0.0176 (c = 40), 0.0184 (c = 30) of the blurred ripple. For scale: two zeta valleys built from different numbers of zeros (383 and 499) differ by 0.0071 in the same measure.
- Why. A level at the height E makes ripples with a wavenumber up to about 2·sqrt(E - V(x)) at the place x. So the fastest ripples everywhere in the valley, also near the centre, come from the highest levels. These are the levels above the join, where the two lists differ.
- The fastest ripples. On the same inner stretch, ripples faster than 1.1 times the wavenumber of the join can only come from levels above the join. In this range the Connes valley has 0.414 (c = 13) and 0.110 (c = 8) of the ripple power of the zeta valley. So the levels above the join make weaker ripples than true zeros would. (Only these two cut-offs have lists that go far enough above the join for this test.)

**Answer.** Below the join the wiggle is the same in its slow part and different in its fastest part. Above the join it does not die out. It gets weaker (in the valley about half of the zeta ripple for c = 50; in the levels 0.118 against 0.206 for c = 13 and 0.219 against 0.248 for c = 50) and it changes its content from "all primes" to "the prime powers below c".

## 9. Question 4: damaged systems (a small test)

The code of experiment 21 solves these systems only at small sizes. I used it (`experiments/exp21_environment.py`) at c = 13 with the matrix size 80 for all systems of the table below, and I also used the 40 random-prime draws that experiment 21 stored. So this is a small test.

For each system I built the valley of its levels and measured where it lies between the zeta valley and the ring parabola, for heights from 15 to 0.9 x 4πc. The number p is 0 on the zeta valley and 1 on the ring parabola.

| system | p | levels below 0.9 x 4πc |
|---|---|---|
| true zeros alone | -0.006 | 51 |
| plain ring ladder alone | +0.996 | 60 |
| exact Connes system | -0.006 | 51 |
| ring without any primes | +0.915 | 58 |
| every prime weight wrong by a random relative error between -η and +η, η = 1e-40 | +0.120 ± 0.039 | 52.8 |
| η = 1e-30 | +0.300 ± 0.057 | 54.4 |
| η = 1e-20 | +0.473 ± 0.034 | 55.2 |
| η = 1e-12 | +0.654 ± 0.025 | 57.4 |
| η = 1e-08 | +0.724 ± 0.041 | 57.2 |
| η = 1e-06 | +0.754 ± 0.041 | 57.6 |
| η = 1e-04 | +0.821 ± 0.047 | 58.2 |
| η = 1e-03 | +0.835 ± 0.040 | 58.2 |
| η = 1e-02 | +0.876 ± 0.025 | 58.4 |
| η = 1e-01 | +0.896 ± 0.026 | 58.4 |
| η = 1 | +0.913 ± 0.036 | 58.5 |
| random primes (40 stored draws of experiment 21) | +0.941 ± 0.039 | 58.8 |

(Mean ± standard deviation over 8 random draws for each η, and over the 40 draws in the last line. The column of levels is the mean number. Figure 3d shows the mean and the full range.)

Reading:

- The exact system gives the zeta valley. The ring without primes gives almost the ring parabola (p = 0.915, not 1: this system is not exactly the plain ladder).
- The valley moves toward the ring parabola by a similar step for each ten powers of ten of the error, over forty powers of ten. Errors of size 1e-40 are already visible.
- This is mostly a count of levels. The last column moves from 51 (the zeros) toward 60 (the ring): a damaged system has extra levels below the join, and the smooth valley only knows how many levels there are. So this table repeats, in the language of valleys, that the zeros of the exact system come from a very fine balance of the prime weights. It does not add a new fact about the damaged systems.

## 10. What is trivial and what is not

**Trivial, or following from known facts.**

- Every valley has its list as levels. This is the construction. The level checks in section 4 test the code, not the mathematics.
- The ring valley is a parabola. This is the harmonic oscillator.
- "Zeta valley below the join, ring-like above." The smooth shape of a valley at the height V depends only on how many levels lie below V. Experiment 24 showed that the levels are the zeros below 4πc. So the smooth Connes valley must be the zeta valley there. The valley adds no information about the levels.
- The relations of section 7 with L (swing time L at 2πc, the widths, the crossing at e²/8). They are calculus on the smooth counting formula.
- The table of section 9, for the reason given there.

**Not trivial (measured here, not forced by the construction).**

- How sharp the join is in the valley (table in 6.3), and that the bend starts below the join and is rounded.
- That the raw valleys differ inside the join although the levels there are the same, and that the difference sits almost only in the fastest ripples (section 8). The valley at a place x depends on all levels, also on those far above.
- That the levels above the join are not the plain ring: the slow offset that falls roughly like 1/E, on nearly one curve for all cut-offs, and the ripple with lines at ln q for the prime powers below c (section 5.2). This is a statement about the Connes levels, found on the way. The valley shows it as "wider than the ring parabola above the join".
- That the simple closed form (zeta count, then ring slope) gives the wrong side of the parabola, and that one extra term repairs it (section 7).
- That a few stored eigenvalues belong to the matrix edge and make the valley of all eigenvalues useless (section 5.1).

## 11. Limits

- A valley cannot test levels (section 1).
- Only one building method was used (the dressing method). The least-squares method of the project was not run. Two different solvers confirm the levels of the built valleys, but another building method could give a different fast ripple for the same list.
- "The same valley" in this report always means: the same after a blur, or the same slow ripples. The raw curves differ.
- Half-widths are read from valleys blurred over 0.3, and the parting heights use thresholds I chose (0.02, 0.05, 0.1 in x). Other choices move the numbers of the first table in 6.3.
- For c = 30, 40, 50 the lists end at 1.33 - 1.37 times the join, and the valleys can be compared only up to 1.15 - 1.18 times the join. For these cut-offs I could not check how the levels above the join depend on the matrix size (the stored ground states do not have enough digits). The check exists only for c = 5, 8, 13, 20. Everything "far above the join" rests on c = 13 and smaller.
- Far above the join the levels still depend on the matrix size (section 5.2a), and so does the upper part of the valley (end of 6.4).
- The term with m_J in the refined formula is a fit to what the levels do ("m falls like 1/E"). It is not derived, and the table in 5.2 shows that m falls a little faster than 1/E near the join. Both formulas have the overhang defect.
- The prime-power lines of 5.2(b) were measured with the long lists only (c = 13 and 20 are shown; c = 5 and 8 are in `run.log`).
- Question 4 is one cut-off (c = 13), one small matrix size (80), 8 draws for each error size, and only heights below 0.9 x 4πc.
- I did not search the literature. I do not claim that anything here is new, and nothing is proved.

## 12. Files

- `experiments/exp29_connes_valley.py`: the script. Parts: `ncheck`, `levels`, `smooth`, `build`, `compare`, `wiggle`, `noise`, `figures`, `summary`.
- `results/exp29/run.log`: the output of the final run, with the time and the memory of every part.
- `results/exp29/summary.json`: all numbers.
- `results/exp29/fig1_connes_valley.png`: the three valleys for c = 13, 30, 50 and the long view for c = 13.
- `results/exp29/fig2_join.png`: (a) density of the levels, (b) the zone below the join, (c) the offset m above the join, (d) the parting of the valleys.
- `results/exp29/fig3_fine_structure.png`: (a) ripple of the levels, (b) its spectrum with the prime-power lines, (c) ripple of the valley, (d) the damaged systems.
- `results/exp29/levels_N480.json`, `results/exp29/parts/`, `results/exp29/valleys/`: the long level lists, the results of the single parts, and the built valleys (so that the figures can be redrawn without a new run).
