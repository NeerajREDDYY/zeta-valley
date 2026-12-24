# Phase 2, tasks T1 to T5: the theory of the factor between the Connes ground state and Riemann's Xi

Date: 10 December 2026. Written by a helper. Nothing here is a proof.
All scripts and outputs are in `results/exp24/theory_helper/` (list at the end). The project folder was not changed, except for this file.

Words used. c = lambda^2 is the cut-off. gamma = 2 pi c is the prolate parameter. L = ln c. t_j = 2 pi j / L are the ring heights. s = t/c. G_c(t) is the measured ratio of experiment 19. Xi(t) is Riemann's function. eps is the smallest eigenvalue. delta_4 = 1 - |chi_4| is the "leakage" of the prolate function of index 4. "ACL" is the paper of Andrews, Connes and La Gatta (arXiv:2611.13129). "CCM" is Connes, Consani and Moscovici (arXiv:2511.22755).

---------------------------------------------------------------------------------------------------

## The result in short

1. **The curves collapse.** phi_c(s) = (1/c) ln G_c(s c) tends to one function F(s) as c grows.
2. **The function is known in closed form.**

       F(s) = 2 pi ( cos p - 1 + p sin p ),   with  sin p = s / (4 pi).

   The same thing in one line: **d(ln G)/dt = (1/2) arcsin( t / (4 pi c) )**.
   For small s: F(s) = s^2/(16 pi) + s^4/(3072 pi^3) + s^6/(163840 pi^5) + ...
   So the Gaussian factor exp(t^2/(16 pi c)) is the first term. The x^2 term is q = 1/(12 pi c) = 0.0265/c (you measured "about 0.03/c").
3. **Where it comes from.** It is a property of the prolate functions alone. Zeta drops out of the ratio. The Mellin transform of a prolate function obeys an exact three-term recurrence. Its "characteristic equation" gives the arcsin.
4. **There is a turning point at exactly t = 4 pi c (s = 4 pi).** This is twice the prolate parameter gamma. Below it the coefficients follow Xi times G. Above it they stop falling and change sign. At t = 4 pi c the product (G Xi)^2 is exactly of the order exp(-4 pi c), which is the order of the leakage and of eps.
5. **The next term is also known:** ln G = c F(s) + f1(s) + O(1/c), with f1(s) = -(9/2) ln cos(p/2) - (1/2) ln cos p. It gives b - 1 = 13/(16 pi c) = 0.2586/c. You measured 0.31/c. The rest (about 0.03/c to 0.05/c) is a difference between the stored ground states and the prolate guess. Part of it is an effect of the finite matrix size. The part that stays is not explained.
6. **New law for the error of the zeros** (derived here, checked to 4 to 6 digits on our data and to 0.05 digit on the published numbers of ACL at c = 250):

       t_k - g_k = eps x C_k / ( g_k x [xihat'(g_k)]^2 ),   C_k close to 1,

   where g_k is a true zero, t_k the zero of the object, and xihat the spectrum of the unit-norm ground state. With xihat = G Xi / sqrt(16 K2) this reads t_k - g_k = 0.3198 eps C_k / (g_k G^2 Xi'^2). It explains two things that ACL report as empirical: the constant "1.2 x 10^4 eps" for the first zero (the law gives 1.205 x 10^4), and the exponent "1.9" in |Xi'|^-1.9 (it is the exponent 2, applied to G Xi' and not to Xi').
7. **Consequences.** The zeros are reproduced up to a height that tends to 4 pi c = 2 x (2 pi c). Your factor "1.5 to 1.9" tends to 2. The matrix size needed is (L / 2 pi) x 4 pi c = 2 c ln c at leading order. **The constant 2 comes out**, with one condition on a number of order one that I could only check numerically (see T4).

What is solid and what is not is listed in parts (a) to (d) below.

---------------------------------------------------------------------------------------------------

## (a) What I computed from our stored data (T1)

Script: `t1_measure.py`, `t1_tables.py`, `t1_fit.py`. Input: the 14 files `results/exp19/runs/c*_N*.json`. No theory is used in this part.

### Table of phi_c(s) = ln G_c(s c) / c (largest N for each c)

| c | N | s=1 | s=2 | s=4 | s=6 | s=8 | s=10 | s=11 | s=12 | first ring mode with G < 0 |
|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 480 | 0.02117 | 0.08485 | 0.34231 | 0.78230 | 1.42671 | 2.32220 | 2.92982 | (sign change first) | s = 12.49 |
| 8 | 480 | 0.02068 | 0.08287 | 0.33404 | 0.76206 | 1.38500 | 2.24220 | 2.76053 | (sign change first) | s = 12.09 |
| 13 | 480 | 0.02035 | 0.08154 | 0.32851 | 0.74865 | 1.35789 | 2.18979 | 2.71523 | 3.37609 | s = 12.25 |
| 20 | 480 | 0.02020 | 0.08095 | 0.32606 | 0.74275 | 1.34614 | 2.16699 | 2.68033 | 3.27426 | s = 12.48 |
| 30 | 560 | 0.02011 | 0.08057 | 0.32448 | 0.73897 | 1.33869 | 2.15307 | 2.66043 | 3.26406 | s = 12.56 |
| 40 | 800 | 0.02006 | 0.08036 | 0.32361 | 0.73689 | 1.33459 | 2.14540 | 2.64953 | 3.24813 | s = 12.39 |
| 50 | 1040 | 0.02003 | 0.08024 | 0.32314 | 0.73576 | 1.33238 | 2.14130 | 2.64377 | 3.23821 | s = 12.62 |
| F(s), formula | | 0.01990 | 0.07975 | 0.32108 | 0.73084 | 1.32270 | 2.12330 | 2.61855 | 3.19840 | 4 pi = 12.566 |
| s^2/(16 pi) | | 0.01989 | 0.07958 | 0.31831 | 0.71620 | 1.27324 | 1.98944 | 2.40722 | 2.86479 | |

Values between grid points come from a smooth interpolation of ln G / s^2. The smaller N gives the same numbers to 3 or 4 digits. At c = 5 and 8 the last positive ring mode is at s = 11.71, so there is no value at s = 12.

What the table shows.

* **Collapse: yes.** The rows move down towards one curve. The distance to the curve F(s) shrinks like 1/c. Check: c x (phi_c - F) is nearly the same for all c:

| c | s=1 | s=2 | s=4 | s=6 | s=8 | s=10 |
|---|---|---|---|---|---|---|
| 13 | 0.0058 | 0.0233 | 0.0965 | 0.2315 | 0.4575 | 0.864 |
| 30 | 0.0061 | 0.0246 | 0.1018 | 0.2438 | 0.4798 | 0.893 |
| 50 | 0.0062 | 0.0248 | 0.1028 | 0.2460 | 0.4841 | 0.900 |

  So ln G = c F(s) + (a function of s of order one) + smaller terms.
* **The plain Gaussian is not enough at large s.** At s = 12 the Gaussian gives 2.865 and the data give 3.24. F gives 3.198 and the rest is the order-one term divided by c.
* **Leading coefficients, from the data alone.** I fitted ln G / c = A2 s^2 + A4 s^4 + A6 s^6 + A8 s^8 for s below 6 and below 8, for each c, and extrapolated A2 and A4 in 1/c (c from 13 to 50; three ways of extrapolating).
  * A2 = 0.019896 +- 0.00001. The formula says 1/(16 pi) = 0.0198944.
  * A4 = (1.052 +- 0.002) x 10^-5. The formula says 1/(3072 pi^3) = 1.0499 x 10^-5.
  * The slope of A2 in 1/c is 0.0056. The theory of part (b) gives 13/(256 pi^2) = 0.0051 from the prolate functions, plus 0.0003 to 0.001 that is not explained (see T3).
* **Turning point: yes, at s = 4 pi.** G is positive on every ring mode up to s = 12.1 to 12.6 and then starts to change sign. The mean over the seven cut-offs is 12.41. 4 pi = 12.566. The grid step in s is 0.78 (c = 5) down to 0.03 (c = 50), so at c = 30 and 50 the first negative mode (12.562 and 12.624) is within two grid steps of 4 pi. Beyond s = 4 pi the size of the coefficients xi_j stays near exp(-2 pi c) and falls only slowly.
* **The old "break near 0.85 x 4 pi c" is not a break.** That number was the height where ln G leaves the straight line b x by 10%. With the formula, c F leaves the parabola by 10% at s = 0.913 x 4 pi for large c, and a little earlier at small c because of the order-one term. That is the measured 0.81 to 0.90, "growing slowly with c". The curve is still smooth there. The real change of regime is at 4 pi c.
* The old fit ln G = b x + q x^2 (x = t^2/(16 pi c), x below 4), repeated here: (b - 1) c = 0.309, 0.307, 0.288, 0.298, 0.305, 0.303, 0.308 and q c = 0.043, 0.035, 0.031, 0.029, 0.028, 0.028, 0.028 at c = 5 to 50.

---------------------------------------------------------------------------------------------------

## (b) What I derived (T2). The steps, so that they can be checked

"Derived" here means a formal calculation (the WKB method and the saddle point method, without error bounds). Each step that could be tested was tested with numbers; see part (c).

### B1. Scaling

Put z = x/lambda. Then h_{n,lambda}(x) = psi_n(z), where psi_n is the prolate function on [-1, 1]:

    d/dz( (1 - z^2) dpsi/dz ) + (chi_n - gamma^2 z^2) psi = 0,   gamma = 2 pi c,   chi_n = (2n+1) gamma + O(1).

### B2. Zeta drops out

For a function h on [0, lambda], the Mellin transform of E(h) over all u is zeta(w) x M[h](w), with M[h](w) = integral of h(x) x^(w-1) dx and w = 1/2 + i t. For Riemann's h one gets M[h](w) = (1/4) (w(w-1)/2) pi^(-w/2) Gamma(w/2), so zeta(w) M[h](w) = xi(w)/4. This is CCM Lemma 7.1 with the constant 1/4 (ACL, Section 2.6). I checked the constant: 4 x (integral of Riemann's k) = 0.4971207782 = Xi(0).
So

    G(t) = M[h_lambda](1/2 + i t) / M[h](1/2 + i t)     (divided by its value at t = 0).

The ratio does not contain zeta. It compares a prolate function with a Hermite function.
With the scaling, M[h_{n,lambda}](w) = lambda^w m_n(w), where m_n(w) = integral from 0 to 1 of psi_n(z) z^(w-1) dz.
(The CCM guess uses only the window 1/lambda < u < lambda. The difference is of relative size exp(-2 pi c) and matters only above the turning point. I computed both versions; see T3.)

### B3. An exact recurrence in the Mellin variable

Multiply the equation of B1 by z^(w-1) and integrate by parts twice on [0, 1]. The boundary terms at z = 1 vanish because of the factor (1 - z^2). This gives, exactly,

    -(w-1)(w-2) m(w-2) + w(w-1) m(w) + gamma^2 m(w+2) = chi m(w).

It is the prolate operator written in the Mellin variable: the term x^2 shifts w by 2, and x d/dx is multiplication by -w. Numerical check: the two sides agree to 150 to 250 digits (`t2_recurrence_check.py`).
Remark on credit: the structure behind this ("the prolate operator is the square of the scaling operator plus a grading") is in Connes, Consani and Moscovici, arXiv:2310.18423 (search summary only; I did not read it). The use made of it below I did not find anywhere.

### B4. Leading order: the arcsin law and the turning point

Put w = i gamma tau (so tau = t/gamma = s/(2 pi)) and rho = m(w+2)/m(w). For large gamma the recurrence becomes

    rho^2 - tau^2 rho + tau^2 = 0.

For tau < 2 the roots are complex: rho = tau exp(+- i theta), with cos theta = tau/2. The root that joins the Hermite case at small tau is rho = tau exp(i theta).
For the Hermite function the middle term is absent and rho = i tau (theta = pi/2).
Since m(w+2)/m(w) = rho, one has d ln m / dw = (1/2) ln rho. Along the line w = 1/2 + i t this gives d ln|m| / dt = -theta/2. For the Hermite function it gives -pi/4, which is the known decay exp(-pi t/4) of Gamma(w/2). So

    d ln G / dt = pi/4 - theta/2 = p/2,   p = pi/2 - theta = arcsin(tau/2) = arcsin( t/(4 pi c) ).

Integrating from 0 to t: ln G = 2 pi c (cos p - 1 + p sin p) = c F(s). This is the formula of the summary.
**The discriminant tau^4 - 4 tau^2 vanishes at tau = 2, that is t = 2 gamma = 4 pi c.** There the two roots meet. For tau > 2 both roots are real, so |m| stops decaying. This is the turning point.
Numerical check of the roots: at c = 20, tau = 1.8, the true ratio m(w+2)/m(w) is 1.623 + 0.732 i for n = 0; the root is 1.620 + 0.785 i (the difference is the O(1/gamma) correction).

### B5. The same result from a saddle point, with the next term

WKB form of the prolate function, valid for |z| not small, with r = sqrt(1 - z^2):

    psi_n(z) = C_n z^n r^(-1/2) ((1 + r)/2)^(-(n + 1/2)) exp( gamma (r - 1) ).

(Insert psi = exp(gamma S0 + S1) in B1. Order gamma^2 gives S0' = -z/r. Order gamma gives S1' = [(2n+1) - (1 - 2 z^2)/r] / (2 z r), which integrates to the factors shown. For small z it reduces to C_n z^n exp(-gamma z^2/2), the Hermite function.)
Then m_n(w) = integral of psi_n(z) z^(-1/2 + i gamma tau) dz has a saddle point where -z/r + i tau/z = 0, that is

    z^2 = tau exp(i theta),   r = exp(-i p),   cos theta = sin p = tau/2.

The exponent at the saddle, minus the exponent of the Hermite case at its own saddle (z^2 = i tau), is real: gamma (cos p - 1 + p sin p). The second derivative at the saddle is -(1 + r^2)/r^3 = -2 cos p exp(2 i p) (Hermite: -2). Putting all factors together, every phase cancels and

    m_n / m_n(Hermite) = exp( gamma (cos p - 1 + p sin p) ) x [cos(p/2)]^(-(n + 1/2)) x [cos p]^(-1/2) x (1 + O(1/gamma)).

The ratio is real and positive.

### B6. The combination h_lambda

h_lambda is the zero-integral combination of n = 0 and n = 4. At heights t much larger than 1 the n = 4 part is larger by a factor of order t^2 (for the Hermite functions it is the factor 4 w (w - 1) + 3). So, up to relative terms 1/t^2,

    ln G(t) = c F(s) + f1(s) + f2(s)/c + ...,   f1(s) = -(9/2) ln cos(p/2) - (1/2) ln cos p,   sin p = s/(4 pi).

Small s: f1 = (13/16) (s/(4 pi))^2 + ... In the old variable x = t^2/(16 pi c):

    ln G = x (1 + 13/(16 pi c)) + x^2/(12 pi c) + ...   so  b = 1 + 0.2586/c,   q = 0.02653/c    (prolate guess).

f2 was not derived. Its values were measured from the exact prolate functions: f2(s) = 0.0027, 0.011, 0.048, 0.123, 0.28, 0.69 at s = 1, 2, 4, 6, 8, 10.
The first-order result of the earlier helper, M[h_{0,lambda}] = M[h_0] x (1 + (t^2 - 1/2)/(16 pi lambda^2)), agrees with B5 in its t^2 term. The constant -1/2 depends on how h_{0,lambda} is normalised and I did not check it.

### B7. The floor above the turning point (partly derived)

* Value of the exponent at the turning point. F(4 pi) = 2 pi (pi/2 - 1) = pi^2 - 2 pi. Xi falls like exp(-pi t/4). So at s = 4 pi

      (G Xi)^2 = exp( 2c (F(4 pi) - pi^2) ) x powers = exp(-4 pi c) x powers.

  This is exactly the exponential of the leakage delta_4 and of eps. Just below the turning point, with s = 4 pi cos theta, 2c (F - pi s/4) = -4 pi c + 4 pi c (sin theta - theta cos theta), about -4 pi c + (4 pi c/3) theta^3.
* Edge value. The prolate function does not vanish at the edge: psi_n(1)^2 = 2 gamma delta_n (1 + O(1/gamma)). (ACL state it as h_{n,lambda}(lambda)^2 = 4 pi lambda delta_n. My numbers: ratio 0.924, 0.972, 0.993 for n = 4 at c = 5, 13, 50.) The window function therefore has a kink of size sqrt(delta_4) at the ends of the ring. A kink gives Fourier coefficients that fall only like a power of 1/t. This is the floor.
* Rough law for the floor, from the boundary terms of the window function, valid for s well above 4 pi: the squared tail beyond height s c is

      T(s) = (8 a4^2 / (K2 s)) delta_4 = 26.5 delta_4 / s,     a4^2 = 3/2^5.5,  K2 = integral of k(u)^2 du/u = 0.0199845.

  No power of c appears: T and delta_4 carry the same power c^4.5 exp(-4 pi c). Near the turning point this law is too small by a factor 2 to 5 (the two saddle points merge there; I did not derive the uniform formula).

### B8. The law for the error of the zeros

Assumption: the Weil form on the window is the sum over the zeros, QW(f, f) = sum over all zeros g of |fhat(g)|^2, with fhat(t) = integral of f(v) exp(-i t v) dv. This is the explicit formula with all zeros on the line. I checked the constant: for the unit-norm ground state, eps divided by the sum of xihat(g)^2 over the first 3000 zeros and their mirror images is 1.021, 1.038, 1.045 at c = 5, 8, 13 (the missing 2 to 4% is the part of the sum above the 3000th zero). Almost all of eps comes from the heights near and above the turning point: the zeros that the object still gets right give less than 1/13000 of eps.

Steps.
1. The ground state xi satisfies QW(xi, eta) = eps <xi, eta> for every window function eta.
2. Let t_k be the zero of xihat near g_k. Take eta_k with etahat_k(t) = xihat(t)/(t - t_k). It is again the transform of a window function (Paley-Wiener), because xihat(t_k) = 0.
3. Left side: sum over zeros of e_j^2/(g_j - t_k), with e_j = xihat(g_j). The term j = k is xihat'(t_k)^2 (g_k - t_k). Right side: eps times (1/2 pi) integral of xihat^2/(t - t_k), which is -eps J_k/t_k with J_k = 1 + <t^2>/t_k^2 + ...
4. Result:

       (t_k - g_k) t_k xihat'(t_k)^2 / eps = C_k,
       C_k = J_k + (2 t_k^2/eps) x sum over j > 0, j not k, of e_j^2 / (g_j^2 - t_k^2).

   Both parts of C_k are positive, so **t_k > g_k** (ACL observed this sign for all 200 zeros they list). For low zeros C_k is close to 1. It grows smoothly as the height approaches 4 pi c.
5. With xihat = A G Xi and unit norm, A^2 = 1/(16 K2) for large c. So t_k - g_k = 16 K2 eps C_k / (g_k G(g_k)^2 Xi'(g_k)^2), with 16 K2 = 0.31975 and <t^2> = 10.2.

The first-order argument (error proportional to 1/Xi') is replaced by a second-order one because the ground state is a minimum: the values xihat(g_k) at the low zeros are not of size sqrt(eps), they are of size eps/xihat'(g_k).

---------------------------------------------------------------------------------------------------

## (c) What I verified numerically, and to what accuracy (T3 and the checks of T4)

### The prolate functions (independent of the Weil matrix)

Script `prolate.py`: Legendre expansion of psi_0 and psi_4 (symmetric tridiagonal matrix, Rayleigh-quotient iteration, python-flint numbers with 5.6 c + 120 digits). Mellin transform in closed form: integral of z^(w-1) P_k(z) on [0, 1] obeys I_0 = 1/w, I_{k+2} = I_k (w - k - 1)/(w + k + 2). Power series from the differential equation for the incomplete integrals. Checks (`t3_checks.py`):
* residual of the eigen-equation 10^-165 to 10^-209;
* Legendre sum and power series agree to 10^-143 or better at z = 0.3, 0.9, 1;
* Mellin transform against direct quadrature: 10^-28 (t = 3), 10^-11 to 10^-14 (t = 20, limited by the quadrature); Legendre against power series: 10^-36 to 10^-41;
* leakage: delta_4 = 1.29838800872 x 10^-18 at c = 5 and 1.357 x 10^-259 at c = 50. ACL print chi_4 = 0.99999999999999999870161199128 at c = 5 and "1.36 x 10^-259" at c = 50. Same numbers.
* delta_4 divided by Fuchs's leading term: 0.762, 0.905, 0.958, 0.975, 0.987, 0.994 at c = 5, 13, 30, 50, 100, 200.

Two versions of the guess were computed for c = 5, 8, 13, 20, 30, 40, 50 (and 100, 200 on ring modes only), script `t3_compute.py`:
* **model A**: zeta(w) lambda^w m(w), the Mellin transform over all u;
* **model B**: the CCM guess itself, the integral of E(h_lambda)(u) u^(it) du/u over the window only. In closed form: B = lambda^w H_c(w) m(w) - lambda^(-w) sum_m q_m/(2m + w), with H_c(w) = sum over n < c of n^(-w).
A and B agree to 0.0002 or better in ln G up to s = 10 for c of 13 or more (to 10^-8 at c = 30). They differ above s = 11.5.

### The formula against the exact prolate functions (`t3_analysis.py`, `t4_largec.py`)

* One function, n = 0 and n = 4: ln|m_n/m_n(Hermite)| - c F - f1 (with the exponent n + 1/2 in f1), multiplied by c, is the same function of s for c from 13 to 50 (n = 0, at s = 4: 0.0078, 0.0077, 0.0076, 0.0076, 0.0076). So the remainder is of order 1/c, as B5 says. The phase of the ratio is tiny, as B5 says: below 10^-7 for s up to 8 at c = 8 or more, and 10^-56 at c = 50, s = 8.
* The guess (model B): c x (ln G_B - c F - f1) = 0.048 at s = 4 and 0.28 at s = 8 for c = 30, 50, 100 and 200 (four digits of the collapse: 0.0486, 0.0481, 0.0477, 0.0475 at s = 4). At c = 50 and s = 8, ln G_B = 66.5 and the two-term formula is off by 0.006.
* Fit of b and q on the prolate guess: (b - 1) c = 0.283, 0.274, 0.268, 0.265, 0.263, 0.262, 0.261 (limit 0.2586) and q c = 0.041, 0.034, 0.031, 0.029, 0.028, 0.028, 0.0275 (limit 0.0265), at c = 5 to 50.

### The prolate guess against our measured ground state (`t3_compare.py`, `t3_analysis.py`, `t1_Ndep.py`)

Sample, c = 50 (N = 1040):

| s | t | ln G measured | measured minus guess B | guess B minus (c F + f1) |
|---|---|---|---|---|
| 1.06 | 53.0 | 1.1253 | 0.0011 | 0.0001 |
| 2.60 | 130.1 | 6.8009 | 0.0065 | 0.0004 |
| 4.0 | 200 | 16.16 | 0.016 | 0.001 |
| 8.0 | 400 | 66.62 | 0.075 | 0.006 |
| 10.05 | 502.7 | 108.34 | 0.144 | 0.014 |
| 11.15 | 557.3 | 136.21 | 0.211 | 0.030 |
| 11.92 | 595.9 | 159.21 | 0.291 | 0.083 |

Answers to the questions of T3.

* **b = 1 + 0.31/c.** The prolate guess gives 0.26/c to 0.28/c (limit 13/(16 pi) = 0.2586). So it explains about 85% of b - 1. The rest is the next point.
* **The true ground state is not exactly the prolate guess.** ln(G measured / G guess) = kappa_c s^2 at small s, and it keeps growing a little faster at large s. kappa_c is about 0.0005, 0.0007, 0.0004, 0.0007, 0.0009, 0.0008, 0.0009 at c = 5 to 50 (largest N). At fixed height t this is a relative difference of kappa t^2/c^2, which fits ACL's measured distance (about c^-1.75). But at fixed s it does not go to zero in our range. It is not smooth in c (c = 13 is low). It depends on N. I computed extra sizes N = 120, 960 and 1920 for c = 5, 8, 13:

| c | N = 120 | 240 | 480 | 960 | 1920 |
|---|---|---|---|---|---|
| 5 | 0.00063 | 0.00054 | 0.00053 | 0.00052 | 0.00052 |
| 8 | 0.00086 | 0.00077 | 0.00066 | 0.00063 | 0.00062 |
| 13 | 0.00079 | 0.00057 | 0.00040 | 0.00033 | 0.00027 |

  At c = 5 and 8 kappa_c converges to a value that is not zero. At c = 13 it is still falling at N = 1920, so I cannot give its limit. So part of the measured "0.31" is an effect of the finite matrix, and for c of 13 or more our stored sizes are too small to say how large the true difference is. I have no theory for kappa_c.
  Side check from the same runs: eps/delta_4 = 7.057 at c = 5 (N = 1920) and 9.493 at c = 13 (N = 1920). ACL print 7.06 and 9.49. At c = 13 our stored N = 480 gives 10.23, so the eigenvalue itself is not converged there.
* **The x^2 term.** Reproduced: q c of the guess and of the data agree to 1 to 3% at every c.
* **The breakdown.** Reproduced. The first ring mode with a negative sign is the same mode for the data and for model B at six of the seven cut-offs (s = 12.49, 12.25, 12.48, 12.56, 12.39, 12.62; at c = 8 the data give 12.09 and the guess 13.22).
* **Where the prolate guess itself changes sign.** On ring modes: at s = 12.2 to 12.6 as above, 12.46 at c = 100 and 12.54 at c = 200. On a grid four times finer than the ring modes: s = 9.96 (c = 5), then 11.98 to 12.30 for c = 8 to 50. Model A: s = 12.88, 12.94, 12.86, 12.82, 12.78, 12.75, 12.74, coming down towards 4 pi. So both tend to 4 pi = 12.566.
* **Above the turning point** (12.6 < s < 16) the measured coefficients and model B have the same sign on 81 to 100% of the ring modes, and their sizes differ by a typical factor exp(0.3 to 0.6). Model A does worse (72 to 89%, factor exp(0.6 to 1.0)). So the window version of the guess describes even the irregular part roughly.

### The law for the zeros (`t4_zero_law.py`, `t4_zero_law_full.py`, `t4_acl_check.py`, `t4_predict.py`)

For this I recomputed the ground states at N = 240 (280, 400, 520 at c = 30, 40, 50) with 200 to 450 digits, with the project library, read-only (`t1_extraN.py`). The zeta zeros were refined to the same number of digits.

* **Complete law, nothing fitted.** Left side (measured from the zeros of the object) against right side (computed from the values of xihat at 3000 zeta zeros):

| c | zero k | s | left side | right side |
|---|---|---|---|---|
| 5 | 5 | 6.59 | 1.22785 | 1.22785 |
| 8 | 15 | 8.14 | 1.42080 | 1.42080 |
| 8 | 21 | 9.92 | 1.94808 | 1.94790 |
| 13 | 10 | 3.83 | 1.05456 | 1.05456 |
| 13 | 30 | 7.79 | 1.28056 | 1.28056 |
| 13 | 46 | 10.37 | 1.83474 | 1.83463 |

  The two sides agree to 6 digits in the middle of the range and to 4 digits (1 part in 10^4) for the zeros nearest the turning point. At the first zero the two sides differ by 0.001 (the series for J_k is only asymptotic there).
* **C_k is close to 1 over hundreds of digits.** At c = 50 the error of the zeros runs from 10^-253.6 (first zero) to 10^-4 (zero 331), and C_k / (1 + <t^2>/g^2) goes smoothly from 1.002 to 2.9. It is the same function of s at every c: about 1.07 at s = 4.4, 1.16 at 6.4, 1.30 at 7.9, 1.53 at 9.4, 2.0 at 10.8. A rough fit is 1 + s^2/(S^2 - s^2) with S = 16 (S between 14.4 and 17.4).
* **All differences t_k - g_k are positive**, at every cut-off.
* **Against the published numbers of ACL (cut-off 250, N = 4000; I did not compute these).** Inputs: their eps (-log10 eps = 1345.94), exact Xi'(g_k), and G = exp(c F + f1). Output: digits of agreement D_k = -log10(t_k - g_k).

| zero k | height | s | D published | D from the law | D with the plain Gaussian for G | D without G |
|---|---|---|---|---|---|---|
| 1 | 14.13 | 0.06 | 1341.86 | 1341.86 | 1341.86 | 1341.85 |
| 10 | 49.77 | 0.20 | 1320.69 | 1320.69 | 1320.69 | 1320.52 |
| 50 | 143.11 | 0.57 | 1261.17 | 1261.17 | 1261.17 | 1259.75 |
| 100 | 236.52 | 0.95 | 1200.94 | 1200.94 | 1200.93 | 1197.06 |
| 150 | 318.85 | 1.28 | 1148.52 | 1148.52 | 1148.51 | 1141.48 |
| 200 | 396.38 | 1.59 | 1099.48 | 1099.48 | 1099.45 | 1088.59 |
| 649 | 999.79 | 4.00 | 749.07 | 749.08 | 748.40 | 679.31 |
| 1000 | 1419.42 | 5.68 | 535.23 | 535.24 | 532.55 | 393.29 |
| 1700 | 2197.26 | 8.79 | 213.96 | 214.01 | 197.36 | -136.35 |

  The law reproduces nine published numbers, which span 1128 digits, to 0.05 digit or better. The plain Gaussian fails by 16.6 digits at the last one. So this is also a test of the full function F(s) (and of f1) at a cut-off five times larger than ours, on data that are not ours. The growth term of C_k is left out here; it would lower the last value by about 0.15.
  Their constant for the first zero: "about 1.2 x 10^4 eps". The law gives 1.205 x 10^4.
  Their empirical exponent: "|t_j - g_j| behaves like eps |Xi'(g_j)|^-1.9". With the law it is eps/(g_j G^2 Xi'^2); G grows while Xi' falls, which looks like an exponent below 2.

---------------------------------------------------------------------------------------------------

## T4. Consequences

### (i) Up to which height are the zeros reproduced?

**Prediction: up to t_z = 4 pi c cos(theta), where 2 pi c (sin theta - theta cos theta) = Lambda, and Lambda is a number of order one.** For large c this is t_z = 4 pi c - 6.7 c^(1/3) (for Lambda = 2.3). So t_z/(2 pi c) tends to 2, slowly.

Where Lambda comes from. A zero is lost when the error of B8 reaches a fixed fraction eta of the gap. Insert G^2 Xi'^2 = exp(-4 pi c + 2 Lambda) x powers (B7) and eps = rho delta_4. The powers of c cancel. What is left is exp(2 Lambda) = (a number of order one)/eta. With eta = 1%, rho = 10 and typical values I get Lambda = 2.3. So the height where the error is 10^-k of a gap has Lambda = 1.15 k + const. Measured (`t4_zeros.py`), for the cut-offs 8 to 50: Lambda = 23.6 to 25.0 for k = 20, 11.1 to 12.7 for k = 10, 7.0 to 7.3 for k = 6, and 1.6 to 2.7 for k = 2. So Lambda depends on k and hardly on c, and the step per digit is about 1.2, close to 1.15.

Test of the full prediction (`t4_predict.py`). It uses the law of B8 zero by zero, with G = exp(c F + f1), the fitted growth term (S = 16), and the measured eps. It does not use the eigenvector.

| c | predicted: last right zero, height | observed (1% of a gap) | height / (2 pi c), observed |
|---|---|---|---|
| 5 | number 9, 48.0 | number 9, 48.0 | 1.53 |
| 8 | number 23, 84.7 | number 23, 84.7 | 1.69 |
| 13 | number 51, 146.0 | number 52, 147.4 | 1.80 |
| 20 | number 96, 229.3 | number 96, 229.3 | 1.83 |
| 30 | number 173, 356.0 | number 173, 356.0 | 1.89 |
| 40 | number 257, 481.8 | number 257, 481.8 | 1.92 |
| 50 | number 342, 601.6 | number 347, 608.4 | 1.94 |
| 100 | number 835, 1225.9 (with eps = 12.3 delta_4) | not computed by us | predicted 1.95 |
| 250 | number 2579, 3111.9 (with ACL's eps) | ACL: "disappears near t = 3110" | 1.98 |

The observed values for c = 5 to 30 are those of experiment 18 (my program gives the same counts 9, 23, 52, 96, 173). The values for c = 40 and 50 are new. For c = 250 the law also gives: 6 digits lost at height 3050.0 (ACL: "about 6 digits at t = 3050") and 12 digits at 3003.5 (ACL: "about 12 at t = 3000").
Honest limits: the growth term was fitted by eye on c = 13 and 20. Near the turning point f1 grows without bound (the factor 1/cos p), so the formula for G is not right in the last stretch. The prediction is off by 5 zeros at c = 50.

### (ii) The matrix size N* and the constant 2

Count used: the smallest n such that the squared tail T(n) = 2 sum over j > n of xi_j^2 (unit vector) is below eps.

The argument.
1. Below the turning point the tail is (G Xi)^2 times powers. By B7 it equals exp(-4 pi c + (4 pi c/3) theta^3) times powers, with t = 4 pi c cos theta.
2. eps = rho delta_4 = rho x 2.36 x 10^6 c^4.5 exp(-4 pi c), with rho = 7 to 19 (ACL; ours 7 to 11).
3. So the two exponentials are equal exactly at theta = 0, that is at t = 4 pi c. The count is n* = (L/2 pi) t* with t* = 4 pi c cos(theta*), theta* of order c^(-1/3). Hence

       N* = 2 c ln c x (1 - O(c^(-2/3))).

   **The constant 2 comes out: it is 4 pi c (the turning point, twice the prolate parameter) times L/(2 pi) (the density of ring modes).**
4. The condition. Above the turning point the tail does not fall fast. By B7 it is a pure number times delta_4, with no power of c. If the tail at 4 pi c were larger than eps, the count would land above 4 pi c, at a height (4 pi c) x T(4 pi)/eps roughly, still of the form c ln c but with a constant larger than 2. So the constant is 2 only if **T(4 pi)/eps < 1**. I did not derive this number. Measured:

| c | 5 | 8 | 13 | 20 | 30 | 40 | 50 |
|---|---|---|---|---|---|---|---|
| T(4 pi)/eps, our eigenvectors (largest N) | 0.46 | 0.70 | 0.72 | 0.75 | 0.54 | 0.69 | 0.66 |
| count n* / (2 c ln c), our eigenvectors | 0.870 | 0.902 | 0.945 | 0.976 | 0.985 | 0.976 | 0.997 |

   For the prolate guess, T(4 pi) = 3.6, 3.6, 4.1, 4.2, 4.6 times delta_4 at c = 13, 30, 50, 100, 200, to compare with eps = 10 to 19 times delta_4. With eps = 10 delta_4 the guess gives n*/(2 c ln c) = 0.900, 0.941, 0.966, 0.976, 0.987 at c = 13, 30, 50, 100, 200, that is 1 - 0.5 c^(-2/3) (`t4_largec.py`).
   The condition holds with a margin that is not large (0.5 to 0.75). ACL find that eps/delta_4 grows slowly with c, which makes the margin larger.
5. Why T(4 pi) and eps are of the same order, in words. By B8, eps is the sum of xihat^2 over the zeta zeros above the turning point. T is the sum of xihat^2 over the ring heights above the same point. Both are sums of the same floor.

Also: the tail above 4 pi c falls only like 1/n. So "tail below eps" is not a sharp threshold. This fits what you and ACL saw: eps still creeps down when N is doubled above N* (our ratios 1.01 to 1.42).
Rough check of the floor law of B7: T(s) s/delta_4 should be 26.5. Measured from our eigenvectors: 20 to 50 for s between 20 and 30, and 35 to 150 near s = 13 to 14. So the law has the right order and the right power of c, but not the right constant near the turning point.

---------------------------------------------------------------------------------------------------

## (d) What remains a guess or is open

1. **No proof anywhere.** B4 and B5 are formal WKB and saddle-point calculations. They are confirmed by numbers (remainders of order 1/c that collapse), not by error bounds.
2. **True ground state against prolate guess.** The extra factor exp(kappa_c s^2), kappa about 0.0003 to 0.001, is measured, not explained. I cannot say whether it vanishes for large c at fixed s. So strictly: F(s) is derived for the prolate guess; for the true ground state F is confirmed by the data (A2 to 5 digits, A4 to 0.3%, and the ACL numbers at c = 250 to 0.05 digit), and the order-one term f1 is right to about 5 to 20% (10% at c = 5 and 12% at c = 8 after extrapolation in N; unknown for larger c).
3. **The region near t = 4 pi c.** I did not derive the uniform formula (two saddle points merge; an Airy-type function is expected). The floor law of B7 is rough. The growth of C_k near the turning point is a fit, although the exact expression in B8 was verified.
4. **f2(s)** is measured only.
5. **The condition T(4 pi) < eps** in T4 (ii) is numerical. So is rho = eps/delta_4, which nobody has derived (ACL prove an upper bound only).
6. **The sum over zeros in B8** assumes the zeros in play are on the critical line, and convergence of the sum. Numerically the sum over 3000 zeros gives 96 to 98% of eps.
7. **The constant -1/2** in the earlier first-order formula was not checked.
8. Small c: at c = 5 and 8 the grid is coarse and several statements (first sign change, counts) are within one grid step only.

---------------------------------------------------------------------------------------------------

## T5. Literature (9 web searches, one arXiv source read as text, two pages that could not be opened)

Queries: (1) Mellin transform of prolate spheroidal wave functions, large bandwidth asymptotics; (2) prolate + Mellin transform + three-term recurrence + turning point + zeta; (3) Connes Weil form ground state prolate Mellin "exp(t^2" / Gaussian factor / arcsin; (4) zeros accuracy proportional to the smallest eigenvalue, Xi' squared, follow-up to ACL; (5) arXiv December 2026, Weil quadratic form, prolate, Mellin, "4 pi lambda^2", breakdown height; (6) prolate + Mellin transform + Legendre expansion + Slepian; (7) Connes-Kastoris "On the eigenvalues of the Weil quadratic form"; (8) prolate operator in the Mellin representation, difference operator, Connes-Moscovici; (9) band-limited and time-limited functions, Mellin transform, saddle point, arcsin.

What I found.
* **No paper with the Mellin transform of prolate functions at heights proportional to the bandwidth parameter.** The known large-parameter theory is for the functions themselves (Dunster, arXiv:1601.00699 and his 1986 paper; Slepian 1965; Xiao-Rokhlin-Yarvin; Osipov-Rokhlin-Xiao; search summaries only, none opened).
* **No factor exp(t^2/(16 pi c)), no arcsin law, no turning point at 4 pi c** in anything found.
* **ACL (arXiv:2611.13129), TeX source read directly** (word search for arcsin, saddle, turning point, WKB, 16 pi; I read the passages on the test vector, on the zeros at cut-off 250 and 256, and the appendix on computing the prolate vector; not the whole paper). They have:
  * the breakdown at c = 250: agreement "disappears near t = 3110", "governed by lambda and not by the truncation" (4 pi c = 3141.6); they do not give 4 pi c as the law;
  * "beyond the breakdown |M eta(it)| stays near 10^-675, of the order of eps^(1/2)";
  * "|t_1 - g_1| is about 1.2 x 10^4 eps", "proportional to eps, uniformly in j", "t_j > g_j", and the empirical exponent 1.9, with the words "close to the square of the factor predicted by the first-order argument". No derivation of the square, of the constant, or of the factor 1/g_j;
  * the remark that the prolate-to-Hermite correction changes the Mellin transform "by a factor close to one near the zeros". With our formula the factor G is exp(12.5) at the 200th zero for c = 250, so this remark holds only at low heights;
  * the edge value h_{n,lambda}(lambda)^2 = 4 pi lambda delta_n, and the leakage norm with a constant (16/(11 pi)) sum arcsin(1/n)/n = 1.03 (from Connes-Kastoris). That arcsin is a different object from ours.
* The recurrence of B3 rests on a known structure (Connes-Consani-Moscovici, arXiv:2310.18423: prolate operator = square of the scaling operator + a grading; search summary only).
* Geronimo and others have a WKB and turning-point theory for three-term recurrences (arXiv:0905.1684; search summary only). It could give the missing uniform formula near 4 pi c.
* Two preprints on preprints.org (manuscripts 202611.2691 and 202611.2692, November 2026) appeared in search summaries: a fitted law "-log lambda* = 4 pi e^(2a) - 10 a - 15.5" and a statement about how the ground state vanishes at the ends. The site refused automated reading. I could not check them. They should be read by a person.
* Not available: Connes-Kastoris (submitted), the book of Connes and Khalkhali (arXiv:2612.00194).

Verdict, with the usual caution ("not found by me" is not "does not exist"): the closed form F(s), the next term f1, the turning point at 4 pi c as the common origin of the breakdown height and of 2 c ln c, and the derivation of the zero-error law with its constant were **not found in print**. The phenomena they explain are published by ACL as numerical observations, and ACL must be cited for them.

---------------------------------------------------------------------------------------------------

## Scripts and outputs (all in `results/exp24/theory_helper/`)

The scratch folder can be cleared by a restart. Copy what you want to keep.

| File | What it does |
|---|---|
| `common.py` | Xi(t) with python-flint; loader of the stored runs |
| `t1_measure.py` -> `t1_G.json` | G_c(t_j) for all 14 stored runs |
| `t1_tables.py` | the table of phi_c(s), first sign change |
| `t1_fit.py` -> `t1_fit.txt` | A2, A4 from the data alone; the (b, q) fit for data and guess |
| `t1_extraN.py` -> `extraN_c*_N*.json`, `extraN.log`, `extraN2.log` | extra ground states (other N; many digits) with the project library, read-only |
| `t1_Ndep.py` | dependence of kappa_c and of eps/delta_4 on N |
| `prolate.py` | prolate functions psi_0, psi_4 and their Mellin transforms, high precision |
| `t3_checks.py` | checks of `prolate.py` |
| `t3_edge_check.py` | psi_n(1)^2 = 2 gamma delta_n |
| `t2_recurrence_check.py` | the exact recurrence of B3 and the roots of B4 |
| `t3_compute.py` -> `t3_c*.json` | models A and B and the single-function ratios, c = 5 to 50, 100, 200 |
| `t3_compare.py` -> `t3_compare_all.txt`, `t3_compare.json` | measured G against models A, B and the formula, mode by mode |
| `t3_analysis.py` -> `t3_analysis.txt` | collapse tables (remainders times c), measured minus guess |
| `t3_floor_stats.py` | sign agreement above the turning point |
| `t4_tail.py` -> `t4_tail.txt` | squared tail against eps and delta_4; counts n* |
| `t4_largec.py` -> `t4_largec.txt` | the prolate guess at c = 100 and 200 |
| `t4_zeros.py` -> `t4_zeros.txt` | height of the last right zero, c = 5 to 50 |
| `t4_zero_law.py` -> `t4_zero_law_a..d.txt` | C_k for every zero, c = 5 to 50 |
| `t4_zero_law_full.py` -> `t4_zero_law_full.txt` | the complete law of B8 with nothing fitted |
| `t4_acl_check.py` -> `t4_acl_check.txt` | the law against ACL's published digits at c = 250 |
| `t4_predict.py` -> `t4_predict.txt` | predicted height of the last right zero, c = 5 to 250 |
| `dl_acl_2611.13129/` | the arXiv source of ACL (downloaded, read as text only) |
