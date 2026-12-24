# Phase 3, tasks T6 to T9 (and two checks, T10 and T11): what can be proved about the factor law

Date: 24-25 December 2026. Written by the theory helper (phase 3). It continues the start left on 17 December.
Scripts and outputs: `results/exp25_theory/` (list at the end).
Nothing else in the project was changed.

Labels used for every claim:
* **PROVED**: a complete proof is written in this file. "Constants C" in a proved statement exist but are not computed.
* **CERTIFIED**: checked by a computer with interval (ball) arithmetic; the statement is about the numbers named, not about a limit.
* **CHECKED**: checked numerically, with the number of digits given.
* **CITED**: follows from a published theorem; I say which one and whether I checked its conditions.
* **GUESS**: heuristic or fit.

---------------------------------------------------------------------------------------------------

## The result in short

The owner's point was: "Nothing in experiment 24 is proved." After this work the position is:

1. **The main law is now proved for the prolate functions** (Theorem 1, section A7). For every fixed index n and every
   height t = gamma tau with tau in a closed interval inside (0, 2):

       m_n(1/2 + i t) / psi_n(1)  =  exp( gamma (cos p + p sin p - (pi/2) sin p) - ln(2 gamma) - (1/2) ln(sin p cos p)
                                          + (kappa_n/4) ln tan(p/2) + i (phase) + error ),      sin p = tau/2,

   with |error| <= C ln(gamma)/gamma and kappa_n = chi_n/gamma = 2n + 1 + O(gamma^(-1/2)).
   Here m_n is the Mellin transform of the prolate function psi_n and gamma = 2 pi c.
   The proof is elementary. It uses only the exact three-term recurrence and the fact that m_n is its "small" solution.
   In words: the size of the Mellin transform, measured against the value psi_n(1) at the edge of the window, is
   exp(c H_2(t/(2 pi c))) times explicit powers, where H_2 is exactly the function of rStation paper 81.
2. **What this gives for experiment 24.** The exponent c g(x) and the next term f1_n(x) = -(n + 1/2) ln cos(p/2) - (1/2) ln cos p
   are proved as functions of the height (the shape), for every n, even and odd. What is NOT proved by me is one number
   for each gamma: the constant K_n(gamma) that ties the edge value psi_n(1) to the size of psi_n at the centre. It does not
   depend on t. It is certified to be small at c = 5, 13, 30, 50 (gamma K_n = 0.25, 0.5, 1.5, 4.3 for n = 0, 1, 2, 4), and it
   tends to zero by a published theorem of Dunster (conditions read, reduction to our closed form checked by numbers only).
3. **Still not proved: the step from the prolate guess to the true ground state.** Everything proved here is about prolate
   functions (the CCM / ACL guess). The true ground state differs from the guess by a small extra factor (part T8). Its
   shape is now measured cleanly: it is cos(p/2)^(-delta), the same shape as a shift of the index n by delta, with delta
   about 0.65 for a large matrix (0.5 to 1.1 at the matrix sizes of experiment 26). **I could not explain it. It is the
   main open point of the law.** It is NOT a higher term of the prolate calculation (those are of size 1/c; part T10).
4. **The error identity for the zeros is an exact theorem** for every matrix size N, with no Riemann hypothesis needed
   (section A5, now with all hypotheses written out). The sign "every zero of the object lies above its zeta zero" is NOT
   a theorem; it is equivalent to C_k > 0, which is checked, and I say exactly what it needs (A6).
5. **New exact formula** (section A4): the Mellin transform of a prolate function is a series of modified Bessel functions
   of complex order, m_n(w) = psi_n(1) (1/2) Gamma(s) (2/gamma)^s sum_j beta_j I_(s+j)(gamma). Its first term gives the
   whole law in one line and describes the turning point (task T7).
6. **Task T7 (the end of the method, t near and above 4 pi c).** All of this is derived formally and checked by numbers,
   not proved.
   * One formula with Airy functions gives the size AND the phase of the prolate Mellin transform below, at and above
     the turning point. Against exact values the error is 0.3/gamma (size) and 0.2/gamma (phase), for n = 0, 1, 2, 4, 5.
     The turning point is at t = 4 pi c - kappa_n/2 (for the zeta ground state: 4 pi c - 4.5).
   * Above 4 pi c the object stops following the zeta zeros. It has fewer zeros than zeta, and the number missing between
     4 pi c and X times 4 pi c is **2c (q cosh q - sinh q), cosh q = X**. On the true ground states (c = 5, 13, 20, 30)
     this holds within one zero, for counts up to 853. (This is the same rate that Oviedo Briones proves for his product;
     see "Relation to the literature".)
   * The share of eps carried by zeros below X times 4 pi c is **(2/pi) arccos(1/X)** ("arcsine law"). It gives, with no
     fitted number: the constant of the zero-error law **C_k = 1/sqrt(1 - x_k^2) + <t^2>/gamma_k^2**, the half point
     sqrt 2 = 1.414, two thirds of eps below 8 pi c, and S = 4 pi sqrt 2 = 17.8 falling to 15.1 near the edge.
     These agree with experiment 28 to a few percent.
   * The last correct zero is at about 4 pi c - 4.5 - 2.4 (2 pi c)^(1/3) (within 0 to 3 zeros for c = 5 to 50).
7. **Task T8.** See point 3. The extra factor and eps both depend on the matrix size N, first like 1/N and later like
   1/N^2. The reason for the 1/N law is a proved inequality (A9) plus the arcsine law.
8. **Task T9 (the constant rho = eps/delta_4).** Not derived. What I can say: at N = infinity rho is 7.06 (c = 5),
   7.77 (c = 8), 9.37 (c = 20), about 9 to 10 (c = 30, 40, 50); published values at small N/N* are inflated by a factor
   that is explained (about 1 + (2/pi) arcsin(N*/N)). A small exact result: the norm factor 1 + <t^2>/(8 pi c).
   With the coordinator's wave size (part T11): rho = 3.317 x kappa_eff, where 3.317 = 3/(2 sqrt 2 N2) is derived and
   kappa_eff is a measured number, 2.7 to 3.0 from c = 13 to 50 with no trend. So in our range rho does not grow like ln c.
9. **Part T10: check of the coordinator's "one equation" (F29.7).** All three steps are right. The equation H = chi_n is
   the characteristic equation of my recurrence (A1), so it is the same route as Theorem 1 in other variables, and its
   steps (a), (b) are proved for prolate functions by Theorem 1. The constant r0 of the level formula can be derived:
   **r0 = 0** for the prolate model (the turning point gives exactly 1/4). With r0 = 0 and nothing fitted the formula
   fits the stored levels to 0.05 to 0.19 ring spacings. What is left is again an index excess, delta = 0.6 to 0.8 for
   c = 13 and 20: the same size as in point 3. The same formula with d = c/q and index 1 or 0 fits the five Dirichlet
   characters of experiment 26 (eleven runs), again with r0 = 0 and the same kind of small positive rest.
10. **Part T11: check of the coordinator's closed forms (F28.8, F29.9).** The integral behind C_k is correct (proved as
   calculus). The constant B^2 of the wave above the edge is correct: I derived it a second way and checked it on the
   exact prolate model. The arcsec law is NOT a consequence of the explicit formula for an edge wave: it needs one
   extra property of the true ground state, that the square of its wave falls like 1/ln(t/2 pi). I give a heuristic
   reason (the window edge as a half-line problem), which also predicts the sign and rough size of the rest in point 9.

Tables of status are in section "Summary of status" near the end.

---------------------------------------------------------------------------------------------------

## Notation (the same as in `phase2_theory_factor.md`)

* c = lambda^2 is the cut-off, gamma = 2 pi c, L = ln c, ring heights t_j = 2 pi j / L, x = t/(4 pi c), tau = t/gamma = 2x,
  and p is the angle with sin p = x = tau/2 (0 <= p < pi/2 below the turning point). theta = pi/2 - p.
* psi_n (n = 0, 1, 2, ...) is the prolate function on [-1, 1]:

      ( (1 - z^2) psi' )' + (chi_n - gamma^2 z^2) psi = 0,     psi bounded at z = +1 and z = -1.

  It has n zeros in (-1, 1) and the parity of n. kappa_n = chi_n/gamma.
* m_n(w) = integral from 0 to 1 of psi_n(z) z^(w-1) dz (Mellin transform on the half window), for Re w > 0.
* g(x) = 2 pi (x arcsin x + sqrt(1 - x^2) - 1), so c g(x) = gamma (cos p - 1 + p sin p).
* f1_n(x) = -(n + 1/2) ln cos(p/2) - (1/2) ln cos p. The f1 of experiment 24 is f1_4.
* H_2(v) = pi (sqrt(4 - v^2) - v arccos(v/2)) is the function of rStation paper 81.
* I_nu(x) is the modified Bessel function of the first kind.
* Above the turning point (x > 1) the angle becomes q with cosh q = x. R = 4 pi c is "the edge".
* N* = 2 c ln c is the number of ring modes below the edge. The top of the ring is at t_N = 2 pi N / L, so t_N / R = N / N*.
* delta_n is the ACL number (1 minus the n-th prolate eigenvalue of the band-limiting operator); rho = eps / delta_4.
* "RH" is the Riemann hypothesis. Where it matters I write: "assuming RH (formally verified in Lean in November 2026
  according to the Lean FRO and the Mathlib Initiative; see `lit_update_dec24.md`, section on Alpoge)". I did not check
  that proof, and nobody in this project did. So I give every statement in two forms where I can: without RH, and with it.

---------------------------------------------------------------------------------------------------

# Part A. Exact statements, with complete proofs

## A1. The three-term recurrence (PROVED)

**Statement.** Let psi be a solution of the prolate equation that is bounded at z = 1 (chi may be any number; no
eigenvalue condition is needed here), and m(w) = integral_0^1 psi(z) z^(w-1) dz. Then for Re w > 2

    -(w-1)(w-2) m(w-2) + ( w(w-1) - chi ) m(w) + gamma^2 m(w+2) = 0.                                  (A1)

If psi is odd the same holds for Re w > 1. Both sides continue to all complex w as meromorphic functions (for even psi
the poles of m are at w = 0, -2, -4, ...), and (A1) then holds for all w.

**Proof.** A solution bounded at z = 1 is analytic at z = 1 (z = 1 is a regular singular point with double exponent 0, so
the other solution has a logarithm). So psi and psi' are bounded on [0, 1]. Multiply the equation by z^(w-1) and integrate
over [0, 1]. Integrate the first term by parts twice:

    int_0^1 ((1-z^2) psi')' z^(w-1) dz = [ (1-z^2) psi' z^(w-1) ]_0^1 - (w-1) [ (1-z^2) psi z^(w-2) ]_0^1
                                         + (w-1) int_0^1 psi ( (1-z^2) z^(w-2) )' dz.

At z = 1 both brackets vanish because of the factor (1 - z^2). At z = 0 the first bracket vanishes if Re w > 1 and the
second if Re w > 2 (if psi is odd, psi(0) = 0 and Re w > 1 is enough). The last integral is
(w-1) [ (w-2) m(w-2) - w m(w) ]. The other term gives chi m(w) - gamma^2 m(w+2). Collecting gives (A1) with the sign
changed. The continuation: m(w) = sum_k q_k/(w + k) + (entire function), from the power series of psi at 0. QED.

Numerical check (`c1_exact_checks.py`): residual below 10^-149 (c = 2), 10^-166 (c = 5), 10^-208 (c = 13), for n = 0 to 5.

**Remark (what "minimal solution" means).** For fixed imaginary part, as Re w -> +infinity, one integration by parts gives
w m(w) -> psi(1). So along every horizontal line w, w+2, w+4, ... the function m is the solution of (A1) that stays
small (it falls like 1/w; the other solutions grow like a factorial). This fact, with (A1), is all that Theorem 1 uses.

## A2. Two elementary identities (PROVED)

* g(1) = 2 pi (pi/2 + 0 - 1) = pi^2 - 2 pi.
* 4 pi + 2 g(x) - 2 pi^2 x = 2 H_2(2x) for 0 <= x <= 1.
  Proof: the left side is 4 pi x arcsin x + 4 pi sqrt(1-x^2) - 2 pi^2 x = 4 pi sqrt(1-x^2) - 4 pi x (pi/2 - arcsin x)
  = 4 pi sqrt(1-x^2) - 4 pi x arccos x, and 2 H_2(2x) = 2 pi (2 sqrt(1-x^2) - 2x arccos x) is the same. QED.
* The same in the angle: H_2(tau) = 2 pi (cos p - theta sin p), so gamma (cos p + p sin p - (pi/2) sin p) = c H_2(tau).
  This is why H_2 appears in Theorem 1: it is the exponent of |m_n(1/2 + i t) / psi_n(1)|.
* Near the edge: H_2(v) = (2 pi/3) (2 - v)^(3/2) (1 + O(2 - v)), because cos p - theta sin p = sin(theta) - theta cos(theta)
  = theta^3/3 + O(theta^5) and 2 - v = 2(1 - cos theta) = theta^2 + O(theta^4). This is the edge law of rStation 81.

## A3. Size of the eigenvalue chi_n (PROVED)

**Statement.** For every fixed n there are constants C_n and gamma_n with

    (2n+1) gamma - C_n gamma^(1/2)  <=  chi_n(gamma)  <=  (2n+1) gamma (1 + e_n(gamma)),   e_n(gamma) -> 0,   for gamma >= gamma_n.

So kappa_n = chi_n/gamma = 2n + 1 + O(gamma^(-1/2)).
(CITED, sharper: chi_n = (2n+1) gamma - (n^2 + n + 3/2)/2 + O(1/gamma), DLMF 30.9.1 with q = 2n+1, m = 0. Checked by
numbers: kappa_0 = 0.997611 at c = 50, the formula gives 0.997613.)

**Proof.** chi_n is the (n+1)-th eigenvalue of the quadratic form q(f) = int_-1^1 ( (1-z^2) f'^2 + gamma^2 z^2 f^2 ) dz
(min-max principle).
Upper bound: take the span V of the first n+1 Hermite functions of the oscillator -f'' + gamma^2 z^2 f on the whole line
(eigenvalues (2j+1) gamma), restricted to [-1, 1]. For f in V, q(f) <= int over the line of (f'^2 + gamma^2 z^2 f^2)
<= (2n+1) gamma times the norm of f on the line. The functions of V are polynomials of degree <= n times exp(-gamma z^2/2);
after the scaling z -> z sqrt(gamma) they form a fixed space of finite dimension, and the part of the norm outside
|z| < sqrt(gamma) tends to zero uniformly on its unit sphere. So norm on the line <= (1 + e_n(gamma)) norm on [-1, 1].
Lower bound: take smooth chi_1, chi_2 on [-1, 1] with chi_1^2 + chi_2^2 = 1, chi_1 = 1 for |z| <= d/2, chi_1 = 0 for
|z| >= d, and derivatives at most C/d. Then (the cross terms cancel because chi_1 chi_1' + chi_2 chi_2' = 0)

    q(f) = q(chi_1 f) + q(chi_2 f) - int (1-z^2) (chi_1'^2 + chi_2'^2) f^2  >=  q(chi_1 f) + q(chi_2 f) - (C'/d^2) |f|^2.

On the support of chi_2, gamma^2 z^2 >= gamma^2 d^2/4. On the support of chi_1, 1 - z^2 >= 1 - d^2, so q(chi_1 f) >=
(1 - d^2) times the oscillator form of chi_1 f. In any space V of dimension n+1 there is f, not zero, with chi_1 f
orthogonal to the first n Hermite functions, and for it the oscillator form is >= (2n+1) gamma |chi_1 f|^2. With
d = gamma^(-1/4) (then gamma^2 d^2/4 > (2n+1) gamma for large gamma): q(f) >= ( (2n+1) gamma - (2n+1+C') gamma^(1/2) ) |f|^2.
By min-max this is a lower bound for chi_n. QED.

## A4. An exact series of Bessel functions for the Mellin transform (PROVED; new as far as I know)

Write e = 0 for even n and e = 1 for odd n, v = 1 - z^2 and s = (w + e)/2.

**Statement.** Define beta_0 = 1 and

    2 (j+1) gamma beta_(j+1) + ( chi_n - e(e+1) - 2j (2j + 1 + 2e) ) beta_j - (2j - 1 + 2e) gamma beta_(j-1) = 0     (j >= 0, beta_(-1) = 0).

Then for Re w > 0 (Re w > -1 if n is odd)

    m_n(w) = psi_n(1) (1/2) Gamma(s) (2/gamma)^s  sum_(j>=0) beta_j I_(s+j)(gamma),                     (A4)

and on the window itself psi_n(z) = psi_n(1) z^e sum_j beta_j r^j I_j(gamma r), with r = sqrt(1 - z^2).
In particular psi_n(0)/psi_n(1) = sum_j beta_j I_j(gamma) for even n.
The series converge absolutely; sum_j |beta_j| R^j is finite for every R.

Why it matters. The factor in front, (1/2) Gamma(s) (2/gamma)^s, is exactly the Mellin transform of the Gaussian
exp(-gamma z^2/2). So **the ratio "prolate over Gaussian" is a series of Bessel functions I of complex order
s = 1/4 + i t/2 and argument gamma**. The Bessel function I_(i nu)(gamma) changes its behaviour where nu = gamma, that is
at t = 2 gamma = 4 pi c: this is the turning point. Only about sqrt(gamma) terms of the series matter (CHECKED:
|beta_j| is about j^((n-1)/2) exp(-j^2/(2 gamma)); at c = 13, n = 0: beta_1..4 = -0.495, 0.364, -0.293, 0.245 and
|beta_j| = 5 x 10^-6 at j = 40).

**Proof.**
Step 1. Phi(v) := psi_n(z)/(psi_n(1) z^e) is an entire function of v = 1 - z^2, and |Phi(v)| <= A exp(B sqrt(1 + |v|)).
Reason: psi_n is analytic at z = 1 and z = -1 and the equation has no other finite singular point, so psi_n is entire in z;
psi_n(z)/z^e is even, so it is an entire function of z^2. For |z| >= 2 the equation reads psi'' = a(z) psi' + b(z) psi with
|a| <= 2 and |b| <= gamma^2 + chi + 1, so by Gronwall's inequality |psi(z)| + |psi'(z)| <= A exp(B |z|).
Step 2. Write Phi(v) = sum_k a_k v^k (a_0 = 1). By Cauchy's estimate on the circle |v| = k^2,
|a_k| <= A exp(B (k+1)) k^(-2k). So E(x) := sum_k a_k k! x^k is entire, and so is Bfun(y) := exp(-gamma y/2) E(2y/gamma).
Let beta_j be the Taylor coefficients of Bfun (so sum |beta_j| R^j is finite for all R).
Step 3. For u > 0 the Laplace transform of Phi is int_0^inf exp(-u v) Phi(v) dv = sum_k a_k k!/u^(k+1) = E(1/u)/u
(term by term, allowed because sum |a_k| k!/u^(k+1) is finite). So

    int_0^inf exp(-u v) Phi(v) dv = (1/u) exp(gamma^2/(4u)) Bfun(gamma/(2u)) = sum_j beta_j (gamma/2)^j u^(-j-1) exp(gamma^2/(4u)).

Each term on the right is the Laplace transform of the function f_j(v) = v^(j/2) I_j(gamma sqrt v) (a standard formula;
it follows from the power series of I_j). The f_j are positive for v > 0 and sum_j |beta_j| times the Laplace transform
of f_j is finite, so the series sum_j beta_j f_j(v) converges (also uniformly on bounded sets, by I_j(y) <= (y/2)^j e^y / j!)
and has the same Laplace transform as Phi. Two continuous functions with the same Laplace transform are equal. Hence
Phi(v) = sum_j beta_j f_j(v) for v >= 0.
Step 4. m_n(w) = psi_n(1) (1/2) int_0^1 Phi(v) (1-v)^(s-1) dv (substitute v = 1 - z^2). Integrate term by term (uniform
convergence on [0, 1], and Re s > 0), with Sonine's integral
int_0^1 y^(j+1) (1-y^2)^(s-1) I_j(gamma y) dy = 2^(s-1) Gamma(s) gamma^(-s) I_(j+s)(gamma). This gives (A4).
Step 5. The recurrence for beta_j. In the variable v the prolate equation is
(1-v) D0 Phi - (2 + 4e) v Phi' + (chi - e(e+1)) Phi = 0 with D0 Phi = 4 (v Phi')' - gamma^2 Phi. The Bessel recurrences give
D0 f_j = 2 j gamma f_(j-1), v f_(j-1) = f_(j+1) + (2j/gamma) f_j and v f_j' = (gamma/2) f_(j+1) + j f_j. Apply the equation to
sum beta_j f_j term by term (allowed for these entire functions) and collect the coefficient of f_j: it is the left side
of the recurrence. A convergent series sum c_j f_j that vanishes identically has all c_j = 0, because f_j starts with the
power v^j. QED.

Numerical check (`c1_exact_checks.py`, `c1b_bessel_odd.py`): (A4) with beta_j from the recurrence against the directly
computed m_n(w), n = 0 to 5, w on and off the critical line, below and above the turning point: relative difference
below 10^-145 (c = 2), 10^-160 (c = 5), 10^-200 (c = 13).

## A5. The sum rules and the zero-error identity (PROVED, for every matrix size N, without the Riemann hypothesis)

**Credit first.** This is the classical explicit formula applied to one special test vector. The split of the constant
C_k into "a part from the modes plus a sum over the other zeros" is already in rStation paper 80 (v3, equations (2.1),
(3.1), (3.2'): "eps_k = (S_k + |lambda I_k|)/F'(gamma_k)^2", with the remark that S_k is negligible only low down). The sum
rule "Weil form = sum over the zeros of |F|^2" is also the tool of Groskin (arXiv:2607.02828) and of Oviedo Briones
(Zenodo 10.5281/zenodo.25493904). Experiment 28 of this project found and checked the same identity on its own
(|C - I - T| <= 1.3 x 10^-11 on 1,032 zeros, N from 0.49 N* to 7.2 N*). So this section is a **re-derivation**, written
out as a complete proof with every hypothesis named. What I believe is new is only the closed form for T_k in part T7.

**Setting** (CCM, arXiv:2511.22755, sections 4 and 6). Window v = ln u in [-L/2, L/2]. E_N is the span of the ring modes
e_j(v) = L^(-1/2) exp(2 pi i j v / L), |j| <= N, set to zero outside the window. QW is the Weil form. For f in E_N write
F(z) = int f(v) exp(-i z v) dv (an entire function of z). The only outside fact used is

**(EF) Weil's explicit formula** in the form CCM use (their equation (4.2), for functions of the "Weil class"): for f, g in
E_N,  QW(f, g) = sum over all non-trivial zeros rho of zeta of  conj(F(conj z_rho)) G(z_rho),  z_rho = (rho - 1/2)/i.
(The function f^* convolved with g is continuous, piecewise smooth, with compact support, so it is in the Weil class.
The sum converges absolutely because F(z_rho) = O(1/|z_rho|).)

**Hypotheses, one by one.**
* (H1) N is finite. (For N = infinity see remark (iv).)
* (H2) xi = sum_j x_j e_j is an eigenvector of QW on E_N: QW(g, xi) = eps <g, xi> for every g in E_N. It is **real and even**
  (x_j real, x_(-j) = x_j) and has unit norm. Any eigenvalue will do, not only the lowest. (The matrix of QW is real and
  symmetric in the basis of cosines and sines and it does not mix the two, so an eigenvector with a simple eigenvalue is
  real and is even or odd. That the lowest one is even is a computed fact in all our runs, not a theorem. For an odd
  eigenvector the same proof works with sines; I did not write it.)
* (H3) Which zeros enter the sums: **every non-trivial zero rho of zeta, each as often as its multiplicity, on the critical
  line or off it.** z_rho is real exactly when rho is on the line. The zeros come in sets z, -z, conj z, -conj z.
  If RH holds all z_rho are real. Nothing in this section needs RH.
* (H4) z0 is a zero of F such that z0 L/(2 pi) is not a whole number. So z0 is not 0, not a ring height t_j, and not one of
  the "empty" zeros of F at the heights 2 pi j/L with |j| > N (F vanishes there for every vector, and (S1) is false for
  them). z0 may be complex. z0 need NOT be a simple zero.

The transform of xi is F(z) = (2 sin(z L/2)/sqrt L) R(z), R(z) = sum_j (-1)^j x_j / (z - t_j). F is even, real for real z,
and F(conj z) = conj F(z). (In the stored files the numbers "xi[j]" are (-1)^j x_j up to a common factor.)

**Statement (sum rules).**
(S0)  sum_rho F(z_rho)^2 = eps.
(S1)  For every z0 as in (H4):

      sum_rho F(z_rho)^2 / (z_rho^2 - z0^2)  =  eps  sum_j x_j^2 / (t_j^2 - z0^2).

**Proof (five steps).**
1. (S0) is (EF) with f = g = xi, because conj(F(conj z)) = F(z).
2. Put eta = sum_j ( x_j/(t_j^2 - z0^2) ) e_j. It is in E_N (finitely many modes, no zero denominators by (H4)).
3. Its transform is exactly H(z) = F(z)/(z^2 - z0^2). Reason: F(z0) = F(-z0) = 0 and sin(z0 L/2) is not 0 by (H4), so
   R(z0) = R(-z0) = 0. The partial fraction 1/((z - t_j)(z - z0)) = [1/(z - t_j) - 1/(z - z0)]/(t_j - z0) gives
   R(z)/(z - z0) = sum_j ((-1)^j x_j/(t_j - z0))/(z - t_j) + R(z0)/(z - z0), and the last term is 0. The same with -z0.
   Subtract the two and divide by 2 z0.
4. Use the eigen-equation with g = conj(eta) (also in E_N). On the left, by (EF), the factor conj(G(conj z)) is
   int eta(v) exp(i z v) dv = H(-z) = H(z). So the left side is sum_rho H(z_rho) F(z_rho) = sum_rho F(z_rho)^2/(z_rho^2 - z0^2).
   (If some z_rho equals z0 or -z0 its term is H(z_rho) F(z_rho) = 0, because H is entire and F(z_rho) = 0: read the
   quotient as 0 there.)
5. On the right, <conj(eta), xi> = int eta xi dv = sum_j x_j^2/(t_j^2 - z0^2) (the e_j are orthonormal and x_(-j) = x_j). QED.

**The zero-error identity (exact, no remainder).** Let t_k > 0 be a real zero of F as in (H4) (experiment 28 calls it z_k).
Let gamma_k > 0 be a zero of zeta **on the critical line**, of multiplicity mu_k, with gamma_k not equal to t_k. This is
the only place where "on the line" is used, and only for this one zero; all other zeros may be anywhere. Take the terms
z_rho = +gamma_k and -gamma_k out of (S1). Exactly:

    2 mu_k F(gamma_k)^2 / (t_k^2 - gamma_k^2)  =  (eps / t_k^2) ( I_k + T_k ),                              (A5)
    I_k = sum_j x_j^2 t_k^2 / (t_k^2 - t_j^2) = 1 + sum_j x_j^2 t_j^2/(t_k^2 - t_j^2),
    T_k = (t_k^2/eps) sum over all other zeros rho (with multiplicity) of  F(z_rho)^2 / (z_rho^2 - t_k^2).

In the notation of experiment 28: C_k := 2 mu_k t_k^2 F(gamma_k)^2 / ( eps (t_k^2 - gamma_k^2) ) = I_k + T_k, with no remainder.
All three numbers are real: I_k clearly; T_k because the zeros come in the sets of (H3) and F(conj z) = conj F(z), F(-z) = F(z).

**First-order form (the law B8).** If t_k is in addition a **simple** zero of F (F'(t_k) not 0), Taylor's formula gives
F(gamma_k) = F'(t_k) (gamma_k - t_k) (1 + r_k) with |r_k| <= |t_k - gamma_k| max|F''| / (2 |F'(t_k)|) (maximum between the two
points). Then, for a simple zeta zero (mu_k = 1),

    (t_k - gamma_k) t_k F'(t_k)^2 (1 + r_k)^2 (2 t_k/(t_k + gamma_k)) = eps C_k,      C_k = I_k + T_k.

Remarks.
(i) Simplicity of t_k is needed only for this first-order form, not for (A5). Simplicity of gamma_k is not needed either: a
multiple zero only brings the factor mu_k.
(ii) If F vanished exactly at the zeta zero (t_k = gamma_k), the pair would drop out of (S1) (step 4), and (S1) would say
I_k + T_k = 0. So: **whenever I_k + T_k is not 0, the zero of F is not exactly on the zeta zero.**
(iii) I_k is a finite sum; the earlier report used the first terms 1 + <t^2>/t_k^2 + ... of its expansion.
(iv) The identity holds for the eigenvector of the finite matrix exactly. For the limit N = infinity one needs in
addition that the minimiser is in the domain where (EF) and the eigen-equation hold for the test function eta; I did not
check this.
(v) Numerical checks (not mine; `results/exp28/summary.json`, `writeup/exp28_report.md`): (S0) holds to 7 x 10^-9 with
100,000 zeros plus a tail estimate; (A5) with exact I_k and T_k holds to 1.3 x 10^-11 on 1,032 zeros.

## A6. The sign of t_k - gamma_k: what is proved and what it needs

**Proved (from (A5)).** Let gamma_k be on the line, t_k real, F(gamma_k) not 0, and eps not 0. Then F(gamma_k)^2 > 0 and

    sign( t_k - gamma_k )  =  sign( eps ) x sign( I_k + T_k ).

So, **if eps > 0:  the zero of F lies above its zeta zero if and only if C_k = I_k + T_k > 0**, and below it if and only
if C_k < 0. The identity gives the sign and the size of the error at the same time: t_k^2 - gamma_k^2 = 2 mu_k t_k^2 F(gamma_k)^2/(eps C_k).

**About eps > 0.**
* Assuming RH (formally verified in Lean in November 2026 according to the Lean FRO and the Mathlib Initiative; see
  `lit_update_dec24.md`, section on Alpoge): PROVED. All z_rho are real, so (S0) gives eps = sum F(z_rho)^2 >= 0. It
  cannot be 0: then F would vanish at every zeta zero, but F is not zero and of exponential type L/2, so the number of
  its zeros of size below r is at most a constant times L r (Jensen's formula), while zeta has about (r/pi) ln r.
* Without RH: eps > 0 is a computed fact in every run of this project (not certified with intervals by me).

**Not proved: that C_k > 0.** I_k has positive terms from the modes below t_k and negative ones from the modes above;
T_k (if the zeros that enter are real) has positive terms from the zeros above t_k and negative ones from those below:

    T_k = (t_k^2/eps) [ sum over zeros g > t_k of 2 F(g)^2/(g^2 - t_k^2)  -  sum over zeros 0 < g < t_k, g not gamma_k, of 2 F(g)^2/(t_k^2 - g^2) ],
    I_k = 1 + sum over modes with |t_j| < t_k of x_j^2 t_j^2/(t_k^2 - t_j^2)  -  sum over modes with |t_j| > t_k of x_j^2 t_j^2/(t_j^2 - t_k^2).

So C_k > 0 says: "most of the norm of the state sits in modes below t_k, and most of eps sits at zeros above t_k."
A sufficient condition for t_k > gamma_k is: the first sum in T_k is at least the second, and the last sum in I_k is
below 1. Both are true in all our data by a wide margin (the zeros below t_k carry a share of eps of order eps itself,
and the modes above t_k carry a share of the norm of order exp(-c H_2)), but neither is proved.

**Checked.** Experiments 24 and 28: C_k lies between 1.00 and 3.6 for all zeros with error below 0.001 gap, c = 5 to 50.
So in the data every such zero of F lies ABOVE its zeta zero, none below.
**Formal support.** Part T7 derives C_k = 1/sqrt(1 - x_k^2) + <t^2>/gamma_k^2 (x_k = gamma_k/(4 pi c)), which is larger than 1
for every zero below the edge. If that formula could be proved with an error below 1, the sign would be a theorem
(under RH, for large c). It is not proved.

## A7. Theorem 1: the law for the Mellin transform of a prolate function (PROVED)

**Theorem 1.** Fix numbers 0 < tau1 < tau2 < 2 and kappa_max > 0. There are constants C and gamma_0 such that the
following holds for every gamma >= gamma_0, every real chi with 0 <= chi <= kappa_max gamma, every solution psi of the
prolate equation that is bounded at z = 1 (psi(1) not 0), and every w = 1/2 + i gamma tau with tau1 <= tau <= tau2.
Put kappa = chi/gamma, W = w/gamma, and let zeta be defined by W = 2 sinh(zeta) (Re zeta >= 0, 0 < Im zeta < pi/2). Then
m(w) is not zero and

    m(w)/psi(1) = exp( Phi + theta ),      |theta| <= C ln(gamma)/gamma,
    Phi = gamma [ sinh(zeta) ln(1 - e^(-2 zeta)) + e^(-zeta) ] - ln(gamma) - (5/4) ln 2 + zeta/4
          - (3/4) ln sinh(zeta) - (1/2) ln cosh(zeta) + (kappa/4) ln tanh(zeta/2)

(principal logarithms). For the modulus, with sin p = tau/2:

    ln |m(1/2 + i gamma tau)/psi(1)| = gamma ( cos p + p sin p - (pi/2) sin p ) - ln(2 gamma) - (1/2) ln( sin p cos p )
                                       + (kappa/4) ln tan(p/2) + O( ln(gamma)/gamma ).                      (T1)

Remarks before the proof.
* By A3 the theorem applies to every prolate function psi_n with n fixed (kappa_n <= 2n+2 for large gamma), even or odd.
* The eigenvalue condition is not used. The theorem is about the solution that is regular at the edge z = 1.
* The first term is c H_2(tau) (A2). The same proof works on any line Re w = sigma with 0 < sigma <= 2 (then W = (sigma + i gamma tau)/gamma).
* The constants C, gamma_0 come from compactness arguments; I did not compute them. Numbers: see "Checks" below.
* The bound C ln(gamma)/gamma is what the proof gives. The numbers suggest that the truth is C/gamma.
* The error is not uniform up to tau = 2 (C grows like (2 - tau)^(-3/2)) nor down to tau = 0.

**Proof.** Write h = 1/gamma, w_k = w + 2k, W_k = w_k/gamma = W_0 + 2kh (k = 0, 1, 2, ...), so W_0 = i tau + h/2 and all
W_k lie in the region  Om = { X + i tau' : X >= 0, tau1 <= tau' <= tau2 }.

*Step 1: the ratio.* Let r_k = m(w_(k+1))/m(w_k) (when m(w_k) is not 0). For k >= 1, (A1) at w = w_k, divided by
gamma^2 m(w_k), reads

    r_(k-1) = T_k(r_k),     T_k(r) = (W_k - h)(W_k - 2h) / ( W_k^2 - h W_k - kappa h + r ).                 (1)

*Step 2: the roots.* For h = 0 the fixed point equation r = W^2/(W^2 + r) has the roots
mu(W) = 1 - e^(-2 zeta) and nu(W) = 1 - e^(2 zeta) (W = 2 sinh zeta). They satisfy mu (mu + W^2) = W^2 and
mu + W^2 = e^(2 zeta) - 1 = -nu. Write zeta = xi + i eta. Then:

  (a) |mu| / |mu + W^2| = e^(-2 xi), and xi >= arcsinh(X/2) (because X = 2 sinh(xi) cos(eta) <= 2 sinh xi);
  (b) on Om, mu is continuous, not zero, and tends to 1 at infinity, so a0 <= |mu| <= 2 with some a0 > 0;
  (c) |mu + W^2| >= |W| >= tau1 on Om (from |mu + W^2| >= |mu| and |mu| |mu + W^2| = |W|^2).

*Step 3: the approximate solution.* Put c(W) = mu(W) + h R1(W) with

    R1 = [ -3 + e^(-zeta) (2 sinh zeta + kappa) + 2 e^(-zeta)/cosh zeta ] / (2 cosh zeta).

R1 is analytic near Om (cosh zeta is not 0 there), R1/mu = [ -3 e^zeta + 2 sinh zeta + kappa + 2/cosh zeta ] / (2 sinh 2 zeta),
and for large W: mu = 1 - 1/W^2 + O(W^-4), R1 = -2/W + kappa/W^2 + O(W^-3). R1 is chosen so that c solves (1) up to
order h^2. Precisely, for W' in Om put W = W' + 2h and define the defect

    F(W', h) = (W - h)(W - 2h) / ( W^2 - h W - kappa h + c(W) )  -  c(W').

Expanding in h at fixed W': the first term is mu + 2h mu' + h mu [ -3/W' + (W' + kappa - R1)/(W'^2 + mu) ] + O(h^2)
(use W'^2/(W'^2 + mu) = mu), the second is mu + h R1. The terms of order h cancel exactly when
R1 (W'^2 + 2 mu)/(W'^2 + mu) = 2 mu' + mu [ -3/W' + (W' + kappa)/(W'^2 + mu) ], and this is the R1 above
(with mu' = e^(-2 zeta)/cosh zeta; identity checked by computer algebra and by numbers to 15 digits).

**Lemma 2 (defect).** There are C_F, h_0 with |F(W', h)| <= C_F h^2 / (1 + |W'|^2) for W' in Om, 0 < h <= h_0, 0 <= kappa <= kappa_max.

Proof. On the part X <= X_1 of Om: F is an analytic function of (W', h) for W' in a complex neighbourhood of this compact
set and |h| <= h_1 (the denominator is W'^2 + mu + O(h), and |W'^2 + mu| >= tau1; mu and R1 are analytic away from W = 0
and W = +-2i, which stay at a positive distance because tau1 <= tau' <= tau2 < 2). It is continuous in kappa. Since
F = 0 and dF/dh = 0 at h = 0, Taylor's formula with Cauchy's estimate gives |F| <= C h^2. On the part X >= X_1 use
V = 1/W': mu, R1 and F are analytic functions of (V, h) near V = 0, h = 0. In powers of V one finds
T = 1 - 2hV + O(V^2) and c(W') = 1 - 2hV + O(V^2), so F and dF/dV vanish at V = 0 for every h. With F = h^2 F_2
(F_2 analytic) this gives F_2 = O(V^2), that is |F| <= C h^2 |V|^2. (In fact F = 4 h^2 V^2 + ...) QED.

**Lemma 3 (contraction).** There are C_1, C_2, h_0 such that for k >= 1, 0 < h <= h_0, and |e| <= h:

    | T_k(c(W_k) + e) - T_k(c(W_k)) |  <=  lam_k |e|,      lam_k <= exp( -2 xi_(k-1) + C_1 h ),
    | T_k(c(W_k)) - c(W_(k-1)) | = |F(W_(k-1), h)| <= C_F h^2/(1 + |W_(k-1)|^2),

where xi_(k-1) = Re zeta(W_(k-1)) >= arcsinh( (k-1) h ). Also the denominator of T_k(c(W_k) + e) is not zero.

Proof. With A = (W_k - h)(W_k - 2h) and D = W_k^2 - h W_k - kappa h + c(W_k):
T_k(c + e) - T_k(c) = -A e / ( D (D + e) ) = -( T_k(c)^2 / A ) e / (1 + e/D). By (c), |D| >= tau1/2 for small h, so
|1 + e/D|^(-1) <= exp(C h). Next T_k(c) = c(W_(k-1)) + F, and A = W_(k-1) (W_(k-1) + h), so with W' = W_(k-1)

    |T_k(c)|^2/|A| = ( |mu(W')|^2/|W'|^2 ) |1 + (h R1(W') + F)/mu(W')|^2 / |1 + h/W'|  <=  e^(-2 xi_(k-1)) exp(C h),

because |mu|^2/|W'|^2 = |mu|/|mu + W'^2| = e^(-2 xi) by (a), |R1/mu| is bounded, and |W'| >= tau1. QED.

**Lemma 4 (start).** For fixed gamma there is M (depending on gamma) with m(w_K) not 0 and |r_K - c(W_K)| <= M/K^2 for all
large K. Also w_K m(w_K)/psi(1) -> 1.

Proof. Two integrations by parts give m(w) = psi(1)/w - psi'(1)/(w(w+1)) + O(1/|w|^3) as Re w -> infinity (psi'' is bounded on
[0, 1]). So r_K = (w_K/(w_K + 2)) (1 + O(1/w_K^2)) = 1 - 2/w_K + O(1/K^2). And c(W_K) = 1 - 2h/W_K + O(1/W_K^2) = 1 - 2/w_K + O(1/K^2)
by the expansions of mu and R1. QED.

*Step 4: the invariant discs.* Let e_k = r_k - c(W_k). From (1), Lemma 3 and c(W_(k-1)) = T_k(c(W_k)) - F:

    |e_(k-1)| <= |F(W_(k-1), h)| + lam_k |e_k|         as long as |e_k| <= h.                              (2)

Also, if m(w_j) is not 0 for j >= k and |e_k| <= h, then m(w_(k-1)) is not 0: by (A1),
(w_k - 1)(w_k - 2) m(w_(k-1)) = gamma^2 m(w_k) (D + e_k), and D + e_k is not 0.
Define rho_k = sum over j > k of |F(W_(j-1), h)| times the product of lam_i for k < i < j. Iterating (2) from a large K
down to k gives |e_k| <= rho_k + (M/K^2) prod_(k<i<=K) lam_i, provided all the intermediate bounds are <= h.

*Step 5: the sums.* By Lemma 3 and arcsinh(y) >= 0.88 min(y, 1): lam_i <= exp( -1.76 min((i-1)h, 1) + C_1 h ). Hence, with
i_0 = the smallest integer above 2 C_1/1.76, each factor is at most exp(C_1 h) for i <= i_0 and at most
exp(-0.88 min((i-1)h, 1)) for i > i_0. So every product of consecutive lam_i is at most C_3 = exp(C_1 i_0 h_0) times
exp( -0.88 sum of min((i-1)h, 1) ) over the same i. Two consequences.
 (i) All products are bounded by C_3. So rho_k <= C_3 C_F h^2 sum_j exp(-0.44 h (j-1-k)(j-2)) (for j <= 1/h; plus a
     geometric tail) <= C h^2 h^(-1/2) = C h^(3/2), which is below h/2 for small h. With (M/K^2) C_3 < h/2 for K large,
     the condition "all intermediate bounds are <= h" holds. Letting K -> infinity:  **m(w_k) is not 0 and |e_k| <= rho_k for all k >= 0.**
 (ii) sum_k rho_k = sum_j |F(W_(j-1), h)| P_j with P_j = sum over k < j of the products. For j <= 1/h:
     P_j <= C_3 sum_(m>=0) exp(-0.44 h m (j-2)) <= C min( j, 1 + 1/(h j) ). For j > 1/h: P_j <= C (1 + h^(-1/2) exp(-0.88 (j - 1/h - 2))).
     With |F| <= C_F h^2/(1 + 4 (j-1)^2 h^2):

         sum_k rho_k  <=  C h^2 [ sum_(j <= h^(-1/2)) j + sum_(h^(-1/2) < j <= 1/h) 1/(h j) + sum_(j > 1/h) 1/(1 + 4 j^2 h^2) + h^(-1/2) ]
                      <=  C h^2 [ 1/h + (1/(2h)) ln(1/h) + 1/h + h^(-1/2) ]  <=  C h (1 + ln(1/h)).

Since |c(W_k)| >= a0/2, |ln r_k - ln c(W_k)| <= (4/a0) |e_k|, so  sum_k |ln r_k - ln c(W_k)| <= C h (1 + ln(1/h)).            (3)

*Step 6: the product.* m(w_0)/psi(1) = lim_K ( w_K m(w_K)/psi(1) ) (1/w_K) prod_(k<K) (1/r_k). By Lemma 4 and (3),

    m(w_0)/psi(1) = exp(theta_1) lim_K (1/w_K) prod_(k<K) 1/c(W_k),     |theta_1| <= C h (1 + ln(1/h)).

**Lemma 6 (the sum as an integral).** ln w_K + sum_(k<K) ln c(W_k) -> -Phi(W_0) + theta_2 as K -> infinity, with |theta_2| <= C h.

Proof. The trapezoid rule with step 2h for a function f on the half line W_0 + [0, infinity) has the error
| sum_(k<K) f(W_k) - (1/2h) int_(W_0)^(W_K) f dW - (1/2)(f(W_0) - f(W_K)) | <= (h/4) int |f''| |dW|.
Apply it to f = ln mu (f = O(W^-2), f'' = O(W^-4) at infinity, analytic near Om): the sum is
(1/2h) int ln mu dW + (1/2) ln mu(W_0) - (1/2) ln mu(W_K) + O(h). Next, ln c - ln mu = ln(1 + h R1/mu) = h R1/mu + O(h^2/(1+|W|^2)),
the last term summing to O(h); and h sum_(k<K) (R1/mu)(W_k) = (1/2) int (R1/mu) dW + O(h) by the same rule
(R1/mu = -2/W + O(W^-2), second derivative O(W^-3)). The two integrals are elementary in the variable zeta (dW = 2 cosh zeta dzeta):

    int ln mu dW = 2 A(zeta),   A = sinh(zeta) ln(1 - e^(-2 zeta)) + e^(-zeta);
    (1/2) int (R1/mu) dW = B(zeta),   B = -zeta - (3/4) ln(1 - e^(-2 zeta)) + (kappa/4) ln tanh(zeta/2) + (1/2) ln tanh(zeta)

(differentiate to check; both checked by numbers to 15 digits). As K -> infinity: A(zeta_K) -> 0, ln mu(W_K) -> 0, and
ln W_K + B(zeta_K) -> 0 because W = e^zeta (1 - e^(-2 zeta)). So the limit is
ln gamma - gamma A(zeta_0) + (1/2) ln(1 - e^(-2 zeta_0)) - B(zeta_0) + O(h), and
gamma A - ln gamma - (1/2) ln(1 - e^(-2 zeta)) + B = Phi, using 1 - e^(-2 zeta) = 2 e^(-zeta) sinh zeta. QED.

Steps 6 and Lemma 6 give the theorem with theta = theta_1 - theta_2. For the modulus formula (T1): zeta_0 = i p + h/(4 cos p) + O(h^2)
(from W_0 = i tau + h/2), A'(zeta) = cosh(zeta) ln(1 - e^(-2 zeta)), 1 - e^(-2ip) = 2 sin p e^(i(pi/2 - p)), so
Re gamma A(zeta_0) = gamma (cos p - (pi/2 - p) sin p) + (1/4) ln(2 sin p) + O(h); the other terms are evaluated at zeta = i p. QED.

**Checks of Theorem 1 by numbers** (`c2_theorem1_check.py`, `c3_lemma_checks.py`; exact m_n computed with 200 to 400 digits).
gamma times theta (real part), for w = 1/2 + i gamma tau:

| n | c | tau = 0.2 | 0.6 | 1.0 | 1.4 | 1.8 | 1.95 |
|---|---|---|---|---|---|---|---|
| 0 | 5 | -0.237 | -0.046 | 0.167 | 0.628 | 3.70 | -0.9 |
| 0 | 13 | -0.281 | -0.056 | 0.152 | 0.563 | 3.97 | 6.7 |
| 0 | 30 | -0.296 | -0.059 | 0.148 | 0.545 | 3.23 | 21.6 |
| 0 | 50 | -0.300 | -0.060 | 0.146 | 0.540 | 3.07 | 29.4 |
| 1 | 50 | -0.555 | 0.009 | 0.441 | 1.164 | 4.94 | 37.5 |
| 2 | 50 | -1.296 | -0.127 | 0.699 | 1.920 | 7.30 | 46.9 |
| 4 | 50 | -4.326 | -1.022 | 1.097 | 3.829 | 13.5 | 69.7 |

So gamma theta tends to a fixed function of tau for tau <= 1.8 (the error is of order 1/gamma, as expected), for even and
odd n; the imaginary part (the phase) behaves in the same way. At tau = 1.95 the product still grows at these cut-offs:
this is the non-uniformity near the turning point (T7). The quantity bounded in step 5, gamma sum_k |ln r_k - ln c(W_k)|,
is 0.75 (n = 0, tau = 1.0), 6 to 7 (n = 0, tau = 1.8), 7.1 (n = 4, tau = 1.0), 22 to 26 (n = 4, tau = 1.8), stable in c.

## A8. What Theorem 1 gives for experiment 24, and what it does not

**Corollary 1 (leading order, with H_2). PROVED.** For fixed n, uniformly for u in a closed interval inside (0, 2):

    (1/c) ln | m_n(1/2 + 2 pi c u i) / psi_n(1) |  ->  H_2(u)      as c -> infinity,

and the difference is (1/c) [ -ln(4 pi c) - (1/2) ln(sin p cos p) + ((2n+1)/4) ln tan(p/2) ] + O(c^(-3/2)).
So the potential H_2 of rStation papers 80/81 is, exactly, the exponential rate of the prolate Mellin transform measured
against the edge value psi_n(1). This is the proved form of "the two pictures give the same function".

**Corollary 2 (the shape: c g and f1_n). PROVED.** For fixed n and t = gamma tau, t' = gamma tau' with tau, tau' in [tau1, tau2]:

    ln | m_n(1/2+it) / m_n(1/2+it') | = [ -pi t/4 + ((2n-1)/4) ln t + c g(x) + f1_n(x) ] - [ the same at t' ] + O(gamma^(-1/2)).

(Use (T1), kappa_n = 2n+1 + O(gamma^(-1/2)) from A3, and the identity
-(1/2) ln(sin p cos p) + ((2n+1)/4) ln tan(p/2) = ((2n-1)/4) ln sin p + f1_n - ((2n+1)/4) ln 2.
With the cited expansion of chi_n the error is O(ln(gamma)/gamma).)
The bracket -pi t/4 + ((2n-1)/4) ln t is, up to a constant, ln of the Mellin transform of the Hermite function
H_n(z sqrt gamma) exp(-gamma z^2/2) at 1/2 + it (Stirling). So: **ln|m_n| minus ln|Hermite transform| = c g(x) + f1_n(x) + constant + o(1),
with a constant that does not depend on the height.** This is the law of experiment 24 for the prolate functions, with
f1_n = -(n + 1/2) ln cos(p/2) - (1/2) ln cos p for every n, even or odd.

**The constant (NOT proved by me; CERTIFIED at four cut-offs; CITED in the limit).** Normalise the Hermite function so
that it matches psi_n at the centre: psi_n(z) ~ k_n H_n(z sqrt gamma) exp(-gamma z^2/2) near z = 0, i.e. k_n = psi_n(0)/H_n(0)
for even n and k_n = psi_n'(0)/(sqrt(gamma) H_n'(0)) for odd n. Then

    ln |m_n(1/2+it)| - ln |k_n m_n^Hermite(1/2+it)| = c g(x) + f1_n(x) - K_n(gamma) + o(1),
    K_n(gamma) := ln | k_n/psi_n(1) | - ln( e^gamma / ( 2^(2n+1) sqrt(pi) gamma^((n+1)/2) ) ).

K_n does not depend on t. The statement "K_n(gamma) -> 0" is a connection formula between the centre and the edge of the
prolate function (for n = 0: psi_0(1)/psi_0(0) = 2 sqrt(pi gamma) e^(-gamma) (1 + o(1))). Status:
* CERTIFIED (section A'): gamma K_n = 0.2560, 0.2522, 0.2510, 0.2506 (n = 0) and 4.567, 4.362, 4.299, 4.278 (n = 4) at
  c = 5, 13, 30, 50; similar for n = 1, 2. So K_n is of order 1/gamma at these cut-offs.
* CITED: Dunster, "Asymptotics of prolate spheroidal wave functions" (arXiv:1601.00699; J. Classical Analysis), gives
  approximations of the angular function on 0 <= x <= 1 - d (parabolic cylinder function, his (6.9), relative error
  O(gamma^(-2/3) ln gamma)) and on 1 - d <= x < 1 (Bessel function I_0, his (6.8), relative error O(1/gamma)) with the SAME
  normalising constants, for gamma -> infinity and 0 <= m <= n <= (2/pi) gamma (1 - delta); m = 0 and n fixed is inside
  this range. This gives K_n -> 0. I read his abstract, introduction and sections 4 to 6 as text; I did not reduce his
  constants to my closed form by hand. That reduction is confirmed only by the certified numbers above.
* Why the recurrence alone does not give it: in the Hermite region (|w| below sqrt(gamma)) the two solutions of (A1) differ
  only by a power of k, so the backward recursion does not forget its start there. A proof along my lines would need the
  rotation of the error terms (see part C).

**What Theorem 1 says about G of experiment 24.** For the prolate guess ("model A": zeta(w) lambda^w m(w) with m the
zero-integral combination of m_0 and m_4, divided by Xi and normalised at t = 0):
ln G_A(t) = c g(x) + f1_4(x) + o(1) for x in a closed interval inside (0, 1) is proved up to the constants K_0, K_4 and the
values of m_0, m_4 at w = 1/2 and w = 1 (these are "centre" quantities of the same kind as K_n). It is CERTIFIED at
c = 5, 13, 30, 50 with explicit bounds (A'). It is NOT a statement about the true ground state (see T8).

**A consequence that is new: no zeros below the turning point (PROVED, asymptotic).** m_n(1/2 + it) is not 0 for
tau1 gamma <= t <= tau2 gamma and gamma >= gamma_0. So the transform of a single prolate function has no zeros of its own
below the turning point (for large gamma); all its zeros there come from zeta.

**Which indices n.** Theorem 1 and its corollaries hold for **every index n = 0, 1, 2, ..., even or odd**. There is no
parity restriction in the statement or in the proof (numerical checks: n = 0 to 5). Which indices occur in an application
is a separate, arithmetic question, and there a restriction does appear:
* For zeta, ACL and Carachalios (Zenodo 10.5281/zenodo.25004106) use only the indices 4j (even sector) and 4j + 2 (odd
  sector). The reason can be seen from the phase: below the turning point arg m_n(1/2 + it) = theta_RS(t) - (t/2) ln c + n pi/4
  (theta_RS = Riemann-Siegel theta; formal, CHECKED to 5 digits for n = 0, 1, 2, 4, 5 in `t10_phase.txt`). So the model
  transform zeta(1/2 + it) lambda^(it) m_n(1/2 + it) has the constant phase n pi/4. It is real (an even real state) only for
  n = 0, 4, 8, ..., and purely imaginary (an odd real state) only for n = 2, 6, 10, ... For odd n it is neither.
* For real Dirichlet characters experiment 26 reads the index from the eigenvalue: n = 1 for odd characters, n = 0 for even
  characters, n = 4 for zeta; the odd block has index n + 2; the levels are n, n + 2, n + 4, n + 6. This fits the same rule:
  for an odd character theta has the constant +pi/8 instead of -pi/8, which is the shift pi/4 of n = 1.
So: f1_n is a statement for all n; in the arithmetic use only one n per family (and its steps of 2 or 4) appears.

## A9. How eps depends on the matrix size N (PROVED inequality)

Let eps_N be the lowest eigenvalue of QW on E_N.

**Statement.** (i) eps_M <= eps_N for M > N. (ii) Let xi be the unit lowest eigenvector in E_M, let r be the part of xi in
the modes N < |j| <= M, and q = ||r||^2 < 1. Then

    0  <=  eps_N - eps_M  <=  ( QW(r, r) - eps_M q ) / ( 1 - q ).

**Proof.** (i) E_N is a subspace of E_M and the lowest eigenvalue is the minimum of QW(f, f)/||f||^2 over the space.
(ii) Let P xi = xi - r (it is in E_N). QW(P xi, P xi) = QW(xi, xi) - 2 Re QW(r, xi) + QW(r, r) = eps_M - 2 eps_M <r, xi> + QW(r, r)
= eps_M (1 - 2q) + QW(r, r), because <r, xi> = ||r||^2 = q. Also ||P xi||^2 = 1 - q. So eps_N <= (eps_M (1 - 2q) + QW(r, r))/(1 - q).
Subtract eps_M. QED.

Reading: the price of a smaller matrix is at most the "energy" of the part of the state that is cut away. Part T9 uses
this to explain why eps falls like 1/N at first. (The evaluation of QW(r, r) there is a GUESS, not a proof.)

---------------------------------------------------------------------------------------------------

# Part A'. Certified statements (computer-assisted; ball arithmetic)

Script `a2_certify.py` (it extends `a1_certify.py` of 17 December, which I checked line by line and found sound);
outputs `a2_certify_c5.txt`, `_c13`, `_c30`, `_c50`. Every number below is an enclosure computed with python-flint "arb"
balls at 626 to 1199 bits. **What is certified is a statement about the prolate model at the four cut-offs, not about a
limit and not about the true ground state.**

How the certification works (each step is a proof for the given numbers).
1. *The eigenvalue.* In the basis of normalised Legendre polynomials of one parity the prolate operator is a symmetric
   tridiagonal (Jacobi) matrix J with entries a_i, b_i (explicit). For an exact number x the script computes the pivots
   p_0 = a_0 - x, p_i = a_i - x - b_(i-1)^2/p_(i-1) with balls. By Sylvester's law the number of negative pivots among
   the first K is the number of eigenvalues below x of the K x K corner of J. Past an index i_0 with
   (2 i_0)(2 i_0 + 1) - x >= 2 gamma^2/3 and p_(i_0) >= (a_(i_0) - x)/2 all later pivots are positive (induction: b_i <= 0.3 gamma^2
   and a_i - x >= gamma^2, so p_(i+1) >= a_(i+1) - x - 2 b_i^2/(a_i - x) >= (a_(i+1) - x)/2). The eigenvalues of the corners
   decrease to those of J. So the count is exact for J. Counts j at x_lo and j+1 at x_hi prove that exactly one
   eigenvalue, chi_n with n = 2j or 2j+1, lies in [x_lo, x_hi]; the width is 2 x 10^-88 (c = 5) to 2 x 10^-342 (c = 50).
2. *The function.* For every chi in that interval the solution regular at z = 1 with value 1 there is sum_k c_k (1-z)^k with
   2 (k+1)^2 c_(k+1) = (k(k+1) - chi + gamma^2) c_k - 2 gamma^2 c_(k-1) + gamma^2 c_(k-2). Its Mellin transform is exactly
   sum_k c_k B(w, k+1) (Beta function). Tail: once 1/(2q) + (|chi - gamma^2|/q + 2 gamma^2/q^2 + gamma^2/q^3)/(2 (K+1)^2) <= 1
   (q = 0.6), induction gives |c_k| <= A q^k for k >= K, and |B(w, k+1)| <= 1/Re w. The tail is added to the ball.
3. The quantities are then evaluated with balls at all ring points.

**Certified results.**

(a) Model A against the two-term law, at ALL ring points t_j = 2 pi j / ln c with x <= 0.9:

    | ln G_A(t_j) - c g(x_j) - f1(x_j) |  <=  B_c,       f1 = f1_4,

| c | ring points | B_c | where | value at x near 0.1, 0.3, 0.5, 0.7, 0.8 |
|---|---|---|---|---|
| 5 | 14 | 0.36588037 | x = 0.870 | 0.00156, 0.01066, 0.03315, 0.09494, 0.24113 |
| 13 | 60 | 0.18240853 | x = 0.900 | 0.00038, 0.00339, 0.01106, 0.03362, 0.05969 |
| 30 | 183 | 0.05954405 | x = 0.897 | 0.00014, 0.00141, 0.00473, 0.01344, 0.02442 |
| 50 | 352 | 0.03504341 | x = 0.900 | 0.000086, 0.00084, 0.00282, 0.00792, 0.01445 |

    The difference is positive at every sample; c times it is about 0.004, 0.042, 0.14, 0.40, 0.72 at the five places
    for c = 13 to 50 (this is the next term f2(x)/c), and about 1.8 to 2.4 at x = 0.9.

(b) Theorem 1 for single functions: theta_n(t) = ln|m_n(1/2+it)/psi_n(1)| - (right side of (T1) with the certified kappa_n),
at all ring points with 0.1 <= x <= 0.9:

| c | points | n = 0 | n = 1 | n = 2 | n = 4 |
|---|---|---|---|---|---|
| 5 | 13 | 0.0945 | 0.1565 | 0.2363 | 0.4469 |
| 13 | 54 | 0.0491 | 0.0776 | 0.1143 | 0.2143 |
| 30 | 163 | 0.01660 | 0.02659 | 0.03927 | 0.07301 |
| 50 | 313 | 0.00997 | 0.01590 | 0.02339 | 0.04315 |

    (bounds for max |theta_n|, rounded up; the largest value is always at the top, x = 0.9; gamma times the bound is 3 to 4 for n = 0 and
    13 to 18 for n = 4.)

(c) Connection constants K_n (defined in A8), enclosures:

| c | K_0 | K_1 | K_2 | K_4 |
|---|---|---|---|---|
| 5 | 0.008148 | 0.016517 | 0.049995 | 0.145383 |
| 13 | 0.003088 | 0.006207 | 0.018679 | 0.053408 |
| 30 | 0.001331 | 0.002668 | 0.008016 | 0.022799 |
| 50 | 0.000798 | 0.001597 | 0.004795 | 0.013618 |

    gamma K_n at c = 50: 0.2506, 0.5018, 1.5065, 4.2783.

Not certified: anything at c = 100 (the eigenvalue count needs more bits than I gave it; not required).

---------------------------------------------------------------------------------------------------

# Part B. Statements that follow from published theorems

| Statement | Theorem used | Hypotheses | Did I check them? |
|---|---|---|---|
| chi_n = (2n+1) gamma - (n^2+n+3/2)/2 + O(1/gamma) | DLMF 30.9.1 (Meixner and Schaefke 1954; Mueller 1963) | n fixed, gamma -> infinity | Formula compared with my numbers to 6 digits. The proof in the sources was not read. Only the weaker A3 is proved here. |
| K_n(gamma) -> 0 (the constant of A8), so that ln\|m_n\| - ln\|Hermite\| = c g + f1_n + o(1) with the Hermite function matched at the centre | Dunster, arXiv:1601.00699 (J. Class. Anal.), eqs (6.6) to (6.9), with error bounds; older: Dunster, SIAM J. Math. Anal. 17 (1986) 1495-1524 (abstract only) | gamma -> infinity, m = 0, 0 <= n <= (2/pi) gamma (1 - delta) | The range of parameters: yes. The reduction of his constants p_n^m, q_n^m to e^gamma/(2^(2n+1) sqrt(pi) gamma^((n+1)/2)): only by the certified numbers (gamma K_n -> 0.25, 0.50, 1.5, 4.3). |
| The explicit formula (EF) of A5 | Weil; in the form of CCM (4.2) (Bombieri) | f^* * g in the Weil class | Yes for E_N (continuous, piecewise smooth, compact support). |
| Uniform (Airy-type) behaviour of I_(i nu)(x) near nu = x, used in T7 | Dunster, SIAM J. Math. Anal. 21 (1990) 995-1018 (Bessel functions of purely imaginary order); Olver's book, chapters 10-11 | real nu, x > 0 | NOT checked: our order is 1/4 + i t/2 (not purely imaginary) and we need the sum (A4), not one term. T7 is therefore "derived and checked by numbers", not proved. |
| The zero-error identity (A5) as a known tool | rStation paper 80, v3, eqs (2.1), (3.1), (3.2'); Groskin, arXiv:2607.02828; Oviedo Briones (below) | their settings | Read through the literature helper's notes only (`lit_update_dec24.md`). A5 proves it again from (EF) with its own hypotheses, so nothing in this file depends on those texts. |
| Above 4 pi c the zeros of the object fall behind the zeta zeros at the rate arccosh(t/(4 pi c))/(2 pi); the leading curve is c g(x) | J. Oviedo Briones, "A lower bound for the smallest eigenvalue of the Weil form on [1/lambda, lambda]", Zenodo 10.5281/zenodo.25493904 (V3.0, 21 Dec 2026). The text says it was made with AI help and "not yet been reviewed by a human expert". | RH plus a separation hypothesis on the zeros; his statement is about a product over selected zeros (a comparison function), not about the ground state | NOT checked by me: I did not read his proof, only the literature helper's notes. I use nothing from it. Part T7 derives the same rate for the prolate model by another route and checks it on the true ground states. |
| Indices 4j (even sector) and 4j+2 (odd sector) | ACL, arXiv:2611.13129; Carachalios, Zenodo 10.5281/zenodo.25004106 | their constructions | Not checked; consistent with the phase rule at the end of A8. |
| RH itself, where a statement says "assuming RH" | announced as formally verified in Lean in November 2026 (Lean FRO, Mathlib Initiative), see `lit_update_dec24.md`, section on Alpoge | - | NOT checked by me or by anyone in this project. Every statement that uses it says so, and the form without RH is given too. |
| Three-term recurrences with a turning point (Wong-Li; Geronimo-Bruno-Van Assche) | not used | their theorems are for recurrences in the index of orthogonal polynomials with real coefficients | Not applicable as they stand: our recurrence runs in the real direction of w at fixed height, and the height enters as a parameter. The proof of Theorem 1 does the needed work directly. |

---------------------------------------------------------------------------------------------------

# Part C. What stays formal (not proved)

1. **The constant K_n(gamma)** (A8): certified at four cut-offs, cited in the limit, not proved here.
2. **The neighbourhood of the turning point** (|2 - tau| of order gamma^(-2/3)) **and the region above it**: part T7 gives one
   formula for size and phase and tests it against exact values (errors 0.3/gamma and 0.2/gamma), but no error bound is
   proved. Theorem 1 itself is proved only for tau in a closed interval inside (0, 2). (The same proof should work for
   tau > 2, where the backward map contracts even at X = 0; I did not write it out.)
3. **Heights t of order 1 up to o(gamma)**: not covered by Theorem 1. A proof would have to use the rotation of the errors
   (the multiplier of the backward map is e^(2 i theta), not 1) and the exact Hermite solution as the approximant.
4. **The term f2(x)/c**: measured only (c times the certified differences in A'(a)). In the picture of part T10 it is the
   second-order term of the same calculation; I did not compute it.
5. **The true ground state.** Everything in A7, A8, A' is about prolate functions. That the true ground state is close
   to the prolate guess is the result of ACL (their distance about c^-1.75) and of our measurements. The measured
   difference (the factor cos(p/2)^(-delta) of part T8) is **not explained**.
6. **The sign t_k > gamma_k and the value of C_k** (A6, T7): the equivalence is proved; C_k > 0 is checked and has a
   formal formula.
7. **The limit N -> infinity of the identity (A5)**: not checked (domain questions).
8. **Everything above the edge for the true ground state** (T7): the counting law, the arcsine law, the formula for C_k,
   the level formula of T10. These are formal arguments for the prolate model plus numerical checks on true ground
   states. In particular the step "the sum over n in the model is dominated by its first term above the edge" and the
   step "no logarithm in the share of eps" are not proved.
9. **The constant rho = eps/delta_4** (T9, T11.4): only the factor 3/(2 sqrt 2 N2) is derived; the number kappa_eff is not.
10. **The factor 1/ln(t/2 pi) of the true ground state above the edge** (assumption (C) of T11.2): supported by data, two
   heuristic reasons, no derivation.

---------------------------------------------------------------------------------------------------

# Part T7. Near and above the turning point t = 4 pi c

**Status of this whole part: formal derivations (GUESS level) with numerical checks (CHECKED, digits given). Nothing in
T7 is proved.** "Exact values" means values of the prolate Mellin transform computed to 30 digits or more with `pm.py`.
"True ground state" means a stored lowest vector of the Weil matrix.
Scripts: `t7_uniform.py`, `t10_phase.py`, `t7_ground.py`, `t7_errlaw.py`, `t7_lastzero.py`, `t7_share_airy.py`.

## T7.1 Two roots that merge

For w = 1/2 + it + 2k with t large, the recurrence (A1) says that the ratio r = m(w+2)/m(w) solves, to leading order,

    gamma^2 r^2 - (t^2 + chi) r + t^2 = 0,     so   r = tau e^(+- i th),    cos th = ( tau + kappa/(gamma tau) ) / 2,        (T7.1)

with tau = t/gamma and kappa = chi/gamma. For kappa = 0 this is cos th = tau/2 = x, so th = pi/2 - p.
* Below the turning point the two roots are complex, of the same size tau. m follows one of them; this is Theorem 1.
* The roots merge when cos th = 1:  **tau_tp = 1 + sqrt(1 - kappa/gamma), that is t_tp = 4 pi c - kappa_n/2 - ...**
  For the zeta ground state (n = 4, kappa = 9) the turning point is at 4 pi c - 4.5, not at 4 pi c.
* Above it the roots are real, r = tau e^(+-q') with cosh q' = (tau + kappa/(gamma tau))/2. m follows the smaller one,
  because m(w) tends to psi(1)/w for large w and so its ratio tends to 1. For kappa = 0 the smaller root is 1 + e^(-2q).

## T7.2 One formula for size and phase through the turning point

Define zeta_A(t) >= 0 (the "Airy phase") and Z(t):

    below t_tp:   zeta_A = (gamma/2) x integral of th over tau' from tau to tau_tp,      Z = + (3 zeta_A/2)^(2/3),
    above t_tp:   zeta_A = (gamma/2) x integral of q' over tau' from tau_tp to tau,      Z = - (3 zeta_A/2)^(2/3).

For kappa = 0 these are closed forms: zeta_A = c H_2(tau) below (so (2/3) Z^(3/2) = c H_2 exactly: the Airy variable is
rStation's H_2) and zeta_A = 2 pi c (q cosh q - sinh q) above, cosh q = x.

**Formula (UA').**

    m_n(1/2 + it)  ~  psi_n(1) (sqrt(pi)/(2 gamma)) |Z|^(1/4) ( |sin th| tau/2 )^(-1/2)  [ Bi(Z) - i Ai(Z) ]  e^( i ( theta_RS(t) - (t/2) ln c + n pi/4 ) )

(above the turning point read sinh q' for |sin th|). Ai, Bi are the Airy functions, theta_RS is the Riemann-Siegel theta
function. Separately:

    size:    |m_n| / psi_n(1) = (sqrt(pi)/(2 gamma)) |Z|^(1/4) (|sin th| tau/2)^(-1/2) sqrt( Ai(Z)^2 + Bi(Z)^2 ),
    phase:   arg m_n = theta_RS(t) - (t/2) ln c + n pi/4 - Phi(Z),      Phi(Z) = arctan( Ai(Z)/Bi(Z) )  taken continuous.

Phi is 0 far below the turning point (there Phi ~ (1/2) e^(-2 zeta_A)), pi/6 at the turning point, and zeta_A + pi/4 far above.

Where it comes from: the first term of the Bessel series (A4) is I_s(gamma) with complex order s, which has a uniform
expansion with Airy functions (Olver; Dunster 1990); using the exact angle of (T7.1) in the Airy phase takes care of the
terms with kappa. The constant in front is fixed by Theorem 1: far below the turning point sqrt(Ai^2 + Bi^2) ~ Bi ~
e^(zeta_A)/(sqrt(pi) Z^(1/4)), and the formula becomes (T1) exactly (I checked: the kappa part of zeta_A is
(kappa/4) ln tan(p/2)). The constant n pi/4 in the phase is the constant of the Hermite function of index n.

**CHECKED against exact values.**

Size, largest |ln(exact) - ln(formula)| over tau = 0.5 to 6 (`t7_uniform.txt`):

| c | n = 0 | n = 1 | n = 4 | gamma x largest |
|---|---|---|---|---|
| 13 | 0.0035 | 0.0038 | 0.0047 | 0.29 to 0.39 |
| 50 | 0.00092 | 0.00094 | 0.00099 | 0.29 to 0.31 |
| 100 | 0.00046 | 0.00046 | 0.00048 | 0.29 to 0.30 |
| 250 | 0.00018 | 0.00018 | 0.00019 | 0.28 to 0.30 |

Phase, largest |exact - formula| over tau = 0.6 to 10, n = 0, 1, 2, 4, 5 (`t10_phase.txt`): 0.00081 pi to 0.00088 pi at
c = 13 and 0.00021 pi at c = 50, that is 0.22/gamma. Below the turning point (tau up to 1.7) the difference is below
5 x 10^-6 pi: there the phase is locked to theta_RS(t) - (t/2) ln c + n pi/4.

So both errors behave like a constant over gamma, the same for all n tested, with no loss at the turning point.
**Conjecture: (UA') holds with relative error O(1/gamma), uniformly for tau >= tau1 > 0 and fixed n.**

Simpler formulas that I also tested, for the record: the same without the shift of the turning point (kappa only in the
amplitude) is worse by a factor 10 to 50 for n = 4 (errors up to 0.26 at c = 13 and 0.08 at c = 250); the first one or
two terms of the Bessel series (A4) with their standard coefficients are good only for n = 0.

## T7.3 What the formula says about the size

* **At the turning point:** |m_n| = sqrt(pi) Ai(0) 2^(-1/6) psi_n(1) gamma^(-5/6) = 0.5606 psi_n(1) gamma^(-5/6).
  (Check, c = 250, n = 0: t |m|/psi(1) = 3.79 to 3.80 exact, 3.82 formula.)
* **Width of the Airy zone:** Z = (t_tp - t) / ( 2^(2/3) gamma^(1/3) ). One Airy unit is 1.59 (2 pi c)^(1/3) in height: 6.9
  (c = 13), 10.8 (c = 50), 18.5 (c = 250). In x = t/(4 pi c) the zone shrinks like c^(-2/3).
* **Floor above the turning point:**  |m_n(1/2 + it)| ~ (psi_n(1)/t) (1 - (4 pi c/t)^2)^(-1/4), the same for every n to leading
  order. Check (c = 250, n = 0; exact / formula for t |m|/psi(1)): 2.129/2.134 (tau = 2.05), 1.5487/1.5493 (2.2), 1.2908/1.2910
  (2.5), 1.15822/1.15829 (3), 1.07454/1.07457 (4), 1.02987/1.02988 (6).
* **Relation to rStation paper 81.** Their edge law H_2(v) = (2 pi/3)(2 - v)^(3/2) (1 + O(2 - v)) is exactly the statement
  Z = (pi c)^(2/3) (2 - tau) (1 + ...): the edge law is the Airy zone. The formula adds what replaces exp(c H_2) there:
  the function Bi(Z) - i Ai(Z) in place of exp((2/3) Z^(3/2)). Below the turning point |Bi - i Ai| has no zeros, in
  agreement with the proved "no zeros below" of A8.

## T7.4 Above the edge the object loses zeros: the counting law

**Derivation (formal).** In the prolate model the transform is F(t) = lambda^w H_c(w) m(w) - (lower-end part), w = 1/2 + it,
H_c(w) = sum over n < c of n^(-w). The factor lambda^(it) m(1/2 + it) is the "carrier".
* Below the turning point its phase is theta_RS(t) + n pi/4: it turns exactly as fast as zeta needs, (1/2) ln(t/2 pi) per
  unit height. Every term of H_c fits, the product is a real multiple of Z(t), and the zeros are the zeta zeros.
* Above it the carrier falls behind by Phi(Z(t)). Its turning rate drops to L/2 + (1/2) ln(1 + e^(-2q)) (this is (1/2) ln of
  the small root of (T7.1) times c), which is less than (1/2) ln(t/2 pi) by exactly q/2, q = arccosh(t/(4 pi c)).
* The object is a real function made of waves with frequencies between -L/2 and L/2. Above the edge the fastest wave is
  the carrier with n = 1 and it is the largest (the terms n >= 2 are slower and smaller by n^(-1/2); they make a ripple).
  So the zeros of F are counted by the phase of the carrier.

Result, valid below, at and above the edge:

    (number of zeros of F below t)  =  N_zeta(t) - Phi(Z(t))/pi          (smooth parts),                               (T7.4)

where N_zeta(t) = theta_RS(t)/pi + 1 is the smooth count of zeta zeros. Three consequences:

1. **Counting law.** Well above the edge Phi = zeta_A + pi/4, so the number of zeta zeros between 4 pi c and X times 4 pi c
   that have no partner among the zeros of F is, to leading order,

       2c ( q cosh q - sinh q ),   cosh q = X          (rate: arccosh(t/(4 pi c)) / (2 pi) per unit height).

   The next terms are bounded: (kappa/(4 pi)) (pi/2 - arcsin(1/X)) + a constant (part T10 has all of them).
2. **Density.** Above the edge F has (1/2 pi) ( L + ln(1 + e^(-2q)) ) zeros per unit height: (1/2 pi) ln(2c) at the edge (the
   zeta density there), falling to the ring density L/(2 pi).
3. **Balance.** Below the edge zeta has 2c(1 - ln 2) = 0.614 c FEWER zeros than the ring has modes (low down the zeta
   zeros are sparse). Above the edge F has exactly this number MORE than the ring: the integral of
   (1/2 pi) ln(1 + e^(-2q)) over t from 4 pi c to infinity is 2c(1 - ln 2). So the shortfall below the edge is made up
   above it, and the total count agrees with the ring, as it must for a function that lives on the window.

**CHECKED on true ground states** (`t7_ground_*.txt`). Number of zeta zeros minus number of real zeros of F between 4 pi c
and X times 4 pi c: measured / formula 2c(q cosh q - sinh q).

| X | c = 5 (N = 1920) | c = 13 (N = 480) | c = 20 (N = 1920) | c = 30 (N = 1440) |
|---|---|---|---|---|
| 1.25 | 1 / 1.2 | 3 / 3.0 | 5 / 4.7 | 7 / 7.0 |
| 1.5 | 3 / 3.3 | 9 / 8.5 | 13 / 13.0 | 20 / 19.5 |
| 2 | 9 / 9.0 | 23 / 23.4 | 36 / 36.1 | 54 / 54.1 |
| 3 | 25 / 24.6 | 64 / 64.0 | 98 / 98.4 | 148 / 147.6 |
| 4 | 45 / 43.8 | 114 / 113.9 | 175 / 175.2 | 263 / 262.8 |
| 5 | 66 / 65.6 | 171 / 170.6 | 263 / 262.5 | 394 / 393.8 |
| 6 | 90 / 89.5 | 233 / 232.7 | 358 / 358.1 | 538 / 537.1 |
| 8 | 143 / 142.1 | 370 / 369.5 | 569 / 568.5 | 853 / 852.7 |
| 10 | 200 / 199.8 | 521 / 519.5 | 799 / 799.3 | - |

Agreement within one zero everywhere (the c = 13 run at N = 1920 gives 520 in the last row). Whole numbers cannot show
the bounded next terms; part T10 tests those with the exact positions.
Also measured: above the edge the zeros of F are no longer near zeta zeros (only 6% to 39% of them lie within 0.1 gap
of one, which is what chance gives).

The same rate, D'(t) = arccosh(t/R)/(2 pi), is proved by Oviedo Briones for his product over selected zeros; see
"Relation to the literature".

## T7.5 The size of the zero errors near the edge, with nothing fitted

Formula (T7.4) says that below the turning point the count of zeros of F is behind the zeta count by Phi(Z)/pi. So zero
number k of F should sit above its zeta zero by about

    ( t_k - gamma_k ) / gap_k   ~   Phi( Z(gamma_k) ) / pi,       gap_k = 2 pi / ln(gamma_k/2 pi),                     (T7.5)

with kappa = 9. No eps and no fitted number enter. Far below the edge Phi ~ (1/2) exp(-2 c H_2), the known exponential.
The sign is right: it puts every zero of F above its zeta zero, as observed (A6).

**CHECKED** on the stored zeros (`t7_errlaw.txt`), all zeros with predicted error between 3 x 10^-6 and 0.3 of a gap:

| c | zeros | measured / predicted, geometric mean | smallest, largest | last zero with error below 1% of the gap: measured, predicted |
|---|---|---|---|---|
| 5 | 8 | 0.99 | 0.56, 1.73 | 9, 10 |
| 8 | 12 | 1.13 | 0.47, 3.55 | 23, 23 |
| 13 | 16 | 1.22 | 0.45, 3.39 | 52, 52 |
| 20 | 22 | 1.11 | 0.32, 4.14 | 96, 99 |
| 30 | 27 | 0.86 | 0.23, 4.70 | 173, 175 |
| 40 | 32 | 0.93 | 0.17, 5.03 | 257, 257 |
| 50 | 36 | 0.61 | 0.13, 2.08 | 347, 346 |

So the formula gives the right size on average at every cut-off, over five powers of ten. Single zeros differ from it by
a factor up to about 4 either way. That scatter is expected: by the exact identity (A5) the error of one zero is
eps C_k/(gamma_k F'(gamma_k)^2), and F'(gamma_k)^2 changes a lot from zero to zero; (T7.5) knows only the smooth trend.

**The last correct zero.** Phi(Z)/pi = 0.01 at Z = 1.55. So the last zero with error below 1% of a gap is about 1.5 Airy
units below the turning point:

    t_last  ~  4 pi c - 4.5 - 1.5 x 2^(2/3) (2 pi c)^(1/3)  =  4 pi c - 4.5 - 2.4 (2 pi c)^(1/3).

Height of the last correct zero, observed / this closed form (`t7_lastzero.txt`): 48.0/50.6 (c = 5), 84.7/87.1 (8),
147.4/148.5 (13), 229.3/234.9 (20), 356.0/358.8 (30), 481.8/483.1 (40), 608.4/607.6 (50). In zero numbers the miss is
0 to 3. Predictions: zero number 840 (height 1231.7) for c = 100; height 3109 for c = 250, where ACL report "near 3110".
For comparison, that file also has the rule of phase 2 (zero-error law with a fitted S) and the same rule with
C_k = 1/cos p and no fit. Their misses in zero numbers for c = 5, 8, 13, 20, 30, 40, 50 are 0, 0, 1, 0, 0, 0, 5 and
0, 0, 1, 0, 1, 3, 5; at c = 250 the no-fit rule gives height 3093. The closed form is the simplest and at least as good.

## T7.6 Where eps sits: the arcsine law

eps is the sum of F(gamma)^2 over the zeta zeros (rule (S0)). Above the edge the size of the carrier is the floor of T7.3,
so F^2 is proportional to 1/(t^2 sqrt(1 - R^2/t^2)), R = 4 pi c.

**Assumption (GUESS).** The mean of F(gamma)^2 over the zeta zeros near height t, times the number of zeros per unit height,
is proportional to 1/(t^2 sqrt(1 - R^2/t^2)) with no other slowly changing factor; and the part below the edge is small.

Then, normalised to 1 (the integral of (2/pi) dy/(y sqrt(y^2 - 1)) from 1 to X is (2/pi) arccos(1/X)):

    share of eps carried by the zeros below X times 4 pi c   =   (2/pi) arccos(1/X),      X >= 1.                    (T7.6)

An honest word on the assumption. For a frozen function with a plain jump at the window edge the mean of F(gamma)^2 would
itself be the floor squared, and the density of zeros would bring an extra factor ln(t/2 pi). The data clearly prefer the
law WITHOUT this logarithm. In a formula: the mean of F(gamma)^2 near height t is 2 eps R / ( t^2 sqrt(1 - R^2/t^2) ln(t/2 pi) ).
So the true ground state is smaller than the frozen guess above the edge by the factor 1/ln(t/2 pi) in the square. This
is what a minimiser should do (it gets small where the zeros are dense), but I have no derivation. Above the top of the
ring (t > t_N) the function is frozen again and the logarithm comes back; this is the far-tail law of experiment 28.
Joining the two laws at t_N gives J_c/(4 pi c) = (2/pi)/ln(t_N/2 pi) = 0.140, 0.145, 0.144, 0.136, 0.130 for c = 13, 20, 30,
40, 50, against the measured 0.151, 0.138, 0.137, 0.128, 0.121 of experiment 28 (within 8%).

**CHECKED** on true ground states (my runs; zeros above 0.85 R only, the lower ones carry less than 10^-4):

| X | law | c = 5 (N = 1920) | c = 13 (N = 1920) | c = 20 (N = 1920) | c = 30 (N = 1440) |
|---|---|---|---|---|---|
| 1.0 | 0 | 0.286 | 0.106 | 0.124 | 0.140 |
| 1.2 | 0.373 | - | 0.338 | 0.424 | 0.407 |
| 1.5 | 0.535 | - | 0.512 | 0.568 | 0.549 |
| 2 | 0.667 | 0.691 | 0.653 | 0.682 | 0.668 |
| 3 | 0.784 | 0.789 | 0.777 | 0.792 | 0.781 |
| 4 | 0.8391 | - | 0.8343 | 0.8466 | 0.8391 |
| 5 | 0.8718 | 0.8835 | 0.8700 | 0.8768 | 0.8715 |
| 6 | 0.8934 | - | 0.8897 | 0.8979 | 0.8936 |
| 8 | 0.9202 | - | 0.9135 | 0.9243 | 0.9224 |
| 10 | 0.9362 | 0.9474 | 0.9297 | 0.9400 | - |
| 20 | 0.9682 | 0.9748 | 0.9630 | - | - |

Within 0.015 for X >= 2 at c = 13, 20, 30 (0.024 at c = 5) and within 0.005 for X >= 4 at c = 20 and 30.
The law has no fitted number. The coordinator found the same law on the same night ("arcsec law", F28.8) and measured it
to 0.01 at c = 13, 30, 40, 50 for X >= 1.5. What exactly it assumes is discussed in T11.2.

**Against the numbers of experiment 28** (their measurements, my formula):

| quantity | arcsine law | experiment 28 |
|---|---|---|
| half of eps lies below | sqrt 2 = 1.414 times 4 pi c | 1.31 to 1.43 |
| three quarters below | 2.613 | 2.31 to 2.56 |
| nine tenths below | 6.39 | 5.4 to 6.8 |
| share below 8 pi c | 2/3 | 0.66 to 0.71 (0.52 to 0.65 between 4 pi c and 8 pi c, and 0.03 to 0.14 below 4 pi c) |
| share above 8 pi c | 1/3 | 0.29 to 0.34 |

**What the law misses: the share below the edge** (0.03 to 0.14 for c = 13 to 50, 0.29 for c = 5). The law puts 0 there.
A version smoothed with the Airy function (density proportional to |Z|^(1/2) Ai(Z)^2/(|sin th| tau/2); `t7_share_airy.txt`)
gives the start of the curve within a factor 1 to 2 (c = 13, X = 0.95: 0.0142 against 0.0134; c = 20: 0.0037 against
0.0040) and a share below the edge of 0.21, 0.16, 0.11, 0.087, 0.068, 0.058, 0.051 for c = 5, 8, 13, 20, 30, 40, 50,
against the measured 0.29, 0.19, 0.11, 0.12, 0.14, 0.10, 0.03. The measured values jump (a few zeros near the edge carry
most of it), so the predicted fall like c^(-1/3) is neither confirmed nor excluded. GUESS, partly working.

## T7.7 The constant C_k of the zero-error law in closed form

Credit: the split C_k = I_k + T_k is in rStation paper 80 (see A5). What is new here is a closed form for T_k.

Put the arcsine law into the definition of T_k (A5). With y = (height of the zero)/(4 pi c) and y = 1/cos(phi):

    T(x) = integral from 1 to infinity of  ( x^2/(y^2 - x^2) ) (2/pi) dy/(y sqrt(y^2 - 1))
         = (2/pi) integral from 0 to pi/2 of ( 1/(1 - x^2 cos^2 phi) - 1 ) d phi   =   1/sqrt(1 - x^2) - 1.

(The last step is the elementary integral of 1/(1 - x^2 cos^2 phi), equal to pi/(2 sqrt(1 - x^2)); checked numerically.)
With I_k = 1 + <t^2>/gamma_k^2 + ... (<t^2> = 10.2076 is the mean of t^2 with weight Xi(t)^2):

    C_k  =  1/sqrt(1 - x_k^2)  +  <t^2>/gamma_k^2  + smaller terms   =   1/cos p_k + 10.2/gamma_k^2,        x_k = gamma_k/(4 pi c).   (T7.7)

**CHECKED against experiment 28** (T at fixed x, nearly the same for all c, as they found):

| x | 0.1 | 0.3 | 0.5 | 0.7 | 0.8 | 0.9 |
|---|---|---|---|---|---|---|
| 1/sqrt(1 - x^2) - 1 | 0.00504 | 0.0483 | 0.1547 | 0.4003 | 0.667 | 1.294 |
| experiment 28, c = 13 to 50 | 0.0051 to 0.0055 | 0.0485 to 0.0529 | 0.156 to 0.171 | 0.411 to 0.452 | 0.691 to 0.771 | 1.38 to 1.69 |

The formula is 1% to 3% below the measured values up to x = 0.7 (at the larger cut-offs) and 6% to 23% below at x = 0.9.
The reason for the growing miss is the share of eps that sits just below the edge, which the arcsine law leaves out.
Other forms of the same statement: at low height T = x^2/2, that is "Gamma_2 = sqrt 2 times 4 pi c" (experiment 28
measured 1.354 to 1.413 times 4 pi c); and the fit of phase 2, C = 1 + s^2/(S^2 - s^2) with s = t/c, becomes exact with
S(x) = 4 pi x / sqrt(1 - sqrt(1 - x^2)): S = 4 pi sqrt 2 = 17.77 at low height (fitted: 17.0 to 17.75), 15.06 at x = 0.9
(fitted: 14.3 to 14.85).

The coordinator's own test of the same formula (F28.8, 1,031 stored zeros, with the exact I_k): C_k is right to 0.1% to 0.3%
for x < 0.5, 0.8% for x < 0.7, 1.5% to 2.4% for x < 0.8 at c = 13, 30, 50, and about three times worse at c = 20 and 40.

**Consequence for the sign (A6).** By (T7.7) C_k is larger than 1 for every zero below the edge. So, IF the arcsine law
holds to within an error below 1 in T_k, every zero of F below the edge lies above its zeta zero. Formal, not proved.

---------------------------------------------------------------------------------------------------

# Part T8. The true ground state against the prolate guess: the extra factor

Scripts and outputs: `t8_kappa_N.py/.txt`, `t8_shape.py/.txt`, `t8_largec.py/.txt`. Ground states used (read only):
`results/exp19/runs`, `results/exp24/theory_helper/extraN_*`, `results/exp25/runs`, `results/exp28/runs`.

## T8.1 What is measured

G_meas(t_j) = (coefficient of ring mode j) / Xi(t_j), normalised to 1 at j = 0, for a stored ground state.
G_A(t) = the same for the prolate guess ("model A": the zero-integral combination of psi_0 and psi_4), computed
**exactly** with `pm.py`, not from the asymptotic law. D(t) = ln G_meas - ln G_A is the extra factor.
Phase 2 described it as D = kappa_c s^2 with s = t/c.

## T8.2 Its shape is an index shift (CHECKED, about 1%)

Cut-off 20, matrix size 1920 (16 times N*), D divided by four candidate shapes:

| s = t/c | 1.05 | 1.99 | 3.04 | 3.99 | 5.03 | 5.98 | 7.03 | 7.97 | 9.02 | 9.96 |
|---|---|---|---|---|---|---|---|---|---|---|
| x | 0.084 | 0.159 | 0.242 | 0.317 | 0.401 | 0.476 | 0.559 | 0.634 | 0.718 | 0.793 |
| D | 0.00057 | 0.00207 | 0.00489 | 0.00856 | 0.01402 | 0.02039 | 0.02942 | 0.03973 | 0.05442 | 0.07181 |
| D / (-ln cos(p/2)) | 0.6524 | 0.6528 | 0.6535 | 0.6544 | 0.6557 | 0.6570 | 0.6586 | 0.6599 | 0.6610 | 0.6612 |

Over the same range D/s^2 changes by the factor 1.58, D/(2 sin^2(p/2)) by 1.17 and D/(-ln cos p) by 0.83.
So, to about 1%:

    G_true = G_guess x cos(p/2)^(-delta),    that is    ln G_true = c g(x) - (4 + 1/2 + delta) ln cos(p/2) - (1/2) ln cos p + O(1/c).

This is exactly the form of f1_n with the index n = 4 replaced by 4 + delta. In the notation of phase 2,
delta = 128 pi^2 kappa_c (because -ln cos(p/2) is s^2/(128 pi^2) for small s). Extrapolated to N = infinity mode by mode
(Aitken, sizes 480, 960, 1920; the differences fall like 1/N^2): **delta = 0.639 to 0.649 for c = 20.**

It is a change of order one at fixed x. In the data it does not get smaller as c grows.

## T8.3 The numbers at all cut-offs and sizes

delta from the modes with s < 3 (their spread is below 0.01 in every run). N* = 2 c ln c.

| c | N* | delta at the stored sizes (N in brackets) | limit N = infinity |
|---|---|---|---|
| 5 | 16.1 | 0.791 (120), 0.687 (240), 0.666 (480), 0.661 (960), 0.660 (1920) | 0.660 |
| 8 | 33.3 | 1.090 (120), 0.975 (240), 0.836 (480), 0.796 (960), 0.788 (1920) | 0.786 |
| 13 | 66.7 | 0.995 (120), 0.716 (240), 0.509 (480), 0.418 (960), 0.339 (1920) | not reached; below 0.34 |
| 20 | 119.8 | 1.109 (240), 0.845 (480), 0.696 (960), 0.657 (1920) | 0.644 |
| 30 | 204.1 | 0.68 (204), 1.263 (280), 1.083 (560), 0.910 (960), 0.830 (1440) | 0.67 to 0.80 (three sizes, rough) |
| 40 | 295.1 | 0.57 (295), 1.25 (400), 1.05 (800) | not reached |
| 50 | 391.2 | 0.55 (391), 1.39 (520), 1.20 (1040) | not reached |
| 64 | 532.3 | 0.75 (544) | not reached |
| 80 | 701.1 | 0.46 (704) | not reached |

What the table shows:
* At N = N* (the smallest matrix that reaches the edge) delta is 0.46 to 0.75. It jumps to 1.1 to 1.4 for N a little
  larger, then falls with N, first slowly, later like 1/N^2, to a limit between 0.64 and 0.79 (c = 5, 8, 20; probably
  also 30).
* **c = 13 is different and I do not know why:** its delta is still falling at N = 29 N* (the last two steps are equal,
  -0.091 and -0.079), and eps does the same (T9). The other cut-offs with comparable N/N* have converged.
* The limit is not one universal number: 0.66, 0.79, (below 0.34), 0.64, about 0.7 to 0.8. It jumps with c, as rho does.
* At N near N* the factor is not a clean index shift: D/(-ln cos(p/2)) rises from 0.68 to 1.06 (c = 30), 0.55 to 0.85
  (c = 50), 0.75 to 1.19 (c = 64), 0.46 to 0.70 (c = 80) between x = 0.08 and x = 0.88. The clean shape appears only for N well above N*.

**Relation to experiment 26.** It found the index from the shape 0.5 to 1.1 above the index from the eigenvalue, the same
for zeta, odd and even characters, and larger at finite size: +0.51, +0.26, +0.12, +0.03 at N/N* = 2, 4, 8, 16. My numbers
for zeta at c = 20 are delta(N) - delta(infinity) = +0.47, +0.20, +0.05, +0.01 at the same ratios, and the limit 0.64.
So the two experiments see the same thing, and its value for a large matrix is about 0.65 (c = 5, 20) to 0.8 (c = 8).

## T8.4 The new cut-offs 64 and 80 (test of g and f1 beyond c = 50)

File `results/exp25/runs/c64_N544.json` (N = 1.02 N*). ln G_meas minus the two-term law c g + f1_4:

| s | 1 | 2 | 4 | 6 | 8 | 10 | 11 |
|---|---|---|---|---|---|---|---|
| ln G_meas | 1.26 | 5.16 | 20.54 | 46.94 | 85.17 | 137.03 | 168.84 |
| ln G_meas - c g - f1 | 0.0006 | 0.0026 | 0.0109 | 0.0273 | 0.0578 | 0.1239 | 0.1988 |
| exact guess: ln G_A - c g - f1 | 0.00004 | 0.00017 | 0.00074 | 0.00193 | 0.00440 | 0.01093 | 0.02059 |

So at c = 64 the curve c g + f1 gives ln G of the true ground state to 0.07% at x = 0.64 and to 0.12% at x = 0.875.
The middle row is almost all the extra factor of this part (delta = 0.75 to 1.2 at this small N/N*). The last row is the
term f2(x)/c of the guess: c times it at x = 0.48 is 0.124 (c = 64), 0.125 (c = 50), 0.127 (c = 20), a stable number.
File `results/exp25/runs/c80_N704.json` (N = 1.00 N*; it appeared at 00:39 on 25 December):

| s | 1 | 2 | 4 | 6 | 8 | 10 | 11 |
|---|---|---|---|---|---|---|---|
| ln G_meas | 1.61 | 6.45 | 25.74 | 58.77 | 106.08 | 170.72 | 210.85 |
| ln G_meas - c g - f1 | 0.0004 | 0.0016 | 0.0067 | 0.0167 | 0.0350 | 0.0744 | 0.1212 |
| exact guess: ln G_A - c g - f1 | 0.00003 | 0.00014 | 0.00060 | 0.00155 | 0.00350 | 0.00867 | 0.01639 |

At c = 80 the curve c g + f1 gives ln G of the true ground state to 0.03% at x = 0.64 and to 0.06% at x = 0.876.
c times the last row at x = 0.48 is again 0.124.

Because N is only 1.0 N* in both runs, they test g and f1, but not the limit value of delta and not rho.
The file `c100_N924.json` did not exist when this report was closed (checked last at 00:53 on 25 December). When it
exists, one command adds it: `PYTHONPATH=src ./.venv/bin/python results/exp25_theory/t8_largec.py 100 results/exp25/runs/c100_N924.json`
(needs less than 1 GB; it prints the same rows as the two tables above and appends them to `t8_largec.txt`).

## T8.5 What the factor is NOT (each tested)

* Not kappa s^2 exactly (drift by a factor 1.58 across the valley).
* Not a small change of the cut-off c: that would give a term proportional to sin^2(p/2) (17% drift).
* Not more of the term -(1/2) ln cos p (17% drift the other way).
* Not a higher term of the prolate calculation. Those are of size 1/c at fixed x (part T10, point 3), and D is measured
  against the exact guess, which already contains all of them.
* Not an effect of the finite matrix or of precision: it is extrapolated in N, and the runs have hundreds of digits.

## T8.6 Possible reasons (GUESS; none is worked out)

1. **It looks like one number added to the index, on both sides of the edge.** Below the edge it is seen in the size of
   the coefficients (this part). Above the edge it is seen in the positions of the zeros of F: the level formula of
   part T10, with its constant derived and nothing fitted, leaves a small rest that is again fitted by an index excess,
   delta = 0.58 to 0.82 at c = 13 and 20 (N = 480), where this part gives 0.51 and 0.85 at the same N. Two independent
   kinds of data, one size of effect. This suggests that the true ground state solves an equation that differs from the
   prolate one by a term one order below the main terms, the same order as chi_n itself. The Weil form has such terms:
   its prime sum and its archimedean part are not exactly the prolate operator.
2. **The edge of the window.** Above the edge the true ground state is smaller than the frozen guess by 1/ln(t/2 pi) in
   the square (T7.6). The guess has a plain jump at the window edge; the true state apparently does not. The index term
   is exactly the term that connects the edge of the window with the bulk, so a changed edge would change it.
3. The value is not universal (it jumps with c like rho). So a clean closed form may not exist; a formula would have to
   know the primes below c.

**Stated plainly: the common extra factor cos(p/2)^(-delta), delta about 0.65 to 0.8 for a large matrix and 0.5 to 1.1 at
N/N* = 2, the same in all three families of experiment 26, is not explained. It is the main open point of the law.**
The law that IS established for the true ground state is: ln G = c g(x) + f1_4(x) + (a term of the size delta x^2/8),
checked to c = 80.

## T8.7 Why eps and delta depend on N like 1/N, then like 1/N^2

By the inequality of A9 the excess of eps_N over its limit is at most the "energy" of the part of the limit state that
sits in the modes above N. If that energy is about the share of eps carried by the zeros above the top of the ring
(GUESS: it treats the cut modes and the high zeros as the same thing), the arcsine law gives

    eps_N / eps_infinity - 1   ~   (2/pi) arcsin(N*/N)   ~   (2/pi) N*/N.

| N/N* | 2 | 4 | 8 | 16 |
|---|---|---|---|---|
| (2/pi) arcsin(N*/N) | 0.333 | 0.161 | 0.080 | 0.040 |
| measured, experiment 26 | 0.326 | 0.142 | 0.060 | 0.014 |
| measured, zeta c = 20 (mine) | 0.276 | 0.107 | 0.026 | 0.006 |

So the 1/N law of experiment 26 and its size are explained up to N about 4 N*. Beyond that eps converges faster than the
estimate: the weights of the ring modes far above the edge fall faster than the arcsine law says (`t9_ringtail.txt`: like
1/X above X = 8 to 12 for c = 5, 8, 20, which gives 1/N^2; for c = 13 they do not fall up to X = 32, which fits its slow
convergence). delta follows eps: it has the same two regimes.

---------------------------------------------------------------------------------------------------

# Part T9. The constant rho = eps / delta_4

**Short answer: I could not derive rho or its growth. What follows is data, one explained correction, the reasons why
the sum rule alone does not give the number, and a small exact result.**

## T9.1 rho for an infinite matrix (CHECKED data, extrapolation is GUESS where marked)

rho_N = eps_N/delta_4 at the stored sizes (`t8_kappa_N.txt`):

| c | rho_N (N in brackets) | rho at N = infinity | how |
|---|---|---|---|
| 5 | 7.513 (120), 7.148 (240), 7.075 (480), 7.061 (960), 7.0571 (1920) | 7.056 | Aitken; differences fall like 1/N^2 |
| 8 | 8.799, 8.441, 7.957, 7.812, 7.7815 (same sizes) | 7.774 | Aitken |
| 13 | 14.02 (120), 11.34 (240), 10.23 (480), 9.857 (960), 9.493 (1920) | below 9.49, not reached | last two steps equal (-0.37, -0.36) |
| 20 | 11.96 (240), 10.38 (480), 9.617 (960), 9.432 (1920) | 9.374 | Aitken |
| 30 | 23.98 (204), 14.60 (280), 10.648 (560), 9.659 (960), 9.266 (1440) | about 9.0 (8.4 to 9.1) | power fits; GUESS |
| 40 | 27.24 (295), 15.60 (400), 11.64 (800) | about 9.9 | with the convergence profile of c = 20; GUESS |
| 50 | 29.64 (391), 15.36 (520), 10.80 (1040) | about 9.1 | the same; GUESS |

So for an infinite matrix rho rises from 7.1 (c = 5) to about 9.4 (c = 20) and then stays between about 9 and 10 up to
c = 50, with jumps of 5% to 10% from one cut-off to the next (experiment 26 sees jumps of 7% to 13%). A slow growth (a
small power like c^0.2, or a logarithm) cannot be excluded with c up to 50; a growth to 19 can.

## T9.2 The inflation at small matrices, and the published values (explained in part)

rho_N divided by its limit: about 2.7 to 3.3 at N = N*; 1.6 to 1.7 at N = 1.35 N*; 1.28 to 1.33 at 2 N*; 1.11 to 1.14 at
4 N*; 1.03 to 1.06 at 8 N*; 1.006 to 1.014 at 16 N*. Reason and size: T8.7 (inequality A9 plus the arcsine law).
Consequence: the value 18.6 reported by ACL at c = 250 with N = 4000 is at N = 1.45 N*. With an inflation of 1.5 to 1.8
it corresponds to rho of about 10 to 12.5 for an infinite matrix (GUESS). So the range "rho between 7 and 19" is mostly
an effect of the matrix size. For an infinite matrix the range is about 7 to 12.

## T9.3 What the sum rule gives and why it does not give the number

* Exact: eps = sum over the zeros of F(gamma)^2 (rule (S0)).
* With the arcsine law (T7.6) the SHARES are known: almost all of eps comes from above the edge, spread like
  (2/pi) dX/(X sqrt(X^2 - 1)). So eps is fixed by one number: the absolute size of the true ground state just above the
  edge. In the prolate guess this size is psi_4(1) (the floor of T7.3), and delta_4 is known in terms of psi_4(1)^2. But
  the true ground state is not the guess above the edge: it is smaller by the factor 1/ln(t/2 pi) in the square (T7.6),
  and I have no derivation of that factor or of its constant. This is exactly the missing step.
* Three heuristics that I tried and that FAILED, so that nobody repeats them:
  (i) the energy of the frozen prolate guess counted with Parseval: my count gave about 2.5 (ln c + 0.7), which is below
  the measured rho at c = 5, 8, 13 (impossible for a trial function). That count was wrong. The right value for the
  frozen guess is 3.317 ln(4c) (part T11.4), which lies above the true rho at every cut-off, as it must;
  (ii) a law of the type q/cosh q for the size above the edge: wrong shape of the shares;
  (iii) joining the zero-error identity (A5) with C_k = 1/cos p to the error formula (T7.5): the strong dependence on
  height cancels exactly, which is a good consistency check of T7, but what is left needs the norm of the model state
  and the mean of Z'(gamma)^2, and my rough evaluation did not reproduce rho.
* What a derivation would need: the equation of the true ground state above the edge (the same open point as in T8).
* **Update (part T11.4):** with the coordinator's wave size the structure becomes rho = (3/(2 sqrt 2 N2)) kappa_eff = 3.317 kappa_eff.
  The factor 3.317 is derived. kappa_eff is measured: 2.1, 2.3 at c = 5, 8 and 2.7 to 3.0 from c = 13 to 50, with no
  trend. It is not derived.

## T9.4 A small exact result: the norm factor 1 + <t^2>/(8 pi c)   (experiment 26, point 6)

**Statement.** If the ring coefficients are x_j proportional to Xi(t_j) G(t_j) with ln G(t) = t^2/(16 pi c) (1 + O(1/c)) for
fixed t, then

    sum_j Xi(t_j)^2 G(t_j)^2  =  L N2 ( 1 + <t^2>/(8 pi c) + a_2/c^2 + ... ),

    N2 = (1/2 pi) integral of Xi(t)^2 dt = 0.319751811962,   <t^2> = 10.20756475,   <t^2>/(8 pi) = 0.4061461,
    a_2 = <t^4>/(128 pi^2) + (13/8 + delta/4) <t^2>/(16 pi^2) = 0.342 (delta = 0) or 0.353 (delta = 0.65),   <t^4> = 299.6654963.

(<.> is the mean with weight Xi^2. N2 is 16 times the K2 of phase 2.)

**Derivation.** (1) For a function that lives on the window, the sum of F(t_j)^2 over all ring points equals L/(2 pi)
times the integral of F(t)^2 over all t, exactly (Parseval, once for the Fourier series and once for the Fourier
integral). Here F(t_j) is proportional to Xi(t_j) G(t_j) below the edge; the part above the edge is smaller by a factor
of the order of eps and is dropped. The expansion that follows is an asymptotic series in 1/c: the weight Xi^2 falls
like exp(-pi t/2), so all moments exist. (2) The leading term of c g(x) is
2 pi c x^2/2 = t^2/(16 pi c), so G^2 = exp(t^2/(8 pi c)) (1 + O(t^2/c^2)). Expand and integrate. The second-order
number a_2 uses also the x^2 term of f1_4, which is (13/16) x^2, and of the extra factor, (delta/8) x^2.

**Status.** For the prolate guess the input "ln G = t^2/(16 pi c) to leading order" is the leading term of the proved law
(Corollary 2); for true ground states it is CHECKED (T8). The numbers N2, <t^2>, <t^4> are computed to 10 digits
(`t9_norm.txt`). For a character the same holds with its own Xi function and d in place of c.

| c | 5 | 8 | 13 | 20 | 30 | 50 |
|---|---|---|---|---|---|---|
| 1 + <t^2>/(8 pi c) | 1.0812 | 1.0508 | 1.0312 | 1.0203 | 1.0135 | 1.0081 |
| with the 1/c^2 terms | 1.0960 | 1.0564 | 1.0333 | 1.0212 | 1.0139 | 1.0083 |

This is the factor "r + b/d" of experiment 26 with r = 1 and b = <t^2>/(8 pi). The 1/c^2 term explains why a straight-line
fit of b comes out a few percent above 0.406 (it adds 17% of the 1/c term at c = 5 and 4% at c = 20).

---------------------------------------------------------------------------------------------------

# Part T10. Check of the coordinator's derivation F29.7 ("one equation behind the whole law")

Asked by the coordinator on 25 December (FINDINGS.md, entry F29.7; script `experiments/exp29b_above_join.py`). I changed
nothing in those files. My scripts: `t10_phase.py/.txt` (exact prolate transforms) and `t10_levels.py/.txt` (stored levels).

## T10.1 Verdict in short

1. **Steps (a), (b), (c) are all correct**: the operator in y, its Weyl symbol including the small term (1/4)(1/s - 1),
   the roots, both first-order terms, the main term of the level formula and the amplitude. Two remarks only: a sign in
   (a) and the reason for the choice of root in (c). Details in T10.2.
2. **It is not a second route. It is the recurrence (A1) written in other variables** (T10.3). So (a) and (b) are PROVED
   for prolate functions by Theorem 1. (c) is formal, and now CHECKED on exact transforms to 0.2/gamma.
3. **The constant r0 can be derived, and it is 0, not 1/8** (T10.4). The turning point contributes exactly 1/4.
4. With r0 = 0 and nothing fitted the formula fits the stored levels to 0.05 to 0.19 ring spacings. The small rest is
   positive and is fitted by an **index excess delta of 0.6 to 0.8 (c = 13, 20)**, the same size as in T8 (T10.5).
5. **The second-order terms cannot produce the common factor of experiment 26.** They are of size 1/c (T10.6).
6. **Characters:** the same formula with d = c/q, n = 1 or 0, and again r0 = 0 (T10.7). Tested on the
   eleven stored runs of experiment 26: rest within 0.06 below the edge and +0.02 to +0.26 above it.

## T10.2 The checks, step by step

**The operator.** With f = u^(-1/2) phi(y), y = ln u, one has f_u = u^(-3/2) (phi' - phi/2) and d/du = e^(-y) d/dy. Then

    W f = u^(-1/2) [ -lambda^2 e^(-2y) (phi'' - 2 phi' + (3/4) phi) + phi'' - phi/4 + 4 pi^2 lambda^2 e^(2y) phi ],

and -lambda^2 d/dy ( e^(-2y) d phi/dy ) = -lambda^2 e^(-2y) (phi'' - 2 phi'). So
W = -lambda^2 d/dy e^(-2y) d/dy + d^2/dy^2 + 4 pi^2 lambda^2 e^(2y) - (3/4) lambda^2 e^(-2y) - 1/4. **Correct.**

**The Weyl symbol.** For an operator -d/dy a(y) d/dy the Weyl symbol is a(y) t^2 + a''(y)/4 (I derived this again from
p a p = Weyl(a p^2) + a''/4). With a = lambda^2 e^(-2y) the extra piece is lambda^2 e^(-2y), and 1 - 3/4 = 1/4. So
H = t^2 (1/s - 1) + 4 pi^2 c^2 s + (1/4)(1/s - 1), s = e^(2y)/c. **Correct, including the last term.**

**(a) chi = 0, x < 1.** The equation 4 pi^2 c^2 s^2 - t^2 s + t^2 = 0 has the roots s = 2x ( x +- sqrt(x^2 - 1) ), which is
2x e^(+-i(pi/2 - p)) for x < 1. Re y = (1/2) ln(c |s|) = (1/2) ln(t/2 pi): the zeta density. **Correct.**
*Remark on the sign.* With F ~ exp(-i integral of y dt) the size is exp(integral of Im y dt). A decaying F needs
Im y = -(pi/4 - p/2), that is the root s = 2x e^(-i(pi/2 - p)). Then ln|F| = -pi t/4 + (1/2) integral of p dt = -pi t/4 + c g(x),
because the integral of p dt is 4 pi c (x arcsin x + sqrt(1 - x^2) - 1) = 2 c g(x). So the result is right; only "Im y =
pi/4 - p/2" should read "minus". Which root: the decaying one, because m is the small solution (proved in Theorem 1).

**(b) first order in chi, x < 1.** dH/dy = 2s dH/ds = 2 t^2 (1 - 2/s) on the path, which is -32 pi^2 c^2 i x sqrt(1 - x^2) on
the decaying root (the size is as claimed). dy = chi/(dH/dy) = + i (2n+1)/(16 pi c x sqrt(1 - x^2)). Its integral over t is
((2n+1)/4) times the integral of dp/sin p = ((2n+1)/4) ln tan(p/2). The amplitude |dH/dy|^(-1/2) gives -(1/2) ln(sin p cos p).
Together, by the identity used in A8,

    -(1/2) ln(sin p cos p) + ((2n+1)/4) ln tan(p/2) = ((2n-1)/4) ln sin p + f1_n(x) - ((2n+1)/4) ln 2.

So the power is t^(n/2 - 1/4) and the rest is exactly f1_n. **Correct.** These two terms are, word for word, the terms
-(1/2) ln(sin p cos p) + (kappa_n/4) ln tan(p/2) of formula (T1) of Theorem 1.

**(c) x = cosh w > 1.** The roots are s = 1 + e^(-2w) and s = 1 + e^(2w): both real and both larger than 1. So both lie
outside the window (the window is s <= 1). There is no real stationary point inside the window; the transform is an
end-point contribution, and the root that belongs to it is the one that tends to the end point s = 1 for large t:
**s = 1 + e^(-2w). The choice is correct.** Two independent confirmations: in the recurrence, m follows the small root
because m(w) tends to psi(1)/w (T7.1); and the exact phase (T10.4, cross-check 3).
* Density of zeros Re y/pi = (1/2 pi) ln( c (1 + e^(-2w)) ). **Correct** (it is item 2 of T7.4).
* dH/dy = 2 t^2 (1 - 2/s) = -2 t^2 tanh w = -16 pi^2 c^2 sinh 2w, so dy = -(2n+1)/(8 pi c sinh 2w). **Correct.**
  Its effect on the count: (1/pi) integral of dy dt = -((2n+1)/(4 pi)) integral of dw/cosh w = -((2n+1)/(4 pi)) (pi/2 - arcsin(1/x)).
  In m this is -((2n+1)/(4 pi)) arcsin(1/x) plus a constant. **Correct.**
* Main term: dm/dt = -(1/2 pi) ln(1 + e^(-2w)), and the integral of ln(1 + e^(-2v)) sinh v dv from w to infinity is
  e^(-w) - cosh w ln(1 + e^(-2w)) (integration by parts). Value 1 - ln 2 at w = 0. **Correct.**
* Amplitude (sinh 2w)^(-1/2): this is the floor of T7.3, since (1/t)(1 - 1/x^2)^(-1/4) = sqrt 2/(4 pi c sqrt(sinh 2w)). **Correct.**

## T10.3 Why it is the same route as Theorem 1

In the t-picture y acts as i d/dt, so e^(2y) moves t by 2i, that is w = 1/2 + it goes to w + 2. The equation "H = chi"
is then a relation between F at w - 2, w and w + 2: this is the recurrence (A1). To leading order the ratio m(w+2)/m(w)
is s, and H = chi (without its terms of order 1) reads gamma^2 s^2 - (t^2 + chi) s + t^2 = 0, which is (T7.1). And
"F ~ exp(-i integral of y dt) with y = (1/2) ln(c s)" is the same as "d ln m/dw = (1/2) ln s".

Consequences. (a) and (b) are proved for a single prolate function, for tau in a closed interval inside (0, 2), with
error O(ln(gamma)/gamma): this is Theorem 1. (c) is not proved (Part C, item 2); it is checked.
What the coordinator's form adds: a clear classical picture (complex momentum below the edge, real momentum above),
the zero density as the real part of y, and an orderly way to the higher terms (T10.6).

## T10.4 The constant r0 can be derived: r0 = 0

Take formula (T7.4) for the smooth count of zeros of F. Zero number k sits where the smooth count is k - 1/2 (the middle
of its step). So its offset from the ring is

    m(t)  =  t L/(2 pi) - theta_RS(t)/pi - 3/2 + Phi(Z(t))/pi          (uniform level formula; no free number).            (T10.4)

Far above the edge put in: Phi = zeta_A + pi/4;  zeta_A/pi = 2c (q cosh q - sinh q) + (kappa/(4 pi)) (pi/2 - arcsin(1/x)) to
first order in kappa (the shift of the turning point adds nothing at this order; checked);  theta_RS/pi =
(t/2 pi)(ln(t/2 pi) - 1) - 1/8. With ln(2 cosh q) - q = ln(1 + e^(-2q)) and cosh q - sinh q = e^(-q) the sum is

    m(x)  =  2c [ e^(-q) - cosh q ln(1 + e^(-2q)) ]  -  (kappa/(4 pi)) arcsin(1/x)  +  [ 1/8 - 3/2 + 1/4 + kappa/8 ].

This is the formula of F29.7 with **r0 = (kappa - 9)/8, so r0 = 0 for kappa = 2n + 1 = 9.** The four pieces of the bracket:
* 1/8: the constant -pi/8 of theta_RS (it comes from the Gamma factor);
* -3/2: the count of zeta zeros is theta_RS/pi + 1, and a zero sits at the middle of its step;
* **1/4: the turning point.** Below it there are two complex branches; above it one real branch survives. The wave that
  does this is Bi(Z) - i Ai(Z), and its phase far above is zeta_A + pi/4. This pi/4 is the answer to the coordinator's
  question about the Airy matching;
* 9/8: the first-order term at x = 1, (2n+1)/8.

Cross-checks.
1. Far above the edge the transform tends to psi(1)/w, a plain jump at the window edge, whose zeros are at whole ring
   positions. So m must tend to a whole number: r0 = 0 fits, 1/8 does not. (For the finite matrix the zeros of F above
   the top of the ring are exactly the ring positions.)
2. Below the edge (Phi = 0) formula (T10.4) reads m = t L/(2 pi) - theta_RS/pi - 3/2. Continued to the edge this is
   2c(1 - ln 2) - 11/8: exactly the value "m_J = 2c(1 - ln 2) - 11/8" measured in F29.2 (6.60 and 29.46). The formula
   from above, continued down to x = 1, gives 2c(1 - ln 2) - 9/8. The difference of the two is the 1/4 of the turning point.
3. **CHECKED on exact prolate transforms** (`t10_phase.txt`): arg m_n(1/2 + it) = theta_RS(t) - (t/2) ln c + n pi/4 - Phi(Z)
   holds to 0.2/gamma for n = 0, 1, 2, 4, 5 and tau from 0.6 to 10, at c = 13 and c = 50 (T7.2). So for the prolate
   model every constant above is confirmed by numbers.
4. The algebra itself, checked by numbers: formula (T10.4) far above the edge minus the formula of F29.7 with r0 = 0 is
   +0.021, +0.017, +0.016 at x = 1.2, 2, 5 for c = 13; +0.005, +0.004, +0.004 for c = 50; +0.001 for c = 250. This small
   rest is the second-order term in kappa (about 0.2/c). There is no constant left over.

## T10.5 Test on the stored levels (CHECKED)

Formula (T10.4) with kappa = 9, nothing fitted, against the stored zeros of F (the same lists as in F29.7; only levels
below 0.9 of the ring top). Mean of (measured m - formula) in a small window around x, in ring spacings:

| x | c = 8 | c = 13 | c = 20 | c = 30 | c = 40 | c = 50 |
|---|---|---|---|---|---|---|
| 0.6 | - | +0.04 | -0.00 | -0.01 | -0.01 | +0.00 |
| 0.8 | -0.04 | -0.07 | +0.01 | -0.01 | +0.01 | +0.00 |
| 0.9 | -0.01 | -0.03 | +0.00 | -0.00 | +0.00 | +0.00 |
| 0.95 | +0.11 | +0.04 | +0.04 | -0.01 | +0.01 | -0.02 |
| 1.0 | -0.04 | -0.02 | -0.01 | +0.08 | +0.01 | +0.10 |
| 1.05 | -0.11 | +0.02 | -0.03 | +0.08 | +0.10 | +0.17 |
| 1.1 | +0.11 | +0.09 | +0.02 | +0.06 | +0.18 | +0.16 |
| 1.2 | +0.08 | +0.01 | +0.13 | +0.12 | +0.08 | +0.05 |
| 1.5 | +0.19 | +0.15 | +0.08 | - | - | - |
| 2 | +0.05 | +0.09 | +0.09 | - | - | - |
| 3 | +0.07 | +0.11 | +0.17 | - | - | - |
| 4 | +0.05 | +0.08 | - | - | - | - |
| 6 | +0.06 | +0.19 | - | - | - | - |

(c = 5: +0.05, -0.03, +0.01, +0.06 at x = 2, 3, 4, 6.) Single levels scatter around the formula by 0.15 to 0.25 below the
edge (this is the natural irregularity of the zeta zeros) and by 0.08 to 0.26 above it (the ripple of F29.3).

Reading. Below the edge the formula is right within the noise. Through the edge there is no jump. Above the edge the
formula with r0 = 0 and no fitted number is right to within 0.05 to 0.19 ring spacings, while its main term alone is 3
to 31 spacings. **The rest is positive almost everywhere.**

Fit of the rest by one number, an index excess delta (kappa = 9 + 2 delta in the uniform formula; in the form of F29.7
this is the slope (9 + 2 delta)/(4 pi) together with r0 = delta/4):

| c | N | delta, uniform formula (x > 1.03) | delta, form of F29.7 (x > 1.15) | delta from the size below the edge, same N (T8.3) |
|---|---|---|---|---|
| 5 | 480 | 0.23 +- 0.02 | 0.45 | 0.67 |
| 8 | 480 | 0.38 +- 0.03 | 0.53 | 0.84 |
| 13 | 480 | 0.58 +- 0.05 | 0.67 | 0.51 |
| 20 | 480 | 0.73 +- 0.08 | 0.82 | 0.85 |
| 30 | 280 | 1.3 +- 0.7 | 1.65 | 1.26 |
| 40 | 400 | 1.6 +- 0.6 | 1.20 | 1.25 |
| 50 | 520 | 1.7 +- 0.6 | 0.50 | 1.39 |

(The error bars are rough: neighbouring levels are not independent. For c = 30 to 50 the lists end at x = 1.2 to 1.3,
inside the turning zone. For c = 5 and 8 the two fits differ because kappa/gamma is not small there, 0.29 and 0.18.)

What this says:
* The two numbers fitted in F29.7, the slope 0.75 to 0.92 (instead of 0.716) and r0 = 0.11 to 0.20, are **one** effect:
  with delta = 0.45 to 0.8 the slope is 0.79 to 0.84 and r0 = delta/4 = 0.11 to 0.20. So "r0 = 1/8" is not a constant of
  the problem; it is a quarter of the index excess.
* For c = 13 and larger the index excess read from the positions of the zeros above the edge agrees, within its error,
  with the index excess read from the size of the coefficients below the edge (T8). For c = 5 and 8 it comes out lower.
* So the levels above the edge carry the same unexplained number as the valley below it. GUESS-level reading; the
  agreement is rough.

## T10.6 Can the second-order terms produce the common factor of experiment 26? No

**Order counting.** With t of the order of c, the main terms of H are of order c^2; chi_n = (2n+1) 2 pi c is of order c;
the term (1/4)(1/s - 1) and the constant part -(n^2 + n + 3/2)/2 of chi_n are of order 1. A change dH of the symbol
changes y by -dH/(dH/dy), and dH/dy is of order c^2; the integral over t brings a factor c. So:
* chi_n to first order: a term of order 1 in ln F. This is f1_n, done.
* chi_n to second order, the two terms of order 1, and the next term of the amplitude: all of order **1/c** in ln F at
  fixed x. Together they are the term f2(x)/c of the prolate law.

**Numbers.** The certified table A'(a) gives c f2 = 0.004, 0.042, 0.14, 0.40, 0.72 at x = 0.1, 0.3, 0.5, 0.7, 0.8, stable
from c = 13 to 50, so f2/c falls like 1/c. The common factor does not fall: delta = 0.66 (c = 5), 0.64 (c = 20).

**Decisive point.** The common factor D of T8 is measured against the EXACT prolate guess, which contains the prolate
calculation to all orders. So it cannot be any term of that calculation. It is a difference between the true ground
state and the prolate function.

**What would produce it in this picture.** A change of the symbol itself by a term of the order of chi_n (order c).
To first order such a term dH changes ln|F| by the integral of Im( -dH/(dH/dy) ) dt. Two remarks that narrow it down:
* A plain constant, "chi_n larger by 2 delta gamma", is NOT what the data show below the edge: it would give
  (delta/2) ln tan(p/2), which contains (delta/2) ln sin(p/2), a power t^(delta/2) at small t. The measured factor
  goes to 0 like t^2 at small t.
* The measured factor -delta ln cos(p/2) is what one gets from an effective shift of kappa that depends on the height:
  kappa -> kappa + 2 delta (1 - cos p) (from d/dt of -delta ln cos(p/2) compared with d/dt of (kappa/4) ln tan(p/2)).
  This shift is 0 at small x and reaches 2 delta at the edge. Above the edge the levels (T10.5) want a shift of about
  2 delta. So one continuous effective term, 2 delta (1 - sqrt(1 - x^2)) below the edge and about 2 delta above it,
  describes both sets of data. This is a description, not an explanation (GUESS).

**Not done:** the closed form of f2(x) from the second-order calculation. It is a finite calculation, as the coordinator
says, and it has a ready test: the certified numbers c f2 above.

## T10.7 Dirichlet characters

For a real primitive character of conductor q the same equation applies with d = c/q in H (gamma = 2 pi d). The turning
point is at 4 pi d - kappa/2 with kappa = 2n + 1 = 3 (odd characters, n = 1) or 1 (even characters, n = 0). What changes
and what does not:
* The ring is the same: L = ln c, not ln d. Below the edge the carrier turns at the rate L/2 + (1/2) ln(t/(2 pi d)) =
  (1/2) ln(q t/2 pi), which is what L(s, chi) needs. This is the reason for d = c/q.
* Level formula above the edge: m(x) = 2d [ e^(-w) - cosh w ln(1 + e^(-2w)) ] - ((2n+1)/(4 pi)) arcsin(1/x) + r0,
  x = t/(4 pi d) = cosh w. At the edge the main term is 2d(1 - ln 2).
* The constant: theta of the character is theta_RS(t) + (t/2) ln q + a pi/4 for large t (a = 0 even, a = 1 odd), and the
  smooth count of its positive zeros is theta/pi (no "+1"; this assumes L(1/2, chi) > 0). The same sum as in T10.4 gives
  r0 = 1/8 - a/4 - 1/2 + 1/4 + (2n+1)/8 = (n - a)/4 = **0** for n = a, with the zeros numbered from 1.
* Uniform formula: m(t) = t L/(2 pi) - theta_chi(t)/pi - 1/2 + Phi(Z(t))/pi, with Z computed with gamma = 2 pi d and kappa = 2n+1.
* For a complex character, or a root number different from 1, the constant changes by the phase of the root number, and
  the zeros at positive and negative heights get different constants.
**Tested** (`t10_chars.py/.txt`; stored runs of experiment 26, read only; the zeros of F above 1.15 x 4 pi d were found
from the stored vectors with 150 digits; in the overlap they agree with the stored lists). Eleven runs: the characters
mod 3, 4, 7 (odd, kappa = 3) and mod 5, 8 (even, kappa = 1) at d = 13 and d = 20, ring top at x = 2 (one run at x = 3).
Uniform formula, nothing fitted, mean of (measured m - formula) in windows:

| run | x = 0.6 | 0.8 | 0.9 | 1.0 | 1.1 | 1.2 | 1.4 | 1.6 | fitted excess delta |
|---|---|---|---|---|---|---|---|---|---|
| mod 3, d = 13 | -0.05 | +0.01 | +0.01 | -0.03 | +0.09 | +0.12 | +0.14 | +0.18 | 0.95 |
| mod 4, d = 13 | -0.04 | -0.02 | -0.01 | +0.03 | +0.07 | +0.07 | +0.10 | +0.21 | 1.05 |
| mod 4, d = 13, larger matrix | -0.04 | -0.02 | -0.01 | +0.03 | +0.03 | +0.05 | +0.08 | +0.14 | 0.73 |
| mod 7, d = 13 | +0.03 | +0.00 | +0.00 | +0.09 | +0.02 | +0.02 | +0.13 | +0.20 | 1.23 |
| mod 5, d = 13 | -0.06 | +0.02 | +0.02 | -0.01 | +0.16 | +0.10 | +0.15 | +0.15 | 1.33 |
| mod 8, d = 13 | -0.02 | +0.01 | +0.01 | +0.01 | +0.03 | +0.10 | +0.16 | +0.14 | 1.05 |
| mod 3, d = 20 | +0.01 | -0.03 | -0.00 | +0.25 | +0.21 | +0.12 | +0.18 | +0.17 | 1.50 |
| mod 4, d = 20 | +0.02 | -0.01 | -0.00 | +0.02 | +0.02 | +0.06 | +0.11 | +0.19 | 1.08 |
| mod 7, d = 20 | -0.01 | +0.02 | +0.00 | +0.07 | +0.16 | +0.22 | +0.13 | +0.21 | 1.33 |
| mod 5, d = 20 | +0.03 | -0.03 | +0.01 | +0.01 | -0.00 | +0.10 | +0.15 | +0.26 | 1.38 |
| mod 8, d = 20 | -0.01 | -0.01 | +0.00 | +0.03 | +0.09 | +0.09 | +0.08 | +0.22 | 1.20 |

So the formula carries over: d in place of c, kappa = 3 or 1, and r0 = 0 (the main term at the edge is 8.0 and 12.3
ring spacings; the rest is at most 0.26). Below the edge the rest is zero within the noise. Above the edge it is
positive in all eleven runs, as for zeta, and it is smaller in the run with the larger matrix (0.73 against 1.05). Read
as an index excess it is 0.7 to 1.5 at these matrix sizes (N/N* = 2), the same order as the 0.5 to 1.1 of experiment 26
and again the same in odd and even families. (The coordinator made a similar test with its own formula, F29.8.)

---------------------------------------------------------------------------------------------------

# Part T11. Check of the coordinator's closed forms F28.8 and F29.9 (arcsec law, C_k, size of the wave, rho)

Asked by the coordinator on 25 December (FINDINGS.md, entries F28.8 and F29.9). Scripts of mine: `t9_wave_const.py/.txt`,
and the tests already described in T7 and T10. **First a remark on credit:** the arcsec law and the formula
T_k = 1/sqrt(1 - x_k^2) - 1 were found by the coordinator (F28.8) and by me (T7.6, T7.7) on the same night, each without
knowing the other's text. arcsec(X) is arccos(1/X); the two laws are the same law. The tests are independent: the
coordinator's on 1,031 stored zeros, mine on four ground states at large matrix size.

## T11.1 Point (2) as mathematics: correct

**Statement (calculus, PROVED).** For 0 <= x < 1,

    x^2 (2/pi) integral from 0 to infinity of dw / ( cosh w (cosh^2 w - x^2) )   =   1/sqrt(1 - x^2) - 1.

Proof: put cosh w = 1/cos(phi), so dw/cosh w = d phi and the integral becomes
(2/pi) integral from 0 to pi/2 of x^2 cos^2(phi)/(1 - x^2 cos^2 phi) d phi = (2/pi) integral of ( 1/(1 - x^2 cos^2 phi) - 1 ) d phi,
and the integral of 1/(1 - x^2 cos^2 phi) over (0, pi/2) is pi/(2 sqrt(1 - x^2)) (substitute tan phi). QED.
Checked by numbers at x = 0.1, 0.3, 0.5, 0.7, 0.9, 0.99: difference below 10^-15.

So: **IF** the share of eps is spread like (2/pi) dw/cosh w over the zeros above the edge, **THEN** T_k = 1/sqrt(1 - x_k^2) - 1
exactly, and C_k = I_k + 1/sqrt(1 - x_k^2) - 1, which tends to 1/cos p_k. The "if" is point (1); the "then" is exact.

**The formula for the zero error.** With the law of experiment 24, 1/G^2 = e^(-2 c g) cos(p/2)^(2n+1) cos p, and C_k as above,

    z_k - gamma_k  =  N2 eps cos(p_k/2)^(2n+1) e^(-2 c g(x_k)) ( 1 + (I_k - 1) cos p_k ) / ( gamma_k Xi'(gamma_k)^2 ).

I checked the algebra: (I_k - 1 + 1/cos p) cos p = 1 + (I_k - 1) cos p. Yes, the 1/cos p of C_k cancels the cos p of 1/G^2.
This is the rule "(P1)" of my `t7_lastzero.py` (with n = 4 and I_k - 1 = 10.2/gamma_k^2). Two remarks:
(a) the norm factor of T9.4 should be included: N2 becomes N2 (1 + <t^2>/(8 pi c) + ...);
(b) for the true ground state the power 2n + 1 = 9 becomes 9 + 2 delta (the extra factor of T8). At x = 0.9 this changes
the error by the factor cos(p/2)^(2 delta), about 0.80 for delta = 0.65. Near the edge the rule is 1 to 5 zeros too low
(T7.5), which is this effect together with the miss of the arcsec law just below the edge.

## T11.2 What exactly makes the arcsec law (1) true

The law needs four things. Three are harmless, one is the real assumption.
* (A) Above the edge F is one wave, B (sinh 2w)^(-1/2) cos(phase), times a slowly changing factor sqrt(W(t)).
  For the frozen prolate guess W = 1, and the wave with its constant is derived and checked (T11.3).
* (B) The zeta zeros sample the phase of the wave evenly, so the mean of cos^2 over the zeros is 1/2.
  Supported by a measurement of mine: above the edge the zeros of F are not correlated with the zeta zeros (T7.4).
* (C) **W(t) times the density of zeros is constant: the square of the wave falls like 1/Omega(t)**, where
  Omega(t) = ln(t/2 pi) (to leading order) is 2 pi times the density of the zeta zeros. This is the real assumption.
* (D) The side waves and the part below the edge take a fixed small share.

**Is (C) a consequence of the explicit formula for a function whose transform is an edge wave? No.** For a FROZEN edge
wave (W = 1) the explicit formula gives, for the zeros in a window of heights,

    sum of F(gamma)^2  =  (1/2 pi) integral of F(t)^2 Omega(t) dt  -  (prime terms)  +  (pole terms),

and the prime terms do not remove the logarithm. Reason: the term of the prime power n pairs F^2 with exp(-i t ln n). The
non-oscillating part of F^2 is smooth in t above the edge, so it has no such component. The oscillating part of F^2 has
the frequency L = ln c (plus a little), so only n within about one unit of c could matter. What the prime terms give is
the ripple with prime-power frequencies (F29.3), of relative size c^(-1/2), not a cancellation of ln t. So for a frozen
wave the share of eps DOES contain the growing density, the mean of Omega over the arcsec measure is ln(2c) + ln 2 = ln(4c)
(the mean of ln cosh w with weight (2/pi) dw/cosh w is exactly ln 2; checked), and the shares differ from the arcsec law
(at c = 20: 0.78 below 4 times 4 pi c, against 0.839 for the law and 0.847 measured; the coordinator finds 13% to 18%).

**So (C) is a property of the minimiser, not of every edge wave.** Two heuristic reasons, which agree (GUESS):
1. *Flux* (the coordinator's remark in F28.8): the Weil form weighs F^2 with Omega(t). If the symbol of the true equation
   above the edge is Omega(t) times the prolate symbol, the conserved quantity of the wave is Omega(t) |F|^2 dH/dy, and
   |F|^2 is proportional to 1/(Omega(t) sinh 2w).
2. *The edge of the window as a half-line problem* (mine). Far above the edge (t much larger than 4 pi c) the wave is
   made at distances much smaller than 1/c from the window edge. There the eigen-equation is a convolution equation on
   a half line whose multiplier is Omega(t) (the prime terms shift by ln n >= ln 2 and give a smooth forcing). The
   Wiener-Hopf method writes Omega = Omega_+ Omega_- with |Omega_+|^2 = Omega on the real line, and the solution of finite
   energy has the transform (constant)/(t Omega_+(t)). So |F|^2 is proportional to 1/(t^2 Omega(t)): the factor 1/Omega,
   exactly as (C) needs. In words: the true ground state does not have a plain jump at the window edge; it goes to
   zero like 1/sqrt(ln(1/distance)).
   This picture makes one more prediction, with no free number: Omega_+(t) is about (ln(t/2 pi) - i pi/2)^(1/2), so the
   wave gets the extra phase (1/2) arctan( pi/(2 ln(t/2 pi)) ) and the zeros of F move up, in ring spacings, by

       (1/(2 pi)) arctan( pi / (2 ln(t/2 pi)) )   =   0.05 to 0.08   for our cut-offs and heights.

   The level formula of T10.5 with r0 = 0 leaves a positive rest of just this kind. Rest minus prediction at x = 2, 3,
   4, 6: c = 5: -0.03, -0.10, -0.06, +0.01; c = 8: -0.02, +0.01, -0.01, +0.00; c = 13: +0.03, +0.06, +0.03, +0.14;
   c = 20: +0.03, +0.12 (x = 2, 3). So the sign is right and the size is right on average (very good at c = 8, too
   large at c = 5, too small at c = 13 and 20). It is a second possible reading of that rest, next to the "index excess"
   of T10.5; the present data cannot decide between them, and neither is derived for the region near the edge.

**Measured support for (C).** The coordinator's wave sizes (F29.9): about 1 near the join and about one half far out;
ln(2c)/ln(t/2 pi) falls from 0.87 to 0.61 between x = 1.7 and 10.5 at c = 20, and from 0.81 to 0.49 at c = 5. And the
shares of T7.6, which fit the law without the logarithm to 0.005 and exclude the law with it.

## T11.3 The size of the wave: the constant B^2 is right (derived a second way; CHECKED on the exact model)

**Claim of F29.9:** above the edge the frozen prolate guess is the wave F = B (sinh 2w)^(-1/2) cos(phase) with
B^2 = 2^14 pi^4 c^(7/2) e^(-4 pi c) F(0)^2/Xi(0)^2.

**My derivation, independent of the WKB matching** (formal; it uses T7 and the constants of A8). The guess is the
zero-integral combination psi_c = M_4 psi_0 - M_0 psi_4 of the functions normalised to 1 at the edge, M_n = their
integrals over (0, 1). Its transform is K lambda^(it) zeta(1/2 + it) m_c(1/2 + it) with K = F(0) Mh(1/2)/(Xi(0) m_c(1/2)),
Mh(w) = (w(w-1)/2) pi^(-w/2) Gamma(w/2). Above the edge only the first term of zeta survives and the wave is 2 K |m_c|.
* Floor (T7.3): |m_n(1/2 + it)| = (1/t)(1 - 1/x^2)^(-1/4) = sqrt 2 / (2 gamma sqrt(sinh 2w)) for both n.
* Centre-to-edge constants (A8, with K_n -> 0) and the moments of the Hermite functions give
  M_0 = e^gamma/(2 sqrt 2 gamma),  M_4 = 3 e^gamma/(128 sqrt 2 gamma^3),  so M_4/M_0 = 3/(64 gamma^2): above the edge the psi_4
  part dominates and |m_c| = M_0 x floor. (Checked: M_4/M_0 exact is 5.45e-5, 7.39e-6, 4.81e-7 at c = 5, 13, 50,
  against 4.75e-5, 7.03e-6, 4.75e-7.)
* At the centre: m_c(1/2) = M_4 m_0(1/2) - M_0 m_4(1/2) = 2^(-37/4) Gamma(1/4) e^(2 gamma) gamma^(-15/4)/sqrt(pi). The two terms are in
  the ratio 3 to 2, so their difference is one third of the first: this is where finite-c corrections get amplified.
* |Mh(1/2)| = Gamma(1/4)/(8 pi^(1/4)).
Multiplying: wave size = (F(0)/Xi(0)) 2^(21/4) pi^(1/4) gamma^(7/4) e^(-gamma) (sinh 2w)^(-1/2), and its square with gamma = 2 pi c is
2^14 pi^4 c^(7/2) e^(-4 pi c) F(0)^2/Xi(0)^2 / sinh 2w. **This is exactly the coordinator's B^2.**

**CHECKED on the exact prolate model** (`t9_wave_const.txt`): 4 |Mh(1/2)|^2 |m_c(1/2 + it)|^2 sinh 2w/|m_c(1/2)|^2 divided by
2^14 pi^4 c^(7/2) e^(-4 pi c):

| c | x = 1.2 | 2 | 5 | 12 | delta_4 exact / delta_4 asymptotic |
|---|---|---|---|---|---|
| 5 | 0.669 | 0.755 | 0.770 | 0.772 | 0.762 |
| 8 | 0.778 | 0.842 | 0.853 | 0.854 | - |
| 13 | 0.857 | 0.901 | 0.908 | 0.909 | 0.905 |
| 20 | 0.904 | 0.935 | 0.940 | 0.941 | 0.938 |
| 50 | 0.961 | 0.974 | 0.976 | 0.976 | 0.975 |
| 100 | 0.980 | 0.987 | 0.988 | 0.988 | - |

So B^2 is the right leading constant (the ratio tends to 1 like 1 - 1.2/c), and it is a little smaller near the join.
**A useful coincidence:** the exact delta_4 differs from its asymptotic formula (2^14 sqrt 2 pi^5/3) c^(9/2) e^(-4 pi c) by almost
the same factor (last column). So in rho = eps/delta_4 the finite-c corrections of the frozen wave cancel to about 1%,
IF the exact delta_4 is used (as in my T9.1; the coordinator's F29.9 uses the asymptotic delta_4, which is why its
values of rho, 5.38, 6.59, 8.5, 8.75, are lower than mine, 7.06, 7.77, below 9.49, 9.37).

## T11.4 What this gives for rho, and what it does not

With the sum rule, (A), (B) and the wave of T11.3 (both signs of gamma, mean of cos^2 = 1/2):

    eps = c B^2 x integral from 0 to infinity of Omega W dw/cosh w = (pi/2) c B^2 kappa_eff,     kappa_eff = mean of Omega(t) W(t) with weight (2/pi) dw/cosh w,

    rho  =  eps/delta_4  =  ( 3/(2 sqrt 2 N2) ) kappa_eff  =  3.317 kappa_eff          (N2 = 0.31975, F(0)^2/Xi(0)^2 = 1/N2).

The factor 3.317 is derived (frozen wave, checked on the exact model). Everything unknown is in kappa_eff:

| c | 5 | 8 | 13 | 20 | 30 | 40 | 50 |
|---|---|---|---|---|---|---|---|
| frozen guess: kappa = ln(4c), rho = 3.317 ln(4c) (without side waves) | 9.9 | 11.5 | 13.1 | 14.5 | 15.9 | 16.8 | 17.6 |
| true rho at N = infinity (T9.1) | 7.06 | 7.77 | below 9.49 | 9.37 | about 9.0 | about 9.9 | about 9.1 |
| kappa_eff = rho/3.317 | 2.13 | 2.34 | below 2.86 | 2.83 | 2.7 | 3.0 | 2.7 |
| true / frozen | 0.71 | 0.68 | below 0.72 | 0.64 | 0.57 | 0.59 | 0.52 |

Reading:
* The frozen guess is a trial function, so its value must lie above the true one. It does, at every cut-off. (My
  earlier count "2.5 (ln c + 0.7)" in T9.3 was too small and is withdrawn.) The frozen value grows like ln c.
* The true value does not follow it. From c = 13 on kappa_eff is between 2.7 and 3.0 with no trend. So in our range
  rho does not grow like ln(2c); the "factor 0.6 to 0.8" of F29.9 is mostly this: it falls with c because the
  logarithm it multiplies is not there. This fits (C): if W = kappa_W/Omega(t), then kappa_eff = kappa_W.
* **What is not derived: the number kappa_W (about 2.8), and whether it is constant.** It is the constant that joins
  the half-line solution far above the edge to the prolate solution at the edge. This needs the true equation in the
  zone t of the order of 4 pi c, which is the same open point as the extra factor of T8.
* Pure numerology, no reason known: kappa_eff = 2 sqrt 2 = 2.83 would mean rho = 3/N2 = 9.38. Measured for an infinite
  matrix: 9.37 (c = 20), about 9.0, 9.9, 9.1 (c = 30, 40, 50); but 7.06 and 7.77 at c = 5 and 8.

## T11.5 The constant r0 of the level formula

F29.9 says r0 comes out as "1/4 + (shift of the turning point)". By T10.4 the complete sum is 1/8 - 3/2 + 1/4 + (2n+1)/8,
which is 0 for n = 4: the Airy matching gives the 1/4, the Gamma factor gives 1/8, the counting of the zeta zeros gives
-3/2, and the first-order term at the edge gives 9/8. The shift of the turning point (t_tp = 4 pi c - kappa/2) adds
nothing at first order. This is confirmed on exact prolate transforms (T10.4, cross-checks 3 and 4). The measured 0.1 to
0.2 is not r0 of the prolate model; it is the rest discussed in T10.5 and T11.2.

## T11.6 What remains heuristic, said plainly

1. The step from the frozen wave to the true ground state above the edge: the factor W(t). That it is 1/Omega(t) up to
   a constant (assumption (C)) is supported by the shares of eps and by the wave sizes, and has two heuristic reasons,
   but no derivation. Without it the arcsec law, the closed form of C_k and the formula for the zero error are not
   derived either; they are tested laws.
2. The constant kappa_W, hence rho. Only the factor 3/(2 sqrt 2 N2) is derived.
3. The share of eps just below the edge and the side waves (5% to 40% of the main wave, F29.9), which the law ignores.
4. That the zeros sample the wave evenly ((B)): measured, not proved.
5. The wave itself, for the prolate model, is formal: uniform formula (UA') checked to 0.3/gamma, not proved (Part C, 2).
What is solid: the integral of T11.1; the algebra of the zero-error formula; the constant B^2 of the frozen wave; the
identity C_k = I_k + T_k (A5), which makes "arcsec law implies C_k" exact.

---------------------------------------------------------------------------------------------------

# Relation to the literature found on 24 December (`lit_update_dec24.md`)

I read the sections S1, S3, S7, S8 and section 3 of the literature helper's update. I did not read the papers
themselves, so everything about their content below is "according to the literature helper".

**1. J. Oviedo Briones, "A lower bound for the smallest eigenvalue of the Weil form on [1/lambda, lambda]"**
(Zenodo 10.5281/zenodo.25493904; V1.0 of 17/18 December, V3.0 of 21 December 2026; made with AI help; the text says it
has "not yet been reviewed by a human expert"). He studies a product over selected zeros (a comparison function, not
the ground state) and proves for it a "profile" P with P'(x) = -theta/2, cos theta = x/R, R = 4 pi lambda^2; in our
letters P(t) = c g(x) - pi t/4. His main result, under RH and a separation hypothesis on the zeros, is
-ln eps = 2c' + O(c'^(1/2 + o(1))) with his c' = 2 pi lambda^2 (our gamma). Above R, "spare zeros appear at the deficit
rate D'(t) = arccosh(t/R)/(2 pi)". His tool is the sum rule (our (S0)).

How it relates to this report:
* **Class A (my proved statements).** Theorem 1 gives, for the prolate Mellin transform, d ln|m|/dt = -theta/2 with
  cos theta = x (the root tau e^(i theta) of (T7.1)), so ln|m| = c g(x) - pi t/4 + lower terms. This is the same curve P.
  The two statements are about different objects (his product over zeros; the prolate function) and neither implies
  the other. They agree on the leading curve. Mine has in addition the next term f1_n and an error bound; his paper
  has no f1.
* **His deficit rate above the edge and my T7.** They are the same formula: my (T7.4) says that above the edge the
  object falls behind the zeta zeros at the rate q/(2 pi), q = arccosh(t/(4 pi c)), which is the continuation of the angle
  from arccos(x) below the edge to arccosh(x) above it. In my work this is formal for the prolate model, and CHECKED on
  true ground states: within one zero in whole numbers (T7.4, counts up to 853) and to 0.05 to 0.19 ring spacings with
  the exact positions (T10.5). So his statement about his product and our measurement on the true ground state agree.
  **Credit: the rate is his** (17 to 21 December; ours was found on 24-25 December, before I knew his text). What this
  report adds to it: the test on true ground states, the next terms (the index term, the constant 0, the Airy zone), and
  one formula valid through the edge.
* **His result on eps.** eps = exp(-2 gamma) times something smaller than any exponential: consistent with eps = rho delta_4
  and delta_4 proportional to gamma^(9/2) e^(-2 gamma). It does not give rho (T9).
* **Class B.** I use none of his theorems (not checked by me, not reviewed by an expert). They are cited only.

**2. rStation paper 80 (v3), equation (3.2').** The split of the constant into a part from the modes and a sum over the
other zeros, "eps_k = (S_k + |lambda I_k|)/F'(gamma_k)^2", is theirs, and so is the remark that S_k is negligible only low
down and as large as the other part near the edge. A5 is a re-derivation with full hypotheses. Their remark agrees with
the closed form T = 1/sqrt(1 - x^2) - 1 of T7.7: T is 0.03 at a quarter of the edge and grows without bound at the edge.
The closed form itself is, as far as I know, new.

**3. Indices.** ACL and Carachalios (Zenodo 10.5281/zenodo.25004106) use only the prolate indices 4j (even sector) and
4j + 2 (odd sector). Theorem 1 has no such restriction; the restriction comes from the phase n pi/4 of the transform
(end of A8).

**4. RH.** Where a statement uses RH it says "assuming RH (formally verified in Lean in November 2026 according to the
Lean FRO and the Mathlib Initiative; see `lit_update_dec24.md`, section on Alpoge)". I did not check that proof and I do
not assert it. The forms without RH are kept (A5, A6).

**5. rStation paper 81, the edge law.** H_2(v) = (2 pi/3)(2 - v)^(3/2)(1 + O(2 - v)) is the Airy zone of T7.2: (2/3) Z^(3/2) = c H_2.

---------------------------------------------------------------------------------------------------

# Summary of status

**PROVED (complete proof in this file).**

| what | where | remark |
|---|---|---|
| three-term recurrence for the Mellin transform of a prolate function | A1 | exact |
| two elementary identities | A2 | exact |
| kappa_n = chi_n/gamma = 2n + 1 + O(gamma^(-1/2)) | A3 | weaker than the cited expansion, but proved here |
| Bessel series m_n(w) = psi_n(1) (1/2) Gamma(s) (2/gamma)^s sum_j beta_j I_(s+j)(gamma) | A4 | exact; new as far as I know |
| sum rules (S0), (S1) and the zero-error identity C_k = I_k + T_k, no remainder | A5 | every finite N; no RH; a re-derivation (credit rStation paper 80) |
| sign(t_k - gamma_k) = sign(eps) sign(I_k + T_k); and C_k not 0 implies F(gamma_k) not 0 | A5, A6 | needs gamma_k on the line, t_k real |
| eps > 0 | A6 | only assuming RH |
| Theorem 1: size of m_n(1/2 + it) below the turning point, error C ln(gamma)/gamma | A7 | every n; tau in a closed interval inside (0, 2) |
| H_2 of rStation 81 is the exponential rate of the prolate Mellin transform against psi_n(1) | A8, Cor. 1 | |
| the shape c g(x) + f1_n(x) for prolate functions, f1_n = -(n+1/2) ln cos(p/2) - (1/2) ln cos p | A8, Cor. 2 | every n, even and odd; up to one constant K_n per cut-off |
| no zeros of m_n(1/2 + it) below the turning point for large gamma | A8 | |
| eps_M <= eps_N <= eps_M + (QW(r, r) - eps_M q)/(1 - q) | A9 | |

**CERTIFIED by computation (ball arithmetic; about the prolate model at c = 5, 13, 30, 50; not the limit, not the true ground state).**

| what | where |
|---|---|
| \|ln G_A - c g - f1_4\| <= 0.366, 0.182, 0.060, 0.035 at all ring points with x <= 0.9 | A'(a) |
| Theorem 1 for n = 0, 1, 2, 4 at all ring points with 0.1 <= x <= 0.9 (bounds 0.010 to 0.45) | A'(b) |
| the constants K_n: gamma K_n = 0.25, 0.50, 1.5, 4.3 for n = 0, 1, 2, 4 | A'(c) |

**CITED (published theorem, hypotheses named in Part B):** the expansion of chi_n; K_n -> 0 (Dunster); the explicit
formula; and, without use, Oviedo Briones, rStation papers 80 and 81, ACL, Carachalios.

**CHECKED numerically (formal derivation, no proof).**

| what | accuracy | where |
|---|---|---|
| Bessel series (A4) against direct values | 145 to 200 digits | A4 |
| uniform Airy formula, size of m_n | 0.3/gamma, c = 13 to 250, n = 0, 1, 4 | T7.2 |
| uniform Airy formula, phase of m_n (constants n pi/4 and pi/4) | 0.2/gamma, c = 13, 50, n = 0, 1, 2, 4, 5 | T7.2, T10.4 |
| floor above the edge, (psi(1)/t)(1 - (4 pi c/t)^2)^(-1/4) | 3 to 5 digits at c = 250 | T7.3 |
| counting law 2c(q cosh q - sinh q) on true ground states | within one zero, counts up to 853 | T7.4 |
| zero errors near the edge = Phi(Z)/pi gaps, nothing fitted | right on average (0.6 to 1.2), single zeros within a factor 4 | T7.5 |
| last correct zero at 4 pi c - 4.5 - 2.4 (2 pi c)^(1/3) | within 0 to 3 zeros, c = 5 to 50 | T7.5 |
| arcsine law for the shares of eps | 0.015 for X >= 2, 0.005 for X >= 4 | T7.6 |
| T_k = 1/sqrt(1 - x^2) - 1 against experiment 28 | 1% to 3% up to x = 0.7, 6% to 23% at x = 0.9 | T7.7 |
| extra factor of the true ground state = cos(p/2)^(-delta) | shape to 1.3%; delta = 0.64 to 0.79 at N = infinity (c = 5, 8, 20) | T8 |
| c g + f1_4 for the true ground state at c = 64 and c = 80 | 0.07% and 0.03% of ln G at x = 0.64 | T8.4 |
| level formula above the edge with r0 = 0 | 0.05 to 0.19 ring spacings | T10.5 |
| norm factor 1 + <t^2>/(8 pi c) + 0.342/c^2 | numbers to 10 digits; agrees with experiment 26 | T9.4 |
| steps (a), (b), (c) of F29.7 | algebra re-done; (a), (b) are Theorem 1 | T10.2 |
| level formula for five real characters (d = 13, 20; eleven runs), r0 = 0 | rest at most 0.26 ring spacings | T10.7 |
| constant B^2 = 2^14 pi^4 c^(7/2) e^(-4 pi c) F(0)^2/Xi(0)^2 of the wave of the frozen guess | exact model / B^2 = 0.77 (c = 5) to 0.988 (c = 100), tends to 1 like 1 - 1.2/c | T11.3 |
| x^2 (2/pi) int dw/(cosh w (cosh^2 w - x^2)) = 1/sqrt(1 - x^2) - 1 | proved as calculus; numbers to 10^-15 | T11.1 |

**GUESS (heuristic or fit).**
* "no logarithm" in the shares of eps, that is the factor 1/ln(t/2 pi) of the true ground state above the edge (T7.6);
* the Airy-smoothed share below the edge (T7.6);
* the relation J_c/(4 pi c) = (2/pi)/ln(t_N/2 pi) (T7.6);
* eps_N/eps_infinity - 1 = (2/pi) arcsin(N*/N) (T8.7): right up to N = 4 N*, too large beyond;
* rho at N = infinity for c = 30, 40, 50 (about 9 to 10) and the correction of ACL's 18.6 to about 10 to 12.5 (T9);
* the index excess from the levels equals the index excess from the sizes (T10.5): rough agreement for c >= 13;
* the possible reasons for the extra factor (T8.6) and the effective shift 2 delta (1 - cos p) (T10.6);
* the half-line (Wiener-Hopf) reason for the factor 1/ln(t/2 pi) and its predicted shift of the levels,
  (1/(2 pi)) arctan(pi/(2 ln(t/2 pi))) (T11.2);
* rho = 3.317 kappa_eff with kappa_eff about 2.8 and constant (T11.4): a description of the data, not a law.

**OPEN.**
1. **Why the true ground state has the extra factor cos(p/2)^(-delta), delta about 0.65 to 0.8** (T8). Main open point.
2. The constant rho, that is the number kappa_eff of T11.4 (about 2.8), and whether it grows.
3. Why c = 13 converges so slowly in N (T8.3).
4. A proof of the uniform formula (UA') and of Theorem 1 above the turning point (Part C, item 2).
5. A proof that K_n(gamma) -> 0 from the recurrence alone (Part C, item 1).
6. A proof that C_k > 0 (A6): would follow from the arcsine law with an error bound.
7. The closed form of f2(x) (T10.6).
8. The share of eps just below the edge (T7.6) and with it the 6% to 23% miss of T_k at x = 0.9.
9. A derivation of the factor 1/ln(t/2 pi) of the true ground state above the edge (T11.2). Points 1, 2 and 9 are
   probably one problem: the equation of the true ground state in the zone where t is of the order of 4 pi c.

---------------------------------------------------------------------------------------------------

# Files

All in `results/exp25_theory/`. Run from the project root with
`PYTHONPATH=src ./.venv/bin/python results/exp25_theory/<script>`. Every script needs less than 1 GB and less than
10 minutes, except `a2_certify.py` (up to about 40 minutes at c = 50). `t8_largec.py`, `t7_ground.py` and `t10_chars.py`
take the files to read as arguments (see their first lines).

| script | output | what it does |
|---|---|---|
| `pm.py` | - | prolate functions and their Mellin transforms to high precision (module) |
| `c1_exact_checks.py`, `c1b_bessel_odd.py` | `.txt` of the same name | checks of A1, A2, A4 |
| `c2_theorem1_check.py`, `c3_lemma_checks.py` | `.txt` | numerical checks of Theorem 1 and of its lemmas |
| `a2_certify.py` | `a2_certify_c5.txt`, `_c13`, `_c30`, `_c50` | the certified tables of Part A' (`a2_certify_c100.txt` is a failed, partial run: not certified) |
| `t7_uniform.py` | `t7_uniform.txt` | uniform formulas against exact values (size) |
| `t10_phase.py` | `t10_phase.txt` | the same for the phase |
| `t7_ground.py` | `t7_ground_c5_N1920.txt`, `_c13_N480`, `_c13_N1920`, `_c20_N1920`, `_c30_N1440` | counting law and shares of eps on true ground states |
| `t7_errlaw.py` | `t7_errlaw.txt` | zero errors near the edge against Phi(Z)/pi |
| `t7_lastzero.py` | `t7_lastzero.txt` | three predictions of the last correct zero |
| `t7_share_airy.py` | `t7_share_airy.txt` | Airy-smoothed arcsine law |
| `t8_kappa_N.py`, `t8_shape.py`, `t8_largec.py` | `.txt` | the extra factor: dependence on N, shape, cut-offs 64 and 80 |
| `t9_ringtail.py`, `t9_norm.py` | `.txt` | ring weights above the edge; the norm factor |
| `t10_levels.py` | `t10_levels.txt` | level formula above the edge (r0 = 0) against the stored levels |
| `t10_chars.py` | `t10_chars.txt` | the same for five real Dirichlet characters (runs of experiment 26) |
| `t9_wave_const.py` | `t9_wave_const.txt` | size of the wave above the edge in the exact prolate model against B^2 |

Left from the helper of 17 December (not changed, checked where used): `a1_certify.py` and its outputs, `a1_crosscheck.py`,
`p1_riccati_symbolic.py`, `p1_defect_orders.py`, `p2_riccati_numeric.py`, `p3_connection.py`, `prolate.py`, `common.py`.

Files outside this folder that I changed: only this report. Everything else was read only.

