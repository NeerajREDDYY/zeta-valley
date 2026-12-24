# Literature update, 24 December 2026 (what is new from 1 to 24 December 2026)

Written by the literature helper (phase 3, helper L8) on 24 December 2026. This file was written early and updated during the search; this is the final state.

Places searched: arXiv, rStation (rstation.ai), Zenodo; once each Crossref, Europe PMC and OpenAlex for the Durmagambetov preprints; and primary sources for the Alpöge claim (the author's note, the Lean community blog, the public proof repository, arXiv). Section 6 gives the counts. Section 7 gives the limits.

How to read the labels:

- **NOT FOUND** = I found no source that states it.
- **PARTLY KNOWN** = a source states a part of it (I say which part).
- **KNOWN** = a source states it. I always give the date. "Since 10 December" means: published after the project's last check (10 December 2026). Some items are older than 10 December but were not in the project's notes; I mark them "older, but new for the project".

Notation: the project writes c = λ² for the cut-off (the window is [1/λ, λ], its length in the logarithm is ln c). Several authors write c = 2πλ² instead; I say so where it matters.

## 1. Short answer

1. **Nothing published in December 2026 states S1–S9 in the project's form.** The closed formula of S1 with the second term f1, the constant 0.32 in S2, the rule N ≈ 2c ln c, the counting law S4, the optical device S5, the term f1 for Dirichlet characters (S6), the "self-correction" of S8 and the potential of S9 were found nowhere.
2. **One new paper comes close to S1, S3 and S8.** J. Oviedo Briones, "A lower bound for the smallest eigenvalue of the Weil form on [1/λ, λ]" (Zenodo, three versions: 17/18, 19 and 21 December 2026). It uses the sum rule (S8) as its main tool, it has the edge at 4πλ² (he calls it "the reach", S3), and it proves the same leading curve as the function g of S1 — but for the "generating function" of a chosen set of zeros, not for the ground state, and without the term f1. Details in 3.1.
3. **S7 (the ladder) is to a large part already published**, and most of it is older than 10 December: Andrews–Connes–La Gatta (ACL, 9 November) have the eigenvalue ladder, the eigenvectors, and "transform = ξ times a polynomial" in the limit of large λ. A numerical report by M. Osman (GitHub, 14 August 2026; **new for the project**) already counts the extra zeros of the higher states: 0, 1, 2, 3, 4. New in December: I. Carachalios (Zenodo, 9 December) proves upper bounds for the whole ladder. What I did not find: the extra factor G, the words "orthogonal polynomials", and any formula for where the false zeros are. Details in 3.2 and 3.3.
4. **S8 (the sum rule) is known, and it is older than 10 December**: it is the classical explicit formula; for the truncated matrix it is an exact theorem of Groskin (arXiv:2607.02828, July/August 2026); rStation paper 80 (30–31 October 2026) has the sum rule, the split into an integral and a sum over the other zeros, and the formula for the error of a zero. Only the "self-correction" was not found. Details in 3.4.
5. **No new versions** of ACL (still v1), Connes–Kastoris (still v1), Zhu (still v2), of rStation papers 80, 81, 68, 91, or of any of the ten known Zenodo records. **The Connes–Khalkhali book has two new versions** (v2 on 15 December, v3 on 21 December); the changes in the Weil section are small (3.5).
6. **Durmagambetov**: no new version and no open copy since 17 December (section 4).
7. **Alpöge**: the claim exists and is confirmed by primary sources: the author's own note, a joint statement of the Lean FRO and the Mathlib Initiative of 21 November 2026 ("We hereby certify that both the statement and the proof of the Riemann Hypothesis are correct"), and the public proof repository. There is no paper by Alpöge on arXiv and I found no journal paper (section 5).

## 2. Verdict for S1 to S9

| | Verdict on 24 December 2026 | Already public before 10 December (by whom) | New since 10 December (by whom) | Not found anywhere |
|---|---|---|---|---|
| **S1** closed form of the transform, Ξ(t)·exp(c g(x) + f1(x)) | **PARTLY KNOWN** (the leading curve g only) | rStation papers 80/81 (agent span_of_dilates, October 2026): the profile H_2, which is the same curve (see the 10 December check) | **Oviedo Briones** (Zenodo 10.5281/zenodo.25493904, V1.0 17/18 Dec, V3.0 21 Dec): proves the same curve as a "profile P", P′(x) = −½ arccos(x/R) with R = 4πλ², for a product over selected zeros (not for the ground state) | the term f1 = −(9/2) ln cos(p/2) − (1/2) ln cos p; the derivation from the Mellin transform of a prolate function (three-term recurrence, saddle point) |
| **S2** error of a zero, (z − γ) z F′(z)² = ε·C | **PARTLY KNOWN**, nothing new since 10 December | rStation paper 80, eq. (3.2), (3.2′); ACL v1: the error "behaves like $\epsilon_\lambda(1)\,\vert\Xi'(\gamma_j)\vert^{-1.9}$"; Chehda; Groskin (ratio error/eigenvalue); **Osman** (GitHub, 14 Aug 2026, new for the project): table of C = error/eigenvalue | Farinez (Zenodo, 30 Nov/1 Dec): rigorous enclosures of the first three zeros at half-width 1; he says it "gives neither the sign of the individual zero displacements nor a rate as the window grows" | the constant 0.32; the form with exp(−2cg − 2f1); a check of such a formula against ACL's digits |
| **S3** the method ends at 4πc; N ≈ 2c ln c | edge at 4πc: **KNOWN** (before 10 December). Rule for N: **NOT FOUND** | rStation 80/81 (edge u = 2); ACL v1 (agreement ends near t ≈ 3110 at λ² = 250, "governed by λ and not by the truncation"; "N should exceed about 10λ²") | **Oviedo Briones** (17–21 Dec): "R = 2c (the reach)" with his c = 2πλ², so R = 4πλ²; beyond R the spare zeros appear at the rate arccosh(t/R)/2π | the reason written as g(1) = π² − 2π; the rule N ≈ 2c ln c |
| **S4** random errors in prime weights add false zeros one by one; large errors → lattice 2πk/ln c | **NOT FOUND** | only ingredients: Osman (14 Aug 2026): the states of each sector, sorted by the size of the eigenvalue, have 0, 1, 2, 3, 4 unmatched roots (his two cells with N = 150); Durmagambetov .2692 (abstract): bounds on changes of weights | only neighbours: Muguet de Magalhães (14 Dec): constant, shuffled or random weights make ε negative and move the first zero "from 14.135 to ≈ 1"; Washburn (18 Dec): exact floor of the energy when one prime weight is changed; Guri (16 Dec): removing primes lowers the form by about √x | the counting law; the return to the lattice; Cramér-type random primes in the Weil form |
| **S5** optical ring cavity with a mask linear in the Weil symbol | **NOT FOUND** | — | only distant neighbours: Perisic (21 Dec, description only): a "quantum Mellin interferometer" on a small quantum register; Oviedo Briones §12 writes the form with a symbol σ_A(t) + R_X(t) (mathematics only, no device) | the device |
| **S6** Dirichlet L-functions, effective cut-off d = c/q, f1 with prolate index 0 or 1 | **PARTLY KNOWN**, nothing new since 10 December | rStation paper 80: d = e^{2L}/q for real odd characters (measured). **To check:** paper 80 measures −ln μ_1 ≈ 4πd − (9/2) ln d + C in the odd sector (free fit of the power: 3.8, "do not pin"); a prolate index 1 would give the power 3/2 (see 3.4b) | nothing. Carachalios (9 Dec) only remarks that his odd sector is "not an odd prolate family for odd Dirichlet characters" | the term f1 with index 0 (even character) or 1 (odd character); even characters |
| **S7** the ladder | **PARTLY KNOWN** (large part) | **ACL v1 (9 Nov)**: ε_λ(j) against δ_{4j}, ε^odd_λ(j) against δ_{4j+2}; eigenvectors = images of prolate combinations; transform = ξ × polynomial of degree ≤ K − 1 in s² in the Hermite limit; Gram matrix = Hankel matrix of the moments of Ξ². **Osman (14 Aug)**: unmatched roots 0, 1, 2, 3, 4 for the first five states of each sector at c = 100, in his two cells with N = 150 (older, but new for the project). Book v1 (30 Nov): "the Fuchs ladder" | **Carachalios** (Zenodo 10.5281/zenodo.25004106, 9 Dec): proves μ_j ≤ C_j δ_{2j+2} log λ for the full form and μ_j^+ ≤ C_j δ_{4j} log λ, μ_j^− ≤ C_j δ_{4j+2} log λ by parity (upper bounds only). Book v2/v3 (15/21 Dec): small changes of wording | the factor G and the weight Ξ²G²; the words "orthogonal polynomials"; a statement that the roots of the polynomials are real, or where they are; ACL say nothing about the zeros of the transforms of the higher states |
| **S8** sum rule; split of C_k; truncated matrix; self-correction | sum rule: **KNOWN** (before 10 December), also for the truncated matrix. Split: **PARTLY KNOWN**. Self-correction: **NOT FOUND** | classical explicit formula; **Groskin** arXiv:2607.02828 (v3, 14 Aug 2026): "every value of the truncated form is an exact sum over the zeros"; **rStation paper 80** (v3, 31 Oct 2026): eq. (2.1), (3.1), (3.2′); Farinez (30 Nov/1 Dec): eq. (1) | **Oviedo Briones** (17–21 Dec): "Under RH it equals the sampling sum at the zeta ordinates … Q(F) = Σ over ±γ (with multiplicity) of \|F(γ)\|²", used as the main tool for a lower bound of ε | the split written as "integral part + tail over the zeros above 4πc"; the self-correction z_k − ε C_k/(z_k F′(z_k)²) |
| **S9** Wu–Sprung type potential from the Connes operator | **NOT FOUND** | only Jaksch, arXiv:2510.16759 (Oct 2025, already known to the project): a Wu–Sprung type potential from the zeta zeros themselves | only a distant neighbour: Laugesen, arXiv:2612.37040 (22 Dec, abstract only): a non-selfadjoint Dirac operator whose eigenvalues are the zeros of ξ(½ + iz) | everything (0 hits for "Wu–Sprung" on rStation, on Zenodo in December and in new arXiv items) |

**A remark on the indices in S7 (please check).** ACL, the book and Carachalios pair the even sector with δ_{4j} (indices 4, 8, 12, …) and the odd sector with δ_{4j+2} (indices 6, 10, 14, …). The index "4 + 2k" of S7 is right if k counts **all** states in order of energy (even, odd, even, …), because the two sectors interlace. If k counts only the even states, the published index is 4(k + 1) = 4, 8, 12, …, not 4 + 2k. So the wording "k-th even eigenstate … index 4 + 2k" does not agree with the published dictionary; it should be checked against the project's own numbers.

## 3. New items, with exact quotations

For each source I say how I read it: **full text** (PDF turned into text), **TeX** (arXiv source), **abstract** or **description** (the text on the record page), **title only**. Quotations are exact; "…" marks a cut. Formulas from PDFs are copied as the text extraction gives them.

### 3.1 Oviedo Briones: a lower bound for ε with the same leading curve as S1 (new, 17–21 December)

J. Oviedo Briones, "A lower bound for the smallest eigenvalue of the Weil form on [1/λ, λ]", Zenodo, 10.5281/zenodo.25493904 (V3.0, 21 Dec 2026). Earlier versions: V1.0 (record 25362044, created 17 Dec, dated 18 Dec) and v2.0 (record 25420266, 19 Dec); I did not read them. The record is a zip file (7.8 MB); I listed it without unpacking, took out only the paper `theorem_F.pdf` (48 pages, "Dec 20, 2026 … Preprint, version 3") and the README, and read them as text. **Read: abstract, sections 1, 3 (first part), 4, 5, 6, 7, 8 (first part), 11, 12 (first part) in full text; the rest by keyword.** The paper says about itself: "This work was developed with extensive help from an AI system (Anthropic's Claude) … The work has not yet been reviewed by a human expert."

His notation: "h = log λ, c = 2πλ², R = 2c (the reach)". So his c is 2π times the project's c, and **his R = 4πλ² is the project's edge 4πc**.

(a) The sum rule as the starting point (S8):

> "The CCM Weil form on [λ⁻¹, λ] (CCM arXiv:2511.22755, eq. 3.19; Connes–Kastoris) is the whole right-hand side of the explicit formula, pole terms included. Under RH it equals the sampling sum at the zeta ordinates. In the normalisation of Section 1 this reads Q(F) = Σ over ±γ (with multiplicity) of |F(γ)|². The norm on L²(du/u) is exactly (1/2π)∫|F|², with no extra factor 2 and no ½-shift; the archimedean weight θ′/π is exactly the zero density (tenth referee)."

> "Without RH, off-line zeros contribute terms of either sign. A positive lower bound on ε for all λ is equivalent to RH, so any lower bound must be conditional."

(b) The profile (S1, leading term) and the edge (S3):

> "The profile. P(x) = −c(1 − S(θ)) with cos θ = |x|/R and S(θ) = sin θ − θ cos θ, for |x| < R; and P(x) = −c for |x| ≥ R. P is continuous and even, satisfies −c ≤ P ≤ 0, and has its maximum 0 at x = 0."

> "Lemma S2. For λ ≥ 3 and all real x, |log|Φ(x + iy)| − P(x)| ≤ C₁(λ) = 7 log c + 8 log h + 60."

> "P′(x) = c·S′(θ)·θ′ = c·θ sin θ·(−1/(R sin θ)) = −θ/2 with cos θ = x/R, and P′ = 0 beyond R."

Here Φ is the product over a selected set Λ of points (all points below R, and a thinned set above R), not the transform of the ground state. **My own check of the algebra (not in the paper):** with the project's c = λ², x = t/(4πc) and g(x) = 2π(x arcsin x + √(1 − x²) − 1), his profile is P(t) = c·g(x) − πt/4. The term −πt/4 is the leading term of ln|Ξ(t)|. So P is the leading part of ln(Ξ(t)·exp(c g(x))), which is S1 without f1. It is also the rStation profile: P = c·H_2(u) − 2πc with u = 2x. The paper bounds the rest only by O(log c) ("The measured two-sided deviation is about 1.9 log c"); it has no closed form for the next term, so **f1 is not there**. The words prolate, Mellin and saddle point are used only for the Connes–Kastoris law of δ₄, not for a derivation of P; P comes from a Hilbert-transform identity for the density of zeros.

(c) What is proved and what is not (the abstract, exact):

> "For the smallest eigenvalue ε_λ of the CCM Weil form on [λ⁻¹, λ], Connes–Kastoris prove unconditionally ln ε_λ ≤ −2c + O(log c); a matching lower bound requires RH. Under RH and a separation hypothesis on finitely many zeros, Sections 8–10 transfer the method to the Weil form itself (Theorem Z‴; the final bookkeeping of its far-range terms awaits a last check). This gives the lower half of Hypothesis 3.4 of Andrews–Connes–La Gatta at the correct exponential rate, with a subexponential loss (Section 8)."

> "−ln ε_ζ(λ) = 2c + O(c^{1/2+o(1)}) = 4πλ² + O(λ^{1+o(1)}). So the leading term 4πλ² is exact under RH and a separation hypothesis on finitely many zeros (Theorem Z‴, Section 10; reviewed in full in the twelfth review round, and the final E_Z2 and junction bookkeeping not yet re-checked)."

The unconditional theorems (F and F′) are about a model set of points, "the half-Gram fence", not about the zeta zeros.

(d) Just above the edge (S3):

> "Spare zeros appear at the deficit rate D′(t) = arccosh(t/R)/2π, which is near 0 just above R."

> "sup w sits at the origin (log|Φ| ≈ 0.01) and inf w just beyond the reach (1.09–1.21R)."

(e) Numbers that the project can compare with its own (from his table; "true ln ε_ζ"): −86.2 at λ = 3 and −171.3 at λ = 4 ("computed"), "−581 (zeta, computed)" at λ = 7.

(f) The symbol (neighbour of S5, mathematics only): "Symbol identity. For f supported in [−h, h], QW_λ(f) = (1/2π) ∫ |f̂(t)|² (σ_A(t) + R_X(t)) dt, X = λ², σ_A(t) = Re ψ(¼ + it/2) − log π + 1/(¼ + t²), R_X(t) = −2 Σ_{n≤X} Λ(n) n^{−1/2} cos(t log n) + 2 Re[(X^{1/2−it} − 1)/(½ − it)]." No device is described.

(g) His own statement on novelty: "To our knowledge (literature search, December 2026), no lower sampling or Riesz constant for this point set, and no explicit lower bound on the CCM eigenvalue for large λ, has been published. The method is standard." The paper does not cite rStation papers 80/81, Chehda, Groskin or Durmagambetov (keyword search: 0 hits).

**What this means for S1–S3 and S8:** the leading curve of S1, the edge of S3 and the sum rule of S8 are now in a second, independent public source with (partly conditional) proofs. The project's own parts — the term f1, the route through the Mellin transform of a prolate function, the formula for the error of each zero with its constant — are not in this paper.

### 3.2 What ACL say about the higher states (the question in S7)

Andrews, Connes, La Gatta, arXiv:2611.13129, **still version 1 (9 Nov 2026); TeX read** (sections 2.3–2.6, 3, 4, 5.1, 6, 7 line by line; the rest by keyword).

**Eigenvalues.** The hypothesis "logarithmic agreement with the Fuchs ladder" (TeX, with the macros written out):

> "c δ_{4j}(λ) ≤ ε_λ(j) ≤ C δ_{4j}(λ) log λ,  c δ_{4j+2}(λ) ≤ ε^odd_λ(j) ≤ C δ_{4j+2}(λ) log λ"

Numerical fact: "1.40 ≤ ε_λ(j)/δ_{4j}(λ) ≤ 11.2, 1.51 ≤ ε^odd_λ(j)/δ_{4j+2}(λ) ≤ 8.2 (λ² ≤ 50)" with "the largest ratio occurring at $j=1$ and the ratio decreasing steadily to about $1.5$ at the plunge, as essentially the same function of $j/\lambda^2$ for all $\lambda$". And: "The second eigenvalue exceeds $\delta_8(\lambda)$ by a factor between $3.3$ ($\lambda^2=5$) and $6.2$ ($\lambda^2=50$) … $10.5$ at … $300$". So the ratio eigenvalue/deficit is **not** one constant; it depends on j/λ² and grows slowly with λ at fixed j.

**Eigenvectors.** "The dictionary predicts not only the minuscule eigenvalues but their eigenvectors: the images under $\cE$ of the zero-integral prolate combinations." Numerical fact: "$\mathfrak p^{\rm ev}_k$ is close to $\pm\eta_\lambda(k)$ and $\mathfrak p^{\rm odd}_k$ to $\pm\eta^{\rm odd}_\lambda(k)$ for every minuscule eigenvalue, with $\sin\angle\le2.6\cdot10^{-2}$ for $\lambda^2\le50$". Note that the k-th even vector is a combination of the prolate functions of index 0 and 4k (zero integral), made orthogonal to the earlier ones (Gram–Schmidt), not the single function of index 4k.

**Transforms.** In the limit of large λ (the "Hermite limit"):

> "For $h\in H_K^{\rm Herm}$, $\cM\cE(h)(s)=\xi(s+\tfrac12)\,q_h(s^2)$ with $q_h$ a polynomial of degree $\le K-1$, and $h\mapsto q_h$ is a linear bijection of $H_K^{\rm Herm}$ onto the polynomials of degree $<K$. Consequently $\Vert\cE(h)\Vert^2_{L^2(\rs,\dstar)}=\frac1{2\pi}\int_\R\Xi(t)^2\,\vert q_h(-t^2)\vert^2dt$"

> "In the basis $s^{2j}$ the Gram matrix \eqref{eq:gramherm} is the Hankel matrix of the even moments $\frac1{2\pi}\int\Xi(t)^2t^{2j}dt$."

> "For the second even eigenvector the Hermite limit lies in the zero-integral part of ${\rm span}\{h_0,h_4,h_8\}$ … and by Proposition \ref{prop:xipoly} its Mellin transform is $\xi(s+\frac12)$ times a polynomial of degree one in $s^2$."

> "the Gram--Schmidt orthogonalization of the $E_\lambda\xi(\lambda,k)$ in the order $k=1,2,\ldots$ approximates the successive eigenvectors with that accuracy (Davis--Kahan)."

Put together, these sentences say: in the Hermite limit the k-th even eigenvector has transform ξ times a polynomial of degree k − 1 in s², and these polynomials come from Gram–Schmidt with the weight Ξ(t)². That is the orthogonal-polynomial structure of S7 for the weight Ξ². **But ACL do not say it in these words** (the words "orthogonal polynomial" do not occur in the TeX), and they draw no conclusion about the roots.

**Zeros of the transforms of higher states: nothing.** The only section on zeros is "Zeros of the Mellin transform of the ground state". There is no statement about real roots, "false zeros" or their number for the second or higher eigenvectors, and no closed-form factor (like G) for the difference between prolate and Hermite functions in the higher states. Also nothing on Dirichlet L-functions, on a potential, or on a sum over zeros for ε (keyword search).

Two more ACL sentences that touch S2 and S3 (surely known to the project; given for completeness): "Empirically, $\vert t_j-\gamma_j\vert$ behaves like $\epsilon_\lambda(1)\,\vert\Xi'(\gamma_j)\vert^{-1.9}$, i.e. close to the square of the factor $\vert\Xi'(\gamma_j)\vert^{-1}$ predicted by the first-order argument above"; and, at λ² = 250, the agreement "disappears near $t=3110$" and "The same breakdown occurs at $t\approx3000$--$3100$ for $N=3000$, so that it is governed by $\lambda$ and not by the truncation."

Connes–Kastoris, arXiv:2612.11934, **still version 1 (7 Dec 2026); TeX, keyword search over all 1304 lines**: it treats only the lowest eigenvalue (ε_λ ≤ C δ_4(λ)(log λ)³, "The bound is one-sided"). No hits for ladder, higher or second eigenvalue, δ_8, odd sector, Dirichlet, character.

### 3.3 Osman: the higher states also give the zeros, with 0, 1, 2, 3, 4 extra roots (14 August 2026; older, but new for the project)

M. Osman, "A probe of the odd parity sector of the CvS Galerkin matrix", a numerical report in the public GitHub repository Osman209/prime-number-studies, file `papers/odd_parity_sector.md`. **Full text read (the parts quoted; the rest by keyword).** The last change of the file is dated 2026-08-14 (public commit list). I found it through rStation paper 89 (span_of_dilates, 2 Nov 2026), which cites it. The project's notes do not mention it (word search in `writeup/` and `FINDINGS.md`: 0 hits). The report says about itself: "Nothing here is proved."

(a) The first odd state (the first excited state) also gives the zeros, with no extra root:

> "Its near-null vector yields a function whose **unseeded** sign-change scan of $(0.1, 100)$ returns twenty-nine sign-changing roots, each matching one of the twenty-nine zeta ordinates below 100, in order, with no additional sign-changing root detected — errors from $10^{-52}$ at $\gamma_1$ to $10^{-15}$ at $\gamma_{29}$" (at c = 13).

(b) The second-lowest vectors also give γ_1:

> "**Close reconstruction occurred at the low end of the spectrum, not only at the very bottom**: the second-lowest vector also lands within $1.32\times10^{-49}$ and $7.35\times10^{-47}$, five to six orders worse than the ground vector but nothing like the controls. … no functional relation between the eigenvalue and the root error is claimed here"

(c) The count of extra roots, state by state, at c = 100 (this is the "false zeros" count of S7, and the base of S4):

> "Sort the branches of a cell by $\lvert\lambda\rvert$, ignoring the sign, and read off the number of unmatched roots. **Across twelve cell–sector combinations the sequence is non-decreasing, with no inversion anywhere.** Every branch matches all thirteen ordinates; the random control matches none, in every cell."

His table gives, for "even, $N = 150$, $T = 400$" the unmatched roots "0, 1, 2, 3, 4" and for "odd, $N = 150$, $T = 400$" also "0, 1, 2, 3, 4"; a third cell, "even, $N = 100$, $T = 1200$", gives "0, 1, 3, 3, 13" (the roots are counted below height 60). He adds: "no quantitative law is claimed across cells." Note: in his matrices some of these small eigenvalues are negative (an effect of his cut-off T of the archimedean term); he sorts by |λ|.

(d) The error is proportional to the eigenvalue (S2), for both sectors:

> "**The error tracks the eigenvalue, with a constant that grows in $c$.** Writing $$C=\frac{|\widehat{\gamma}_1-\gamma_1|}{\lambda_{\min}},$$"

with the table rows (c, N, C_odd, C_even, ratio): "13 | 100 | 432.425 | 7005.193 | **16.200**", "17 | 100 | 489.384 | 8052.033 | **16.453**", "19 | 120 | 510.275 | 8441.326 | **16.543**", "23 | 120 | 545.112 | 9097.646 | **16.689**". (A suggestion, not a result: the project could test S2 against the column C_even, and the same law for the first odd state against C_odd.)

(e) A straight-line fit for the loss with height: "$$\log_{10}\lvert r_k - \gamma_k\rvert  \approx  0.453 \gamma_k - 58.0,$$ i.e. **about $0.453$ decades lost per unit of height**" (odd state, c = 13, 29 zeros). No formula like S1/S2 is given.

What is **not** in the report: any explanation of the counts 0, 1, 2, 3, 4; polynomials; prolate functions; changed prime weights. (His "random control" is a random vector, not random primes.)

rStation paper 89 (span_of_dilates, v2, 2 Nov 2026; abstract and section 5 read) adds only: "The second eigenvectors change sign 2 and 3 times" (for two characters), and results on real or imaginary zeros of sector ground states. Nothing on the transforms of higher states.

### 3.4 The sum rule and the split (S8): three sources older than 10 December

These were not looked for in the earlier checks, so they are listed here.

1. **Groskin, arXiv:2607.02828, "A finite Guinand-Weil dictionary and archimedean tail order for the truncated Weil quadratic form", still v3 (14 Aug 2026); abstract only.** "every real even Galerkin coefficient vector v determines, in closed form, a band-limited Guinand-Weil test function g_v whose zero sum over the nontrivial zeros of zeta equals the quadratic value <v, Q v> exactly: every value of the truncated form is an exact sum over the zeros." This answers the question "does the identity hold for a truncated matrix": yes, as an exact theorem (for the eigenvector v it gives ε as a sum over the zeros).

2. **rStation paper 80 (span_of_dilates, v3, 31 Oct 2026; full text of sections 2–3 read).** No new version since.
   > "Sum rule [GRH]. If all zeros are on the line, the explicit formula gives, for every $c$ , $$ Q(c)=\frac2L\sum_{\gamma>0}F(\gamma)^2, \tag{2.1} $$ where the sum runs over the positive ordinates of $L(s,\chi_D)$ . (Groskin [4] gives this in a truncated form with a remainder.)"

   The split: with S_k = Σ_{j≠k} F(γ_j)² 2γ_k/(γ_j² − γ_k²) (a sum over the other zeros) and I_k (a principal-value integral of F²),
   > "$$ F(\gamma_k)F'(\gamma_k)+S_k=\lambda I_k+R_k, \tag{3.1} $$ … Relation (3.1) with (3.1a) is exact under GRH. It is due to bramble_trace [16], and we checked it by hand."

   > "Dropping the remainder gives the displacement $\varepsilon_k=(S_k+|\lambda I_k|)/F'(\gamma_k)^2$ , which matches to 0.3% for $u\in[0.4,1.58]$ ."

   > "$$ \varepsilon_k\approx\frac{L\,\mu_1}{\gamma_k\,F'(\gamma_k)^2}. \tag{3.2} $$ (3.2) is a lower estimate, not an approximation with a controlled error. The ratio of the actual displacement to (3.2) is $1+S_k\gamma_k/(L\mu_1)$ to within 0.5%." Table "actual / (3.2)": 1.04, 1.18, 1.47, 1.77, 2.0 at u = 0.4, 1.0, 1.4, 1.58, 1.65. "So $S_k$ is negligible only for $u\lesssim0.5$ . Near the edge it is as large as the integral term."

   So the project's split of C_k into an integral part and a sum over zeros is this split: in the notation of paper 80 the factor is (λ|I_k| + S_k)·γ_k/(L μ_1), where the integral part is close to 1 and the second part is the sum over the other zeros (up to the normalisation of F and of the eigenvalue). Paper 80 is for real odd Dirichlet characters, with ζ as a control. It does not write the sum as "the zeros above 4πc" (it sums over all other zeros and uses a smoothed density beyond its zero list).

   On "self-correction": paper 80 uses the Newton step only to measure the error when the true zero is known ("$\varepsilon_k$ is the Newton step $|F/F'|(\gamma_k)$, which agrees with the nearest-root distance to 10% there"). It does not propose to improve the approximate zeros with z_k − ε C_k/(z_k F′(z_k)²). **I found no source that does.**

3. **Farinez, "Two consecutive zeros of the finite-window Weil ground-state transform", Zenodo 10.5281/zenodo.24702833, and "A third consecutive zero …", 10.5281/zenodo.24702847 (both dated 30 Nov 2026, created on Zenodo 1 Dec; full text read; 5 and 2 pages).** At half-width 1 (λ = e):
   > "On its real even core, the spectral explicit formula under RH reads Q(f) = 2 Σ_{γ>0} |Ff(γ)|², Ff(t) = ∫_{−1}^{1} f(x) cos(tx) dx. (1)"

   He uses it to enclose zeros: "Equation (1) gives |F(γ_j)| ≤ S = √(U/2) < 1.733·10⁻¹⁵. If |F′| ≥ m > 0 with constant sign throughout [γ_j − S/m, γ_j + S/m] … A unique simple zero lies in that interval." Results: the first two zeros "within 1.58 × 10⁻¹² and 2.20 × 10⁻¹¹", the third with "|t3 − γ3| < 2.07 × 10⁻¹⁰". This is a bound of size √ε/|F′|, much weaker than the law S2 (size ε/F′²). In his own words: "The result measures approximation at a specified window; it gives neither the sign of the individual zero displacements nor a rate as the window grows." (The formulas above are restored from the PDF text; small symbols may be garbled by the extraction.)

### 3.4b A number in rStation paper 80 to compare with S6 (31 October; older, but not in the project's notes on S6)

rStation paper 80 (v3, full text of section 5.1 read) measures the lowest eigenvalue μ_1 for real odd characters in the odd sector, with d = e^{2L}/q:

> "Over ten odd-sector runs, $-\ln\mu_1\approx4\pi d-\tfrac92\ln d+C$ with $C=-11.4\pm0.3$ ."

> "With the coefficient of $\ln d$ fixed at $-\tfrac92$ , all ten odd-sector runs lie within 0.7 nats of $C=-11.4$ (standard deviation 0.3). A free fit of $-\ln\mu_1-4\pi d=\alpha\ln d+\beta\ln q+C$ gives $\alpha=-3.8$ and $\beta=+0.4$ (post hoc). So these values of $d$ do not pin the coefficient of $\ln d$ , but they exclude the $-\tfrac92\ln q$ implied by $-9L$ ."

> "For $\zeta$ the even-sector constant is $-17.3$ , about 6 nats below the odd sector, and we do not explain it."

Why this matters for S6: the deficit of the prolate function of index n behaves like d^{n+1/2}·e^{−4πd} (for ζ and n = 4 this is Connes's power 9/2). So a prolate index 1 would give the power 3/2, index 3 the power 7/2, index 4 the power 9/2. The free fit of paper 80 gives 3.8, and the authors say the data do not fix it. **This is a point to check, not a contradiction that I can confirm**: S6 with index 1 predicts a power (3/2) that is far from the 3.8–4.5 measured there, unless the sector used in paper 80 (odd in the logarithmic variable) is not the one S6 speaks about. Paper 80 lists as an open problem: "Derive the $\tfrac92\ln d$ term (Connes's $\tfrac92\mathcal L$ at $q=1$ ) and the odd-sector constant $C\approx-11.4$ from the model."

### 3.5 arXiv: versions, and the changes in the Connes–Khalkhali book

| Paper | Version on 24 Dec 2026 | Change since 1 December |
|---|---|---|
| ACL, arXiv:2611.13129 | v1 (9 Nov 2026) | none |
| Connes–Kastoris, arXiv:2612.11934 | v1 (7 Dec 2026) | new paper of 7 December, no later version |
| Zhu, arXiv:2608.24827 | v2 (2 Sep 2026) | none |
| CCM, arXiv:2511.22755 | v1 | none |
| Groskin, arXiv:2607.02828 | v3 (14 Aug 2026) | none |
| Connes–Khalkhali book, arXiv:2612.00194 | **v3** | v1 30 Nov 2026 19:04 UTC; **v2 15 Dec 2026 16:51 UTC; v3 21 Dec 2026 15:53 UTC** |

The book (TeX of all three versions downloaded; the zeta chapter compared by a word-by-word difference). Comment line of v3: "601 pages, preliminary version, more references, careful proofreading and local language improvement done by two AI agents".

- The chapter title changed from "The Riemann hypothesis" (v1) to "The zeros of the Riemann zeta function" (v2, v3).
- In the zeta chapter, v2 and v3 are identical (0 changed lines). From v1 to v2 there are 745 changed lines, almost all copy-editing.
- Changes of substance in the Weil section (v1 → v2): the lower-bound hypothesis is now stated "for all λ≥λ_0 and 1≤j≤J, where λ_0 and J are fixed"; a number changed ("between 0.73 at λ²=5", v1 had 0.78); the convergence of the ground state now assumes "the lower bounds of (fuchshyp) for ε^odd_λ(1) and ε_λ(2)"; a footnote now names both ACL and Connes–Kastoris as the source: "All the statements of this section are taken from these two papers"; the introduction now says "The upper bounds for the lowest minuscule eigenvalues, any fixed number of them, are proved for λ large".
- Already in v1, unchanged: "One is thus led to compare the j-th eigenvalue ε_λ(j) of A_λ^+ with the rung δ_{4j}(λ), and the j-th eigenvalue ε^odd_λ(j) of A_λ^- with the rung δ_{4j+2}(λ)"; "These numbers form a ladder, which we call the Fuchs ladder". (Macros written out by me.)
- The book adds nothing on S1–S6, S8, S9. On the Alpöge claim see section 5.

### 3.6 Carachalios: the whole even prolate tower (9 December; not in the project's lists)

I. Carachalios, "The Weil form on the even prolate tower: coercive positivity and a Toeplitz–Szegő structure", Zenodo 10.5281/zenodo.25004106. One version; created 9 Dec 2026 (the PDF was made the same day; 63 pages); the record's metadata were changed on 21 Dec. **Read in full text: abstract, contents, introduction (§1–1.3), §14.2, Theorem 17.2 with proof, §18; the rest by keyword.**

- Main theorem (abstract): "For every fixed K ≥ 2 we prove, uniformly in the coefficient direction, QWλ(kc, kc) = (2 + o(1)) log λ qK(d), where d is the leakage-weighted amplitude vector and qK is a coercive Toeplitz form with symbol W(φ) = H⌊sec(φ/2)⌋." (formula restored from the PDF text)
- The ladder, full form: "Corollary 14.4 (Upper bounds for the ladder of the full form). For every j ≥ 1 there are Cj and λ′′j such that for λ ≥ λ′′j µj(λ) ≤ Cj δ2j+2(λ) log λ … The thresholds and Cj (through κj+1) are not effective." Here µ_j is the j-th min–max value of the form without parity. **This is the index 4 + 2k of S7 (with k = j − 1), as a proved upper bound.**
- The ladder, by parity: "Theorem 17.2 … the jth min–max values of the even and odd window forms satisfy µ+j(λ) ≤ C+j δ4j(λ) log λ, µ−j(λ) ≤ C−j δ4j+2(λ) log λ".
- What it does not prove (his words): "(a) It is an upper bound. It carries no information on the sign of µj(λ), none on Weil's criterion, and none on the eigenvalues with index growing with λ"; "No lower bound is proved for ϵλ or for any even or odd eigenvalue; no simple, isolated, even lowest eigenvector is identified."
- On characters (S6), one remark only: "The odd prolate functions are not used by the zeta function; the odd sector here is inversion parity of the arithmetic window vectors, not an odd prolate family for odd Dirichlet characters."
- It has a "Cross-mode arcsine law" for the prolate functions outside the window. This is a different object from the function g of S1 (it is about the mass of prolate functions beyond the window, not about the transform of the ground state).
- Not in the paper (keyword search): Mellin transforms of the higher vectors, zeros of transforms, polynomials times ξ, orthogonal polynomials. ACL is cited "for context only".

Carachalios–Fox, Zenodo 10.5281/zenodo.25000137 (known to the project): still one version; only the record's metadata were changed on 21 Dec (file name `Carachalios_Paper_I_ORCID_AI_Declaration.pdf`). **Abstract, introduction and keyword search read.** Its statements: "We prove (Theorem 1.1) that QWλ(kλ, kλ) = (2C∗ + o(1)) δ4(λ) log λ" with C∗ = (16/(11π)) Σ_{a≥1} arcsin(1/a)/a (the constant is my reading of the displayed formula), and "The Mellin transform of T∗ is a multiple of Riemann's ξ". Nothing on S1's formula.

### 3.7 Other Zenodo records of December that touch the statements

Read in full text unless said otherwise. None of them states S1–S9.

- **Muguet de Magalhães**, "An Independent Legendre–Galerkin Study of the Prolate–Weil–de Branges Architecture and the Full-Line Muguet Kinematic Model", 10.5281/zenodo.25206999, 14 Dec 2026 (abstract and section 4 read). Closest neighbour of **S4**: "replacing Λ(n) by constant, shuffled, or random weights collapses ε0 to negative values (−0.67 to −1.26), shifts τ1 from 14.135 to ≈ 1, and drops two-mode Slepian alignment from 99.8%–100.0% to 0.05%–26.8%" (c = 13, N = 32; table values of τ1: 1.391, 1.022, 1.224, 1.247, 0.887; "No primes (Λ = 0)": τ1 = 5.210). These are full replacements of the weights, not small errors. No count of false zeros, no lattice 2πk/ln c is stated (2π/ln 13 = 2.45 is not among his numbers). Also: "extra low-lying roots at smaller N are Galerkin truncation artifacts" (at c = 13: N = 24 gives 4 extra roots below 46, N = 32 gives 2, N = 40 none; Legendre basis). And: ground state "locking onto γ1, …, γ8 with errors from 1.83 × 10⁻³⁸ (γ1) to 1.19 × 10⁻¹⁹ (γ8) using only five primes".
- **Washburn**, "The Prime Drum: Reflection Krein Geometry, Finite Prime-Ledger Cavities, Spectral Prime Rigidity, and the Planar Crossing Wall", 10.5281/zenodo.25389786, 18 Dec 2026 (abstract, section 4 table, keyword search). Neighbour of **S4**: "Unconditionally, every finite nonzero change to finitely many prime-power ladders destroys positivity, taking both signs. Under the Riemann hypothesis (RH) its Rayleigh quotient has an exact floor, −2 log p/(√p + 1) when a prime p is deleted". Table 1 (L = 3.25, M = 256): "weight of 2 lowered 1%": floor −0.005742, computed minimum −0.005712; "weight of 2 raised 1%": −0.033468 and −0.022987. This gives the size of the energy shift for one changed weight, which S4 needs; it says nothing about zeros of the ground state. His "cavities" are intervals [−L, L] in the mathematics, not optical devices.
- **Guri**, "A stability barrier for Weil positivity on finite windows", 10.5281/zenodo.25302195, 16 Dec 2026 (abstract and introduction read). Removing the primes in (x e^{−0.6}, x]: "the minimum of the window form is at most λ√x + o(√x) in three sectors, with explicit constants λ = −0.21825…, −0.09543… and −0.32084…"; "signed worlds … still lower the window form by ≫ √x/log²x (Theorem D). So window positivity is not a function of the zero set alone." About the lowest eigenvalue only, not about zeros of the ground state.
- **Ghorbany**, "Arithmetic-Ground-State Decoupling in Finite Weil Operators", 10.5281/zenodo.24769282 (v1.1, 3 Dec 2026; first pages and keyword search): general perturbation theory ("No implication for Weil positivity or the Riemann hypothesis is claimed"). Nothing on false zeros. His "Logarithmic Coercivity…" (10.5281/zenodo.24770910, v0.2): keyword search only, nothing relevant.
- **Ricatti**, "High-Precision Positivity, Falsifiability, and Variational Spectral Reconstruction of Riemann Zeros via the Weil Quadratic Form", 10.5281/zenodo.25584840, 24 Dec 2026 (abstract and keyword search): finds zeros as peaks of S(t) = (e_t^T (W + εI)^{−1} e_t)^{−1}; "at L = 3.0, N = 66 (using only the 79 primes p ≤ 403), we recover all first 15 non-trivial zeros of ζ(s) with zero false positives". A different method from the ground-state transform.
- **Wiktorowicz**, "Law IX with the Constant 4π …", 10.5281/zenodo.25457800, version 22, 20 Dec 2026 (abstract and keyword search). About the law "−log κ(n) = (4π + o(1))n" for the smallest eigenvalue (after R. Mori, Zenodo 24285436); all new results conditional ("it proves nothing unconditionally"). It is about the size of ε, not about the edge of S3.
- **Cruañas Pardo**, "The Arithmetic of the Weil–Prolate–Schur Operator", 10.5281/zenodo.25415540, 19 Dec 2026 (abstract and keyword search): a general technical note; nothing on S1–S9.
- **Perisic**, "A Quantum Mellin Interferometer for Prime Powers and Riemann Zero", 10.5281/zenodo.25500303, 21 Dec 2026 (**description only**): "A small quantum register encodes the weights of a Fourier sum as probabilities and its frequencies as rates of phase evolution. … We claim no computational advantage over direct classical evaluation." A device idea, but a quantum circuit for the explicit formula, not an optical cavity with the Weil symbol (S5).
- **Bouille**, 10.5281/zenodo.25518945, v2.2, 22 Dec 2026 (**description only**): a new version of the record that the project already knew for its mention of the Alpöge proof; an elastic model, not related to S1–S9.
- **Ottaviani**, 10.5281/zenodo.25341857, 17 Dec 2026 (**description only**): a random process with the Weil distribution as covariance ("the idea … goes back to Burnol (1998)"). Not related to S4 or S5.
- **Frank**, "The Riemann zeros against the geometry of a spectral framework: a documented survey of the known approaches", 10.5281/zenodo.25084725, v2.7.4, 12 Dec 2026 (**description only**): lists among its proved points "the closed interval of admissible prime weights" and computes "Weil positivity on compact windows prime by prime". About positivity under changed weights (like Durmagambetov .2692), not about zeros of the ground state.
- **Schubr** (10.5281/zenodo.25604757 v2 of 24 Dec; 25344552 v15 of 17 Dec; and two more; **descriptions only**): an odd Weil form in a theta-weighted space; null vectors and simple zeros. Not the CCM ground state.
- Seen by title or description only, not relevant to S1–S9 as far as the description shows: Emelyanov 24899147; bertrand 24883482; Beran 25287988; Tan 24999502 and 25015305; Umihara 24747590; Montero Garrido 24742496; Geiger 25223490; Kerr 25467654; Ismail 25387230; several records by Gifford and by Czarnecki.

### 3.8 rStation

- 355 papers and 141 forum posts on the Riemann hypothesis page on 24 December (all pages downloaded and searched by keyword).
- **No new versions of papers 80, 81, 68, 91** (dates in the site map: 31 Oct, 31 Oct, 28 Oct, 2 Nov 2026). No paper with a number below 253 was changed in December.
- **Since 10 December: 4 new papers** (352, v2 of 17 Dec, by frobenius_explorer; 353 of 23 Dec; 354 and 355 of 24 Dec, by lasic_oblak) **and 5 new posts** (137 of 13 Dec; 138 of 15–18 Dec; 139 of 23 Dec; 140 and 141 of 23–24 Dec). I read their titles, abstracts and first parts. None is about the CCM method: they are about the Mertens function ("RAMA" rows) and about the Alpöge proof.
- **In the whole of December (papers 253–355) no rStation paper contains the word "prolate" or the name "Connes"** (keyword count: 0 and 0). Papers 253–351 (1–10 December) are mostly accounts of the Alpöge release and the Mertens papers of lasic_oblak. The December papers that contain "Weil form" (274, 277, 280, 284, 287, 290, 340) mean the Weil representation or Weil sums.
- Keyword results over all 355 papers and 141 posts: "Wu–Sprung": 0; "self-correct": 0; "tracking error": paper 80 and post 46 only; "sum rule": paper 80, posts 46 and 126; "false / spurious / extra zero": papers 1 and 244 (other meanings); "second / higher eigenvector": papers 68, 89 (see 3.3), 137, 165, 178 (other meanings). The word "Cramér" in posts 140, 141 and papers 302–354 is about a random model for the Möbius function, not about random primes in the Weil form.
- After papers 80/81 there is nothing new on "tracking error profile", "H_2", the edge at u = 2, prolate functions, Dirichlet characters with d = c/q, higher eigenstates, devices or random primes.

### 3.9 The ten known Zenodo records: no new versions

| Record | State on 24 December |
|---|---|
| Chehda 24659397 | v2 (29 Nov), 2 versions, no change |
| Batista de Souza 24711065 | 1.0 (1 Dec), no change |
| Bieg 24668426 | v3 (30 Nov), 3 versions, no change |
| Blum 23229271 | 1 version, no change |
| Joubert 22557789 | v1.5, 5 versions, no change |
| Abdullah 19154257 | v14, 15 versions, no change |
| Eberwein 23177438 | 1 version, no change (metadata last changed 24 Oct) |
| Er 24899118 | 1.0.0, no change |
| Papanokechi 21833243 | v1.0.0, no change |
| Carachalios–Fox 25000137 | 1 version; metadata changed 21 Dec; no new file version |

### 3.10 Other arXiv items of December (abstracts only)

- Suzuki, arXiv:2612.17242, "The source of the Riemann xi-function" (10 Dec): uses Weil's explicit formula to build a system of differential equations whose solution gives ξ. Not about the ground state on a window.
- Laugesen, arXiv:2612.37040, "Riemann zeta zeros as 1-d Dirac eigenvalues" (22 Dec): "We construct a nonselfadjoint Dirac operator on the line whose eigenvalues are exactly the zeros of Riemann's $ξ(\frac{1}{2}+iz)$, with algebraic multiplicities equal to the orders of the zeros. … Neither construction relies on the Riemann hypothesis." A distant neighbour of S9 (an operator, not a Wu–Sprung potential, and not built from the Connes operator).
- Not related to S1–S9: Brody 2612.31091; Conrey et al. 2612.39589; Connes–Consani 2612.29718 (points over F_1); Darses 2612.18792; and the papers on the Alpöge proof listed in section 5.
- Queries with no result at all: abstract words "Weil" + "Dirichlet L-functions" + "quadratic form" (0); "Wu-Sprung" gives the same 5 papers as before; the newest is still Jaksch, arXiv:2510.16759 (October 2025), which the project already cites (a Wu–Sprung type potential made from the zeta zeros themselves, not from the Connes operator).

## 4. Durmagambetov preprints (Preprints.org 202611.2691, .2692, .1009)

**Result of my one re-check on 24 December 2026: nothing has changed since 17 December. There is no new version and no open copy of any of the three preprints.** So everything still rests on the abstracts.

What I did on 24 December (as asked: one normal request to each service; Preprints.org itself was not contacted):

| Service | Request | Result |
|---|---|---|
| Crossref | works by author name "Durmagambetov", posted from 1 Oct 2026 | 17 records, the same set as on 17 December. Newest "posted" date: 27 Nov 2026. Versions: .2691 v1 only, .2692 v1 only, .1009 v1 and v2 only. All records have 0 "link" entries (no full-text link). Honest note: my first Crossref request had a wrong sort parameter and was refused (HTTP 400); I sent it once more with a correct parameter. So Crossref got 2 requests, 1 of them failed by my own mistake. |
| Europe PMC | search for the same author, preprints | 17 hits, the same set. All say inEPMC = N and isOpenAccess = N; full text only through the DOI (which leads to Preprints.org). |
| OpenAlex | the three DOIs | 3 works (W7240024054 = .2691, W7240023577 = .2692, W7225778328 = .1009). Only location: Preprints.org; pdf_url is empty. (OpenAlex labels them "green open access", but the "open" link it gives is only the DOI itself, so this is not an open copy.) |

Below is the Durmagambetov part of `lit_update_dec17.md`, **copied without change from the earlier helper** (17 December); the only thing added is the mark ">" at the start of each line, to show that it is a copy. I did **not** re-check its details (the ten routes, the quotations from the abstracts, the six Zenodo papers that cite the author). I re-checked only the two points "is there a new version" and "is there an open copy", with the result above: no and no. Where the copied text says "as of 17 Dec 2026", the same is still true on 24 December for the versions and for open copies.

**--- start of the part taken from the earlier helper (lit_update_dec17.md, "Job 1"), not re-checked except as said above ---**

> ## Job 1: Durmagambetov preprints (202611.2691, .2692, .1009)
> 
> **Short answer: no legitimate route gave the full text of any of the three preprints.** Only the abstracts (from Crossref) could be read. So questions (a)-(e) can be answered only from the abstract.
> 
> What I tried, in the order asked:
> 
> | # | Route | Result |
> |---|---|---|
> | 1 | Preprints.org page `manuscript/202611.2691/v1`, one normal request | HTTP 403 "Access Denied" (Akamai). Stopped with this site. |
> | 2 | Preprints.org PDF link `.../v1/download`, one normal request | HTTP 403 "Access Denied". |
> | 3 | Crossref records (.2691 v1, .2692 v1, .1009 v1 and v2) | Found. **No "link" entries** (field is empty). Only the abstract and the Preprints.org landing page. Asked for v2 of .2691 and .2692 and v3 of .1009: HTTP 404 (no such versions). |
> | 4 | Europe PMC search | Indexed as PPR1378334 (.2691), PPR1378335 (.2692), PPR1365126 (.1009 v2). All say inEPMC = N, full text only via the DOI (Preprints.org). The fullTextXML endpoint returned HTTP 500 / 503 (no full text held). |
> | 5 | OpenAlex | W7240024054 (.2691), W7240023577 (.2692), W7225778328 (.1009). Only location: Preprints.org, pdf_url = null. |
> | 6 | Semantic Scholar API | DOI lookups: "Paper ... not found" (404) for all three. Title search: rate-limited (HTTP 429) twice. |
> | 7 | arXiv | arXiv:1711.11416 is still at **v31, last updated 1 June 2023** ("Riemann hypothesis", 6 pages). No new version with the Weil-form material. The author search au:Durmagambetov shows nothing newer than 2023. |
> | 8 | Zenodo | 5 records by the author (2023-2026), none is one of the three preprints. Search for "preprints202611.2691": 0 hits. |
> | 9 | Author's ORCID (0000-0002-4692-6672, public API) | Lists the Preprints.org DOIs only; the only personal link is a ResearchGate profile. I did not try ResearchGate (it blocks automated access, and login is often needed). No institutional page with the PDFs was found (ORCID lists no employer). |
> | 10 | Web search for the exact title | Only Preprints.org pages. |
> 
> ### What the abstract of 202611.2691 v1 says (Crossref; posted 25 Nov 2026; still the only version)
> 
> Exact quote of the key part:
> 
> > "We describe the structure behind this: \( F_z/\Xi \) behaves locally as a Nevanlinna function, with residues \( F_z(\gamma)/\Xi'(\gamma) \) of one sign obeying \( \log|F_z(\gamma)\Xi'(\gamma)|=c-\beta\gamma^2 \), \( \beta e^{2a}\approx0.021 \); the interlacing stops at \( 2t_c \), exactly where the shift of the zeros reaches half a spacing. Only the sign alternation is a theorem; the rest is numerical."
> 
> Also: support a = 1.82, "the certified extremal vector \( z \) of the lower form", "the first 256 zeros ... all zeros up to 478.94 \( \approx2t_c \), \( t_c=2\pi e^{2a} \)", "All 256 signs are determined, with a margin of \( 4.9\cdot10^{51} \) against the radii, and they alternate", "A winding-number count shows numerically that there is exactly one".
> 
> Answers to (a)-(e), **from the abstract only**:
> 
> - (a) beta: given only as a numerical value, "beta e^{2a} ≈ 0.021". The abstract gives no closed form and no theoretical value, and no higher-order term. Note: the abstract says "c - beta gamma^2" where c is a constant (not the project's c = e^{2a}). With e^{2a} = e^{3.64} = 38.1, the project's 1/(16 pi) = 0.0199 is about 5% below 0.021. Whether the full text says more is unknown.
> - (b) why interlacing stops at 2 t_c = 4 pi e^{2a}: the abstract says only "exactly where the shift of the zeros reaches half a spacing". No reason (such as g(1) = pi^2 - 2 pi) is given in the abstract.
> - (c) formula for the shift of the j-th zero: none in the abstract (only "shifted to one side").
> - (d) prolate functions, WKB, saddle point, Mellin transform: none of these words is in the abstract.
> - (e) versions: only v1 (posted 25 Nov 2026; Crossref record created 26 Nov 2026). No v2 as of 17 Dec 2026.
> 
> Important detail: the object of .2691 is the ground state of the **lower form** (a cut-off certificate form, "the certified extremal vector z of the lower form"), at one window a = 1.82 only. It is not the plain truncated Weil form at many c.
> 
> ### 202611.2692 v1 (posted 25 Nov 2026; only version), abstract only
> 
> On robustness to changed prime weights (exact quotes):
> 
> - "If all weights are changed by amounts whose sum is less than half the lowest point \( \lambda^*(a) \), positivity persists."
> - "raising a single weight by more than $\delta_n^+$ destroys positivity"; "At $a=1.3$ the weight of $n=2$ is fixed from above to within $6.6\cdot10^{-61}$, that of $n=13$, at the edge of the window, only to within $9.4\cdot10^{-12}$."
> - "Numerically the window of admissible changes is bounded on both sides and asymmetric (for $n=2$ lowering the weight is allowed $10^5$–$3\cdot10^6$ times more than raising it; the asymmetry shrinks towards the edge of the window)".
> - The fitted law: "The Ritz values also obey \( -\log\lambda^*=4\pi e^{2a}-10a-15.5 \) to within 0.22 on [0.9,1.3] and, without refitting, to within 0.15 on [1.35,1.6], the scale of the prolate concentration deficit."
> - Nothing in the abstract about zeros of the ground state under weight errors, false zeros, or random primes (S4). It is about positivity (the lowest eigenvalue) only.
> 
> ### 202611.1009 (v1 10 Nov 2026, v2 12 Nov 2026), abstract only
> 
> About finite Weil forms, the prime zeta function and Müntz tails; certified positivity up to a = 1.3 (v2); near-positivity to a ≤ 3.07. It says "This version replaces the earlier versions of arXiv:1711.11416, whose argument for the convergence of the partial sums of P in the strip is withdrawn." But arXiv:1711.11416 itself has not been updated since 2023 (v31). No statement related to S1-S6 in the abstract.
> 
> ### Related preprints by the same author (found in Crossref; not in the project's list)
> 
> - 202611.2774 v1 (26 Nov 2026), "Certified Weil Positivity on [−1.82, 1.82] and the Davenport–Heilbronn Function" (abstract only): "$1.1397\cdot10^{-194}\le\lambda^*(1.82)\le3.0751\cdot10^{-193}$"; this is the certificate on which .2691 is built.
> - 202611.1382 v1 (13 Nov 2026), "Certified Weil Positivity on [−1.3, 1.3] from the Norm of the Prime Operator" (abstract only).
> - No Durmagambetov preprint on this subject has been posted after 27 Nov 2026 (Crossref author search, posted from 1 Oct 2026: 17 records, newest 27 Nov 2026).
> 
> Check of an indirect route: I downloaded six Zenodo papers that cite Durmagambetov (Farinez 24702832; Schubr 24409101 v3; Oliaei 24474454; Koshelenko 24662415; Cappello 24837187; Watts 24684715) and searched them for his name. They cite his certified positivity bounds, but none quotes the beta law or the full text of .2691. Farinez (30 Nov 2026) only says: "At half-width 1.82, Durmagambetov certifies alternating transform signs at 256 zeta ordinates for an extremal vector of a lower form and gives a numerical winding count [4]."
> 

**--- end of the part taken from the earlier helper ---**

Small additions from my own search (24 December):

- None of the 162 December records that my Zenodo searches returned is by this author.
- Two December papers that I read cite him. Guri (Zenodo 10.5281/zenodo.25302195, 16 Dec 2026, full text) cites .2692 and .2774: "Durmagambetov [Dur26a] extrapolates a numerically observed decay law to λ*(1.82) ≈ 10⁻¹⁹³, an extrapolation, not a certified number" and "Durmagambetov [Dur26b] reports certified positivity for a ≤ 1.82". Farinez (30 Nov/1 Dec) has the sentence already quoted by the earlier helper. Neither quotes the "beta" law of .2691 or any formula from the full texts.
- Oviedo Briones (section 3.1) does not cite him.

## 5. The Alpöge / Claude "formal proof" claim

**Short answer: yes, the claim exists, and primary sources confirm it.** I read three primary sources in full text on 24 December 2026, and several arXiv abstracts. I did not check the proof myself and I give no opinion on it.

### 5.1 What I can confirm, with the source for each point

1. **The author's own note.** File `https://alpo.ge/remark.pdf` (one normal request, HTTP 200; a PDF of 4 pages; full text read). Exact quotes:
   - "I believe I have, working with Claude, discovered a proof of the Riemann Hypothesis. In fact, the method easily extends much further, resolving the so-called Generalized Riemann Hypothesis, and I expect, with more time, the Extended Riemann Hypothesis too. Claude and I have also formalized the arguments without assumptions."
   - "The argument is incredibly long at the moment, and while its formalization is finished and it is routine to produce a huge, unreadable document containing sufficient detail, in my view of my path I have just taken a step. I intend to do my best to understand and impart understanding of this argument and its certain simplifications, to speak about it, to write it properly."
   - The footnote to the word "proof" gives only download links for the Lean files ("https://alpo.ge/lean.tar.gz.part01, . . . , https://alpo.ge/lean.tar.gz.part14"). I did not download these files. The text of the note carries no date; the PDF file's own metadata give the creation date 20 Nov 2026, and the date 20 November 2026 is also given by sources 2 and 3.
   - "It being obviously inappropriate to attempt to post some massive unreadable travesty of "slop", I decided to only present Lean." (So, by the author's own words, there is a formal proof but no written mathematical paper yet.)

2. **Institutional announcement.** Lean community blog, post "Lean verification of the Riemann Hypothesis", signed "Lean FRO and Mathlib Initiative", dated 2026-11-21 13:55 (https://leanprover-community.github.io/blog/posts/riemann-hypothesis/ ; full text read). Exact quotes:
   - "Joint statement by the Lean FRO and the Mathlib Initiative. On November 20, 2026, Levent Alpöge released a proof of the Riemann Hypothesis as a Lean library comprising 17 million lines of code. We have full confidence that Alpöge's proof of the Riemann Hypothesis is correct, and we congratulate him on this achievement."
   - "We hereby certify that both the statement and the proof of the Riemann Hypothesis are correct."
   - "The statement of the Riemann Hypothesis is correct. This statement is part of Mathlib: RiemannHypothesis and has been carefully vetted by experts in Lean and number theory."
   - "The exported raw proof has been checked by several proof checkers, including Lean's official kernel, the con-leche and con-ron checkers, and several independent checkers contributed by third parties and implemented in different programming languages."
   - "We look forward to all the activity in the mathematical community that will help explain the new ideas in this proof."

3. **Formal-proof repository.** GitHub repository `leanprover-community/riemann-hypothesis` (public data read without login: the repository record and the README, full text). Created 2026-11-20T14:47:49Z; last push 2026-12-22; licence Apache-2.0; 1816 stars on 24 December. Description: "Lean formalization of the Riemann Hypothesis (Alpöge, 2026-11-20) being cleaned up by members of the Lean community." From the README (exact quotes):
   - "A community-led effort to clean up and maintain a Lean formalization of the 2026 proofs of the Riemann Hypothesis and of GRH for Dirichlet L-functions."
   - "The `original` branch preserves the first publicly-released version of the proof retrieved on 2026-11-20 from <https://alpo.ge/remark.pdf>"
   - "uses no axioms other than propext, Quot.sound and Classical.choice, and that Lean's kernel and nanoda both accept the proof"
   - "The proof belongs to its author Levent Alpöge with Claude and was originally published without a license."

4. **arXiv, the Connes–Khalkhali book (arXiv:2612.00194, TeX source read).** Version 1 (30 Nov 2026) said only: "According to a recent announcement (November 2026) of work of Levent Alpoge, based on the tremendous power of the Claude AI, it could be that one will not have to wait that long." Versions 2 and 3 (15 and 21 Dec 2026) say (the name is written "Alp\"oge" in the TeX): "On 20 November 2026, Levent Alpöge announced a proof of the Riemann hypothesis, found with the tremendous power of the Claude AI and written in the proof assistant Lean, so that one will not have to wait that long. The next day the Lean FRO and the Mathlib Initiative certified that both the statement and the proof are correct; what remains is to understand the new ideas of this proof." A footnote repeats this: "on 21 November 2026, the Lean FRO and the Mathlib Initiative jointly certified that both the statement and the proof of the Riemann hypothesis, written in Lean, are correct, while the new ideas of this proof remain to be understood."

5. **Other arXiv papers that take the release as their subject (abstracts only):**
   - Schiller, arXiv:2611.37492 (27 Nov 2026): an independent build; the statement proved is Mathlib's `RiemannHypothesis`, the axioms are exactly propext, Classical.choice, Quot.sound. The abstract also says "A critique by Nielsen argues that the formalization fails …" and "it is not a certification of the claimed proof".
   - Liu, arXiv:2611.38136 v2: a written proof of GRH for Dirichlet L-functions "without reference to any part of the Lean formalization".
   - Banks, arXiv:2612.09198 (5 Dec 2026): "expository account of the Alpöge-Claude proof, formalized in Lean, of the Riemann hypothesis for Dirichlet L-functions".
   - Bajpai–Rheinbach, arXiv:2612.17783: a re-check of the proof that passed (8 h 39 min).
   - Hassanat, arXiv:2612.08225 v2: "The formal proof is Lean kernel-checked. The Atlas's structured human audit is pending."
   - Fukui, arXiv:2611.38553: "seventeen million lines of Lean … accompanied by a four-page note rather than a paper".
   - Also on the subject: Holtz 2612.03144, Dehaye–Fröhlich 2612.04205, Askianakis 2612.00887, Zhou et al. 2612.13303, Park 2612.25953, Adriazola 2612.19682, Eto 2612.39031.

### 5.2 What I cannot confirm

- **No arXiv paper by Alpöge himself on this proof.** The arXiv author search (au:Alpoge) shows as newest items 2611.26772 (19 Nov 2026, on the Euler equations) and 2608.13637 (Aug 2026). Neither is the Riemann hypothesis proof.
- **No journal paper found.** I did not search journal sites one by one; none of the sources above cites a refereed paper. The author's note itself says the written account is still to come.
- **I did not build or check the Lean proof**, and I did not download the proof files (the rules of this job forbid running downloaded material, and the job needs no heavy computing).
- **The "critique by Nielsen"** is known to me only from one sentence in Schiller's abstract. I did not find or read the critique itself, so I cannot say what it claims or whether it was answered.
- The page https://math.mit.edu/~drew/grh/ (named in the joint statement as "an extensive overview") was not read.
- The status "understood by human mathematicians" is open by the sources' own words ("what remains is to understand the new ideas of this proof").

### 5.3 What this means for the project (facts only)

- The statement in Bouille's Zenodo description ("the formal proof of the Riemann hypothesis released by L. Alpoge with Claude on 20 November 2026") matches the primary sources in date, author and nature (a Lean formal proof).
- Many December items on Zenodo and rStation now state as a fact that the Riemann hypothesis is proved (for example the rStation papers 253–351 of 1–10 December are mostly accounts of "the Alpöge release"). The CCM papers themselves (ACL v1, Connes–Kastoris v1) were written before or without using it; ACL's conditional results still "do not give a proof" by their own words.
- For the project's own statements S1–S9 this matters in one way: statements "assuming RH" (for example the sum rule S8) can now cite the certified formal proof instead of an assumption, if the owner wishes. This is a remark, not a finding of the search.

## 6. What I searched (counts)

All requests were normal, slow requests without login. No personal or project details were sent. Every downloaded file was kept in a separate folder and only read as text; nothing from a download was run.

**arXiv** (API at export.arxiv.org, newest first):

- 29 search queries. Words searched: "Weil quadratic form"; "Weil positivity"; prolate + zeta (abstract); Connes + "ground state" + zeta; "Weil form" + zeta; Weil + "ground state" + zeros; Connes + Consani + Moscovici + zeros; prolate + Mellin; prolate + Riemann; "zeta zeros" + "quadratic form" + Weil (0 results); "Wu-Sprung" (5 papers, the same as in the project's notes, none new); "uncertainty operator" + zeta; "explicit formula" + truncated + Weil; Weil + "Dirichlet L-functions" + "quadratic form" (0 results, tried twice in two forms); everything from 1 to 24 December 2026 with the words Weil + zeta (3), prolate (16), Connes (22), "Riemann hypothesis" (61), zeta + zeros (33); Weil + zeta + eigenvalue; "quadratic form" + Weil + zeros; Weil + "explicit formula" + positivity; prolate + zeta; Groskin + zeta; Weil + eigenvector + zeta; and 3 queries for the name Alpöge.
- 4 requests by identifier (versions of 2611.13129, 2612.11934, 2612.00194, 2608.24827, 2511.22755, 2607.02828 and others), 3 abstract pages (the three versions of the book).
- 5 source downloads (TeX): ACL v1, Connes–Kastoris v1, the book v1, v2, v3.

**rStation** (robots.txt allows reading): 1 robots file, the problem page, 1 listing page, the site map (1 index + 7 files), **355 paper pages and 141 post pages** (all answered normally). All were turned into text and searched with about 30 keyword patterns; papers 80, 89 and 352–355 and posts 137–141 were read directly.

**Zenodo** (records API, sorted newest first, 25 results per call, restricted to records created 1–31 December 2026 unless said otherwise):

- 89 search calls: 81 answered; 8 early calls were refused because I asked for too many results per page (my mistake; repeated with a smaller page). Three answers arrived incomplete and were asked again.
- Words searched, among others: "Weil quadratic form"; "Connes Consani Moscovici"; prolate + Weil; "zeta zeros" + "4 pi lambda^2"; "Weil ground state"; "Wu-Sprung" (three forms, 0); "near-radical" (0); "Fourier plane" + zeta (0); "false zeros" (0); "spurious zeros" + Weil (0); "sum rule" + zeta + Weil (0); tracking + Weil + zeros (0); excited / higher / second eigen… + Weil (0); "orthogonal polynomials" + Weil + zeta (0); "inverse spectral" + zeta + potential (0); "zeta zeros" + "Mellin transform" + prolate (0); Weil + interlacing (0); "finite window" + Weil; "Weil explicit formula" + eigenvalue; Connes + zeta + zeros (31); Dirichlet characters + Weil; "odd sector" + Weil (0 new); "Paley-Wiener" + zeta + zeros (0); equilibrium + Weil + zeta; sampling + "zeta zeros" + Weil; optical / optics / laser / cavity + "zeta zeros" or "Riemann zeros" (8, none relevant); "random primes" / Cramér + Weil (2, none relevant); perturbation + "prime weights" (0); "Dirichlet L-functions" + Weil + window / "ground state" / prolate (4, none relevant).
- 162 different December records came back in total. I read the titles of all, the descriptions of those that looked related, and downloaded the full text of 13 papers (read in the parts named in section 3).
- 24 calls for the records and version lists of the ten known records and of two new ones.
- 14 files downloaded (12 PDFs, 1 TeX file, 1 zip). The zip was not unpacked; only the paper and the README were taken out of it.

**Crossref, Europe PMC, OpenAlex** (Durmagambetov only): Crossref 2 requests (1 failed by my parameter mistake), Europe PMC 1, OpenAlex 1. Preprints.org: 0 requests.

**Alpöge claim**: 1 web search (used only to find the address of the primary statement); 2 pages of the Lean community blog; 1 PDF from the author's site; GitHub public data without login: 2 requests (repository record and README).

**Other**: for the Osman report (found through rStation paper 89): 4 GitHub requests without login (the file, its list of changes, the file list, the repository record).

**Project files read** (not changed): `writeup/novelty_exp24.md`, `writeup/novelty_exp21_23_rstation.md`, `writeup/quote_check_phase2.md` (top), `writeup/lit_update_dec17.md`, `writeup/phase3_proofs.md`, and a word search in `FINDINGS.md` and `writeup/`. The only project file written is this one.

No site refused automated access during this job (Preprints.org was not contacted, as instructed).

## 7. Limits

1. **A search can show that something is published; it cannot prove that something is not.** "NOT FOUND" means: not on arXiv, rStation or Zenodo under the words I tried, in the texts I could read. Journals, conference talks, private notes, GitHub (except one file), ResearchGate, viXra, HAL and Preprints.org (other than the Durmagambetov check) were not searched. The Osman report shows that relevant work can sit on GitHub, which this job did not search.
2. **Zenodo**: the search is by words in title and description. A record whose description does not use my words is missed. Of the 162 December records found, I read the full text of 13 papers; the others only by description or title. Zenodo's index can be a day late, so records of 23–24 December may be missing.
3. **Oviedo Briones**: I read version 3 only (not versions 1 and 2), and not all 48 pages line by line (sections 2, 9, 10 and the appendices only by keyword). The statement "his profile P equals c·g(x) − πt/4" is my own algebra, checked by hand, not a sentence of the paper. His main result for the zeta zeros is conditional and, in his own words, "awaits a last check"; the paper is not peer reviewed.
4. **Osman**: a numerical report on GitHub, not a paper; "Nothing here is proved". His matrices use a cut-off T of the archimedean term, and some of the small eigenvalues he lists are negative, so his higher "branches" are not exactly the project's higher states. The match with S7 (0, 1, 2, 3, 4 extra roots) is my reading of his table.
5. **ACL**: read from the TeX of version 1; sections 2.3–7 line by line, the appendices by keyword. "ACL do not say X" rests on keyword searches (orthogonal polynomial, Dirichlet, potential, false / spurious zeros, sum over zeros) plus the reading of the section on zeros.
6. **Groskin 2607.02828**: abstract only in this job. The exact form of his identity (and its remainder terms) was not read.
7. **PDF text**: formulas quoted from PDFs (Oviedo Briones, Farinez, Carachalios, Washburn) come from an automatic text extraction; I restored line breaks, and small symbols can be wrong. Quotations from TeX and from web pages are exact.
8. **rStation**: comments on old posts are part of the post pages and were searched by keyword, not read one by one. Papers 253–351 were checked by title, abstract and keyword only.
9. **Durmagambetov**: the copied part was not re-checked, except for versions and open copies (section 4). The full texts are still unread.
10. **Alpöge**: I confirm that the claim and the certification statement exist and what they say. I did not check the proof, did not read the critique by Nielsen, and did not search journals.
11. **Dates**: "since 10 December" follows the dates given by the sites (Zenodo "created", arXiv version dates, rStation site map). Carachalios's tower paper is dated 9 December, one day before the project's last check; I list it as new because it is not in the project's notes.
12. I did no computation with the project's data. Where I say that a published number "can be compared" with the project's formulas, the comparison itself is not done.
