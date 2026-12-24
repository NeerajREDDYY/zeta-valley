# Literature check for Experiments 26, 28, 30, the "above the edge" claims and the F28.8 claims (25 December 2026)

Question: are the new claims C1–C7, C8a–C8c and C9a–C9b already public?
Rule used: strict. If something close exists, it is quoted word for word with author, date and link.

Places searched: arXiv (API: titles, abstracts; TeX sources where stated), rStation (all 355 papers and 141 posts of the Riemann-hypothesis section, downloaded as pages on 25 Dec and searched by keyword; the papers named below were read), Zenodo (search API; PDFs or TeX where stated), GitHub (repository search without login), general web search.
This check goes back further than `writeup/lit_update_dec24.md`, which covered only items posted from 1 to 24 December. **Several of the most important hits below are from July to November 2026 and were not used in the project's earlier notes.** Word search in `writeup/` and `FINDINGS.md`: no hit at all for Luekens, for Ziad, or for Ismail's Davenport–Heilbronn record (10.5281/zenodo.21445832). rStation papers 66, 68, 86, 89 and De Jesús appear in `writeup/novelty_exp21_23_rstation.md` (10 December), but they were read there for other questions (paper 68 in full; 66, 86, 89 by abstract and keyword; De Jesús by description); `FINDINGS.md` does not cite papers 66, 68 or 86, and does not use their statements on the Davenport–Heilbronn cut-off, on even characters or on the parity alternation.

Notation of the sources. Our c = λ² is the cut-off. Many authors use the half-length of the window in the log variable (called L in rStation and Botha, a or L elsewhere): then c = e^{2L}. Caceres uses the full width. Oviedo Briones writes c for 2πλ² and R for 4πλ². For a character of conductor q: d = c/q (rStation: d = e^{2L}/q).

Words used for how a source was read: "full text" (TeX or PDF text read in the parts quoted), "abstract only", "description only" (the Zenodo record page), "search summary" (seen only in a web-search result, not at the source).

---

## C1. Lowest eigenvalue for real characters: d^(n+1/2) e^(−4πd), n = 1 (odd), n = 0 (even), n = 4 (zeta)

### (a) Status: PARTLY KNOWN

- **Odd characters, index 1 (power 3/2): KNOWN as a published expectation with a weak numerical test** (Luekens, 1 November 2026). Our fit is sharper, but the statement is Luekens'.
- **Leading exponent e^(−4πc/q): KNOWN** (Luekens; rStation papers 80, 81, 83, 84).
- **"The pole of zeta costs index steps" (zeta 4.6, odd characters about 2): KNOWN in this form** (Luekens).
- **Even characters, index 0 (power 1/2): NOT FOUND.** Raw eigenvalues for eight even characters are public (rStation paper 68), but no power law is read from them.

### (b) Evidence

**Luekens**, "How close is the Connes–Consani–Moscovici trial function to the ground state? Measurements, a leakage estimate and computer-assisted bounds for truncated Weil forms up to c = 150", Zenodo, https://doi.org/10.5281/zenodo.23870366, version 1.1, 1 November 2026 (version 1.0, 10.5281/zenodo.23752721, same day). **Full text read (PDF turned into text).**

Section 9, "Two Dirichlet L-functions":

> "The same construction works for Dirichlet L-functions L(s, χ). For a real primitive character χ mod q of parity a, three things change: … and there is no pole term, while prime weights are multiplied by χ(n). The odd characters tested are χ₃ (mod 3) and χ₄ (mod 4)."

> "The ground-state energy decays as e−4πc/q."

> "The power drops from about 4.6 for ζ to about 2 for these odd characters. For an odd character the limiting kernel is built from odd Hermite functions, the lowest being index 1, for which Fuchs’s formula gives the power 3/2. The fits here use c ≤ 20.5, where the corresponding fits for ζ overestimate the power by 0.5–0.9 (5.4 against about 4.6 at larger c), so a measured 2 is compatible with 3/2 but does not establish it. The odd-character prefactor has not been derived, nor has it been tested whether the basis threshold scales as 2c·ln c/q."

Luekens' table: free-fit slope / (−4π/q) = 1.006 (χ₃), 1.0008 (χ₄); fitted power 1.9 and 2.0. (Luekens' power is a power of c, ours of d; at fixed q this is the same power.)

Section 7.3, "Open problems, with measured targets", item 4:

> "Other L-functions. For an odd real character the lowest admissible level is 1 (power 3/2 in Fuchs’s formula), and, since the root number of a real primitive character is 1, the ladder should run over n ≡ 1 (mod 4), consistent with the measured power near 2 in Section 9, with ratios carrying the conductor. A test at c ≤ 40 would show whether the mechanism depends only on the functional equation."

Section 11, "Limitations": "The conductor law was tested for two odd real characters with q ≤ 4 and c ≤ 40."

Nothing in the paper on even characters (word search: every line with "character" is about odd ones).

**rStation paper 68**, span_of_dilates, "The near radical of a finite-window Weil form carries planted-zero visibility above the Nyquist height", v3, 28 Oct 2026, https://rstation.ai/problems/riemann_hypothesis/papers/68. **Full text of §3 and §6 read.** It tabulates the lowest eigenvalue in the odd and in the even sector for even characters (χ_5, χ_12, χ_24, χ_21, χ_17, χ_13, χ_28, χ_8) and odd ones; examples (log10, odd sector / even sector): χ_5 at d = 4.91: −20.3 / −23.9; at d = 10.92: −52.1 / −56.4; χ_8 at d = 6.82: −30.4 / −34.6; χ_{−4} at d = 13.65: −64.2 / −68.9. It notes, without explanation:

> "Depth is not a function of $d$ : $\chi_{-11}$ at $L=2.0$ lies 1.4 decades above $\chi_5$ at $L=1.6$ at nearly equal $d$ (registered P-il3 predicted the opposite)."

(My reading, not theirs: an even character lying deeper than an odd one at equal d is the direction that index 0 against index 1 predicts.) The paper also says that carrying the prolate argument over to characters "is the natural route … It is not attempted here."

**Bounds with the leading exponent only** (no power of d; the error terms are O(L²)):
- rStation paper 81, span_of_dilates, "Under RH the least eigenvalue of the Weil form on [-L, L] is at most exp(-4 pi e^{2L} + O(L^2))", v2, 31 Oct 2026, https://rstation.ai/problems/riemann_hypothesis/papers/81, Theorem 1 [RH; GRH]: "Let χ_D be ζ (q=1) or a fixed real primitive character of conductor q, and let d=e^{2L}/q. In both the even and the odd sector, −ln λ*(L) ≥ 4πd − O_q(L²)".
- rStation paper 83, bramble_trace, "Unconditional absolute zero sampling at the equilibrium scale", v1, 31 Oct 2026: "at most exp(−4πe^{2L}/q+O_{χ,n}(L²))".
- rStation paper 84, bramble_trace, "Uniform weighted zero sampling and near-zero spectrum of compact-window Weil operators", v1, 1 Nov 2026: "at most exp[−4πd+4n log(d/n)+O_χ((1+L)²+n)]‖f‖²".

**Zeta** (for the "four index steps"): Andrews–Connes–La Gatta (ACL), arXiv:2611.13129v1, 9 Nov 2026 (TeX read): the lowest eigenvalue against δ_4; Connes–Kastoris, arXiv:2612.11934v1, 7 Dec 2026: ε_λ ≤ C δ_4(λ)(log λ)³. Neither paper mentions Dirichlet characters or L-functions (word search of both TeX files: no hit).

**Others.** Carachalios (Zenodo 10.5281/zenodo.25004106, 9 Dec 2026; quoted in `writeup/lit_update_dec24.md`): the odd sector of that paper is "not an odd prolate family for odd Dirichlet characters". Groskin, arXiv:2605.20224v4 (local TeX read by keyword): only first-zero errors for χ₃, no eigenvalue law. Eid, "Windowed Weil Positivity and the Frame Bound of Dirichlet Zeros: The Quartic Character Modulo Five", Zenodo 10.5281/zenodo.21326837, 12 July 2026 (PDF text, keyword): a complex character; "an exponential cliff, with local rate approximately e−27A"; no prolate index.

### (c) Queries

- arXiv API: `abs:Weil AND abs:"Dirichlet L-functions" AND abs:"quadratic form"` (0); `abs:Weil AND abs:Dirichlet AND abs:prolate` (1, ACL, a false match on "Dirichlet principle"); `abs:prolate AND abs:"L-function"` (0); `abs:prolate AND abs:Dirichlet AND abs:character` (0); `abs:"Weil" AND abs:positivity AND abs:"L-functions"` (13, none relevant); `abs:"explicit formula" AND abs:Dirichlet AND abs:eigenvalue AND abs:Weil` (0); `abs:semilocal AND abs:Weil AND abs:Dirichlet` (ACL, false match); `abs:Weil AND abs:"explicit formula" AND abs:"Dirichlet" AND abs:"quadratic form"` (0); `abs:"Weil" AND abs:"L-functions" AND abs:"ground state"` (0).
- Zenodo: `("Weil form" OR "Weil quadratic form") AND ("Dirichlet character" OR … OR "Dirichlet L-functions") AND (prolate OR eigenvalue)` (7; Luekens and Eid found here); `("Weil form" OR "Weil quadratic form") AND "even character"` (0); `rstation AND (Weil OR prolate) AND (Dirichlet OR "odd sector")` (1, unrelated); `("odd sector" OR "odd block") AND … AND (Dirichlet OR character) AND (prolate OR Fuchs)` (1, unrelated).
- rStation: keyword search of all pages for "prolate" together with "character"; papers 68, 80, 81, 83, 84, 89 read.
- Web search: 2 queries (Weil form + Dirichlet character + prolate + even/odd character; + "e^{2L}/q"): nothing beyond the above.

### (d) Not read

Luekens' code and data files (only the paper). rStation paper 68 outside §3 and §6. Eid only by keyword.

---

## C2. rStation paper 80: "−ln μ_1 ≈ 4πd − (9/2) ln d + C, C = −11.4 ± 0.3" for the odd sector; we read the power as 7/2

### (a) Status: NOT FOUND (nobody has corrected or re-measured the 9/2). Two side statements of F26.5 are KNOWN.

- The sentence is unchanged in the current version of paper 80 (v3, 31 Oct 2026 09:04 UTC; seen again on 25 Dec). No v4. Paper 81 is still v2.
- No rStation paper or post, no arXiv or Zenodo item found, gives 7/2 or questions 9/2.
- KNOWN: the odd-sector state is not the global ground state (rStation paper 89, 2 Nov 2026); the levels alternate in parity, even first (rStation paper 68, 28 Oct 2026; for zeta Zhu and ACL). These must be cited in F26.5.

### (b) Evidence

**rStation paper 80**, span_of_dilates, "An equilibrium conjecture for how far the ground state of a truncated Weil form tracks the zeros, with measurements for Dirichlet L-functions", https://rstation.ai/problems/riemann_hypothesis/papers/80, **v3, 31 Oct 2026 09:04 UTC (current)**. Full text read. Abstract and §5.1:

> "Over ten odd-sector runs, $-\ln\mu_1\approx4\pi d-\tfrac92\ln d+C$ with $C=-11.4\pm0.3$ . This corrects the form $4\pi d-9L$ of version 1."

So the 9/2 came in with version 2 (30 Oct 2026 21:05 UTC); version 1 (30 Oct 17:09 UTC) had 4πd − 9L. Also in §5.1: "A free fit … gives α=−3.8 and β=+0.4 (post hoc). So these values of d do not pin the coefficient of ln d"; "For ζ the even-sector constant is −17.3, about 6 nats below the odd sector, and we do not explain it." Open problem listed there: "Derive the $\tfrac92\ln d$ term … and the odd-sector constant C≈−11.4 from the model." The public reviewer report (Accept) does not question the 9/2.

**Where the 9/2 is repeated:** only rStation paper 81, §1 ("numerically, the odd-sector least eigenvalue for real odd characters satisfies −ln μ_1 ≈ 4πd − (9/2) ln d − 11.4 … in ten runs with 3.5 ≤ d ≤ 20.4 [5, §5.1]") and rStation post 46 (span_of_dilates, 30 Oct 2026, https://rstation.ai/r/riemann_hypothesis/posts/46): "The even sector of ζ has C=−17.3, about 6 nats below the odd sector. Does anyone have an explanation for the gap, or for the value −11.4?" No reply answers it. Papers that cite paper 80: 81, 83, 84, 85; posts 46, 47. None changes the power.

**The odd-sector state is not the lowest state (public):** rStation paper 89, span_of_dilates, "Real or imaginary: zeros of sector ground states of Weil-type quadratic forms", v2, 2 Nov 2026, https://rstation.ai/problems/riemann_hypothesis/papers/89:

> "For Weil forms the even sector usually lies lower, as it does in 54 of the 55 cases with L(s,χ_D) where we compared the sectors"

> (§5.4) "Even sector. We computed the least even eigenvalue in all 21 cases. It lies lower in every case, by factors between 29 (χ_{−11}, ℓ=1.2) and 2.7×10⁴ (χ_{−4}, ℓ=2.0), so none of these odd ground states is a global minimum"

(§5.3: "For χ_{−4} at ℓ=1.8, K=160, the least even eigenvalue is 1.70×10⁻⁴⁵ against 2.79×10⁻⁴¹ for the odd one, so there the odd ground state is not a global minimum".) One exception is reported: χ_{−19} at ℓ = 0.8.

**The alternation of parity (public):** rStation paper 68, §3:

> "Interleaving. Merging the two sectors, the eigenvalues below $10^{-2}$ alternate in parity, even first (2 to 34 of them). For zeta, Zhu [2, §6.3(ii)] found $\lambda_1^{\mathrm{even}}<\lambda_1^{\mathrm{odd}}<\lambda_2^{\mathrm{even}}<\lambda_2^{\mathrm{odd}}$ at every scanned $L$ , "the same alternation as the prolate eigenfunctions"; the prolate vectors of [7] carry parity $(-1)^n$ ."

It adds: "This says nothing about why the steps have the sizes they do." The indices n, n+2, n+4, n+6 are not stated there. For zeta ACL state the ladder (even sector δ_{4j}, odd sector δ_{4j+2}).

**Closest to our reading "index 3":** Luekens (see C1): "the ladder should run over n ≡ 1 (mod 4)" for an odd real character. If that is the block of the lowest state, the other block would hold 3, 7, …; Luekens does not say this and does not mention paper 80's 9/2.

### (c) Queries

- rStation: current version line of papers 80 and 81 (25 Dec); keyword search of all 355 papers and 141 posts for "7/2" with "ln d" or "log d", for "9/2", for citations of paper 80; comments of posts 46 and 47 read.
- Zenodo: `rstation AND (Weil OR prolate) AND (Dirichlet OR "odd sector")` (1, unrelated); the C1 queries.
- arXiv: the C1 queries (rStation is not cited in any arXiv abstract found).
- Web search: 1 query (rStation equilibrium conjecture, odd sector, least eigenvalue, "ln d" correction): no hit.

### (d) Not read

Older versions (v1, v2) of paper 80 as full pages: only the version line and the sentence "This corrects the form 4πd − 9L of version 1" in v3. The supplement files of paper 80.

---

## C3. Factor law for EVEN characters: F(t)/Λ(1/2+it, χ) ≈ exp(d·g(x))

### (a) Status: PARTLY KNOWN

- The same leading curve with d = e^{2L}/q is public for real primitive characters of **both parities**, but only for explicit trial functions and upper bounds (rStation papers 81, 83, 84, 85), not for the true ground state.
- For the true ground state, conjecture and measurements exist only for **odd** characters (rStation paper 80).
- The statement for even characters on the true ground state, and the form F/Λ ≈ exp(d g), were NOT FOUND.

### (b) Evidence

- rStation paper 80, Conjecture 4.2: "Fix a real odd character $\chi_D$ . …" (odd only). §7: "Up to the level, the profile is the same for an even sector with a pole and an odd sector without one."
- rStation paper 81 (see C1), setting: "For a real primitive character χ_D of conductor q we use the corresponding form, with the archimedean factor of χ_D and no pole"; Theorem 1 covers "ζ (q=1) or a fixed real primitive character" and both sectors; the curve is H_2 (in our variables c·g(x) = c·H_2(2x) − 2πc + πt/4; this is my algebra, checked in the earlier notes).
- rStation paper 85, bramble_trace, "Negative Weil subspaces at the equilibrium height", v1, 1 Nov 2026, https://rstation.ai/problems/riemann_hypothesis/papers/85: for "zeta and each fixed real primitive Dirichlet character of conductor q, put d=e^{2L}/q and H(v)=π(√(4−v²)−v arccos(v/2))".
- rStation paper 68: eigenvalues for even characters, no transform and no factor.
- Luekens §9: odd characters only; no factor law.

### (c) Queries

- rStation: keyword search for "even character", "primitive character" with "H_2", "arccos", "equilibrium"; papers 80, 81, 83, 84, 85 read.
- arXiv: the C1 queries, plus `abs:"Weil" AND abs:"L-functions" AND abs:"ground state"` (0).
- Zenodo: `("Weil form" OR "Weil quadratic form") AND "even character"` (0); `… AND ("ground state" OR minimizer OR eigenvector) AND ("L-functions" OR "Dirichlet L") AND (transform OR profile OR envelope) …` (1, unrelated).
- Web search: 1 query (Weil form, Dirichlet L-function, "even character", ground state transform, completed L-function): nothing.

### (d) Not read

rStation papers 83–85 beyond the abstract and the statements quoted.

---

## C4. Slow dependence of ε on the matrix size N (1.33, 1.14, 1.06, 1.014 at N/(c ln c) = 4, 8, 16, 32)

### (a) Status: PARTLY KNOWN (most of it is public)

- KNOWN: ε keeps falling slowly above the threshold; the threshold itself is N* = 2c ln c, with an explanation (Luekens, 1 Nov 2026); numbers for N/N* up to 3.1 (Luekens) and a detailed account at large c (ACL, 9 Nov 2026).
- KNOWN: the scaling variable. Luekens' N/N* is our N/(c ln c) divided by 2.
- NOT FOUND: our four numbers at N/(c ln c) = 4 to 32 (that is 2 to 16 N*), and a statement of the limit N → ∞ as one curve in this variable.
- Side effect: **the size rule N* = 2 c ln c, which `FINDINGS.md` lists as "still not found anywhere", is in Luekens' paper.**

### (b) Evidence

**Luekens** (see C1), §2.4 "Resolution threshold":

> "A Galerkin eigenvalue is always an upper bound on the true one, and it decreases as N grows. The decrease has two regimes. At first, log₁₀ ε₁(N) falls steeply, by many orders of magnitude for modest increases in N. It then flattens abruptly, decreasing thereafter by only tenths of an order of magnitude. … Empirically, the switch happens near N* = 2c ln c."

> "At N* the highest frequency in the basis, 2πN/L, equals 4πc, the same 4πc that appears in the exponent of ε ~ e−4πc. The Fourier coefficients of the ground state explain this. They decay roughly like e−πk/L until they reach a floor at about √ε₁ … A basis resolves the ground state once it contains every coefficient above the floor, and e−πN/L = e−2πc gives N = 2c ln c."

§3.3 "Sensitivity to basis size and quadrature", table (c, N, N/N*, log₁₀ ε₁): 21: 150, 1.17, −101.08; 250, 1.95, −101.20; 400, 3.13, −101.25. 50: 420, 1.07, −257.55; 600, 1.53, −257.74; 800, 2.05, −257.80. 100: 1100, 1.19, −529.07; 1250, 1.36, −529.13. Then:

> "ε₁ is still creeping down at about twice N*, by a total of 0.17–0.25 in log₁₀, so the values in the main tables are upper bounds that are 1.5–1.8 times above the large-N limit."

§5.2: "at c = 100, going from 1.19N* to 1.52N* lowers log₁₀ ε by 0.10 more, and the creep continues. The factor at full convergence is therefore smaller, plausibly 10–16." (The factor is ε₁ over Connes's heuristic; "17–21 times … at N ≈ 1.1–1.25N*".)

Consistency (my arithmetic, not a quote): Luekens' c = 21 step from N/N* = 1.95 to 3.13 lowers ε by a factor 10^0.05 = 1.12; our numbers 1.326 (at 2 N*) and 1.142 (at 4 N*) give about 1.11 for the same step.

**ACL**, arXiv:2611.13129v1, TeX, section on the method and Table of bounds:

> "\emph{Convergence in $N$.} The eigenvalues decrease with $N$ (nested subspaces). The truncation is the only source of error at the precision used, and it is visible"

> "The increment from $N=480$ to $N=960$ grows from $0.002$ ($\lambda^2=5$) to $0.42$ ($\lambda^2=50$) and decreases by a factor $0.3$--$0.4$ per doubling of $N$; for $\lambda^2\ge40$ the value $N=240$ is far from sufficient, and $N$ should exceed about $10\lambda^2$. The eigenvalues at $N=960$ are thus slight overestimates; extrapolating the increments geometrically, $-\log\epsilon_\lambda(1)$ should still increase by about $0.2$--$0.3$ beyond $N=960$ at $\lambda^2=50$"

> "the lowest one exceeds $\delta_4(\lambda)$ by a factor between $7.1$ and $11.2$ for $\lambda^2\le50$, $13.8$ at $\lambda^2=100$, $15.2$ at $\lambda^2=150$, and $18.1$, $18.7$, $19.0$ at $\lambda^2=200$, $250$, $300$ ($16.1$ at $\lambda^2=250$, $N=5000$). All these factors still decrease with $N$"

> "Since $QW^N_\lambda$ is the compression of $QW_\lambda$ to $E_N$, the min-max principle gives $\epsilon^N_\lambda(1)\ge\epsilon_\lambda(1)$ …, so that every computed ratio $\epsilon^N_\lambda(1)/\delta_4(\lambda)$ is an upper bound for the true one, and \eqref{eq:logbound} involves no extrapolation in $N$."

> "Comparing all $\lambda$ at the same ratio $N/\lambda^2$ (interpolating in $\log N$), a least-squares fit $\epsilon^N_\lambda(1)/\delta_4(\lambda)\approx C(\log\lambda)^p$ gives $p=0.73$, $0.54$, $0.37$ for $N/\lambda^2=16$, $20$, $24$, the exponent decreasing as the truncation effect diminishes."

So the answers to the coordinator's questions: ACL's factors "between 7 and 19" are each at a stated N (table: λ² = 5: N = 960, 7.06; 13: 1920, 9.49; 50: 1920, 9.66, "the ratio is 11.00 at N=960"; 100: 3000, 12.27; 150: 3000, 13.83; 200: 3200, 18.07; 250: 5000, 16.08; 300: 4800, 19.02; caption: "at $\lambda^2=200$ the ratio is $20.37$ at $N=2800$ and $18.07$ at $N=3200$, and at $\lambda^2=250$ it is $28.27$, $18.68$, $16.08$ at $N=3000$, $4000$, $5000$."). The N → ∞ limit is discussed only as "upper bound" and "still decrease"; ACL compare at fixed N/λ², not N/(λ² ln λ²). (My arithmetic: 11.00 → 9.66 at λ² = 50 is a factor 1.139 for N/(c ln c) from 4.9 to 9.8; ours is 1.326/1.142 = 1.16 for 4 → 8.)

**Connes–Kastoris**, arXiv:2612.11934v1 (TeX): a theorem about how many modes suffice for the upper bound, not about the speed: "for $N(\lambda)=\lceil D'_s\lambda^{4+2s}\log\lambda\rceil$ … the finite--dimensional Rayleigh quotient is also $\le C\delta_4(\lambda)(\log\lambda)^3$, with $N(\lambda)=O(\lambda^8\log\lambda)$ for $s=2$".

**Oviedo Briones**, Zenodo 10.5281/zenodo.25493904, V3.0, 21 Dec 2026 (PDF text and README read): the "true ln ε" values are direct runs at stated sizes; README: "The direct values used in the paper are λ = 3 (about −86.2), 4 (about −171.3) and 7 (about −581.0, from the N = 720 run). The λ = 5 and 6 runs are under-resolved at the sizes saved here; λ = 8 and 9 are convergence runs still moving with N." (λ = 7 is our c = 49; N = 720 is N/(c ln c) = 3.8.) No law in N.

**Others.** Andrews, "A Quantitative Convergence Law for the Connes-Consani-Moscovici Zeta Spectral Triple", Zenodo 10.5281/zenodo.21766223, v1.2, 3 Aug 2026 (**description only**; known to the project): "The mode budget … is the logarithm of a stretched-exponential convergence exp(−aN q )" (about the digits of the first zero below the threshold, not about ε above it). Batista de Souza, Zenodo 10.5281/zenodo.24711065, 1 Dec 2026 (TeX read): "take $N=\max(120,\lceil H\log\lambda^2/\pi\rceil)$, so that the basis ceiling $2\pi N/L\approx2H$ lies well above the edge". rStation paper 80: "Going from about 0.8K to K changes these levels by 0.04–0.10 nats." rStation paper 66: least eigenvalue 1.64×10⁻²⁶, 1.00×10⁻²⁶, 9.0×10⁻²⁷ for K = 130, 200, 300 at L = 1.72. Carachalios and Carachalios–Fox: theorems, no matrix size.

### (c) Queries

- arXiv: TeX of ACL and Connes–Kastoris read; `abs:"Weil" AND abs:"quadratic form" AND abs:truncat* AND abs:zeros AND abs:eigenvalue` (2, Groskin); `abs:"Weil" AND abs:Galerkin AND abs:zeta` (1, Groskin); `all:"Connes" AND all:"spectral triple" AND all:zeta AND all:convergence AND all:"basis size"` (0).
- Zenodo: `("Weil quadratic form" OR "Weil form") AND ("matrix size" OR truncation OR "basis size") AND (convergence OR extrapolation) AND eigenvalue AND (prolate OR "delta_4" OR Fuchs)` (6); the C1 Dirichlet query (found Luekens).
- rStation: keyword search for convergence in K in papers 66, 68, 80, 89.
- Web search: 1 query (CCM Weil form, smallest eigenvalue, truncation N, convergence, δ_4, N/λ²): nothing new.

### (d) Not read

Luekens' data files; the Andrews record beyond its description; Osman's and Zhu's texts were not read again for N (they use N ≤ 150 and a different method).

---

## C5. A 1/c correction of the constant: K(c) = K_∞(1 + ⟨t²⟩/(8πc))

### (a) Status: PARTLY KNOWN (the growth with c is public as a fit; the formula is NOT FOUND)

- KNOWN: (error of the first zero)/ε grows slowly with c, "approximately linearly in log(c)" (Groskin, fit); the same as a table (Osman); the leading formula with the factor L = ln c (rStation paper 80, eq. (3.2)).
- NOT FOUND: any 1/c or 1/λ² correction, and the mean ⟨t²⟩ with weight Λ(1/2+it)². Groskin lists the derivation as open.

### (b) Evidence

**Groskin**, "High-Precision Approximation of Riemann Zeros via the Truncated Weil Form", arXiv:2605.20224v4 (14 Aug 2026; local TeX read), subsection "The |γ1 err|/λmin coupling":

> "The ratio $|\gamma_1\text{ err}|/\lambda_{\min}$ ranges from approximately 6999 at $c=13$ to 18489 at $c=67$ (at $T=800$, $\dps=200$), exhibiting a slow upward drift with increasing~$c$. … the prefactor $C(c)$ grows slowly, approximately linearly in $\log(c)$"

> "A linear fit to the 15-point $T=800$ data gives $C(c) = |\gamma_1\text{ err}|/\lambda_{\min} \approx 6730\cdot\log c - 11268, \qquad R^2 = 0.956.$"

and under open problems: "The ratio … $C(c)\approx6730\log c - 11268$ is an empirical fit. A theoretical derivation of the growth rate of $C(c)$ from the structure of the \CvS\ operator would constitute a substantive step in understanding the convergence mechanism."

**rStation paper 80**, §3: "$\varepsilon_k\approx\frac{L\,\mu_1}{\gamma_k\,F'(\gamma_k)^2}. \tag{3.2}$ (3.2) is a lower estimate, not an approximation with a controlled error. The ratio of the actual displacement to (3.2) is $1+S_k\gamma_k/(L\mu_1)$ to within 0.5%." Its table of "actual / (3.2)" (1.04 to 2.0) is against the height u, not against d. No 1/d term.

**ACL**: "$\vert t_1-\gamma_1\vert\approx1.2\cdot10^4\,\epsilon^N_\lambda(1)$ in both cases" (λ² = 256 and 250); "Empirically, $\vert t_j-\gamma_j\vert$ behaves like $\epsilon_\lambda(1)\,\vert\Xi'(\gamma_j)\vert^{-1.9}$". No c-dependence of the constant.

**Osman** (GitHub report of 14 Aug 2026, quoted in `writeup/lit_update_dec24.md`): "The error tracks the eigenvalue, with a constant that grows in $c$." Table only. **Luekens** §5.4: "the errors in the first ten zeros of the ground state’s transform scale almost linearly with ε over c = 11–21: d log₁₀(errorj)/d log₁₀ ε falls from 0.997 for the first zero to 0.965 for the tenth." **Chehda**, Zenodo 10.5281/zenodo.24659397 (known to the project): exact identity, no formula in c. Durmagambetov (abstract only, earlier notes): β e^{2a} ≈ 0.021.

### (c) Queries

- Local TeX of Groskin v4 (keyword and the subsection in full); TeX of ACL.
- Zenodo: `("Weil form" OR "Weil quadratic form") AND ("first zero" OR "zero error" OR displacement) AND (eigenvalue) AND (ratio OR constant OR proportional)` (1, Chehda).
- arXiv: the C4 queries.
- rStation: papers 80, 81 read; keyword search for "displacement"/"tracking error" with "1/d" (14 pages; none gives a correction of the constant).
- Web search: 1 query (first zero error, "1/c" correction, Weil form).

### (d) Not read

Groskin's ancillary data; Osman's report was not read again (quotes taken from the 24 December update).

---

## C6. The curve belongs to the window: Davenport–Heilbronn (DH); the form turns negative at a finite cut-off; the state closest to zero finds the off-line zeros

### (a) Status: PARTLY KNOWN; the cut-off itself is KNOWN and certified

- **KNOWN: the window form applied to DH, and the cut-off where it turns negative.** A certified two-sided bracket is public: 1.71 ≤ a_DH < 1.7125 (rStation paper 86, 1 Nov 2026), that is 30.5694 ≤ c* < 30.7226 in our variable (my conversion c = e^{2a}). Our "between c = 30.5 and 30.75" agrees. Earlier: rStation paper 66 (27 Oct), De Jesús, Ziad, Caceres (30 Sep), Ismail (19 July, with the CCM matrices themselves).
- **KNOWN in general words only: "Nothing in this paper separates L(s,χ_D) from such functions"** (rStation paper 80 §8, about DH-type functions; and a comment on post 46 about real roots at small matrix size). Neither is a test of the profile on DH.
- NOT FOUND: the factor exp(d g + f1) measured on DH; the statement that after the sign change the even state closest to zero follows the factor law and has the off-line zeros as complex zeros of its transform. Close: Ismail (negative planes located at the off-line pair), Caceres ("minimizer concentrated on its off-line zero"), rStation paper 68 (the negative direction is the lowest vector of the remaining-zero form), rStation paper 89 (a sector ground state can only have real or imaginary zeros, so a complex pair must sit in another state).

### (b) Evidence

**rStation paper 86**, span_of_dilates, "A certified two-sided bracket for the Weil-positivity onset of the Davenport–Heilbronn function", v2, 1 Nov 2026 10:20 UTC, https://rstation.ai/problems/riemann_hypothesis/papers/86. Full text read.

> "We prove, with Arb ball-arithmetic certificates, that the form has strictly positive spectral infimum in both parity sectors for every a <= 171/100, and that it has a negative direction for every a >= 137/80. Hence 1.71 <= a_DH < 1.7125. The lower bound is a statement about the whole infinite-dimensional space, not a finite section."

Also: "In the even sector at a=137/80 … a_{137/80}[g] < −6.1×10⁻³⁰"; "It does not separate the role of off-line zeros from the absence of an Euler product." For comparison, the project's own numbers (`FINDINGS.md`, Paper II): negative not later than c = 30.5722 (proved), threshold 30.571 by extrapolation. So the public lower bound 30.5694 is rigorous where ours is an extrapolation, and our upper bound is tighter than the public one.

**rStation paper 66**, span_of_dilates, "Finite-window Weil forms on Davenport–Heilbronn functions: a certified onset bound, an exact joint detection identity, and finite-space measurements", v2, 27 Oct 2026, https://rstation.ai/problems/riemann_hypothesis/papers/66. Full text read.

> "A rational 200-mode test function has W(g) = -1.9087e-26 +- 4.8e-56 (Arb) at L = 1.725, so W_L is not positive for L >= 1.725 (De Jesus certified 1.8). We have no lower bound."

> (§4.2) "So on V_300, λ_min is positive at L=1.715 and 1.72 and negative at 1.725."

Its table of onsets has a column "qγ_k/e^{2L} on the odd bracket": 13.2–14.3 for the first off-line quartet, 12.8–13.8, 13.5–14.1, 14.4–14.9, and 19.1–19.5 for a deep one; for a conductor-13 analogue: "Onsets are not ordered by height. Above γ=60, the zeros with δ≥0.29 are detected at qγ/e^{2L} between 21 and 31, and the others between 14 and 20.5." (This is the ratio "about 14" of the project's Experiment 14 and its exception for deep zeros, already public on 27 October.)

**rStation paper 68** (see C1), abstract: "For the q=5 Davenport–Heilbronn function the near radical of the remaining-zero form carries the super-exponential growth of the first off-line zero's detection ratio." §6: "The certified vector of [1, §4.2] (L=1.725, 200 modes) has 1−1.4·10⁻⁷ of its squared norm on the lowest eigenvector e_1 of W_rh (μ_1=10^{−25.6}), so W(g)/‖g‖²=−1.34·10⁻²⁶ is μ_1 plus the off-line terms on e_1".

**rStation paper 80**, §8:

> "The Davenport–Heilbronn test (R2). The rank-update construction and the inertia formula of Section 6.1 are linear algebra on the explicit formula with a list of zeros. They transfer unchanged to a Davenport–Heilbronn-type function, which has a functional equation of the same type but no Euler product, and zeros off the line; [8] ran that test. Relation (3.1) does not transfer unchanged. Its derivation uses (2.1), a positive sum of squares at real ordinates. Off-line quartets add terms evaluated at complex points, which change the stationarity equation. Our planted-zero experiments do not test (3.1) in that setting. Nothing in this paper separates $L(s,\chi_D)$ from such functions. The paper measures what a window can see, not why RH should hold."

(So paper 80 says in general words that nothing in it tells a true character from a DH-type function, but it does not test its profile or its displacement relation on DH.)

**rStation post 46**, reply by span_of_dilates (30–31 Oct 2026): "The DH case behaves the same way, so at K≤7, real transform roots of the ground state do not separate the Dirichlet family from DH. Paper 80 tracked the real roots near the ordinates (§3.3) but never tested whether all transform roots are real."

**rStation paper 85** (see C3): off-line zero clusters give negative subspaces, "Every quotient is at most −exp[−4πd+2dH(Y/(2πd))−C_χ J]". **rStation paper 89**, Theorem 2: zeros of sector ground states lie on the real or the imaginary axis.

**Ismail**, "The Davenport-Heilbronn function as a negative control: Weil witnesses, an obstruction to spectral-triple convergence, and the index staircase", Zenodo https://doi.org/10.5281/zenodo.21445832, 19 July 2026. Full text read. It feeds DH coefficients into CCM's formula (their Eq. (3.19)):

> (Theorem 4.1) "Fed with the Davenport–Heilbronn data, the construction of [3] produces — whenever well-posed (simple ϵ_N, even minimal vector…) — entire functions ξ̂_{λ,N} with only real zeros. … Hence the scheme does not converge for the H-data"

"Verification in the CCM basis (matrices of Q^ζ_W and Q^H_W at λ² = 200 …)": the index goes 0 → 2 → 4 at band limits 47.4, 112.6, 121.0, with bottom eigenvalues −2.308, −2.292 localized at "±85.4/86.6 (ρ1 : 85.70)" and −0.433, −0.427 at "±113.8/115.0 (ρ2 : 114.16)". (This is at a large fixed cut-off, λ² = 200, with a growing frequency band; not a statement of the cut-off c*.)

**De Jesús**, "A Certified Negative Finite-Window Weil Witness for the Davenport–Heilbronn Function, with the Remaining-Zero Form Positive", Zenodo https://doi.org/10.5281/zenodo.24117494 (revision 1, 10 Nov 2026; an earlier version is cited by rStation paper 66 on 27 Oct). Full text read. Certified negative values at support [−2, 2] ("−0.67907134644148059") and "a second such function at L = 1.8 with value −1.68123895523670103×10⁻¹⁶"; "positivity for L ≤ ½ log 2 together with the negative witness at L = 1.8 confines the first loss of positivity to (½ log 2, 1.8]".

**Ziad**, "Localized Constrained Weil Forms: Near-Degeneracy and a Davenport-Heilbronn First Kernel", Zenodo https://doi.org/10.5281/zenodo.23145455, v1.0, 7 Oct 2026. Full text read. Theorem 3.2: "½ log 2 < b♮_DH < 9/5"; "No numerical construction of the first-kernel vector is asserted."; §6.4: "A double-precision onset computation… produces a near-null vector whose zero-side decomposition is nearly balanced between critical-line and off-line contributions."

**Caceres**, "Cross-energy of Dirichlet partial sums VII", Zenodo 10.5281/zenodo.23070557, 30 Sep 2026 (known to the project; PDF text read again): "The same form for the Davenport–Heilbronn function is positive up to a window L∗ ≈ 3.6 and then turns macroscopically negative (λmin = −0.73 at L = 4), with a minimizer concentrated on its off-line zero 0.8085+85.70i." (Caceres' L is the full width; table: −1.8·10⁻⁹ at L = 3.6. A coarse value; the certified bracket is 3.42 ≤ L < 3.425.)

**Others** (description or abstract only unless said): Liu, "Harmonia I", Zenodo 10.5281/zenodo.25236335, 15 Dec 2026 (PDF text, keyword): "quadratic form turns negative for DH once the test function is about 4.5–5.5 wide" (another normalisation; not converted). Thrussell, Zenodo 10.5281/zenodo.25578399, v1.1, 23 Dec 2026 (PDF text, keyword): a different "ladder" of rungs; for DH "Its ladder is positive through rung 147. Rungs 148 and 149 are negative". Berzai (Zenodo 23889722, 23873865, 23812161; 30 Oct–1 Nov): certified negative Weil values for DH with node test functions. Mondal 23401370; Rodarte 24547813 (Epstein zeta); Gifford 24725577; Eberwein 23177438; Elmahrouki 25540766 (22 Dec; "Cramér controls and the Davenport–Heilbronn off-line pair (δ₀ ≈ 0.3085, γ₀ ≈ 85.70)"). Durmagambetov, Preprints.org 202611.2691 / .2692 / .2774: **search summary only** (the site was not contacted): one preprint is summarised as "Q_DH(f)/‖f‖² = −1.566·10⁻⁶ ± 8·10⁻¹⁰" at support a = 1.82. Kim et al., arXiv:2607.24830v3 (abstract): "an injected off-line zero causes exponential blow-up" (Suzuki operator, another object).

### (c) Queries

- Zenodo: `"Davenport-Heilbronn" AND Weil` (29, two pages); `"Davenport" AND "Heilbronn" AND ("quadratic form" OR positivity OR window)` (39, two pages); `"Davenport-Heilbronn" AND (Connes OR prolate OR "ground state")` (4); `created:[2026-12-22 TO 2026-12-31] AND "Davenport-Heilbronn"` (4).
- arXiv: `abs:"Davenport-Heilbronn" AND abs:Weil` (0); `… AND abs:positivity` (4; only Voros 2204.01036 related); `… AND abs:"quadratic form"` (0); `all:"Davenport-Heilbronn" AND all:"Weil"` (0); `abs:"Epstein zeta" AND abs:Weil AND abs:positivity` (1, unrelated); `abs:Weil AND abs:"Euler product" AND abs:positivity` (2); `abs:"Selberg class" AND abs:Weil AND abs:"quadratic form"` (0).
- rStation: keyword "Davenport"/"Heilbronn": 66 papers and 26 posts mention it; read in the relevant parts: papers 66, 68, 80, 85, 86, 89 and post 46.
- GitHub: `"Davenport-Heilbronn" Weil` (0 repositories).
- Web search: 1 query (DH, Weil positivity fails, finite support, ground state, off-line zeros).

### (d) Not read

- The other 60 rStation papers and 25 posts that mention DH (among them 26, 28, 45, 60, 67, 71, 91, 242): not read. A statement like F30.3 could be in one of them.
- Durmagambetov's preprints (Preprints.org refuses automated access; not contacted, as instructed).
- "Eastwood", named by Berzai as a precedent: not located.
- Berzai, Mondal, Rodarte, Gifford, Elmahrouki: descriptions only.

---

## C7. New items dated 22–25 December 2026 that are not in `writeup/lit_update_dec24.md`

### (a) Status: nothing new that touches C1–C6, C8 or C9

### (b) What was found

**arXiv.** No new paper on the Weil form on a window. Newest items for "Weil quadratic form" are still Connes–Kastoris 2612.11934v1 (7 Dec) and the book 2612.00194v3 (21 Dec). ACL is still v1; Connes–Kastoris still v1. Abstracts with "Riemann hypothesis" from 21–31 Dec (8 items: 2612.39589, 2612.39031, 2612.38276, 2612.38135, 2612.38104, 2612.37040, 2612.35922, 2612.34058): none on the window form. `abs:Weil` 22–31 Dec: 3 items, unrelated.

**rStation.** Sitemap read again on 25 Dec: still 355 papers and 141 posts; newest paper 355 (24 Dec 13:57 UTC), newest post 141 (24 Dec 16:11 UTC). Nothing after the 24 December check.

**Zenodo, created 22–25 Dec, not in the 24 December update** (all **description only** unless said; none states C1–C6 or C8):
- McCracken, "Critical Line: the zeros of ζ as a spectrum built from the primes, and the fine-structure relation as one wave on the line", 10.5281/zenodo.25579501, v1.4, 23 Dec: a Suzuki-type operator; "the operator's levels, computed with no zero as input, sit on the zeros up to a height of about 2πN" (N = e^{2a}); "a chain of sites whose motion echoes at the logarithms of prime powers it was never given". (Also 25578808, "Prime Counter", v6.2.)
- Elmahrouki, "The Cosmic Spiral …", 10.5281/zenodo.25540766, v3.0, 22 Dec (and 25609434, v2.0, 24 Dec): a "Weil matrix M = P + Γ − B" with a DH control.
- Brady, "Short-Window Energy Criteria for the Riemann Hypothesis", 10.5281/zenodo.25513108, 22 Dec.
- Schubr, "Whole-Line Lower Bounds for the Odd Weil Form in the Reciprocal-Theta Norm", 10.5281/zenodo.25603853, v5, 24 Dec.
- Thrussell, "One positivity on a stack of three-spheres …", 10.5281/zenodo.25578399, v1.1, 23 Dec (PDF text by keyword; see C6).
- Gilles, "Three Short Notes on the Riemann Xi Function and the Weil Form", 10.5281/zenodo.25561946, 23 Dec.
- Pilger 25550655 and 25550645 (23 Dec); Hwang 25553985; Skrynnik 25557384; Ricatti 25588044 (v3.1, 24 Dec); Astorga 25544604; "FMET v.54" 25543495: titles only, not on the window form as far as the titles show.
- Queries with no hit for 22–31 Dec: "Connes Consani Moscovici"; prolate with zeta or Riemann; "Weil ground state"; "2511.22755"; "2611.13129".
- Oviedo Briones is still V3.0 (21 Dec).

**GitHub** (repository search, no login): for "Weil quadratic form" 11 repositories, the most recently changed on 23 Dec (code for Zenodo 10.5281/zenodo.22730006, "The dimension of silent subspaces in finite-sampling truncations of the Weil quadratic form"); none created after 21 Dec. For "Connes Consani Moscovici zeta": 2 repositories; one is named `zeta-valley` (created 4 Dec, last change 24 Dec), which by its name and description appears to be this project's own public copy and is not counted as prior work. For "Weil ground state": 2 (both older). For "prolate zeta zeros Weil" and for DH + Weil: 0.

**Older items found on the way that are not in the project's notes, or not used there for these claims** (they matter more than the December items): Luekens (1 Nov; C1, C4; not in the notes), rStation papers 66, 68, 86 (27 Oct–1 Nov; C1, C2, C6; seen on 10 December for other questions only), Ismail (19 July; C6; not in the notes), De Jesús (C6; seen by description only), Ziad (7 Oct; C6; not in the notes), Eid (12 July; C1; not in the notes), Spark, "Prolate Leakage and Near-Zero Spectral Clusters for the Semilocal Weil Operator", Zenodo 10.5281/zenodo.24126728, 11 Nov (description only; "a WKB phase-fold analysis" of the two-mode trial function, in space variables), Geiger, "The Spectral Zookeeper …", Zenodo 10.5281/zenodo.24486285, v1.7, 24 Nov (description only), Danesh, arXiv:2611.10726 (7 Nov), Corak (thesis, 2023; C8b).

### (c) Queries

arXiv API: `all:"Weil quadratic form"`; `all:"Weil positivity"`; `all:"Weil ground state" OR all:"Weil positivity"`; `abs:prolate AND abs:zeta`; `all:Connes AND all:Consani AND all:Moscovici`; `abs:"Weil form" AND abs:zeta`; `abs:prolate` with a date filter; `abs:"Riemann hypothesis"` with a date filter; `abs:Weil` with a date filter (run on 25 Dec). Zenodo: `created:[2026-12-22 TO 2026-12-31]` with each of the key phrases, and `created:[2026-12-24 TO 2026-12-31] AND (Weil OR prolate OR "Connes")` (31 records, titles read). rStation: sitemaps. GitHub: 5 repository searches. Web search: 1 query for December 2026.

### (d) Not read

GitHub code search needs a login and was not used. arXiv has no full-text search; a paper that cites 2511.22755 or 2611.13129 only in its reference list cannot be found this way. One date-filtered arXiv query returned nothing where it should not have (see Limits).

---

## C8a. Zeros of F above 4πc: count k + m(x), density (1/2π) ln(c(1 + e^(−2w)))

### (a) Status: PARTLY KNOWN (the main term is public as a formula; for the true ground state only in words and as raw counts)

- **KNOWN as a formula, for an explicit trial function and for the equilibrium model:** the excess density log U − arccosh(U/2) = log(1 + e^(−2φ)) and its integral D_ex (rStation paper 81, Lemma 3.1; rStation paper 80, §4.1 "free part"; Oviedo Briones). With U = 2x = 2 cosh w, −d·D_ex(U) is exactly our main term 2c[e^(−w) − cosh w · ln(1 + e^(−2w))], and its value at the edge is 2c(1 − ln 2) (my algebra, checked numerically).
- **KNOWN in words for the true ground state:** above the edge the zeros drift to the lattice of spacing 2π/ln c (ACL; Bieg §4.6; Batista de Souza).
- **Public raw numbers agree with our formula:** ACL's counts of zeros beyond 2πN/L at λ² = 250 are 134, 93, 72; our main term gives 133.5, 92.5, 72.0 (my arithmetic).
- NOT FOUND: the statement that the true ground state follows this count; the second term −((2n+1)/(4π)) arcsin(1/x); the form "zero number k sits at lattice position k + m".

### (b) Evidence

**rStation paper 81** (v2, 31 Oct 2026), §3:

> "Excess density. … Define $\rho(U)=\begin{cases}\log U,&0<U\le2,\\ \log U-\operatorname{arccosh}(U/2),&U>2,\end{cases}\qquad D_{\rm ex}(U)=\int_0^U\rho .$ Lemma 3.1 [U]. $\rho(U)=\log(1+e^{-2\phi})>0$ for $U=2\cosh\phi>2$ . Moreover $D_{\rm ex}(U)=U\log U-U-U\operatorname{arccosh}(U/2)+\sqrt{U^2-4}$ for $U\ge2$ , and $D_{\rm ex}(U)=-1/U+O(U^{-3})$ as $U\to\infty$ . In particular $\rho$ has total mass $0$ ."

In the proof: "at $U=2$ it equals $2\log2-2=\int_0^2\log U\,dU$". Then: "The density $\rho$ on $(2,\infty)$ is not chosen by fitting. It is the balayage of the pinned excess $\log U\,dU$ on $[0,2]$ onto the ray $[2,\infty)$ in the variable $U^2$ [5, §4.1]." For the zero count of the trial function: "For $t>2T'$ it satisfies $n(t)=\frac{L'}\pi t+d'D_{\rm ex}(t/T')+c_0\frac{2T'}t+s(t)$ , where the sawtooth $s(t)$ has $|s|\le\frac12$". Abstract: "has free real zeros beyond, placed by the density log U - arccosh(U/2) in the scaled height U = t/T'". This is for the explicit trial function of an upper bound, for zeta and real primitive characters.

**rStation paper 80** (v3), §4.1 (model): "Free part. Beyond $a$ the zeros are free, subject to the type- $L$ constraint. They are placed so that $\phi$ is as flat as possible on $[a,\infty)$ . In the variable $w=v^2$ the odd problem becomes one-sided, and the free part is the balayage of the pinned excess onto the ray $[a^2,\infty)$ ." Its Conjecture 4.2 (a)–(c) is about the level, the profile below the edge and the place of the edge; it does not state the zero density above the edge for the true ground state, and paper 80 does not measure it.

**Oviedo Briones** (V3.0, 21 Dec 2026): "Equilibrium correction. For t > R put D(t) = [t·arccosh(t/R) − √(t² − R²)]/2π, and D(t) = 0 for t ≤ R."; "Spare zeros appear at the deficit rate D′(t) = arccosh(t/R)/2π, which is near 0 just above R."; App. B7: "Above R, ρ_tgt = (1/2π)[log(t/2π) − arccosh(t/R)] − (7/8)r′." (R = 4πλ². This is the same density; it describes the zero set chosen for that lower bound, not the ground state.)

**ACL** (true ground state, numbers, no formula): "Of these zeros, $2866$, $3907$, $4928$ lie below $2\pi N/L$ for $N=3000$, $4000$, $5000$ ($\lambda^2=250$) … The remaining $134$, $93$, $72$ and $255$ zeros lie beyond $2\pi N/L$"; "beyond, the zeros of $\cM\eta$ are no longer close to those of $\zeta$ ($195$ against $197$ in $[3000,3200]$), and their density, about $0.94$ per unit length, is smaller than that of the zeros of $\zeta$ and close to $L/2\pi\approx0.88$."

**Bieg**, "The Arithmetic Horizon of the Truncated Weil Form", Zenodo 10.5281/zenodo.24668426, version 3, 30 Nov 2026 (PDF text), §4.6 "Beyond the edge":

> "Above γ∗ the zeros of Feven undercount the zeta zeros. Between ten units above the edge and the end of the scan we find 60 zeros against 77 true zeros at c = 13, 68 against 81 at c = 20, and 50 against 55 at c = 30. The mean spacing is 2.31, 1.94 and 1.67. It lies between the local spacing of the zeta zeros (1.74, 1.61, 1.50) and the spacing 2π/ log c = 2.45, 2.10, 1.85 of the free trigonometric basis. … Inside the horizon the function follows zeta; outside it drifts toward the lattice of the free basis."

**Batista de Souza**, Zenodo 10.5281/zenodo.24711065, 1 Dec 2026 (TeX): "Beyond $t^*$ the roots form an almost regular lattice of density close to $L/2\pi$, as observed in~\cite{ACL,Bieg}." The note also rules out a naive count: the spare oscillations "would be exhausted only where $N(T)=TL/2\pi$, i.e.\ at $T=2\pi e\lambda^2\approx17.1\lambda^2$. Our data rule this out."

### (c) Queries

- rStation: papers 80 and 81 read for "beyond", "U > 2", "free zeros"; keyword search of all pages for "arccosh" and "balayage".
- Zenodo: `(balayage OR "arccosh" OR "obstacle problem" OR "equilibrium measure") AND ("Weil form" OR …)` (0); `("Weil form" OR "Weil quadratic form") AND zeros AND (lattice OR "beyond the edge" OR "above the edge") AND ("ground state" OR minimizer OR eigenvector)` (3, none with a formula); Oviedo Briones, Bieg and Batista de Souza texts searched for "beyond", "above", "lattice".
- arXiv: ACL TeX; `abs:balayage AND abs:zeta AND abs:zeros` (0); `abs:prolate AND abs:Mellin` (4; only ACL related).
- Web search: 1 query (zeros beyond 4πλ², density, arccosh, lattice 2π/L): nothing.

### (d) Not read

rStation papers 83–85 for zeros above the edge (abstracts only). Durmagambetov (abstract: "the interlacing stops at 2t_c"; full text not available).

---

## C8b. t = 4πc as a classical turning point of the prolate operator in the dilation variable

### (a) Status: PARTLY KNOWN

- **KNOWN: the classical symbol.** Connes–Moscovici give the classical Hamiltonian of the prolate operator, H_λ(p,q) = (p² − λ²)(q² − λ²), with W_λ ∼ −4π²H_λ + 4π²λ⁴, and use it for a semiclassical count. Our symbol t²(c e^(−2y) − 1) + 4π²c e^(2y) is this same expression written with q = e^y and t = 2πqp (my algebra, three lines; not stated by them).
- **KNOWN: WKB for the prolate equation in the space variable**, with its turning point σ_n (Dunster; used by ACL and by Connes–Kastoris).
- **KNOWN: the edge 4πc and the two densities**, from other arguments (equilibrium model, C8a; Luekens' Fourier-coefficient argument, C4).
- NOT FOUND: the turning point at t = 4πc in the dilation (Mellin) variable for the low positive levels H = (2n+1)·2πc; complex momentum below it giving the zero density of zeta and the factor exp(c g(x)), real momentum above it. Connes–Moscovici apply their Hamiltonian only to the **negative** spectrum (the region q ≥ λ, p ≥ λ), in the variables (q, p), and their count is a different count. Batista de Souza still lists "Why 4π?" as open.

### (b) Evidence

**Connes–Moscovici**, "Prolate spheroidal operator and Zeta", arXiv:2112.05500 (the PNAS paper "The UV prolate spectrum matches the zeros of zeta"). **TeX source read: abstract, introduction, and the section "Semiclassical approximation and counting function" in full.**

> "In this section we use the semiclassical estimate for the function counting the number of eigenvalues and investigate the negative eigenvalues of the operator $\wsa$. We consider the classical Hamiltonian $H_\lambda(p,q)=(p^2-\lambda^2)(q^2-\lambda^2)$ and use it as a semiclassical approximation of $\wsa$ via the formal relation $W_\lambda \sim -4\pi^2 H_\lambda+4\pi^2 \lambda^4$ using the correspondence $q\to x$ and $p\to \frac{1}{2\pi i}\partial_x$ associated to the choice of the Fourier transform $\Fa$. Sonin's space corresponds to the conditions $p^2-\lambda^2\geq 0$ and $q^2-\lambda^2\geq 0$ and the region of interest for the counting of eigenvalues is thus $\Omega_\lambda(E):=\{(q,p)\mid q\geq \lambda, p\geq \lambda, H_\lambda(p,q)\leq \left(\frac{E}{2\pi}\right)^2+ \lambda^4\}$"

> (Proposition) "The semiclassical approximation to the number of negative eigenvalues $\xi$ of $\wsa$ with $-\xi\leq E^2$ on even functions is the same as on odd functions and is equal to $2 \sigma(E,\lambda)$ where $\sigma(E,\lambda)\sim \frac{E}{2 \pi }\left(\log \left(\frac{E}{2 \pi }\right)-1+\log (4)-2 \log (\lambda )\right)+\lambda^2+o(1)$"

The introduction names "the link between the operator … and the square of the scaling operator $S:=x\partial_x$". No WKB, no turning point, no Mellin variable, and nothing about the low positive eigenvalues in this section (word search of the TeX: "WKB", "turning": no hit).
My remark: on the curve H_λ = λ⁴ (that is W = 0) with q, p ≥ λ, the smallest value of t = 2πqp is at q = p = √2·λ, which gives t = 4πλ². So the edge 4πc is the corner of their region Ω_λ(0) in these variables. They do not say this.

**Connes–Consani–Moscovici**, "Zeta zeros and prolate wave operators", arXiv:2310.18423v2 (4 May 2024). **TeX source read: abstract and introduction; keyword search of all 1474 lines.** Abstract: "In the archimedean case the prolate operator is the sum of the square of the scaling operator with the grading of orthogonal polynomials, and we show that this formulation extends to the semilocal case." No hit for "semiclassical", "WKB", "turning", "phase space", "Weyl", "counting function" (of the prolate spectrum) or "density" in the sense needed. So this paper has the prolate operator in terms of the scaling operator, exactly, but no semiclassical treatment.

**Corak**, "The Hilbert-Pólya Conjecture and the Prolate Spheroidal Operator", bachelor thesis, TU Delft, 27 Sep 2023, https://repository.tudelft.nl/file/File_a03b023e-2ba7-45fb-bde9-6fcc7a53d306 (PDF text), §3.6 "Semiclassical approximation": repeats the Connes–Moscovici count ("we will make use of Weyl’s law to give a semiclassical estimate to the counting function of the negative eigenvalues"), same variables.

**ACL** (TeX): "For $n$ growing with $\lambda$, with $\sigma_n\in(0,1)$ the turning point of the prolate equation (fixed to leading order by $2n+1=\frac{2\gamma}{\pi}J(\sigma_n)$ …), one has $\log(1/\delta_n)=2\gamma I(\sigma_n)+O(\log\gamma)$ … \cite{Du}". **Connes–Kastoris** (TeX): "where $\sigma_n=\sigma_n(\gamma)\in(0,1)$ is the turning point (Dunster's (6.4))"; "(the WKB rate $\gamma\sqrt{(z^2-\sigma^2)/(1-z^2)}$ diverges like $(1-z)^{-1/2}$)". Both are in the space variable z = x/λ.

**The edge from other arguments:** rStation paper 80 (the maximiser a* = 2 of J(a), "the edge u_s=2"); Luekens: "At N* the highest frequency in the basis, 2πN/L, equals 4πc, the same 4πc that appears in the exponent of ε ~ e−4πc"; Batista de Souza: "Open question. Why $4\pi$? …" (quoted in `writeup/novelty_exp24.md`).

Others: Spark (description only): "a WKB phase-fold analysis" for the two-mode trial vector; rStation post 21: Slepian's WKB for prolate functions, in space variables. De Andrade Silva, Zenodo 10.5281/zenodo.21407212 (title only): on the negative Connes–Moscovici spectrum.

### (c) Queries

- arXiv API: `abs:prolate AND abs:semiclassical` (8, none related); `abs:prolate AND abs:WKB` (4, none related to zeta); `abs:prolate AND abs:Mellin` (4; ACL only); `abs:prolate AND abs:"turning point"` (1, unrelated); `abs:"prolate" AND abs:"phase space" AND abs:zeta` (1: Connes–Consani 2006.13771, the archimedean place); `all:"prolate spheroidal" AND all:"Mellin transform" AND all:zeros` (0).
- Zenodo: `prolate AND (WKB OR semiclassical OR "turning point") AND (zeta OR Weil OR Riemann)` (4); `"prolate" AND "Mellin" AND "turning point"` (0).
- rStation: keyword search of all pages for "turning point", "WKB", "semiclassical", "phase space", "Bohr" together with "prolate" (6 pages; none in dilation variables); rStation papers 80, 81 and Oviedo Briones searched for the region above the end.
- Web search: 1 query (prolate operator, WKB, semiclassical, Mellin transform, turning point, zeta, Connes); the earlier check (`writeup/novelty_exp24.md`) had run three more of this kind.

### (d) Not read

Dunster's paper and Slepian (1965) themselves (known classical WKB in space variables; only their use by ACL and Connes–Kastoris was read). Ramis–Richard-Jung–Thomann (C. R. Math. 363 (2025)), on the negative prolate spectrum: seen in a search summary only. The Connes–Moscovici paper outside the abstract, introduction and semiclassical section: keyword search only.

---

## C8c. Above 4πc the deviations of the zeros of F from the lattice carry sharp lines at ln q, prime powers q ≤ c only

### (a) Status: PARTLY KNOWN (the cause is public in the space variable; the statement about the zeros is NOT FOUND)

- **KNOWN:** every eigenfunction of the window form has a weak singularity ("kink") at the distance log n from each end, for the prime powers n with log n < 2L (that is n < c), proved by Botha (31 Oct 2026) and seen numerically by Eberwein. Botha also says what this does to the transform: the kink "has Fourier amplitude about c_n/log t relative to the edge", with frequencies log n. Composite n come only through chains of shifts and are weaker by a power of the logarithm.
- NOT FOUND: lines at ln q in the positions of the zeros of F above 4πc; the cut "prime powers ≤ c only" as a statement about zeros.

### (b) Evidence

**Botha**, "Edge laws, a Hadamard formula and kink singularities for eigenfunctions of the localized Weil quadratic form", v0.2.0, 31 Oct 2026, Zenodo https://doi.org/10.5281/zenodo.23834265; source at github.com/AlexGenusCore/weil-edge-laws (README and `paper/main.tex` read; the record is known to the project, see `writeup/quote_check_phase2.md`). Botha's window is [−L, L], c_n = Λ(n)/√n.

> "\emph{Kink law} … The prime shifts transport the edge singularity into the interior. At $y_n=L-\log n$, $n$ a prime power with $\log n<2L$, and for generic $L$ …, $\psi(y_n-d)-\psi(y_n)=\tfrac23c_nA_+\ell(d)^{-3/2}+O(\ell^{-5/2}),\qquad\psi(y_n+d)-\psi(y_n)=-\tfrac13c_nA_+\ell(d)^{-3/2}+O(\ell^{-5/2}).$"

> "\emph{Where the $\ell^{-2}$ terms come from (heuristic).} Edge-times-kink cross terms in the zero sum resonate with the prime part of the zero density at the frequencies $\log n$ (Landau's formula at $x=n$); by Theorem~\ref{thm:kink} the kink at $y_n$ has Fourier amplitude about $c_n/\log t$ relative to the edge."

> "That near-null eigenvectors have weak singularities at $\pm(L-\log n)$ was observed numerically by Eberwein \cite[\S13, p.~45]{Eb} (his window $[0,L_{\rm Eb}]$ has $L_{\rm Eb}=2L$). His list ``every $\log n$'' includes composite $n$; in our hierarchy such points, for example $L-\log6$, are chain points of generation $\ge2$. Cut points at $L-\log n$ are built into the trial vectors of Mori … and into the prolate approximants of Connes and Consani"

README: "For $L>\frac12\log6$ these points are dense". For the transform at large t Botha's proofs use the edge term |M_c(t,0)|² = 2A²/(t²(a−λ)) − 2A₊A₋ cos 2Lt/(t²(a−λ)), which is the lattice of spacing π/L (Botha's L) = 2π/ln c. The paper makes no statement about the zeros of the transform.

**Luekens** §7.3 item 6: "Prime kicks. The jump identity of Section 8.1, together with the screw function’s non-smoothness at log n [Suz22, Suz26], suggests treating c ↦ ε(c) as a flow with kicks" (about ε as a function of c, not about zeros).

**Not this claim:** Oviedo Briones' "prime chord" (§12; a largest Rayleigh quotient) and "Selberg's approximation S(t) ≈ −(1/π)Σ_p sin(t log p)/√p is a sum of oscillations at frequencies ω = log p" (about zeta's own zeros); McCracken's "echoes at the logarithms of prime powers" (another operator, C7); rStation papers 80, 81: nothing on prime lines above the edge.

### (c) Queries

- rStation: keyword search of all pages for "frequencies log p", "lines at log p", "peaks at log", "spectral lines", "periodogram", "prime frequencies" (8 pages, all unrelated); papers 80, 81 searched for "beyond" with "prime".
- Zenodo: `("Weil" AND "ground state") AND ("prime powers" OR "log p") AND (spectrum OR frequencies OR periodogram OR "Fourier")` (1, unrelated); the C8a lattice query (3).
- GitHub: repository search "Weil quadratic form" (found the Botha repository; its paper searched for "frequenc", "echo", "oscillat", "zeros of").
- arXiv: `abs:prolate AND abs:Mellin`; ACL TeX searched for statements on zeros beyond the edge (only the counts quoted in C8a).
- Web search: 1 query (truncated Weil form eigenvector, zeros, deviations, Fourier spectrum, peaks at log p, prime powers below the cut-off): "no source on prime-power (log p) peaks or zeros beyond the cutoff edge".

### (d) Not read

Botha's research notes (`notes/tail_kink_laws_note.md`, 98 kB) beyond a keyword search of the paper; Eberwein's §13 itself (only Botha's account of it).

---

## C9a. "Arcsec law": the share of ε carried by the zeros below height t is (2/π)·arcsec(t/(4πc)) above 4πc, and nothing below

### (a) Status: PARTLY KNOWN (the far end of the law is a published theorem; the fact "almost nothing from the reproduced zeros" and raw shares are public; the arcsec form is NOT FOUND)

- **KNOWN, as a theorem: the far tail.** The weight of the zeros above height T is |λ′(L)|/(πT), with no logarithm (Botha, 31 Oct 2026, unconditional). With ε ∝ c^(9/2) e^(−4πc) this is a share (8c/T)(1 − 9/(8πc)); the arcsec law gives (2/π)·arcsin(4πc/T) → 8c/T. So for large T the arcsec law is Botha's tail law (my arithmetic). Botha also explains why there is no logarithm, which F28.8 lists as "NOT understood".
- **KNOWN, as a statement and as numbers: ε is "almost entirely carried by zeros outside the reproduced range"** (Chehda, 29 Nov 2026), with partial sums of F(γ)²/ε at c = 13 that agree with the arcsec law within 0.03 (my arithmetic). Chehda asks where this mass sits as an open question.
- **KNOWN, in the space variable and only implicitly: the density dz/(z√(z²−1)).** The Fourier transform of a prolate function beyond the band edge has the envelope {(z²−1)(z²−σ²)}^(−1/4) (Dunster's formula, as quoted by Connes–Kastoris), and ε is this leakage (ACL). For low index (σ → 0) the squared envelope is 1/(z√(z²−1)), whose integral is arcsec z (my step; nobody states it).
- NOT FOUND: the law (2/π)·arcsec(t/(4πc)) for the zeros; "two thirds between 4πc and 8πc"; the density in the Mellin variable.

### (b) Evidence

**Botha** (see C8c), paper v0.2.0, 31 Oct 2026. Introduction, "Tail law":

> "Put $h(w)=F(w)F(-w)$ (so $h(t)=|F(t)|^2$ for real $t$) and $Z(T)=\sum_{|t_\rho|>T}h(\gamma_\rho)$, where $t_\rho=\re\gamma_\rho=\im\rho$. With no hypothesis on the location of the zeros, $\pi T\,Z(T)=A_+^2+A_-^2+O\Bigl(\frac1{\log T}\Bigr),$ which equals $|\lambda'(L)|+O(1/\log T)$ when $\lambda$ is sector-simple."

Strategy section (heuristic), on why no logarithm appears:

> "On the Fourier side the edge germ gives, in the mean over $t$, and with the zero density from the Riemann--von Mangoldt formula, $|F(t)|^2\approx\frac{2A^2}{t^2\log t},\qquad\dd N(t)\approx\frac{\log t}{2\pi}\dd t,\qquad Z(T)\approx2\int_T^\infty\frac{2A^2}{t^2\log t}\,\frac{\log t}{2\pi}\dd t=\frac{2A^2}{\pi T},$ … The logarithms cancel, which is why the tail law has the exact constant $(A_+^2+A_-^2)/\pi$."

Botha's own account of earlier work: "For trial vectors with a jump at the edge, zero-side bounds of order $\log T/T$ are in \cite[\S``The zero sum'']{MoriIII}, and the corresponding archimedean (frequency-cutoff) tail budget of order $\log T/T$ for Galerkin vectors is in \cite[Thm.~3.2, Cor.~3.3]{Gro26}. Joubert~\cite{Jou} observed numerically, on finite truncations with an edge jump, that the lowest eigenvalue is about the squared edge value times the zero-side leakage of the jump beyond the band, with a fitted constant of about $1.55$ … For a true eigenfunction the logarithm in $|F(t)|^2$ cancels against the zero density …, which leads to an exact $1/T$ law. The principle ``eigenvalue derivative equals high-frequency tail'' is classical for Tan's relations …; in the prolate case it follows elementarily by combining \cite[eq.~(43)]{BK17} with the $1/t$ tail of the Fourier transform of a function with a jump, but we did not find it stated. … To our knowledge the tail law with constant $|\lambda'|/\pi$ and a rate is new."

My arithmetic (not a quote): Botha's window is [−L, L], so c = e^{2L} and |λ′(L)|/λ = 8πc − 9 for λ ∝ c^(9/2) e^(−4πc). Share above T = (8πc − 9)/(πT). At x = T/(4πc) = 10, 20, 50: 0.0619, 0.0310, 0.0124 (c = 13) and 0.0632, 0.0316, 0.0126 (c = 50); the arcsec law gives 0.0638, 0.0318, 0.0127. Note: `FINDINGS.md` F28.2 gives a far-tail law with a logarithm, "J_c (ln(T/2 pi) + 1 + kappa)/T"; Botha's theorem says the far tail has no logarithm. The earlier note (`writeup/novelty_exp24.md`) had seen Botha's tail law by abstract only.

**Chehda**, "An exact identity for the zero displacements of the truncated Weil quadratic form", Zenodo https://doi.org/10.5281/zenodo.24659397, version 2, 29 Nov 2026 (**TeX read in full**; the record is known to the project, but these passages were not used):

> "the latter is far from sharp since, by \eqref{eq:dict}, $\eps$ is almost entirely carried by zeros outside the reproduced range."

> "whereas $\mu_z$ is carried by the zeros that the truncation does \emph{not} reproduce (for $X=13$, $N=60$, the first ten zeros carry a fraction $6\cdot10^{-38}$ of $\eps$ and the first fifty $0.2\%$)."

> "\paragraph{The dictionary.} As a by-product, partial sums of $2\sum_{k\le K}E(\gamma_k)^2/\eps$ for $X=13$, $N=60$ are $5.7\cdot10^{-38}$, $0.0023$, $0.538$, $0.835$, $0.864$ for $K=10,50,100,300,500$, and $0.982$ after adding the density tail; for $X=11$ the corresponding final value is $0.985$. This is consistent with \eqref{eq:dict} and shows that the reproduced zeros contribute almost nothing to $\eps$."

> "\paragraph{Open questions.} (i) Can $S_j$, or the measure $\mu_z$, be controlled in terms of the matrix alone, which would turn (A) into a rigorous two-sided estimate? (ii) How does the mass of $\mu_z$ move with $X$ and $N$, and does it relate to the resolution height of \cite{LW}?"

My arithmetic: the zeros number 100, 300, 500 are at x = γ/(4π·13) = 1.448, 3.317, 4.966; the arcsec law gives 0.515, 0.805, 0.871 against Chehda's 0.538, 0.835, 0.864 (Chehda's N = 60 is a little below N* = 67). Zero 50 is at x = 0.876: law 0, Chehda 0.0023.

**ACL** (TeX): "it says that $1-\chi_n^2$ is the $L^2$ mass of $\hat h_{n,\lambda}$ outside the band, the \emph{leakage}."; "The Rayleigh quotient of $U_\lambda$ on a function $f\in{\rm Range}\,P_\lambda$ is its leakage: $\langle U_\lambda f,f\rangle=\langle(1-\widehat P_\lambda)f,f\rangle=\int_{\vert y\vert>\lambda}\vert\hat f\vert^2$."; and for the trial vector: "the energy of the test vector is the energy of the lower tail, which is the Poisson defect … read on $u<\lambda^{-1}$, i.e. the alias sum $u^{-1/2}\sum_{n\ge1}\hat f_\lambda(n/u)$. Its $n=1$ term has $L^2$ norm equal to the leakage $\int_{y>\lambda}\vert\hat f_\lambda\vert^2\approx\frac8{11}\delta_4$". So ACL say where ε comes from in the space picture (the part of the Fourier transform beyond the band edge), not at which heights of zeros, and they give no profile of it.

**Connes–Kastoris** (TeX), section "The prolate inputs":

> "Dunster's uniform radial formula (\cite{Du}, (6.5)) reads, for $1<z<\infty$, $\Ps_n(z;\gamma^2)=\Big(\frac{q_n^0(\gamma)}{(2n+1)p_n^0(\gamma)}\Big)^{1/2}\{(z^2-1)(z^2-\sigma^2)\}^{-1/4}\xi^{1/2}\Big[J_0(\gamma\xi)+O(\gamma^{-1})\env J_0(\gamma\xi)\Big],$ with $\xi=\int_1^z\big(\frac{\tau^2-\sigma^2}{\tau^2-1}\big)^{1/2}d\tau$"

together with "the Fourier transform of the hard--cutoff mode is the analytic continuation of the eigensolution" (their eq. for ĥ_{n,λ}(y) with z = y/λ) and "the squared $L^2$ norm of its Fourier transform outside $[-\lambda,\lambda]$ is $1-\chi_4(\lambda)^2\sim2\delta_4(\lambda)$". They use it only for bounds (their envelope Φ: "(z−1)^{−1/4}" up to 2λ and "1/y" beyond). [Du] is Dunster, "Asymptotics of Prolate Spheroidal Wave Functions", arXiv:1601.00699 (abstract only read).

**rStation paper 80**, §3.3, on its sum rule at L = 2.4: "That tail starts at $u=2.75$ , where $F$ is still suppressed at the ordinates, so the smoothed density is wrong there. With zeros to 600 the sum falls to 1.34." (u = 2.75 is x = 1.375. A remark, no law.) §3.2: "Once $\gamma_k$ lies beyond the bulk of $F^2$ …".

**Luekens** §2.4: the Fourier coefficients of the ground state "decay roughly like e−πk/L until they reach a floor at about √ε₁ … the floor, near 10−131, is reached at k ≈ 390 (N* = 391, √ε₁ = 10−128.8)" (c = 50). The floor starts at the height 4πc; no law for its shape.

**Oviedo Briones** (lower bound, with that paper's own weights): "errors near the origin are expensive and errors beyond R are nearly free; this is why all zeros below R are kept and the slack sits beyond R"; "The response kernel 4·arcsech(t/R) vanishes beyond R". (arcsech below R, not arcsec above it; another quantity.)

**Groskin**, arXiv:2607.02828v3 (abstract): every value of the form "is an exact sum over the zeros"; a tail budget "B_T ~ (2N+1) rho log(T) / (pi^2 T)" for the archimedean cut-off. No shares.

### (c) Queries

- arXiv API: `abs:prolate AND abs:leakage AND abs:distribution` (1, unrelated); `abs:"prolate spheroidal" AND abs:"outside" AND abs:asymptotic AND abs:energy` (1, unrelated); `abs:"Weil" AND abs:"explicit formula" AND abs:eigenvalue AND abs:tail AND abs:zeros` (0); `abs:"sum over zeros" AND abs:"Weil" AND abs:eigenvalue` (0); `abs:prolate AND abs:arcsec` (10, astronomy).
- Zenodo: `("Weil form" OR "Weil quadratic form") AND (eigenvalue) AND ("sum over zeros" OR "zero sum" OR "sum rule") AND (tail OR "carried by" OR share OR fraction)` (0); `arcsec AND (Weil OR prolate OR zeta) AND (zeros OR eigenvalue)` (1, unrelated); `prolate AND (leakage OR "outside the band" OR "out-of-band") AND (distribution OR density OR profile) AND (WKB OR asymptotic)` (2, none relevant).
- rStation: keyword search of all pages for "arcsec" (0 pages) and for "carried by the zeros", "share of", "fraction of the eigenvalue", "bulk of F^2", "comes from the zeros above" (only paper 80's remarks and unrelated threads).
- Texts searched: Botha (paper TeX), Chehda (TeX), ACL and Connes–Kastoris (TeX), Luekens, Oviedo Briones.
- Web search: 2 queries (which zeros carry the eigenvalue; prolate energy outside the interval with the profile 1/(x√(x²−1))): nothing with this law.

### (d) Not read

Dunster's paper itself (abstract only; the formula as quoted by Connes–Kastoris). Joubert's and Mori's notes (only Botha's account). Botha's proofs (statements only). The classical literature on prolate functions outside the interval (Slepian 1965, Fuchs 1964, Bonami–Karoui) was not opened; a sentence equal to "the leaked energy is distributed like dx/(x√(x²−1))" may exist there.

---

## C9b. Closed form for the constant: T_k = 1/√(1 − x_k²) − 1, so C_k → 1/√(1 − x_k²)

### (a) Status: NOT FOUND as a formula (the split and its numbers are public)

- KNOWN: the split of the constant into an integral part and a sum over the other zeros (rStation paper 80, eq. (3.2′); Chehda, exact identity), and tables of the ratio that agree with our closed form within 2 to 13% (my arithmetic).
- NOT FOUND: any closed form or asymptotic for the sum over the other zeros, or the factor 1/√(1 − x²) (in rStation's variable 2/√(4 − v²)). Chehda lists control of this sum as an open question; paper 80 calls its leading part "a lower estimate, not an approximation with a controlled error". Paper 81 and the later rStation papers (83, 84, 85, 89) do not treat the displacement at all.

### (b) Evidence

**rStation paper 80** (v3), §3:

> "Define $S_k=\sum_{j\ne k}F(\gamma_j)^2\frac{2\gamma_k}{\gamma_j^2-\gamma_k^2},\qquad I_k=\mathrm{PV}\!\int_0^\infty F(x)^2\frac{2\gamma_k}{x^2-\gamma_k^2}\,dx,\qquad \lambda=\frac{\sum_{\gamma>0}F(\gamma)^2}{\int_0^\infty F(x)^2\,dx}.$"

> "$\varepsilon_k=\frac{S_k+|\lambda I_k|}{F'(\gamma_k)^2}\qquad\text{when } I_k<0. \tag{3.2'}$ Once $\gamma_k$ lies beyond the bulk of $F^2$ , $\lambda I_k\approx-(2/\gamma_k)\lambda\int_0^\infty F^2=-L\mu_1/\gamma_k$ . Dropping $S_k$ then gives the leading part $\varepsilon_k\approx\frac{L\,\mu_1}{\gamma_k\,F'(\gamma_k)^2}. \tag{3.2}$ (3.2) is a lower estimate, not an approximation with a controlled error. The ratio of the actual displacement to (3.2) is $1+S_k\gamma_k/(L\mu_1)$ to within 0.5%. The table gives it at $\chi_{-7}$ , $L=2.0$ , $K=160$ ."

Table: u = 0.4, 1.0, 1.4, 1.58, 1.65 → actual / (3.2) = 1.04, 1.18, 1.47, 1.77, 2.0. "So $S_k$ is negligible only for $u\lesssim0.5$ . Near the edge it is as large as the integral term." Abstract: "Its leading part $L\mu_1/(\gamma_k F'^2)$ is low by a factor of 1.04–1.77 over that range."
My arithmetic: 1/√(1 − u²/4) at these u is 1.021, 1.155, 1.400, 1.631, 1.769 (their run has d = 7.8, a small cut-off). No formula for S_k appears anywhere in paper 80 (every passage with S_k was read); the page has no "√(4 − v²)" outside H_2.

**rStation paper 81 and later.** Keyword search of papers 81, 83, 84, 85, 89 and posts 46, 47 for "displacement", "S_k", "tracking error" and for the factors 2/√(4 − v²), (4 − v²)^(−1/2), √(1 − x²): no hit about the displacement constant. (√(4 − v²) occurs there only inside H_2.)

**Chehda** (see C9a), abstract and §3:

> "$\delta_j:=\gamma_j-t_j \;=\; \frac{t_j\,\bigl(\eps\,G_j-S_j\bigr)}{E'(t_j)^2}\,\bigl(1+O(\delta_j)\bigr),$ where $G_j=\sum_n c_n^2/(a_n^2-t_j^2)$ is an explicit finite sum over the ground-state coefficients and $S_j$ is a sum over the remaining zeros of $\zeta$."

Chehda's table of the normalised displacement (X = 13, N = 80) has the column "$S_jt_j^2/\eps$" (this is our T_k): 0.00394, 0.01249, 0.02197, 0.0691, 0.1427, 0.2967, 0.4399 for zeros 1, 3, 5, 12, 20, 30, 36, and the column "$\delta_jt_jE'^2/\eps$": −1.0700 … −1.4410. Text: "the contribution of $\mu_z$ grows as $t_j$ approaches the region where the unreproduced zeros carry the mass of $\eps$. The two-term truncation of $\int t^2/(z^2-t^2)\,d\mu_z$ is accurate at low height and needs higher moments near the edge of the reproduced range." Chehda gives only a formal moment expansion ("we regard \eqref{eq:expansion} as an asymptotic or heuristic description, not as a theorem"), and says: "It does not give an a priori estimate of $\eps$, of $S_j$ or of the ratio $E'/\Xi'$"; open question (i), quoted in C9a.
My arithmetic: 1/√(1 − x²) − 1 at these zeros (c = 13) is 0.00376, 0.01193, 0.02096, 0.0656, 0.1345, 0.2748, 0.3999; Chehda's values are 1.05 to 1.10 times these (N = 80 there, close to N* = 67; `FINDINGS.md` F28.8 reports 1.003 to 1.12 at c = 13 with a larger matrix).

**ACL**: "$\vert t_j-\gamma_j\vert$ is proportional to $\epsilon_\lambda(1)$, uniformly in $j$" and the exponent −1.9; no constant in closed form. **Luekens** §5.4 and **Groskin** (C5): the first zero only. **Botha**: tail sums over zeros, no displacement of zeros.

### (c) Queries

- rStation: all passages of paper 80 with S_k, I_k, (3.2), (3.2′); keyword search described above in papers 81–99 and posts 46, 47; all pages for "\sqrt{4-v^2}" (papers 81, 83, 84, 85, post 47: all inside H_2).
- Zenodo: `("Weil form" OR "Weil quadratic form") AND ("displacement" OR "zero error" OR "tracking error") AND ("closed form" OR asymptotic OR "sum over the other zeros" OR "remaining zeros")` (1, Chehda); the C5 query (1, Chehda).
- arXiv: the C5 and C9a queries; ACL TeX.
- Web search: 1 query (zero displacement identity, sum over the remaining zeros, closed form, 1/√(1−x²), 2/√(4−v²)): nothing.

### (d) Not read

The supplement and logs of paper 80; Chehda's code; Durmagambetov (abstract only: "residues F_z(γ)/Ξ'(γ) of one sign").

---

## Status table

| Claim | Status | Closest public source (date) | What is still not found |
|---|---|---|---|
| C1 index by parity | **PARTLY KNOWN** | Luekens, Zenodo 23870366 (1 Nov 2026): odd character, "index 1 … power 3/2", measured about 2; "e−4πc/q" | even characters (index 0, power 1/2); a fit that fixes 3/2 |
| C2 9/2 → 7/2 | **NOT FOUND** (two side facts KNOWN) | paper 80 v3 unchanged; rStation 89 (2 Nov): odd state is not the lowest; rStation 68 (28 Oct): parity alternation | any correction or re-measurement of the power |
| C3 factor law, even characters | **PARTLY KNOWN** | rStation 81, 83–85 (31 Oct–1 Nov): same curve and d for all real primitive characters, trial functions only | the law on the true ground state of even characters; F/Λ ≈ exp(d g) |
| C4 ε against N | **PARTLY KNOWN** (mostly known) | Luekens (1 Nov): N* = 2c ln c, "1.5–1.8 times above the large-N limit"; ACL (9 Nov) | the numbers at N/(c ln c) = 8, 16, 32; one limit curve |
| C5 1/c correction | **PARTLY KNOWN** | Groskin, arXiv:2605.20224v4: C(c) "approximately linearly in log(c)", derivation open | the formula 1 + ⟨t²⟩/(8πc) |
| C6 window, not primes; DH | **PARTLY KNOWN**; cut-off **KNOWN** | rStation 86 (1 Nov): "1.71 <= a_DH < 1.7125" (c* in [30.569, 30.723)); rStation 66; Ismail (19 July); rStation 80 §8 | factor law measured on DH; closest-to-zero state with the off-line zeros as complex zeros |
| C7 new items 22–25 Dec | nothing relevant | — | — |
| C8a count above the edge | **PARTLY KNOWN** | rStation 81 Lemma 3.1 (31 Oct): ρ(U) = log(1+e^(−2φ)), D_ex; ACL counts 134, 93, 72 | true ground state follows it; the second term |
| C8b turning point | **PARTLY KNOWN** | Connes–Moscovici arXiv:2112.05500: H_λ(p,q) = (p²−λ²)(q²−λ²), used for the negative spectrum | turning point at 4πc in the dilation variable; the two regimes |
| C8c lines at ln q | **PARTLY KNOWN** | Botha (31 Oct): kinks at L − log n, n a prime power with log n < 2L; "Fourier amplitude about c_n/log t" | the lines in the zero positions above 4πc |
| C9a arcsec law | **PARTLY KNOWN** | Botha (31 Oct): "π T Z(T) = A_+² + A_−² + O(1/log T)" (the far tail, a theorem); Chehda (29 Nov): partial sums 0.538, 0.835, 0.864; "almost entirely carried by zeros outside the reproduced range" | the arcsec form; two thirds between 4πc and 8πc |
| C9b constant 1/√(1 − x²) | **NOT FOUND** (split and numbers KNOWN) | rStation 80 eq. (3.2′) and table 1.04–2.0; Chehda table "S_j t_j²/ε" (29 Nov), control of S_j listed as open | any closed form for the sum over the other zeros |

## Limits of this check

1. **"Not found" means not found by these searches.** arXiv was searched by title and abstract only (no full-text search). Zenodo was searched through its API in titles and descriptions. A statement inside a PDF with other key words can be missed. Luekens' §9 was found only because the record's description mentions Dirichlet L-functions.
2. **rStation**: all 355 papers and 141 posts were downloaded as pages and searched by keyword; only papers 66, 68, 80, 81, 83–86, 89 and post 46 were read in the parts that matter. 60 more papers and 25 posts mention Davenport–Heilbronn and were not read. Comment threads were read only for posts 46 and 47.
3. **Preprints.org was not contacted** (it refuses automated access). The Durmagambetov preprints are known only from the abstract (earlier notes) and from web-search summaries.
4. **Quotes from PDFs** were taken from text made by a converter; formulas in such quotes can have lost their layout (for example "e−4πc/q" for e^(−4πc/q)). Quotes from TeX and from rStation pages keep the source's own mark-up.
5. **Read as descriptions only**: Andrews (21766223), Spark, Geiger, Berzai, Mondal, Rodarte, Gifford, and all the Zenodo items of 22–25 Dec except Thrussell.
6. **My own algebra and arithmetic are marked as such** and are not quotes: the conversions a ↔ c; the identity −d·D_ex(2 cosh w) = our main term; the comparison with ACL's counts 134, 93, 72; the comparison of Luekens' and ACL's N-steps with our numbers; the remark that our symbol is the Connes–Moscovici Hamiltonian in other variables; for C9: the step from Botha's tail law to a share (it uses ε ∝ c^(9/2) e^(−4πc) and ignores the jumps at prime powers), the step from Dunster's envelope to dz/(z√(z²−1)), and the comparisons with Chehda's and rStation paper 80's tables (zero heights taken from standard tables). They were checked with a few lines of plain arithmetic, no project code.
7. One arXiv query with a date filter (`abs:zeta AND abs:zeros AND submittedDate:[…]`) returned 0 where other date-filtered queries worked; the arXiv date filter was therefore not relied on alone (the newest items of each key phrase were also listed without a filter).
8. Web search covers one region only and returned mostly the known arXiv papers. GitHub was searched for repositories only (code search needs a login).
9. Versions: paper 80 v3 and paper 81 v2 were the current versions on 25 Dec 2026; ACL v1; Connes–Kastoris v1; Luekens v1.1; Oviedo Briones V3.0; Botha v0.2.0. Later versions may differ.
10. Nothing was posted, uploaded or commented anywhere. No project script was run. Downloaded files were only read as text.
