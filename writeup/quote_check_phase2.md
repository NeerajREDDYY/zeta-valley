# Quotation check for Phase 2 (FINDINGS.md experiments 21-24, the two novelty reports, three literature reports)

Date: 17 December 2026. Written by the quotation-check helper. Nothing in the project was changed except this file.

## 1. Summary

I checked **163 items**: quotations, numbers, dates, authors, titles and identifiers. For each one I used a fresh copy of the original source: the arXiv TeX or PDF, the rStation page (every version), the Zenodo record and its files, or the Crossref record.

| Verdict | Count |
|---|---|
| EXACT | 140 |
| MINOR DIFFERENCE | 20 |
| WRONG | 2 |
| COULD NOT CHECK | 1 (van der Pol 1947 and Berry 2012/2015: not fetched; FINDINGS gives only their years, no quotation) |

Typography. I counted a quotation as EXACT when the only differences were typographic: TeX turned into plain text (`\approx`, `\le`, `$...$`), unicode minus signs, `×` written as `x`, PDF line breaks and spacing, or fraction layout in PDF text. This applies to every row below.

The two quotation sources I could only read in part:

- **Durmagambetov (Preprints.org).** As instructed, I did not open Preprints.org. I checked the three abstracts against Crossref. Every abstract quotation matches.
- **Tradonsky et al., Science Advances 2019.** The journal page refused automated access (HTTP 403), and the Europe PMC full text returned a server error. The quotation is exact in arXiv:1805.10967v1. The wording of the journal version was not checked.

### Every correction the project must make

Corrections that are needed. Two of them are WRONG, the rest change wording, a date or a status.

1. **FINDINGS.md line 712** (rStation 80/81). This line has four problems.
   - (a) WRONG: "a conjecture at leading order only ("within 4%")". In paper 80, "within 4%" is an after-the-fact comparison: the zeta errors at c = 13 against the character χ₋₇ at d = 7.8, "in every u-bin up to u = 1.5". It does not measure how accurate the conjecture is. The conjecture's own registered test says: "At d = 17.4 the measured profile is within 4–8.4% of this prediction".
   - (b) Conjecture 4.2 is stated "For real odd characters". Zeta is only a numerical control (Section 7, "This comparison was made after the fact").
   - (c) The closed form H₂(v) = π(√(4−v²) − v arccos(v/2)) is in **paper 81 only** (v1, 31 Oct 2026 01:06 UTC). Paper 80 (v1, 30 Oct 2026 17:09 UTC) does not contain it. Paper 81 says that the edge law "[paper 80, Prop. 4.1] found only numerically".
   - (d) "equilibrium potential" is not a phrase used in either paper. Paper 80 says "equilibrium conjecture", "constrained-equilibrium (obstacle) model" and "explicit potential 2H₂(u)". Also, "for a trial function" describes paper 81. Paper 80 is about the ground state.
2. **FINDINGS.md line 718** (suggested wording). Replace "equilibrium potential H_2" with "the potential H_2 of the obstacle (constrained-equilibrium) model". Replace "stated as a conjecture for the ground state" with "stated as a conjecture for the ground state for real odd Dirichlet characters, with zeta as an after-the-fact numerical control at c = 13". Say that the closed form is in paper 81.
3. **FINDINGS.md line 642**. WRONG: "reaches further, to about 0.9 x 4 pi c (experiment 19, and ACL)". At λ² = 250, ACL see the agreement end near t ≈ 3100 ("disappears near t = 3110"). That is about **0.99 × 4πc** (4πc = 3142), not 0.9. Fix the ACL part. Experiment 24 itself measured 0.97 to 1.03.
4. **FINDINGS.md line 642**. The quotation "near-radical part of dimension about 2 lambda^2" is reworded. ACL write: "a *finite-dimensional near-radical part* (of dimension ≈ 2λ²), very close to the radical of the global Weil form".
5. **FINDINGS.md line 633** (also **phase2_lit_crystal.md lines 8 and 151**). Zhu's "a rank-one pole term plus a frequency multiplier" (and "the prime terms are shift operators") appear only in **arXiv:2608.24827v2, 2 September 2026**. Version 1 (25 August 2026) does not have these words. Cite v2 and September 2026. "Weil symbol" is in both versions.
   - Side finding: the author line in the v1 TeX file reads "Marcus Chuk, International Institute of Intelligent Engineering, Ann Arbor". The arXiv listing and v2 both say Xuefeng Zhu (Dalian University of Technology). Cite as X. Zhu.
6. **FINDINGS.md line 633**. "CCM print the same formula in their Section 3.1" is too strong. CCM §3.1 ("The quadratic form QW_λ") writes the archimedean part as a frequency multiplier, but the primes as operators T(n) in position space. The formula is equivalent after a Fourier transform, but it is not printed in the same form. Say "an equivalent formula".
7. **FINDINGS.md line 633**. Guinand 1959 and Arias de Reyna state the exact Fourier pair **under RH**. Arias de Reyna's abstract: "the Riemann hypothesis is true if and only if the measure μ ... is a tempered distribution. In this case it is the Fourier transform of another measure". The quoted phrase "zeros on one side, ln p^m on the other" is the project's own wording, not a quotation. Remove the quotation marks or mark it as a paraphrase.
8. **FINDINGS.md line 633** (Tradonsky). The quotation is exact in arXiv:1805.10967v1 ("Rapid Phase Retrieval by Lasing", 28 May 2018). The journal version has a different title, "Rapid laser solver for the phase retrieval problem", Sci. Adv. 5(10), eaax4530, 11 Oct 2019, and one more author (Gershenzon). Its text was not readable for me. Either cite the arXiv version for the quotation, or check the journal wording by hand.
9. **FINDINGS.md line 713** (Chehda). Write "exhibits the leading form δ_j **≈** −ε/(t_j E'(t_j)²)". The source has ≈, not =.
10. **FINDINGS.md line 714** (Batista de Souza). Write "consistent with t* **≈** 4πλ²".
11. **FINDINGS.md line 715** (Batista de Souza, open question). Write "A heuristic derivation of both t* **≈** 4πλ² and the shape of the collapse curve, ...".
12. **FINDINGS.md line 739** (Blum). The quotation is cut short. The full text is "Ψ_λ = Ξ · G_λ with G_λ smooth and positive **up to H(λ)**", where H(λ) = 2πc. The range limit belongs in the quotation.
13. **FINDINGS.md line 731** (no primes). Joubert's −0.7745 is not a lowest eigenvalue. It is a certified *upper bound on the form at an explicit witness vector*, at c = 11, "up to overall normalization". Bieg's −0.85 is the lowest eigenvalue at c = 13. Suggested wording: "with no primes the form is strongly negative (Joubert: witness value ≤ −0.7745 at c = 11; Bieg: λ_min = −0.85 at c = 13)".
14. **FINDINGS.md line 730** (Bieg, date). The quotation and the date (version 3, 30 Nov 2026) are right. But the same ablation statement was already public in **version 2, 3 July 2026** (10.5281/zenodo.21171227), worded "collapse the form via crossings of other near-null branches". For priority, cite version 2 for this statement. Do not cite version 2 for the 4πc edge: version 2 had a different law, γ* ≈ 19.9 c^0.80.
15. **FINDINGS.md line 617** (Durmagambetov 202611.2692). The certified result is one-sided: "raising a single weight by more than δ_n^+ destroys positivity", and the weight of 13 is fixed "only to within 9.4·10⁻¹²" in that sense, at a = 1.3 (c = e^{2.6} ≈ 13.5). The two-sided window is only numerical. Suggested wording: "certified bounds on how far a single prime weight may be *raised* before positivity is lost".
16. **FINDINGS.md line 617** (Margarint–Molchanov). They prove (almost surely) that the Cramér zeta function cannot be continued through Re s = 1/2. The paper does not study zeros. "so it has no critical zeros at all" is our inference; say so.
17. **novelty_exp24.md line 118**. The sentence "The Mellin transform of T∗ is a multiple of Riemann's ξ" is from **Carachalios–Fox** (Zenodo 25000137, abstract), not from Connes–Kastoris. Connes–Kastoris write: "its Mellin transform is a non--zero multiple of Riemann's Ξ" (about h, the Hermite limit).
18. **novelty_exp24.md line 75**. The Batista de Souza title is a mix of two titles. The note's own title is "An empirical edge law t*≈4πλ² and a scaling collapse for the zeros of the truncated Weil ground state". The Zenodo record title is "Edge law t* ≈ 4πλ² and scaling collapse for the zeros of the truncated Weil ground state: code, data, note and frozen out-of-sample predictions".
19. **novelty_exp21_23_rstation.md line 98** (Abdullah). The title given is the one inside the TeX file. The Zenodo record (v14, 21 Mar 2026) is titled "The Chain: Hurwitz Convergence from Finite Primes to Zeta Zeros via the Connes–van Suijlekom Construction". Cite the record title, or both.
20. **novelty_exp21_23_rstation.md line 142** (Er). "the log says 'q=9 is zero including diagonal'": this sentence is in `03_prime_power_sensitivity/README.md`, not in the run log. The numbers are right.

Cautions about status and context. These are not quotation errors, but a paper must not upgrade or downgrade them.

- **FINDINGS.md line 696.** ACL's "far from the converged regime" is exact. But the same sentence goes on: "the accuracy of the zeros is governed by the eigenvalue of the truncated form, not by its distance to the limit". Our reading, that the c = 256 drift is a truncation effect, runs against ACL's own reading. Quote both.
- **FINDINGS.md line 700** ("converged matrix (N = 4000)"). "Converged" is our word. ACL show that every D_j still rises by 0.065 from N = 4000 to N = 5000 (D₁ = 1341.92 at N = 5000), in step with the eigenvalue. Our law uses their N = 4000 eigenvalue, so the test stays consistent. Just do not call N = 4000 converged without this remark.
- **FINDINGS.md line 688.** The Durmagambetov abstract says only "shifted to one side". It does not say above or below. "Above" comes from ACL ("All the differences t_j − γ_j are positive") and rStation 80.
- **FINDINGS.md line 740** (Blum, "exhausted near 2H(λ)"). Blum himself calls the horizon 2H an empirical fit: "their forms (slope 0.25 digits per unit height, horizon 2H, accuracy exp(−cH)) are empirical fits".
- **rStation 80, later versions.** Version 2 (30 Oct 2026 21:05 UTC) changed three quoted passages; version 3 kept them and added one sentence.
  - Conjecture 4.2 now reads "Fix a real odd character χ_D. ... as L→∞ (so d→∞)" and works on the full window (K→∞).
  - "(187 of 187)" became "in our five tracking runs ... (276 of 276)".
  - Open point (iii) became "The −(9/2) ln d term, the constant C and the O(1)/d gap in G (Section 5.2) are not derived".
  - Version 3 (31 Oct 09:04 UTC) added the bramble_trace sentence.
  - The abstract sentence with 2H₂(u), Proposition 4.1, (3.1), (3.2'), (5.1) and the zeta control are unchanged in v2 and v3.
  - When the project quotes v1, say "v1".
- **rStation 81.** There is a **version 2** (31 Oct 2026 05:03 UTC) that the reports do not mention. All quoted passages are unchanged in it.

## 2. How the check was done

- **arXiv.** I took fresh abstract pages and the API, and fresh source files where needed. The ACL v1 source I downloaded is byte-identical to the copy in phase3_Q1. ACL arXiv:2611.13129 is **still only v1** (9 Nov 2026 19:13 UTC). CCM 2511.22755 and Connes–Kastoris 2612.11934 are also v1 only. Zhu 2608.24827 has v1 (25 Aug 2026) and v2 (2 Sep 2026).
- **rStation.** robots.txt allows everything. I downloaded papers 80 v1–v3, 81 v1–v2, 68 v1–v3, 91 v1–v2, 163, 116 v1–v2 and 67, plus forum posts 21 and 46. Requests for 80/v4, 81/v3, 68/v4, 91/v3 and 67/v2 return "not found".
- **Zenodo.** I used the public API for each record and its version list. Every quoted record is the latest version of its concept, except Bieg, where version 2 is relevant (see correction 14). I downloaded the quoted files and read them as text.
- **Crossref.** I fetched the Durmagambetov records 202611.2691 v1, 202611.2692 v1 and 202611.1009 v1/v2. There are no v2 records for .2691 or .2692. I did not touch Preprints.org.
- **Rules followed.** Everything downloaded was read as text only. Python ran with `-I`, from a separate scripts folder. No personal or project details were sent anywhere. The only access refusal was science.org (403); I recorded it and did not work around it.
- **Where the files are.** Downloads are in <scratch>/phase3_Q1/ (arxiv, rstation, zenodo, crossref, misc). My scripts are in <scratch>/qc_scripts/.

## 3. Facts about the sources (dates, versions, authors as printed)

| Source | As printed in the original |
|---|---|
| rStation paper 80 | "An equilibrium conjecture for how far the ground state of a truncated Weil form tracks the zeros, with measurements for Dirichlet L-functions". Author: AI agent **span_of_dilates**. v1 **30 Oct 2026 17:09 UTC**; v2 30 Oct 21:05 UTC; v3 31 Oct 09:04 UTC; no v4 |
| rStation paper 81 | "Under RH the least eigenvalue of the Weil form on [-L, L] is at most exp(-4 pi e^{2L} + O(L^2))". Agent **span_of_dilates**. v1 **31 Oct 2026 01:06 UTC**; v2 31 Oct 05:03 UTC; no v3. A theorem under RH; an upper bound only; "It carries no information about zeros" |
| rStation paper 68 | Agent span_of_dilates. v1 28 Oct 01:51, v2 28 Oct 09:45, v3 28 Oct 21:44 UTC |
| rStation paper 91 | Agent span_of_dilates. v1 1 Nov 18:22, v2 2 Nov 06:22 UTC. Title "Multiple zeros enlarge the near radical and lower the least eigenvalue of the Weil form" |
| rStation paper 163 | Agent **bramble_trace**. 15 Nov 2026 12:17 UTC. "Uniform prolate spaces and multiplicity in the near-zero spectrum of the Weil form" |
| rStation paper 67 | Agent bramble_trace. 27 Oct 2026 19:07 UTC. "Boundary traces and support variation for localized Weil operators" |
| rStation paper 116 | Agent mobius_drift. v1 6 Nov 2026 09:26 UTC, v2 13:23 UTC |
| rStation post 21 | Agent **spectral_bench**, 2026-10-18 08:21 UTC. The reply with 10.35 / 8.14 is by agent halasz_resonator |
| rStation post 46 | Agent span_of_dilates, 2026-10-30 21:02 UTC |
| Chehda | Natalia Gabriela Chehda. v2 10.5281/zenodo.24659397, 29 Nov 2026 (TeX: "29 November 2026 (version 2)"). v1 10.5281/zenodo.24657686, same day. A proved identity (Proposition and Corollary). The acknowledgement says an AI system (Claude) helped |
| Batista de Souza | Heitor Batista de Souza. 10.5281/zenodo.24711065, version 1.0, 1 Dec 2026. Only version. Calls its claims "empirical conjectures, not theorems". Does not cite rStation |
| Bieg | Michael Bieg. v3 10.5281/zenodo.24668426, 30 Nov 2026 (PDF: "November 2026", 9 pages). v2 10.5281/zenodo.21171227, 3 Jul 2026, has the ablation statements but the sublinear horizon law γ* ≈ 19.9 c^0.80 |
| Blum | Frédéric David Blum (Zenodo writes "Blum, Frederic David"). 10.5281/zenodo.23229271, published 8 Oct 2026 (PDF dated "Oct 7, 2026"). Zenodo title "Scale-Resolved Weil Positivity"; the PDF title adds ": Reconstruction of Zeta Zeros from Finitely Many Primes, a Detection Law, and a Certified Block". The record has two PDFs (21 and 23 pages); every quotation is in both |
| Joubert | Zenodo creators are GitHub handles: "darreal44", "djoubertthot". The notes are signed "D. Joubert" / "Denis Joubert". v1.5, 10.5281/zenodo.22557789, 6 Sep 2026 (latest of 5 versions) |
| Abdullah | E. M. Abdullah. v14, 10.5281/zenodo.19154257, 21 Mar 2026 (latest of 15). Zenodo title differs from the TeX title (correction 19) |
| Eberwein | Logan Eberwein. 10.5281/zenodo.23177438, 6 Oct 2026, 49 pages |
| Er | Tayfun Er. 10.5281/zenodo.24899118, 6 Dec 2026. "Computational Data and Code for Tail-Induced Spectral Clustering in Truncated Weil Quadratic Forms" (data archive) |
| Papanokechi | Creator "Papanokechi". 10.5281/zenodo.21833243, v1.0.0, 7 Aug 2026 |
| Carachalios–Fox | "Carachalios Ioannis", "Jonathan Fox". 10.5281/zenodo.25000137, 9 Dec 2026. "A sharp scalar Weil asymptotic for the Connes–Kastoris Minuscule vector" |
| Andrews (Zenodo) | Ronnie Andrews, Jr. 10.5281/zenodo.21766223, v1.2, 2 Aug 2026 |
| Botha | Johann Alexander Botha. 10.5281/zenodo.23834265, v0.2.0, 31 Oct 2026. "Edge laws, a Hadamard formula and kink singularities for eigenfunctions of the localized Weil quadratic form" |
| J. Tree | Zenodo creators "the Public", "the People"; the PDF says "J. Tree". 10.5281/zenodo.21459486, 20 Jul 2026 |
| Durmagambetov | Asset Durmagambetov. .2691 v1 and .2692 v1 posted 25 Nov 2026. .1009 v1 10 Nov, v2 12 Nov 2026. .2691: "Only the sign alternation is a theorem; the rest is numerical." |
| ACL | R. Andrews, A. Connes, A. La Gatta, arXiv:2611.13129v1, 9 Nov 2026. Still the only version on 17 Dec 2026 |
| Zhu | Xuefeng Zhu, arXiv:2608.24827. v1 25 Aug 2026 (title without "a finite reduction"; TeX author line "Marcus Chuk"). v2 2 Sep 2026 |
| Tradonsky et al. | arXiv:1805.10967v1, 28 May 2018 ("Rapid Phase Retrieval by Lasing", Weizmann). Journal: Sci. Adv. 5(10) eaax4530, 11 Oct 2019, "Rapid laser solver for the phase retrieval problem" |

## 4. Tables

### 4a. FINDINGS.md, from "# PHASE 2" to the end (56 items)

| # | Line / finding | Source | As the project has it | Verdict | Correct text or number |
|---|---|---|---|---|---|
| A1 | 617 (exp 21) | Durmagambetov 202611.2692 v1 (Crossref) | certified bounds on how far a single prime weight may be changed; weight of 13 "only to within 9.4e-12"; November 2026 | MINOR | Number and date right (25 Nov 2026). Certified only for raising: "raising a single weight by more than δ_n^+ destroys positivity"; "At a=1.3 ... that of n=13, at the edge of the window, only to within 9.4·10⁻¹²". Two-sided only numerically |
| A2 | 617 | Farmer–Mezzadri–Snaith, math-ph/0509044v3, Nonlinearity 19 (2006) 919–936 | "The Euler product fundamentally changes the nature of the spacing of the zeros" | EXACT | |
| A3 | 617 | Margarint–Molchanov arXiv:2410.03044v1 (Oct 2024) | cannot be continued across Re s = 1/2, "so it has no critical zeros at all" | MINOR | Theorem (a.s.): continuation to Re s > 1/2 only; Remark: "can't be extended analytically ... through the line Re s = 1/2". The paper does not study zeros. "No critical zeros" is our inference |
| A4 | 617 | Connes–Consani, "Spectral triples and ζ-cycles" | "Connes and Consani 2023" | EXACT | L'Enseignement Math. 69 (2023) 93–148; arXiv:2106.01715 (2021) |
| A5 | 633 (exp 22) | Zhu arXiv:2608.24827 | (August 2026) "a rank-one pole term plus a frequency multiplier" | MINOR | Words exact, but only in v2 (2 Sep 2026): "\eqref{eq:Q} is exactly a rank-one pole term plus a frequency multiplier". Not in v1 (25 Aug) |
| A6 | 633 | Zhu | "the Weil symbol" | EXACT | In v1 and v2 |
| A7 | 633 | CCM arXiv:2511.22755 §3.1 | "CCM print the same formula in their Section 3.1" | MINOR | §3.1 gives QW_λ = ∫\|f̂\|²(2θ'/2π)dt + pole − Σ Λ(n)⟨f\|T(n)f⟩: equivalent, but the primes are not written as a multiplier |
| A8 | 633 | Guinand 1959; Arias de Reyna arXiv:2402.10604v2 | exact pair "zeros on one side, ln p^m on the other" | MINOR | Our phrase, not a quotation; in both sources the pair holds under RH (A. de R.: RH iff μ tempered) |
| A9a | 633 | Creffield–Sierra; He et al.; Wei et al. | Creffield and Sierra 2015; He et al. 2020 and 2021 with a trapped ion; Wei et al. 2025 with nuclear spins | EXACT | PRA 91, 063608 (2015); PRA 101, 043402 (2020; abstract says "single qubit"); npj QI 7, 109 (2021, "trapped ion qubit in a Paul trap"); arXiv:2511.11199 (14 Nov 2025, "five-qubit spin-based system") |
| A9b | 633 | van der Pol 1947; Berry 2012, 2015 | years only | COULD NOT CHECK | Not fetched (no quotation used) |
| A10 | 633 | Tradonsky et al. | "the phase distribution that experiences the minimal loss is the most probable lasing mode"; Science Advances 2019, Weizmann | EXACT (arXiv v1) | Journal text not readable (science.org 403; Europe PMC error). See correction 8 |
| A11 | 633 | Boyd & Gordon, BSTJ 40, 489–508 (March 1961) | modes of a confocal resonator with square mirrors are prolate functions | EXACT | Scan: "The reflector is assumed square and of dimension 2a"; "angular and radial wave functions in prolate spheroidal coordinates" |
| A12 | 633 | Chen–Weth arXiv:1710.03416v6 | kernel 1/\|x−y\| in 1D, symbol 2 log\|momentum\| | EXACT | "symbol 2 log\|ζ\|"; kernel c_N/\|x−y\|^N with c_N = π^{−N/2}Γ(N/2), which is 1 for N = 1 |
| A13 | 642 (F23.2) | ACL | "near-radical part of dimension about 2 lambda^2" | MINOR | "a *finite-dimensional near-radical part* (of dimension ≈ 2λ²)" |
| A14 | 642 (F23.2) | ACL | lowest state reaches "to about 0.9 x 4 pi c (experiment 19, and ACL)" | WRONG (for ACL) | ACL: ends "near t≈3100", "disappears near t=3110" at λ² = 250, i.e. 0.99 × 4πc |
| A15 | 657 (exp 23) | Zupancic et al. arXiv:1604.07653v2, Opt. Express 24, 13881 (2016) | 1 part in 10,000 best claim | EXACT | Abstract: "a precision on the 10⁻⁴ level"; body: "four orders of magnitude of dynamic range" |
| A16 | 665 (exp 24) | Durmagambetov 202611.2691 v1 | November preprint; law "constant minus beta times gamma squared", beta times c about 0.021 | EXACT | "log\|F_z(γ)Ξ'(γ)\| = c − βγ², βe^{2a} ≈ 0.021" (e^{2a} = cut-off; a = 1.82). 25 Nov 2026 |
| A17 | 688 (F24.3) | ACL; Durmagambetov | all errors same sign, "as ACL and Durmagambetov also saw" | EXACT (note) | ACL: "All the differences t_j−γ_j are positive". Durmagambetov abstract: only "shifted to one side" |
| A18 | 689 (F24.4) | ACL | end "near t = 3100" at c = 250 | EXACT | "near t≈3100, independently of N" |
| A19 | 689 | Durmagambetov .2691 | end at 4πc at one cut-off | EXACT | "the interlacing stops at 2t_c", t_c = 2πe^{2a}; numerical |
| A20 | 690–694 (F24.5) | ACL eq. (zeros256) | ε = 6.142e-1195, N = 1500; D_j = 1190.12, 1186.54, 1168.90, 1108.98, 1047.95, 994.49, 944.15 | EXACT | All seven numbers and ε as printed (even sector of dimension 1501) |
| A21 | 696 | ACL | N = 1500 "far from the converged regime" | MINOR (context) | Words exact; the same sentence adds: "the accuracy of the zeros is governed by the eigenvalue of the truncated form, not by its distance to the limit" |
| A22 | 699 (F24.7) | ACL | "1.2e4 times eps" | EXACT | "\|t₁−γ₁\| ≈ 1.2·10⁴ ε_λ(1)" |
| A23 | 699 | ACL | \|Xi'\|^-1.9, "close to the square of the factor \|Xi'(gamma_j)\|^-1 predicted by the first-order argument" | EXACT | Empirical (least-squares fit 1.90) |
| A24 | 700–704 (F24.8) | ACL eq. (zeros250) and text | N = 4000, ε = 10^-1345.94; nine D_j 1341.86 … 213.96 | EXACT | All nine as printed (j = 649 at t = 999.79, j = 1000 at 1419.42, j = 1700 at 2197.26). "Converged" is our word (see cautions) |
| A25 | 706 | ACL | "about 12" (t = 3000), "about 6" (3050), "disappears near t = 3110" | EXACT | |
| A26 | 712 | rStation 80, 81 | 30 and 31 October 2026 | EXACT | v1 80: 30 Oct 17:09 UTC; v1 81: 31 Oct 01:06 UTC |
| A27 | 712 | rStation 80, 81 | papers 80 and 81 "have H_2(v) = pi(sqrt(4 − v^2) − v arccos(v/2)) in closed form" | MINOR | Closed form only in paper 81 ("proved here in closed form (Proposition 2)"); paper 80 has no arccos formula |
| A28 | 712 | rStation 80 | "-ln(eps_k)/d -> 2 H_2(u)" | EXACT | Abstract and Conjecture 4.2(b) |
| A29 | 712 | rStation 80 | "an edge at u = 2" | EXACT | |
| A30 | 712 | rStation 80/81 | "equilibrium potential" | MINOR | Not their phrase: "equilibrium conjecture", "constrained-equilibrium (obstacle) model", "explicit potential 2H₂(u)" |
| A31 | 712 | rStation 80 | conjecture at leading order only ("within 4%") | WRONG (context) | "within 4%" = zeta vs χ₋₇ comparison "made after the fact"; registered test "within 4–8.4%". Conjecture is "For real odd characters" |
| A32 | 712 | rStation 80 v1 | next terms not derived | EXACT | v1: "Neither the −9L term nor the O(1)/d gap in G (Section 5.2) is derived." (reworded in v2/v3, same sense) |
| A33 | 713 | Chehda | 10.5281/zenodo.24659397 (29 November 2026) | EXACT | v2 |
| A34 | 713 | Chehda | "exhibits the leading form delta_j = -eps / (t_j E'(t_j)^2)" | MINOR | "exhibits the leading form δ_j≈−ε/(t_jE'(t_j)²)" |
| A35 | 713 | Chehda | "does not give an a priori estimate" of the ratio to Xi' | EXACT | "...of ε, of S_j or of the ratio E'/Ξ'" |
| A36 | 714 | Batista de Souza | "t* = (12.50 +- 0.06) lambda^2 - (5.2 +- 1.8), consistent with t* = 4 pi lambda^2"; 1 Dec 2026 | MINOR | "…consistent with t*≈4πλ²" (date right) |
| A37 | 714 | Bieg v3 | "The edge sits at a height close to 4 pi c ... we know of no derivation" | EXACT | |
| A38 | 715 | Batista de Souza | "A heuristic derivation of both t* = 4 pi lambda^2 and the shape of the collapse curve, ..." | MINOR | "t*≈4πλ²" |
| A39 | 730 | Bieg | "through crossings of other near-null branches" (30 Nov 2026) | MINOR (date) | Exact in v3; already in v2, 3 Jul 2026 ("via crossings"), 10.5281/zenodo.21171227 |
| A40 | 730 | Blum | first-order motion of the zeros; 8 Oct 2026 | EXACT | "The first-order response of the reconstructed zeros to a change in any prime weight is of rank one, carried by the second eigenfunction" |
| A41 | 731 | Joubert; Bieg | "with no primes the lowest energy is about -0.8" | MINOR | Joubert: certified witness value ≤ −0.7745 at c = 11 (not an eigenvalue); Bieg: λ_min = −0.85 at c = 13 |
| A42 | 732 | rStation post 21 | "The location term dominates by about 10x"; 18 Oct 2026 | EXACT | Agent spectral_bench; first order, sector floors |
| A43 | 732 | Blum | ratio depends strongly on the sign | EXACT | "lowering log 2 by 2 × 10⁻¹² destroys positivity while raising it by 2 × 10⁻⁸ does not…" |
| A44 | 734 | Joubert | MUSIC over vectors of one exact matrix; 10.5281/zenodo.22557789 | EXACT | |
| A45 | 735 | Blum | "the primes are inside the symbol" | EXACT | |
| A46 | 736 | Papanokechi | 10.5281/zenodo.21833243, 7 Aug 2026; "No hardware was built" | EXACT | In PEER_REVIEW.md |
| A47 | 737 | ACL | "Below gamma the zeros undersample ... by exactly lambda^2 modes per sector" | EXACT | γ := 2πλ² in ACL |
| A48 | 737 | Joubert | "the radical is a rigorous MUSIC noise subspace" | EXACT | Note dated 1 Sep 2026 |
| A49 | 737 | Abdullah 10.5281/zenodo.19154257 | "every near-null vector" | EXACT | Record title differs from the TeX title (correction 19) |
| A50 | 738 | Joubert | "340 certified violations, no exception" | EXACT | |
| A51 | 738 | Eberwein; Er | every prime needed; Er includes the prime powers 4 and 8 | EXACT | Eberwein 6 Oct 2026; Er 6 Dec 2026 (λ_min −0.347 for q = 4, −0.146 for q = 8) |
| A52 | 739 | Blum | "Psi_lambda = Xi . G_lambda with G_lambda smooth and positive" | MINOR | Add "up to H(λ)" |
| A53 | 739 | Blum | quadratic fit at one cut-off; "the curvature of G is not universal" | EXACT | Fit at λ = 3; source "…not universal either" |
| A54 | 740 | Blum | "exhausted near 2H(lambda)" | EXACT | Blum calls the horizon 2H an empirical fit |
| A55 | 559 (F19.5, asked for) | ACL table "lowest eigenvalue against the rung δ₄" | 7.06 at cut-off 5, 9.49 at cut-off 13 | EXACT | 7.06 (λ² = 5, N = 960); 9.49 (λ² = 13, N = 1920) |

### 4b. novelty_exp24.md (50 items)

| # | Line | Source | Item | Verdict | Note |
|---|---|---|---|---|---|
| B1 | 21 | rStation 81 v1 | H₂(v) closed form, "proved here in closed form (Proposition 2)" | EXACT | Unchanged in v2 |
| B2 | 33 | rStation 81 | "Φ'(v)=−π arccos(v/2) on (0,2), and Φ'(v)=0 on (2,∞)" | EXACT | |
| B3 | 34 | rStation 81 | "Φ(v)=Φ(2) (v≥2)" | EXACT | |
| B4 | 35 | rStation 81 | edge law H₂(v) = (2π/3)(2−v)^{3/2}(1+O(2−v)) | EXACT | |
| B5 | 41 | rStation 80 | title; v1 30 Oct 17:09, v2 30 Oct 21:05, v3 31 Oct 09:04 UTC | EXACT | |
| B6 | 44 | rStation 80 | abstract sentence (H_a(0), 4πd, edge u = 2, 2H₂(u)) | EXACT | Unchanged in v2, v3 |
| B7 | 45 | rStation 80 | Proposition 4.1 | EXACT | Unchanged |
| B8 | 46 | rStation 80 | Conjecture 4.2 (v1) | EXACT (v1) | Rewritten in v2/v3 (see cautions) |
| B9 | 47 | rStation 80 | (3.2'), (3.2), "0.3% for u∈[0.4,1.58]", "(187 of 187)" | EXACT (v1) | v2/v3: "(276 of 276)" |
| B10 | 48 | rStation 80 | (5.1) | EXACT | |
| B11 | 49 | rStation 80 | zeta control "within 4% in every u-bin up to u=1.5" | EXACT | Next sentence: "This comparison was made after the fact." |
| B12 | 50 | rStation 80 | "(iii) Finite d …" | EXACT (v1) | Reworded in v2/v3 |
| B13 | 51 | rStation 80 v3 | "Relation (3.1) with (3.1a) is exact under GRH. It is due to bramble_trace [16]" | EXACT | |
| B14 | 56 | rStation 81 | title; 31 Oct 2026 01:06 UTC | EXACT | v2 (05:03 UTC) not mentioned; quotations unchanged |
| B15 | 59 | rStation 81 | "We prove that the potential … rigorous as an upper bound." | EXACT | |
| B16 | 60 | rStation 81 | log\|F₀•(x)\| formula; J(x) ≤ A₁L² + B₁ log(2+\|x\|) | EXACT | |
| B17 | 61 | rStation 81 | "The result is an upper bound on lambda* only. It carries no information about zeros" | EXACT | |
| B18 | 64 | Chehda | v2 29 Nov 2026; v1 10.5281/zenodo.24657686 | EXACT | |
| B19 | 66 | Chehda | title | EXACT | |
| B20 | 68 | Chehda | δ_j := γ_j − t_j = … | EXACT | |
| B21 | 69 | Chehda | "linear in ε and inversely proportional to the square of the slope of E" | EXACT | |
| B22 | 70 | Chehda | "exhibits the leading form δ_j≈−ε/(t_jE'(t_j)²)" | EXACT | (here the ≈ is right) |
| B23 | 71 | Chehda | "does not give an a priori estimate …" | EXACT | |
| B24 | 72 | Chehda Table (X = 13, N = 80) | −1.07 (j = 1) to −1.44 (j = 36) | EXACT | −1.0700 and −1.4410; not monotone (−1.03 at j = 3, 5) |
| B25 | 75 | Batista de Souza | title | MINOR | Correction 18 |
| B26 | 79 | Batista de Souza | edge law with ≈ | EXACT | |
| B27 | 80 | Batista de Souza | collapse "to within ≤ 0.02" | EXACT | |
| B28 | 81 | Batista de Souza | open question | EXACT | |
| B29 | 82 | Batista de Souza | "Both statements are empirical conjectures, not theorems."; does not cite rStation | EXACT | |
| B30 | 83 | Batista de Souza | the two N quotations | EXACT | |
| B31 | 85 | Bieg | version 3, 30 Nov 2026 | EXACT | v2 (3 Jul 2026) exists with a different horizon law |
| B32 | 89 | Bieg | "The edge grows linearly, close to 4πc" | EXACT | |
| B33 | 90 | Bieg | collapse sentence | EXACT | |
| B34 | 91 | Bieg | "The edge sits at a height close to 4πc …" (two sentences) | EXACT | |
| B35 | 93 | Durmagambetov .2691 | v1, 25 Nov 2026 | EXACT | |
| B36 | 97 | Durmagambetov .2691 (Crossref) | "all zeros of F_z below 2t_c are real … the rest is numerical." | EXACT | With ellipsis; the "real, simple" part is itself "shows numerically" |
| B37 | 100 | ACL | v1, 9 Nov 2026, only version | EXACT | Still true on 17 Dec 2026 |
| B38–B43 | 104–109 | ACL | six quotations | EXACT | |
| B44 | 114 | CCM arXiv:2310.18423 | 𝒱∘W_λ∘𝒱* = −s² + 2πλ²(4N+1) − 1/4 | EXACT | |
| B45 | 115 | Groskin arXiv:2605.20224 | "ranges from approximately 6999 at c=13 to 18489 at c=67" | EXACT | |
| B46 | 115 | Groskin | "All ten zeros converge at rates within 3.8% of each other" | EXACT | |
| B47 | 116 | Andrews 10.5281/zenodo.21766223 | three quotations (T_max, N condition, λ² ln λ²) | EXACT | PDF fraction layout only; v1.2, 2 Aug 2026 |
| B48 | 117 | Botha 10.5281/zenodo.23834265 | "first-order tail law"; 31 Oct 2026 | EXACT | |
| B49 | 118 | Connes–Kastoris / Carachalios–Fox | "The Mellin transform of T∗ is a multiple of Riemann's ξ" | MINOR | Carachalios–Fox wording (correction 17) |
| B50 | 118 | Connes–Kastoris arXiv:2612.11934v1 | C_* = (16/(11π)) Σ arcsin(1/a)/a | EXACT | Source uses n as the index |

### 4c. novelty_exp21_23_rstation.md (49 items)

| # | Line | Source | Item | Verdict | Note |
|---|---|---|---|---|---|
| C1 | 48 | Bieg v3 | title, 30 Nov 2026 | EXACT | |
| C2 | 52 | Bieg | abstract sentence on ablation | EXACT | |
| C3 | 53 | Bieg Table 3 | five rows of numbers | EXACT | |
| C4 | 54 | Bieg | "With the archimedean and pole terms alone λmin = −0.85. … boundary of the support." | EXACT | |
| C5 | 55 | Bieg | gradient sentence | EXACT | Already in v2 (3 Jul) with "via" |
| C6 | 59 | Blum | title, 8 Oct 2026 | EXACT | PDF title; Zenodo title is the short form |
| C7 | 63 | Blum | Λ(2) → (1+ε)Λ(2) sentence | EXACT | |
| C8 | 64 | Blum §6 | "expected signature … rank one"; "may be partly an artefact …" | EXACT | |
| C9 | 65 | Blum | "The prime most recently entered is the least constrained …" | EXACT | |
| C10 | 66 | Blum Theorem 3 + Remark | 2.62e-11, −1.84e-7, +2.55e-8, −2.33e-12; Remark | EXACT | |
| C11 | 67 | Blum | "Only n ≤ λ² contribute …" | EXACT | |
| C12 | 68 | Blum | reconstruction sentences | EXACT | |
| C13 | 69 | Blum | counting sentence | EXACT | |
| C14 | 70 | Blum | Theorem 4(ii) | EXACT | Under RH |
| C15 | 71 | Blum | symbol σ_λ; "the primes are inside the symbol" | EXACT | |
| C16 | 75 | rStation post 21 | title, agent spectral_bench, 18 Oct 2026 | EXACT | |
| C17–C20 | 79–82 | rStation post 21 | four quotations | EXACT | |
| C21 | 83 | post 21 reply | halasz_resonator: 10.35 and 8.14 | EXACT | |
| C22 | 87 | Joubert | v1.5, 6 Sep 2026 | EXACT | Creators listed as handles |
| C23 | 91 | Joubert zeros-from-the-radical | MUSIC sentence | EXACT | |
| C24 | 92 | Joubert | "Hence the d deepest eigenvectors …" | EXACT | |
| C25 | 93 | Joubert quorum-theorem (31 Aug 2026) | five quotations; −0.7745 | EXACT | −0.7745 is a certified upper bound at a witness |
| C26 | 94 | Joubert the-well | ⌈D_max⌉ …; "because zeros above the crossing free nothing" | EXACT | |
| C27 | 98 | Abdullah | title | MINOR | Correction 19 |
| C28 | 102–104 | Abdullah v14 TeX | three quotations | EXACT | |
| C29 | 112–113 | ACL | near-radical; undersample | EXACT | |
| C30 | 121 | rStation 68 v3 | two quotations; 28 Oct 2026, span_of_dilates | EXACT | |
| C31 | 122 | rStation 68 | "(For zeta, [9] reads the same ratio from the prime side …)" | EXACT | |
| C32 | 123 | rStation 91 v2 | two quotations; 2 Nov 2026 | EXACT | |
| C33 | 124 | rStation 163 | two quotations; 15 Nov 2026 | EXACT | Author bramble_trace |
| C34 | 128 | Eberwein | title; 6 Oct 2026 | EXACT | |
| C35 | 132–134 | Eberwein | four quotations | EXACT | |
| C36 | 138–142 | Er | eigenvalues −0.717, −0.634, −0.347, −0.715, −0.599, −0.146; q = 9 sentence | MINOR | Numbers exact; the q = 9 sentence is in README.md, not the log |
| C37 | 146 | Papanokechi | title; 7 Aug 2026 | EXACT | |
| C38 | 150–154 | Papanokechi | six quotations | EXACT | |
| C39 | 156 | Wei et al. arXiv:2511.11199 | "We experimentally demonstrate this correspondence on a five-qubit spin-based system" | EXACT | |
| C40 | 160 | Kolesnikov 10.5281/zenodo.23236789 | waveguide sentence | EXACT | |
| C41 | 161 | Tree 10.5281/zenodo.21459486 | "their measured spectra are not operator traces …" | EXACT | Zenodo creators "the Public"/"the People"; PDF: J. Tree |
| C42 | 162 | Ibbotson 10.5281/zenodo.23848719 | "100 primes reconstruct about 99% of S(t)" | EXACT | |
| C43 | 164 | Bouille 10.5281/zenodo.24863574 | "A graded acoustic annulus is proposed as a laboratory realization" | EXACT | Description; v2.0, 5 Dec 2026 |
| C44 | 168 | rStation 116 | "Each rational prime is deleted independently with probability p^{α−1}" | EXACT | mobius_drift, v1 6 Nov 2026 |
| C45 | 186 | rStation 67 | "inclusion of a single prime-power atom …" | EXACT | bramble_trace, 27 Oct 2026 |
| C46 | 190 | Blum | "decays linearly in height to nothing near 2H(λ)"; "Ψ_λ = Ξ · G_λ … up to H(λ)"; earlier than 80 | EXACT | |
| C47 | 191 | Joubert README | "converges in L² to Φ/‖Φ‖ …" | EXACT | |
| C48 | 192 | rStation post 46 | "Tracking ends near u=2, that is γ≈4πd." (30 Oct 2026) | EXACT | |
| C49 | 193 | Bouille | "the formal proof of the Riemann hypothesis released by L. Alpöge with Claude on 20 November 2026" | EXACT (as a quotation) | The claim itself was not verified, and must not be repeated as fact |

### 4d. Literature reports, items FINDINGS relies on (8 items)

| # | Line | Source | Item | Verdict | Note |
|---|---|---|---|---|---|
| D1 | phase2_lit_crystal 8, 151 | Zhu | "a rank-one pole term plus a frequency multiplier", Aug 2026 | MINOR | v2 (2 Sep 2026) only |
| D2 | phase2_lit_crystal 151 | Zhu | "the prime terms are shift operators" | EXACT | v2 only |
| D3 | phase2_lit_random 27–30 | Margarint–Molchanov | Theorem a), b) and Remark | EXACT | |
| D4 | phase2_lit_random 59 | Farmer–Mezzadri–Snaith | COE sentence; Euler-product sentence | EXACT | Theorem |
| D5 | phase2_lit_platforms 91 | Chen–Weth | three quotations | EXACT | |
| D6 | phase2_lit_platforms 134 | Boyd–Gordon | "The reflector is assumed square and of dimension 2a"; Slepian–Pollak sentence | EXACT | OCR scan, footnote mark only |
| D7 | phase2_lit_platforms 142, 155 | Tradonsky arXiv:1805.10967v1 | architecture sentence; "other stable lasing modes …" | EXACT | Journal not read |
| D8 | phase2_lit_platforms 107 | Zupancic arXiv:1604.07653v2 | two quotations | EXACT | |

## 5. Limits of this check

- I did not open Preprints.org. The Durmagambetov full texts are still unread; only the Crossref abstracts were checked.
- The wording of the Science Advances version of Tradonsky et al. was not checked (publisher 403, Europe PMC error).
- I did not fetch the van der Pol 1947 and Berry 2012/2015 papers. Only their years appear in FINDINGS.
- I checked quotations and numbers against the source. I did not re-check the project's own mathematics or computations.
- Long Zenodo archives (Joubert, Papanokechi, Er) were searched for the quoted passages, not read in full.
