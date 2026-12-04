# Reference check for `refs.bib` and prior-work search

Checked on 2026-12-03. Sources used: arXiv abstract pages and the arXiv API, Crossref metadata records
(the publisher-deposited record behind each DOI), library catalogues for the one book.
Publisher landing pages for AMS, Wiley, Project Euclid, OUP and Preprints.org refused automated access
(HTTP 403 or empty page), so for those items the Crossref record is what was actually read.

How to read "status":

- **confirmed** - every field in the entry matches the source.
- **corrected** - something in the entry should change (see the BibTeX block).
- **confirmed (author-supplied)** - journal details match the journal-ref and DOI fields on the arXiv
  page, which the authors typed in themselves; the publisher record was not opened separately.

---

## Task 1 - verification table

| Key | Status | What was checked / what changes | Source |
|---|---|---|---|
| WuSprung1993 | confirmed | Hua Wu, D. W. L. Sprung; Phys. Rev. E 48 (4), 2595-2598, 1993 | https://api.crossref.org/works/10.1103/PhysRevE.48.2595 |
| Ramani1995 | confirmed | A. Ramani, B. Grammaticos, E. Caurier; Phys. Rev. E 51 (6), 6323-6326, 1995 | https://api.crossref.org/works/10.1103/PhysRevE.51.6323 |
| WuSprung1995 | confirmed | Reply to "Fractal potentials from energy levels"; Phys. Rev. E 51 (6), 6327 (one page), 1995 | https://api.crossref.org/works/10.1103/PhysRevE.51.6327 |
| vanZyl2003 | confirmed | Brandon P. van Zyl, David A. W. Hutchinson; Phys. Rev. E 67, 066211 (2003). Published title has the comma before "and" (as in the bib); the arXiv title does not. arXiv nlin/0304038 correct | https://api.crossref.org/works/10.1103/PhysRevE.67.066211 , https://arxiv.org/abs/nlin/0304038 |
| Slater2007 | confirmed (author-supplied) | Paul B. Slater; Can. J. Phys. 85 (2007) 345-357; DOI 10.1139/P07-050; arXiv math-ph/0606005 | https://arxiv.org/abs/math-ph/0606005 |
| Schumayer2008 | confirmed (author-supplied) | Schumayer, van Zyl, Hutchinson; Phys. Rev. E 78, 056215 (2008); arXiv 0811.1389 | https://arxiv.org/abs/0811.1389 |
| Schumayer2011 | corrected (minor) | Rev. Mod. Phys. 83, 307-330 (2011): add the end page. Everything else matches; arXiv 1101.3116 | https://arxiv.org/abs/1101.3116 |
| Ujfalusi2011 | confirmed (author-supplied) | Ujfalusi, Varga, Schumayer; Phys. Rev. E 84, 016230 (2011); arXiv 1103.0433 | https://arxiv.org/abs/1103.0433 |
| Jaksch2025 | confirmed | arXiv 2510.16759 = Peter Jaksch, exact title as in bib, submitted 19 Oct 2025, no journal ref | https://arxiv.org/abs/2510.16759 |
| HayashiSakai2026 | confirmed | arXiv 2608.13475 = Momo Hayashi, Kazumitsu Sakai, exact title, submitted 13 Aug 2026, no journal ref | https://arxiv.org/abs/2608.13475 |
| CCM2025 | corrected (now published) | arXiv 2511.22755 = Connes, Consani, Moscovici, "Zeta Spectral Triples", 27 Nov 2025: confirmed. It has since appeared as a book chapter: EMS Series of Lectures in Mathematics, in *Applications of Noncommutative Geometry to Gauge Theories, Field Theories, and Quantum Space-Time*, EMS Press, pp. 39-76, 2026, DOI 10.4171/elm/37/3. Editors are not in the Crossref record - add them from the book before submission | https://arxiv.org/abs/2511.22755 , https://api.crossref.org/works/10.4171/elm/37/3 |
| Connes2026 | confirmed | arXiv 2602.04022 = Alain Connes, exact title, 3 Feb 2026. Page says "submitted to Journal of Open Mathematical Problems"; no published reference yet | https://arxiv.org/abs/2602.04022 |
| ConnesVanSuijlekom2025 | confirmed | arXiv 2511.23257 = Alain Connes, Walter D. van Suijlekom, exact title, 28 Nov 2025, no journal ref | https://arxiv.org/abs/2511.23257 |
| Groskin2026 | confirmed | arXiv 2605.20224 = Akiva Groskin, exact title, v1 13 May 2026, v4 14 Aug 2026, no journal ref | https://arxiv.org/abs/2605.20224 |
| Ghosh2022 | confirmed | arXiv 2211.11042 = Aditya Ghosh, exact title (starts with "Report:"), 20 Nov 2022, no journal ref | https://arxiv.org/abs/2211.11042 |
| FrancaLeClair2014 | confirmed | arXiv 1410.3520 = Guilherme Franca, Andre LeClair, exact title, v1 13 Oct 2014, v5 27 Feb 2015, no journal ref listed | https://arxiv.org/abs/1410.3520 |
| LeClair2021 | confirmed (author-supplied) | Andre LeClair; Symmetry 13 (2021), article 2014 (the article number happens to be "2014"); DOI 10.3390/sym13112014; issue 11; arXiv 1601.00914 | https://arxiv.org/abs/1601.00914 |
| Gonek2012 | confirmed (CHECK resolved) | Trans. Amer. Math. Soc. 364 (2012), no. 4, 2157-2191. Online 1 Dec 2011, issue dated April 2012. DOI 10.1090/S0002-9947-2011-05546-7. Author's full name is Steven M. Gonek; the paper prints "S. M. Gonek". arXiv 0704.3448 correct | https://api.crossref.org/works/10.1090/S0002-9947-2011-05546-7 , https://arxiv.org/abs/0704.3448 |
| GonekHughesKeating2007 | **corrected** (CHECK resolved) | Volume and pages are right: Duke Math. J. 136 (2007), no. 3, 507-549, DOI 10.1215/S0012-7094-07-13634-2. **Title is wrong for the published paper**: the journal title is "A hybrid Euler-Hadamard product for the Riemann zeta function" (no "formula"). The word "formula" is only in the arXiv preprint title (math/0511182) | https://api.crossref.org/works/10.1215/S0012-7094-07-13634-2 , https://arxiv.org/abs/math/0511182 , https://eprints.whiterose.ac.uk/id/eprint/5977/ |
| BerryKeating1999 | confirmed | SIAM Rev. 41 (2), 236-266, 1999 | https://api.crossref.org/works/10.1137/S0036144598347497 |
| Gneiting2012 | confirmed | Gneiting, Sevcikova, Percival; Statist. Sci. 27 (2), 247-277, 2012 | https://api.crossref.org/works/10.1214/11-STS370 |
| DumitriuEdelman2002 | confirmed | J. Math. Phys. 43 (11), 5830-5847, 2002 | https://api.crossref.org/works/10.1063/1.1507823 |
| Johansson2017 | confirmed | IEEE Trans. Comput. 66 (8), 1281-1292, 2017 | https://api.crossref.org/works/10.1109/TC.2017.2690633 |
| Cranmer2023 | confirmed | arXiv 2305.01582 = Miles Cranmer, exact title, 2 May 2023, no journal ref | https://arxiv.org/abs/2305.01582 |
| DavenportHeilbronn1936 | confirmed (CHECK resolved) | Two papers, same title, both J. London Math. Soc. (series 1) vol. 11, 1936: first part no. 3, pp. 181-185 (DOI 10.1112/jlms/s1-11.3.181); second part no. 4, pp. 307-312 (DOI 10.1112/jlms/s1-11.4.307). Pages in the bib are right. The second is usually cited with "(Second paper)" or "II" after the title; I could not open the Wiley page to see the printed heading. Splitting into two entries is cleaner (see below) | https://api.crossref.org/works?query.bibliographic=Davenport+Heilbronn+On+the+zeros+of+certain+Dirichlet+series&filter=from-pub-date:1936,until-pub-date:1937&rows=5 |
| Titchmarsh1986 | confirmed (catalogues only) | 2nd ed., revised by D. R. Heath-Brown, Clarendon Press / Oxford University Press, 1986, x + 412 pp., ISBN 0-19-853369-1. OUP page returned no content, so this rests on library catalogue records | https://ci.nii.ac.jp/ncid/BA00361534?l=en , https://libcat.library.tamu.edu/Record/in00000432606 |
| Keppeler2001 | confirmed (CHECK resolved) | Given name is **Stefan**. Phys. Rev. E 64 (2001) 027201; DOI 10.1103/PhysRevE.64.027201; arXiv nlin/0012038. All as in bib | https://arxiv.org/abs/nlin/0012038 |
| Doron1995 | **corrected** (CHECK resolved) | Single author: **Eyal Doron** (Max-Planck-Institut fuer Kernphysik, Heidelberg). arXiv page and arXiv API both list one author only. Title on arXiv: "Do Spectral Trace Formulae Converge?". v1 2 Mar 1995 (withdrawn), v2 3 Mar 1995. No journal-ref or DOI on arXiv; Semantic Scholar lists no venue; one web search found no journal version. Treat as an unpublished preprint (journal publication: not found, not ruled out) | https://arxiv.org/abs/chao-dyn/9502025 , https://export.arxiv.org/api/query?id_list=chao-dyn/9502025 |

### Summary of Task 1

- **Real corrections (3):** GonekHughesKeating2007 (title), Doron1995 (full author name, drop CHECK), CCM2025 (now also a published book chapter).
- **Minor (1):** Schumayer2011 end page.
- **CHECK notes that can simply be deleted (4):** Gonek2012, DavenportHeilbronn1936, Keppeler2001, and the volume/pages part of GonekHughesKeating2007.
- **All eight recent arXiv numbers belong to the stated authors and titles.**
- **Not verified on the publisher's own page:** Titchmarsh (catalogues only); the exact printed title of the second Davenport-Heilbronn paper; editors of the EMS volume containing the CCM chapter; whether Doron 1995 ever appeared in a journal.

### Corrected BibTeX entries

```bibtex
@article{Schumayer2011,
  author  = {Schumayer, D{\'a}niel and Hutchinson, David A. W.},
  title   = {Colloquium: {P}hysics of the {R}iemann hypothesis},
  journal = {Rev. Mod. Phys.},
  volume  = {83},
  pages   = {307--330},
  year    = {2011},
  eprint  = {1101.3116}
}

% Now published. Keep the arXiv number; add the chapter details.
% Editors of the volume are NOT in the Crossref record - fill in from the book.
@incollection{CCM2025,
  author    = {Connes, Alain and Consani, Caterina and Moscovici, Henri},
  title     = {Zeta spectral triples},
  booktitle = {Applications of Noncommutative Geometry to Gauge Theories, Field Theories, and Quantum Space-Time},
  series    = {EMS Series of Lectures in Mathematics},
  publisher = {EMS Press},
  pages     = {39--76},
  year      = {2026},
  doi       = {10.4171/elm/37/3},
  eprint    = {2511.22755},
  note      = {arXiv:2511.22755 (2025)}
}

@article{Gonek2012,
  author  = {Gonek, S. M.},
  title   = {Finite {E}uler products and the {R}iemann hypothesis},
  journal = {Trans. Amer. Math. Soc.},
  volume  = {364},
  number  = {4},
  pages   = {2157--2191},
  year    = {2012},
  doi     = {10.1090/S0002-9947-2011-05546-7},
  eprint  = {0704.3448}
}

% Published title has no word "formula" (that is the arXiv preprint title).
@article{GonekHughesKeating2007,
  author  = {Gonek, S. M. and Hughes, C. P. and Keating, J. P.},
  title   = {A hybrid {E}uler-{H}adamard product for the {R}iemann zeta function},
  journal = {Duke Math. J.},
  volume  = {136},
  number  = {3},
  pages   = {507--549},
  year    = {2007},
  doi     = {10.1215/S0012-7094-07-13634-2},
  eprint  = {math/0511182}
}

% Option A: keep one entry (pages confirmed), just drop the CHECK note.
@article{DavenportHeilbronn1936,
  author  = {Davenport, H. and Heilbronn, H.},
  title   = {On the zeros of certain {D}irichlet series},
  journal = {J. London Math. Soc.},
  volume  = {11},
  pages   = {181--185, 307--312},
  year    = {1936}
}

% Option B: two entries (cleaner for most journal styles).
@article{DavenportHeilbronn1936a,
  author  = {Davenport, H. and Heilbronn, H.},
  title   = {On the zeros of certain {D}irichlet series},
  journal = {J. London Math. Soc.},
  volume  = {11},
  number  = {3},
  pages   = {181--185},
  year    = {1936},
  doi     = {10.1112/jlms/s1-11.3.181}
}
@article{DavenportHeilbronn1936b,
  author  = {Davenport, H. and Heilbronn, H.},
  title   = {On the zeros of certain {D}irichlet series ({S}econd paper)},
  journal = {J. London Math. Soc.},
  volume  = {11},
  number  = {4},
  pages   = {307--312},
  year    = {1936},
  doi     = {10.1112/jlms/s1-11.4.307},
  note    = {Crossref lists the title without ``(Second paper)''; check the printed heading}
}

@article{Keppeler2001,
  author  = {Keppeler, Stefan},
  title   = {Level spacings and periodic orbits},
  journal = {Phys. Rev. E},
  volume  = {64},
  pages   = {027201},
  year    = {2001},
  doi     = {10.1103/PhysRevE.64.027201},
  eprint  = {nlin/0012038}
}

@misc{Doron1995,
  author = {Doron, Eyal},
  title  = {Do spectral trace formulae converge?},
  year   = {1995},
  eprint = {chao-dyn/9502025},
  note   = {arXiv:chao-dyn/9502025 (unpublished preprint)}
}
```

Optional addition (it is direct prior work for result (b), see below):

```bibtex
@article{ConnesConsani2023,
  author  = {Connes, Alain and Consani, Caterina},
  title   = {Spectral triples and $\zeta$-cycles},
  journal = {Enseign. Math.},
  volume  = {69},
  number  = {1},
  pages   = {93--148},
  year    = {2023},
  doi     = {10.4171/LEM/1049},
  eprint  = {2106.01715}
}
```
Source: https://api.crossref.org/works?query.bibliographic=Connes+Consani+Spectral+triples+and+zeta-cycles+Enseignement+Mathematique&rows=3

---

## Task 2 - prior-work search

Wording used below: "not found after N searches" means exactly that. It is not a claim that nothing exists.
Many of the closest items are 2026 preprints that have not been refereed; I read their abstracts
(arXiv, Zenodo, or the Crossref record), not the full papers, unless stated.

### (a) CCM / truncated Weil form on Davenport-Heilbronn; loss of positivity; Li-type criteria for DH

| Paper | Link | What it actually shows |
|---|---|---|
| P. Caceres, "Cross-Energy of Dirichlet Partial Sums, Part VII: Weil Positivity as a Prime Cross-Energy", Zenodo, 30 Sep 2026 (self-published) | https://zenodo.org/records/23070557 | Abstract reports: for the Davenport-Heilbronn function the Weil form stays positive up to a window L of about 3.6, then goes clearly negative (lambda_min = -0.73 at L = 4), with the minimiser concentrated on the off-line zero 0.8085 + 85.70i. Also a remove-the-primes / add-back-2-and-3 experiment for zeta. |
| A. Durmagambetov, "The Weil Ground State on a Finite Window: Certified Interlacing with the Zeros of zeta", Preprints.org, 25 Nov 2026 (not refereed) | https://www.preprints.org/manuscript/202611.2691 (abstract read via https://api.crossref.org/works/10.20944/preprints202611.2691.v1) | At support a = 1.82 positivity of the Weil form for zeta is certified in ball arithmetic "while the Weil form of the Davenport-Heilbronn function is negative". (a = 1.82 would match Caceres' L of about 3.6 if L = 2a; I did not verify that the two conventions agree.) |
| A. Voros, "Discretized Keiper/Li approach to the Riemann Hypothesis", Exp. Math. 29 (2020) 452-469, arXiv 1703.02844 | https://arxiv.org/abs/1703.02844 | Refereed. Li-type sequences tested numerically on the Davenport-Heilbronn counterexamples; explicit tests that "selectively react to zeros off the critical line" (a search summary quotes the DH sequence already negative at n = 2). |
| A. Voros, "From asymptotic to closed forms for the Keiper/Li approach to the Riemann Hypothesis", arXiv 2204.01036 (2022) | https://arxiv.org/abs/2204.01036 | Generalised Keiper/Li criterion, again tested on the Davenport-Heilbronn functions. |
| A. Bucur, A.-M. Ernvall-Hytonen, A. Odzak, L. Smajlovic, "On a Li-type criterion for zero-free regions of certain Dirichlet series with real coefficients", LMS J. Comput. Math. 19 (2016) 259-280 | https://www.cambridge.org/core/product/9D6498CFDB802707E1A0EDFFE5B81C34 | Refereed. tau-Li coefficients, analytic and numerical, for a class that contains the Davenport-Heilbronn zeta function; negative coefficients signal zeros to the right of the tested line. |
| A. Groskin, "A finite Guinand-Weil dictionary and archimedean tail order for the truncated Weil quadratic form", arXiv 2607.02828 (2026) | https://arxiv.org/abs/2607.02828 | For zeta only. Gives a rule for when a negative eigenvalue of the truncated (CCM / Connes-van Suijlekom) matrix is real and when it is only an artefact of the archimedean cut-off. Directly relevant to how a "loss of positivity" claim must be checked. |
| X. Zhu, "Weil positivity in compact windows: a finite reduction, certified two-sided bounds, and a Landau-Widom decay law", arXiv 2608.24827 (2026) | https://arxiv.org/abs/2608.24827 | For zeta only. Certified positivity up to autocorrelation support 1.6 and the decay law of the smallest eigenvalue. No DH. |
| R. Andrews, A. Connes, A. La Gatta, "The uncertainty operator, the Weil ground state and the zeros of zeta: a numerical study and conditional positivity of the Weil quadratic form", arXiv 2611.13129 (9 Nov 2026) | https://arxiv.org/abs/2611.13129 | For zeta only. Large numerical study of the truncated form (up to lambda^2 = 300). Abstract does not mention any function with off-line zeros. |
| D. Joubert, "riemann-weil-phenomenology" (GitHub repository, 2026; Zenodo DOI 10.5281/zenodo.22215278) | https://github.com/darreal44/riemann-weil-phenomenology | Grey literature. States that an off-line zero shows up as a negative direction of the windowed Weil form, and that proper sub-Euler products violate positivity on a fixed window. No DH on the page I read. |
| Anthropic, "How the two-thirds argument was found: two agent runs and their literature" (2026 report) | https://assets.claude.com/d7f3ecf1d01392d887f8bc974ca187e2a121b1ed.pdf | Grey literature, tangential. Uses the Davenport-Heilbronn function (and an Epstein zeta function) as control cases in compressed-Weil-form numerics. I only skimmed it. |

**Verdict (a).** Partly already out. Numerical Li-type tests on Davenport-Heilbronn are in the refereed literature
(Voros; Bucur et al.). The plain observation that the finite-window Weil form of the Davenport-Heilbronn function
turns negative at a moderate window (about L = 3.6, or a = 1.82) is reported in two unrefereed preprints from
September and November 2026 (Caceres; Durmagambetov). What I did **not** find, after 6 searches, is anyone running
the specific Connes-Consani-Moscovici construction (the rank-one-perturbed spectral triple / the CCM Galerkin matrix
and its "zeros") on Davenport-Heilbronn. So: do not claim the first observation of positivity loss for
Davenport-Heilbronn; cite Caceres and Durmagambetov as independent recent reports and Voros / Bucur et al. for
Li-type tests, and limit any novelty claim to what is specific to the CCM pipeline. Groskin 2607.02828 should be
cited for the cut-off-artefact check.

### (b) Sensitivity of truncated Weil positivity to the prime weights

| Paper | Link | What it actually shows |
|---|---|---|
| A. Connes, C. Consani, "Spectral triples and zeta-cycles", Enseign. Math. 69 (2023) 93-148, arXiv 2106.01715 | https://arxiv.org/abs/2106.01715 (Section 2.3 and Fig. 8; text read from the PDF) | Refereed. Section 2.3 is titled "Sensitivity of Weil positivity to the precise value p = 2". At L = log 3 the prime 2 in the term W_p is replaced by a real variable p; the smallest eigenvalue is negative at p = 1.9999 and at p = 2.0005, "so that the positivity requirement restricts the choice of p to an interval of size < 10^-3 around p = 2". Section 2.4 shows graphically how each further prime is needed. |
| A. Durmagambetov, "How Rigidly Weil Positivity on a Finite Window Fixes the Weights of the Primes", Preprints.org, 25 Nov 2026 (not refereed) | https://www.preprints.org/manuscript/202611.2692 (abstract read via https://api.crossref.org/works/10.20944/preprints202611.2692.v1) | Exactly this question. Weights w_n = Lambda(n) n^(-1/2) on L^2(-a, a), a up to 1.82. Positivity survives any change of total size below half the lowest eigenvalue; raising one weight beyond a threshold destroys it (ball arithmetic). At a = 1.3: lowest eigenvalue between 4.9999e-62 and 8.2191e-62; the n = 2 weight is pinned from above to 6.6e-61, the n = 13 weight only to 9.4e-12; strong up/down asymmetry; the allowed window closes by about 40 orders of magnitude within 0.3 once a passes (1/2) log n. |
| P. Caceres, Zenodo 2026 (as in (a)) | https://zenodo.org/records/23070557 | Include/exclude experiment only: without primes the form is negative (lambda_min = -0.57 at L = 1.25); adding 2 and 3 restores positivity. No continuous perturbation of weights in the abstract. |
| D. Joubert, GitHub repository 2026 (as in (a)) | https://github.com/darreal44/riemann-weil-phenomenology | Dropping or altering Euler factors ("proper sub-Euler products violate Weil positivity on a fixed window"; "prime 2 collapses positivity in six directions"). Grey literature. |
| X. Zhu, arXiv 2608.24827 (as in (a)) | https://arxiv.org/abs/2608.24827 | Gives the size of the positivity margin (smallest eigenvalue) as a function of the window, which sets the scale of any allowed perturbation; no perturbation study in the abstract. |

**Verdict (b).** Already published as a phenomenon. Connes and Consani (2023, refereed) showed numerically that
positivity at L = log 3 fixes the prime 2 to within 10^-3, and a November 2026 preprint (Durmagambetov) gives
certified two-sided bounds on how far each individual prime weight can move, with numbers. Any statement in the
drafts of the kind "positivity determines the primes to precision X" must cite both and be worded as an
extension (different truncation, different window, a scaling law, more primes), not as a first observation.
Whether a specific quantitative law in the drafts is new depends on a side-by-side comparison with the full text
of Durmagambetov's preprint, which I could not open (abstract only). 3 searches.

### (c) Error of zeros located from a truncated prime sum / Euler product, as a function of ln X / ln(t/2pi); tapering; Dirichlet L-functions

| Paper | Link | What it actually shows |
|---|---|---|
| A. LeClair, "Riemann Hypothesis and Random Walks: the Zeta case", Symmetry 13 (2021) 2014, arXiv 1601.00914 | https://arxiv.org/abs/1601.00914 | Uses the same quantisation condition, theta(t_n) + arg zeta = (n - 3/2) pi, with a sharp cut-off at N primes, N up to t^2. Gives a heuristic estimate of the error of the n-th zero in units of the mean spacing (its Eq. 36, roughly cos(t log p_N) / (pi sqrt(log N)) as summarised by the reader tool - check the exact form in the paper). No random-matrix prediction, no tapering. |
| A. Ghosh, "Report: Statistics of approximations to zeroes of zeta-function via truncated symmetrized Euler products", arXiv 2211.11042 (2022) | https://arxiv.org/abs/2211.11042 | Numerics only, for Gonek's zeta_X: error statistics for fixed X and for X about t/2pi; empirical fits (variance roughly a power of log t over a power of log X); one-pair and two-pair neighbouring-zero models. Says the errors "behave like powers of log" and leaves the theory, including a random-matrix prediction, as future work. |
| S. M. Gonek, "Finite Euler products and the Riemann hypothesis", Trans. AMS 364 (2012) 2157-2191 | https://arxiv.org/abs/0704.3448 | Under RH, short Euler products approximate zeta; the zeros of the model zeta_X are simple, repel, are close to the zeta zeros numerically and converge to them as X grows. Qualitative; no error distribution. Says the approach extends to other L-functions. |
| S. M. Gonek, C. P. Hughes, J. P. Keating, "A hybrid Euler-Hadamard product for the Riemann zeta function", Duke Math. J. 136 (2007) 507-549 | https://arxiv.org/abs/math/0511182 | zeta = (truncated Euler product) x (truncated Hadamard product Z_X), with Z_X modelled by a random-matrix characteristic polynomial whose size shrinks as X grows (from my memory of the paper: N about log T / (e^gamma log X); not re-read in this session). This is the standard random-matrix handle on "what the primes up to X leave over", and it implies a variance for the remainder of S(t), but it is not phrased as an error law for individual zeros. |
| D. A. Goldston, "On the function S(T) in the theory of the Riemann zeta-function", J. Number Theory 27 (1987) 149-177 | cited in https://arxiv.org/abs/math/0412313 (Goldston's notes) | Under RH, the mean square of S(t) expressed through the prime sum and Montgomery's pair-correlation function F(alpha). The classical rigorous ingredient for the variance of S(t) minus a prime sum. Original paper not opened. |
| J. Sakhr, R. K. Bhaduri, B. P. van Zyl, "Zeta function zeros, powers of primes, and quantum chaos", Phys. Rev. E 68 (2003) 026206, arXiv nlin/0212042 | https://arxiv.org/abs/nlin/0212042 | Truncated prime-power series for the zero density with Gaussian smoothing; a "Gaussian sum rule" relating the largest prime kept to the resolution. Smoothing as a convergence device, not an optimised taper. |
| E. Doron, "Do spectral trace formulae converge?", arXiv chao-dyn/9502025 (1995) | https://arxiv.org/abs/chao-dyn/9502025 | Fourier-truncation scheme for the trace formula, tested on the zeta zeros; explains why sharp orbit truncation converges badly. Already in refs.bib. |
| S. Skrynnik, "The BD Wheel and Berry-Keating Semiclassics: Quantization, Threshold and Zero Finding", Zenodo, 30 Nov 2026 (self-published) | https://zenodo.org/records/24688939 | Same quantisation condition theta + Phi_P = (n - 3/2) pi. Empirical: the scheme stops mis-locating zeros once primes reach sqrt(t/2pi); starting-point error about 0.07 of a gap versus 0.26-0.29 for the smooth count. No analytic error formula in the abstract. |
| F. Cordella, "Prime-Power Expansions and Boundary Corrections for the Secular Coefficients of Riemann-Zero Windows", arXiv 2611.26149 (19 Nov 2026) | https://arxiv.org/abs/2611.26149 | Mean-square identity, with explicit diagonal term and error bound, for finite prime-power tails; states that extending it to the true S(t) is open "and apparently tied to pair correlations of zeros". |
| M. Alzergani, "Family of Approximations for Dirichlet L-functions", arXiv 2311.18816 (2023) | https://arxiv.org/abs/2311.18816 | Entire-function approximations to Dirichlet L-functions built from truncated Euler products (Matiyasevich-type), with an explicit error formula for the function value. Not an error law for zeros. |
| G. Franca, A. LeClair, "On the validity of the Euler product inside the critical strip", arXiv 1410.3520 | https://arxiv.org/abs/1410.3520 | Truncated Euler products for Dirichlet L-functions, Cesaro-averaged; numerical evidence. Already in refs.bib. |

Also relevant but only recalled from memory, not opened in this session (check before citing): M. V. Berry,
"Semiclassical formula for the number variance of the Riemann zeros", Nonlinearity 1 (1988) 399-407, which splits the
number variance into a prime sum up to a cut-off plus a random-matrix remainder; and Selberg's 1946 mean-value
theorems for S(t) minus a prime sum.

**Verdict (c).** Not found as a stated result after 7 searches: I found no paper that writes down an analytic or
random-matrix formula for the error of zeros obtained from the truncated quantisation condition as a function of
ln X / ln(t/2pi), and none that derives an optimal taper for the prime sum, for zeta or for Dirichlet L-functions.
The nearest items are LeClair's heuristic error estimate for a sharp cut-off (published), Ghosh's purely numerical
report, which explicitly asks for the theory, and Skrynnik's empirical threshold (November 2026). But the
ingredients are classical (Selberg; Goldston 1987; Berry 1988; the Gonek-Hughes-Keating random-matrix model), so an
expert may regard the formula as a corollary. Safe wording: "to our knowledge this has not been written down in this
form", with those ingredients and LeClair, Ghosh and Gonek cited as the closest prior work. The Dirichlet
L-function version: not found after the same searches (1 dedicated search).

### (d) Second-order structure of Wu-Sprung-type inverse-spectral potentials (ln p +- ln q; drift with number of levels)

| Paper | Link | What it actually shows |
|---|---|---|
| H. Wu, D. W. L. Sprung, Phys. Rev. E 48 (1993) 2595 | https://api.crossref.org/works/10.1103/PhysRevE.48.2595 | Smooth potential from Abel inversion of the smooth counting function, then a numerical fit to the first 500 zeros; fractal dimension about 1.5. |
| A. Ramani, B. Grammaticos, E. Caurier, Phys. Rev. E 51 (1995) 6323; reply by Wu and Sprung, ibid. 6327 | https://api.crossref.org/works/10.1103/PhysRevE.51.6323 | Dressing-transformation construction; dispute about the fractal dimension and its dependence on which spectrum is fitted. |
| B. P. van Zyl, D. A. W. Hutchinson, Phys. Rev. E 67 (2003) 066211 | https://arxiv.org/abs/nlin/0304038 | Potentials for zeros and for primes; fractal dimension depends on long-range correlations of the spectrum and on the inversion technique. |
| D. Schumayer, B. P. van Zyl, D. A. W. Hutchinson, Phys. Rev. E 78 (2008) 056215 | https://arxiv.org/abs/0811.1389 | Inverse-scattering potentials for zeros and primes; multifractal analysis. |
| P. B. Slater, Can. J. Phys. 85 (2007) 345-357 | https://arxiv.org/abs/math-ph/0606005 | Higher-order corrections to the *smooth* Wu-Sprung potential (more terms of the Riemann-von Mangoldt formula); notes that the S(E) term is left out. |
| P. Jaksch, arXiv 2510.16759 (2025) | https://arxiv.org/abs/2510.16759 | Adds one zero at a time; each correction is a WKB-phase cosine whose amplitude is twice the Riemann-von Mangoldt error of that level; needs an empirical "drift" shift s_n found by trial and error. No primes, no S(t), no second-order analysis (full HTML text read). |
| M. Hayashi, K. Sakai, arXiv 2608.13475 (2026) | https://arxiv.org/abs/2608.13475 | Dressing reconstruction analysed in an oscillator basis; says the diagnostic is stable when the number of levels is varied, and states that whether the low-frequency residual reflects prime and prime-power corrections is an open question (full HTML text read). |
| J. J. Garcia Moreta, "Corrections to the Wu-Sprung potential for the Riemann zeros and a new Hamiltonian whose energies are the prime numbers", viXra 1004.0115 (2010, not refereed) | https://vixra.org/abs/1004.0115 | Proposes adding the oscillating part to the Wu-Sprung potential through a fractional derivative of the zeta-related term (first order only). |

**Verdict (d).** Not found after 6 searches. Nothing I found treats the inverse-spectral potential to second order in
the spectral fluctuation, mentions combination frequencies ln p +- ln q in the potential, or derives a systematic
drift of the smoothed potential with the number of levels. The closest hints are Jaksch's empirical drift shift
(unexplained in his paper), the fractal-dimension-depends-on-the-spectrum debate (Ramani et al.; Wu and Sprung 1995;
van Zyl and Hutchinson), and Hayashi-Sakai's remark that the prime content of the residual is open. The result
appears to be unpublished as far as this search goes; cite those three as the nearest prior observations and keep
the claim to "we are not aware of".

---

## Caveats

- Several of the closest items for (a)-(c) are weeks old (September to November 2026) and unrefereed; their numbers
  are quoted from abstracts and were not checked.
- Web search here is US-only and returns about ten hits per query; MathSciNet and zbMATH were not accessible.
  A MathSciNet search on "Davenport-Heilbronn" + "Weil" and on citations of Ghosh 2211.11042 and Gonek 2012 would be
  a sensible last check before submission.
- Items marked "from memory" (the GHK matrix-size formula, Berry 1988, Selberg 1946) were not opened in this session.
