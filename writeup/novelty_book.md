# Is there a physical object behind the zeta zeros? Reading notes on two sources from Connes's group

Date of reading: 7 December 2026.

Short answer: **No.** Neither source describes a physical system that one could build or measure.
Both give a precise mathematical object and several physical analogies.
The hopping picture (a particle on a segment that jumps by log p) is **not stated in words** in either source. The formulas that would support it are there.
The Gaussian factor exp(t^2/(16 pi lambda^2)) is **not in either source**.

All quotes below are copied from the TeX source that I opened myself. TeX commands are left as they are. I only removed double spaces.

---

## 0. What I read, what I skimmed, what I did not open

**Source 1, the book (arXiv:2612.00194)**

- Read in full: Chapter 13 "The Riemann hypothesis" (all of it). Chapter 17 "Epilogue" (all of it). Chapter 1, Section 1.2 "Primes and noncommutative geometry" and Section 1.4 "Plan of the book". The Abstract.
- Read as passages only: Chapter 8, the Bost-Connes passage. Chapter 2, the "barcode" passage and the F_1 passage. Chapter 6, the passages on absorption and emission lines. Chapter 16, the Bost-Connes passage.
- Skimmed by keyword only: all the rest of Chapters 1 to 12 and 14 to 16.
- Not opened: the 260 pictures. I did not download the PDF. I only checked that the PDF link answers. The page count is the one given on the arXiv page.

**Source 2, the paper (arXiv:2611.13129)**

- Read in full by me now: Abstract, Section 1, Section 2, Sections 3.2 and 3.3, Section 5, Section 6, Section 7 (7.1, 7.2, 7.3), Section 8 (all eight subsections, 8.1 to 8.8), Appendices A to D, the reference list.
- Keyword search only: Section 3.1 and Section 4.
- Note: Section 8 has eight subsections in the file, not seven. "Remaining questions" is 8.8.

No download was refused.

---

## 1. Source 1: A. Connes, M. Khalkhali, "Spectral Frontiers"

### 1.1 Access

- Freely readable. Abstract page: https://arxiv.org/abs/2612.00194
- PDF: https://arxiv.org/pdf/2612.00194 (the link answers, about 22.8 MB).
- TeX source: https://arxiv.org/e-print/2612.00194 (downloaded, 20.4 MB, 18 TeX files).
- arXiv says: "591 pages, 260 pictures, preliminary version". Submitted 30 Nov 2026. Subjects: math.QA, math.NT, math.OA, quant-ph.
- Saved under <scratch>/book/x/ (files chapter01.tex to chapter17.tex and ms.tex).

### 1.2 Table of contents

The book has no "parts". It has 17 chapters. Section numbers below are my own count from the source order. I did not compile the PDF.

1. Introduction
   - 1.1 Spacetime and noncommutative geometry
   - 1.2 Primes and noncommutative geometry
   - 1.3 The spectral paradigm
   - 1.4 Plan of the book
2. The nature of mathematics
3. Of algebras and geometries
4. Galois
5. Geometry according to Riemann
6. Spectrum
   - William Herschel and infrared radiation
   - Fraunhofer lines: emission and absorption spectra
   - Bunsen and Kirchhoff
   - Balmer's formula and the Ritz-Rydberg combination principle
   - The mysterious blackbody radiation
   - For whom the bell tolls
7. Quanta
8. The quantum theory
   - Heisenberg and the birth of quantum mechanics
   - Heisenberg in Heligoland
   - Heisenberg and the noncommutative algebra of observables
   - The Heisenberg picture (the Bost-Connes system is here)
   - Dirac and quantum algebra
   - Dirac and quantum field theory
   - Dirac and the relativistic spinning electron
9. Ode to the square root
10. Geometry and spectrum
11. John von Neumann
12. Entropy through time
13. **The Riemann hypothesis** (the only chapter on the zeros)
   - 13.1 A brief history of the Riemann zeta function
   - 13.2 Enter Euler
   - 13.3 Riemann's paper of 1859
   - 13.4 Three episodes in the history of the Riemann hypothesis (finite fields; Selberg trace formula; random matrices)
   - 13.5 A formula for the number of primes pi(n)
   - 13.6 Gradus ad Parnassum: finitely many primes at a time
   - 13.7 The semi-local Weil quadratic form
   - 13.8 The spheroidal wave functions
   - 13.9 The two regimes of the Weil quadratic form (The uncertainty operator; The dictionary; What is proved; What is computed; The two regimes; The ground state and the zeros of zeta)
   - 13.10 Zeros of L-functions as an absorption spectrum (13.10.1 Zeros of zeta as an absorption spectrum; 13.10.2 The adele class space as the Picard monoid; 13.10.3 The semilocal trace formula)
   - 13.11 Photography: Negative -> Positive
   - 13.12 Absorption -> Emission
   - 13.13 Sonin spaces
   - 13.14 Prolate conditioning and the trace formula
   - 13.15 A glimpse of the shape of the archimedean place
14. Noncommutative spaces
15. Noncommutative tools
16. Spectral shapes
17. Epilogue

There is no chapter on open problems. The Epilogue (3 pages of text) lists links between noncommutative geometry and physics: solid state physics, quantum field theory, the Standard Model. It says nothing about the zeta zeros.

Important: Section 13.9 says of itself "All the statements of this section are taken from these two papers". The two papers are Source 2 and a paper by Connes and Kastoris. So on this topic the book is a summary of Source 2. It adds no new result.

### 1.3 Passages that give a physical picture

**(a) The zeros are an absorption spectrum, not energy levels.**

- Abstract: "In the chapter on the Riemann hypothesis, the zeros of the Riemann zeta function appear as an absorption spectrum for the scaling action on a noncommutative space associated with the prime numbers."
- Section 13.10.1, Theorem: "The set $Z\subset \C$ of non-trivial zeros of the Riemann zeta function appears as the spectrum of the action of $\R_+^*$ on the cokernel of the map $\cE$".
- Section 1.2: "There is a crucial difference between this spectral realization as an absorption spectrum and the Selberg trace formula in which the zeros appear as an emission spectrum."
- Section 1.2: "In the conference in Seattle Michael Berry and John Keating had been pointing out a wrong sign when one tries to make the semiclassical analogy of the Riemann zeta function with the Selberg zeta function. And so the fact that the spectral realization of zeros of $L$-functions was appearing as an absorption spectrum was a great revelation because it cured this problem of sign!"

In plain words: the "system" is a strange space built from all the primes (the adele class space). The "motion" is rescaling, x goes to c times x. The zeros are the frequencies that are *missing* from this motion, like dark lines in sunlight. They are not the bright lines of a lamp. This is the only place where the book names Berry. (Keating is named once more, in Section 13.4, with Snaith, for random matrices.) The book never writes "xp" and does not discuss the Berry-Keating model.

**(b) The primes are closed orbits of length log p.**

- Section 1.2: "The space $C_p$ is a circle of length $\log p$ globally preserved under the action of the scaling group $\R_+^*$ on $X_\Q$. These periodic orbits supply the key contributions to the Riemann-Weil explicit formula".

In plain words: each prime p is a loop. Going once around takes "time" log p. This is a statement about the abstract space, not about a segment with hopping.

**(c) White light and the photographic negative.**

- Section 13.10.3: "The divergent term $2h (1) \log \lambda$ signals the presence of the white light coming from the (trace of the) regular representation."
- Section 13.12: "In order to obtain a "positive" picture of the zeros $Z$ of zeta, from the negative one presented in Section \ref{absorp}, we shall subtract the negative picture from the white light."
- Chapter 13, opening: "By turning the above absorption spectrum into an emission spectrum, using the Sonin spaces and the prolate operator, a spectral shape slowly emerges from the midst."

In plain words: the full, featureless spectrum is called "white light". The zeros are a "negative" (dark lines). The newer work tries to print the "positive", that is, an operator whose own spectrum is the zeros. The book says this shape "slowly emerges". It does not say it is done.

**(d) A classical Hamiltonian, but only for the real place and only for scaling.**

- Section 13.12: "We only deal with the archimedean place and the corresponding classical mechanical system with phase space $T^*\R$". And: "the generator $i q \, \frac{\partial}{\partial q}$ of the scaling transformations corresponds to $2\pi q p$."
- The formula given is $h (q, p) = 2\pi q p$.

In plain words: this is the well-known "x times p" Hamiltonian. The book uses it as a semiclassical drawing to explain the subtraction from white light. It does not claim that its quantum spectrum is the zeros. No prime enters here.

**(e) The finite object of the newest work: an operator on a short segment.**

- Section 13.7: "one has for each $\lambda>1$ a canonical lower bounded unbounded selfadjoint operator $A_\lambda$ in the Hilbert space $L^2\left(\left[\lambda^{-1}, \lambda\right], d^* u\right)$". And: "the operator $A_\lambda$ has compact resolvent or equivalently has purely discrete spectrum. In fact its $n$-th eigenvalue is of the order of $\log n$."
- Section 13.7: "One considers as a starting point the standard spectral triple corresponding to the circle $S^1$ viewed as a quotient $\R_+^*/\mu^\Z$ of the multiplicative group $\R_+^*$, by powers of $\mu$." And: "The next step is to consider a rank one perturbation of the Dirac operator $D_\mu$".
- Section 13.7: "The great surprise, then, is that the spectrum of $D_\mu^N$ gives high-precision approximations to the first non-trivial zeros of the Riemann zeta function using remarkably few terms of the Euler product."

In plain words: take the segment from 1/lambda to lambda. In the log variable it has length 2 log lambda = log(lambda^2), and it is closed into a circle. The Weil form gives an operator A_lambda on it. The zeros are **not** the eigenvalues of A_lambda. They are the points where the Fourier transform of its lowest state vanishes. The same numbers are the eigenvalues of a second operator D: the plain "momentum" operator -i u d/du on the circle, changed in one direction only so that the lowest state of A_lambda becomes its zero mode. So "energy" is the value of the Weil form. The "ground state" is its minimizer. The zeros come out as the spectrum of the changed momentum operator, approximately.

**(f) Signal theory.**

- Abstract: "The explanation involves the semi-local Weil quadratic form, which has a finite dimensional sector of minuscule eigenvalues governed by the time-frequency uncertainty operator of signal theory."
- Section 13.8: "The critical problem for David Slepian and his collaborators was to maximize information transmitted within a given bandwidth over a limited time".
- Section 13.9, on the uncertainty operator: "It measures the failure of a function to be simultaneously supported in $[-\lambda,\lambda]$ and band-limited to $[-\lambda,\lambda]$."
- Section 13.8, on the prolate operator: "It appears from separation of variables in the computation of the spectrum of the Laplacian on the solid body given by a prolate spheroid".

In plain words: the tiny lowest eigenvalues are explained by a classic problem from Bell Labs. How well can a signal be short in time and narrow in frequency at once? The best signals are the "prolate" functions. This is a link to signal processing as mathematics. The book does not propose a signal experiment.

**(g) The real place alone: a Dirac operator and a curved surface.**

- Section 13.15: "The non-trivial zeros of the Riemann zeta function display a striking resemblance to the spectrum of a Dirac operator."
- Section 13.15: "this restriction of ${\bf W}_{\lambda}$ to the Sonin space, which is a selfadjoint operator, provides a spectral realization of the ultraviolet regime of the zeros of the Riemann zeta function."
- Section 13.15: "This ultraviolet spectral similarity suggests that one has spectrally captured the contribution of the archimedean place to the mysterious zeta spectrum."
- Section 13.15: "One can interpret this geometry as the compactification of a $2D$-Lorentzian surface with periodic time".

In plain words: one differential operator (the prolate operator, with no primes in it) has eigenvalues that behave like the zeros far up the line (the "ultraviolet" behaviour). The book does not claim that these eigenvalues are equal to the zeros. It says this holds "for two values $\lambda=1$ and $\lambda=\sqrt{2}$". It draws the matching geometry as a 2D surface with a time direction. The two picture files are named blackholenice.jpg and wirlingbh.png. I did not open them. The text itself does not use the words "black hole".

**(h) A quantum statistical system, but for zeta's values, not its zeros.**

- Section 8.4: the Bost-Connes system "is a quantum statistical mechanical system that encodes deep arithmetic information about the field of rational numbers". Its Hamiltonian is $H e_n = \log n \cdot e_n$ and its partition function is $Z(\beta) = \zeta(\beta)$.
- Section 1.2 gives Selberg's objection and agrees with it: "the mere appearance of the Riemann zeta function as a partition function does not, in itself, imply that its zeros play a fundamental role."

In plain words: there is a model system whose energy levels are log 1, log 2, log 3, and so on. Its thermodynamics gives zeta. The book itself says this does not give the zeros.

**(i) Two smaller mentions.**

- Section 2.8, a picture caption: "A barcode. This one encodes $14.1347251417$, the first digits of the first zero of the Riemann zeta function." This is an illustration of "spectra as barcodes". It is not a claim.
- Section 2.11: the work of Connes and Consani "provides a spectral interpretation of the zeros of zeta functions in the spirit of Hilbert and Pólya." This is the only place in the book where Hilbert and Pólya are named together.

### 1.4 Statements about building or measuring it

**None found.**

Keywords searched in all 17 chapters: physical, physics, experiment, laborator, quantum system, Hamiltonian, particle, optical, photon, cold atom, absorption, spectral line, Berry, Keating, Hilbert-P, Hilbert--P, "Hilbert and P", Polya, hopping, hop, delay, graph, xp, resonance, scattering, signal, simulat.

What the hits are:

- "cold atom", "hopping", "resonance", "Hilbert-P", and "xp" as a word: zero hits in the whole book. (The plain string "xp" only hits "\exp".)
- "laborator" in Chapter 13: only "Bell Labs", as history.
- "experiment" in Chapter 13: twice, both times meaning computer calculation (for example "The first "experimental" result").
- "Hamiltonian" in Chapter 13: the two semiclassical pictures in (d) and in Section 13.8.
- "delay", "optical", "photon", "particle": only in chapters that are not about zeta (history of physics, geometry, spacetime). Never near the zeros.
- "scattering": one hit, in Chapter 10, not about zeta.
- "simulat": zero hits in the whole book.
- "Polya": one hit, the sentence quoted in (i) above.

Section 13.5 has one sentence on physics ideas, but it is about a sum that counts primes, not about the zeros: "It is a wide-open question to use the ideas of quantum physics in order to understand the behavior of $\gamma(n)$ when $n\to \infty$."

### 1.5 What the authors say is still missing

The book never says "we lack a Hilbert-Polya operator" in those words. What it does say:

- Section 13.9: "What is not a theorem is the corresponding lower bound, namely that nothing in the spectrum of $QW_\lambda$ is smaller than what the uncertainty operator allows". And: "it is at present a hypothesis, which has been tested numerically in the range $5\leq\lambda^2\leq 300$."
- Section 13.9: "One should stress that this is not a proof: the convergence is obtained assuming the positivity of $QW_\lambda$, which is equivalent to the conclusion." And: "what is missing is the lower bound".
- Section 13.9, on the trace-formula argument: "This is only a first step, which is not yet sharp when compared with the computations described above."
- Section 13.15: the true operator D with the zeros as spectrum is only defined by assumption: "One can assume RH and let $D$ be the selfadjoint operator whose spectrum is formed of the imaginary parts of non-trivial zeros".
- Section 13.15: the choice of the square root operator is not unique: "The ambiguity in the choice of the Dirac square root $D$ is deeply related to the differential Galois theory of the prolate differential equation".
- Chapter 1, an endnote: "The true challenge is not in identifying this space, but in analyzing and understanding its structure."
- Section 1.2 reprints a 1996 letter of Bombieri with the old warning that a naive operator approach makes RH "the tautology that RH is true if and only if the spectrum is unitary."

One more thing you should know. Chapter 13 opens with this sentence: "According to a recent announcement (November 2026) of work of Levent Alpoge, based on the tremendous power of the Claude AI, it could be that one will not have to wait that long." Later the chapter still says RH "remains unresolved", with a footnote pointing back to that announcement. I did not look for the announcement and I cannot say anything about it.

---

## 2. Source 2: R. Andrews, A. Connes, A. La Gatta

Full title: "The uncertainty operator, the Weil ground state and the zeros of zeta: a numerical study and conditional positivity of the Weil quadratic form".

### 2.1 Access

- Freely readable. Abstract page: https://arxiv.org/abs/2611.13129
- PDF: https://arxiv.org/pdf/2611.13129 (the link answers, about 0.67 MB).
- arXiv says: "57 pages 7 Figures". Submitted 9 Nov 2026. Subjects: math.NT, math.QA.
- TeX file on disk: <scratch>/lit/2611.13129/x/prolate-weil-fine15.tex (1527 lines).

### 2.2 Table of contents

1. Introduction
2. The two operators (2.1 The Weil quadratic form on the window; 2.2 The arithmetic map and the radical; 2.3 Prolate spheroidal wave functions; 2.4 The uncertainty operator; 2.5 The Fuchs ladder; 2.6 The zero-integral constraint and the Hermite limit)
3. The dictionary (3.1 Sectors and the window; 3.2 The test vector and the upper bounds; 3.3 The hypothesis)
4. Numerical evidence for the spectrum (4.1 Method; 4.2 The even sector; 4.3 The odd sector and interlacing; 4.4 Counting)
5. Eliminating the minuscule eigenvalues by prolate conditioning (5.1 The prolate vectors; 5.2 The pole term; 5.3 Prolate conditioning)
6. The ground state (6.1 Simplicity, evenness, and the projection on the ground state; 6.2 From L^2 to the norm ||.||_1; 6.3 Normalization; 6.4 The three distances; 6.5 The next target)
7. Mellin transforms and the zeros of zeta (7.1 What the norm ||.||_1 controls; 7.2 Zeros of the Mellin transform of the ground state; 7.3 Computations)
8. Towards conditional positivity: the trace formula and the prolate conditioning (8.1 The semilocal framework; 8.2 The trace formula and its two-parameter form; 8.3 The uncertainty operator at scale sigma; 8.4 Transport by the scaling action; 8.5 Positivity with a margin on an explicit subspace; 8.6 The Schur reduction and the monotonicity argument; 8.7 Comparison with the computations and with the archimedean case; 8.8 Remaining questions)

Appendices: A Computing the prolate functions; B Computing theta_lambda and tau_lambda; C Quantities to report and validation; D The matrix of QW_lambda.

### 2.3 What the newly read sections contain (5, 7.1, 7.2, 8.1 to 8.6)

- **Section 5.** The authors build the "prolate vectors" by hand and compare them with the true lowest eigenvectors. They agree very well. Then they remove these vectors and one more direction (the "pole" direction). After that no tiny eigenvalue is left. The lowest remaining value is about 2/lambda. Quote: "the minuscule part of the Weil spectrum is entirely accounted for by the prolate side of the dictionary".
- **Section 7.1.** A simple bound. A certain L^1 distance between two functions controls the difference of their Mellin transforms on the whole critical strip.
- **Section 7.2.** The theorem that all zeros of the transform of the ground state are real. It needs only that the lowest eigenvalue is simple and the state is even. Then the logic: if the ground states converge to the target, RH follows. But the convergence is proved only by assuming positivity, which is RH itself.
- **Sections 8.1 to 8.6.** Pure operator theory. The Weil form is written as a trace: scaling (convolution) against the uncertainty operator. The good part comes from the "Sonin space". The bad (negative) part sits on a few nearly self-dual directions. Under one unproved hypothesis, called (H2'), the form is positive once a finite, explicit set of directions is removed. Then RH is reduced to the sign of a small matrix block. That block is not controlled.

These sections contain **no physics words at all**.

### 2.4 Passages that give a picture of the object

The paper has no physical interpretation. The words "physical", "physics", "Hamiltonian", "particle", "photon", "optic", "Berry", "Polya", "hopping", "resonance" do not occur in it. What it has is this:

- Abstract: "Applying the Dirichlet variational principle to the Weil quadratic form $QW_\lambda$ restricted to $L^2([\lambda^{-1},\lambda],\dstar)$—which involves only the primes $p\le\lambda^2$ of the Euler product—yields a canonical finite-dimensional Hermitian matrix approximation $QW_\lambda^N$ whose ground state has a Mellin transform with zeros proved to be real".
  In plain words: the object is a Hermitian matrix. Its lowest eigenvector is called the ground state. The zeros of zeta are approximated by the zeros of the Fourier transform (in log scale) of that eigenvector. They are not the eigenvalues of the matrix.
- Section 3.2 uses the word "energy" for the value of the form: "the energy of the test vector is the energy of the lower tail".
- Section 7.3: "The phenomenon was discovered in \cite[\S6]{CCM}, where the zeros of $\cM\eta$ appear as the spectrum of a self-adjoint rank-one perturbation of the scaling operator".
  In plain words: there is an operator whose eigenvalues are these approximate zeros. It is the scaling (momentum-like) operator on the segment, changed in one direction. It is built from the ground state. So one must already solve the Weil problem to write it down.
- Section 8.1: "the scaling action of $C_S$ becomes the regular representation, $(\theta(v)g)(u)=g(v^{-1}u)$". So the test function acts by convolution in the log variable.
- Section 8.7, a sampling picture: "Since $\cM f$ has exponential type $\log\lambda$, the test functions resolve the Mellin variable only at scale $\pi/\log\lambda$, while the zeros of $\zeta$ at height $t$ are spaced by $2\pi/\log(t/2\pi)$; the two coincide at $t=2\pi\lambda^2=\gamma$." And: "The conditioning removes the undersampled modes".
  In plain words: this is the language of signal sampling. A window of log-length 2 log lambda can only "see" frequencies at a fixed resolution. Below height 2 pi lambda^2 the zeros are too sparse for the window. That gives exactly lambda^2 special modes per sector.
- Acknowledgements: "We are indebted to Claude Shannon, both for creating information theory, which led to the work of Slepian and his collaborators on which this paper rests, and for the AI assistant bearing his name, which we used in the elaboration of this paper."

### 2.5 Statements about building or measuring it

**None found.**

Keywords searched in the whole TeX file: physical, physics, experiment, laborator, quantum, Hamiltonian, particle, optic, photon, cold atom, absorption, spectral line, Berry, Keating, Hilbert-P, Polya, hopping, hop, delay, resonan, scattering, energ, signal, band-limited, translation, emission, Dirac, scaling operator, self-adjoint.

What the hits are:

- "experiment": once, "high-precision numerical experiments".
- "quantum": once, in a book title in the references.
- "absorption": twice, in the everyday sense (a tail is "absorbed" by another term).
- "signal": once, in the title of Fuchs's 1964 paper.
- "energ": twice, as shown above.
- "translation": three times, see Section 3 below.
- All others: zero hits.

The only "machine" in the paper is a computer: "The computations of A.L.G. run on a cluster whose power is equivalent to that of one hundred A100 GPUs."

### 2.6 What the authors say is still missing

- Section 3.3: "Hypothesis \ref{hyp:LA} is thus strictly stronger than Weil positivity on the window, and it is tested, not proved, in this paper."
- Section 7.2, remark "on the logic": "The conditional results therefore do not give a proof; what they show is that the picture is self-consistent". And: "An unconditional treatment would have to replace the positivity by information on the spectral measure of $QW_\lambda$, which is exactly the lower bound direction of Hypothesis \ref{hyp:LA}."
- Section 8.3: "For the semilocal pair, (H2$'$) is open".
- Section 8.6: the needed two-sided estimates (R2): "we leave this open".
- Section 8.6: "The pole directions are not controlled by the explicit formula".
- Section 1, on Section 8: its theorems "are only a first step and not yet sharp compared with the numerical conditioning of Section \ref{sec:conditioning}."
- Section 8.8 "Remaining questions" lists five items. In short: (1) prove the localization statement for the semilocal pairs; (2) uniform two-sided estimates; (3) the sign of the small "transition-and-pole block"; (4) sharpen the conditioning and "understanding the law $\mu_\lambda\approx2/\lambda$"; (5) the accuracy of the zeros: "a finer target and a better normalization should push it to the $\delta_4^{1/2}$ or $\delta_4$ scale".
- Section 7.3 also reports a limit of the method. For lambda^2 = 250 the agreement with the true zeros ends near height 3100, "so that it is governed by $\lambda$ and not by the truncation."

Nothing in the paper speaks of a Hilbert-Polya operator or of a physical system as a goal.

---

## 3. The specific question: a particle on a segment that hops by log p

**Is the picture stated? No, not in either source.** The words Hamiltonian, particle and hop are never used for the restricted Weil form.

**Are the formulas there? Yes.** Here is what is written.

- The segment. Paper, Appendix D: "Let $L=2\log\lambda=\log\lambda^2$". So in the log variable the window has length log(lambda^2), and lambda^2 is the cut-off on the primes. Book, Section 13.7, says the same with a circle of length log mu, where mu = lambda^2.
- The prime term. Paper, Section 2.1: "$W_p(F)=\log p\sum_{m\ge1}p^{-m/2}\big(F(p^m)+F(p^{-m})\big)$", with "$F(x)=\int_0^\infty g(u)h(ux)\dstar$". The book has the same formula in Section 13.6.
- The same term in the log variable. Paper, Appendix D: "$W^\sharp_p[\omega]=\sum_{m\ge1,\ p^m\le\lambda^2}\frac{\log p}{p^{m/2}}\,\omega(m\log p)$".
- The sign. Paper, Section 2.1: "$\Psi=W_{0,2}-W_\R-\sum_pW_p$". The prime terms enter with a minus sign.

My reading of these formulas (not the authors' words): F(p^m) is the overlap of g with h shifted by m log p in the log variable. So the prime part of the form is minus a sum of shift operators by m log p, in both directions, with weight log p / p^(m/2), cut to the segment. That is exactly the "hopping" structure. The authors use it only as a formula for computing a matrix.

The nearest thing in words is in the paper, Section 8.3: "$U_p=\sum_kc_k^{(p)}T_{k\log p}$ ($T$ the translations in $\log u$, $c_k^{(p)}=O(p^{-\vert k\vert/2})$, from the Laurent expansion of $u_p$ in $p^{is}$)". But this U_p is a different object. It is the p-part of the Fourier transform, not the prime term of the Weil form. And it is called a translation, not a hop.

**The archimedean term (the multiplier log|tau|).** No physical meaning is given.

- Paper, Section 2.1: "In the variable $t=\log u$ the archimedean term is, up to bounded operators, the Fourier multiplier $\log\vert\tau\vert$, so that $QW_\lambda$ is a bounded-below form with compact resolvent".
- Paper, Section 8.6: "the structure $QW=\log\vert D\vert+$bounded".
- Paper, Section 8.3: the weight $\log(2+\vert s\vert)$ "is the symbol of the archimedean term of the Weil form". The matching form is named "the logarithmic Sobolev form".
- Book, Section 13.7: the n-th eigenvalue of A_lambda "is of the order of $\log n$". Book, Section 13.10.1: "The subtle distribution determined by the finite value $W_\R(h)$ contributes to the complexity of the problem."

So the role is clear in mathematics. This term is the only unbounded part. It grows like the log of the frequency. It makes the spectrum discrete. But nobody calls it a kinetic energy or gives it a physical name. The book gives pictures for the real place as a whole (the Hamiltonian 2 pi q p, the prolate operator, the 2D surface in Section 13.15), not for this multiplier.

**The pole term.** No physical meaning is given.

- Paper, Section 5.2: "the pole part of $QW_\lambda$ is the rank-one form $+2\,\ell(g)^2$ on $\iota$-even functions and $-2\,\ell(g)^2$ on $\iota$-odd functions." Here l(g) is the overlap of g with u^(1/2).
- Paper, Section 6.2: "the pole vector $u^{\pm1/2}$ of the explicit formula".
- Paper, Section 8.6: "The two pole directions are therefore ordinary directions of Rayleigh quotient $O(1)$". The same passage says the pole term is cancelled "to the order $\lambda^2$, by the prime terms".
- Book, Section 13.9: "the function $u^{1/2}$ responsible for the pole term". Book, Section 13.10.1: the two matching conditions are "expressed as one-dimensional terms $H^0$ and $H^2$". This is a meaning in cohomology, not in physics.
- Book, Section 13.10.3: a different log term, the divergent "$2h (1) \log \lambda$", is the one called "white light".

So the pole term is a rank-one piece along one fixed vector. It is large, and the prime terms cancel most of it. That is all the sources say.

---

## 4. The specific question: the correction factor beyond first order in 1/lambda^2

**Neither source states a factor exp(t^2/(16 pi lambda^2)), or any Gaussian-type factor in t.** I searched both for "16\pi", "Gaussian", "correction", "second order", "second-order", "\lambda^{-4}", "factor close to one".

What the paper does say:

- Section 6.4, first order only, and for the functions, not for the transform: "$h_\lambda-h$ is $\lambda^{-2}$ times a Hermite-type function (e.g. $h_{0,\lambda}=h_0-\frac{\sqrt6}{32\pi}\lambda^{-2}h_4+O(\lambda^{-4})$ uniformly on $[-\lambda,\lambda]$)".
- Section 6.4: the distance to the target "should decay like $\lambda^{-2}\log\lambda$, a property of the Hermite limit of the prolate functions and not of the Weil form."
- Section 6.4 names a second-order expansion but does not write it: "(or with $\cE$ of the second-order Meixner--Sch\"afke expansion of $h_\lambda$)".
- Section 6.4, numbers: lambda^2 times the distance "is fitted by $0.1247+0.044\lambda^{-2}$ for $\lambda^2\ge22$".
- Section 7.3, the only sentence about a factor on the transform: "the prolate-to-Hermite correction, which however affects $\cM\tau_\lambda$ and $\cM\tau$ by a factor close to one near the zeros".
- Section 7.3, an empirical law for the error of each zero: "$\vert t_j-\gamma_j\vert$ behaves like $\epsilon_\lambda(1)\,\vert\Xi'(\gamma_j)\vert^{-1.9}$".
- Section 6.5 and Section 2.6 (Proposition on H_K): for the limit functions, the transform is xi times a polynomial in s^2. This is exact, but it is about the lambda = infinity limit, not about a correction in 1/lambda^2.
- Section 8.8, item 5, says a "finer target" is still to be found.

The book, Section 13.9, gives only the limit: the ground state converges to a target whose Mellin transform is "$\frac14\,\xi\left(s+\frac12\right)$". No correction term at all.

So a closed formula for the correction factor, to any order beyond the first, is open ground as far as these two sources go.

---

## 5. In plain words

1. Today the object is a mathematical recipe, not a machine. Take the primes up to a cut-off lambda^2 and a segment of length log(lambda^2). Build one symmetric matrix on it from a classical formula of Weil.
2. Find the lowest eigenvector of that matrix. The authors call it the ground state.
3. Take the Fourier transform of that vector in the log variable. The points where it is zero are, to hundreds of digits, the first zeros of zeta. With the 53 primes below 250 one gets the first thousand zeros with more than 500 digits each.
4. So the zeros are not the energy levels of this matrix. They are the "silent frequencies" of its ground state. One can also write them as the spectrum of a second operator, but that operator is built from the ground state.
5. In the older, infinite picture of Connes the zeros are an "absorption spectrum": dark lines missing from white light, on an abstract space made from all primes. Each prime is a closed loop of length log p there.
6. The reason for the huge accuracy is a fact from signal theory. A signal cannot be short in time and narrow in frequency at once. The best compromise signals (prolate functions) explain the tiny lowest eigenvalues.
7. The sources use physical words only as analogies: dark lines, white light, a photographic negative, a Hamiltonian "q times p", a curved 2D surface. Neither source describes an experiment, an optical or quantum device, or a simulation.
8. Neither source describes the matrix as a particle hopping by log p. The formulas allow this reading. If you say it, it is your own description, and it seems to be new wording.
9. Neither source says what the archimedean term and the pole term mean physically.
10. Neither source gives the correction factor between the ground state's transform and Riemann's Xi beyond the first order. No Gaussian factor appears.
11. What is not known: that the matrix is never negative, for every cut-off. That statement is the Riemann hypothesis itself. The authors say plainly that their results are conditional and "not a proof".
12. Also not known: an operator given in advance, without solving the problem first, whose spectrum is exactly the zeros. The book only says that such a shape "slowly emerges".
