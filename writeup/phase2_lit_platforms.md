# Phase 2 literature check: experiments on zeta zeros, and platforms that could host the Connes hopping system

> Note added 17 December 2026: every quotation in this report was checked against the original sources. The corrections (a few dates, versions, titles and reworded quotations) are listed in `quote_check_phase2.md`; where the two differ, that file is right.

Date of search: 10 December 2026. Helper report for dig 4 ("a physical form") and dig 5.

How to read this report. Words in "double quotes" are exact quotes from text I saw myself (PDF text or arXiv abstract). Where a quote came to me only through the web-fetch tool (which reads the page and answers), I say "via fetch tool". Things I say from memory are marked "from memory, not checked". Things that are my own reading are marked "my reading". In quotes from arXiv abstracts I removed the TeX marks (dollar signs, backslashes) and nothing else.

## Short overall verdict

- Nobody has built, or proposed to build, the Connes system (a particle on a segment that hops by ln k). I found no paper that does.
- Every experiment on zeta zeros so far puts zeta in by hand. Either the driving waveform is computed from zeta, or the wave is shaped as the Fourier transform of zeta, or a state is prepared with weights n^(-s). No experiment finds the zeros from a system that only "knows" the primes.
- The closest existing idea is Berry's 2015 proposal. His initial wave is a row of narrow spikes at the positions u = log n with weights 1/sqrt(n), cut to a finite window. That is the same geometry as our hops (shifts by log n, weights 1/sqrt n). But it is a prepared wave, not a Hamiltonian with a ground state, and it uses all integers n, not prime powers with weight ln p.
- No lattice platform offers hops by arbitrary real distances. All of them hop by multiples of a lattice step. Only continuous optical systems (a mask in a Fourier plane, or a waveform in time) give incommensurate distances for free.
- The background term has a name in mathematics: the "logarithmic Laplacian". Its kernel is 1/|x - y| in one dimension and its symbol is 2 log|momentum|. This matches the short-distance part of our background (hops of strength 1/(2x), energy log|momentum|).
- The best fit I found is in optics: a degenerate cavity laser with a spatial light modulator in one plane and an aperture in the Fourier plane. This architecture exists (Weizmann group). It is "slit + mask", and the laser picks a low-loss mode by itself.
- The hard limits are amplitude accuracy (percent level is normal, 1e-4 is the best claim I saw) and dynamic range (1e-4 to 1e-5 is normal; 1e-10 exists only in special fields such as coronagraphs and pulse-contrast meters).

---

## Q1. Existing experiments and proposals that "measure" or "simulate" zeta zeros

**Verdict.** Five experiments on the zeros (two of them are preprints that are not reviewed), two experiments on primes, and the rest are proposals. In all of them zeta, or the list of primes, is put in by hand. None is a hopping system. None is the Connes system.

| Work | Physical system | Put in by hand? | What was measured, accuracy | Status |
|---|---|---|---|---|
| van der Pol 1947 | A paper disc with a saw-tooth edge, rotated in a light beam, photocell, electronic Fourier analysis | Yes. The edge is the function exp(-u/2) floor(exp u) - exp(u/2), whose Fourier transform is zeta(1/2+it)/(1/2+it) | Berry 2012 writes: "In this way, the lowest 25 Riemann zeros were identified." Accuracy: not known to me | Experiment. I could not read the original (download refused) |
| Berry 2012 | Far-field (Fraunhofer) pattern of a shaped wave, light with a spatial light modulator, or microwaves with an antenna | Yes. The wave is the Fourier transform of Xi(t) (pattern 1) or of zeta(1/2+it)/(1/2+it) (pattern 2) | Nothing measured. First side lobe over peak: 2.6e-6 for pattern 1, 0.00203 for pattern 2 | Proposal |
| Berry 2015 | Same idea | Yes. G(t) = a(t-T) zeta(1/2+it) with a Gaussian a. The initial wave is a sum of Gaussian spikes at u = log n with weights n^(-1/2-iT), minus a smooth exponential | Nothing measured | Proposal |
| Creffield, Sierra 2015 | Cold atoms in a shaken optical lattice (Floquet) | Yes. The shaking waveform is computed from Xi | Numerical simulation only. Observable: expansion rate of the cloud. In the simulation the quasienergies follow Xi "over at least six orders of magnitude" | Proposal |
| He et al. 2020 (PRA 101, 043402) | One trapped-ion qubit, driven periodically | Yes (driving waveform) | "the first non-trivial zeros of the Riemann zeta function and the first two zeros of Pólya's fake zeta function" (abstract). I read: first zero 14.1347 | Experiment |
| He et al. 2021 (npj Quantum Inf. 7, 109) | One 171Yb+ ion in a Paul trap, microwave drive from an arbitrary waveform generator | Yes. The waveform is built from g(E) = -zeta(z)/z | "allowing the first eighty Riemann zeros to be resolved"; "Most of the zeros can be identified with an accuracy of 1 % or better" | Experiment |
| Wei et al. 2025 (arXiv:2511.11199) | Five nuclear spins (NMR, 600 MHz), "dynamical quantum phase transitions" | Yes. A state with weights n^(-beta), n up to 16, is prepared | Five zeros: 14.12, 20.96, 25.09, 30.44, 32.93 (true: 14.13, 21.02, 25.01, 30.43, 32.94) | Experiment, preprint |
| Wang 2026 (Zenodo 19135531) | Rigetti superconducting chip, 3 and 8 qubits | Not clear from the abstract | Claims the first zero 14.134725. No error bar in the abstract | Preprint, not reviewed. Abstract only, via fetch tool |
| Cassettari, Mussardo, Trombettoni 2022 | A light pattern made with a spatial light modulator | Yes. The list of primes | See below | Experiment on light only |
| Li et al. 2020 (Opt. Express 28, 11965) | Spatial light modulator, far field | Yes. Gratings with periods equal to the primes below 149 | Primes, not zeros: "optically sieve all prime numbers below 149^2 = 22201" | Experiment |
| Mack et al. 2010 | Wave packet in a trap whose levels go like log n | Yes (the log spectrum) | Autocorrelation gives zeta, but only to the right of Re s = 1 | Proposal. Second-hand (search summary) |
| Feiler, Schleich 2013 | An oscillator (cavity mode or ion motion) coupled to one two-level atom; interaction is log of the photon number | Yes (the log interaction) | "We propose measurements on a quantum system to realize the Riemann zeta function" (via fetch tool). Two entangled systems are needed to reach the critical strip. The log interaction is not realised | Proposal. No cold atoms in it |
| Gleisberg et al. 2018; Gleisberg, Schleich 2022 | Atoms in a trap with log spectrum | Yes | Factoring numbers, not zeros | Proposals (abstracts) |
| Torosov, Della Valle, Longhi 2013 | Tight-binding chain (ions or waveguides) with engineered nearest-neighbour hops | Yes | Autocorrelation gives the Hurwitz zeta "with σ>1" only | Proposal (abstract) |
| Sierra 2014, 2016 | Massless Dirac fermion in Rindler space with mirrors; "we propose an interferometer that may yield an experimental observation of the Riemann zeros" | Yes. Mirror positions from the primes or square-free integers, and a phase tuned to the phase of zeta | Nothing measured | Proposal (abstracts) |
| Yu, Piao, Park 2024 (PRB 110, L220201) | Light scattering from a row of scatterers, Born approximation | Yes | Nothing measured | Proposal (abstract and keyword check of the text) |

**Cassettari, Mussardo, Trombettoni (read carefully, arXiv v1).**

- What they built: two light patterns, for N = 10 and N = 15 primes, and one for 10 "lucky numbers". Laser at 1064 nm, liquid-crystal modulator (Hamamatsu X10468), lens f = 75 mm, CCD camera.
- No atoms were trapped. The potentials "are meant to be implemented with light that is red-detuned".
- What V_N is: the potential whose first N energy levels are the first N primes. It is computed beforehand from the list of primes by supersymmetric quantum mechanics. So the primes are an input.
- Accuracy: "The root-mean-square (r.m.s.) fractional discrepancy between the theoretical and the experimental potentials is 10% for V10 (x) and 7% for V15 (x), giving an r.m.s. fractional discrepancy between the eigenvalues and the primes of 8% and 6% respectively."
- The eigenvalues "match the primes if rounded to the nearest integer". The paper has no atoms, so these eigenvalues must be computed from the measured light profile (my reading; I did not find the sentence that says so).
- For rubidium the energy unit would be h x 0.029 Hz and the depth k_B x 47 pK. They say this needs temperatures "beyond what has been experimentally realized".
- Size limit: "we achieve 1D potentials that are up to 100-pixel long".
- It has nothing to do with the zeta zeros. It is useful for us only as a measured number for how well a modulator makes a given 1D potential: 7 to 10 % without correction.

**Not found.** Any optical, acoustic, microwave, frequency-comb or Talbot experiment on the zeros. Any experiment that carries out Berry's proposal. One search summary says the same.

---

## Q2. Platforms with programmable long-range hopping

**Verdict.** Programmable long-range hopping exists on several platforms. But hop distances are always multiples of a lattice step. The number of sites is small (tens) except in photonic frequency lattices (100,000). Amplitudes are good to a few percent where a number is given. Only photonic frequency lattices read out the Fourier distribution directly.

- **Momentum-state lattices (Gadway group; Meier, An, Gadway 2016).** Sites are atomic momentum states, 21 of them. Each link has its own laser frequency. "The tunneling phases and the site energies are essentially exact". Amplitudes: "a typical uncertainty in the tunneling amplitude of a few percent (1.3% in the case of the data shown". Hard walls: yes, "we impose hard-wall-like open boundary". Longer hops: next-nearest neighbours by "higher-order Bragg transitions" (zigzag chains, An et al. 2018). Hops are multiples of two photon recoils only. Readout: absorption picture of the site populations. That is the state itself, not its Fourier transform. Ground states have been prepared (abstract of An et al. 2018: "the extremal eigenstates of this system, the ground state and the most-excited state"). Dynamic range: no number; they must cut image noise by a threshold.
- **Synthetic frequency dimension (Fan group; Dutt et al. 2019, 2022; Senanian et al. 2022).** Sites are the modes of a ring resonator. A modulator driven by a waveform makes the hops. "The strength and range of the couplings along the lattice can be dynamically reconfigured by changing the amplitude and frequency of modulation." Long-range hops come "by simply incorporating additional frequency drives". In Senanian et al., "different lists of tunneling amplitudes (Jk ) can be programmed"; the ring has a mode spacing of 1.226045 MHz and a 40 GHz modulator, "over 100,000 lattice sites". Hops are multiples of the mode spacing. But the lattice is so fine that any real distance can be rounded to it with a relative error of about 1e-4 to 1e-5 (my arithmetic: half a site out of ten thousand to a hundred thousand). Hard walls: Dutt et al. 2022 made them "by strongly coupling it to an auxiliary ring" and saw "the discretization of the band structure". Readout: "time-resolved transmission measurements of this system result in a direct "read out" of its band structure"; "time maps to momentum". So the output light as a function of time within one round trip is the Fourier distribution. This is the observable we need. Amplitude accuracy and dynamic range: no numbers in what I read. There is no cooling to a ground state; a state is selected by the laser detuning. Loss can be programmed too: Wang et al. 2021 used "simultaneous phase and amplitude modulations".
- **Spectral lattices by four-wave mixing (Bell et al. 2017).** A signal hops between frequency channels in a fibre. Hop distance is the spacing of pump lasers (100 GHz). A third pump gave "2nd and 3rd order hopping". Single pass, no ground state. Here the frequency axis is continuous, so unequal spacings look possible (my reading; not shown in the paper).
- **Time-multiplexed networks (Marandi group; Leefmans et al. 2021).** Sites are 64 light pulses in a fibre loop. Each hop range needs its own delay line: they had four, "the ±TR and the ±4TR delay lines". Modulators in the delay lines set each coupling. Open ends are possible ("open boundary conditions (OBCs)"). The couplings are dissipative. Readout: the pulse amplitudes, that is the state itself. Hops are multiples of the pulse spacing. Amplitude accuracy: not found.
- **Trapped-ion chains (Monroe RMP 2021).** Couplings fall like a power law, "α can be tuned between 0 and 3". The power law is approximate. Arbitrary coupling graphs are proposed (Korenblit et al. 2012: "arbitrary multidimensional spin-spin interaction graphs"). A single spin flip hops like a particle (Jurcevic et al. 2014). Sites: tens of ions, so lattice distances only, and too coarse for ln 2, ln 3, ln 4. Open ends come for free. Readout: fluorescence of each ion; the Fourier distribution needs extra steps. Amplitude accuracy: not found.
- **Rydberg and dipolar arrays.** Hopping "by dipolar exchange interaction" (de Léséleuc et al. 2019, abstract). The distance law is fixed by physics (1/r^3; from memory, not checked). Positions can be chosen freely with tweezers (from memory, not checked), but the strengths cannot be programmed range by range.
- **Superconducting circuits.** Zhang et al. 2023: 10 qubits on a metamaterial bus with "in situ tunability of both the hopping range and the on-site interaction" (abstract). Hung et al. 2021 (parametric cavity) and Xie et al. 2026 (microwave photons in a frequency dimension): titles only. Few sites.
- **Atom clouds in a cavity (Periwal et al. 2021).** "By programming the distance-dependence of interactions" they make non-local coupling graphs, among them a tree. Abstract only. Few sites.

### Comparison table: platforms against our needs

| Platform | Arbitrary real hop distances? | Number of ranges | Amplitude accuracy | Hard walls | Readout of Fourier distribution | Dynamic range |
|---|---|---|---|---|---|---|
| Momentum-state lattice (atoms) | No. Lattice multiples | 1 to 2 shown | few %, 1.3 % in one case | Yes | No. Reads site populations | Low. Image noise; no number |
| Synthetic frequency dimension (ring + modulator) | No, but 1e5 sites, so rounding error about 1e-4 to 1e-5 (my arithmetic) | Many. Set by the waveform | Not found | Yes, shown once (auxiliary ring) | Yes, direct (time trace) | Not found |
| Four-wave-mixing spectral lattice | Perhaps (my reading) | 3 shown | Not found | No | Not shown | Not found |
| Time-multiplexed pulses in a loop | No. Pulse spacing multiples | One per delay line; 2 shown | Not found | Yes | No. Reads pulse amplitudes | Not found |
| Trapped-ion chain | No. Ion index | All ranges at once, power law only; arbitrary graph proposed | Not found | Yes (chain ends) | Needs extra steps | Limited by shot count |
| Rydberg array | Positions free, law fixed | Fixed law | Not found | Yes | Needs extra steps | Limited by shot count |
| Superconducting qubits | No | Tunable range, 10 sites | Not found | Yes | Needs extra steps | Limited by shot count |
| Shaped wave + lens (Berry) | Yes. Any spikes at log n | Any | SLM: 7 to 10 % raw (Cassettari); 1e-4 best claim (Zupancic) | Yes (window) | Yes. Far field | Camera; 1e-4 with a point detector (Zupancic) |
| Degenerate cavity laser with SLM and Fourier aperture (see Q6) | Yes. The mask is a free function | Any | Not stated | Yes. A real slit | Yes. Both planes are imaged | Not stated |
| Cold atoms in a DMD potential (dual picture, see Q4) | Yes. Any cosines | Any | 4 to 6 % rms on atoms (Tajik) | Box traps exist | Yes in principle (density in the trap) | 5 decades with single-atom counting (Chang) |

---

## Q3. Logarithmic dispersion and 1/r hopping

**Verdict.** Yes, it exists, mainly in mathematics. The operator with symbol log|momentum| is called the logarithmic Laplacian. Its kernel in one dimension is 1/|x - y|. This is our background term. In physics, 1/r couplings are realised in ion chains, but I found no paper that says "kinetic energy proportional to log|p|" for a particle. For the digamma term, the known physical reading is the inverted harmonic oscillator and the dilation ("xp") Hamiltonian.

- **The logarithmic Laplacian.** Chen and Weth (arXiv:1710.03416): "we study the logarithmic Laplacian operator L_Δ, which is a singular integral operator with symbol 2 log|ζ|". Their formula has the kernel c_N / |x-y|^N with "c_N = π^{-N/2} Γ(N/2)". For N = 1 this constant is 1 (my evaluation). So kernel 1/|x-y| goes with 2 log|momentum|, and our 1/(2x) goes with log|momentum|. Their constant contains the digamma function: "ρ_N = 2 log 2 + ψ(N/2) - γ". The operator "arises as formal derivative" of the fractional Laplacians at order zero. They treat it on bounded domains with Dirichlet conditions. As far as I can see this is the same as our rule "hops that leave the segment are cut" (my reading). Laptev and Weth (arXiv:2009.03395) give "asymptotic formulae for the discrete spectrum of the operator (1/2) log(-Δ)" on bounded sets, for dimension 2 and higher in the abstract. Connes's group calls the form "the logarithmic Sobolev form" (your notes). They do not cite this literature in the parts you read. This is a ready-made mathematical home for dig 4.
- **Lattice with 1/r hopping.** For real hops of strength 1/r to both sides, the band is the sum of cos(k r)/r, which equals -ln(2 |sin(k/2)|). I checked this numerically here. For small k it is -ln|k|. So a chain with 1/r hops has a log dispersion for waves much longer than the lattice step. In our continuum model the log is at large momentum. The two statements are the same when the lattice step is much smaller than all hop lengths (my remark).
- **Where 1/r couplings exist.** Ion chains: alpha between 0 and 3, so alpha = 1 is inside the range; the review shows a "best fit power law (red line) of α = 1" in one figure. Hauke and Tagliacozzo 2013 find three regimes, with alpha = 1 as a border ("fully non-local for α<1"). Jurcevic et al. 2014 see "the divergence of quasiparticle velocity" for long range. None of them says "logarithmic dispersion". Vodola et al. 2014 (long-range Kitaev chain): alpha = 1 separates two regimes of correlations. Akhanjee 2009: "an infrared divergent conductivity for 1/r hopping (α=1)". Gebhard, Girndt, Ruckenstein 1993: exactly solvable chains "with long range, 1/r hopping" (their hops alternate in sign and the band is linear; from memory, not checked). Goswami et al. 2026: a transmission line that "emulates a synthetic photonic lattice with a slow logarithmic decay of hopping amplitudes" (a proposal, and a different law).
- **"Logarithmic dispersion" by name.** One hit: Balaban et al. 1997, "the logarithmic dispersion of edge magneto-plasmons" in a two-dimensional electron gas. This is a collective wave, not a particle. Schulz 1993: electrons in one dimension with "V(r) ≈ 1/r". The Fourier transform of 1/r in one dimension is a logarithm (from memory; the abstract does not say it). So a 1D Coulomb force is the same mathematical object as our background, but as an interaction, not as a hop.
- **Dyson's hierarchical model, 2D Coulomb analogies.** Not checked. My searches gave no useful hit.
- **Meaning of the digamma term.** Bhaduri, Khare, Law 1995: "The smooth phase of the Zeta function along the line of the zeros is related to the quantum density of states of an inverted oscillator." Betzios, Gaddam, Papadoulaki 2021: a Hamiltonian "related to the Dilation operator" that "captures the near horizon dynamics of the scattering matrix of the Schwarzschild black hole". Sierra 2014: Rindler space; the Hamiltonian "becomes the Berry-Keating Hamiltonian (x p + p x)/2". Twamley and Milburn 2006: the Mellin transform as a change of basis to a "Hyperbolic momentum", with "possible physical realisations". Coulomb and 1/x^2 potentials: not checked.
- **Two readings of the archimedean term, then.** (1) In the hop picture it is the logarithmic Laplacian: hops by every distance with strength 1/(2x). (2) In the dual picture it is a smooth potential that grows like log|t|; that is the smooth density of states of the inverted oscillator. Both are mathematics that exists. Neither has been built as a kinetic energy.

---

## Q4. The dual picture: quasi-periodic potentials and programmable 1D potentials

**Verdict.** A particle in a sum of two incommensurate cosines is standard. A sum of many chosen cosines can be made with a micromirror device. But a band-limited particle (a hard cut in momentum in place of the kinetic energy) is not a standard set-up; I found none. Measured accuracy of programmed 1D potentials is 4 to 10 % rms. The best claim for beam shaping is the 1e-4 level.

- **Quasi-periodic lattices.** Roati et al. 2008: "a onedimensional quasi-periodic lattice" from two laser wavelengths. Viebahn et al. 2019 (Schneider group): "an eightfold rotationally symmetric optical lattice, realising a two-dimensional quasicrystalline potential". Yao et al. 2019: theory of "shallow, one-dimensional, quasiperiodic models" in continuous space. All have ordinary kinetic energy p^2/2m.
- **Arbitrary 1D potentials.** Tajik et al. 2019: "arbitrary optical dipole potentials for one-dimensional (1D) degenerate Bose gases", for example "a box-like potential with a sinusoidally modulated bottom". After an optimisation loop on the atoms: "RMS calculated over the gray shaded region is (a) 4.4%, (b) 5.5%, (c) 4.2% and (d) 5.9%." Gauthier et al. 2016: direct imaging of a micromirror device, "630(10) nm" resolution, grey levels by fast switching. Cassettari et al. 2022: 7 to 10 % rms on the light, without correction.
- **Best accuracy claims.** Zupancic et al. 2016: "exceptionally precise optical potentials with four orders of magnitude of dynamic range and wavefront errors as low as λ/50"; a shaped beam "follows the theoretical prediction down to the noise floor at 10−4". This is for a beam measured with a photodiode behind a pinhole, not for a potential measured on atoms. Bowman et al. 2017: a computed fidelity "F=0.999997", but measured "uncorrected experimental realisation of our patterns with F = 0.97".
- **Hard walls in space.** Box traps are standard (review by Navon, Smith, Hadzibabic 2021). Tajik et al. made "a 160 μm long box-like potential".
- **What does not fit.** Our dual system needs a hard limit in momentum (the segment 0 to L) and no p^2 term. Atoms have p^2/2m and no hard momentum limit. Dig 3 plans to test this softening numerically. I found no paper on it.
- **A lattice version (my reading, not from a paper).** A band-limited function is fixed by its samples. On the sample points the dual system looks like a chain with an on-site potential made of many incommensurate cosines, a many-frequency cousin of the Aubry-André model. But sampling turns the hard walls into a wrap-around. So it is not the same system.

---

## Q5. Dynamic range

**Verdict.** 1e-4 to 1e-5 is reachable with care. 1e-10 has been reached only in two special fields. Berry's way out was to change the wave, which we cannot do with a ground state.

- **Berry 2012, exact numbers.** For the Xi wave the first side lobe is at I(θ*)/I(0) = 2.6 × 10^-6. He writes: "This is small, so observation of the zeros, as envisaged here, could be difficult: even with dynamic range sufficient to detect the intensity in the side lobes, noise could be a problem." For zeta(1/2+it)/(1/2+it) the ratio is 0.00203: "This is still small, but has a better chance of being detectable experimentally." And: "detecting as many as 25 zeros would be a challenge".
- **Berry 2015, what he proposed instead.** "To overcome this, new Fourier pairs are derived, whose sidelobes are not weak. These are transforms of the zeta function on the critical line, modulated by functions with no zeros on the line." The form is G(t) = a(t-T) zeta(1/2+it). The Gaussian choice of a "seems to be the most promising candidate for experimental exploration". The shift T lets one brighten a chosen range of zeros. Ways to do it: "suitably programming a spatial light modulator", or "microwaves with a suitably sculpted antenna, sound, or ... optical or acoustic surface waves".
- **Why this does not carry over directly.** Berry may choose any wave. Our wave is the ground state. It is Xi-like and falls fast. So the faintness is built in (my reading). The Floquet team met the same wall: with Xi "only the lowest two Riemann zeros were resolvable", and they moved to -zeta(s)/s to get 80.
- **Momentum distributions of atoms.** Chang et al. 2016 (metastable helium, single-atom counting): "it allows us to investigate the atomic density over more than 5 decades". The dense peak saturates the detector, so they measure in two steps. Ordinary absorption imaging is far worse; no number found.
- **Optical patterns.** Zupancic et al.: four orders of magnitude with a point detector. Coronagraph testbeds for exoplanets: about 4e-10 contrast in a dark region (second-hand, search summary of JPL reports). That is reached in vacuum, with deformable mirrors that actively cancel the light.
- **Light pulses in time.** A single-shot fourth-order autocorrelator reached "a dynamic range of approximately 10^11" (Wang et al. 2019, abstract). Scanning third-order cross-correlators are quoted up to 10^13 (second-hand, search summary). This matters if the dark lines are put on the time axis.
- **Bottom line.** With your numbers (1e-5 at the first zero, 1e-10 near the tenth), a normal detector sees the first zero or two. The tenth zero needs the methods of pulse-contrast or coronagraph work.

---

## Q6. Laser resonators as a platform ("slit + mask", P V P)

**Verdict.** The idea stands on solid ground. (a) Yes: the modes of a confocal resonator with finite square mirrors are prolate spheroidal functions, shown by Boyd and Gordon in 1961 with the mathematics of Slepian and Pollak. (b) A laser with a spatial light modulator in one plane and an aperture in the Fourier plane exists and was used to solve a mathematical problem by lasing. A slit plus a 1D mask from a table of numbers fits this architecture. (c) I found no paper, outside Connes's group, that links laser modes or the Slepian problem to the zeta zeros. (d) The laser picks the lowest-loss mode only when the losses differ enough. With nearly equal losses it gives a mixture.

**(a) The historical statement.**

- Boyd and Gordon, Bell Syst. Tech. J. 40, 489 (1961). Read via fetch tool from the scanned text; the scan is noisy. "The reflector is assumed square and of dimension 2a". "Slepian and Pollak have considered the following integral equation." The mode functions are products S0m(c, x/a) S0n(c, y/a) of "the angular and radial wave functions in prolate spheroidal coordinates as defined by Flammer". A figure caption speaks of "The exact dependence given by the angular prolate spheroidal function". The integral equation itself comes from the paraxial approximation. Hermite-Gauss functions are the approximation near the mirror centre.
- Slepian and Pollak, Bell Syst. Tech. J. 40, 43 (1961), same volume. "A complete set of bandlimited functions is described which possesses the curious property of being orthogonal" (the tool cut the sentence here; from memory it goes on: over a finite interval and over the whole line). The fetch tool found no word about masers or resonators in it.
- Fox and Li, same volume, p. 453. Not read. Boyd and Gordon describe it as "numerical self-consistent field calculations based on Huygens' principle", mainly for plane mirrors.
- Miller 2019 (review, arXiv:1904.05427): "with finite rectangular apertures, we obtain the linear prolate functions, and finite circular apertures lead to circular prolate spheroidal functions"; the linear ones are "the eigenfunctions of the finite Fourier transform".
- So the exact statement is: for square or strip mirrors, in the paraxial approximation, one pass of a confocal resonator is a finite Fourier transform, and its modes are the prolate functions. For round mirrors they are the circular version. The empty confocal cavity with a slit is thus a physical copy of the Slepian operator that Connes's group uses.

**(b) Digital degenerate cavity lasers (Weizmann group).**

- Architecture (Tradonsky et al., arXiv:1805.10967; published as Sci. Adv. 5, eaax4530, 2019): "a ring degenerate cavity laser that includes a gain medium, two 4f telescopes, an amplitude spatial light modulator (SLM), an intra-cavity aperture, three high reflectivity mirrors and an output coupler". On the modulator "the transmittance at each pixel is controlled independently". "an intra-cavity aperture (compact support mask) is placed at the Fourier plane".
- How it computes: "the phase distribution that experiences the minimal loss is the most probable lasing mode, due to mode competition." In the early stage "The fastest growing mode in this stage is hence the eigenmode of the linear mapping with the highest eigenvalue."
- Number of modes: the cavity "can support up to 100,000 degenerate transverse modes". Nixon et al. 2013: the number "can be controlled from 1 to 320,000" by a pinhole in the Fourier plane.
- Hardware: Nd:YAG rod, 10 mm wide and 11 cm long, flash-lamp pulses, 1064 nm, lenses of 750 mm and 500 mm, cavity about 5 m, "round-trip times (~20ns)". In practice the modulator is a reflective phase-only device (Hamamatsu X13138-03, reflectivity "about 98%"). Amplitude is set by "manipulating the phase difference between 2 × 2 adjacent pixels" and filtering at the aperture (Tradonsky et al. 2021). Pixel size 20 μm.
- What was shown: objects reconstructed at low resolution, "(about 20x20)", in under 100 ns. In the 2021 paper: Hermite-Gauss modes "up to HG50,50", and "a square aperture" that makes the wanted pattern "the minimal loss mode".
- Mask accuracy: not stated in the two papers I read. For a different laser (Ngcobo et al. 2013, a modulator as end mirror) the efficiency "had a standard deviation of ~0.4% across all gray levels".
- Dynamic range of the measured patterns: not stated. They use cameras.
- Can it do "slit + mask" with a 1D table of numbers? In principle yes. The mask is set pixel by pixel. An aperture "of arbitrary shape and size" can go in the far-field plane; a slit is such an aperture. Both planes are imaged onto a camera. Open points (my reading): the mask must be a loss, so V must be shifted to be positive; the mask depth is limited by the modulator; the device is two-dimensional, so the second direction must be made harmless; the rank-one pole term is not a mask and needs a separate trick. For cut-off 13 and zeros up to height 50 one needs about 40 resolved points across the mask (my arithmetic). The HG50,50 result suggests that this is within reach.

**(c) Links between laser modes or the Slepian problem and the zeta zeros.** None found outside Connes's group. arXiv search for prolate + zeta + zeros gives Connes and Consani 2021, Connes and Moscovici 2021, Connes and Consani 2020, and one unrelated paper. A web search gave a Delft thesis on "The Hilbert-Polya Conjecture and the Prolate Spheroidal Operator" (title only; it is about the Connes-Moscovici operator). No paper connects resonator modes with zeta. So this link would be new as far as my search goes.

**(d) One mode or a mixture?**

- Tradonsky et al. say it openly: "there might be other stable lasing modes in our nonlinear cavity, which can lead to a wrong solution". The laser starts from about 2500 independent noise patterns per round trip, and they compete.
- Without an aperture the same laser runs on all modes at once (up to 320,000). So equal losses give a mixture, not one mode.
- General laser physics (Bagwell 2003, abstract, on semiconductor lasers): the modes have different intensity patterns in space, and this "makes each region of space an independent single-mode laser". So several modes can lase together even when one has the lowest loss.
- For us: the Connes system has a whole group of lowest states with almost equal energies (10^-58 to 10^-19 in experiment 20). No laser can tell these apart. It would give a mixture of them. By your finding F20.3 all of them are dark at the zeta zeros, and their extra dark lines differ. So a mixture may still show the true zeros and wash out the false ones. This is my inference. It should be tested numerically before anyone relies on it.

---

## Works used, and how each was read

| Work | How read |
|---|---|
| Berry 2012, J. Phys. A 45, 302001 | Full text (PDF from the author's site) |
| Berry 2015, J. Phys. A 48, 385203 | Full text (PDF from the author's site) |
| van der Pol 1947, Bull. AMS 53, 976 | Not read. Download refused (HTTP 403). Second-hand through Berry |
| Cassettari, Mussardo, Trombettoni, arXiv:2202.03446 (PNAS Nexus 2022) | Full text of arXiv v1, sections I to VI. Journal version not read |
| He et al., arXiv:2102.06936 (npj Quantum Inf. 2021) | Abstract, main text in parts |
| He et al., arXiv:1903.07819 (PRA 2020) | Abstract, keyword check |
| Creffield, Sierra, arXiv:1411.0459 (PRA 2015) | Abstract, parts |
| Wei et al., arXiv:2511.11199 | Abstract, experimental section in parts |
| Wang, Zenodo 19135531 (2026) | Abstract, via fetch tool |
| Li et al., arXiv:1910.10751 | Abstract, parts |
| Yu, Piao, Park, arXiv:2408.01095 | Abstract, keyword check |
| Mack et al. 2010, PRA 82, 032119 | Second-hand (search summary) |
| Feiler, Schleich 2013, New J. Phys. 15, 063009 | Full-text page, via fetch tool |
| Gleisberg et al. arXiv:1902.04302; Gleisberg, Schleich arXiv:2202.08092 | Abstracts |
| Torosov, Della Valle, Longhi, arXiv:1306.0692 | Abstract |
| Sierra, arXiv:1404.4252 and 1601.01797 | Abstracts |
| Connes, Consani, Moscovici, arXiv:2511.22755 | Abstract (to confirm the reference) |
| Meier, An, Gadway, arXiv:1601.05785 | Abstract, parts, supplement on calibration |
| An, Meier, Gadway, arXiv:1705.09268; Agrawal et al. 2305.17987; Paladugu et al. 2305.17507 | Abstracts |
| Dutt et al., arXiv:1903.07842 and 2203.11296 | Abstracts |
| Senanian et al., arXiv:2208.05088 | Abstract, parts |
| Wang et al., arXiv:2011.14275; Yuan et al. 1807.11468 | Abstracts |
| Bell et al., arXiv:1709.01267 | Abstract, keyword check |
| Leefmans et al., arXiv:2104.05213 | Parts |
| Monroe et al., arXiv:1912.07845 (RMP 2021) | Abstract, keyword check |
| Korenblit et al. 1201.0776; Jurcevic et al. 1401.5387; Richerme et al. 1401.5088; Hauke, Tagliacozzo 1304.7725; Periwal et al. 2106.04070; de Léséleuc et al. 1810.13286; Zhang et al. 2206.12803 | Abstracts |
| Chen, Weth, arXiv:1710.03416; Laptev, Weth, arXiv:2009.03395 | Abstracts |
| Vodola et al. 1405.5440; Akhanjee 0901.3420; Gebhard et al. cond-mat/9309006; Goswami et al. 2603.04581; Balaban et al. cond-mat/9702110; Schulz cond-mat/9301007 | Abstracts |
| Bhaduri, Khare, Law chao-dyn/9406006; Betzios et al. 2004.09523; Twamley, Milburn quant-ph/0702107 | Abstracts |
| Roati et al. 0804.2609; Viebahn et al. 1807.00823; Yao et al. 1904.01463; Navon et al. 2106.09716; Gauthier et al. 1605.04928; Bowman et al. 1701.08620 | Abstracts |
| Zupancic et al., arXiv:1604.07653 | Abstract, parts |
| Tajik et al., arXiv:1908.01563 | Abstract, parts |
| Chang et al., arXiv:1608.04693 | Abstract, parts |
| Wang et al., arXiv:1906.10301 (fourth-order autocorrelator) | Abstract |
| Coronagraph contrast (JPL testbed reports); third-order cross-correlators | Second-hand (search summaries) |
| Boyd, Gordon 1961, BSTJ 40, 489 | Scanned full text on archive.org, via fetch tool |
| Slepian, Pollak 1961, BSTJ 40, 43 | Scanned full text on archive.org, via fetch tool |
| Fox, Li 1961, BSTJ 40, 453 | Not read. Second-hand through Boyd and Gordon |
| Miller, arXiv:1904.05427 | Section 7.1 |
| Tradonsky et al., arXiv:1805.10967 (Sci. Adv. 2019) | Full text of the arXiv version in parts. Journal version not read |
| Tradonsky et al., arXiv:2101.12551 | Abstract, parts |
| Nixon et al., arXiv:1307.3361 | Abstract, parts |
| Ngcobo et al., arXiv:1301.4760 | Abstract, one sentence |
| Cao et al. 1807.11613; Gershenzon et al. 2003.14312; Bagwell physics/0309045 | Abstracts |

## Search queries run

Web search (21 queries):

1. Cassettari Mussardo Trombettoni "Holographic realization of the prime number quantum potential"
2. Berry "Riemann zeros in radiation patterns" 2012 J. Phys. A; "Riemann zeros in radiation patterns: II. Fourier transforms of zeta" 2015
3. Creffield Sierra "Finding zeros of the Riemann zeta function by periodic driving of cold atoms"; He et al 2021 "Riemann zeros from Floquet engineering a trapped-ion qubit"
4. experimental realization Riemann zeros quantum simulation OR photonic OR NMR OR superconducting qubit 2023 2024 2025 2026
5. Mack Dahl Moya-Cessa Strunz Walser Schleich "Riemann zeta function from wave-packet dynamics" Phys. Rev. A 82 032119 abstract
6. Feiler Schleich "Entanglement and analytical continuation: an intimate relation told by the Riemann zeta function" New J. Phys. 2013
7. van der Pol 1947 "An electro-mechanical investigation of the Riemann zeta function in the critical strip" Bull. Amer. Math. Soc. photocell disc
8. Riemann zeta zeros optical experiment far-field diffraction spatial light modulator measured zeros "Riemann" "zeta" light
9. "Riemann zeros" OR "zeta function" Schleich Bose-Einstein condensate experiment "logarithmic" energy spectrum measured interference 2022 2023 2024
10. michaelberryphysics.wordpress.com "Riemann zeros in radiation patterns" pdf
11. experimental demonstration of Berry's proposal "Riemann zeros" "radiation pattern" OR "far field" OR diffraction measured spatial light modulator OR antenna OR acoustic experiment zeta function zeros observed
12. "Riemann zeta" zeros experiment photonic chip OR "optical" OR "microwave" OR "acoustic" measured zeros 2022..2026 "zeta function" physical realization experiment -Floquet
13. Sierra interferometer Riemann zeros proposal "Riemann zeros" interferometer OR "frequency comb" OR "Talbot" OR "synthetic dimension" OR "delay line"
14. Wolf "Will a physicist prove the Riemann Hypothesis?" Rep. Prog. Phys. 2020 experiments zeta zeros measured
15. Boyd Gordon 1961 "Confocal multimode resonator for millimeter through optical wavelength masers" prolate spheroidal functions Slepian Pollak eigenfunctions square mirrors
16. Tradonsky "Rapid laser solver for the phase retrieval problem" Science Advances 2019 digital degenerate cavity laser intracavity SLM Fourier aperture modes minimal loss
17. "prolate spheroidal" OR "Slepian" laser resonator modes "Riemann zeros" OR "Riemann zeta" OR "Riemann hypothesis" optical cavity eigenmodes
18. Nixon Redding Friesem Cao Davidson "Efficient method for controlling the spatial coherence of a laser" degenerate cavity 320,000 modes aperture single mode
19. transverse mode competition laser nearly degenerate loss modes lase simultaneously spatial hole burning single lowest-loss mode selection homogeneous gain "mode discrimination" Fox Li
20. coronagraph testbed laboratory demonstration raw contrast 4e-10 OR "10^-10" dark hole High Contrast Imaging Testbed record deepest contrast
21. scanning third-order cross-correlator dynamic range 10^13 laser pulse temporal contrast measurement record; optical spectrum analyzer dynamic range dB close-in

arXiv search (title and abstract fields), in short: "Riemann zeta function from wave-packet dynamics"; "Entanglement and analytical continuation"; "Riemann zeros" with experiment and photonic, optical, qubit, NMR; Riemann + zeros + "experimentally"; "logarithmic energy spectrum"; Riemann with Talbot, "frequency comb", interferometer, "quantum simulation"; "zeta function" with "spatial light modulator"; zeta with "we experimentally"; "Riemann zeros" with superconducting, photonic, "optical lattice", waveguide; prime with "Bose-Einstein condensate", "spatial light modulator", holographic; "Riemann zeros" + scattering + impurities; "zeta function" + "quantum simulator" + zeros; Gadway + momentum, atom-optics, synthetic; "synthetic" + "frequency dimension"; "Synthetic dimension in photonics"; "long-range coupling" + photonic, spectral; author Leefmans; "time-multiplexed" + "long-range"; trapped-ion review and "arbitrary lattice"; "Programmable interactions and emergent geometry"; "synthetic frequency lattices"; author Tradonsky; "degenerate cavity" + laser; "prolate spheroidal" + Riemann + resonator, laser, cavity; "prolate spheroidal" + zeta + zeros; "digital laser"; "logarithmic Laplacian"; long-range Kitaev; "Spread of correlations in long-range interacting quantum systems"; inverted harmonic oscillator and zeta; "Black holes, quantum chaos, and the Riemann hypothesis"; "quantum Mellin transform"; "Wigner crystal in one dimension"; "logarithmic potential" + "optical lattice" + momentum; "logarithmic dispersion" OR "logarithmic kinetic energy"; "1/r hopping"; holographic beam shaping; micromirror imaging; atom-chip potentials; quasicrystalline lattice; quasi-periodic Anderson localization; optical boxes; momentum-resolved depletion; conjugate-gradient holograms; shallow quasiperiodic; coronagraph "dark hole"; third-order cross-correlator; band-structure spectroscopy; topological windings; LeClair + Mussardo + Riemann; flux-dependent mobility edge; bosonic Creutz ladder; Peschel fibre loops and mesh lattices.

## Limits

- Two downloads were refused, and I did not work around them: the van der Pol paper at ams.org (HTTP 403) and a page on mode competition at rp-photonics.com (HTTP 403). The journal pages of Berry's two papers show only the abstract; I read the full PDFs on Berry's own site.
- The fetch tool gives quotes only in short pieces, and it reads the page for me. Quotes marked "via fetch tool" are less safe than the others. This holds for Boyd and Gordon, Slepian and Pollak, Feiler and Schleich, and the Zenodo preprint.
- Many works were read as abstract only. The table says which.
- For most platforms I found no number for the amplitude accuracy or the dynamic range. "Not found" means not found in what I read, not that it does not exist.
- Not searched or not found: acoustic and surface-wave experiments; Dyson's hierarchical model; Coulomb and 1/x^2 scattering phases; the Berry-Keating papers themselves; the journal versions of the papers that I read on arXiv; Peschel's fibre-loop papers (titles only); superconducting and Rydberg platforms in any depth.
- The search tool is limited to the United States and returns summaries. A missing hit is weak evidence. "No experiment on Berry's proposal" and "no link between laser modes and zeta" rest on a handful of searches.
- The 2025 and 2026 items (Wei et al., the Zenodo preprint, Goswami et al.) are preprints. I did not check whether they were published or corrected.
- Several statements are my own reading or arithmetic. They are marked. The most important ones: the rounding error on a fine frequency lattice; that the Dirichlet logarithmic Laplacian is our "cut hops" rule; that a mixture of low modes keeps the true dark lines; the count of 40 resolved points.
- Your notes say the spectrum at the first zero is "about 1e-5 of its peak". Berry's number for the Xi wave is 2.6e-6 for the first side lobe, as intensity. I did not check whether your number is intensity or amplitude.
- I designed nothing and simulated nothing, apart from one numerical check of the sum of cos(kr)/r.

## Most promising route, in my judgement

This part is judgement, not a finding.

1. The best match is the dual picture in optics: a degenerate laser cavity with a slit of length ln c in one plane and a loss mask exp(-eps V(t)), written on a spatial light modulator, in the conjugate (Fourier) plane; this architecture exists and has already been used to let a laser find a low-loss mode.
2. It gives three things at once that no lattice platform gives: true hard walls (a real slit), hop distances that are any real numbers (the mask is just a sum of cosines), and a built-in search for the low-energy states.
3. The second choice is a long fibre ring with a frequency lattice, which is the same mathematics in time and frequency, with 100,000 sites and a direct readout of the Fourier distribution, but with harder walls and no built-in state selection.
4. Ion chains, Rydberg arrays, superconducting qubits and momentum-state lattices look hopeless for this, because they have tens of sites, lattice distances only, and percent-level amplitudes.
5. The three real obstacles are the mask accuracy (percent level is normal, so by your F20.4 the zeros would be good to about 1e-2 and false lines would appear), the dynamic range (a camera would show perhaps the first one or two dark lines), and the rank-one pole term, which is not a mask.
6. The laser will not give the single ground state but a mixture of the low sector, and that may even help if the true dark lines are common to all low states and the false ones are not.
7. The cheapest next step is a simulation, not hardware: iterate "slit, then mask with 1 % error and 8-bit depth, then gain" from noise, and count how many true zeros are visible at a dynamic range of 1e-4.
8. Independently of any device, the logarithmic Laplacian papers (Chen and Weth; Laptev and Weth) are worth reading for dig 4, because they treat our background term on a bounded piece of space.
