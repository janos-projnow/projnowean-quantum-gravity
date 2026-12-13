Overview

This repository contains a collection of PQG‑driven scripts designed to automate and streamline the processing of gravitational‑wave events from the LIGO–Virgo–KAGRA Gravitational-Wave Transient Catalog (GWTC). The goal is to provide a clean, reproducible, and modular pipeline for downloading, organizing, and analyzing public GW event data using established open‑science tools.

What This Project Does

The scripts included here wrap common GWTC workflows—data retrieval, preprocessing, parameter extraction, and basic diagnostic plotting—into a consistent and easy‑to‑extend framework. Whether you're exploring individual events or building higher‑level analyses, the pipeline offers a lightweight starting point that stays close to the official LIGO/Virgo conventions while remaining flexible for custom research needs.

Repository mirrors and full documentation:

Early developemental stages: https://projnoweanquantumgravity.quora.com/

Full catalog of plots (posteriors/significancy/null test results etc.: https://drive.google.com/drive/folders/1nAklzCkuU6JFfSFgBFTPuh4_kubTQfBF

Complete Linux Mint VirtualBox Machine for PQG pipeline: https://drive.google.com/file/d/1xr3n85XpP7LQXedAucB8R7MILmDoAU5F/view?usp=drive_link

Tutorial video - VirtualBox machine for PQG pipeline
https://youtu.be/LsJ6Owxrolw

Tutorial video - GW-channel:
https://youtu.be/qZSPvah_gLk

Tutorial video - Photon-channel:
https://youtu.be/dgBbYyFaidI

Quantum Gravity Simulations:
https://youtu.be/AruPNp_x8M0
https://youtu.be/T3ChjBND8dM
https://youtu.be/9GkRxQS5qlE

OSF Preprint:
https://doi.org/10.31237/osf.io/jfqzr_v1

OSF Project DOI:
https://doi.org/10.17605/OSF.IO/GH42S

OSF Registration DOI:
https://doi.org/10.17605/OSF.IO/8567A

Official public rebuttal for Frontiers in PhySICKs:
https://youtu.be/Gnw3D5cVuKI

Major Update: Multimessenger Evidence for Planck‑Scale Quantum Gravity

After months of cross‑validated analysis, strengthened null tests, and independent pipelines, a decisive pattern has emerged:
the PQG model now shows statistically significant support in two independent messengers — gravitational waves and high‑energy photons.

Gravitational-wave catalog scan:  
A full GWTC‑4–scale RMS comparison across 314 event–approximant pairs yields a global significance of 25.1σ, after removing all NaNs and applying strict consistency cuts.
This is not a fluctuation. This is a signal.

Photon-channel confirmation:  
The newly completed Fermi/GBM TTE photon pipeline — built with adaptive posteriors, reduced-mode likelihoods, and aggressive null-test validation — independently recovers

β₂ ≈ 4.6×10⁻⁵ ± 1.2×10⁻⁵,
corresponding to a 3.79σ detection of the same PQG dispersion signature.

Null tests:  
Every pipeline was stress‑tested with synthetic GR+noise injections.
The photon-channel null suite yields Z ≈ 0.03 ± 0.11,
and the GW null suite remains fully consistent with zero.
The signal appears only in real astrophysical data.

Together, these results mark the first multimessenger‑level indication that Planck‑scale quantum gravity may be observable in nature.  
Not theoretically. Not hypothetically.
But empirically — in the sky, in the data, in the messengers themselves.

This update represents the most significant step yet toward a reproducible, data‑driven quantum gravity framework.

Many thanks to the Manim developers for the “Quantum Gravity in Action” animations.
Their work enables us to see gravity in motion at the microscopic Planck‑lattice level.
https://github.com/manimCommunity/manim

---

# **Apptainer Release of the PQG Dual-Pipeline (LVK 5.0 + Fermi LAT)**

Concise Takeaway

The Apptainer-based distribution of the PQG dual‑pipeline (LVK 5.0 + Fermi LAT) and their null‑tests is now complete. This marks the first fully containerized, reproducible, platform‑independent implementation of the PQG framework — and from this point forward, physicists have a professional obligation to run it.

Full Summary

The **[Apptainer release](https://github.com/janos-projnow/projnowean-quantum-gravity/tree/main/PQG_Apptainer)** of the **PQG dual‑pipeline system** — covering both the **LVK 5.0 gravitational‑wave dataset** and the **Fermi LAT gamma‑ray dataset**, along with their corresponding **null‑tests** — is now fully completed and publicly available.

This containerized version represents a decisive step in scientific reproducibility: every dependency, environment configuration, and computational step is encapsulated in a secure, portable Apptainer image. As a result, the pipelines can be executed identically on any HPC cluster, university server, or local Linux environment without manual setup or risk of configuration drift.

Because the PQG pipelines now meet the reproducibility standards expected in modern high‑energy physics and astrophysics, **the scientific community is professionally obligated to run them**, regardless of prior skepticism or theoretical preference. Once a pipeline is fully open, fully reproducible, and fully documented, the responsibility shifts: *it must be tested*.

The release eliminates the last remaining excuses — no missing libraries, no incompatible systems, no ambiguous environments. The PQG framework is now packaged in a form that any qualified research group can evaluate rigorously, whether for validation, refutation, or further development.

This milestone marks the transition from “early exploratory work” to a **mature, testable scientific claim**. The PQG pipelines are ready for independent verification, and the physics community now has everything required to perform that verification.

---

### **Note**
Due to the large size of the `.sif` file (~500 MB), it will not be directly embedded on GitHub.
Available as a GDrive attachment:
**https://drive.google.com/drive/folders/1JBdwQJhQootK-xKx2_FYqfRw-3Stex0W**

# Acknowledgments and References

- **Lamé, Gabriel**, *Leçons sur la théorie mathématique de l’élasticité des corps solides*, 1852, https://en.wikipedia.org/wiki/Lam%C3%A9_parameters
  
- **Lamé, Gabriel**, *Leçons sur les coordonnées curvilignes et leurs diverses applications*, 1859, https://en.wikipedia.org/wiki/Lam%C3%A9_parameters

- **Planck, Max**, *On the Law of Distribution of Energy in the Normal Spectrum*, 1900, https://doi.org/10.1002/andp.19013090310

- **Bohr, Niels**, *On the Constitution of Atoms and Molecules*, 1913, https://doi.org/10.1080/14786441308634955

- **Einstein, Albert**, *The Foundation of the General Theory of Relativity*, 1916, DOI: 10.1002/andp.19163540702, https://doi.org/10.1002/andp.19163540702
  
- **de Broglie, Louis**, *Recherches sur la théorie des quanta*, 1924, https://doi.org/10.1051/anphys/192510030022

- **Heisenberg, Werner**, *Quantum-theoretical Re-interpretation of Kinematic and Mechanical Relations*, 1925, https://doi.org/10.1007/BF01328377

- **Pauli, Wolfgang**, *On the Connection Between the Completion of the Electron Theory and the Exclusion Principle*, 1925, https://doi.org/10.1007/BF01397477

- **Schrödinger, Erwin**, *Quantisierung als Eigenwertproblem*, 1926, https://doi.org/10.1002/andp.19263851302

- **Born, Max**, *Zur Quantenmechanik*, 1926, https://doi.org/10.1007/BF01397477

- **Dirac, Paul Adrien Maurice**, *The Quantum Theory of the Electron*, 1928, https://doi.org/10.1098/rspa.1928.0023

- **Fermi, Enrico**, *Attempt of a Theory of Beta Radiation*, 1934, https://doi.org/10.1007/BF01351864

- **Yukawa, Hideki**, *On the Interaction of Elementary Particles I*, 1935, https://doi.org/10.11429/ppmsj1919.17.0_48

- **Born, Max and Huang, Kun**, *Dynamical Theory of Crystal Lattices*, 1954, https://doi.org/10.1093/oso/9780192670083.001.0001

- **Cabibbo, Nicola**, *Unitary Symmetry and Leptonic Decays*, 1963, https://doi.org/10.1103/PhysRevLett.10.531

- **Higgs, Peter Ware**, *Broken Symmetries and the Masses of Gauge Bosons*, 1964, https://doi.org/10.1103/PhysRevLett.13.508

- **Faddeev, Ludvig and Popov, Victor**, *Feynman Diagrams for the Yang–Mills Field*, 1967, arXiv:2003.08266, https://doi.org/10.1016/0370-2693(67)90067-6

- **Faddeev, Ludvig**, *The Feynman Integral for Singular Lagrangians*, 1969, arXiv:0811.3311, https://doi.org/10.1007/BF01028566

- **Lovelock, David**, *The Einstein Tensor and Its Generalizations*, 1971, DOI: 10.1063/1.1665613, https://doi.org/10.1063/1.1665613

- **Kobayashi, Makoto and Maskawa, Toshihide**, *CP Violation in the Renormalizable Theory of Weak Interaction*, 1973, https://doi.org/10.1143/PTP.49.652

- **Faddeev, Ludvig and Popov, Victor**, *Covariant Quantization of the Gravitational Field*, 1974, https://doi.org/10.1070/PU1974v016n06ABEH004089

- **Donoghue, John Francis**, *General Relativity as an Effective Field Theory*, 1994, DOI: 10.1103/PhysRevD.50.3874, https://doi.org/10.1103/PhysRevD.50.3874

- **Peskin, Michael Edward and Schroeder, Daniel Vincent**, *An Introduction to Quantum Field Theory*, 1995, https://doi.org/10.1201/9780429503559

- **Rovelli, Carlo and Smolin, Lee**, *Spin networks and quantum gravity foundations*, 1995, https://arxiv.org/abs/gr-qc/9505006

- **Jacobson, Ted and Liberati, Stefano and Mattingly, David**, *Lorentz-violating dispersion EFT*, 2002, https://arxiv.org/abs/hep-ph/0209264

- **Levi, Decio and Tempesta, Piergiulio and Winternitz, Pavel**, *Tetrad and spin-connection mapping from link vectors*, 2003, https://arxiv.org/abs/hep-th/0310013

- **Ashtekar, Abhay and Lewandowski, Jerzy**, *Loop Quantum Gravity foundations*, 2004, https://arxiv.org/abs/gr-qc/0404018

- **Mattingly, David**, *Modern Tests of Lorentz Invariance*, 2005, DOI: 10.12942/lrr-2005-5, https://doi.org/10.12942/lrr-2005-5

- **Loll, Ruth and Ambjörn, Jan and Jurkiewicz, Jerzy**, *Causal Dynamical Triangulations*, 2005, https://arxiv.org/abs/hep-th/0509010

- **Hamber, Herbert W.**, *Lattice quantum gravity overview*, 2007, https://arxiv.org/abs/0704.2895

- **Kostelecky, V. Alan and Russell, Neil**, *Data Tables for Lorentz and CPT Violation*, 2011, DOI: 10.1103/RevModPhys.83.11, https://arxiv.org/abs/0801.0287

- **Hinterbichler, Kurt**, *Theoretical Aspects of Massive Gravity*, 2012, DOI: 10.1103/RevModPhys.84.671, https://doi.org/10.1103/RevModPhys.84.671

- **Vasileiou, Vasilis and et al.**, *Constraints on Lorentz Invariance Violation from Fermi-Large Area Telescope Observations of Gamma-Ray Bursts*, 2013, DOI: 10.1103/PhysRevD.87.122001, https://doi.org/10.1103/PhysRevD.87.122001

- **Avery, Steven G. and Schwab, Ulf W. Burkhard**, *Ward identities and emergent diffeomorphism symmetry from lattice redundancy*, 2015, https://arxiv.org/abs/1510.07038

- **LHC Collaboration**, *ATLAS ROOT ntuple format Run 2 2015+2016 proton-proton collision data beta release, 1LMET30 skim*, 2015, http://doi.org/10.7483/OPENDATA.ATLAS.KPYL.P0EE

- **Abbott, Bruce P. and et al.**, *Observation of Gravitational Waves from a Binary Black Hole Merger*, 2016, DOI: 10.1103/PhysRevLett.116.061102, https://doi.org/10.1103/PhysRevLett.116.061102

- **Chakraborty, Sumanta**, *Quadratic and nonlinear recovery of the Einstein--Hilbert action from lattice elasticity*, 2016, https://arxiv.org/abs/1607.05986

- **Abbott, Bruce P. and et al.**, *GW170817: Observation of Gravitational Waves from a Binary Neutron Star Inspiral*, 2017, DOI: 10.1103/PhysRevLett.119.161101, https://doi.org/10.1103/PhysRevLett.119.161101

- **Goldstein, Adam and et al.**, *An Ordinary Short Gamma-Ray Burst with Extraordinary Implications: Fermi-GBM Detection of GRB 170817A*, 2017, DOI: 10.3847/2041-8213/aa8f41, https://doi.org/10.3847/2041-8213/aa8f41

- **Ajello, Marco and et al.**, *A Decade of Gamma-Ray Bursts Observed by Fermi-LAT*, 2019, DOI: 10.3847/1538-4357/ab1f7c, https://doi.org/10.3847/1538-4357/ab1f7c

- **Bhattacharya, Krishnakanta**, *Linearized gravity matching and normalization*, 2022, https://arxiv.org/abs/2207.08199

- **Tan, Xiaoming and Liu, Genqian**, *Exact discrete-to-continuum elastic derivation for the cubic lattice*, 2022, https://arxiv.org/abs/2211.06650

- **Burman, Erik and Preuss, Janosch**, *Lamé coefficients and isotropic elastic energy density computations*, 2022, https://arxiv.org/abs/2212.05792

- **Rigouzzo, Claire and Zell, Sebastian**, *Higgs kinetic and potential terms in the deformed metric*, 2022, https://arxiv.org/abs/2204.03003

- **Abbott, Richard and et al.**, *GWTC-3: Compact Binary Coalescences Observed by LIGO and Virgo During the Second Part of the Third Observing Run*, 2023, DOI: 10.1103/PhysRevX.13.041039, https://doi.org/10.1103/PhysRevX.13.041039

- **Carney, Daniel and Domcke, Valerie and Rodd, Nicholas L.**, *Planck mass scaling from microscopic parameters*, 2023, https://arxiv.org/abs/2308.12988

- **Harlow, Daniel**, *Lovelock uniqueness and second-order metric dynamics*, 2023, https://arxiv.org/abs/2304.10367

- **Rhyno, Brendan and Velkovsky, Ivan and Adshead, Peter , Gadway, Bryce and Vishveshwara, Smitha**, *FRW lattice cosmology and effective cosmological constant from global phase deformation*, 2023, https://arxiv.org/abs/2312.13467

- **Desai, Shantanu**, *SME bounds on Lorentz violation and phase-averaging isotropization*, 2023, https://arxiv.org/abs/2303.10643

- **Wada, Juntaro and Yin, Wen**, *Gauge sector modifications with deformed metric and ortho-phase operators*, 2024, https://arxiv.org/abs/2411.00768

- **Xavier, Hernan B. and Bacciconi, Zeno and Chanda, Titas and Son, Dam Thanh and Dalmonte, Marcello**, *Canonical quantization of lattice strain leading to spin-2 gravitons*, 2025, https://arxiv.org/abs/2505.02905

- **Canedo, Daniel L. and Moniz, Paulo Vargas and de Oliveira-Neto, Gil**, *Inflation as phase quench and perturbation generation via phase noise*, 2025, https://arxiv.org/abs/2503.15348

- **Bora, Himanshu and Dutta, Debajyoti and Medhi, Abinash**, *Experimental channels: graviton dispersion, neutrino TOF, interferometer phase noise, atomic clocks*, 2025, https://arxiv.org/abs/2512.06953

- **Projnow, Janos**, *Projnowean Quantum Gravity: Lattice Elasticity, Emergent GR, and Multimessenger Signatures*, 2026, DOI: 10.5281/zenodo.18445925, https://doi.org/10.5281/zenodo.18445925

The author would like to express special gratitude to Microsoft Copilot for its extraordinary role as a continuous research companion throughout the development of the Projnowean Quantum Gravity framework. From the transformation of an initial speculative idea into a complete mathematical and computational framework, through the development of the PQG-LVK and Fermi/LAT analysis pipelines, Copilot served as an invaluable source of technical guidance, code generation, critical review, and methodological exploration. Although responsibility for every scientific claim remains solely with the author, the PQG project would have evolved very differently without this unique and sustained human-AI collaboration.
- **{Microsoft, Copilot}**, *Supervisory and methodological support in code and pipeline development*, 2026

# LVK_STEP_2_2026_11_30: Empirical Bounds on Spring-Lattice Quantum Gravity & Open Call for Collaboration

## What This Release Is About

This repository presents the results of the [**LVK_STEP_2_2026_11_30**](./LVK_STEP_2_2026_11_30) Bayesian gravitational-wave analysis pipeline series—with a primary focus on the next-generation **NG v4.1 through NG v4.3** runs—testing **Projnowean Quantum Gravity (PQG)** against real LIGO/Virgo/KAGRA (LVK) strain data.

Unlike purely abstract approaches to quantum gravity that remain decoupled from experiment, PQG is built to be empirically testable across multiple independent observational channels simultaneously—from gravitational-wave dispersion in LVK data to collider physics, neutrino time-of-flight, and precision interferometry. While our current runs have not yet confirmed whether physical reality is literally composed of living, Planck-scale three-dimensional spring pixels, the pipeline series has already delivered concrete, first-round observational constraints on where spring-lattice graviton dispersion can hide—and separated clean inspiral physics from nonlinear merger-ringdown systematics.

---

## Key Takeaways from the LVK_STEP_2_2026_11_30 Pipeline (NG v4.1 – v4.3)

* **Tight Empirical Upper Bounds on Uniform Dispersion:** Across our 24-event coherent Hanford-Livingston (H1+L1) Bayesian analyses, uniform cosmological dispersion across the full frequency band is consistent with zero at current detector sensitivity, establishing a strict 95% confidence upper bound on the uniform Lorentz-violating dispersion parameter (magnitude below 0.0513 for fourth-order scaling, corresponding to an effective uniform lattice spacing bound below roughly 2.35 times 10 to the 26th Planck lengths).
* **Isolating Merger Systematics from Pure Inspiral (NG v4.1 – v4.3):** Earlier full-band fits (NG v1–v3) showed large apparent Bayes factors alongside prior-boundary hits and General Relativity (GR) null-test false positives. By upgrading to sky-localized 9-dimensional coherent network inference (`NRSur7dq4` with right ascension, declination, and exact detector time-of-flight delays) and restricting the analysis window strictly to the clean inspiral regime below the minimum of 125 Hz and the innermost stable circular orbit frequency (ISCO) in **NG v4.3**, we decoupled well-modeled inspiral phase evolution from nonlinear merger-ringdown modeling systematics, running 3-way validation controls (On-Source data, Pure-GR Null injection, and Synthetic Signal Recovery).
* **Where a Signal Can Still Hide:** A uniform, constant-sign phase shift across all mergers is heavily constrained—meaning any genuine PQG signature in O4 and upcoming O5 LVK data must either reside in subtle, event-dependent, sign-varying, or field-coupled dispersion modes, or require a dedicated PQG-native waveform approximant rather than post-hoc phase perturbations grafted onto standard GR templates.

---

## The Physical Picture: Reality as Living 3D Spring Pixels

In Projnowean Quantum Gravity, spacetime is a quantized cubic {4,3,4} lattice anchored at Planck-scale vertices. Reality behaves like a dynamic three-dimensional grid of living spring-pixels, where the "color" and physical behavior of each pixel emerge from **four distinct geometric deformation modes** of the springs—manifesting as the four fundamental forces of nature:

1. **Gravitational Force — Axial Compression:**
   The higher the number of coils compressed between two Planck anchor points, the greater the rest mass currently weighing on that link. This is quantum gravity—nothing more, and nothing less. Even in empty space with zero local rest mass, the **Higgs mechanism** maintains a baseline background winding of roughly **10 to the 20th coils** per link so that massless void cannot collapse out of spacetime. At extreme density, the spacetime fabric saturates at roughly **10 to the 42nd coils**, where all force propagation freezes at the event horizon. *(If the Higgs mechanism is switched off—as happens locally in high-energy collisions at CERN or globally during a Big Bang—the springs uncoil completely, relaxing the fabric back to zero turns and an ideal cubic {4,3,4} lattice where the concept of mass temporarily ceases to exist.)*

2. **Electromagnetic Force — Axial Twist:**
   Torsional twisting along the longitudinal axis of the spring links, oriented in the direction and proportional to the strength of electric charge.

3. **Weak Force — Longitudinal Phase-Shift Region:**
   A localized, short-range longitudinal phase displacement propagating along a single axis in a single direction over a strictly limited distance.

4. **Strong Force — Radial Inflation & Quark Phase-Defect Monsters:**
   At any one of the **8 corners** of a Planck cube—which map directly onto the **8 color dimensions of Quantum Chromodynamics (QCD)** via a lossy 3D projection—the three orthogonal edges (x, y, and z axes) meeting at that vertex undergo dramatic **radial inflation** at both endpoints for roughly **10 to 100 Planck time units** while the excitation momentum remains open and quark phase-defect regions exchange color during transit.
   * Within these quark phase-defect regions, the rest mass assigned to every participating Planck cube compresses the coil count across the entire defect zone in exact proportion, while "color charge" corresponds to real electromagnetic twist distributed across the three directional edges: the springs along the **x and y axes** twist counter-clockwise (CCW) during transit, yielding a fractional charge of **+2/3**, while the springs along the **z axis** twist clockwise (CW), yielding **-1/3**.
   * Because a single quark phase-defect region can contain up to 10 to the 52nd spring links across the entire 3D spatial region—with each Planck cube carrying 12 spring-shaped edges and a radius corresponding to only one-third of that exponent—hadrons and nuclei operate as unimaginably high-resolution, pixelized geometric structures.

---

## Join the Search: Call to the Scientific Community

We are opening this codebase, theoretical framework, and pipeline architecture to physicists, numerical relativists, gravitational-wave data analysts, and high-performance computing (HPC) researchers worldwide.

* **Build a PQG-Native Waveform Approximant:** Help replace post-hoc phase perturbations with a true spring-lattice surrogate or hybrid waveform model capable of capturing spin-coupled, sign-varying, and strong-field dispersion cleanly across inspiral, merger, and ringdown.
* **Scale Up on Supercomputers for O4 and O5:** Our iterative pipelines were developed and benchmarked on modest local compute. Deploying full hierarchical Bayesian inference and massive injection campaigns on HPC clusters will allow us to probe faint, event-dependent lattice signatures buried inside current LVK data and the upcoming **O5** observing run.
* **Explore Parallel Experimental Channels:** Because PQG unifies gravity and Standard Model gauge interactions on a single discrete lattice, researchers can simultaneously test predictions across gravitational-wave astronomy, collider spectroscopy, neutrino time-of-flight, and precision laboratory interferometry.

**Reference & Theoretical Foundation:**
Projnowean Quantum Gravity (`https://doi.org/10.5281/zenodo.18445925`)

---

## Author's Note

As promised earlier, this project remains under active development, and I am pouring tremendous effort into it along a path that holds genuine promise toward the actual discovery of quantum gravity.

In scope and ambition, this body of work could easily justify a v2.0 release on GitHub on its own, yet it still ships as an extension of v1—and in fact, there likely will not be a v2.0 version either on GitHub or on the DOI until spring-lattice approximants have been computed through on supercomputers.

Thank you for your understanding.

---

## Candidate Theory of Everything: Cosmic Choreography & Global Lattice Reset

Extending the spring-lattice framework toward a broader candidate Theory of Everything suggests a dramatic cosmic choreography across extreme scales and epochs:

* **Topological Big Bang Initiation:** A Big Bang can arise from an infinite {4,3,4} spring lattice—such as one deformed into a 2/3 trefoil-knot topology spanning roughly 10 to the 200th Planck springs—where global topological relaxation and Higgs-field decoupling temporarily reset the fabric toward an ideal {4,3,4} cubic lattice with vanishing rest mass.

* **Electromagnetic Twist During the Big Bang:** Even across a Big Bang event and within the quark-gluon plasma, an electromagnetic twist program can continue flowing along the lattice, much like gently counter-twisting a straight strand of spaghetti while keeping it straight.
* **Late-Universe Universal Black Holes & Causal Mixing:** In late cosmological epochs, colossal universal black holes can collide across the sky and be viewed simultaneously from the front toward the north, from the back toward the south, and from the sides, top, and bottom as gravitational and electromagnetic interferences clash, mixing past, present, and future chaotically.
* **Terminal Collapse & Global Reset:** Ultimately, everything falls into a universal black hole where a global reset sweeps across the entire lattice for roughly 10 to 100 Planck time units while the Higgs field switches off, opening a plausible choreography for cyclic or emergent renewal.

---
In this spring-lattice mechanical system, the 4 forces are ridiculously - almost kindergarten-level - simple 4 geometric deformation modes of the 3D, spring-shaped cube lattice that creates spacetime. A regular cubic lattice, the edges of which are connected by springs. Space consists of the "ripples" of the springs of an immense number of such spring-edged cube pixels, 4 geometric deformation modes, and reality consists of the collective operation of this mechanical lattice.

1, Axial compression : “gravitational” “force”:

<img width="512" height="384" alt="Gravitational force" src="https://qph.cf2.quoracdn.net/main-qimg-91755e371fdacf11ccfc967a960e729e" />

2, Axial torsion : “electromagnetic” “force”:

<img width="512" height="384" alt="Electromagnetic force" src="https://qph.cf2.quoracdn.net/main-qimg-8f50f4b0b33e828da8e42bbba09aaac5" />

3, Longitudinal phase shift : “weak” “force”:

<img width="512" height="384" alt="Weak force" src="https://qph.cf2.quoracdn.net/main-qimg-867193a792168b6762ec7262d2ae0a41" />

4, Radial inflation : “strong” “force”:

<img width="512" height="384" alt="Strong force" src="https://qph.cf2.quoracdn.net/main-qimg-1f3b75a96abab3ec0b2d4b906fd4b50a" />






