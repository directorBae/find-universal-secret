# Emergent Dimension and Geometry from Algebraic / Quantum Relations: A Research-Program Map (as of 2026-11-28)

Legend for verification status (applies to every bullet):
- **[V]** = verified in this research session by opening the arXiv abstract page.
- **[S]** = seen in a search-engine result this session (title/ID/snippet confirmed; full paper not opened).
- **[R]** = recalled from training knowledge (cutoff mid-2026); arXiv ID/URL believed correct but NOT re-checked this session. Treat [R] items as "verify before citing in a publication".

Framing used throughout: for each program, distinguish (a) what is put in by hand (the "algebraic/quantum input"), (b) what is actually derived (dimension, signature, metric, dynamics), (c) the method by which dimension is read off (eigenvalue spread, Hausdorff/spectral/Myrheim–Meyer dimension, MDS embedding, Weyl law, etc.).

---

## Q1. IKKT / type IIB matrix model: does (3+1)D expanding spacetime emerge from 10D matrices?

### Takeaway
The IKKT model's input is ten N×N Hermitian matrices with an SO(9,1)- (or SO(10)-) symmetric Yang–Mills-type action plus fermions; spacetime is read off from the eigenvalue distribution of the matrices, so dimension is a dynamical output. The 2012 claim that 3 of 9 spatial directions expand spontaneously was later found to give a singular "Pauli-matrix" structure. As of 2024–2026 the program has been rebuilt: Lorentz symmetry is gauge-fixed nonperturbatively, the sign problem is handled with complex Langevin, and a supersymmetric-style deformation is added. With these, an April 2026 paper (N up to 128) reports a phase in which (3+1)D expanding spacetime emerges. The deformation is an extra input, so this is evidence, not yet a derivation from the undeformed model.

### Cited Findings
- Original definition of the model: Ishibashi, Kawai, Kitazawa, Tsuchiya, "A large-N reduced model as superstring" (1996/97). [R] — [arXiv:hep-th/9612115](https://arxiv.org/abs/hep-th/9612115)
- Kim, Nishimura, Tsuchiya, "Expanding (3+1)-dimensional universe from a Lorentzian matrix model for superstring theory in (9+1) dimensions", PRL 108, 011601 (2012). Monte Carlo of the Lorentzian model with IR cutoffs: after a critical time, SO(9) breaks to SO(3), and 3 spatial directions expand. [R] — [arXiv:1108.1540](https://arxiv.org/abs/1108.1540)
- Later work found the expanding 3D space in the original simulations is essentially spanned by Pauli-matrix-like configurations (a 2×2 block structure), i.e. singular rather than a smooth spacetime. This motivated the switch to complex Langevin. [R] — Aoki, Hirasawa, Ito, Nishimura, Tsuchiya, PTEP 2019 093B03, [arXiv:1904.05914](https://arxiv.org/abs/1904.05914); Nishimura & Tsuchiya, "Complex Langevin analysis of the space-time structure in the Lorentzian type IIB matrix model", JHEP 06 (2019) 077, [arXiv:1904.05919](https://arxiv.org/abs/1904.05919)
- Euclidean IKKT: SO(10) is spontaneously broken to SO(3), not SO(4). This is shown by the Gaussian expansion method (Nishimura–Okubo–Sugino 2011) and by complex Langevin (Anagnostopoulos et al. 2020). So the Euclidean version does not give 4D. [R] — [arXiv:1108.1293](https://arxiv.org/abs/1108.1293), [arXiv:2002.07410](https://arxiv.org/abs/2002.07410)
- "Signature change of the emergent space-time in the IKKT matrix model" (Hatakeyama et al., 2022) shows the emergent signature can change, Euclidean to Lorentzian, depending on parameters. [S] — [arXiv:2205.04726](https://arxiv.org/abs/2205.04726)
- Asano, Nishimura, Piensuk, Yamamori (submitted 22 Apr 2024, v3 16 Jan 2025; accepted in PRL), "Defining the type IIB matrix model without breaking Lorentz symmetry":
  - Lorentz symmetry makes the partition function diverge. The usual IR cutoff breaks that symmetry.
  - The apparent classicality of Lorentz-invariant observables is an artifact of the cutoff.
  - The authors propose a nonperturbative Faddeev–Popov gauge fixing of Lorentz symmetry, which lets time evolution be read directly from the matrices. [V] — [arXiv:2404.14045](https://arxiv.org/abs/2404.14045)
- Chou, Nishimura, Tripathi (submitted 29 Jan 2025, v3 7 Apr 2025; accepted in PRL), "Inequivalence between the Euclidean and Lorentzian versions of the type IIB matrix model from Lefschetz thimble calculations":
  - Toy setting: N=2, bosonic, with a γ tr(A_μA^μ) term added.
  - Observables differ strikingly between the two versions, attributed to different saddles, so the two versions are inequivalent.
  - Note: a search engine mis-described this paper as a complex-Langevin emergent-spacetime study. [V] — [arXiv:2501.17798](https://arxiv.org/abs/2501.17798)
- **State of the art (Apr 2026):** Anagnostopoulos, Azuma, Hirasawa, Nishimura, Papadoudis, Tsuchiya, "The emergence of (3+1)-dimensional expanding spacetime from complex Langevin simulations of the Lorentzian type IIB matrix model with deformations" (KEK-TH-2826, submitted 21 Apr 2026).
  - Method: complex Langevin, matrix sizes up to N=128.
  - The model is deformed, following the supersymmetric "polarized" deformation of the Euclidean model, to avoid the singular-drift problem.
  - Result: the deformed model "exhibits a phase in which (3+1)-dimensional expanding spacetime emerges". [V] — [arXiv:2604.19836](https://arxiv.org/abs/2604.19836)
  - It appears to be published as PTEP 2026, 093B06. [S] — [PTEP](https://academic.oup.com/ptep/article/2026/9/093B06/8761727)
- Nishimura talk slides "Simulating the Euclidean and Lorentzian IKKT matrix model with deformations" (Kyoto/YITP, Dec 2025). [S] — [slides PDF](https://indico.yukawa.kyoto-u.ac.jp/event/54/contributions/1316/attachments/835/1118/Nishimura-Kyoto251202v9FIN.pdf)
- Other 2026 IKKT preprints seen in search results, not opened [S]:
  - "Impact of supersymmetry on the dynamical…" (Yamamori et al., complex Langevin, gauge-fixed Lorentz symmetry) — [arXiv:2604.25564](https://arxiv.org/abs/2604.25564)
  - "Quantum spacetime and quantum fluctuations in the IKKT model at weak coupling" — [arXiv:2605.13294](https://arxiv.org/abs/2605.13294)
  - "Lie Algebra Saddles in the IKKT Matrix Model and Criteria for the Emergence of Time" — [arXiv:2609.40183](https://arxiv.org/abs/2609.40183)
  - "Pfaffian sensitivity to temporal deformations of an N=5 background in the Lorentzian IIB matrix model" — [arXiv:2611.09241](https://arxiv.org/abs/2611.09241)
- Polarized IKKT (Hartnoll & Liu, 2024) gives a mass-deformed model with fuzzy-sphere saddles. Komatsu, Martina, Penedones, Vuignier, Zhao, "Einstein gravity from a matrix integral" (2024) is a related line. [R] — [arXiv:2409.18706](https://arxiv.org/abs/2409.18706), [arXiv:2411.18678](https://arxiv.org/abs/2411.18678)
- Steinacker's "covariant quantum spacetime" line treats 3+1D quantum spacetime as a brane solution of IKKT built from fuzzy H⁴_n plus fuzzy extra dimensions.
  - The one-loop effective action yields a 3+1D Einstein–Hilbert term, with Newton's constant set by the Kaluza–Klein scale. [S] — [JHEP05(2023)129 / arXiv:2303.08012](https://arxiv.org/abs/2303.08012); precursor [arXiv:2110.03936](https://arxiv.org/abs/2110.03936)
  - Kumar & Steinacker derive the equations of motion for the brane geometry. [S] — [arXiv:2312.01317](https://arxiv.org/abs/2312.01317)
  - "hs-extended gravity from the IKKT matrix model", JHEP02(2025)031. [S] — [link](https://link.springer.com/10.1007/JHEP02(2025)031)
  - Jan 2026: "Modified gravity at large scales on quantum spacetime in the IKKT model" reports a non-local modification of GR. [S] — [arXiv:2601.08031](https://arxiv.org/abs/2601.08031)
  - Caveat: this line assumes the 3+1D background as a solution and fuzzy extra dimensions. Gravity is derived, dimension is not.

### Inferences
- Derived vs assumed:
  - Assumed: 10 matrices, the action (fixed by type IIB SUSY), and Lorentzian signature of the index contraction. Since 2026, also a deformation.
  - Derived (numerically): the number of expanding directions (3), their time dependence, and possibly a smooth versus singular structure.
  - Not yet derived: a smooth classical 4D metric with local physics; the continuum/large-N limit of the deformed model; removal of the deformation.
- AI/computational plug-ins:
  1. Learned or optimized complex-Langevin drift kernels, and ML detection of singular drift.
  2. Searching the space of deformations, or Lie-algebra saddles (cf. 2609.40183), for those that produce 3+1 expansion. This is a natural search space.
  3. Automated classification of matrix configurations by the effective dimension of their eigenvalue clouds.
  4. Lefschetz-thimble path optimization with neural networks (generic technique).

### Gaps
- Whether the 2026 result survives removing the deformation and taking N→∞ is not established in any source found.
- I did not open 2605.13294, 2609.40183 or 2611.09241, so their claims are unverified.
- Journal details of 2404.14045 and 2501.17798 (PRL volume and pages) were not shown on arXiv.

---

## Q2. BFSS matrix model, fuzzy spheres, and matrix geometry

### Takeaway
In BFSS (D0-brane quantum mechanics with 9 matrices), and in matrix geometry generally, a "space" is a set of matrices whose approximate commutativity defines points. Fuzzy spheres and membranes arise as solutions of algebraic relations ([X_i,X_j] = iε_ijk X_k). The dual 10D/11D black-hole geometry has been tested numerically (lattice Monte Carlo) and with the matrix bootstrap (positivity). Dimension here is inherited from the 9 transverse matrices and the string/M-theory duality; it is not derived from nothing.

### Cited Findings
- Banks, Fischler, Shenker, Susskind, "M theory as a matrix model: a conjecture" (1996). [R] — [arXiv:hep-th/9610043](https://arxiv.org/abs/hep-th/9610043)
- Myers dielectric effect: D0-branes in background flux polarize into fuzzy spheres, a geometry produced by commutator relations. [R] — [arXiv:hep-th/9910053](https://arxiv.org/abs/hep-th/9910053)
- Berenstein, "Sketches of emergent geometry in the gauge/gravity duality" (2014), reviews how geometry is read from matrix eigenvalue distributions and commuting sectors. [S] — [arXiv:1404.7052](https://arxiv.org/abs/1404.7052)
- Precision lattice Monte Carlo of BFSS matches the dual black-hole thermodynamics at large N (Berkowitz, Rinaldi, Hanada, et al.). [R] — [arXiv:1606.04951](https://arxiv.org/abs/1606.04951)
- Rinaldi et al., "Matrix-model simulations using quantum computing, deep learning, and lattice Monte Carlo", PRX Quantum 3, 010324 (2022). Neural-network variational quantum states for matrix QM. This is a direct AI-for-emergent-geometry precedent. [R] — [arXiv:2108.02942](https://arxiv.org/abs/2108.02942)
- Matrix bootstrap:
  - Lin, "Bootstrap bounds on D0-brane quantum mechanics" (2023): bounds on BFSS correlators within a factor of about 2 of Monte Carlo. [S] — [arXiv:2302.04416](https://arxiv.org/abs/2302.04416)
  - "TASI lectures on Matrix Theory from a modern viewpoint" (Aug 2025), including bootstrap numerics. [S] — [arXiv:2508.20970](https://arxiv.org/abs/2508.20970)
  - A Lin–Zheng 2024 paper is cited in Lin's 2025 CERN talk. [S, content unverified] — [arXiv:2410.14647](https://arxiv.org/abs/2410.14647); [CERN colloquium slides](https://indico.cern.ch/event/1505361/attachments/3009291/5305340/CERN-colloqium.pdf)
- Laurenzano & Wheater (PRD 2025), "Fuzzy black holes from mass generation in matrix compactification": a fuzzy-sphere geometry, with fermionic excitations accounting for black-hole entropy. [S] — [PRD](https://journals.aps.org/prd/abstract/10.1103/33gw-mxpz)
- DIAS workshop "Matrix Membranes and Emergent Spacetime" (June 2025) shows the topic is active. [S] — [DIAS](https://www.dias.ie/2025/06/03/matrix-membranes-and-emergent-spacetime-abstracts/)

### Inferences
- Matrix geometry gives a clean algebraic route: for any set of Hermitian matrices X_1..X_D, build the "matrix Laplacian" Σ[X_i,[X_i,·]] or a coherent-state/quasi-coherent-state map. The effective dimension of the resulting point cloud can then be estimated, e.g. Steinacker–Schneiderbauer's quasi-coherent states and "matrix Dirac operator" method (recalled; no URL verified this session).
- AI plug-ins:
  - Bootstrap (SDP) relaxations are directly automatable.
  - Neural quantum states for matrix QM (2108.02942) can be applied to search for ground states with fuzzy-geometry structure.

### Gaps
- No 2025–2026 result was found that derives the number of large dimensions in BFSS dynamically, as opposed to via duality.
- The Lin–Zheng 2410.14647 content and any 2025 BFSS bootstrap follow-up were not verified.

---

## Q3. Noncommutative geometry: spectral triples, reconstruction, spectral action, and the Standard Model

### Takeaway
Connes' reconstruction theorem (2008) is the precise mathematical sense in which "geometry is recovered from algebra". A commutative spectral triple (A, H, D) satisfying strengthened versions of five axioms is necessarily C^∞(M) for a unique smooth, oriented, compact Riemannian spin^c manifold M, with D of Dirac type. Dimension is read off as the growth rate of the eigenvalues of D (Weyl law / dimension spectrum), and the metric from Connes' distance formula. The almost-commutative M×F extension, together with the spectral action, reproduces the Standard Model coupled to gravity. There the internal finite space F has KO-dimension 6 (mod 8), which is assumed by choice of F, not derived. The Chamseddine–Connes–Mukhanov "quanta of geometry" result comes closest to deriving 4D from an algebraic relation.

### Cited Findings
- Connes, "On the spectral characterization of manifolds" (submitted 12 Oct 2008).
  - The first five axioms for spectral triples, in slightly stronger form, plus commutativity of the algebra, characterize spectral triples of smooth compact manifolds.
  - The algebra is then C^∞(M) for a unique smooth oriented compact M. D is of Dirac type and the metric is Riemannian. [V] — [arXiv:0810.2088](https://arxiv.org/abs/0810.2088)
  - Published as J. Noncommut. Geom. 7 (2013) 1–82. [R]
- Rennie & Várilly, "Reconstruction of manifolds in noncommutative geometry", an earlier and partial version of the reconstruction. [R] — [arXiv:math/0610418](https://arxiv.org/abs/math/0610418)
- Connes, "Gravity coupled with matter and the foundation of noncommutative geometry" (1996): the axioms, including dimension as the order of growth of D's eigenvalues and the distance formula. [R] — [arXiv:hep-th/9603053](https://arxiv.org/abs/hep-th/9603053)
- Chamseddine & Connes, "The spectral action principle" (1996): S = Tr f(D/Λ) + ⟨ψ,Dψ⟩. Its heat-kernel expansion gives Einstein–Hilbert plus Yang–Mills plus Higgs. [R] — [arXiv:hep-th/9606001](https://arxiv.org/abs/hep-th/9606001)
- Chamseddine, Connes, Marcolli, "Gravity and the standard model with neutrino mixing" (2006): the full SM with neutrino mixing from the almost-commutative geometry M×F, with F built on the algebra C ⊕ H ⊕ M_3(C). [R] — [arXiv:hep-th/0610241](https://arxiv.org/abs/hep-th/0610241)
- KO-dimension of F is 6, so total KO-dimension is 4+6 = 10 ≡ 2 mod 8 (Connes; Barrett independently with Lorentzian signature). This is a striking echo of the 10 dimensions of string theory, but F is chosen, not derived. [R] — Connes [arXiv:hep-th/0608226](https://arxiv.org/abs/hep-th/0608226); Barrett [arXiv:hep-th/0608221](https://arxiv.org/abs/hep-th/0608221)
- The original prediction of a Higgs mass of about 170 GeV failed. It was rescued by adding a scalar σ field ("Resilience of the spectral standard model", 2012). [R] — [arXiv:1208.1030](https://arxiv.org/abs/1208.1030)
- Chamseddine, Connes, Mukhanov, "Quanta of geometry" / "Geometry and the quantum: basics" (2014).
  - They impose a "higher Heisenberg relation" (1/n!)⟨Y[D,Y]…[D,Y]⟩ = γ, with Y built from Clifford algebras.
  - Its irreducible representations correspond to 4D spin manifolds, and volume is quantized.
  - The algebra is forced to be M_2(H) ⊕ M_4(C), which is close to the SM's.
  - This is the strongest "dimension and SM algebra from one algebraic relation" result in NCG, although the dimension 4 enters through the choice of Clifford algebra. [R] — [arXiv:1409.2471](https://arxiv.org/abs/1409.2471), [arXiv:1411.0977](https://arxiv.org/abs/1411.0977)
- Random NCG / "Dirac ensembles" (fuzzy spectral triples with random D):
  - Barrett & Glaser Monte Carlo simulations find phase transitions where spectral-dimension-like estimators approach manifold-like values. [R] — [arXiv:1510.01377](https://arxiv.org/abs/1510.01377)
  - Hessam, Khalkhali, Pagliaroli introduced bootstrapping for Dirac ensembles (2021). [S] — [arXiv:2107.10333](https://arxiv.org/abs/2107.10333)
  - Review of random matrix models motivated by NCG (2022). [S] — [arXiv:2204.14216](https://arxiv.org/abs/2204.14216)
  - Khalkhali & Pagliaroli, "Bootstrapping Noncommutative Geometry with Dirac Ensembles" (Dec 2025, 47 pp. survey): Schwinger–Dyson plus positivity as a "spectral bootstrap", including gauge and Higgs degrees of freedom. [S] — [arXiv:2512.08694](https://arxiv.org/abs/2512.08694)
  - "Asymmetric phase transitions in random noncommutative geometries" (2026). [S, not opened] — [arXiv:2609.19898](https://arxiv.org/abs/2609.19898)
- Textbook: van Suijlekom, *Noncommutative Geometry and Particle Physics* (Springer, 2015; 2nd ed. 2024). [R] — [Springer](https://link.springer.com/book/10.1007/978-94-017-9162-5)

### Inferences
- Derived vs assumed:
  - The reconstruction theorem derives the manifold, its dimension, and the metric from (A, H, D), but D is given.
  - Dimension is encoded in the spectrum of D, so choosing D is choosing dimension.
  - The SM derivation assumes the finite algebra (with some uniqueness arguments, Chamseddine–Connes 2007 "Why the Standard Model" [R] [arXiv:0706.3688](https://arxiv.org/abs/0706.3688)). It derives the field content, the gauge group and some relations at the unification scale.
- The spectral dimension of a finite spectral triple can be defined from the heat trace Tr e^{-tD²}. This is a clean computational target for search: find D (subject to the axioms) whose heat trace mimics d=4 over a range of scales.
- AI plug-ins:
  - Monte Carlo or ML over Dirac ensembles.
  - SDP bootstrap.
  - Automated search over finite spectral triples (Krajewski diagrams are combinatorial and enumerable; a classification exists, recalled: Paschke–Sitarz, Krajewski 1997).

### Gaps
- No verified 2025–2026 claim that random-NCG models produce a spectral dimension of 4 in the continuum limit.
- Lorentzian spectral triples (Krein spaces) do not have a complete reconstruction theorem. This is recalled, not verified this session.

---

## Q4. Division-algebra physics (R, C, H, O): Furey, Dixon, Günaydin–Gürsey, Baez, Todorov/Dubois-Violette, Boyle

### Takeaway
Hurwitz's theorem says the only normed division algebras are R, C, H, O, of dimensions 1, 2, 4, 8. This is the cleanest "dimension from algebra" fact in physics. It directly yields the special dimensions 3, 4, 6, 10 for supersymmetric Yang–Mills and classical superstrings (n+2 for n = 1, 2, 4, 8). Programs such as Dixon's and Furey's (R⊗C⊗H⊗O) and the exceptional-Jordan-algebra programs (Todorov–Dubois-Violette, Boyle, Baez–Bokor–Boyle) reproduce the SM gauge group and one or three generations of fermion representations from algebraic structure. Spacetime dimension itself is usually inherited (H ↔ 4D Lorentz via SL(2,C), or 10D via O). Furey's 2025 "A Superalgebra Within" packages the lightest SM particle representations into one Z_2^5-graded algebra.

### Cited Findings
- Günaydin & Gürsey, "Quark structure and octonions", J. Math. Phys. 14, 1651 (1973): SU(3) as the subgroup of G₂ fixing an imaginary octonion, giving quark color. [R] — [doi:10.1063/1.1666240](https://doi.org/10.1063/1.1666240)
- Dixon, *Division Algebras: Octonions, Quaternions, Complex Numbers and the Algebraic Design of Physics* (Kluwer, 1994): T = R⊗C⊗H⊗O as the algebra of the SM. [R] — [Springer](https://link.springer.com/book/10.1007/978-1-4757-2315-1)
- Baez, "The Octonions", Bull. AMS 39 (2002) 145–205. Covers Hurwitz, Clifford algebras and Bott periodicity, triality, and the exceptional Lie groups and Jordan algebra. [R] — [arXiv:math/0105155](https://arxiv.org/abs/math/0105155)
- Baez & Huerta, "Division algebras and supersymmetry I": the identity behind SUSY Yang–Mills in dims 3, 4, 6, 10 holds because R, C, H, O exist. [R] — [arXiv:0909.0551](https://arxiv.org/abs/0909.0551)
- Furey's papers:
  - Thesis "Standard model physics from an algebra?" [R] — [arXiv:1611.09182](https://arxiv.org/abs/1611.09182)
  - "SU(3)_C×SU(2)_L×U(1)_Y(×U(1)_X) as a symmetry of division algebraic ladder operators", EPJC 78 (2018) 375. [R] — [arXiv:1806.00612](https://arxiv.org/abs/1806.00612)
  - "Three generations, two unbroken gauge symmetries, and one eight-dimensional algebra", PLB 785 (2018). [R] — [arXiv:1910.08395](https://arxiv.org/abs/1910.08395)
  - Furey & Hughes, "One generation of standard model Weyl representations as a single copy of R⊗C⊗H⊗O" and "Division algebraic symmetry breaking" (2022). [R] — [arXiv:2209.13016](https://arxiv.org/abs/2209.13016), [arXiv:2210.10126](https://arxiv.org/abs/2210.10126)
- **2025 (verified):** Furey, "A Superalgebra Within: representations of lightest standard model particles form a Z_2^5-graded algebra" (submitted 12 May 2025; v4 9 Jun 2026; Annalen der Physik 2025, doi:10.1002/andp.202500229).
  - Gauge bosons plus three generations of fermions (excluding top-quark irreps) form a superalgebra isomorphic to the Euclidean Jordan algebra of 16×16 Hermitian matrices, generated by division algebras.
  - The structure gives a Z_2^5 grading and a factorization of internal and spacetime symmetries. Internal symmetries are su(3)_C ⊕ su(2)_L ⊕ u(1)_Y plus four extra u(1)s.
  - It mentions links to quantum computing, "Bott Periodic Particle Physics" and sedenions. [V] — [arXiv:2505.07923](https://arxiv.org/abs/2505.07923)
- Todorov & Dubois-Violette, "Deducing the symmetry of the standard model from the automorphism and structure groups of the exceptional Jordan algebra" (2018): the symmetries of J_3(O), intersected appropriately, include the SM gauge group. [R ID; claim S via Baez blog] — [arXiv:1806.09450](https://arxiv.org/abs/1806.09450)
- Boyle, "The Standard Model, the exceptional Jordan algebra, and triality" (2020): the complexified exceptional Jordan algebra relates to the SM, its left–right extension, and Spin(10). [S] — [arXiv:2006.16265](https://arxiv.org/abs/2006.16265)
- Boyle & Farnsworth, "The standard model, the Pati-Salam model, and 'Jordan geometry'", New J. Phys. 22, 073023 (2020): proposes replacing the coordinate algebra in NCG by a Jordan algebra. This bridges Q3 and Q4. [S] — [arXiv:1910.11888](https://arxiv.org/abs/1910.11888)
- Farnsworth, "The geometry of physical observables" (2020): a discrete internal geometry coordinatized by a Jordan algebra. [S] — [arXiv:2003.01708](https://arxiv.org/abs/2003.01708)
- Baez, Bokor, Boyle, "Jordan pair quantum theory and the Standard Model" extends the exceptional-Jordan picture to fermions via Jordan triples/pairs. [S, via blog summary; arXiv ID not verified] — [blog feed](https://tagteam.harvard.edu/hub_feeds/3917/feed_items/18568346)
- Krasnov, "Octonions, complex structures and Standard Model fermions" (Apr 2025): SM breaking inside Spin(10) via complex structures on R^10. [S] — [arXiv:2504.16465](https://arxiv.org/abs/2504.16465)
- Boyle's "trialities" paper on three generations. [S] — [arXiv:2409.17948](https://arxiv.org/abs/2409.17948)
- Sedenion three-generation models (Gresnigt et al.). [S] — [arXiv:2306.13098](https://arxiv.org/abs/2306.13098)
- 2026 preprints seen [S, not opened]:
  - "Standard Model Symmetries and the Nested Embeddings of R⊂C⊂H⊂O" — [arXiv:2607.18450](https://arxiv.org/abs/2607.18450)
  - "The Dirac equation in (split-)octonions: origins, variants, and modern context" — [arXiv:2607.09703](https://arxiv.org/abs/2607.09703)
  - "Sedenions, Clifford Algebras, and Three Fermion Generations: A Focused Review" — [arXiv:2609.10569](https://arxiv.org/abs/2609.10569)
  - "Spacetime Grand Unified Theory" (Jul 2025) — [arXiv:2507.11564](https://arxiv.org/abs/2507.11564)

### Inferences
- Derived vs assumed:
  - Derived: the gauge group and representation content, as subgroups or stabilizers of algebra automorphisms or ladder-operator symmetries.
  - Not derived: masses, mixing, and a dynamical mechanism. Spacetime dimension is mostly not derived; 4D Lorentz is typically input via H/SL(2,C), or 10D via SL(2,O) ≅ Spin(9,1) (locally).
  - The "dimension from algebra" content is Hurwitz: n ∈ {1,2,4,8} gives n+2 ∈ {3,4,6,10} as the critical dimensions for SUSY and superstrings.
- Main criticisms: (i) a combinatorial freedom to choose subalgebras and stabilizers ("look-elsewhere"); (ii) no dynamics.
- AI plug-ins:
  - Systematic computer-algebra enumeration of tensor products of division and Clifford algebras, their ideals and stabilizer subgroups, scored against SM representation data. This turns a hand-crafted search into an exhaustive one and quantifies the look-elsewhere effect.

### Gaps
- Could not verify the Baez–Bokor–Boyle arXiv number or the full content of the 2026 nested-embeddings paper.
- No source found that derives 3+1 dimensionality from octonionic dynamics, as opposed to kinematic coincidence.

---

## Q5. Geometric (Clifford) algebra / spacetime algebra, Bott periodicity, spinors

### Takeaway
Spacetime algebra Cl(1,3), as used by Hestenes and Doran–Lasenby, is a reformulation and language, not an emergence mechanism: the dimension and signature of the generating vector space are inputs. Clifford-algebra structure does supply rigid "dimension arithmetic":
- Bott periodicity: Cl(p,q) depends on p−q mod 8.
- The existence of Majorana/Weyl spinors depends on dimension mod 8.
- KO-dimension in NCG.

These are the constraints any algebra-first derivation of dimension must respect.

### Cited Findings
- Hestenes, *Space-Time Algebra* (1966; 2nd ed. Birkhäuser 2015). [R] — [Springer](https://link.springer.com/book/10.1007/978-3-319-18413-5)
- Doran & Lasenby, *Geometric Algebra for Physicists* (CUP 2003). [R] — [CUP](https://doi.org/10.1017/CBO9780511807497)
- Lasenby, Doran, Gull, "Gravity, gauge theories and geometric algebra": gauge-theory gravity in STA. [R] — [arXiv:gr-qc/0405033](https://arxiv.org/abs/gr-qc/0405033)
- Atiyah, Bott, Shapiro, "Clifford modules", Topology 3 Suppl. 1 (1964) 3–38: mod-8 periodicity of Clifford modules, linked to KO-theory. [R] — [doi:10.1016/0040-9383(64)90003-5](https://doi.org/10.1016/0040-9383(64)90003-5)
- Baez's "The Octonions" §2.3 explains Clifford algebras, Bott periodicity and their relation to division algebras via triality. [R] — [arXiv:math/0105155](https://arxiv.org/abs/math/0105155)
- In the CCM-Mukhanov construction, Clifford algebras Cl(4) and Y-relations are what fix dimension 4 (see Q3). [R] — [arXiv:1411.0977](https://arxiv.org/abs/1411.0977)
- Furey's 2025 paper names "Bott Periodic Particle Physics" as a future direction. [V] — [arXiv:2505.07923](https://arxiv.org/abs/2505.07923)

### Inferences
- For a software project, Clifford algebras supply exact, enumerable invariants: the matrix-algebra type of Cl(p,q) and the spinor type by (p−q) mod 8. Candidate "emergent" algebras can be checked against these.
- AI plug-in: symbolic classification of which (p,q) admit the needed chiral/real structures (cf. NCG real structure J signs table).

### Gaps
- No program found that derives the signature (p,q) itself from Clifford/GA considerations without additional physical input, beyond anthropic and stability arguments (Q8).

---

## Q6. Emergent spacetime from entanglement: RT, Van Raamsdonk, ER=EPR, tensor networks, Cao–Carroll–Michalakis

### Takeaway
In AdS/CFT, the bulk geometry is encoded in boundary entanglement. The Ryu–Takayanagi formula ties areas to entropies, Van Raamsdonk shows connectivity tracks entanglement, and tensor networks (MERA/HaPPY) discretize this. These assume a boundary with its own spatial structure.

Cao–Carroll–Michalakis (2016/17) is the most "algebra-first" variant. It starts from a state on a Hilbert space with a chosen tensor factorization (no spatial structure assumed) and builds a weighted graph from mutual information, with distance a decreasing function of I(A:B). Classical multidimensional scaling then extracts the best-fit dimension and an approximately Euclidean geometry. The factorization is an important hidden input. Machine-learning versions (You–Yang–Qi 2018) already exist.

### Cited Findings
- Ryu & Takayanagi (2006), holographic entanglement entropy S_A = Area(γ_A)/4G_N. [R] — [arXiv:hep-th/0603001](https://arxiv.org/abs/hep-th/0603001)
- Van Raamsdonk, "Building up spacetime with quantum entanglement" (2010). [R] — [arXiv:1005.3035](https://arxiv.org/abs/1005.3035)
- Maldacena & Susskind, "Cool horizons for entangled black holes" (ER=EPR, 2013). [R] — [arXiv:1306.0533](https://arxiv.org/abs/1306.0533)
- Swingle, "Entanglement renormalization and holography" (MERA ↔ AdS). [R] — [arXiv:0905.1317](https://arxiv.org/abs/0905.1317)
- Vidal, MERA. [R] — [arXiv:cond-mat/0512165](https://arxiv.org/abs/cond-mat/0512165)
- Pastawski, Yoshida, Harlow, Preskill, holographic codes (HaPPY). [R] — [arXiv:1503.06237](https://arxiv.org/abs/1503.06237)
- Cao, Carroll, Michalakis, "Space from Hilbert Space: Recovering Geometry from Bulk Entanglement", PRD 95, 024031 (2017) (submitted 27 Jun 2016).
  - Starts from a state in a factorized Hilbert space and builds a graph with mutual-information-based distances.
  - Uses classical MDS to extract the best-fit spatial dimension.
  - States of gapped local Hamiltonians (area-law, short-range correlated) approximately reconstruct Euclidean space. Perturbations give Einstein-like equations (via a "Radon transform" argument). [S, multiple confirmations] — [arXiv:1606.08444](https://arxiv.org/abs/1606.08444); [Carroll blog](https://preposterousuniverse.com/blog/?p=12861)
- Cao & Carroll, "Bulk entanglement gravity without a boundary: Towards finding Einstein's equation in Hilbert space" (2017/18). [S] — [arXiv:1712.02803](https://arxiv.org/abs/1712.02803)
- Carroll & Singh, "Mad-dog Everettianism": the full program of deriving everything from (H, Hamiltonian, state). This raises the "preferred factorization" problem. [R] — [arXiv:1801.08132](https://arxiv.org/abs/1801.08132)
- You, Yang, Qi, "Machine learning spatial geometry from entanglement features", PRB 97, 045153 (2018).
  - A neural network (random tensor network mapped to a Boltzmann machine) is trained on subregion entropies; its learned connectivity is a bulk geometry.
  - An AdS₃-like hyperbolic geometry emerges for a 1D free-fermion chain near criticality. [S] — [arXiv:1709.01223](https://arxiv.org/abs/1709.01223)
- Lam & You, "Machine learning statistical gravity from multi-region entanglement entropy" (2021): a generative model over fluctuating bulk geometries. Long-range mutual information is mediated by geometric fluctuations. [S] — [arXiv:2110.01115](https://arxiv.org/abs/2110.01115)

### Inferences
- Derived vs assumed in CCM:
  - Assumed: a tensor factorization into many small factors, and a state (or Hamiltonian) with an area law.
  - Derived: graph distances, dimension (via the MDS eigenvalue spectrum or the scaling of ball volume with radius), and approximate metric.
  - The factorization choice is where locality is smuggled in. Finding the factorization that makes a given Hamiltonian look local is studied by Cotler, Penington, Ranard, "Locality from the spectrum" [R] [arXiv:1702.06142](https://arxiv.org/abs/1702.06142). It is an excellent AI search target, since it is an optimization over unitaries.
- AI plug-ins:
  - Learn the factorization.
  - Learn the distance function f(I) and the embedding dimension (e.g. with Isomap/UMAP plus intrinsic-dimension estimators).
  - Search for states or Hamiltonians whose emergent dimension is 3 robustly.

### Gaps
- No 2025–2026 follow-up to CCM specifically was located in this session's searches (not searched exhaustively).
- Whether CCM-style reconstruction can yield Lorentzian signature, i.e. time, remains open. I found no verified source claiming it.

---

## Q7. Discrete / combinatorial approaches: causal sets, CDT, quantum graphity, Wolfram hypergraphs, spin networks/LQG

### Takeaway
These programs posit a discrete structure (partial order, simplicial complex, graph, hypergraph, spin network) and measure dimension as an output with estimators:
- Myrheim–Meyer (ordering fraction / chain counts) for causal sets.
- Hausdorff dimension (ball volume growth).
- Spectral dimension (random-walk return probability, d_s = −2 d ln P(σ)/d ln σ).
- Midpoint scaling.

The best-established numerical result is CDT: d_s ≈ 4 at large scales and d_s ≈ 2 near the Planck scale (2005). This "dimensional reduction to ~2" recurs across asymptotic safety, LQG, causal sets and Hořava gravity (Carlip). Causal sets face the problem that generic orders are not manifold-like (Kleitman–Rothschild). Wolfram-model dimension estimators are defined, but evidence for 3+1 is still illustrative.

### Cited Findings
- Bombelli, Lee, Meyer, Sorkin, "Space-time as a causal set", PRL 59, 521 (1987). [R] — [doi:10.1103/PhysRevLett.59.521](https://doi.org/10.1103/PhysRevLett.59.521)
- Myrheim (1978, CERN preprint TH-2538) and Meyer (1988, MIT thesis) on dimension from the ordering fraction. For a causal set sprinkled in d-dim Minkowski, the expected number of relations is ⟨R⟩ ≈ N²·Γ(d+1)Γ(d/2)/(4Γ(3d/2)). So the ordering fraction r = R/(N choose 2) ≈ Γ(d+1)Γ(d/2)/(2Γ(3d/2)), which is 1/2 for d=2 (sanity check). This function is inverted to estimate d. [R] — [CERN CDS record](https://cds.cern.ch/record/293594)
- Surya, "The causal set approach to quantum gravity", Living Rev. Relativ. 22, 5 (2019). Covers dimension estimators, the Kleitman–Rothschild entropy problem, and the Benincasa–Dowker action. [R] — [arXiv:1903.11544](https://arxiv.org/abs/1903.11544)
- Eichhorn & Mizera, spectral dimension in causal sets. [R] — [arXiv:1311.2530](https://arxiv.org/abs/1311.2530)
- CDT:
  - Ambjørn, Jurkiewicz, Loll, "Emergence of a 4D world from causal quantum gravity" (2004). [R] — [arXiv:hep-th/0404156](https://arxiv.org/abs/hep-th/0404156)
  - "Spectral dimension of the universe is scale dependent", PRL 95, 171301 (2005): d_S ≈ 4 at large scales, ≈ 2 at short scales. [R ID; result S] — [arXiv:hep-th/0505113](https://arxiv.org/abs/hep-th/0505113)
  - In 3D CDT the spectral dimension drops from 3 to about 2. Carlip notes the exact short-distance value is uncertain (may be consistent with 1.5). [S] — [Carlip, "Dimension and dimensional reduction in quantum gravity" arXiv:1705.05417](https://arxiv.org/abs/1705.05417); also [Carlip 2012 arXiv:1207.4503](https://arxiv.org/abs/1207.4503)
  - The physical scale of the reduction is about 10 Planck lengths (Cooperman et al., 2018). [S] — [arXiv:1812.09331](https://arxiv.org/abs/1812.09331)
  - Ambjørn & Loll, "Causal Dynamical Triangulations: Gateway to Nonperturbative Quantum Gravity" (Jan 2024): key results are a de Sitter-like emergent universe and an anomalous short-distance spectral dimension. [S] — [arXiv:2401.09399](https://arxiv.org/abs/2401.09399)
  - Loll review, CQG 2020. [S] — [arXiv:1905.08669](https://arxiv.org/abs/1905.08669)
  - Loll 2025 chapter "Nonperturbative quantum gravity, unlocked through computation". [S] — [arXiv:2501.17972](https://arxiv.org/abs/2501.17972)
  - 2026 "Causal Dynamical Triangulations: New Lattice Theory of Quantum Gravity". [S, not opened] — [arXiv:2604.05641](https://arxiv.org/abs/2604.05641)
  - Caveat: CDT assumes the local building-block dimension (4-simplices) and a causal foliation. What emerges is the large-scale effective dimension and the de Sitter shape, not the simplex dimension.
- Asymptotic safety also gives d_s = 2 in the UV (Lauscher & Reuter). [R] — [arXiv:hep-th/0508202](https://arxiv.org/abs/hep-th/0508202)
- Review "Vanishing dimensions". [S] — [arXiv:1406.2696](https://arxiv.org/abs/1406.2696)
- Quantum graphity: a complete graph with on/off edge degrees of freedom and a Hamiltonian favouring low degree. It cools to a low-dimensional, local, lattice-like phase, so geometry and locality emerge. Dimension is controlled by Hamiltonian parameters (preferred valence). [R] — Konopka, Markopoulou, Smolin [arXiv:hep-th/0611197](https://arxiv.org/abs/hep-th/0611197); Konopka, Markopoulou, Severini [arXiv:0801.0861](https://arxiv.org/abs/0801.0861)
- Wolfram Physics Project:
  - Wolfram, "A class of models with the potential to represent fundamental physics" (2020). [R] — [arXiv:2004.08210](https://arxiv.org/abs/2004.08210)
  - Gorard, "Some relativistic and gravitational properties of the Wolfram model". [S] — [arXiv:2004.14810](https://arxiv.org/abs/2004.14810)
  - Gorard, "Algorithmic causal sets and the Wolfram model": local dimension estimators as generalizations of Bombelli midpoint scaling, compatible with Myrheim–Meyer k-chain estimators. Geodesic-ball growth gives a first-order dimension estimate; examples recover a limiting dimension of 2. [S] — [arXiv:2011.12174](https://arxiv.org/abs/2011.12174)
  - Arsiwalla & Gorard, multiway systems as homotopy types. [S] — [arXiv:2111.03460](https://arxiv.org/abs/2111.03460)
  - No 2025 Gorard/Wolfram dimension-estimation paper was found in this session.
- LQG / spin networks:
  - Discreteness of area and volume (Rovelli & Smolin, 1995). [R] — [arXiv:gr-qc/9411005](https://arxiv.org/abs/gr-qc/9411005)
  - Spectral dimension ~2 in the UV in LQG (Modesto). [R] — [arXiv:0812.2214](https://arxiv.org/abs/0812.2214)
  - Caveat: in LQG the 3+1 dimension and SU(2) are input via the canonical formulation. Spin networks are not an emergence-of-dimension mechanism per se.
- Bianconi's "network geometry with flavor" / complex quantum network manifolds: random simplicial-complex growth yields emergent hyperbolic geometry and controllable spectral dimension. [R] — [arXiv:1511.04539](https://arxiv.org/abs/1511.04539)

### Inferences
- These programs are the most computationally ready. Every dimension estimator here is a few dozen lines of code, so the "AI search" framing is natural: search rule spaces (rewriting rules, graph Hamiltonians, CDT couplings) for those whose emergent Hausdorff and spectral dimensions converge to 4 and stay stable under coarse-graining.
- The universality of d_s → 2 in the UV is itself a target signature that a discovered rule should reproduce.

### Gaps
- No verified 2025–2026 result that a hypergraph-rewriting rule robustly yields 3+1D Lorentzian structure.
- No verified 2025–2026 causal-set dynamics producing manifold-like orders from first principles (only recalled partial results, e.g. Benincasa–Dowker action suppression of KR orders, Loomis–Carlip 2017 [R] [arXiv:1709.00064](https://arxiv.org/abs/1709.00064)).

---

## Q8. Why 3+1 dimensions? (Ehrenfest, Tegmark, Brandenberger–Vafa, Hurwitz)

### Takeaway
The arguments fall into three families:
- **Stability/anthropic** (Ehrenfest 1917; Tegmark 1997): stable orbits and atoms need 3 space dimensions, and well-posed hyperbolic PDEs need 1 time dimension.
- **Dynamical** (Brandenberger–Vafa 1989; IKKT simulations): winding strings can annihilate only in ≤3+1 dimensions, so only 3 spatial dimensions expand.
- **Algebraic coincidence**: Hurwitz gives 3, 4, 6, 10 as SUSY dimensions; KO-dimension 6 + 4 ≡ 2 mod 8 in NCG.

None is a complete derivation.

### Cited Findings
- Ehrenfest, "In what way does it become manifest in the fundamental laws of physics that space has three dimensions?" Proc. Amsterdam Acad. 20, 200 (1917). Planetary orbits are unstable for spatial dimension ≥ 4. [R] — [KNAW proceedings](https://dwc.knaw.nl/DL/publications/PU00011511.pdf)
- Tegmark, "On the dimensionality of spacetime", Class. Quantum Grav. 14, L69 (1997). Only (3+1) gives a predictable, stable, complex world: more than one time dimension gives ill-posed PDEs, and space dimension other than 3 gives instability or too-simple physics. [R] — [arXiv:gr-qc/9702052](https://arxiv.org/abs/gr-qc/9702052)
- Brandenberger & Vafa, "Superstrings in the early universe", Nucl. Phys. B316, 391 (1989). Winding modes keep 9-torus dimensions small, except where string worldsheets generically intersect (2+2 ≥ d gives d ≤ 4 spacetime dimensions), allowing 3 spatial dimensions to decompactify. [R] — [doi:10.1016/0550-3213(89)90037-0](https://doi.org/10.1016/0550-3213(89)90037-0)
- Battefeld & Watson review of string gas cosmology, including problems of moduli stabilization and whether the mechanism really selects 3. [R] — [arXiv:hep-th/0510022](https://arxiv.org/abs/hep-th/0510022)
- IKKT's SO(9) → SO(3) breaking is a matrix-model realization of "3 expanding directions" (see Q1). [V for 2026 result] — [arXiv:2604.19836](https://arxiv.org/abs/2604.19836)
- Hurwitz (1898) theorem and SUSY dimensions 3, 4, 6, 10. [R] — [Baez–Huerta arXiv:0909.0551](https://arxiv.org/abs/0909.0551); [Baez arXiv:math/0105155](https://arxiv.org/abs/math/0105155)
- CCM-Mukhanov higher-Heisenberg relation selecting a 4D spin geometry. [R] — [arXiv:1411.0977](https://arxiv.org/abs/1411.0977)
- GW170817 bounds on large-scale leakage of gravity into extra dimensions: consistent with D=4 (Pardo, Fishbach, Holz, Spergel). [R] — [arXiv:1801.08160](https://arxiv.org/abs/1801.08160)

### Inferences
- These arguments give a useful set of consistency filters for any computational search: well-posedness (one time dimension), stable bound states (three space dimensions), and SUSY/spinor-compatible dimensions (Hurwitz, Bott). A candidate "emergent" model producing d ≠ 3+1 can be flagged automatically.

### Gaps
- No consensus derivation. Tegmark is anthropic. String gas cosmology's selection of exactly 3 is debated, and no recent (2025–2026) consensus source was verified in this session.

---

## Q9. Contrast: assumed extra dimensions (Kaluza–Klein, ADD, Randall–Sundrum) and experimental bounds

### Takeaway
In KK, ADD and RS, dimension is an input: extra dimensions are posited and then compactified or warped. Experiment bounds them:
- Sub-millimetre gravity tests exclude flat extra dimensions larger than ~50 μm.
- LHC searches push ADD fundamental scales and RS graviton masses into the multi-TeV range.
- GW170817 shows no gravitational leakage on cosmological scales.

### Cited Findings
- Kaluza (1921), Klein (1926): 5D GR gives 4D GR plus electromagnetism. [R] — overview in [Overduin & Wesson, "Kaluza-Klein gravity", Phys. Rep. 283 (1997) 303, arXiv:gr-qc/9805018](https://arxiv.org/abs/gr-qc/9805018)
- Arkani-Hamed, Dimopoulos, Dvali (ADD, 1998), large flat extra dimensions. [R] — [arXiv:hep-ph/9803315](https://arxiv.org/abs/hep-ph/9803315)
- Randall & Sundrum, warped extra dimension: RS1 [arXiv:hep-ph/9905221](https://arxiv.org/abs/hep-ph/9905221) and RS2 [arXiv:hep-th/9906064](https://arxiv.org/abs/hep-th/9906064). [R]
- Eöt-Wash torsion balance (Lee, Adelberger, et al., PRL 124, 101101, 2020): the inverse-square law holds down to 52 μm. For one large extra dimension, the radius is below about 48 μm (95% CL). [R; numbers from memory, verify] — [arXiv:2002.11761](https://arxiv.org/abs/2002.11761)
- PDG review "Extra dimensions" gives current LHC bounds. ADD M_D bounds are of order several to ~10 TeV depending on n; RS graviton mass bounds are of order 4–5 TeV for typical couplings. [R; approximate, verify against current PDG] — [PDG reviews index](https://pdg.lbl.gov/2024/reviews/contents_sports.html)
- GW170817 constraint. [R] — [arXiv:1801.08160](https://arxiv.org/abs/1801.08160)

### Inferences
- For the AI-derivation question, these bounds mean that an emergent-dimension model predicting extra large dimensions must hide them below ~50 μm, or at the TeV⁻¹ scale or smaller. Matrix-model fuzzy extra dimensions (Steinacker) and NCG's finite F (zero metric size, KO-dim 6) satisfy this automatically.

### Gaps
- Exact current (2025–2026) LHC limits were not verified this session.

---

## Q10. Minimal toy settings in which dimension emerges from algebra that a small software project could reproduce

### Takeaway
Six concrete, cheap toy models (each ≤ a few hundred lines of Python/NumPy) can recover dimension from algebraic or relational data with known correct answers. Together they form a benchmark suite for an AI or search system:
- (1) spectral dimension and Weyl-law dimension from a lattice Laplacian/Dirac operator, i.e. a finite commutative spectral triple;
- (2) Myrheim–Meyer dimension of causal sets sprinkled into Minkowski space;
- (3) random-walk spectral dimension and Hausdorff dimension on graphs;
- (4) the Cao–Carroll–Michalakis mutual-information + MDS embedding of ground states of local Hamiltonians;
- (5) fuzzy-sphere / matrix-geometry reconstruction from commutation relations;
- (6) the Hurwitz/Bott algebraic enumerations.

### Cited Findings
- **(1) Commutative spectral triple of a lattice.** Take A = C^n (functions on n points of a d-torus lattice), H = C^n ⊗ C^{2^{⌊d/2⌋}}, and D = lattice Dirac or √(graph Laplacian).
  - Dimension estimates come from Weyl's law (#eigenvalues ≤ Λ ∝ Λ^d) or from the heat trace Tr e^{-tD²} ∝ t^{-d/2} on intermediate scales.
  - Distances follow from Connes' formula d(p,q) = sup{|f(p)−f(q)| : ‖[D,f]‖ ≤ 1}, a linear program for finite A.
  - This is the finite analogue of Connes' reconstruction. [V theorem] — [arXiv:0810.2088](https://arxiv.org/abs/0810.2088); background [arXiv:hep-th/9603053](https://arxiv.org/abs/hep-th/9603053) [R]
  - Random-D extension: Barrett–Glaser fuzzy-geometry Monte Carlo [R] [arXiv:1510.01377](https://arxiv.org/abs/1510.01377); bootstrap survey [S] [arXiv:2512.08694](https://arxiv.org/abs/2512.08694)
- **(2) Myrheim–Meyer in causal sets.**
  - Sprinkle N points (Poisson) in a causal diamond of d-dim Minkowski space and compute the ordering fraction r = R/(N choose 2).
  - Invert r = Γ(d+1)Γ(d/2)/(2Γ(3d/2)) to get d (this gives r = 1/2 for d=2 and r = 1/10 for d=4. Normalization conventions differ by a factor of 2 between "relations/N²" and "ordering fraction", so check against Surya's review).
  - Cross-check with the midpoint-scaling estimator and Gorard's k-chain generalization.
  - Extension: grow orders by transitive percolation or classical sequential growth (Rideout–Sorkin [R] [arXiv:gr-qc/9904062](https://arxiv.org/abs/gr-qc/9904062)) and watch the estimated dimension. [R] — [Surya review arXiv:1903.11544](https://arxiv.org/abs/1903.11544); [S] — [Gorard arXiv:2011.12174](https://arxiv.org/abs/2011.12174)
- **(3) Spectral dimension from random walks on graphs.**
  - Use the return probability P(σ), with d_s(σ) = −2 d ln P/d ln σ, and the Hausdorff dimension from ball growth |B(r)| ∝ r^{d_H}.
  - Test cases: Z^d lattices (exact d), random regular graphs (infinite-dimensional, d_s grows), and CDT-like stacked triangulations. CDT gives the target curve 4 → 2. [S] — [Ambjørn–Loll arXiv:2401.09399](https://arxiv.org/abs/2401.09399); [R] — [AJL arXiv:hep-th/0505113](https://arxiv.org/abs/hep-th/0505113)
  - Wolfram-model hypergraph rewriting is a natural rule space to search with these estimators. [R] — [arXiv:2004.08210](https://arxiv.org/abs/2004.08210)
  - Quantum-graphity cooling is a Hamiltonian-on-complete-graph alternative. [R] — [arXiv:0801.0861](https://arxiv.org/abs/0801.0861)
- **(4) Cao–Carroll–Michalakis embedding.**
  - Take a ground state, exact for L ≤ ~20 qubits or DMRG/MPS for 1D chains, or a PEPS/Gaussian-fermion state for 2D (free-fermion/Gaussian states allow hundreds of sites via correlation matrices).
  - Compute pairwise mutual information I(i:j), set the distance d_ij = −ln(I_ij/I_max) (CCM use a function of this type), and run classical MDS.
  - The number of large MDS eigenvalues, or the stress-versus-dimension curve, gives the emergent dimension.
  - Shuffle the qubit labels first, so the algorithm has no access to the lattice: this is the "no spatial structure assumed" test.
  - Expected: gapped 1D chains give d ≈ 1 and 2D lattice ground states give d ≈ 2. Critical states give long-range MI, and the embedding degrades or becomes hyperbolic (cf. You–Yang–Qi's AdS₃-like result). [S] — [arXiv:1606.08444](https://arxiv.org/abs/1606.08444); [S] — [arXiv:1709.01223](https://arxiv.org/abs/1709.01223)
  - Harder extension: the unknown-factorization problem, i.e. recovering locality from a Hamiltonian spectrum. [R] — [Cotler–Penington–Ranard arXiv:1702.06142](https://arxiv.org/abs/1702.06142)
- **(5) Matrix geometry / fuzzy sphere.**
  - Take spin-j SU(2) generators J_i (N = 2j+1) as X_i. They satisfy [X_i,X_j] = iε_ijk X_k and Casimir ΣX_i² = j(j+1).
  - The matrix Laplacian Σ[X_i,[X_i,·]] has spectrum l(l+1), l = 0..2j, reproducing S² harmonics with multiplicities 2l+1. Weyl-law counting gives d = 2.
  - Generalizations: fuzzy tori (clock and shift matrices), fuzzy CP^n, and random IKKT-like matrices from small Monte Carlo, from which the effective dimension is read via the eigenvalue spread ⟨tr X_μX_ν⟩ (the moment-of-inertia tensor used in Kim–Nishimura–Tsuchiya). [R] — [arXiv:1108.1540](https://arxiv.org/abs/1108.1540); [R] — [Myers arXiv:hep-th/9910053](https://arxiv.org/abs/hep-th/9910053)
  - Neural-network matrix QM precedent. [R] — [arXiv:2108.02942](https://arxiv.org/abs/2108.02942)
- **(6) Algebraic enumerations with known answers.**
  - Cayley–Dickson doubling shows normed-division-ness is lost after O (Hurwitz), reproducing dims 1, 2, 4, 8 and SUSY dims 3, 4, 6, 10.
  - The Cl(p,q) classification table reproduces mod-8 Bott periodicity.
  - Enumerating SU(3)×SU(2)×U(1)-compatible stabilizers inside Aut or structure groups of J_3(O) or Cl(10) tests the Furey/Todorov–Dubois-Violette/Boyle claims and quantifies the look-elsewhere effect. [R] — [Baez arXiv:math/0105155](https://arxiv.org/abs/math/0105155); [V] — [Furey arXiv:2505.07923](https://arxiv.org/abs/2505.07923); [R] — [arXiv:1806.09450](https://arxiv.org/abs/1806.09450)

### Inferences
- Recommended minimal pipeline for a small software project:
  1. A shared "dimension-estimator" library: Weyl/heat-trace, random-walk spectral, Hausdorff ball-growth, Myrheim–Meyer, MDS-stress.
  2. Generators of algebraic or relational inputs: lattice Dirac operators, sprinkled and grown causal sets, graph rewriting rules, qubit-chain ground states, SU(2)/clock-shift matrices.
  3. A search/optimization loop (evolutionary search, RL, or gradient descent through differentiable estimators) over rule or Hamiltonian space, with the objective "estimators agree on 4 (or 3+1), stable across scales, d_s → 2 in the UV" plus the Q8 consistency filters.
- The most novel and achievable contribution is to combine (4) with label shuffling and an unknown factorization. This directly tests "geometry from a Hilbert space with no spatial structure assumed", and it scales with tensor-network and ML tooling.
- Different estimators disagree on non-manifold-like structures (e.g. random graphs have d_H ≠ d_s). That disagreement is itself a useful diagnostic: "manifoldlikeness" means agreement across estimators and scales.

### Gaps
- Exact normalization constants for the Myrheim–Meyer function, and CCM's precise distance function, should be checked against the primary papers before implementation (stated here from memory).
- No existing open-source benchmark suite combining these estimators was identified in this session (not searched).
