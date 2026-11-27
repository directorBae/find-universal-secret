# Prior Art: AI / ML / Automated Reasoning for (Re)discovering Algebraic Structures and Laws

Compiled 2026-11-28. Scope: closest prior art to the PoC "from R plus operational constraints (bilinear product on R^n, associativity, commutativity, unit, no zero divisors / multiplicative norm), automatically rediscover C (and its SO(2) rotation property), then H / geometric algebra."

Legend for every finding:
- **[V]** = verified this session through a search result that showed the title, ID, venue or abstract content.
- **[R]** = recalled from prior knowledge and NOT re-verified this session. The URL/ID is believed correct but should be checked before citing in a paper.

Search budget note: about 16 web searches were run. No full texts were fetched, so the [V] details come from abstracts and index pages, not full papers.

---

## Q1. Automated classification/enumeration of finite-dimensional algebras (SAT/SMT/model finders/computer algebra), and any automated rediscovery of C or H

### Takeaway
There is a mature line of automated theory formation and classification for **finite** algebras: HR + Mace4/Prover9 + SAT + GAP, Colton/Sorge/Meier 2004–2008, and the 2024–25 Equational Theories Project. Hand-derived complete classifications of **2-dimensional real algebras** by structure constants also exist. I found **no** paper that starts from the axioms (bilinear, associative, commutative, unital, no zero divisors) and automatically searches structure-constant space over R to output C (or H) and then interprets it geometrically. Finite-model tools do not natively handle R-coefficient algebras.

### Cited Findings
- **HR (Colton, 1998):** an automatic concept-formation system for finite algebras, working on groups and related structures. [V] — [HR: Automatic Concept Formation in Finite Algebras, AAAI 1998](https://mlanthology.org/aaai/1998/colton1998aaai-hr/)
- **Colton, Meier, Sorge, McCasland, "Automatic Generation of Classification Theorems for Finite Algebras" (IJCAR 2004, LNCS 3097, pp. 400–414):** produces verified theorems that sort algebras of a given type and size into isomorphism classes, using semi-automated and fully automated bootstrapping. The pipeline combines HR (concept formation), MACE/Mace4 (model generation), theorem provers and computer algebra. In the earlier setup, HR handed unproved conjectures to MACE to search for counterexamples of size 1, 2, and so on. [V] — [Edinburgh Informatics report](https://www.inf.ed.ac.uk/publications/report/0371.html); [IJCAR 2004 bib](https://bibtex.github.io/IJCAR-2004-ColtonMSM.html)
- **Sorge, Colton, McCasland, Meier (2008), quasigroups and loops:** applies the same approach to quasigroups and loops. Counting elements of a given type gave simpler classification theorems. A 2006 IJCAR paper extended it to isotopy invariants, using "an intricate interplay of computer algebra, model generation, theorem proving and satisfiability solving." [V] — [CMUC 2008 PDF](https://cmuc.karlin.mff.cuni.cz/pdf/cmuc0802/sorgecol.pdf); [Springer 10.1007/11814771_5](https://link.springer.com/doi/10.1007/11814771_5)
- **Earlier precedent, "Automatic Generation of Some Results in Finite Algebra" (IJCAI 1993).** [V title] — [IJCAI 1993](https://ijcai.org/proceedings/1993/8)
- **"Studying Algebraic Structures using Prover9 and Mace4" (arXiv 2019):** a tutorial/study of using Prover9/Mace4 to explore algebraic structures. [V title/ID; authors recalled as R. Arthan & P. Oliva, R] — [arXiv:1908.06479](https://arxiv.org/abs/1908.06479)
- **McCune's OTTER autonomously found new single-axiom bases for algebraic structures.** A 2026 essay cites this as precedent for machine discovery of axioms. [V] — [Artificial Intelligence and the Structure of Mathematics, arXiv:2604.06107 (Apr 2026)](https://arxiv.org/abs/2604.06107)
- **Equational Theories Project (ETP; launched by T. Tao on 25 Sep 2024, primary goal reached 14 Apr 2025):** settled all 22,028,942 implications among 4,694 simple equational laws on magmas. Proofs were human and automated, all checked in Lean. [V] — [arXiv:2512.07087 (Dec 2025)](https://arxiv.org/abs/2512.07087); [project site](https://teorth.github.io/equational_theories)
- **Vampire on the ETP (Janota, Aug 2025):** Vampire's saturation mode plus its finite model builder (backed by the CaDiCaL SAT solver) proves every true implication and refutes most false ones. Only 310 of the remaining undecided implications need infinite models, and infinite model finding is still hard. [V] — [arXiv:2508.15856](https://arxiv.org/abs/2508.15856)
- **Proof shortening for ETP (May 2026):** the Krympa tool cut a 62-step Vampire proof to 20 steps. On 1,431 provable ETP implications it cut a 151-step proof to 10 steps. [V] — [arXiv:2605.21200](https://arxiv.org/abs/2605.21200)
- **Human classification of 2D real algebras by structure constants (Bekbaev, 2017):** "Complete classifications of two-dimensional general, commutative, commutative Jordan, division and evolution real algebras." It lists canonical structure-constant matrices, each nontrivial algebra isomorphic to exactly one entry, and also gives automorphism groups and derivations. [V] — [arXiv:1705.01237](https://arxiv.org/abs/1705.01237)
- **Related classifications:** Ahmed, Bekbaev, Rakhimov classify 2D algebras over algebraically closed fields [V] — [arXiv:1702.08616](https://arxiv.org/abs/1702.08616), and 2D Jordan algebras over algebraically closed fields and R, with a later correction [V] — [arXiv:1710.00948](https://arxiv.org/abs/1710.00948). A March 2026 revision says one family of the general-field classification needs corrections, then counts 2D algebras over finite fields [V] — [arXiv:2603.15148](https://arxiv.org/abs/2603.15148).
- **Target theorems the PoC would rediscover.** Frobenius (1877): the finite-dimensional associative real division algebras are only R, C, H. Hurwitz (1898): the normed (composition) unital real algebras are only R, C, H, O. Bott–Milnor–Kervaire: real division algebras exist only in dimensions 1, 2, 4, 8. A standard reference is Baez, "The Octonions." [R] — [arXiv:math/0105155](https://arxiv.org/abs/math/0105155)

### Inferences
- The finite-algebra automated-reasoning stack (Mace4, Vampire's finite model builder, SAT, GAP) is built for **finite carriers**. The PoC's objects are algebras over R, with continuous structure constants in R^{n^3} modulo GL(n,R). It therefore needs nonlinear real arithmetic: SMT with NRA such as Z3/nlsat or cvc5, cylindrical algebraic decomposition, Gröbner bases in SymPy/Singular/Macaulay2, or numerical optimization. Mace4-style enumeration does not apply directly.
- The 2D real classification (arXiv:1705.01237) gives the PoC **ground truth**. Any automated search in n=2 under "commutative, associative, unital, no zero divisors" should land on the single C class. The PoC can check its output against that list.
- Because Frobenius/Hurwitz are textbook theorems, the novelty is not the classification. It is a pipeline that (a) searches the constraint space without being told the answer, (b) canonicalizes up to isomorphism, and (c) **interprets** the result (for example, unit-norm elements act as SO(2) rotations).

### Gaps
- I found no paper that uses SMT/CAD/Gröbner methods to automatically recover C from axioms over R, and none that ran Mace4-style search on real algebras. Absence after about 3 targeted searches is not proof of absence. The Lean Mathlib/AFP formalizations of Frobenius/Hurwitz were not checked this session.
- I did not verify whether HR or its successors (Colton's later systems) ever handled real or complex number structures.

---

## Q2. Machine learning that discovers symmetries and Lie algebras from data

### Takeaway
This is the most developed adjacent area. Neural methods now find symmetry generators (SO(2), SO(3), Lorentz, U(n), even the exceptional G2/F4/E6) and their Lie-algebra closure from data or invariants. G2 is the automorphism group of the octonions, so it is the closest any work comes to the division-algebra tower. All of these methods **assume a vector space and matrix action as input**. None constructs the number system (the product itself) from axioms.

### Cited Findings
- **Liu & Tegmark, "Machine-learning hidden symmetries," PRL 128, 180201 (6 May 2022, Editors' Suggestion), arXiv Sep 2021:** measures asymmetry as violation of certain PDEs and minimizes it over invertible-NN coordinate changes. It recovers the Gullstrand–Painlevé metric, which exposes a hidden translational symmetry of Schwarzschild, and also finds Hamiltonicity and modularity. [V] — [arXiv:2109.09721](https://arxiv.org/abs/2109.09721)
- **Forestano, Matchev, Matcheva, Roman, Unlu, Verner, "Deep learning symmetries and their Lie groups, algebras, and subalgebras from first principles," Mach. Learn.: Sci. Technol. 2023:** NNs learn symmetry generators, with a loss term that enforces closure into a Lie algebra. The largest number of generators with zero loss gives the algebra's dimension. Demonstrated on SO(2), SO(3), SO(4), Lorentz, and subgroup structure. [V] — [arXiv:2301.05638](https://arxiv.org/abs/2301.05638)
- **Forestano et al., "Accelerated Discovery of Machine-Learned Symmetries: Deriving the Exceptional Lie Groups G2, F4 and E6," Phys. Lett. B (Dec 2023):** faster algorithms plus sparsification recover the complete sparse generator sets that preserve the polynomial invariants. The authors say E7 and E8 should be easy extensions. [V] — [arXiv:2307.04891](https://arxiv.org/abs/2307.04891)
- **Group-structure follow-up (PLB 2023):** identifies the group structure of machine-learned symmetries, including U(n) and the residual symmetries after SU(3)/SU(5) breaking. [V existence via DOAJ listing; arXiv ID recalled as 2309.07860, R] — [DOAJ](https://doaj.org/article/01b3b6569d594067ba851a0ec0c8c0c4); [arXiv:2309.07860](https://arxiv.org/abs/2309.07860)
- **"Oracle-Preserving Latent Flows" (Feb 2023, same UF group):** discovers symmetries via latent flows that preserve an oracle. [V title/ID] — [arXiv:2302.00806](https://arxiv.org/abs/2302.00806)
- **LieGAN, Yang, Walters, Dehmamy, Yu, "Generative Adversarial Symmetry Discovery," ICML 2023:** the generator learns a group of transformations that preserve the data distribution, and it outputs an interpretable orthogonal Lie algebra basis. LieGNN then uses the learned symmetry. Code: github.com/Rose-STL-Lab/LieGAN. Note: LieGAN is not by Liu & Tegmark. [V] — [arXiv:2302.00236](https://arxiv.org/abs/2302.00236); [PMLR](https://proceedings.mlr.press/v202/yang23n.html)
- **Krippendorf & Syvaeri, "Detecting symmetries with neural networks," Mach. Learn.: Sci. Technol. 2021:** symmetries become visible in the embedding layer of a classifier, with examples including SO(n) and U(n). [R] — [arXiv:2003.13679](https://arxiv.org/abs/2003.13679)
- **Chen, He, Lal, Majumder, "Machine learning Lie structures & applications to physics," Phys. Lett. B 2021:** ML on Lie algebra and representation data. [ID surfaced in search; title/authors recalled, R] — [arXiv:2011.00871](https://arxiv.org/abs/2011.00871)
- **Further symmetry-discovery methods, all [R]:**
  - Dehmamy et al., L-conv, NeurIPS 2021 — [arXiv:2109.07103](https://arxiv.org/abs/2109.07103)
  - Yang et al., LaLiGAN latent symmetry discovery, ICML 2024 — [arXiv:2310.00105](https://arxiv.org/abs/2310.00105)
  - Benton et al., Augerino — [arXiv:2010.11882](https://arxiv.org/abs/2010.11882)
  - Moskalev et al., LieGG — [arXiv:2210.04345](https://arxiv.org/abs/2210.04345)
  - Forestano et al., sparse Lie group representations — [arXiv:2302.05383](https://arxiv.org/abs/2302.05383)
- **ML on finite algebraic structure:** He & Kim, "Learning Algebraic Structures: Preliminary Investigations" (May 2019), uses SVMs and NNs to tell simple groups apart from Cayley tables and to match addition and multiplication tables of finite rings [V] — [arXiv:1905.02263](https://arxiv.org/abs/1905.02263). "Learning to be Simple" (Dec 2023) uses ML on 2-generated subgroups of symmetric groups to find a conjecture about generators of finite simple groups, which the authors then prove [V] — [arXiv:2312.05299](https://arxiv.org/abs/2312.05299).

### Inferences
- The Forestano pipeline (generators plus closure loss, then structure constants) is directly reusable for the PoC's second stage. Once a candidate C or H multiplication is found, the PoC can learn its automorphism or norm-preserving group: SO(2) for C, SO(3)/Spin(3)=SU(2) for H, G2 for O. That "rediscovers the rotation property" in a way that has precedent.
- None of these works searches over **bilinear products** (rank-3 structure tensors). They search over **linear actions** (matrices) that preserve a given invariant or label. The PoC inverts the direction: it constructs the product, and the symmetry follows.

### Gaps
- I did not confirm whether any symmetry-discovery paper starts from a quadratic form or norm and recovers the composition-algebra structure (Hurwitz) rather than only O(n).
- I did not confirm whether Forestano et al.'s G2 derivation uses octonion multiplication explicitly as input. The likely input is the G2-invariant 3-form, but this is unverified.

---

## Q3. AI for mathematical discovery (FunSearch, AlphaEvolve, AlphaProof/AlphaGeometry, Ramanujan Machine, Davies et al., PatternBoost, LLM conjecturing, Lean + LLM 2024–2026)

### Takeaway
The 2023–2026 state of the art is LLM-guided program and construction search (FunSearch to AlphaEvolve), plus RL or agentic formal proving in Lean 4, where several systems reached IMO gold level in 2025. These systems optimize **scored constructions** or prove **given statements**. None reported targets "invent a number system from axioms," though AlphaEvolve-style search with an algebraic verifier is the obvious engine for one. AlphaTensor and AlphaEvolve's matrix-multiplication work is the closest methodological neighbor: it searches over decompositions of **bilinear maps** (structure tensors).

### Cited Findings
- **Georgiev, Gómez-Serrano, Tao, Wagner, "Mathematical exploration and discovery at scale" (arXiv 3 Nov 2025, v3 22 Dec 2025, 81 pp):** AlphaEvolve was run on 67 problems in analysis, combinatorics, geometry and number theory. It rediscovered the best known solutions in most cases and improved several. Quanta reports small improvements on 23 problems and "no single world-beating breakthrough." Tao cautions that the conjectured optimizers are not proved optimal. The collaboration began in January 2025. [V] — [arXiv:2511.02864](https://arxiv.org/abs/2511.02864); [problem repo](https://github.com/google-deepmind/alphaevolve_repository_of_problems); [Quanta, Apr 2026](https://www.quantamagazine.org/the-ai-revolution-in-math-has-arrived-20260410/)
- **AlphaEvolve white paper (Novikov et al., May/June 2025):** an evolutionary coding agent using Gemini. Results include a 4x4 complex-matrix multiplication with 48 scalar multiplications. [R] — [arXiv:2506.13131](https://arxiv.org/abs/2506.13131)
- **FunSearch, Romera-Paredes et al., Nature 2023 (Dec 2023):** an LLM plus evaluator evolves programs, with new cap-set constructions and bin-packing heuristics. [R] — [Nature s41586-023-06924-6](https://www.nature.com/articles/s41586-023-06924-6)
- **AlphaTensor, Fawzi et al., Nature 2022:** RL search over low-rank decompositions of the matrix-multiplication tensor, i.e. a bilinear map. [R] — [Nature s41586-022-05172-4](https://www.nature.com/articles/s41586-022-05172-4). A non-ML competitor is Kauers & Moosbauer's flip graphs [R] — [arXiv:2212.01175](https://arxiv.org/abs/2212.01175).
- **Davies et al., "Advancing mathematics by guiding human intuition with AI," Nature 600 (2021):** supervised learning plus attribution pointed mathematicians to knot-invariant and Kazhdan–Lusztig conjectures. [R] — [Nature s41586-021-04086-x](https://www.nature.com/articles/s41586-021-04086-x)
- **Ramanujan Machine, Raayoni et al., Nature 2021:** algorithmic conjecturing of continued-fraction formulas for constants. [R] — [arXiv:1907.00205](https://arxiv.org/abs/1907.00205)
- **PatternBoost (Charton, Ellenberg, Wagner, Williamson, Nov 2024):** alternates a transformer with local search for extremal combinatorics. [R] — [arXiv:2411.00566](https://arxiv.org/abs/2411.00566). Its precursor is Wagner, "Constructions in combinatorics via neural networks" [R] — [arXiv:2104.14516](https://arxiv.org/abs/2104.14516).
- **AlphaGeometry (Trinh et al., Nature 2024)** [R] — [Nature s41586-023-06747-5](https://www.nature.com/articles/s41586-023-06747-5)
- **AlphaProof (Hubert et al., Nature, Nov 2025):** an AlphaZero-style RL agent trained on millions of auto-formalized problems. It solved 3 of the 5 non-geometry problems at IMO 2024, including the hardest one. [V] — [Google Research pub page](https://research.google/pubs/olympiad-level-formal-mathematical-reasoning-with-reinforcement-learning/); [Nature Asia press release](https://www.natureasia.com/en/info/press-releases/detail/9147)
- **Aristotle (Harmonic, Oct 2025):** gold-equivalent at IMO 2025, with Lean 4-verified solutions to 5 of 6 problems. [V] — [arXiv:2510.01346](https://arxiv.org/abs/2510.01346)
- **Seed-Prover (ByteDance, Jul 2025):** proves 5 of 6 IMO 2025 problems and saturates MiniF2F. It generates whole proofs and refines them iteratively with Lean feedback. [V] — [arXiv:2507.23726](https://arxiv.org/abs/2507.23726)
- **AlphaProof Nexus (Google DeepMind, May 2026):** an agent framework that combines frontier LLMs, the Lean compiler, and AlphaProof as a proof tool. [V from snippet only] — [arXiv:2605.22763](https://arxiv.org/abs/2605.22763)
- **2026 benchmark for discovery-type reasoning with automatic verification.** The paper notes that Knuth used Claude Opus 4.6 to get a closed-form Hamiltonian-cycle decomposition of a Cayley digraph. [V via snippet] — [arXiv:2603.15617 (Mar 2026)](https://arxiv.org/abs/2603.15617). Knuth's own note, "Claude's Cycles," is [R] — [Stanford PDF](https://www-cs-faculty.stanford.edu/~knuth/papers/claude-cycles.pdf).
- **2026 LLM conjecture-generation agents** (titles seen in search, contents not read): MECA, "Mechanism-Centered Agent for Constructing Well-Specified and Valuable Mathematical Conjectures" [V title] — [arXiv:2607.27709](https://arxiv.org/abs/2607.27709); "LLM Framework for Discovering Major Mathematical Conjectures" [V title] — [arXiv:2607.28632](https://arxiv.org/abs/2607.28632).

### Inferences
- An AlphaEvolve or FunSearch-style loop fits the PoC well. The LLM proposes structure-constant tensors or Python constructors, and an exact or numerical verifier scores them on the axioms (associativity residual, commutativity, unit, zero-divisor or norm defect). Open re-implementations such as OpenEvolve [R, not verified] could be reused.
- AlphaTensor shows that searching over rank-3 tensors (bilinear maps) is tractable with RL. The PoC's search space, structure constants c_ij^k of a bilinear product on R^n, is the same kind of object.
- Lean 4 with Mathlib can serve as the final certifier, for example proving the discovered algebra isomorphic to `Complex` or `Quaternion`. Mathlib has `Complex`, `Quaternion`/`QuaternionAlgebra`, and `CliffordAlgebra` [R].

### Gaps
- I found no 2024–2026 FunSearch/AlphaEvolve/LLM paper whose target is an algebraic structure (number system) defined only by axioms.
- I did not verify the OpenEvolve/ShinkaEvolve open-source clones or the details of AlphaEvolve's public availability in 2026.

---

## Q4. Symbolic regression and "AI physicist" systems; discovering conservation laws

### Takeaway
Equation-discovery systems recover laws **within** a given numeric framework: R-valued variables, standard operators. They recover laws, conservation laws, and state-variable counts, but they assume the number system. They supply reusable machinery for the "interpretation" stage, for example symbolically recovering cos/sin rotation formulas from a learned product.

### Cited Findings
- **AI Poincaré (Liu & Tegmark, PRL 126, 180604, 2021):** automatically finds the number of conserved quantities from trajectory data of unknown dynamical systems, tested on five Hamiltonian systems. [V] — [arXiv:2011.04698](https://arxiv.org/abs/2011.04698). **AI Poincaré 2.0 (PRE 106, 045307, 2022):** finds conservation laws from differential equations, numerically and symbolically, with functional independence ensured. [V] — [arXiv:2203.12610](https://arxiv.org/abs/2203.12610)
- **AI Feynman (Udrescu & Tegmark, Sci. Adv. 2020)** [R] — [arXiv:1905.11481](https://arxiv.org/abs/1905.11481). **AI Feynman 2.0** [R] — [arXiv:2006.10782](https://arxiv.org/abs/2006.10782)
- **PySR / SymbolicRegression.jl (Cranmer 2023)** [R] — [arXiv:2305.01582](https://arxiv.org/abs/2305.01582)
- **AI Descartes (Cornelio et al., Nat. Commun. 2023):** symbolic regression combined with logical derivability from background axioms. [R] — [arXiv:2109.01634](https://arxiv.org/abs/2109.01634). **AI-Hilbert (Cory-Wright et al., 2024):** polynomial optimization combining data and background theory. [R] — [arXiv:2308.09474](https://arxiv.org/abs/2308.09474)
- **"Toward an AI Physicist for Unsupervised Learning" (Wu & Tegmark 2019)** [R] — [arXiv:1810.10525](https://arxiv.org/abs/1810.10525)
- **Schmidt & Lipson, "Distilling free-form natural laws from experimental data," Science 2009** [R] — [doi:10.1126/science.1165893](https://doi.org/10.1126/science.1165893). **SINDy (Brunton et al. 2016)** [R] — [arXiv:1509.03580](https://arxiv.org/abs/1509.03580). **LLM-SR (Shojaee et al. 2024)** [R] — [arXiv:2404.18400](https://arxiv.org/abs/2404.18400)
- **SciNet (Iten et al., PRL 2020):** finds minimal latent representations, for example heliocentric angles from Earth-based observations. [R] — [arXiv:1807.10300](https://arxiv.org/abs/1807.10300)

### Inferences
- These are the methods to reuse for the "rotation property" readout. After finding the C-structure, the PoC can fit the map (theta, z) -> e^{i theta} z with PySR, or show that multiplying by unit-norm elements preserves the norm. That is a conservation-law check in the AI Poincaré sense.
- AI Descartes and AI-Hilbert are the closest in spirit: they combine axioms or background knowledge with data. Their axioms are physical laws, not algebraic structure axioms.

### Gaps
- I found no symbolic-regression or AI-physicist paper that discovers a number system, such as needing complex numbers to describe 2D rotations or oscillations.

---

## Q5. Learning intrinsic dimension, emergent geometry, and group representations without assuming a space

### Takeaway
Tools exist to estimate intrinsic dimension from raw data. Chen & Lipson 2022 recovered state-variable counts, getting about 4.7 for a double pendulum whose true value is 4. Networks are known to develop circular or Fourier (SO(2)/U(1)-like) representations spontaneously, as in grokked modular arithmetic and group-operation circuits. Learning irreducible representations of commutative Lie groups (SO(2)) from image pairs dates to 2014. These works show emergent SO(2) geometry inside networks, but they never name it as the algebra C.

### Cited Findings
- **Chen, Huang, Raghupathi, Chandratreya, Du, Lipson, Nature Comput. Sci. 2, 433–442 (Jul 2022):** recovers the intrinsic dimension and candidate state variables from video. A double pendulum (4 true variables) gave about 4.7. The variable count was stable across restarts, but the specific variables differed. [V] — [arXiv:2112.10755](https://arxiv.org/abs/2112.10755); [Nature](https://www.nature.com/articles/s43588-022-00281-6); [Columbia news](https://www.engineering.columbia.edu/news/lipson-chen-ai-alternative-physics)
- **Cohen & Welling, "Learning the Irreducible Representations of Commutative Lie Groups," ICML 2014:** learns SO(2)-type (toroidal) representations from transformed image pairs. [R] — [arXiv:1402.4437](https://arxiv.org/abs/1402.4437)
- **Higgins et al., "Towards a Definition of Disentangled Representations" (2018):** a group-theoretic definition of disentanglement. [R] — [arXiv:1812.02230](https://arxiv.org/abs/1812.02230)
- **Nanda et al., "Progress measures for grokking via mechanistic interpretability" (ICLR 2023):** networks learn modular addition through Fourier features and rotation (cos/sin) composition. [R] — [arXiv:2301.05217](https://arxiv.org/abs/2301.05217). **Chughtai et al., "A Toy Model of Universality" (ICML 2023):** networks learn group operations through group representations. [R] — [arXiv:2302.03025](https://arxiv.org/abs/2302.03025)
- **Intrinsic-dimension estimators:** TwoNN (Facco et al., Sci. Rep. 2017) [R] — [arXiv:1803.06992](https://arxiv.org/abs/1803.06992); Ansuini et al., "Intrinsic dimension of data representations in deep neural networks" (NeurIPS 2019) [R] — [arXiv:1905.12784](https://arxiv.org/abs/1905.12784)

### Inferences
- The grokking and modular-arithmetic results are the strongest evidence that "the complex-multiplication/rotation structure emerges" when a model must represent a cyclic composition law. A PoC variant could show that a network trained only on composition data discovers a 2D representation that multiplies like C.
- Chen & Lipson's intrinsic-dimension step could serve as a "dimension emergence" front end that chooses n before the algebra search. This matters if the project's later goal is to let the dimension emerge rather than fixing R^n.

### Gaps
- I found no work that connects learned SO(2) representations back to an explicit algebra isomorphic to C via structure constants.

---

## Q6. Explicit computational search over Cayley–Dickson / Clifford / hypercomplex algebra space; GP and evolutionary search for algebraic structure

### Takeaway
The closest ML work is **Parameterized Hypercomplex Multiplication (PHM)**. It *learns* the multiplication rule of an n-dimensional hypercomplex algebra from data as a sum of Kronecker products, so it does learn something like structure constants. But it imposes no algebraic axioms, and no paper analyzes whether the learned rule is isomorphic to C or H. Clifford/geometric-algebra neural networks fix the algebra a priori. I found **no** genetic-programming or evolutionary search over algebra multiplication tables.

### Cited Findings
- **PHM (Zhang, Tay et al., ICLR 2021 spotlight):** treats the dimension n as a hyperparameter. The weight is W = sum_i A_i ⊗ B_i, where the learned A_i "capture the multiplication rules," so the algebra is inferred during training. It uses about 1/n of the parameters, and n=1 recovers an ordinary FC layer. Gains are reported on LSTM and Transformer NLP tasks. [V] — [arXiv:2102.08597](https://arxiv.org/abs/2102.08597)
- **PHC/PHNNs (Grassucci et al., IEEE TNNLS):** parameterized hypercomplex convolutions that learn the convolution rule across 1D to nD. [V] — [arXiv:2110.04176](https://arxiv.org/abs/2110.04176)
- **Hypercomplex-valued extreme learning machines (general framework).** [V title] — [arXiv:2101.06166](https://arxiv.org/abs/2101.06166)
- **Quaternion NNs use fixed algebras.** A 2021 comparison reports that metaheuristics such as GAs can train QNN weights, which is search over weights, not over the algebra. [V] — [AFIT, A Comparison of Quaternion NN Backprop Algorithms](https://scholar.afit.edu/cgi/viewcontent.cgi?article=2303&context=facpub). Quaternion RNNs (Parcollet et al.) [V] — [arXiv:1806.04418](https://arxiv.org/abs/1806.04418)
- **Clifford/GA networks, fixed algebra, reusable code:** Brandstetter et al., "Clifford Neural Layers for PDE Modeling" (ICLR 2023) [R] — [arXiv:2209.04934](https://arxiv.org/abs/2209.04934); Ruhe et al., "Clifford Group Equivariant Neural Networks" (NeurIPS 2023) [R] — [arXiv:2305.11141](https://arxiv.org/abs/2305.11141); Brehmer et al., "Geometric Algebra Transformer" [R] — [arXiv:2305.18415](https://arxiv.org/abs/2305.18415)
- **Combinatorics of Cayley–Dickson tables (constructive, not search):** a basis product is ±e_{i XOR j}, with sign "twist" tables. [V] — [Cayley-Dickson Algebras and Finite Geometry, arXiv:1405.6888](https://arxiv.org/abs/1405.6888); [Properties of Cayley-Dickson algebras, arXiv:1402.0206](https://arxiv.org/abs/1402.0206). A 2026 Zenodo preprint on "signed-XOR structural constants" for Clifford and Cayley–Dickson multiplication is non-peer-reviewed and low-weight. [V] — [zenodo 20575660](https://zenodo.org/records/20575660)

### Inferences
- PHM is the nearest existing code to "learn structure constants on R^n." The PoC differs in two ways. It (i) adds axiom losses or constraints (associativity, commutativity, unit, multiplicative norm), and (ii) post-hoc canonicalizes up to GL(n) to identify the algebra. A natural first experiment is to train PHM-style A_i under axiom penalties for n=2 and n=4, then check isomorphism with C and H.
- The XOR/twist parameterization of Cayley–Dickson and Clifford tables gives a **discrete** search space: sign assignments on e_i e_j = ±e_{i⊕j}. That space suits SAT/Mace4-style or GP search, and it is a clean bridge between the finite-model-finding world of Q1 and the real-algebra target.

### Gaps
- I found no GP, evolutionary or SAT search paper that enumerates sign tables to recover the quaternion, octonion or Clifford signatures. Only about 2 searches were run on this, so a dedicated search (Google Scholar: "evolutionary" + "hypercomplex algebra" / "Clifford signature search") is still needed.
- I did not check whether anyone has analyzed the learned PHM A_i matrices for isomorphism to known algebras.

---

## Q7. Gap analysis: what the planned PoC adds, and what it can reuse

### Takeaway
Each component exists separately: finite-algebra automated classification, NN symmetry/Lie-algebra discovery up to G2/F4/E6, learned hypercomplex multiplication (PHM), LLM-evolutionary construction search, and Lean certification. **No found work closes the loop** of axioms → search over real structure constants → identification up to isomorphism → emergent geometric meaning (SO(2) for C, SO(3)/SU(2) for H) → extension up the Cayley–Dickson/Clifford tower. The PoC's honest novelty is that end-to-end, axiom-driven, interpretable rediscovery pipeline over R, not the mathematics, which Frobenius and Hurwitz already settled.

### Cited Findings (basis for the gap claims)
- Finite-algebra classification is automated but limited to finite carriers. [V] — [Colton et al. 2004](https://www.inf.ed.ac.uk/publications/report/0371.html); [Vampire/ETP](https://arxiv.org/abs/2508.15856)
- Symmetry discovery assumes a linear action and recovers Lie algebras, including the octonion-related G2. [V] — [arXiv:2307.04891](https://arxiv.org/abs/2307.04891); [arXiv:2301.05638](https://arxiv.org/abs/2301.05638); [arXiv:2302.00236](https://arxiv.org/abs/2302.00236)
- Learned multiplication rules exist (PHM), but with no axioms and no identification step. [V] — [arXiv:2102.08597](https://arxiv.org/abs/2102.08597)
- 2D real algebras are fully classified by hand and can serve as ground truth. [V] — [arXiv:1705.01237](https://arxiv.org/abs/1705.01237)
- AlphaEvolve-class search rediscovers and slightly improves known constructions when given a scorer. [V] — [arXiv:2511.02864](https://arxiv.org/abs/2511.02864)

### Inferences: what the PoC would add
1. **Axiom → continuous search → isomorphism class over R.** Treat the constraints as a loss or a constraint system over c_ij^k in R^{n^3}. Solve with gradient descent, SMT-NRA or Gröbner bases, then quotient by GL(n) (for example by computing invariants: the trace form, the minimal polynomial of a generic element, the dimension of the automorphism group). Show that n=2 with {comm, assoc, unital, no zero divisors} always yields C, and that n=3 yields nothing, which rediscovers Frobenius computationally. n=4 without commutativity yields H, and n=8 without associativity but with a multiplicative norm yields O.
2. **Emergent geometry readout.** Learn the norm-preserving or automorphism group of the found algebra with Forestano/LieGAN tooling. Then show that unit elements act as SO(2) rotations (C) and that unit quaternions double-cover SO(3) via x ↦ qxq̄. Prior symmetry work starts from the group. The PoC derives the group from the algebra.
3. **Negative results as discoveries.** Show the impossibility in dimension 3 (no 3D real division algebra) and the loss of properties at each Cayley–Dickson step (ordering, commutativity, associativity, then division at dimension 16 with zero divisors). Nothing found reports an automated system "noticing" these barriers.
4. **Certified output.** A Lean 4/Mathlib proof that the discovered algebra ≅ `Complex` / `Quaternion`, in the style of ETP's human-plus-ATP-plus-Lean verification.
5. **Optional dimension emergence.** Use intrinsic-dimension estimation (Chen & Lipson; TwoNN) on composition data instead of fixing n.

### Reusable tools and code
| Need | Tool | Status |
|---|---|---|
| Discrete sign-table / finite search | Mace4/Prover9, Vampire finite model builder, CaDiCaL, GAP | [V] Vampire/CaDiCaL ([arXiv:2508.15856](https://arxiv.org/abs/2508.15856)); Mace4 [R] ([prover9 site](https://www.cs.unm.edu/~mccune/prover9/)) |
| Nonlinear real constraint solving | Z3 (nlsat), cvc5, SymPy/Singular Gröbner bases | [R] |
| Gradient search on structure constants | PyTorch/JAX; PHM layer as a template | [V] [arXiv:2102.08597](https://arxiv.org/abs/2102.08597) |
| Symmetry/Lie-algebra readout | LieGAN code (github.com/Rose-STL-Lab/LieGAN); Forestano et al. methods | [V] [arXiv:2302.00236](https://arxiv.org/abs/2302.00236) |
| Symbolic readout of rotation law | PySR, AI Feynman | [R] [arXiv:2305.01582](https://arxiv.org/abs/2305.01582) |
| Ground-truth classification (n=2) | Bekbaev lists | [V] [arXiv:1705.01237](https://arxiv.org/abs/1705.01237) |
| Clifford/GA computation | Python `clifford`, `kingdon`, `galgebra`; CGENN/GATr code | [R] |
| LLM-evolutionary proposer | AlphaEvolve (if accessible), FunSearch code, open clones (OpenEvolve) | [R] |
| Formal certification | Lean 4 + Mathlib (`Complex`, `Quaternion`, `CliffordAlgebra`) | [R] |

### Gaps
- Mathlib coverage of the Frobenius theorem or the Hurwitz composition-algebra theorem was not verified.
- Not verified: whether "Toward an AI Physicist" or AI Descartes-style systems were ever asked to invent number systems.
- Not verified this session: how open AlphaEvolve and its 2026 clones are.
- To reduce the risk of a missed close match, search Google Scholar for: "automated discovery" "division algebra"; "learning structure constants" "algebra"; "SMT" "Frobenius theorem"; "genetic programming" "quaternion multiplication table"; and Colton's later theory-formation systems (e.g., HR3). I did not run these queries.
