# Prospective Full-Manuscript Lean 4 Certification Plan (`P025` / `S037`)

This document defines the prospective formalization target for *Exact Stabilizer Extent and Multiplicativity of Single-Marked Multi-Controlled Phase States, Overlapping $\mathrm{CCZ}$ Stars, and Period-$3$ Resource States*. **Formal coverage is currently zero.** Nothing in this repository is Lean-verified or externally human peer-reviewed; ordinary $\mathrm{BPP}$ versus $\mathrm{BQP}$ remains strictly open. This plan is a C1-first scope specification for PaperMill story `S037`.

## 1. Theorem-to-Target Map

1. **Lemma 1 ($\mathbb{Z}_4$-quadratic Gauss-sum rank and classification):**
   - Formalize affine-subspace stabilizer rays over $\mathbb{F}_2^n$ (fixed unit representative per ray) with $\mathbb{Z}_4$-valued quadratic phase functions $q(y) = \sum_a L_a y_a + 2\sum_{a<b} Q_{ab} y_a y_b \pmod 4$.
   - Prove the exact difference identity $q(y\oplus h)-q(y) \equiv q(h) + 2(Mh)\cdot y \pmod 4$ with $M = Q + \operatorname{diag}(L \bmod 2)$, the character-sum dichotomy $|\mu|^2 \in \{0, 2^{-\operatorname{rank}_{\mathbb{F}_2}(M)}\}$, and the rank-$0$ and rank-$1$ classifications ($\mu \in \{0, 1\}$ and $\mu \in \{0, (1\pm i)/2\}$).
2. **Theorem 1 ($\xi(|\psi_k\rangle) = (1 + 2^{1-k/2})^2$ for all $k \ge 4$):**
   - Formalize the convex duality inequality $\xi(\psi) \ge |\langle \omega | \psi \rangle|^2 / F_0(\omega)$ for any nonzero vector $\omega \neq 0$ (so $F_0(\omega) > 0$).
   - Formalize both the $2$-term primal decomposition $|\psi_k\rangle = |+^k\rangle - 2^{1-k/2}|0^k\rangle$ and dual feasibility $F_0(\omega_k) = 1$ for $|\omega_k\rangle = (|+^k\rangle - |0^k\rangle)/(1 - 2^{-k/2})$ across all $k \ge 4$ via Lemma 1.
3. **Theorem 2 (Mixed-family multiplicativity via stabilizer-aligned dual witnesses):**
   - Formalize or pin the exact import of Bravyi et al. (2019, Section 6, Lemma 11, Corollary 4, Theorem 5, and Corollary 1) establishing alignment for any vector satisfying $F_0(\omega) = 1$ and $\|\omega\|^2 \le 4$ (equivalently $F_0(\hat{\omega}) \ge 1/4$) and $F_0(\bigotimes_i \hat{\omega}_i) = \prod_i F_0(\hat{\omega}_i)$.
   - Also formalize the self-contained $j \in \{1, 2\} \cap [1, m]$ $3$-design proof for $F_0(\omega) = 1$ and $\|\omega\|^2 \le 2\sqrt{2}$ directly over $\mathrm{Stab}_1$ ($6$ rays) and $\mathrm{Stab}_2$ ($60$ rays).
   - Verify $\|\omega\|^2 \le 8/3 < 2\sqrt{2} < 4$ for all five resource families.
4. **Theorem 3 (Pure-real $8$-term $\mathrm{CCZ}$ expansion, overlapping stars, and rank-sensitive slicing):**
   - Prove our explicit pointwise $8$-term Boolean-polynomial identity on $\mathbb{F}_2^3$ (expanding the orbit average of Bravyi et al. 2019, eqs. 107–108), uniqueness of the $8$ pure-real maximizers over all $512$ diagonal $\mathbb{Z}_4$ states, $2$-shared-wire Clifford + stabilizer-ancilla invariance, and exact $\xi(|\Psi_k\rangle) = 2$ for all $k \ge 2$ via $\operatorname{rank}_{\mathbb{F}_2}(M_0) + \operatorname{rank}_{\mathbb{F}_2}(M_0 + B) \ge 2k$.
   - Formalize the rank-sensitive decomposition bound $\xi(|P_3\rangle) \le 2^s(16/9)^g$ ($s = \operatorname{rank}_{\mathbb{F}_2} L$) and the almost-sure boundedness $|X| \le 2^{s/2}(4/3)^g$ and Hoeffding sample complexity for stabilizer overlaps $A = \langle \chi | P_3 \rangle$ with $\varepsilon > 0, 0 < \delta < 1$.
5. **Theorem 4 (Exact $\xi(|G_2\rangle) = 25/18$, period-$3$ equatorial extent, and planar Fisher–Kasteleyn $S$-join conversion):**
   - Formalize the derivation of $|G_2\rangle$, $F_0(|G_2\rangle) = 121/128$, the $8$-term primal decomposition, and dual feasibility $F_0(w) = 1$, proving $\xi(|G_2\rangle) = 25/18$.
   - Formalize the exact algebraic identity $|\alpha|+|\beta| = (\sqrt{2}+\sqrt{3}-1)/2 = \cos(\pi/24)/\cos(\pi/8)$ and dual witness $\omega_R$ ($\xi(|R\rangle^{\otimes f}) < \xi(|T\rangle)^f$ for $f \ge 1$).
   - Formalize the exact real-field ($h_v \in \mathbb{R}$) spin-variable Ising $S$-join identity, vanishing of $Z_S(G, K)$ whenever any connected component has odd intersection with $S$, forest $S$-join existence, exact unrestricted and parity-admissible even-subset coefficient masses $M_{\mathrm{FK}}(G,b)$ and $M_{\mathrm{even}}(G,b)$, separating the combinatorial planar Kasteleyn–Fisher dimer-gadget correspondence and reference-Pfaffian sign normalization ($\mathrm{Pf}(A(0)) = \pm 1$).

## 2. First Falsifier & Stop Conditions

- First falsifier: any $\mathbb{Z}_4$-quadratic phase pattern violating Lemma 1 or Theorem 1/3/4 dual feasibility, any failure of the $3$-design moment identity on $\mathrm{Stab}_1/\mathrm{Stab}_2$, any missing rank/normalization hypothesis in Theorem 3(4) or component-parity/sign factor in Theorem 4(3), or any mismatch with Bravyi et al. Theorem 5 / Lemma 11 / Corollary 4 hypotheses.
- Allowed axioms: standard Lean 4 / Mathlib axioms (`propext`, `Classical.choice`, `Quot.sound`) only; zero `sorry`/`admit`.
- Execution status: QUEUED (C1 first, unranked in PaperMill); no compiler job is dispatched from manuscript preparation.
