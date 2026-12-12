# Prospective Full-Manuscript Lean 4 Certification Plan (`P025` / `S037`)

This document defines the prospective formalization target for *Exact Stabilizer Extent and Multiplicativity of Single-Marked Multi-Controlled Phase States, Overlapping $\mathrm{CCZ}$ Stars, and Period-$3$ Resource States*. **Formal coverage is currently zero.** Nothing in this repository is Lean-verified; this plan is a C1-first scope specification for PaperMill story `S037`.

## 1. Theorem-to-Target Map

1. **Lemma 1 ($\mathbb{Z}_4$-quadratic Gauss-sum rank and classification):**
   - Formalize affine-subspace stabilizer states over $\mathbb{F}_2^n$ with $\mathbb{Z}_4$-valued quadratic phase functions $q(y) = \sum_a L_a y_a + 2\sum_{a<b} Q_{ab} y_a y_b \pmod 4$.
   - Prove the exact difference identity $q(y\oplus h)-q(y) \equiv q(h) + 2(Mh)\cdot y \pmod 4$ with $M = Q + \operatorname{diag}(L \bmod 2)$, the character-sum dichotomy $|\mu|^2 \in \{0, 2^{-\operatorname{rank}_{\mathbb{F}_2}(M)}\}$, and the rank-$0$ and rank-$1$ classifications ($\mu \in \{0, 1\}$ and $\mu \in \{0, (1\pm i)/2\}$).
2. **Theorem 1 ($\xi(|\psi_k\rangle) = (1 + 2^{1-k/2})^2$ for all $k \ge 4$):**
   - Formalize the convex duality inequality $\xi(\psi) \ge |\langle \omega | \psi \rangle|^2 / F_0(\omega)$ for finite-dimensional stabilizer states.
   - Formalize both the $2$-term primal decomposition $|\psi_k\rangle = |+^k\rangle - 2^{1-k/2}|0^k\rangle$ and dual feasibility $F_0(\omega_k) = 1$ for $|\omega_k\rangle = (|+^k\rangle - |0^k\rangle)/(1 - 2^{-k/2})$ across all $k \ge 4$ via Lemma 1.
3. **Theorem 2 (Universal norm criterion $\|\omega\|^2 \le 2\sqrt{2}$ and mixed-family multiplicativity):**
   - Formalize the finite $3$-design moment identities for $\mathrm{Stab}_1$ ($6$ states) and $\mathrm{Stab}_2$ ($60$ states) directly (avoiding external representation-theory imports), yielding $F_1(\omega) \le F_0(\omega)$ and $F_2(\omega) \le F_0(\omega)$.
   - Formalize the $j \ge 3$ bound $F_j(\omega) \le 2^{-3/2}\|\omega\|^2 \le 1$, and either formalize or pin the exact import of Bravyi et al. (2019, Section 6, Theorem 5) connecting stabilizer alignment to $F_0(\bigotimes_i \hat{\omega}_i) = \prod_i F_0(\hat{\omega}_i)$.
   - Verify the norm inequality $\|\omega\|^2 \le 2\sqrt{2}$ for all five resource families.
4. **Theorem 3 (Pure-real $8$-term $\mathrm{CCZ}$ identity, overlapping stars, and slice-plus-$\mathrm{CCZ}$ bound):**
   - Prove the pointwise $8$-term identity on $\mathbb{F}_2^3$, $2$-shared-wire Clifford equivalence, and exact $\xi(|\Psi_k\rangle) = 2$ for all $k \ge 2$ via $\operatorname{rank}_{\mathbb{F}_2}(M_0) + \operatorname{rank}_{\mathbb{F}_2}(M_0 + B) \ge 2k$.
   - Formalize the $\xi(|P_3\rangle) \le 2^r(16/9)^g$ decomposition bound and the Hoeffding sample-complexity / $O(d^3)$ arithmetic cost theorem for `Alg Slice-CCZ`.
5. **Theorem 4 (Exact $\xi(|G_2\rangle) = 25/18$, period-$3$ equatorial extent, and planar Fisher–Kasteleyn $S$-join conversion):**
   - Formalize the $8$-term primal decomposition and dual feasibility $F_0(w) = 1$ for $|G_2\rangle$, proving $\xi(|G_2\rangle) = 25/18$.
   - Formalize the exact algebraic identity $|\alpha|+|\beta| = (\sqrt{2}+\sqrt{3}-1)/2 = \cos(\pi/24)/\cos(\pi/8)$ and dual witness $\omega_R$.
   - Formalize the spin-variable Ising $S$-join identity and the magnetic-field mass formula $M_{\mathrm{FK}}(G,b) = (\sqrt{3/2})^{f_{\mathrm{odd}}}((1+\sqrt{3})/2)^{f_{\mathrm{even}}}$, separating the combinatorial planar Kasteleyn–Fisher Pfaffian theorem (imported or separately formalized).

## 2. First Falsifier & Stop Conditions

- First falsifier: any $\mathbb{Z}_4$-quadratic phase pattern violating Lemma 1 or Theorem 1/3/4 dual feasibility, any failure of the $3$-design moment identity on $\mathrm{Stab}_1/\mathrm{Stab}_2$, any missing normalization constant in Theorem 3(4) or Theorem 4(3), or any mismatch with Bravyi et al. Theorem 5 hypotheses.
- Allowed axioms: standard Lean 4 / Mathlib axioms (`propext`, `Classical.choice`, `Quot.sound`) only; zero `sorry`/`admit`.
- Execution status: QUEUED (C1 first, unranked in PaperMill); no compiler job is dispatched from manuscript preparation.
