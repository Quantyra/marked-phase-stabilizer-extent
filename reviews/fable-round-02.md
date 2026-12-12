# Round-02 review — marked-phase-stabilizer-extent — lens: PROOFS AND QUANTIFIERS (fable)

Snapshot reviewed: commit `7f2ecaf72be30d6ee498889b2f76fe6bc9788599`, read-only. Nothing was executed, edited, searched or delegated.

## Verdict: GO-WITH-NOTES

I found zero BLOCKER, zero MAJOR and zero MINOR defects. Every Round-01 item in the brief is present and mathematically correct in the snapshot. The notes below are optional polish and scope disclosures; none affects a theorem statement or proof.

## Findings

1. **NOTE — Partial-contraction fact is asserted, not proved or cited (Section 1, ancilla invariance).** The new proof rests on "$(I\otimes\langle\phi_0|)|\Phi\rangle$ is zero or proportional to a stabilizer state of norm at most 1". This is standard and true, and the surrounding logic is complete. A half-sentence justification (write $\phi_0=C|0^m\rangle$; projecting a stabilizer state onto computational-basis outcomes gives a subnormalized stabilizer state) would make it self-contained.

2. **NOTE — External theorem numbering in Bravyi et al. not confirmable offline.** I could not confirm the numbers Lemma 11, Corollary 4, Theorem 5, Corollary 1, Proposition 1–2, Definition 5 and eqs. (107)–(108) without web access.
   - The content is sound: the $F_0\ge 1/4$ criterion follows from $F_j\le 2^{-j/2}\le 1/4$ for $j\ge 4$ plus the three-qubit alignment result.
   - Exposure is limited: all five families sit in the $\|\omega\|^2\le 8/3<2\sqrt2$ regime, where the manuscript's own elementary proof applies. The only imported step the results truly need is fidelity multiplicativity for aligned states (Theorem 5 / Corollary 1).

3. **NOTE — Two verifier checks are near-tautological.**
   - `psi_q == primal_q` (and the `psi5`/`primal5` analogue) compares two closed-form spellings of the same vector ($-t$ versus $t-2t$); it does not derive $|\psi_k\rangle$ by applying $X^{\otimes k}\mathrm{C}^{k-1}Z$.
   - Check 3d's 32-point loop compares $(-1)^{x_0B}$ with its own case split.
   - The substantive exact checks (dual inner product $1+2t$, witness norm $2/(1-t)$, the 16,933-pattern dual feasibility, and the 1,024-matrix rank audit) are genuine.

4. **NOTE — Cosmetic mismatches in `verify.py`.**
   - The final summary line prints `PASS (< 1e-12)` for the gadget checks, while the amplitude assertion is `< 1e-11`. The docstring, manuscript and README state both thresholds correctly.
   - The grid edge shuffle uses a second seed, `Random(1)`, which is not mentioned in the wrappers. The benchmark generator `rng_bench = Random(20261212)` is isolated as claimed.

5. **NOTE — Lean plan falsifier line omits Corollary 1.** Section 2 of `lean-certification-plan.md` lists "Theorem 5 / Lemma 11 / Corollary 4"; Section 1 item 3 of the same file lists all four. This is a trivial inconsistency.

### Round-01 resolution status

| Round-01 item | Status |
|---|---|
| Stabilizer-ancilla invariance proof via $(I\otimes\langle\phi_0|)|\Phi\rangle$ | Resolved; both directions are valid (see finding 1) |
| 12-pulse gate word, $J(s\tfrac{2\pi}{3})=R_z(s\tfrac{2\pi}{3})H$, PLUS/MINUS vectors, $p=|\langle 00|U|00\rangle|^2=|\mathcal Z(G,b)|^2/2^{12}$ | Resolved; the Remark after Theorem 4 matches `build_12j_planar_chart` |
| 16,384 draws, isolated seed 20261212, 0.0974 vs 0.0884, error 0.0090 < 0.03, "illustrated empirically" | Resolved in text and code; the numbers themselves were not re-run |
| $\sinh K_e\ne 0$ / $\cosh K_e\ne 0$ hypothesis | Resolved; stated in the proof and holds at $K_e=i\pi/4$ |
| "applying" CNOT fix | Resolved; the map direction is correct |
| Mirror-invariance note on the $2^{-60}$ shear | Resolved; $(2^{-60}r,\,c+r)$ has determinant $-2^{-60}<0$ and is labelled orientation-reversing |
| Corollary 1 and eqs. (107)–(108) attribution; Beverland et al. 2020 | Resolved in the abstract, Sections 1, 3, 4 and 5, the bibliography and `.zenodo.json` |
| Exact Fraction vectors ($k=4,6,8,10$), derived $k=5$ norm, `CCZ_8_REAL_QUADS` set equality, amplitude checks `< 1e-11` | Resolved; all present in `verify.py` (see finding 3) |
| "strictly open" and `SOURCE_DATE_EPOCH=1797033600` harmonized | Resolved; the phrase appears in the manuscript (abstract and Section 5), README, `CITATION.cff` (twice), `.zenodo.json` and the Lean plan. The epoch appears only in the README. |

## What I verified by hand

**Section 1**
- $\|\psi_k\|=1$; strict gap $(1+2t)(1-2t^2)-1=2t(1-t-2t^2)>0$ for $t\le 1/4$.
- Ancilla invariance: submultiplicativity gives $\le$; the contraction bound gives $F_0(\omega\otimes\phi_0)=F_0(\omega)$ and hence $\ge$.

**Lemma 1**
- Difference identity $q(y\oplus h)-q(y)\equiv q(h)+2(Mh)\cdot y \pmod 4$, including the $-2L_ah_ay_a\equiv+2L_ah_ay_a$ step.
- Character property on $\ker M$, giving $|\mu|^2\in\{0,2^{-r}\}$.
- Rank 0: $Q=0$ and $L$ even. Rank 1: $M=uu^\top$ via the even-rank property of alternating matrices; the identity $n\bmod 2\equiv n+2\binom n2\pmod 4$; the three sub-cases $\ell\notin\{0,u\}$, $\ell=0$, $\ell=u$.

**Theorem 1**
- $\langle\omega_k|P\rangle=1$, $\langle\omega_k|B\rangle=-1$, $\langle\omega_k|\psi_k\rangle=1+2t$.
- Case 1 bound $1/\sqrt2<3/4\le 1-t$.
- All four regimes of Case 2: the endpoint values $\mp(1-t)$; the expansion $S/(2D^2)+1/S-1/D$ with both endpoints equal to $\tfrac12-t+t^2<(1-t)^2$; the convex bound $\tfrac12+t\le 1-t\iff k\ge 4$. The regimes are exhaustive.
- Values $9/4$, $(1+2^{-3/2})^2$, $25/16$.
- Remark: reduction to $(u-4)^2+v^2\le 9\cdot 2^j$; count $1+4+32+512+16{,}384=16{,}933$; the equality cases are consistent ($j=2$: the single $\mu=-1/2$ pattern; $j=4$: $\mu=1$ plus 35 rank-2 patterns with $\mu=-1/2$).

**Theorem 2**
- Ratio $\binom{d+1}{2}/\binom{d+2}{3}=3/(d+2)$, giving $3/4>2^{-1/2}$ and $1/2=2^{-1}$.
- The chain $2^{-j/2}\|v\|^2\le\|v\|^2F_0(\tilde v)=\max_\phi|\langle\phi\otimes 0|U\omega\rangle|^2\le F_0(\omega)$.
- $j\ge 3$ bound $2^{-3/2}\cdot2\sqrt2=1$; the $m<3$ edge cases are handled by $\{1,2\}\cap[1,m]$.
- Sandwich argument for eq. (mixed-mult).
- All five witness norms: $2/(1-t)\le 8/3$, $16/9$, $2$, $16/9$, $4-2\sqrt2$; and $(8/3)^2=64/9<8$.

**Theorem 3**
- Eq. (ccz-8) at $(1,1,1)$, $(0,0,0)$, $(1,0,0)$, $(1,1,0)$, with the rest by permutation symmetry; agreement with `CCZ_8_REAL_QUADS`.
- Part 2: the CNOT basis map.
- Part 3: the cross term is even, so $M_1=M_0+B$; rank subadditivity; convexity bound $(1+2^{-k})/2\le 5/8<1/\sqrt2$ for $k\ge 2$, which correctly fails at $k=1$.
- Part 4: fiber normalization $2^{-d/2}=2^{-s/2}2^{-(d-s)/2}$; $L_{\mathrm{tot}}=2^{s/2}(4/3)^g$; unbiasedness; both Hoeffding sample counts; the $2^{d-h/2}$ prefactor.
- Remark arithmetic: $(16/9)^{54}\approx3.11\times10^{13}$, $4(16/9)^4\approx39.95$, $54\cdot7=378$; `mc_scale = 4·(4/3)^4·scale_60` is the correct unbiased scaling.

**Theorem 4**
- Part 1: $\sin5\theta=11/\sqrt{128}$ and the sign of $\cos5\theta$; the $F_0$ table over $S\in\{1,2,4,8\}$; plane incidence (each nonzero $x$ lies in 3 of 7 planes); the 8-term decomposition and $\ell_1$ norm $5/(3\sqrt2)$; $w=\tfrac43|0\rangle-\tfrac{\sqrt8}{3}|+^3\rangle$; every line of the $j=0..3$ dual table; consistency with the verifier's readout vector $(-16,\dots,176)/2^{15/2}$.
- Part 2: $\alpha+\beta=1$, $\alpha+i\beta=e^{i\pi/6}$, $|\alpha|+|\beta|=(\sqrt2+\sqrt3-1)/2$; the squared identity with $\cos(\pi/24)/\cos(\pi/8)$; $|\langle ST|R\rangle|=\cos(\pi/24)$.
- Part 3: the spin substitution, $\theta_0$ and $h_v$; component-parity vanishing; the $B=A\triangle J$ weight bookkeeping (coth on $J$, tanh off $J$, values $\mp i$ and $i$ at $i\pi/4$); degree-4 split, leaf peeling and Fisher gadget bijections (0 or 2 external edges give unique matchings; 1 or 3 give none); mass values $\sqrt{3/2}$, $(1+\sqrt3)/2$, $1/\sqrt2$, $(\sqrt3-1)/2$; the uniform bound behind $2^{\Omega(f)}$; the $2^{-f}$ isolated-vertex case.
- Remark: 12 pulses (8 on wire 0, 4 on wire 1) and 10 free variables; the graph is a subcubic planar ladder; norms $(-67)^2+(-47)^2-(-67)(-47)=3549$ and $3$.

**Wrappers**
- $1797033600 = 20454\cdot86400+345\cdot86400$, which is 2026-12-12T00:00:00Z.
- Dates, version `0.9.0-draft`, title and "strictly open" are consistent across the manuscript, README, `CITATION.cff`, `.zenodo.json` and the Lean plan.
- The Zenodo arXiv identifiers match the bibliography.

## Verification scope

**Done**
- Full read of `manuscript.tex` (448 lines), `verify.py` (1,439 lines), `README.md`, `CITATION.cff`, `.zenodo.json` and `lean-certification-plan.md`.
- Line-by-line hand check of every proof, and of the quantifier ranges in every theorem statement.
- Cross-check of manuscript claims against verifier assertions, by reading the code.

**Not done**
- No execution of `verify.py`. The empirical and floating-point outputs (0.0974 / 0.0884 / 0.0090, $1.88\times10^{-15}$, runtime, the equality counts 1/1/36, and the $\mathbb Z[\omega]$ coefficients as program outputs) are taken from the text. I confirmed only that the assertions encode them and that they are internally consistent.
- No PDF rebuild, no check of the README SHA-256, and no comparison of `manuscript.pdf` against the TeX source.
- No line-level audit of the correctness of `eval_quad_gauss_z4` or the Kasteleyn orientation code beyond structural reading. Both are guarded by brute-force and self-check assertions at runtime.

**Limitations**
- No web access, so the external theorem and equation numbering, bibliographic details and the GitHub URL are unverified (finding 2).
- The Round-01 Three-Lens reports are not among the six files in scope (`reviews/` holds only the Astra 6.3 reports, which I did not open). Resolution was judged against the Round-01 item list in the brief, not against the original finding text.
- This is an AI review, not human peer review or formal verification.
