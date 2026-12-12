# Exact Stabilizer Extent and Multiplicativity of Single-Marked Multi-Controlled Phase States, Overlapping CCZ Stars, and Period-3 Resource States

**Author:** Daniel Fredriksen (Quantyra Inc., ORCID [0009-0002-9123-7435](https://orcid.org/0009-0002-9123-7435)) · [Manuscript](manuscript.pdf) · [LaTeX source](manuscript.tex) · [Prospective Lean plan](lean-certification-plan.md)

## Summary

This standalone preprint package establishes exact closed-form stabilizer extents, a universal norm-based stabilizer-alignment multiplicativity criterion, exact overlapping-$\mathrm{CCZ}$ submultiplicative compression, and exact Grover/period-$3$ resource analyses:

1. **Exact extent of $\mathrm{C}^{k-1}Z\ket{+^k}$ for all $k \ge 4$ (Theorem 1):** Proves $\xi(\ket{\psi_k}) = (1 + 2^{1-k/2})^2$ for every $k \ge 4$ ($\xi(\ket{\mathrm{CCCZ}}) = 9/4$, $\xi(\ket{\mathrm{C}^5 Z}) = 25/16$, strictly decreasing to $1$), certified by a two-term primal decomposition and a dual witness checked analytically via a four-regime $\mathbb{Z}_4$-quadratic Gauss-sum classification (Lemma 1) and exhaustively over all $16{,}933$ normalized $\mathbb{Z}_4$-quadratic patterns at $k=4$.
2. **Universal $\|\omega\|^2 \le 2\sqrt{2}$ stabilizer-alignment criterion and mixed multiplicativity (Theorem 2):** Proves that any optimal dual witness with $F_0(\omega)=1$ and $\|\omega\|^2 \le 2\sqrt{2}$ is automatically stabilizer-aligned (via the exact complex projective $3$-design ratio $3/(2^j+2) \ge 2^{-j/2}$ for $j=1,2$ and the norm ceiling for $j \ge 3$), yielding exact mixed-width multiplicativity across all five resource families in this paper via Bravyi et al. (2019, Theorem 5).
3. **Pure-real $8$-term $\mathrm{CCZ}$ identity and overlapping $\mathrm{CCZ}$-star compression (Theorem 3):** Gives an explicit pure-real $\mathbb{F}_2$-quadratic $8$-term decomposition attaining $\xi(\ket{\mathrm{CCZ}}) = 16/9$, proves exact $\xi = 16/9$ for all $2$-shared-wire stars and exact $\xi(\ket{\Psi_k}) = 2$ for every $1$-shared-wire $k$-$\mathrm{CCZ}$ fan-out star ($k \ge 2$), and combines both into `Alg Slice-CCZ` (demonstrated on a connected $60$-variable $54$-$\mathrm{CCZ}$ circuit).
4. **Exact two-step Grover extent and period-$3$ planar duality (Theorem 4):** Proves exact $\xi(\ket{G_2}) = 25/18$ for the two-step three-qubit Grover output state (`549` exact dual checks), and contrasts the period-$3$ equatorial extent $\xi(\ket{R}^{\otimes f}) = (\cos(\pi/24)/\cos(\pi/8))^{2f}$ against a zero-sign-ambiguity planar Fisher–Kasteleyn $S$-join Pfaffian solver, isolating a complementary $2^{\Omega(f)}$ barrier on all-vertex planar subcubic period-$3$ instances.

## Explicit Scope & Non-Claims

- **Ordinary BPP versus BQP remains strictly open.** Nothing in this package proves general stabilizer-extent multiplicativity (false by Heimendahl et al. 2021) or unconditional classical circuit lower bounds.
- **Informal AI-assisted preprint:** Proofs, exposition, and executable checks were developed with AI assistance; this package is **not** Lean-formalized (see [`lean-certification-plan.md`](lean-certification-plan.md)) and has **not** undergone external human peer review.

## Reproducibility

Requires Python 3.10+ (standard library only, zero external packages; runtime ~2 seconds):

```bash
python -B -W error verify.py
```

To rebuild `manuscript.pdf` deterministically with Tectonic 0.17.0:

```bash
SOURCE_DATE_EPOCH=1796688000 tectonic manuscript.tex
```

## License

Released under [CC BY 4.0](LICENSE).
