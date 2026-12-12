# Exact Stabilizer Extent and Multiplicativity of Single-Marked Multi-Controlled Phase States, Overlapping CCZ Stars, and Period-3 Resource States

**Author:** Daniel Fredriksen (Quantyra Inc., ORCID [0009-0002-9123-7435](https://orcid.org/0009-0002-9123-7435)) · [Manuscript](manuscript.pdf) · [LaTeX source](manuscript.tex) · [Prospective Lean plan](lean-certification-plan.md) · DOI: [10.5281/zenodo.25136196](https://doi.org/10.5281/zenodo.25136196)

## Summary

This standalone preprint package establishes exact closed-form stabilizer extents, mixed-width multiplicativity via stabilizer-aligned optimal dual witnesses, exact overlapping-$\mathrm{CCZ}$ submultiplicative compression, and exact Grover/period-$3$ resource analyses:

1. **Exact extent of $\mathrm{C}^{k-1}Z|+^k\rangle$ for all $k \ge 4$ (Theorem 1):** Proves $\xi(|\psi_k\rangle) = (1 + 2^{1-k/2})^2$ for every $k \ge 4$ ($\xi(|\mathrm{CCCZ}\rangle) = 9/4$, $\xi(|\mathrm{C}^5 Z\rangle) = 25/16$, strictly decreasing to $1$), certified by a two-term primal decomposition and a dual witness distinct from $|\psi_k\rangle$ checked analytically via a four-regime $\mathbb{Z}_4$-quadratic Gauss-sum classification (Lemma 1) and exhaustively in exact integer arithmetic over all $16{,}933$ normalized $\mathbb{Z}_4$-quadratic patterns at $k=4$ (plus exact $2^k$-vector `Fraction` primal/dual checks at $k=4,6,8,10$ and $\mathbb{Q}(\sqrt{2})$ checks at $k=5$).
2. **Mixed-family multiplicativity via stabilizer-aligned dual witnesses (Theorem 2):** Applies the alignment criterion $F_0(\hat{\omega}) \ge 1/4$ (equivalently $\|\omega\|^2 \le 4$) and fidelity multiplicativity of Bravyi et al. (2019, Section 6, Lemma 11, Corollary 4, Theorem 5, and Corollary 1)—together with a self-contained elementary proof at $\|\omega\|^2 \le 2\sqrt{2}$ using only the $j \in \{1, 2\}$ projective stabilizer $3$-design ratio $3/(2^j+2)$—to our optimal dual witnesses (all obeying $\|\omega\|^2 \le 8/3 < 2\sqrt{2} < 4$), yielding exact mixed-width multiplicativity across arbitrary products of all five resource families treated here.
3. **Overlapping $\mathrm{CCZ}$-star compression and rank-sensitive slicing (Theorem 3):** Derives the explicit pure-real $\mathbb{F}_2$-quadratic polynomial expansion of Bravyi et al.'s (2019, eqs. 107–108) $8$-term $\mathrm{CCZ}$ orbit decomposition (certifying exact set equality of these $8$ states with the unique global fidelity maximizers among all $512$ diagonal $\mathbb{Z}_4$ states), proves exact $\xi = 16/9$ for all $2$-shared-wire stars and exact $\xi(|\Psi_k\rangle) = 2$ for every $1$-shared-wire $k$-$\mathrm{CCZ}$ fan-out star ($k \ge 2$), and proves a rank-sensitive bound $\xi(|P_3\rangle) \le 2^s(16/9)^g$ ($s = \operatorname{rank}_{\mathbb{F}_2} L$) and importance-sampling estimator for stabilizer overlaps $\langle \chi \vert P_3 \rangle$, illustrated empirically on a connected $60$-variable, $54$-cubic-term scaled exponential-sum benchmark ($16{,}384$ draws).
4. **Exact two-step Grover extent and period-$3$ planar reductions (Theorem 4):** Proves exact $\xi(|G_2\rangle) = 25/18$ (and $F_0(|G_2\rangle) = 121/128$) for the two-step three-qubit Grover output state (`549` exact integer dual checks), and compares the period-$3$ equatorial extent $\xi(|R\rangle^{\otimes f}) = (\cos(\pi/24)/\cos(\pi/8))^{2f}$ against a planar Ising $S$-join Fisher–Kasteleyn Pfaffian reduction, giving the exact connected even-subset coefficient mass $M_{\mathrm{even}}(G,b) = 2^{\Omega(f)}$ alongside exact $\mathbb{Z}[\omega]$ gadget checks and scale-adaptive numerical cross-checks.

## Explicit Scope & Non-Claims

- **Ordinary BPP versus BQP remains strictly open.** Nothing in this package proves general stabilizer-extent multiplicativity (false by Heimendahl et al. 2021) or unconditional classical simulation or circuit lower bounds. Product-resource extents and magnetic-field expansion masses characterize those specific expansion schemes, not arbitrary classical algorithms.
- **Informal AI-assisted preprint:** Proofs, exposition, and executable checks were developed with AI assistance; this package is **not** Lean-formalized (see [`lean-certification-plan.md`](lean-certification-plan.md)) and has **not** undergone external human peer review.

## Reproducibility

Requires Python 3.10+ (standard library only, zero external packages; tested on Python 3.14.10; runtime is machine-dependent, typically ~45–90 seconds):

```bash
python -B -W error verify.py
```

`verify.py` separates checks explicitly into (1) exact integer / `Fraction` / $\mathbb{Q}(\sqrt{2})$ / $\mathbb{Z}[\omega]$ algebraic checks, (2) double-precision floating-point cross-checks (including complex-amplitude verification of the two $12$-pulse period-$3$ gadgets and a 9-embedding uniform-scale and affine-shear regression test down to orientation-reversing $2^{-60}$ shear with shuffled edge order for our purely combinatorial rotation-system `PlanarFisherKasteleyn` using exact rational orientation predicates), and (3) one isolated seeded empirical Monte Carlo benchmark (RNG seed `20261212`, $16{,}384$ draws).

To rebuild `manuscript.pdf` deterministically with Tectonic 0.17.0 using its default TeXLive 2022.0 bundle (`SOURCE_DATE_EPOCH=1797033600`, corresponding to `2026-12-12T00:00:00Z`; SHA-256 `D3C958B4BBC0DFB79D0A6F6386579B5B6709B7313DDA71A8E6934F4338E67133`, reproducible bit-for-bit on the same TeX bundle):

```bash
SOURCE_DATE_EPOCH=1797033600 tectonic manuscript.tex
```

On Windows PowerShell:

```powershell
$env:SOURCE_DATE_EPOCH="1797033600"; tectonic manuscript.tex
```

## License

Released under [CC BY 4.0](LICENSE).
