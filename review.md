# Provider-Native Three-Lens Review & Verification Evidence (`v1.0.0`)

This preprint is an informal AI-assisted mathematical manuscript with executable pure-Python checks. Agent review is **not** independent human peer review, Lean formalization, or global novelty certification. **Ordinary $\mathrm{BPP}$ versus $\mathrm{BQP}$ remains strictly open.**

## Review Panel & Final Verdicts

Following initial Codex `gpt-6.3-astra` draft review (Round-04 `GO`, 0 blockers, 0 majors), all three independent provider-native lenses reviewed the **exact same frozen mathematical snapshot** commit `7f2ecaf72be30d6ee498889b2f76fe6bc9788599` (deterministic PDF SHA-256 `D3C958B4BBC0DFB79D0A6F6386579B5B6709B7313DDA71A8E6934F4338E67133`, `0` Tectonic warnings). All seven core mathematical, verification, PDF, Lean-plan, and license files (`manuscript.tex`, `manuscript.pdf`, `verify.py`, `lean-certification-plan.md`, `LICENSE`, `.gitignore`, `.gitattributes`) remain byte-for-byte identical to the certified frozen mathematical snapshot `7f2ecaf72be3`; after final review, only [`review.md`](review.md), [`review-evidence.json`](review-evidence.json), [`reviews/`](reviews/), and the `v1.0.0` version/DOI metadata fields in `CITATION.cff`, `.zenodo.json`, and `README.md` (Zenodo DOI [`10.5281/zenodo.25136196`](https://doi.org/10.5281/zenodo.25136196), concept DOI `10.5281/zenodo.25136195`) were updated for public release.

| Lens | Model / Tool | Snapshot Covered | Verdict | Report |
| --- | --- | --- | --- | --- |
| Execution, Reproducibility & Packaging Hygiene (live `python -u -B -W error verify.py` + isolated Tectonic rebuild) | AGY `gemini-4-neon-xhigh` (configured) | Exact final snapshot (`7f2ecaf72be3`) | **`GO`** (0 blocker, 0 major, 0 minor) | [`reviews/agy-round-02.md`](reviews/agy-round-02.md) |
| Proofs & Quantifiers (line-by-line mathematical audit) | Anthropic Claude Fable 5.2 (`claude-fable-5-2`) | Exact final snapshot (`7f2ecaf72be3`) | **`GO-WITH-NOTES`** (0 blocker, 0 major, 0 minor) | [`reviews/fable-round-02.md`](reviews/fable-round-02.md) |
| Adversarial Scope & Primary Literature (web-verified citations) | Grok 4.7 (`grok-4.7-build`) | Exact final snapshot (`7f2ecaf72be3`) | **`GO-WITH-NOTES`** (0 blocker, 0 major, 1 minor wording note) | [`reviews/grok-round-02.md`](reviews/grok-round-02.md) |

## Summary of Revisions & Dispositions

Across Codex `gpt-6.3-astra` Rounds 01–04 and Three-Lens Rounds 01–02, all BLOCKER and MAJOR issues were resolved. Enhancements verified on the final frozen snapshot (`7f2ecaf72be3`) include: self-contained stabilizer-ancilla invariance proof via partial stabilizer contraction; explicit separation of Bravyi et al. (2019) Theorem 5 vs. Corollary 1, eqs. (107)–(108), and Kueng–Gross (2015) vs. Webb (2016) / Zhu (2017); explicit literature calibration against Beverland et al. (2020) and Kasteleyn (1961); explicit 12-pulse gate word, signs, and acceptance probability formula for the planar Fisher–Kasteleyn check; 16,384-draw isolated-seed (`Random(20261212)`) 60-variable empirical illustration (`0.0974` vs. exact `0.0884`, error `0.0090 < 0.03`); exact $2^k$-vector `Fraction` checks ($k=4,6,8,10$), derived $k=5$ witness norm, and exact `CCZ_8_REAL_QUADS` set-equality + complex-amplitude (`< 1e-11`) checks; and clean UTF-8 (no BOM, LF-only) packaging with `SOURCE_DATE_EPOCH=1797033600` (`2026-12-12T00:00:00Z`).

Non-blocking notes from the Round-02 reports are preserved verbatim (with local workspace paths redacted) under [`reviews/`](reviews/). Complete raw transcripts, prompt SHA-256 hashes, and invocation metadata are indexed in [`review-evidence.json`](review-evidence.json).

## Non-Claims & Scope Boundaries

- Ordinary $\mathrm{BPP}$ versus $\mathrm{BQP}$ remains strictly open.
- No general stabilizer-extent multiplicativity for arbitrary magic states is claimed; multiplicativity results apply only to the stated stabilizer-aligned families.
- No Lean formalization, external human peer review, or global priority certificate is claimed.
