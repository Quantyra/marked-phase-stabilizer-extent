# Round-02 review — `marked-phase-stabilizer-extent` — lens: RESOURCES AND REPRODUCIBILITY (agy)

## Verdict: `GO`

All Round-01 minor/polish items under the Resources and Reproducibility lens are cleanly resolved at commit `7f2ecaf72be30d6ee498889b2f76fe6bc9788599` with zero regressions. The verification suite passes with zero warnings (`-B -W error`), `manuscript.pdf` rebuilds bit-for-bit deterministically with `0` TeX/LaTeX warnings under `SOURCE_DATE_EPOCH=1797033600`, all tracked text files use clean UTF-8 without BOM and LF line endings, metadata files are mutually consistent, and the leak scan (including all 65/65 decompressed PDF FlateDecode streams) returns zero hits.

## Live Execution Receipt

- **Repository commit (`git rev-parse HEAD`):** `7f2ecaf72be30d6ee498889b2f76fe6bc9788599`
- **Working tree (`git status --short` / `git diff --stat`):** Only pre-existing untracked `?? reviews/`; zero tracked files modified before or after execution; zero `__pycache__`, `*.log`, `*.aux`, `*.out`, or `*.xdv` artifacts created in the repository.
- **Toolchain versions:**
  - `python --version` → `Python 3.14.10`
  - `tectonic --version` → `Tectonic 0.17.0`
- **Verification suite (`python -u -B -W error verify.py`):**
  - Exit code: `0` (zero warnings, zero bytecode emitted)
  - Runtime: `67.724 s` script-reported (`68.181 s` wall clock), squarely within the `README.md` estimate (`~45–90 seconds`)
  - Key live outputs matching `manuscript.tex` and `README.md`:
    - `[CHECK 1]` Lemma 1 + $k=4$ dual check: `16,933/16,933 PASS` (equalities at `j=0,2,4: 1,1,36`); exact $2^k$-vector `Fraction` (`k=4,6,8,10`), exact $\mathbb{Q}(\sqrt{2})$ (`k=5`), and float vector checks (`k<=8`) `PASS`.
    - `[CHECK 2]` Exact rational 3-design check: `Stab_1` (`6` states, `64` entries) & `Stab_2` (`60` states, `4,096` entries) `PASS`; exact algebraic witness norm bounds $\|\omega\|^2 \le 8/3 < 2\sqrt{2} < 4$ `PASS`.
    - `[CHECK 3]` Exact integer 512-state `|CCZ>` audit: `max |<s|CCZ>|^2 = 36/64` (`8/8` exact `CCZ_8_REAL_QUADS` set match) and `8/8` pointwise identity `PASS`; exact 2-shared-wire Clifford equivalence (`k=1..4`) `PASS`; `1,024/1,024` symmetric $4\times 4$ $\mathbb{F}_2$ matrices (`min rank sum = 4`, `full-support bound = 0.6250 (5/8) < 1/sqrt(2)`) `PASS`; seeded 60-variable, 54-cubic-term scaled-sum benchmark (`16,384` draws, isolated `Random(20261212)`, `bound = 39.95`): `est = 0.0974` vs `exact = 0.0884`, `err = 0.0090 < 0.03` `PASS`.
    - `[CHECK 4]` Exact `Fraction` primal/dual + `549/549` exact integer dual checks for `|G_2>`: `xi(|G_2>) = 25/18` `PASS`; period-3 `xi(|R>) = 1.15161269 < xi(|T>) = 1.17157288` `PASS`; 12-pulse (`f=10`) gadgets: exact $\mathbb{Z}[\omega]$ (`3549/4096`, `3/4096`) and complex-amplitude (`< 1e-11`) / probability (`< 1e-12`) cross-checks for `Alg R-Clif` and `Alg FK-Join` `PASS`; degree-4 $3\times 3$ non-Clifford grid across 9 scaled/sheared embeddings (down to $2^{-60}$ shear with shuffled edge order): `max err = 1.88e-15 < 1e-13` `PASS`.
- **PDF hash & isolated deterministic rebuild:**
  - Committed `manuscript.pdf` SHA-256: `D3C958B4BBC0DFB79D0A6F6386579B5B6709B7313DDA71A8E6934F4338E67133` (`195,869` bytes), exact match to `README.md`.
  - Isolated rebuild in an external temporary directory (`SOURCE_DATE_EPOCH=1797033600`, corresponding to `2026-12-12T00:00:00+00:00`, `tectonic manuscript.tex`): exit code `0` (`9.196 s`), SHA-256 `D3C958B4BBC0DFB79D0A6F6386579B5B6709B7313DDA71A8E6934F4338E67133` (`195,869` bytes) — **bit-for-bit identical**.
  - Isolated rebuild with `--keep-logs`: same SHA-256, `14` pages (`Output written on manuscript.xdv (14 pages, 119024 bytes)`), **0** LaTeX/TeX/hyperref/microtype warnings, **0** overfull/underfull hbox/vbox warnings, **0** undefined/multiply-defined references in `manuscript.log`. (On Windows, Tectonic emits only its standard environment-level stderr note `Fontconfig error: Cannot load default config file: No such file: (null)`, which is external to TeX compilation and does not affect deterministic output.)
- **Encoding / BOM / LF / Leak scan:**
  - All 9 tracked text files (`.gitattributes`, `.gitignore`, `.zenodo.json`, `CITATION.cff`, `LICENSE`, `README.md`, `lean-certification-plan.md`, `manuscript.tex`, `verify.py`): valid UTF-8, `bom=False`, `crlf=0`, `cr=0`, LF-only, trailing newline present.
  - Leak regex (`<local-path-and-token-leak-pattern>`, both exact and case-insensitive): `0` matches across all 9 tracked text files, `0` matches in raw `manuscript.pdf` bytes, and `0` matches across all `65/65` FlateDecode PDF streams decompressed via explicit `/Length` (including decoded UTF-16BE metadata strings).

## Findings

No blocking or minor findings remain. All eight Round-01 minor/polish items are verified resolved with zero regressions:

1. **`3 -> 4` sheared-embedding comment (`verify.py:1385`):** Updated to `# 4d. Degree-4 non-Clifford complex-coupling 3x3 planar grid: 5 uniform scales + 4 sheared affine embeddings`, matching the 9 embeddings in `embeddings33` (`verify.py:1402-1412`), `README.md`, and `manuscript.tex` Remark 3.
2. **Exact `Fraction` $2^k$-vector checks (`verify.py:1017-1037`):** Full $2^k$-dimensional `Fraction` vectors `psi_q`, `primal_q`, and `omega_q` are constructed and checked for primal equality, dual inner product, extent identity, and witness norm for `k in (4, 6, 8, 10)`.
3. **Derived $k=5$ norm check (`verify.py:1055-1065`):** Hardcoded integer arithmetic was replaced by `diff5 = Fraction(8, 3) - omega5_nsq[0]; assert diff5 > 0 and 2 * (omega5_nsq[1] ** 2) < diff5 ** 2` directly derived from `omega5_nsq`, and the redundant squared-equality tautology was removed.
4. **GitHub-MathJax compatibility in `README.md` (`README.md:9-12`):** Custom TeX macros (`\ket`, `\braket`) were replaced with standard MathJax (`|...\rangle` and `\langle \chi \vert P_3 \rangle`); static macro scan confirms zero custom macros remain in `README.md` or `lean-certification-plan.md`.
5. **Realistic runtime documentation (`README.md:21`):** Updated to `tested on Python 3.14.10; runtime is machine-dependent, typically ~45–90 seconds`, matching our live `67.724 s` measurement.
6. **Exact `CCZ_8_REAL_QUADS` set equality (`verify.py:1125-1130`):** Upgraded from parity-only verification to exact set equality `assert set(ccz_maximizers) == expected_ccz_set` against the 8 tuples generated from `CCZ_8_REAL_QUADS`.
7. **Complex-amplitude assertions (`verify.py:1362-1364, 1383`):** Both `Alg R-Clif` (`abs(amp_rc - z_exact) < 1e-11`) and `Alg FK-Join` (`abs(amp_fk * gph - z_exact) < 1e-11`) now assert complex-amplitude agreement against exact $\mathbb{Z}[\omega]$ values in addition to `< 1e-12` probability agreement, matching the `verify.py` docstring, `README.md`, and `manuscript.tex` Remark 3.
8. **`SOURCE_DATE_EPOCH=1797033600` (`README.md:29-39`):** Updated to `1797033600` (`2026-12-12T00:00:00Z`), consistent with `\date{December 12, 2026}`, `CITATION.cff`, `.zenodo.json`, embedded PDF `/CreationDate(D:20261212000000-00'00')`, and SHA-256 `D3C958B4BBC0DFB79D0A6F6386579B5B6709B7313DDA71A8E6934F4338E67133`.

## What I verified

- **Full file inspection:** Read `manuscript.tex`, `verify.py`, `README.md`, `CITATION.cff`, `.zenodo.json`, `lean-certification-plan.md`, `LICENSE`, `.gitattributes`, and `.gitignore`, plus the commit diff of `7f2ecaf72be30d6ee498889b2f76fe6bc9788599` for non-PDF files.
- **Dependency & Python-version hygiene:** AST import inspection of `verify.py` confirms pure Python standard library only (`cmath`, `collections`, `fractions`, `functools`, `itertools`, `math`, `random`, `time`), zero external packages, and accurate `Python 3.10+` floor (for `int.bit_count()`).
- **Live execution & numerical cross-checks:** Ran `python -u -B -W error verify.py` end-to-end and confirmed exact correspondence between live stdout/assertions and all numerical figures reported in `manuscript.tex` and `README.md`.
- **Deterministic PDF build & metadata integrity:** Confirmed SHA-256 match with `README.md`, bit-for-bit reproducibility in an isolated directory under `SOURCE_DATE_EPOCH=1797033600`, zero LaTeX log warnings, and clean embedded PDF metadata (`/Title`, `/Author`, `/Creator`, `/Producer`, `/CreationDate`).
- **Package & citation metadata consistency:** Validated `.zenodo.json` JSON syntax; confirmed exact title, author (`Daniel Fredriksen`), affiliation (`Quantyra Inc.`), ORCID (`0009-0002-9123-7435`), license (`CC-BY-4.0`), version (`0.9.0-draft`), and date (`2026-12-12`) alignment across `manuscript.tex`, `README.md`, `CITATION.cff`, `.zenodo.json`, and `LICENSE`; confirmed 7/7 exact set match between arXiv IDs cited in `manuscript.tex` and `related_identifiers` in `.zenodo.json`; confirmed explicit non-claims (informal AI-assisted preprint, zero Lean coverage, no human peer review, BPP vs BQP strictly open) are consistently stated across all package documents.
- **Repository hygiene & leak audit:** Verified UTF-8 without BOM and LF-only line endings on all 9 tracked text files, and verified zero secret/local-path leaks across all 10 tracked files including all 65/65 decompressed PDF FlateDecode streams and UTF-16BE metadata strings.

## Verification scope (Done / Not done / Limitations)

- **Done:** Full read of all package source, script, documentation, license, and metadata files; live execution of `verify.py` with `-u -B -W error`; isolated bit-for-bit Tectonic deterministic PDF rebuild and full `.log` audit; UTF-8/BOM/LF verification across all tracked text files; full raw + decompressed PDF stream leak scan; metadata/arXiv/scope cross-checking; confirmation of all Round-01 Resources and Reproducibility notes; verification of clean repo state after completion.
- **Not done:** Line-by-line mathematical proof refereeing or citation-claim auditing (covered by the sibling proof/literature lenses); visual pixel-by-pixel rendering inspection of the 14 PDF pages (beyond LaTeX box-warning and page-count audit); execution on older Python 3.10–3.13 interpreters or non-Windows OSes / alternative TeX distributions.
- **Limitations:** Bit-for-bit PDF hash reproducibility (`D3C958B4BBC0DFB79D0A6F6386579B5B6709B7313DDA71A8E6934F4338E67133`) is scoped to `Tectonic 0.17.0` with its default TeXLive 2022.0 bundle as accurately disclosed in `README.md`; `verify.py` runtime (`~68 s`) is machine-dependent; and per `lean-certification-plan.md`, Lean 4 formal coverage remains `0%` (prospective only).
