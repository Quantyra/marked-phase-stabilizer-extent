I'll review the frozen package read-only against the Round-01 literature and scope refinements, starting with the required manuscript, metadata, and verification header.

The wrappers name the Round-01 citation and attribution fixes. Next I’ll check those claims against the manuscript text and the primary sources.

Definition 5 and Proposition 2 in Bravyi et al. are about Clifford magic states, so I’m checking whether the manuscript’s hierarchy note, Theorem 5, and equations (107)–(108) match that paper.

# Round-02 review — marked-phase-stabilizer-extent — lens: ADVERSARIAL SCOPE AND PRIMARY LITERATURE (grok)

## Verdict: GO-WITH-NOTES

The Round-01 literature and scope edits are present on `main` at `7f2ecaf72be30d6ee498889b2f76fe6bc9788599`, and the new citations match the primary sources. One alignment-section sentence still assigns arbitrary-product fidelity multiplicativity to Bravyi et al. Theorem 5 alone.

## Findings

1. **MINOR.** In the lead sentence of the alignment section (`manuscript.tex` around the paragraph beginning “Although stabilizer extent is non-multiplicative”), arbitrary-product multiplicativity of \(F_0\) is attributed to Section 6, Theorem 5 only. In Bravyi, Browne, Calpin, Campbell, Gosset, and Howard, Quantum **3**, 181 (2019) / arXiv:1808.00128v3, Theorem 5 is the two-factor statement (closure under tensor product, \(F(\phi\otimes\psi)=F(\phi)F(\psi)\), and the complex-conjugate converse). Corollary 1 is the statement for \(L\) stabilizer-aligned factors. The split is already correct in the abstract, the proof of Theorem 2, the attribution paragraph, `README.md`, `.zenodo.json`, `lean-certification-plan.md`, and the header of `verify.py`.

2. **NOTE.** The introduction’s clause that names Theorem 5 and Corollary 1 together also carries the conjugate converse. That converse is the second half of Theorem 5 (via their Lemma 10). Corollary 1 is only the product formula.

3. **NOTE.** The proof of Theorem 2 cites Kueng–Gross, Webb, and Zhu jointly for the projective stabilizer 3-design. The attribution paragraph separates them correctly: Kueng and Gross, arXiv:1510.02767, prove that qubit stabilizer states are complex projective 3-designs; Webb, Quantum Inf. Comput. **16**, 1379–1400 (2016), arXiv:1510.02769, proves that the Clifford group is a unitary 3-design and credits Kueng–Gross for the stabilizer-state design; Zhu, Phys. Rev. A **96**, 062336 (2017), arXiv:1510.02619, proves the unitary result and records the projective-orbit corollary.

## Verification scope

**Done.**

- Read `manuscript.tex`, `README.md`, `CITATION.cff`, `.zenodo.json`, `lean-certification-plan.md`, and the header of `verify.py`. The branch ref `main` points at `7f2ecaf72be30d6ee498889b2f76fe6bc9788599`.
- **Beverland–Campbell–Howard–Kliuchnikov.** Bibliography entry matches Quantum Sci. Technol. **5**, no. 3, 035009 (2020), arXiv:1904.01124. The stated nullity bounds (\(k\) copies of \(\lvert T\rangle\), \(k/2\) of \(\lvert\mathrm{CS}\rangle\), \(k/3\) of \(\lvert\mathrm{CCZ}\rangle\), \(k\ge 3\)) match their Section 4.1 bound for applying \(\mathrm{C}^{n-1}Z\). Zenodo `related_identifiers` includes `10.48550/arXiv.1904.01124`.
- **Kasteleyn 1961.** Entry matches Physica **27**, no. 12, 1209–1225 (1961). It is cited for the Pfaffian orientation, with Kasteleyn, J. Math. Phys. **4**, 287–293 (1963), and Fisher, J. Math. Phys. **7**, 1776–1781 (1966), for the general planar dimer and terminal-lattice reductions. Those 1963 and 1966 bibliographic details match the journal records.
- **Theorem 5 / Corollary 1.** Abstract, Theorem 2’s proof, attribution, README, Zenodo description, Lean plan, and `verify.py` header separate two-factor Theorem 5 from \(r\)-factor Corollary 1. Lemma 11 is the \(m\in\{1,2,3\}\) bound; Corollary 4 is \(F_0\ge 1/4\). The manuscript’s translation \(F_0(\omega)=1\) and \(\lVert\omega\rVert^2\le 4\) matches that corollary. The \(2\sqrt{2}\) argument is labeled as a self-contained sub-regime.
- **Equations (107)–(108).** In arXiv:1808.00128v3 Section 5.3, and in the Quantum PDF, (107) is the generator list \(X_1\mathrm{CZ}_{23}\), \(X_2\mathrm{CZ}_{13}\), \(X_3\mathrm{CZ}_{12}\), and (108) is \(\lvert\mathrm{CCZ}\rangle=\frac16\sum_{Q\in\mathcal{Q}} Q\lvert{+++}\rangle\). The manuscript treats (eq:ccz-8) as its own computational-basis expansion of that orbit formula. README, Zenodo, the Lean plan, and `verify.py` use the same division of credit.
- **Definition 5 / Proposition 2.** Definition 5 defines third-level diagonal gates and Clifford magic states; Proposition 2 states \(\xi=1/F\) for those states. For \(k\ge 4\), \(\mathrm{C}^{k-1}Z\,X_j\,(\mathrm{C}^{k-1}Z)^\dagger\) is \(X_j\) times a non-Clifford \(\mathrm{C}^{k-2}Z\), so the state is outside that class. The displayed gap \(\xi(\lvert\psi_k\rangle)>1/F_0(\psi_k)\) is an explicit inequality and does not depend on a misstated classification theorem.
- **Wrappers.** Title, author, ORCID, CC-BY-4.0, version `0.9.0-draft`, and release date 2026-12-12 agree across the manuscript, README, `CITATION.cff`, and `.zenodo.json`. `SOURCE_DATE_EPOCH=1797033600` is 2026-12-12T00:00:00Z and appears in both README build commands. Scope language keeps ordinary BPP versus BQP open and limits multiplicativity and Fisher–Kasteleyn masses to the stated families and expansion schemes.

**Not done.** `verify.py` was not executed. The PDF SHA-256 in the README was not recomputed. The worktree was not byte-compared with the git tree object. No `github.com/Quantyra/...` URL was fetched.

**Limitations.** This is a literature and scope review of the frozen text. It does not certify the proofs, the exhaustive counts, or the Fisher–Kasteleyn implementation.
