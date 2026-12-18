# Independent Prepublication Review — Resources & Reproducibility (AGY Lens)

- **Paper slug:** `cyclotomic-gauss-valuation-lattices`
- **Frozen candidate commit:** `ac5292685f90e21e5f9bf171d52e8f4ae692f112`
- **Frozen directory audited:** `<FROZEN_SNAPSHOT>`
- **Lens / Round:** Resources & Reproducibility (`agy`, `round-05`)
- **Explicit Verdict:** `GO`
- **Severity Tally:** `BLOCKER: 0 | MAJOR: 0 | MINOR: 0` (5 informational `NOTE`s)

---

## 1. Executive Summary

All 10 tracked files in the frozen package were read in full, cross-checked for mathematical/code/metadata consistency, scanned for encoding/whitespace/leak hygiene (including raw PDF bytes and all 71/71 FlateDecode-decompressed PDF streams), and verified via live execution:

1. **Exact Python verification passed (`4/4` stages, exit code `0`):** Running `python -O -u -B -W error verify.py` on CPython 3.14.10 passed all 602 direct Stickelberger leading-residue congruences and all Section 2–5 computations in `13,225 ms` internal (`13,642 ms` wall time uncontended; `17,335 ms` / `17,740 ms` under concurrent Tectonic CPU load), matching the `~4–15 seconds` runtime stated in [README.md](../README.md#L21). Static AST inspection confirms zero `assert` statements, zero floating-point literals/calls/true-divisions, Python 3.10+ compatibility, zero dead functions/methods, and stdlib-only imports (`itertools.combinations`, `math.gcd`, `time`).
2. **Deterministic PDF rebuild matched bit-for-bit (`exit code 0`, `0` TeX warnings):** Two isolated rebuilds of [manuscript.tex](../manuscript.tex) in fresh external temp directories with Tectonic 0.17.0 and `SOURCE_DATE_EPOCH=1797465600` (`2026-12-17T00:00:00Z`) produced `manuscript.pdf` (`246,721` bytes, `19` pages) with SHA-256 `a4bf2815c861a1e7ec4601bb61b433dba8b46421e271873bfd2fb7086426d9b0` — bit-for-bit identical to the frozen [manuscript.pdf](../manuscript.pdf) and matching [README.md](../README.md#L29). Full `--keep-logs` inspection confirmed zero LaTeX/TeX/hyperref/font/undefined-reference warnings and zero overfull/underfull hbox/vbox warnings.
3. **Hygiene, metadata, leak scan, and immutability passed cleanly:** All 9 text files are valid UTF-8 with no BOM, LF-only line endings (`0` CR/CRLF), exact single trailing LF, zero tabs, and zero trailing whitespace. Leak scans found `0` hits across all 9 text files, raw non-stream PDF bytes, and all `71/71` FlateDecode-decompressed PDF streams. Pre- and post-audit SHA-256 snapshots confirmed zero mutations to the frozen directory.
4. **Scope discipline preserved:** Every package file explicitly notes that this is an informal AI-assisted mathematical preprint (`formal_coverage = 0`, not Lean-certified or externally peer-reviewed) and that ordinary $\mathrm{BPP}$ versus $\mathrm{BQP}$ remains strictly open.

---

## 2. Findings

No `BLOCKER`, `MAJOR`, or `MINOR` defects were found. The following informational `NOTE`s document benign observations and audit boundaries.

1. **`[NOTE]` Strict equality $|J| = \operatorname{rank}_{\mathbb{Q}_p}(A(J))$ behind the stated inequality in Theorem 2(2b)**
   - **Reference:** [manuscript.tex](../manuscript.tex#L41), [manuscript.tex](../manuscript.tex#L187), [manuscript.tex](../manuscript.tex#L197); echoed in [README.md](../README.md#L10), [.zenodo.json](../.zenodo.json#L5), and [lean-certification-plan.md](../lean-certification-plan.md#L17).
   - **Explanation:** Theorem 2(2b) states $g \le |J| = d_{\min}(J) \le \operatorname{rank}_{\mathbb{Q}_p}(A(J)) \le d_p g \le fg$ for every $J \in \mathcal{M}(S)$, proved cleanly by applying Nakayama's lemma to $L_J = \sum_{w \in J} \mathbb{Z}_p a_w$. Since $A(J)$ has $|J|$ columns, $\operatorname{rank}_{\mathbb{Q}_p}(A(J)) \le |J|$ holds automatically, so the proven bound is in fact an equality $|J| = \operatorname{rank}_{\mathbb{Q}_p}(A(J))$ (every inclusion-minimal saturating support is $\mathbb{Q}_p$-linearly independent, because clearing denominators on any $\mathbb{Q}_p$-dependence yields a primitive $\mathbb{Z}_p$-dependence expressing one unit-coefficient column in the $\mathbb{Z}_p$-span of the remaining columns). The stated $\le$ is mathematically true as written.
   - **Recommended fix:** None required for v1.0.0; optional future editorial sharpening could replace $\le \operatorname{rank}_{\mathbb{Q}_p}(A(J))$ with $= \operatorname{rank}_{\mathbb{Q}_p}(A(J))$.

2. **`[NOTE]` Six unreferenced `\label` anchors in `manuscript.tex`**
   - **Reference:** [manuscript.tex](../manuscript.tex#L50) (`eq:gauss-def`), [manuscript.tex](../manuscript.tex#L63) (`eq:stickelberger-exp`), [manuscript.tex](../manuscript.tex#L354) (`rem:fp-phi9`), [manuscript.tex](../manuscript.tex#L375) (`eq:galois-equivariance`), [manuscript.tex](../manuscript.tex#L382) (`eq:infinite-J`), and [manuscript.tex](../manuscript.tex#L418) (`rem:tower-witness`).
   - **Explanation:** All 27 `\label`s are unique, all `\ref`/`\eqref` calls resolve, and all 13 `\bibitem` entries are cited. These 6 labels are simply not cross-referenced internally by `\ref`/`\eqref`, which is standard practice for numbered display equations and remarks.
   - **Recommended fix:** None required.

3. **`[NOTE]` Bit-for-bit PDF determinism scope and Windows Tectonic fontconfig notice**
   - **Reference:** [README.md](../README.md#L29-L39), [manuscript.pdf](../manuscript.pdf).
   - **Explanation:** Bit-for-bit SHA-256 identity (`a4bf2815c861a1e7ec4601bb61b433dba8b46421e271873bfd2fb7086426d9b0`) was reproduced across two independent isolated builds on Tectonic 0.17.0 with `SOURCE_DATE_EPOCH=1797465600`. On Windows without a system `fonts.conf`, Tectonic emits a benign stderr notice (`Fontconfig error: Cannot load default config file: No such file: (null)`) while still returning exit code `0`, emitting `0` TeX warnings, and writing the exact bit-identical PDF. As `README.md` accurately states, byte-exact identity is scoped to the same Tectonic/TeXLive bundle.
   - **Recommended fix:** None required.

4. **`[NOTE]` Stage 4 $f=12$ binary-weight audit is explicitly conditional on Stickelberger's theorem**
   - **Reference:** [manuscript.tex](../manuscript.tex#L419), [manuscript.tex](../manuscript.tex#L449), [README.md](../README.md#L27), [verify.py](../verify.py#L2115-L2174).
   - **Explanation:** While all 602 Stickelberger leading-residue congruences over $\mathbb{F}_7, \mathbb{F}_{16}, \mathbb{F}_{25}, \mathbb{F}_{27}, \mathbb{F}_{64}$ (and all $6^2 = 36$ entries of $A \bmod 2 = I_6$ at $f=6$) are checked directly on explicit Gauss sums, the $144^2 = 20{,}736$ entries checked at $f=12$ verify $\operatorname{wt}_2(\langle u_i w_j \rangle_{4095}) = 1 \iff i=j$ rather than constructing $\mathbb{Z}[\zeta_{4095}]$ Gauss sums directly, and the exact tower gaps $g-1 \in \{5, 143, 7{,}775\}$ follow analytically from Theorem 5. All three files state this distinction transparently without overclaiming.
   - **Recommended fix:** None required.

5. **`[NOTE]` External literature DOI/arXiv web resolution out of scope for AGY lens**
   - **Reference:** [manuscript.tex](../manuscript.tex#L454-L521), [.zenodo.json](../.zenodo.json#L24-L90).
   - **Explanation:** Under the governance split (live web primary-literature checks assigned to the Grok lens), no outbound HTTP/web queries were issued to resolve DOIs or `arXiv:2512.12127v2` online. Locally, all 11 published DOIs in `manuscript.tex` plus the canonical arXiv DataCite DOI `10.48550/arXiv.2512.12127` match `.zenodo.json` (`12` DOI `related_identifiers` + `1` GitHub `v1.0.0` URL), and all `16` hyperlinks embedded in `manuscript.pdf` decode intact (including Yamamoto's parenthesized DOI `https://doi.org/10.1016/S0021-9800(66)80018-2`).
   - **Recommended fix:** Confirm external bibliographic resolution via the companion Grok lens report.

---

## 3. Verification Scope, Executed Operations, and Exact Evidence

### 3.1 Frozen File Manifest & Pre-/Post-Audit Immutability Snapshot

All 10 files in `<FROZEN_SNAPSHOT>` were hashed before and after all operations (`FILE_COUNT=10`, zero differences):

| File | Bytes | SHA-256 (pre- and post-audit identical) |
|---|---:|---|
| [.gitattributes](../.gitattributes) | 32 | `3131783d82f971e1a661deab7c0888410a6cdf225968b5a0989816e70a1878c6` |
| [.gitignore](../.gitignore) | 37 | `b2c0e0e54979e75cc2929ab14d3cd72c06cdd84c0f781455889a54f0fa8ac9c6` |
| [.zenodo.json](../.zenodo.json) | 6,461 | `0f53e5d431dc599b214738b9634f69aebe75fd706cd4f479a19ca0638d75d118` |
| [CITATION.cff](../CITATION.cff) | 1,209 | `d3085d96d66b86be958708fcecfd5aa199604f0332d984cb323d7aae04992fab` |
| [LICENSE](../LICENSE) | 18,656 | `9e5f1b3c610b9c2da5c313bf81d577a7d1acec686bdb0384edefa6df0f90cd94` |
| [README.md](../README.md) | 10,151 | `c6b3c6a5c0640b3c1ac2582eff7b77a303a73acc84dd0355597d2d17c83a54c0` |
| [lean-certification-plan.md](../lean-certification-plan.md) | 10,498 | `7eac940a0abb962e0804a70d4ae7f8f46772f3db492fdd13cd974933640cf88b` |
| [manuscript.pdf](../manuscript.pdf) | 246,721 | `a4bf2815c861a1e7ec4601bb61b433dba8b46421e271873bfd2fb7086426d9b0` |
| [manuscript.tex](../manuscript.tex) | 92,183 | `f179a8bec91d5b1422352ded99d6e98375c1aa38885271e99efc906df878d849` |
| [verify.py](../verify.py) | 110,646 | `4008777fc2a19efe0488f7eb456f78a67e20042169b78214af2238e3795cb657` |

### 3.2 Live Exact Python Verification (`verify.py`)

- **Environment:** `Python 3.14.10` (Windows)
- **Command:** `python -O -u -B -W error verify.py` (executed inside frozen directory with `-B` preventing bytecode writes)
- **Run 1 (concurrent with Tectonic):** Exit code `0`, internal runtime `17335 ms`, wall time `17740 ms` (Stages: `963 ms`, `189 ms`, `15825 ms`, `356 ms`).
- **Run 2 (solo uncontended):** Exit code `0`, internal runtime `13225 ms`, wall time `13642 ms`.
- **Exact stdout (Run 2):**
  ```text
  ================================================================================================
  EXACT INTEGER VERIFICATION: Cyclotomic Gauss-Sum p-Adic Valuation Lattices
  ================================================================================================
    [PASS] Section 2 (Theorem 1: Inertia Rigidity, O_E-CRT, F_27 +1 & F_25 p=5 Jumps) (1319 ms)
           -> F_27 (100 Stickelberger, 228 pairs, 52x24x24 Bareiss, 5 CRT, 120 Z-pairs) + F_7 (10 Stickelberger) + F_25 (92 Stickelberger, multi-layer reg, H_* 32x32 Bareiss, 253-pair/36-SNF)
    [PASS] Section 3 (Prop 2 & Theorems 2-3: Integral-Axis Saturation & F_16 Separations) (184 ms)
           -> F_27 GL_4(Z_3) + F_16 (28 Stickelberger, {1,7} non-sat, {1,7,2} rank 3<8 sep, GL_8, explicit synthetic det=-2, W_5 d_min=5)
    [PASS] Section 4 (Theorem 4: Complete F_16 Spectrum, Non-Matroidality, & F_64 J_11) (11574 ms)
           -> D_16=[2, 3, 4, 5] (90 cases + (1,18) SNF + false-pos depths 4,5,12,18) & F_64 (372 Stickelberger, J_11 6/6 axes, 66/66 dets, exact gap=5)
    [PASS] Section 5 (Theorem 5: Uniform Infinite Non-Matroidal Tower f=6r & J'_11) (146 ms)
           -> f=6,12,18 tower invariants (g=6,144,7776) + 36 direct F_64 & 20736 f=12 wt_2 audit + 252 Galois ids + J'_11 (6/6 axes, 65/66 mod 512, 66/66 mod 2^19)
  ================================================================================================
  ALL 4/4 VERIFICATION STAGES PASSED (exact integer arithmetic, 602 Stickelberger congruences) in 13225 ms.
  Scope: Pure algebraic number theory / p-adic lattice results; ordinary BPP vs BQP remains OPEN.
  ================================================================================================
  ```
- **Independent static & primitive checks on [verify.py](../verify.py):**
  - AST audit: `0` `ast.Assert` nodes, `0` float literals, `0` `float`/`complex`/`round` calls, `0` true-division `/` operators, `0` Python 3.11+ syntax features, `266` `check()` calls, `3` stdlib-only imports (`itertools.combinations`, `math.gcd`, `time`), `42/42` top-level defs and `24/24` class methods referenced (zero dead code).
  - Under `-O` (`__debug__=False`), verified directly that `check(False, ...)` raises `RuntimeError` and `check(1, ...)` / `check(None, ...)` raise `TypeError`.
  - Independent randomized cross-check of `det_mod_pk` against `bareiss_det_int` across `300/300` heavily $p$-divisible matrices ($n \in \{2,3,4,5\}$, $p \in \{2,3,5\}$, $k \in \{4,6,9\}$): `300/300` exact matches.
  - Line-by-line correspondence verified between [manuscript.tex](../manuscript.tex) (Propositions 1–2, Lemma 1, Theorems 1–5, Remarks 1–4, Tables 1–2, Section 6 inventory) and [verify.py](../verify.py) (including all concrete polynomials, profiles, Bareiss norms, $A/R \bmod 512$ entries, $W_5$/$J_{11}$/$J'_{11}$ deletion determinants, Table 1 orbit counts, false-positive depth $4/5/12/18$ separation, $4$-case $\mathbb{F}_{64}$ gap-$5$ closure, and $252$ unreduced $\mathbb{Z}[\zeta_{63}]$ Galois identities).

### 3.3 Isolated Deterministic Tectonic PDF Rebuild

- **Tool:** `tectonic` (`Tectonic 0.17.0`)
- **Environment:** `$env:SOURCE_DATE_EPOCH = "1797465600"` (`2026-12-17T00:00:00+00:00`), executed in two clean external `$env:TEMP` directories containing only a copy of `manuscript.tex` (deleted after audit).
- **Rebuild 1 (`tectonic.exe manuscript.tex`):**
  - Exit code: `0` | Wall time: `10259 ms`
  - Key output: `note: Rerunning TeX because "manuscript.out" changed ...` / `note: Writing manuscript.pdf (240.9384765625 KiB)`
  - Rebuilt SHA-256: `a4bf2815c861a1e7ec4601bb61b433dba8b46421e271873bfd2fb7086426d9b0` (`246,721` bytes) — **bit-for-bit match = `True`**.
- **Rebuild 2 (`tectonic.exe --keep-logs --print manuscript.tex`):**
  - Exit code: `0` | Wall time: `9822 ms`
  - Rebuilt SHA-256: `a4bf2815c861a1e7ec4601bb61b433dba8b46421e271873bfd2fb7086426d9b0` — **bit-for-bit match = `True`**.
  - Full `manuscript.log` scan (`(?i)(warning|error|overfull|underfull|missing|undefined|multiply|rerun|fatal)`): `0` TeX/LaTeX/hyperref/font/box warnings (the 6 regex matches were only standard package info lines for `infwarerr.sty` and `rerunfilecheck.sty` confirming `File manuscript.out has not changed`); output `19 pages`, `183,340`-byte XDV.

### 3.4 Text Hygiene, Metadata Validation, and Raw + Decompressed PDF Leak Scan

- **Text hygiene (all 9 text files):** 9/9 valid UTF-8, `0` UTF-8 BOMs, `0` CR/CRLF bytes, 9/9 end with a single LF (no double trailing LF), `0` control characters, `0` tabs, `0` trailing spaces. Non-ASCII bytes appear only as expected UTF-8 typography in `LICENSE` (official CC BY 4.0 curly quotes on line 381) and `README.md` (`·`, `–`); all other 7 text files (`manuscript.tex`, `verify.py`, `.zenodo.json`, `CITATION.cff`, `lean-certification-plan.md`, `.gitattributes`, `.gitignore`) are 100% pure ASCII.
- **Metadata & schema cross-checks:**
  - [.zenodo.json](../.zenodo.json) parses cleanly as valid JSON; HTML `<p>` description has balanced tags and `0` unescaped `<`/`>`/`&` characters; title, creator, ORCID (`0009-0002-9123-7435`), license (`cc-by-4.0`), version (`1.0.0`), date (`2026-12-17`), and all 12 DOIs + GitHub `v1.0.0` URL match `manuscript.tex`, `CITATION.cff`, and `README.md`.
  - [CITATION.cff](../CITATION.cff) conforms to CFF 1.2.0 fields (`cff-version: "1.2.0"`, SPDX `CC-BY-4.0`, full HTTPS ORCID, valid `preferred-citation.type: unpublished`).
- **Leak scan & PDF structural audit:**
  - Scanned all 9 text files, raw non-stream PDF bytes, and all `71/71` FlateDecode-decompressed PDF streams against local paths (`<local-path-and-token-leak-pattern>`, `<macos-home-prefix>`, `/home/`, `<local-path-and-token-leak-pattern>`, `AppData`, `QuantyraTools`, `SpaceProofs`), staging/review markers (`bqp-standalone-release`, `frozen/`, `round-0`, `ac5292685f`, `TODO`/`FIXME`/`WIP`/`TBD`), AI model/vendor names, credentials/secrets, localhost IPs, and email addresses: **`0` hits** across every text file, raw non-stream PDF bytes, and all `71/71` decompressed PDF streams.
  - Decoded PDF metadata (Object stream 70): `Creator(LaTeX with hyperref)`, `Producer(xdvipdfmx (0.1))`, `CreationDate(D:20261217000000-00'00')`, exact UTF-16BE `Title` and `Author` (`Daniel Fredriksen`), `19` `/Type /Page` objects, `6` clean section bookmark titles, and `16` intact `/URI` links.

### 3.5 Operations Not Performed / Limitations

- No files in the frozen directory were edited, created, or deleted; no git writes or external network/web/publishing calls were performed; no subagents were invoked.
- Live external web/DOI/arXiv resolution and external human peer review were not performed under this lens; Lean 4 formalization has not been started (`formal_coverage = 0`), and ordinary $\mathrm{BPP}$ versus $\mathrm{BQP}$ remains strictly open.
