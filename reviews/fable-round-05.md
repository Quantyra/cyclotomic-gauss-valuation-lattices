# Round-05 review — `cyclotomic-gauss-valuation-lattices` — lens: PROOFS AND QUANTIFIERS (fable)

## 1. Verdict

**GO-WITH-NOTES**

## 2. Severity tally

**BLOCKER: 0 | MAJOR: 0 | MINOR: 4**

I found no error in any theorem, lemma, proposition or proof step. The four MINOR items are wording and citation precision; the NOTE items are optional tightenings.

I did **not** execute `verify.py`, did not rebuild the PDF, did not check any SHA-256, and did no web research. Every statement below about what the script "checks" is from reading its source, not from a run.

## 3. Findings

### MINOR

1. **Abstract implies the spectrum was certified by the SNF threshold** — `manuscript.tex` l.41 ("Third, via … a certified sufficient Smith-lifting SNF threshold at (1,18)/(18,1) … we determine the complete minimal-support spectrum"); same wording in `.zenodo.json` and README item 3.
   - The 90-case enumeration runs entirely on the tracked-precision kernel criterion of Lemma 1(1) (`_saturates_f16` / `_ker_basis_mod2_from_4xk`).
   - The depth-18 SNF test is replayed on only five witnesses, their single deletions, and the one false positive. Section 6(d) (l.448) and the Table 1 caption (l.307) say this correctly.
   - Fix: "…minor bound, which certifies a tracked-precision kernel enumeration (with a sufficient SNF threshold at (1,18)/(18,1) replayed on representative witnesses), we determine…".

2. **"602 leading-residue congruences" overstates the p=2 cases** — l.41, l.445; README "Reproducibility"; `.zenodo.json`.
   - For p=2, D=1 and the congruence G/π^s ≡ −1 (mod P) is automatic once v=s. So 400 of the 602 (F_16: 28, F_64: 372) are valuation checks only.
   - The F_64 loop makes this visible: it tests `rem_g == (1 << s2,)` mod 2^(s2+1), and the following "shifted" check is implied by it.
   - Fix: "602 Stickelberger valuation checks, of which the 202 odd-p cases also test the leading residue".

3. **Theorem 2(3) multi-class claim d_min = gr is proved in one sentence** — l.190, proof l.199. The claim is true, but both directions need an argument the text does not give:
   - Lower bound: for a target taking class c at every prime, Theorem 1(2) forces the class-c sub-combination to carry the valuation at every prime, so J ∩ W_c saturates class c and has at least g elements.
   - Upper bound: for a mixed target, let each class realise T_j where it is selected and b_{j,c}+eN (N large) elsewhere. This is possible because each class saturates.
   - Fix: add those two sentences.

4. **Yamamoto attribution (from memory, not checked against the source — literature lens should confirm)** — l.46, l.450, `\bibitem{yamamoto66}`.
   - My recollection is that the 1966 J. Combin. Theory paper proves Hasse's conjecture up to sign / for ideals.
   - The sign-ambiguity counterexample for Gauss sums as numbers is, as I recall, Yamamoto's 1975 paper "The gap group of multiplicative relationships of Gaussian sums" (Symposia Math. XV).
   - If so, "Yamamoto [1966] refuted…" cites the wrong paper. Fix: cite the 1975 paper for the refutation, or reword to "proved up to sign [1966]; the sign ambiguity is genuine [1975]".

### NOTE (not counted)

5. **Generality beyond ℓ = q−1 is proof-only.** All five example fields have ℓ=q−1 (k=1, d_p=f). The k>1 form of m in Theorem 1 (l.98, l.128) and the d_p<f cases of Theorem 2 are never exercised by `verify.py`. I checked the order computation ℓ/gcd(ℓ, kℓ/(p−1)) = (p−1)/gcd(k,p−1) by hand and it is correct. A sentence in Section 6 saying this would be honest.
6. **Stickelberger labeling, l.62.** ω_u takes values in μ_{q−1}, which is not in L when ℓ<q−1; the statement is implicitly about a prime of Q(ζ_{q−1}, ζ_p) above P_u. This is harmless (that extension is unramified at p and A depends only on u) but deserves a clause.
7. **π at p=2, l.59 vs eq. (3) l.70.** π is defined only for p≥3, yet (3) is used at p=2. State π := −2 (as `verify.py` does) or 2.
8. **Theorem 2(2b), l.197.** "L_{J_0}=L_S, so d_min(S) ≤ r" silently uses that saturation depends only on the Z_p-module L_J (immediate from part (1)). Say so.
9. **Theorem 2(2c), l.188.** "every column of A_j(J) lies in u_j Z_p" should read "every entry A_{j,w} ∈ O_j".
10. **Theorem 4(2) proof, l.325.**
    - The O_7 / baseline (3,1) case is covered only by "resp."; the script does check the dual ranks.
    - The claim ker C^(1) = ker C^(7) for h ∈ {0,5,10} has no reason given. The reason is that the twists reduce to 1, or to {ζ_3^{-1}, ζ_3^{-2}}, which are Z_2-independent at both primes.
    - The enumeration (`extreme_supports == 0`) backs the conclusion.
11. **Theorem 5, l.399–401.** "Normalized column" here means the common-baseline G/2 normalization, declared only in Theorem 4(3) (l.283–290). Restate it.
12. **Deletion-determinant lists, l.346 and l.423.** The mod-512 values depend on row order and sign convention; only nonvanishing and v_2 are invariant. Say "in the row order of `verify.py`".
13. **Remark 1(3), l.152 and Section 6(b), l.446.** The script runs SNF on 36 of 253 pairs; the other 217 are excluded by the inertia argument, not by computation. The paper's hand proof already kills all 253, so this is fine. Running SNF on all 253 (M=2, cheap) would make the check assumption-free.
14. **Sharpness for odd p, l.119 and l.130.** A non-degenerate p=5 three-term witness already sits in the data: G_2 + 2G_6 + G_3 at P_1 over F_25 has m_0=2 and v=3, by the values the script checks in its multi-layer regression. Citing it would strengthen "sharp" beyond p=3 plus the telescoping identity.
15. **README / l.444, "CPython 3.14.10".** I cannot confirm this patch release exists as of the paper date; please confirm the version string.
16. **Not verifiable from the packet:** README's PDF SHA-256, "19 pages", runtimes, the GitHub `v1.0.0` URL in `.zenodo.json`, and "arXiv:2512.12127v2 (revised October 2026)".

### Wrapper consistency

`README.md`, `.zenodo.json`, `CITATION.cff` and `lean-certification-plan.md` match the manuscript on every theorem statement, constant and count I compared. No overclaims beyond MINOR 1 and 2, which they inherit.

- The BPP-vs-BQP-open, AI-assisted, not-Lean (`formal_coverage = 0`), not-peer-reviewed disclaimers appear in all four wrappers and at l.41 and l.451.
- The 12 DOIs in `.zenodo.json` match the bibliography as given in the packet; Berndt–Evans–Williams has no DOI and is correctly absent.

## 4. Verification scope

### Proofs checked line by line (all found correct)

| Item | What I confirmed |
|---|---|
| Setup, eqs. (1)–(4) | Twist identity, sign convention −D⁻¹ for G = +Σ, Hensel-factor min formula, norm formula |
| Prop. 1(1)–(3) | σ_b action, x→x^p invariance, twisted criterion ℓ ∣ h(p−1)w, bracket 1+(p^k−1)η is p^k or a unit |
| Thm 1(1)–(3) | m = \|χ(F_p^×)\|, both equivalences, ratio in K_0, class-distinct residues mod e, least-index j_* rule including empty classes and p=2,3 edge cases, three-term necessity, CRT sufficiency with selectors in O_{K_0} |
| Remark 1 | All F_27 and F_25 profiles recomputed from digit sums; D-collisions; τ_{−1} argument including the 3∤a step; the 2-weight impossibility of (5,6,6,6) |
| Prop. 2 | p^M-periodicity, inclusion–exclusion, M formula |
| Thm 2 | Compactness direction, "non-multiple of p ⇔ unit" (uses unramifiedness), rank–nullity bound, Nakayama bound, C⁻¹ ∈ M_g(Q_p ∩ O_j) argument, canonical case |
| Thm 3 | N(2,3)=8 and N(1,4)=32 recounted by hand; no-cancellation arguments; cofactor-kernel construction with v_2(x_5)=6; both unit axes for W_5 |
| Lemma 1 | M = VC, generalized Cramer identity, Hadamard ≤16 → norm ≤2^32 → v ≤ 8, +8 from D; determinantal-ideal induction (i)–(iii); Smith exponent ≤10 via 4·im(C) ⊆ im(A) ⊆ im(C); depths 12 and 18 |
| Thm 4 | J_2, J_5 kernel vectors and parities; six attainable baselines; missing-coordinate equations; λ_t, ν_t formulas and integrality for all six t; all four cases of the gap-5 closure |
| Thm 5 | Orbit sizes, gcd(u_b, ℓ)=1, u_b = 2·odd>1, A ≡ I, ρ ≡ C mod 4, τ(R̃)=R̃P_τ⁻¹ entrywise, row-proportionality contradiction, closed form (x,y,λ) with λ integral, all three deletion types, φ(ℓ)>√ℓ |

The unbounded-gap statement is fully analytic. Nothing in Theorem 5 is extrapolated from the f=6,12,18 checks, and the paper says so (l.419, l.449).

### Hand recomputations against pinned values

- A·R ≡ I mod 512: entries (1,1) and (1,2) from the printed A and the script's `exp_r512`.
- Rows 2, 3 and 6 of A mod 512 re-derived from row 1 via the orbit of u_i·w_j.
- Row sum of A ≡ 3, and C_3 ≡ 178 with v_2 = 1.
- e_t = (1,0,0,1,3,2) and the max-valuation vectors (3,3,3,2,3,3) and (3,3,3,3,3,3).
- J_11 deletion determinant for w=3 at t=1: 144.
- J'_11 determinants for w=10 (416) and w=3 (504) at t=1.
- The (w=26, t=5) pair: v_2(det) = 10, consistent with 95,232 = 2^10·93, and exactly 1024 solutions mod 512, all with x, y even.
- Tower table: φ(4095)=1728, φ(262143)=139968, giving g=144 and 7776.
- 228 colliding pairs = 4·57; 602 = 10+28+92+100+372.

### Manuscript ↔ `verify.py` correspondence (by reading)

- **Pinned values are regression pins, not unverified hardcodes.** Every numeric claim in the manuscript that cites the script has a matching `check` comparing a computed value to the pin (determinant lists, norm cofactors, counts, Table 1).
- **Routines read for correctness:** `det_mod_pk`, `snf_lattice_index_mod`, `count_lattice_realizations`, `valuation_at_prime`, `to_pi_basis` and the tracked-precision eliminator. The precision accounting in the J_11 / J'_11 axis checks is adequate (≥2^15 in every case).
- **Proved but not machine-checked:**
  - the Hadamard bound ≤8 on minors of C (only a runtime cap `total_piv_v ≤ 16`);
  - the kernel coincidence in Theorem 4(2);
  - Theorem 1 and Theorem 2 in general;
  - everything at f=18 beyond arithmetic invariants;
  - A ≡ I at f=12, which is conditional on Stickelberger (disclosed).

### Tools used and limitations

- The only tool used was `Read`, on the frozen copy: `manuscript.tex` l.1–453 and `verify.py` l.640–699. No shell, no writes, no git, no subagents, no external services.
- The frozen `manuscript.tex` l.1–453 agrees with the packet on visual comparison only; I did not hash it and did not re-read the bibliography (l.454–524) from disk.
- `verify.py` findings cite function names rather than line numbers, because I audited it from the packet text.
- This is one model's informal read. It is not a formal verification and does not replace the AGY execution lens or the Grok literature lens.
