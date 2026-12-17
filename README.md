# Integral-Axis Saturation and Unbounded Same-Pool Non-Matroidality of Multi-Weight Cyclotomic Gauss-Sum $p$-Adic Valuation Lattices

**Author:** Daniel Fredriksen (Quantyra Inc., ORCID [0009-0002-9123-7435](https://orcid.org/0009-0002-9123-7435)) · [Manuscript](manuscript.pdf) · [LaTeX source](manuscript.tex) · [Prospective Lean plan](lean-certification-plan.md) · [Exact verifier](verify.py)

## Summary

This standalone preprint package develops an exact theory of the joint multi-prime $p$-adic valuation profiles $(v_{P_1}(H), \dots, v_{P_g}(H))$ realized by additive linear combinations $H = \sum_{w \in W} c_w G_w(t)$ of twisted and untwisted multiplicative Gauss sums over finite extension fields $\mathbb{F}_{p^f}$ inside $L = \mathbb{Q}(\zeta_\ell, \zeta_p)$ ($\ell \mid p^f - 1$, $\gcd(\ell, p) = 1$):

1. **Inertia-character rigidity and unramified CRT classification (Proposition 1 & Theorem 1):** Proves the exact twisted Frobenius-invariance criterion $G_{pw}^{(h)} = G_w^{(h)} \iff \ell \mid h(p-1)w$, proves that for any unramified coefficient ring $R$ with $\mathcal{O}_{K_0} \subseteq R \subseteq \mathcal{O}_E = \mathbb{Z}[\zeta_\ell]$ two-term equal-valuation collisions jump only by multiples of $e = p - 1$, establishes an exact inertia-class minimum principle (with the least-index $j_*$ Laurent-layer rule after leading cancellation) and complete CRT classification over $R$, and shows that for odd primes $p > 2$ three terms across two inertia classes are minimal for genuine ramified $+1$ jumps---certified over $\mathbb{F}_{27}$ by the four-prime witness $H_3 = G_5 - G_7 + G_8$ jumping solely at $P_1$ from $(3,1,1,2)$ to $(4,1,1,2)$ ($52$ exact $24 \times 24$ Bareiss norms across all $26$ twists of $H_2, H_3$) and over $\mathbb{F}_{25}$ by four simultaneous $p=5$ jumps hitting $(3,4,5,6)$ (certified by an exact $32 \times 32$ Bareiss norm), alongside strict Galois congruence obstructions over $\mathbb{Z}$.
2. **Exact SNF lattice counting, integral-axis saturation criterion, and $\mathbb{F}_{16}$ separations (Proposition 2, Theorems 2–3):** For rational combinations $\mathbb{Z}^{|W|}$ within a compatible inertia class, establishes an exact finite-index lattice-chain inclusion--exclusion formula via modulo-$p^M$ Smith Normal Form, a necessary-and-sufficient $p$-adic integral-axis saturation criterion ($A_j(J) K_j(J) \not\equiv 0 \pmod p$ for every $1 \le j \le g$), and, for every saturating compatible-inertia pool $S$, general support bounds $g \le d_{\min}(S) \le \operatorname{rank}_{\mathbb{Q}_p}(A_S) \le d_p g \le fg$ and $|J| \ge g - 1 + \max_j r_j(J)$ for every saturating subset $J \subseteq S$, with canonical $\mathrm{GL}_g(\mathbb{Z}_p)$ saturation $d_{\min}(S) = g$. Over $\mathbb{F}_{16}$ ($g=2, d_2=f=4$), explicit twisted witnesses separate finite target realization from full saturation ($h=1$, $\{1,7\}$), separate full valuation saturation from $fg$-dimensional ambient module surjectivity ($h=5$, $\{1,7,2\}$, rank $3 < 8$), and establish a genuinely intermediate irredundant minimal support $2 = g < d_{\min}(W_5) = 5 < fg = 8$ at $h=7, W_5 = (1,2,4,8,7)$.
3. **Complete $\mathbb{F}_{16}$ spectrum, same-pool non-matroidality, and $\mathbb{F}_{64}$ witness $J_{11}$ (Lemma 1 & Theorem 4):** Proves a consistent-embedding Galois Vandermonde--Hadamard minor valuation bound ($v_2 \le 16$ in the local power basis $A_u^{\mathrm{pow}}(J)$, unimodularly equivalent to pivot normalization) establishing certified sufficient uniform SNF suppression thresholds at depths $18$ and $12$ over $\mathbb{F}_{16}$ (cleanly rejecting the depth-$4$ false positive $h=1, \{1,2,13,14\}$, which already fails at depth $5$), determines the complete minimal-support spectrum $\mathcal{D}_{16} = \{2, 3, 4, 5\}$ across all $15$ twists and $6$ baselines, exhibits an explicit same-pool non-matroidality witness ($S = \{1,2,3,5,11,14\}$ at $h=3$ containing inclusion-minimal supports of sizes $2$ and $5$, exact gap $3$), and constructs a non-scalar three-twist-class $\mathbb{F}_{64}$ witness $J_{11}$ ($6 < d_{\min} = 11 < 36$, exact same-pool gap $\operatorname{gap}(W \cup J_{11}) = 5$, including the $4$-case upper-bound closure on $W \cap J_{11}$).
4. **Uniform infinite family of unbounded same-pool non-matroidality (Theorem 5):** For every $f = 6r$ ($r \ge 1$), $\ell = 2^f - 1$, $h = \ell/3$, and $g = \varphi(\ell)/f$, constructs a single $2g$-weight pool $S_f = W \cup J$ over $\mathbb{F}_{2^f}$ containing inclusion-minimal valuation-saturating supports of sizes $g$ and $2g - 1$, proving an unbounded same-pool equicardinality gap $\operatorname{gap}(S_f) \ge g - 1 > 2^{3r-1}/(6r) - 1 \to \infty$ (with concrete levels $f = 6, 12, 18$ giving $g = 6, 144, 7{,}776$ and gaps $5, 143, 7{,}775$) via Galois equivariance $\tau(\widetilde{A}) = P_\tau \widetilde{A}$, rationality $\widetilde{p} = \widetilde{R}\widetilde{C} \in \mathbb{Q}^g$, and a single weight-$3$ correction column.

## Explicit Scope & Non-Claims

- **Ordinary BPP versus BQP remains strictly open.** This work establishes pure algebraic number theory and $p$-adic valuation-lattice theorems harvested from the Quantyra BPP/BQP exploratory research program; it makes no claim of classical or quantum circuit lower bounds, oracle separations, or cryptographic breaks.
- **Informal AI-assisted preprint:** Proofs, exposition, and executable checks were developed with AI assistance; this package is **not** Lean-formalized (see [`lean-certification-plan.md`](lean-certification-plan.md), `formal_coverage = 0`) and has **not** undergone external human peer review.

## Reproducibility

Requires Python 3.10+ (standard library only, zero external packages; written with zero floating-point operations and zero `assert` statements---every predicate raises `RuntimeError` on failure; tested on CPython 3.14.10 and CPython 3.13.7; runtime is machine- and load-dependent, typically ~6–14 seconds on tested environments):

```bash
python -O -u -B -W error verify.py
```

`verify.py` executes four exact-integer verification stages matching the coverage inventory in Section 6 of `manuscript.tex`: (1) all $602$ direct Stickelberger valuation and leading-residue congruences across all nontrivial weights and primes of $\mathbb{F}_7$ ($10$), $\mathbb{F}_{16}$ ($28$), $\mathbb{F}_{25}$ ($92$), $\mathbb{F}_{27}$ ($100$), and $\mathbb{F}_{64}$ ($372$), plus $\mathbb{F}_{27}$ ($228$ colliding pairs, $52$ exact $24 \times 24$ Bareiss norms on $H_2, H_3$, $5$ $\mathcal{O}_E$-CRT targets with Bareiss norms, $120$ $\mathbb{Z}$-pairs and $2$ three-weight repair Bareiss norms) and $\mathbb{F}_{25}$ (the multi-layer regression $G_2 + 2G_6 + G_3 + G_4$, $H_\star, H_{\mathrm{ur}}, H_{\mathbb{Z}}$ with $32 \times 32$ Bareiss norms, and inertia-pruned SNF across $253$ pairs / $36$ surviving pairs); (2) modulo-$p^M$ SNF inclusion--exclusion vs. brute force, $\mathbb{F}_{27}$ $\mathrm{GL}_4(\mathbb{Z}_3)$ saturation (with Bareiss norms), all $\mathbb{F}_{16}$ separations (with $8 \times 8$ Bareiss norms on $\{3,5\}$ and $\{1,7\}$), explicit synthetic block checks, and $W_5 = (1,2,4,8,7)$ ($10$ Hensel determinants mod $1024$ and explicit $\mathbb{Z}^5$ realizations); (3) the exhaustive $90$-case $\mathbb{F}_{16}$ spectrum $\mathcal{D}_{16} = \{2,3,4,5\}$ via tracked-precision unimodular elimination, direct high-depth SNF $(1,18)/(18,1)$ replay on five representative minimal witnesses and their deletions plus the $h=1, \{1,2,13,14\}$ false positive at depths $4, 5, 12, 18$, and $\mathbb{F}_{64}$ $J_{11}$ ($6/6$ unit axes, $66/66$ deletion determinants, and the $4$-case exact gap-$5$ closure); and (4) the uniform infinite tower invariants ($f = 6, 12, 18$), $20{,}772$ Stickelberger $A \equiv I_g \pmod 2$ entries, $252$ exact $36$-coordinate $\mathbb{Z}[\zeta_{63}]$ Galois identities, independent modular inversion checks $\tau(A)^{-1} = R P_\tau^{-1}$, and the single-correction-column witness $J'_{11}$ ($6/6$ axes and $66/66$ determinants).

To rebuild `manuscript.pdf` deterministically with Tectonic 0.17.0 using its default TeXLive 2022.0 bundle (`SOURCE_DATE_EPOCH=1797465600`, corresponding to `2026-12-17T00:00:00Z`; SHA-256 `C3998A91BDDC2782EDC0A189763C6B428AD2968EC9BB4746706853CA1BA6FAA5`, 17 pages, reproducible bit-for-bit on the same TeX bundle):

```bash
SOURCE_DATE_EPOCH=1797465600 tectonic manuscript.tex
```

On Windows PowerShell:

```powershell
$env:SOURCE_DATE_EPOCH="1797465600"; tectonic manuscript.tex
```

## License

Released under [CC BY 4.0](LICENSE).
