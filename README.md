# Integral-Axis Saturation and Unbounded Same-Pool Non-Matroidality of Multi-Weight Cyclotomic Gauss-Sum $p$-Adic Valuation Lattices

**Author:** Daniel Fredriksen (Quantyra Inc., ORCID [0009-0002-9123-7435](https://orcid.org/0009-0002-9123-7435)) · [Manuscript](manuscript.pdf) · [LaTeX source](manuscript.tex) · [Prospective Lean plan](lean-certification-plan.md) · [Exact verifier](verify.py)

## Summary

This standalone preprint package develops an exact theory of the joint multi-prime $p$-adic valuation profiles $(v_{P_1}(H), \dots, v_{P_g}(H))$ realized by additive linear combinations $H = \sum_{w \in W} c_w G_w(t)$ of twisted and untwisted multiplicative Gauss sums over finite extension fields $\mathbb{F}_{p^f}$ inside $L = \mathbb{Q}(\zeta_\ell, \zeta_p)$ ($\ell \mid p^f - 1$, $\gcd(\ell, p) = 1$):

1. **Inertia-character rigidity and unramified CRT classification (Proposition 1 & Theorem 1):** Proves that for any unramified coefficient ring $R$ with $\mathcal{O}_{K_0} \subseteq R \subseteq \mathcal{O}_E = \mathbb{Z}[\zeta_\ell]$, two-term equal-valuation collisions can jump only by multiples of $e = p - 1$, gives an exact inertia-class minimum principle and complete CRT classification of realizable multi-prime valuation profiles over $R$, and exhibits genuine ramified $+1$ jumps via three terms across two inertia classes---certified over $\mathbb{F}_{27}$ by the four-prime witness $H_3 = G_5 - G_7 + G_8$ jumping solely at $P_1$ from $(3,1,1,2)$ to $(4,1,1,2)$ ($52$ exact $24 \times 24$ Bareiss norms) and over $\mathbb{F}_{25}$ by four simultaneous $p=5$ jumps hitting $(3,4,5,6)$ (certified by an exact $32 \times 32$ Bareiss norm), alongside strict Galois congruence obstructions over $\mathbb{Z}$.
2. **Exact SNF lattice counting, integral-axis saturation criterion, and $\mathbb{F}_{16}$ separations (Proposition 2, Theorems 2–3):** For rational combinations $\mathbb{Z}^{|W|}$ within a compatible inertia class, establishes an exact finite-index lattice-chain inclusion--exclusion formula via modulo-$p^M$ Smith Normal Form, a necessary-and-sufficient $p$-adic integral-axis saturation criterion ($A_j(J) K_j(J) \not\equiv 0 \pmod p$ for every $1 \le j \le g$), and general support bounds $g \le d_{\min}(S) \le \operatorname{rank}_{\mathbb{Q}_p}(A_S) \le fg$ and $|J| \ge g - 1 + \max_j r_j(J)$ with canonical $\mathrm{GL}_g(\mathbb{Z}_p)$ saturation $d_{\min} = g$. Over $\mathbb{F}_{16}$ ($g=2, f=4$), explicit twisted witnesses separate finite target realization from full saturation ($h=1$, $\{1,7\}$), separate full valuation saturation from $fg$-dimensional ambient module surjectivity ($h=5$, $\{1,7,2\}$, rank $3 < 8$), and establish a genuinely intermediate irredundant minimal support $2 = g < d_{\min}(W_5) = 5 < fg = 8$ at $h=7, W_5 = (1,2,4,8,7)$.
3. **Complete $\mathbb{F}_{16}$ spectrum, same-pool non-matroidality, and $\mathbb{F}_{64}$ witness $J_{11}$ (Lemma 1 & Theorem 4):** Proves a consistent-embedding Galois Vandermonde--Hadamard minor valuation bound ($v_2 \le 16$) certifying that exact Smith-lifting SNF realizability at $(1,18)$ and $(18,1)$ is equivalent to full saturation over $\mathbb{F}_{16}$ (cleanly rejecting the low-precision mod-$1024$ false positive $h=1, \{1,2,13,14\}$), determines the complete minimal-support spectrum $\mathcal{D}_{16} = \{2, 3, 4, 5\}$ across all $15$ twists and $6$ baselines, exhibits the first same-pool non-matroidality witness ($S = \{1,2,3,5,11,14\}$ at $h=3$ containing inclusion-minimal supports of sizes $2$ and $5$, gap $3$), and constructs a non-scalar three-twist-class $\mathbb{F}_{64}$ witness $J_{11}$ ($6 < d_{\min} = 11 < 36$, same-pool gap $5$).
4. **Uniform infinite family of unbounded same-pool non-matroidality (Theorem 5):** For every $f = 6r$ ($r \ge 1$), $\ell = 2^f - 1$, $h = \ell/3$, and $g = \varphi(\ell)/f$, constructs a single $2g$-weight pool $S_f = W \cup J$ over $\mathbb{F}_{2^f}$ containing inclusion-minimal valuation-saturating supports of sizes $g$ and $2g - 1$, proving an unbounded same-pool equicardinality gap $\operatorname{gap}(S_f) \ge g - 1 > 2^{3r-1}/(6r) - 1 \to \infty$ (with concrete levels $f = 6, 12, 18$ giving $g = 6, 144, 7{,}776$ and gaps $5, 143, 7{,}775$) via Galois equivariance $\tau(\widetilde{A}) = P_\tau \widetilde{A}$, rationality $\widetilde{p} = \widetilde{R}\widetilde{C} \in \mathbb{Q}^g$, and a single weight-$3$ correction column.

## Explicit Scope & Non-Claims

- **Ordinary BPP versus BQP remains strictly open.** This work establishes pure algebraic number theory and $p$-adic valuation-lattice theorems harvested from the Quantyra BPP/BQP exploratory research program; it makes no claim of classical or quantum circuit lower bounds, oracle separations, or cryptographic breaks.
- **Informal AI-assisted preprint:** Proofs, exposition, and executable checks were developed with AI assistance; this package is **not** Lean-formalized (see [`lean-certification-plan.md`](lean-certification-plan.md), `formal_coverage = 0`) and has **not** undergone external human peer review.

## Reproducibility

Requires Python 3.10+ (standard library only, zero external packages; **100% zero-float exact arithmetic** with zero `assert` statements---every predicate raises `RuntimeError` on failure; tested on CPython 3.14.10 and CPython 3.13.7; typical runtime ~4–5 seconds):

```bash
python -O -u -B -W error verify.py
```

`verify.py` reproduces every finite algebraic computation cited in `manuscript.tex` across four stages: (1) $\mathbb{F}_{27}$, $\mathbb{F}_{7}$, and $\mathbb{F}_{25}$ inertia/CRT checks including $52$ exact $24 \times 24$ and one $32 \times 32$ fraction-free Bareiss norm determinants; (2) modulo-$p^M$ Smith Normal Form inclusion--exclusion counts, $\mathbb{F}_{27}$ $\mathrm{GL}_4(\mathbb{Z}_3)$ saturation, and all $\mathbb{F}_{16}$ separations including $W_5 = (1,2,4,8,7)$ Hensel determinants; (3) the exhaustive $90$-case $\mathbb{F}_{16}$ minimal-support spectrum $\mathcal{D}_{16} = \{2,3,4,5\}$, Smith-lifting $(1,18)/(18,1)$ SNF replay (including the $h=1, \{1,2,13,14\}$ false-positive separation), $h=3$ same-pool non-matroidality, and the $\mathbb{F}_{64}$ witness $J_{11}$; and (4) the uniform infinite tower invariants ($f = 6, 12, 18$), $20{,}772$ Stickelberger $A \equiv I_g \pmod 2$ entries, $252$ exact $36$-coordinate $\mathbb{Z}[\zeta_{63}]$ Galois identities, and the single-correction-column witness $J'_{11}$.

To rebuild `manuscript.pdf` deterministically with Tectonic 0.17.0 using its default TeXLive 2022.0 bundle (`SOURCE_DATE_EPOCH=1797465600`, corresponding to `2026-12-17T00:00:00Z`; SHA-256 `01D22FEB3C27FA050641344830CFA05D39C60C8461625C42A0A859E74DA8EB77`, 15 pages, reproducible bit-for-bit on the same TeX bundle):

```bash
SOURCE_DATE_EPOCH=1797465600 tectonic manuscript.tex
```

On Windows PowerShell:

```powershell
$env:SOURCE_DATE_EPOCH="1797465600"; tectonic manuscript.tex
```

## License

Released under [CC BY 4.0](LICENSE).
