I'll check the cited primary sources against what the manuscript attributes to them, and read the omitted middle of the paper where the infinite-family argument sits.

**Verdict: `GO-WITH-NOTES`**

**Severity tally: `BLOCKER: 0 | MAJOR: 0 | MINOR: 1`**

The inertia-rigidity statement, the least-index Laurent rule, the intermediate-ring CRT classification, the integral-axis criterion and support bounds, the F₁₆ baseline list, and the f = 6r gap proof are consistent with their hypotheses. Prior-work attributions match what those sources actually prove. Ordinary BPP versus BQP is stated as strictly open, and the AI-assisted / non-Lean / non-peer-reviewed status is the same in `manuscript.tex`, `README.md`, `CITATION.cff`, `.zenodo.json`, `lean-certification-plan.md`, and `verify.py`. This lens did not re-run `verify.py`.

## Findings

1. **MINOR.** `manuscript.tex`, introduction and Section 6 literature paragraph, citation of Ireland–Rosen, Chapter 14, as a source for the leading-residue congruence beside Berndt–Evans–Williams §11.2. The displayed congruence is
   \[
   \frac{G_w(1)}{\pi^{s_p(A_w^{(u)})}}\equiv -D(A_w^{(u)})^{-1}\pmod{P_u}.
   \]
   Ireland–Rosen, 2nd ed., Chapter 14 is titled “The Stickelberger Relation and the Eisenstein Reciprocity Law.” Its main theorem is the ideal factorization. The general leading congruence is posed in that chapter as an exercise, and the exercise form quoted in secondary indexes is \(g_a\equiv(-1)^{a+1}\lambda^a/a!\), not a uniform minus. The uniform-minus shape is the classical congruence as quoted by Blache for \(G=\sum\chi\psi\) (Acta Arith. 118 (2005), the finite-field case of his level-1 statement), and it is exactly the predicate in Section 6: \(v_{P_u}(G_w(1)+D^{-1}\pi^{s_p})>s_p\). Berndt–Evans–Williams §11.2 is the direct textbook citation; Washington, Chapter 6, is correctly reserved for the ideal factorization.
   **Fix:** Point the leading-residue clause at Berndt–Evans–Williams §11.2, keep Ireland–Rosen, Chapter 14, with Washington for the ideal relation, and add one sentence that the uniform minus is for \(G_w=\sum\chi^w\psi_0\) and \(\pi=\zeta_p-1\) (for \(p=2\), \(D=1\) and the uniformizer is 2).

2. **NOTE.** Abstract, `.zenodo.json`, and the “whence” sentence write \(g\le|J|\le\operatorname{rank}_{\mathbb{Q}_p}(A(J))\). Theorem 2, `README.md`, and `lean-certification-plan.md` write \(g\le|J|=d_{\min}(J)\le\operatorname{rank}\). Both are true: if \(J\in\mathcal{M}(S)\), then \(\mathcal{M}(J)=\{J\}\). Nakayama actually forces the sharper equality \(|J|=\operatorname{rank}_{\mathbb{Q}_p}(A(J))\) for inclusion-minimal \(J\), because a proper \(\mathbb{Z}_p\)-generating subset would still saturate. The examples match that equality (\(W_5\) has \(\mathbb{F}_2\)-rank 5; \(|J_{11}|=11\)).
   **Fix:** Use one chain everywhere: \(g\le|J|=\operatorname{rank}_{\mathbb{Q}_p}(A(J))\le d_p g\le fg\).

3. **NOTE.** Davenport–Hasse, J. Reine Angew. Math. 172, 151–182, is year 1935 on the De Gruyter DOI `10.1515/crll.1935.172.151` and in EUDML. Yamamoto’s own reference list, as reprinted by ScienceDirect, prints 1934. The manuscript follows the publisher year. No change required.

4. **NOTE.** Search absence is not a novelty certificate. Within the sources below, none states the inverse minimal-support problem or \(\operatorname{gap}(S_f)=g-1\to\infty\). The manuscript’s “to our knowledge” and the explicit refusal to deduce same-pool non-matroidality from valuated bimatroids match those abstracts. That is the right strength.

No complexity, cryptographic, or BQP claim appears in the theorems. Open problems (i)–(iii) in Section 6 are number-theoretic and stay inside the stated scope.

## Prior work, as checked

| Source | Bibliographic check | What it proves, against what is attributed |
|---|---|---|
| Stickelberger, Math. Ann. 37 (1890), 321–367, doi `10.1007/BF01721360` | Title, year, pages, DOI match | Ideal factorization of Gauss sums (and the classical congruence tradition). Used as input, not as the multi-weight theorem. |
| Washington, *Introduction to Cyclotomic Fields*, 2nd ed., GTM 83, 1997, doi `10.1007/978-1-4612-1934-7` | Chapter 6 is “Stickelberger’s Theorem” (§6.1–6.2, pp. 87–112). Chapter 15 only revisits it for the main conjecture | “Ch. 6” for ideal factorizations is right. |
| Ireland–Rosen, 2nd ed., GTM 84, 1990, doi `10.1007/978-1-4757-2103-4` | Chapter 14 is the Stickelberger relation | See Finding 1. |
| Berndt–Evans–Williams, *Gauss and Jacobi Sums*, Wiley 1998, CMS Monographs vol. 21 | Contents: §11.2 “Stickelberger’s congruence for Gauss sums,” p. 344; §11.3 Davenport–Hasse product formula | Right pointer for the congruence. |
| Gross–Koblitz, Ann. of Math. (2) 109 (1979), no. 3, 569–581, doi `10.2307/1971226` | Opens “Let \(p\) be an odd prime.” Their Gauss sum is \(g=-\sum\) | The manuscript’s “odd \(p\), context only, not an input to the \(p=2\) proofs” is accurate. |
| Yamamoto, J. Combin. Theory 1 (1966), no. 4, 476–489, doi `10.1016/S0021-9800(66)80018-2` | Title, year, pages, DOI match | Secondary accounts (explicit product-formula papers citing him) agree: the ideal form of Hasse’s conjecture follows from the norm relation and Davenport–Hasse; the numerical form fails by a sign ambiguity at order 12. Primary PDF was not read. |
| Davenport–Hasse, Crelle 172 (1935), 151–182 | Title and DOI match | Cited only for that ideal/product input. Correct. |
| Cramer–Ducas–Peikert–Regev, EUROCRYPT 2016, LNCS 9666, doi `10.1007/978-3-662-49896-5_20` | Authors, year, title, DOI match | Cited as cyclotomic ideal-lattice background. The manuscript disclaims cryptographic consequences. That matches the paper’s scope. |
| Katz–Langevin–Lee–Sapozhnikov, J. Number Theory 181 (2017), 1–26, arXiv `1608.04047`, doi `10.1016/j.jnt.2017.05.020` | Authors, year, pages, DOI match | Minimum \(p\)-adic valuation of one Weil sum \(W_{F,d}(a)=\sum\psi(x^d-ax)\), with \(V_{F,d}\le(2/3)[F:\mathbb{F}_p]\). Not joint profiles of several Gauss sums and not support saturation. “Complementary, via Stickelberger” is fair. |
| Wu–Li–Wang–Yip, Proc. AMS 153 (2025), no. 4, 1411–1424, arXiv `2404.15063`, doi `10.1090/proc/17168` | Authors, year, pages, DOI match | Exact complex determinants of matrices \((G_q(\chi^{2i+2j}))\) for odd \(q\). Not 2-adic saturation or gaps. |
| Blache, Acta Arith. 118 (2005), no. 1, 11–26, doi `10.4064/aa118-1-2`, arXiv `math/0303226` | Publisher, EUDML, and the DOI say volume 118. One DML record says 117; that record is the error | Stickelberger congruence for Gauss sums of level \(\ell\), additive characters of order \(p^\ell\). “Higher-level \(p\)-adic Gauss sums” is accurate and does not subsume Theorems 1–5. |
| El Maazouz, Alg. Stat. 13 (2022), no. 1, 1–18, arXiv `2101.00767`, doi `10.2140/astat.2022.13.1` | Author “Yassine El Maazouz,” pages, DOI match | Gaussian entropy map on a local field determines the valuation pushforward of one multivariate Gaussian measure. |
| Elmaazouz, arXiv `2512.12127v2`, revised 29 Oct 2026 (PDF date line 30 Oct 2026) | v2 is in the search index. Author line on v2 is “Yassine Elmaazouz” | Tropicalization of one fixed lattice via the entropy polynomial of minor valuations; finitely generated tropical semimodule; extension to valuated bimatroids. Valuated-matroid bases stay equicardinal. This is not the inverse problem of which subsets of a fixed Gauss-column pool saturate every block axis. The manuscript’s contrast sentence is accurate. Citing “revised October 2026” and recording both spellings is right. |

## Adversarial checks that held

**Theorem 1(2), least index \(j_*\).** Distinct inertia classes have distinct residues modulo \(p-1\). After the leading layer \(L_{m_0}\) vanishes, each later raw layer \(L_{m_0+j}\) sits in a different class, and a vanished class jumps by at least \(p-1\). So the first surviving \(j_*\in\{1,\dots,p-2\}\) is the valuation, and if none survives then \(v\ge m_0+(p-1)\). The \(\mathbb{F}_{25}\) sum \(G_2+2G_6+G_3+G_4\) (two live layers, \(j_*=1\), value 3 rather than 4) is a counterexample to any non-minimal-index reading, and the theorem states the least index. Two terms cannot make a genuine \(+1\) for odd \(p\): different classes do not cancel, and same-class \(O_E\) collisions move by multiples of \(e=p-1\). The identity \(G_1(1)-G_p(1)+G_2(1)=G_2(1)\) is correctly marked degenerate; \(H_3\) is the non-degenerate witness. Norm arithmetic is consistent: over \(\mathbb{F}_{27}\), \(d_3=3\) and \(3(4+1+1+2)=24\), \(3(3+1+1+2)=21\); over \(\mathbb{F}_{25}\), \(d_5=2\) and \(2(3+4+5+6)=36\).

**Theorem 1(3).** Sufficiency builds CRT selectors in \(O_{K_0}\), hence in every intermediate \(R\). Necessity is the minimum principle, so every such \(R\) realizes the same full product of rays. Rational \(\mathbb{Z}\)-coefficients are not given that claim; the \(\tau_{-1}\) obstruction is stated separately.

**Theorem 2.** For unramified \(O_j\), nonzero mod \(p\) is the same as being a unit, so \(A_j K_j\not\equiv 0\pmod{p}\) is the right kernel test. The synthetic \(\mathbb{Z}_2[\alpha]/(\alpha^2+\alpha+1)\) pair with \(\det B_1=-2\) is labeled synthetic and really does separate residue axes from integral saturation. The gap bound \(\operatorname{gap}(S)\le(d_p-1)g\) is an upper bound, not a claim of sharpness; Section 6 asks whether \((f-1)g\) is approachable.

**Lemma 1.** Hadamard gives \(|\sigma(\det)|\le 4^{4/2}=16\), so \(|N_{\mathbb{Q}(\zeta_{15})/\mathbb{Q}}|\le 16^8=2^{32}\). That does cap \(v_2(N)\le 32\), hence each of \(v_{P_1},v_{P_7}\le 8\), and four diagonal factors of valuation at most 2 add at most 8, total \(\le 16\). The Smith comparison \(4\operatorname{im} C\subseteq\operatorname{im} A\subseteq\operatorname{im} C\) gives largest exponent \(\le 10\), so raw depth 12 already lifts; depth 18 is the looser minor bound. Depth 4 is explicitly a false positive on \(h=1\), \(\{1,2,13,14\}\).

**Attainable \(\mathbb{F}_{16}\) baselines.** With \(\ell=15\), single-sum profiles are only \((1,3)\), \((2,2)\), and \((3,1)\). Componentwise minima of subsets are exactly \((1,1),(1,2),(2,1),(2,2),(1,3),(3,1)\). Pairs \((2,3)\), \((3,2)\), and \((3,3)\) cannot occur. Twists do not change these valuations. The “six attainable baselines” claim is right.

**Theorem 5.** Order of 2 modulo \(\ell=2^{6r}-1\) is \(f\). Because \(2\equiv-1\pmod{3}\) and \(f\) is even, each unit orbit splits evenly into residues \(1\) and \(2\) mod 3. The proof that \(\gcd(1+h,\ell)=1\) and that \(1+h\) is not a power of 2 is correct, and it uses \(9\mid\ell\), so the restriction \(f=6r\) is essential and is not overstated. \(A\equiv I_g\pmod{2}\) is the weight-1 characterization. Field embeddings are injective, so a local proportionality \(\iota_1(\rho_a R_{i,t}-\rho_i R_{a,t})=0\) is global and contradicts Galois propagation. The closed form
\[
x=a'R_{b,t}/2^{e_t},\quad y=b'R_{a,t}/2^{e_t},\quad\lambda=R_{a,t}R_{b,t}/2^{e_t+1}
\]
satisfies the two missing-coordinate equations, is integral because \(a\neq b\) and \(R\equiv I_g\pmod{2}\), and gives a unit in \(\mathbb{Z}_2[z]\). Deleting any one weight of \(J\) kills every target axis. Cardinality pinning is complete: \(|W|=g\), \(|J|=2g-1\), \(|S_f|=2g\), no minimal support can have size \(2g\), and Theorem 2(2b) forbids size \(<g\). Thus \(\operatorname{gap}(S_f)=g-1\). The totient step multiplies \(\varphi(q^k)^2/q^k=q^{k-2}(q-1)^2>1\) and is valid for odd \(\ell\ge 3\). Hand evaluation matches the table: \(\varphi(63)/6=6\), \(\varphi(4095)/12=144\), \(\varphi(262143)/18=7776\), gaps \(5,143,7775\).

**Section 6 counts.** \(100+10+92=202\), and \(202+28+372=602\), agreeing with \(25\cdot 4\), \(5\cdot 2\), \(23\cdot 4\), \(14\cdot 2\), and \(62\cdot 6\).

## Scope, operations, limitations

**Operations performed.** Web search only, plus reading the theorem block that was not in the first excerpt and a filename grep for `BPP`, `BQP`, `formal_coverage`, and `peer review`. No URL fetch, no shell, no `verify.py` execution, no Tectonic rebuild, no file edits, no git writes, no subagents.

**Queries.** Stickelberger 1890 Math. Ann. 37; Gross–Koblitz 1979 odd prime; Yamamoto 1966 order-12 sign ambiguity; arXiv:2101.00767; arXiv:2512.12127v2; Washington Chapter 6; Ireland–Rosen Chapter 14; Berndt–Evans–Williams §11.2; Katz–Langevin–Lee–Sapozhnikov JNT 2017; Wu–Li–Wang–Yip Proc. AMS 2025; Blache Acta Arith. 118; a second-pass query on the Stickelberger sign; Davenport–Hasse 1934 versus 1935; Blache’s level-\(\ell\) abstract.

**Not verified here.** All Bareiss norms, the ten \(W_5\) determinants modulo 1024, \(\det A\equiv 105\pmod{512}\) and the pivot conversion \(105\cdot 285^{-6}\equiv 81\pmod{512}\), the \(66\) deletion determinants, the \(90\)-case spectrum counts in Table 1, and the \(\mathbb{F}_{64}\) matrix modulo 512. The GL₆ claim only needs \(A\bmod 2=I_6\), so an error in the supplementary residue 81 would not by itself drop \(W\) out of \(\mathrm{GL}_6(\mathbb{Z}_2)\). Yamamoto’s PDF and the full text of Elmaazouz v2 were not read; judgments use publisher metadata, abstracts, and the v2 introduction snippet. The v2 abstract and the minor-valuation / bimatroid claims are in the index, so that locator is not an unverified miss.

**Disclosure check.** All five governance files, plus `verify.py` lines 14 and 2404, say that ordinary BPP versus BQP remains strictly open and that the work is informal, AI-assisted, with `formal_coverage = 0` and no external human peer review.
