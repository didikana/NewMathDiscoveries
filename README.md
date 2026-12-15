# Mathematics research drafts

**12–16 December 2026 · Unrefereed manuscripts**

This archive records thirteen research manuscripts in additive combinatorics, graph theory, extremal combinatorics, scheduling and number theory. The ten original drafts include LaTeX sources and, where applicable, computational checks. The three Gowers manuscripts are listed below in reverse order of publication here. The two most recent include source and finite checks.

**Provenance.** OpenAI Codex generated the arguments and drafted these manuscripts in response to a request for original mathematics research. AI agents also checked parts of the work. Independent human verification and peer review remain outstanding. The calculations in the supplied checkers cover specific steps only. The commit history records public disclosure of these versions. Mathematical correctness and priority remain open to scrutiny.

## Main papers

### Polynomial inverse theorems for the Gowers norms in every characteristic

**Dogukan Arisan · Carnegie Mellon University · 16 December 2026 · v1.0**

[Paper](gowers-all-characteristics/Arisan-Gowers.pdf) · [LaTeX](gowers-all-characteristics/Arisan-Gowers.tex) · [Finite checks](gowers-all-characteristics/checks/) · [Reading guide](gowers-all-characteristics/)

This preprint proposes a polynomial inverse theorem for every fixed prime $p$ and every order $s\ge 2$. It uses simultaneous symmetry to address the low-characteristic case $p<s$ and allows nonclassical polynomial phases. The paper adapts parts of [Hexagon 2612.01742v1](https://hexagonmath.org/2612.01742v1). Page 68 gives the attribution and details of AI use. **The proposed proof awaits independent verification.** The finite checks cover selected identities only.

### Proposed polynomial inverse theorems for U⁵ and U⁶ in every characteristic

**Dogukan Arisan · Carnegie Mellon University · 14 December 2026 · v1**

[Paper](gowers-u5-u6/Arisan-U5-U6.pdf) · [LaTeX](gowers-u5-u6/Arisan-U5-U6.tex) · [Finite checks](gowers-u5-u6/verify-u5-u6.py)

This preprint proposes polynomial correlation bounds with nonclassical polynomial phases over every fixed prime field. It addresses characteristics 2 and 3 for U⁵ and characteristics 2, 3 and 5 for U⁶, beyond the range of [Hexagon 2612.01742v1](https://hexagonmath.org/2612.01742v1). It adapts arguments from that manuscript, as detailed in the paper. ChatGPT (Astra) generated the proposed proofs under Dogukan Arisan’s direction. Independent verification is pending. The checks cover selected identities only.

### A proposed polynomial inverse theorem for the Gowers U⁵ norm over prime fields

**Dogukan Arisan · Carnegie Mellon University · 14 December 2026**

[Read the paper](polynomial-U5-clean-author-draft.pdf) · [Original public upload](https://github.com/didikana/NewMathDiscoveries/blob/822f534a61f569ee3c98145fc9f53aa36a62707b/polynomial-U5-clean-author-draft.pdf)

The draft proposes that for each fixed prime $p\ge 5$, there are constants $c_p,C_p>0$ such that every 1-bounded function $f:\mathbb F_p^n\to\mathbb C$ with $\|f\|_{U^5}\ge\delta>0$ correlates with a classical polynomial phase of degree at most four by at least $c_p\delta^{C_p}$, independently of $n$. Its central ingredients are proposed rank-covering and projected-intersection bounds for spaces of symmetric matrices, extending the Green–Peluse cochain approach. The manuscript makes no claim for low characteristic or higher Gowers norms. The argument remains subject to independent verification.

First public upload: 14 December 2026, 7:46 p.m. EST (15 December, 00:46 UTC). The linked commit records the publicly disclosed PDF version, not a certification of correctness or priority.

### 1. A sublinear bound for the list dichromatic number of oriented graphs

[Read the paper](00-dicolouring/sublinear-dicolouring.pdf) · [LaTeX](00-dicolouring/sublinear-dicolouring.tex)

The draft proposes a bound of $O(\Delta/(\log\Delta)^{1/700})$ for the list dichromatic number, where $\Delta$ is the maximum degree of the underlying graph. The appendix derives an ordinary dichromatic bound of $o(d)$ when only the maximum out-degree $d$ is bounded.

[Erdős, p. 18](https://www.renyi.hu/~p_erdos/1980-30.pdf#page=16) asked about sublinear growth and separately suggested the sharper $O(\Delta/\log\Delta)$ bound. The sharper estimate remains beyond this proof. The appendix addresses [Kawarabayashi and Picasarri-Arrieta, Problem 8.4](https://arxiv.org/pdf/2407.05827#page=20).

### 2. The Erdős Matching Conjecture near perfect packings, uniformly in the edge size

[Read the paper](01-matching/near-perfect/near-perfect-matchings.pdf) · [LaTeX](01-matching/near-perfect/near-perfect-matchings.tex)

For $n=sr+d$ and $0\le d\le cs$, the draft proposes the exact clique bound and equality classification for families of $r$-sets with no $s$ disjoint members. The asserted constant $c>0$ and threshold for $s$ are independent of $r$. Compare [Kolupaev and Kupavskii](https://arxiv.org/abs/2206.01526) and [Chi, Sun and Wang, Theorem 1.4](https://arxiv.org/pdf/2610.16203#page=4). The argument covers a restricted range of the conjecture.

## Further manuscripts

| Paper | Scope | Source and checks |
| --- | --- | --- |
| [Families with no three disjoint members](01-matching/three/bound.pdf) | An explicit density bound of 19/30 for ground sets of size at least 3r + 1 | [Files](01-matching/three/) |
| [Pinwheel packing and covering with unary periods](02-pinwheel/unary-premise/unary-pinwheel.pdf) | Proposed PSPACE-completeness proofs for explicit unary inputs | [Files](02-pinwheel/unary-premise/) |
| [A density transition in pinwheel scheduling](02-pinwheel/threshold/threshold.pdf) | A proposed feasibility transition at approximately 0.856695152415 and bounds on cycle length | [Files](02-pinwheel/threshold/) |
| [Pinwheel scheduling up to density 17/20](02-pinwheel/threshold/low-density.pdf) | Classification by forbidden proper prefixes | [Files](02-pinwheel/threshold/) |
| [Exact density in pinwheel scheduling](02-pinwheel/exact-density/exact-packing.pdf) | Reductions at prescribed rational densities between the transition and one | [Files](02-pinwheel/exact-density/) |
| [One extra channel suffices for windows scheduling](03-windows/channels.pdf) | Offline scheduling with migration between channels | [Files](03-windows/) |
| [A uniform bound for the Erdős–Rado numbers](04-ramsey/erdos-rado.pdf) | An explicit bound on k(n,3) and a hand proof of a 14-vertex lemma | [Files](04-ramsey/) |
| [Prime divisors of odd covering systems](05-odd-coverings/odd-covering.pdf) | Necessary divisibility conditions and a finite exclusion | [Files](05-odd-coverings/) |

## Related work and qualifications

These notes supplement the original manuscripts, which are preserved as drafted.

- **Matching density.** [Martin and Patkós, Theorem 3](https://arxiv.org/pdf/2404.12971#page=2) established a positive gap for every edge size. The three-edge draft gives a specific numerical constant.
- **Pinwheel scheduling.** [Fotakis et al., Table 1](https://arxiv.org/pdf/2611.34869#page=5) distinguish binary from unary hardness. The exact-density paper relies on the separate unary manuscript for its unary hardness conclusion. The transition paper uses the three density guarantees on its first page, including Arisan’s integer 13/15 theorem as reported by [Wu and Peng](https://hexagonmath.org/pdf/2612.00093v2). The original verification archive for that premise was not rechecked. The 17/20 paper avoids that premise.
- **Directed Ramsey numbers.** [Shmalo’s 1 December preprint](https://aixiv.online/abs/2612.00754) already answers Orden’s Remark 14. The proposed bound here is smaller by n − 7 for n ≥ 8. The hand argument for the 14-vertex step is a separate contribution to evaluate.
- **Odd coverings.** [Fang’s 10 December preprint](https://hexagonmath.org/2612.01077v1) claims a stronger lower bound of 10¹⁵ for the least common multiple. The 10¹⁴ bound in this archive should not be cited as a record. Compare also [Eriksson’s divisibility results](https://airr.science/papers/ARR-2026-10G9T07DNK8VT94F/). The existence question remains open in this draft.

## Checking the archive

[SHA256SUMS](SHA256SUMS) records the files as publicly distributed, including all three Gowers papers. Run `sha256sum -c SHA256SUMS` from the repository root to verify them. For the all-orders Gowers manuscript, follow its [build instructions](gowers-all-characteristics/#building-the-paper). For the other papers with supplied sources, run `pdflatex` twice on the principal TeX file from its own directory. Keep `compiler.tex` beside `unary-pinwheel.tex`. Recompiled PDFs may differ in metadata.

Run the following commands from the repository root with Python 3.11 or later, assertions enabled, and a compiler supporting C++17 and 128-bit integers. The accompanying text files contain example outputs.

```sh
for file in gowers-all-characteristics/checks/*.py; do python3 -I "$file" || exit 1; done
python3 gowers-u5-u6/verify-u5-u6.py
python3 01-matching/three/verify.py
python3 02-pinwheel/threshold/verify_threshold.py
python3 02-pinwheel/threshold/verify_density.py
python3 02-pinwheel/exact-density/verify_packing.py
python3 02-pinwheel/unary-premise/check_calendar.py
python3 03-windows/verify_channels.py
python3 03-windows/test_schedule.py
python3 04-ramsey/check_rado.py
python3 05-odd-coverings/period.py
g++ -std=c++17 -O3 -ftrapv 05-odd-coverings/verify.cpp -o verify-covering
./verify-covering
```
