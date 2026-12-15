# Polynomial inverse theorems for the Gowers norms in every characteristic

**Dogukan Arisan · Carnegie Mellon University · 16 December 2026 · v1.0**

[Read the paper](Arisan-Gowers.pdf) · [LaTeX source](Arisan-Gowers.tex) · [Finite checks](checks/) · [Recorded output](checks/check-results.txt)

**Unrefereed preprint.** The proof is proposed and awaits independent verification.

For each fixed prime $p$ and integer $s\ge 2$, the manuscript proposes the following bound. If $f\colon\mathbb F_p^n\to\mathbb C$ satisfies $|f|\le 1$ and $\|f\|_{U^s}\ge\delta>0$, then there is a polynomial $P\colon\mathbb F_p^n\to\mathbb R/\mathbb Z$ of additive degree at most $s-1$ for which

$$
\left|\mathbb E_x f(x)\exp(-2\pi iP(x))\right|\ge c_{p,s}\delta^{C_{p,s}}.
$$

The proposed constants are positive and independent of the dimension. The phase may be nonclassical. The earlier [manuscript on the fifth and sixth Gowers norms](../gowers-u5-u6/Arisan-U5-U6.pdf) remains available separately.

## Reading the argument

Theorem 1.1 states the claim. Section 1.3 explains how the three inductions interact. Section 16 combines the estimates. Independent checks of the following steps would be especially useful.

- **Sections 4–7 and Appendix A.** Can a single list of factors serve the full parameter space within the required rank bound?
- **Sections 9–13.** Does the filtration of actual cochains yield the proposed formal complexes, and do the successive differentials account for every obstruction in degree two?
- **Sections 14–16.** Do the repeated-direction and binary rectangle arguments use only the lower-order statements available in the final induction?

Please cite the version and section or equation number when reporting a possible gap.

## Provenance and attribution

OpenAI ChatGPT and Codex generated the proposed arguments and drafted the manuscript under the author's direction. The declaration on page 68 describes their contributions by section.

Sections 3–7 and Appendix A reproduce and adapt parts of Anonymous, [*Polynomial inverse theorems for the Gowers norms over prime fields of high characteristic*](https://hexagonmath.org/2612.01742v1), under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes include the treatment of matrix compression, polar coefficients on distinct blocks and rectangular matrices. This manuscript proposes an extension to small characteristic.

## Building the paper

The LaTeX file includes the bibliography. From this directory, run the following command with Tectonic 0.17.0.

```sh
tectonic --untrusted Arisan-Gowers.tex
```

## Finite calculations

Use Python 3 with assertions enabled. Run the following from the directory containing this README.

```sh
cd checks
for file in *.py
do
    echo "$file"
    python3 -I "$file" || exit 1
done
```

The recorded output is in [checks/check-results.txt](checks/check-results.txt).

- [check-arrays.py](checks/check-arrays.py) tests tuple orbits, invariant tensor powers and binary matrix pivots.
- [check-cartier.py](checks/check-cartier.py) tests signs in deletion and block shuffles and coefficients of repeated and mixed words.
- [check-pages-bin.py](checks/check-pages-bin.py) reduces finite binary word complexes with the filtration of Section 10.
- [check-pages-odd.py](checks/check-pages-odd.py) reduces finite examples of the formal one-pair complex of Section 12 for primes 3, 5 and 7.
- [verify.py](checks/verify.py) checks shuffle representatives, half-exchange polarization and corrections in exponent four.

These computations test selected identities. They do not establish the estimates uniformly in dimension, the passage from actual cochains to the formal complexes, or Theorem 1.1.
