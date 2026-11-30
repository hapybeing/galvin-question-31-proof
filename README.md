# Linear-Fraction Breaks of Log-Concavity in Tree Independence Polynomials

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24695383.svg)](https://doi.org/10.5281/zenodo.24695383)

**An Affirmative Resolution of David Galvin's Question 3.1 (`arXiv:2502.10654v2`)**

**Author:** Gaurang Kumar

## Main Result

Let $I(T;x) = \sum_{k=0}^{\alpha(T)} i_k(T) x^k$ be the independence polynomial of a tree $T$ with independence number $\alpha(T)$. In [arXiv:2502.10654v2](https://arxiv.org/abs/2502.10654) (Jan 2026), David Galvin constructed trees breaking log-concavity at distance $\Theta(\alpha(T)/\log\alpha(T))$ below $\alpha(T)$, and asked (**Question 3.1**) whether there exists a constant $c > 0$ and trees $T$ with arbitrarily large $\alpha(T)$ whose independence sequences fail log-concavity at some index $k \le (1 - c)\alpha(T)$.

We answer Question 3.1 affirmatively with a completely elementary, self-contained proof:

* **Tree family:** For any integer $d \ge 19$ (and $d \ge 17$ with an asymmetric Chebyshev interval split), consider the spherically symmetric tree $T_m = T(d^m 1^3)$ formed by attaching a $3$-vertex path $P_3$ to each leaf of the complete $m$-level $d$-ary tree.
* **Method:** Evaluate the hard-core model on $T_m$ at the unique fixed-point fugacity $\lambda^*(d) \in (3^d, 2\cdot 3^d)$, where the root occupation probability $p^* = r^*/(1+r^*) \approx 2/3$ is strictly invariant across all levels $m \ge 0$. Past the Kesten–Stigum threshold ($\theta = d p^* > \sqrt{d}$), the exact $2\times 2$ variance transfer matrix has eigenvalues $d$ and $-\theta$, forcing the tilted hard-core distribution $i_k(T_m)(\lambda^*)^k / I(T_m;\lambda^*)$ to be strictly non-unimodal by Chebyshev's inequality and the pigeonhole principle. Tilting invariance of log-concavity yields a log-concavity break at $k \le (1 - c)\alpha(T_m)$ for all sufficiently large $m$.
* **Explicit constants:**
  * $d = 20$ (symmetric split $a = 1/2$): $c = \frac{1}{71} \approx 0.01408$ (asymptotic $c(20) = \frac{29}{2045} \approx 0.01418$)
  * $d = 19$ (symmetric split $a = 1/2$): $c = \frac{1}{68} \approx 0.01470$ (asymptotic $c(19) = \frac{11}{739} \approx 0.01488$)
  * $d = 17$ (asymmetric split $a = 13/20$): $c = \frac{1}{61} \approx 0.01639$ (asymptotic $c(17) = \frac{49}{2965} \approx 0.01653$)

## Repository Contents

* `galvin_question_31_proof.tex` — Complete, self-contained LaTeX manuscript (compiles with `lualatex` or `pdflatex`).
* `verify_galvin_q31.py` — Independent Python/SymPy verification script checking all symbolic identities, exact derivative matches, eigenvalue/variance formulas, IVT fixed-point brackets, Chebyshev–Pigeonhole margins, and exact arbitrary-precision finite witnesses ($m = 2$).
* `.github/workflows/verify.yml` — Automated CI verification workflow.
* `.zenodo.json` & `CITATION.cff` — Archival and citation metadata.

## Running Verification

```bash
pip install sympy
python3 verify_galvin_q31.py
```

## Citation

> Kumar, G. (2026). *Linear-Fraction Breaks of Log-Concavity in Tree Independence Polynomials: An Affirmative Resolution of Galvin's Question 3.1* (Version v1.0.0). Zenodo. https://doi.org/10.5281/zenodo.24695383

## License

MIT License (see `LICENSE`).
