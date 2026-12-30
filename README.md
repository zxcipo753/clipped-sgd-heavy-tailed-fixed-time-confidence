# Sharp Fixed-Time Confidence Exponents for Clipped SGD under Heavy-Tailed Noise

Qian Peng and Peiwei Wu  
First released December 28, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript source](main.tex) · [Finite checks](verify.py) · [Project repository](https://github.com/zxcipo753/clipped-sgd-heavy-tailed-fixed-time-confidence) · [Published archive](https://doi.org/10.5281/zenodo.25707932)

This expanded source adds matching adaptive upper bounds without a confidence input and a sharp tradeoff for moment bounds on the steps. The [published manuscript and proof archive](https://doi.org/10.5281/zenodo.25768708) predate these results. The new results are in Section 8. The date above records the first release of the paper.

## Fixed-time risk

A horizon-free method gets one conditionally unbiased observation at its current point in each round, including when it stays still. It returns the next query point. The objective is smooth and convex, and the gradient noise has bounded conditional central norm moment of order $1<p\le2$. The scalar multiplying the negative observation is finite, nonnegative and may depend on that observation. The target is a last-iterate objective gap of order $T^{-r}\delta^{-c}$ up to logarithms, outside probability $\delta$ at each deterministic $T$. The exceptional event can vary with both parameters. The model counts oracle calls and allows exact real arithmetic.

Write $q=p/(p-1)$, $\beta=2/(2q+1)$, $F=(2q+1)r-2$ and $a_0=1-qr$. For $\beta<r\le1/q$ the optimal powers $c$ are

| Rule | With $\delta$ | Without $\delta$ |
| --- | --- | --- |
| Preassigned, any dimension | $F$ | $F/(r-a_0)$ |
| Adaptive, uniform over dimensions | $F/q$ | $F/[q(r-a_0)]$ |
| Adaptive, on the line | $F/(q+1)$ | $F/(1-qa_0)$ |

All powers are zero for $0\le r\le\beta$. No finite power suffices for $r>1/q$. At $p=2$ and $r=1/2$ the two columns are $(1/2,1/4,1/6)$ and $(1,1/2,1/2)$, respectively. Without $\delta$ a single rule and seed law serve all confidence levels. At $r=1/q$ the optimal adaptive power without this input is $1/q$ in **every** dimension. Section 9 identifies the remaining fixed-dimension gaps.

## Proof guide

- Sections 1–2 introduce the model and the lower bound in a prescribed dimension. The latter uses transverse displacements and a first crossing of translated minimizers.
- Sections 3–5 give a predictable rule for the dimension-uniform problem and a randomized interval search on the line. [Agrawal](https://doi.org/10.5281/zenodo.25608491) established the uniform exponent with confidence supplied. The proof here attains it with a squared logarithm.
- Section 6 proves both preassigned converses, allowing a random schedule fixed before the run. A finite grid of fractions of total drift handles unbounded schedule parameters. The lower bounds use i.i.d. additive noise on the line. [Peng, Tang and Jia](https://arxiv.org/abs/2610.33381) gave the preassigned upper exponents.
- Section 7 tests the same adaptive rule at several confidence levels. It also determines the cost of deterministic bounds on the individual steps for small observations.
- Section 8 tracks squared proposals at a geometric sequence of loss levels. The largest active level sets the recovery speed. Controlling the probability of activity at each level gives matching upper bounds for Theorem 6 on the line and uniformly over dimensions. The records require $O(\log(\mathrm e n))$ additional scalars at dyadic index $n$.
- Appendix A gives a separate packing bound for global suboptimality without convexity.

For the distinction between step constraints, let $c_t$ be the actual scalar multiplying the raw gradient. Without a confidence input, bounding $\sum_{t\le T}c_t$ by $O(T^r)$ on every path still permits both optimal adaptive powers. If instead $c_t\le A_t$ whenever $0<\|g_t\|\le1$ with deterministic $A_t$ summing to $O(T^r)$ up to logarithms, the sharp powers are $F/r$ on the line and $F/(r-a_0)$ in every higher dimension. With an $L^s$ bound as in Section 8.5, $1<s<\infty$, the optimal uniform power is $F/[k(r-a_0)]$ for $k=\min(q,s/(s-1))$. The attaining rules satisfy $\sum_{t\le T}\|c_t\|_{L^s}=O(T^r)$.

## Reproducibility and proof coverage

The source is self-contained. Build it in a separate directory with a TeX installation that provides the packages in the preamble. For example, with Tectonic and Python 3.8 or later, use

~~~sh
mkdir -p build
tectonic --outdir build main.tex
python3 -I -B verify.py
shasum -a 256 -c SHA256SUMS.txt
~~~

The standard-library script checks finite instances of the exponent identities, oracle coupling, sign pairing, record transitions, comparison potential, slot offsets and coefficient bounds. The multiscale tests include arbitrary monotone record vectors and the moment interpolation. These checks supply no proof premises.

The companion in this directory contains the Lean 4 sources and archived proof evidence for **Theorems 1, 5, 6, 7 and Lemmas 2–4**. The proofs include explicit attaining policies, with construction differences documented in the scope notes. **Theorem 8, the coefficient-moment extensions and Appendix A are analytic only.** The kernel reports concern the archived proofs. No kernel report covers the multiscale upper bounds.

To check the mapping to this source and the dependencies in the exported proof stream, extract the companion into an empty directory. From the manuscript directory, use

~~~sh
mkdir -p proof
tar -xzf ClippedSGD-lean4-core.tar.gz -C proof
(cd proof && shasum -a 256 -c SHA256SUMS)
(cd proof && python3 -IB -W error checks/scope.py ../main.tex)
(cd proof && python3 -IB -W error checks/trace.py)
~~~

The first Python check verifies source and statement digests, ranges and declaration links. The second follows exported types and proof terms and checks the reported axioms. Neither command replays a proof kernel. See the companion README for replay instructions.

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, shaped the framework and proof strategy, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, Lean 4 formalization, and manuscript drafting.
