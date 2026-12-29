# Sharp Fixed-Time Confidence Exponents for Clipped SGD under Heavy-Tailed Noise

Qian Peng and Peiwei Wu  
December 28, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[First public deposit](https://doi.org/10.5281/zenodo.25707933) · [Project repository](https://github.com/zxcipo753/clipped-sgd-heavy-tailed-fixed-time-confidence)

The first deposit contains the original dimension and line bounds. The manuscript in this directory also proves converses for preassigned schedules and lower bounds for adaptive rules without a confidence input. The DOI above identifies the original deposit.

## The question

A horizon-free method gets one stochastic gradient at its current point. It moves by a nonnegative multiple of the negative observation and returns the resulting point, including when it takes a zero step. The objective is smooth and convex. Noise is conditionally centered with a bounded central norm moment of order $1<p\le 2$. For each deterministic $T$ and failure probability $\delta$, the target is a last-iterate objective gap of order $T^{-r}\delta^{-c}$ up to logarithms. The exceptional event can depend on both parameters.

Write $q=p/(p-1)$, $\beta=2/(2q+1)$ and $F=[(2q+1)r-2]_+$. All the models below attain $c=0$ through $r=\beta$. None permits $r>1/q$. For $\beta<r\le 1/q$ the exponents are as follows.

| Rule | With $\delta$ | Without $\delta$ |
| --- | --- | --- |
| Preassigned, any dimension | $F$ | $F/((q+1)r-1)$ |
| Adaptive, uniform over dimensions | $F/q$ | at least $F/[q((q+1)r-1)]$ |
| Adaptive, on the line | $F/(q+1)$ | at least $F/(1-q+q^2r)$ |

A preassigned schedule can draw a random seed before the run. Its lower bounds hold even for i.i.d. additive noise on the line. An adaptive scalar may depend on the observation just drawn. The uniform upper bound with confidence input uses predictable step sizes and clipping radii. Without the confidence input the same rule and seed law must serve all confidence levels. The precise adaptive exponent in that case remains undetermined above $\beta$ in the unrestricted class.

For an adaptive rule without confidence input, suppose the scalar multiplying the current observation is at most a deterministic $A_t$ whenever $0<\|g_t\|\le1$, with $\sum_{t\le T}A_t=O(T^r)$ up to logarithms. For $\beta<r\le 1/q$ the sharp power under this condition is $F/r$ on the line and $F/((q+1)r-1)$ in every dimension at least two. Both equal one at $r=1/q$. A bound on the realized sum alone would be weaker.

## Reading the paper

- Sections 1–2 give the model and the fixed-dimension lower bound. With confidence supplied, the interval for dimension $d\ge 2$ is $[F/(q+(q-1)/(q^d-1)), F/q]$.
- Sections 3–5 prove the upper bounds with confidence supplied. [Agrawal](https://doi.org/10.5281/zenodo.25608491) established the dimension-uniform exponent. The proof here attains it with a squared logarithm. A randomized interval search gives the sharp power on the line.
- Section 6 proves both preassigned converses and includes a proof of the matching upper bound without confidence input. [Peng, Tang and Jia](https://arxiv.org/abs/2610.33381) gave the preassigned upper exponents.
- Section 7 derives the adaptive lower bounds without confidence input, including a necessary inequality in every fixed dimension. It also gives the matching bounds under a deterministic envelope on small observations. Section 8 discusses the dimension gap with confidence supplied. Appendix A concerns global suboptimality without convexity.

## Reproducibility

Open `main.pdf` or build `main.tex` with Tectonic. The source is self-contained. With the TeX bundle cached locally, the following commands build a separate copy and run the finite checks.

```sh
mkdir -p build
SOURCE_DATE_EPOCH=1798488000 tectonic -C --keep-logs -o build main.tex
python3 -I -B verify.py
shasum -a 256 -c SHA256SUMS.txt
```

The supplied PDF uses Tectonic 0.17.0. The script requires Python 3.8 or later with assertions enabled and uses only the standard library. It checks rational exponent identities, finite oracle paths, the response pairing, the recovery record and the window and slot estimates, excess distances and the linear taper in Theorem 7. It also tests block parameters on a logarithmic scale. The general results follow from the proofs in the manuscript.

The formalization described in Section 8 concerns selected arguments for the original bounds. It uses the older constants and does not cover the new schedule converses or the results without confidence input. No formal proof archive is included here.

The checksum manifest covers the manuscript, PDF, script, citation file, this guide and the hidden metadata file `.zenodo.json`.
