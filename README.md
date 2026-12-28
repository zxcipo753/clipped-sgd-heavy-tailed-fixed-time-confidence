# Sharp Fixed-Time Confidence Exponents for Clipped SGD under Heavy-Tailed Noise

Qian Peng and Peiwei Wu  
Version 1.0.0 · December 28, 2026

Correspondence goes to Qian Peng at qianpeng@student.unimelb.edu.au.

## Result

A horizon-free rule takes one stochastic gradient at its current point and moves by a nonnegative scalar multiple of the negative observation. It returns the updated point. The rule knows the confidence level. The error bound holds separately at each deterministic time, and the success event may depend on that time.

For a smooth convex objective and an unbiased oracle with bounded conditional central norm moment of order $1<p\le 2$, put $q=p/(p-1)$ and $F=[(2q+1)r-2]_+$. At time exponent $0\le r\le 1/q$, the optimal power of $1/\delta$ in the last-iterate gap bound, up to logarithms, is

- $F/q$ uniformly over all finite dimensions,
- $F/(q+1)$ on the real line.

For prescribed $d\ge 2$, the bounds are

$$
\frac{F}{q+(q-1)/(q^d-1)}\le c_d^\star(r,p)\le\frac{F}{q}.
$$

They coincide for $r\le 2/(2q+1)$. The exact value above this breakpoint remains open in each such dimension. At $p=2$ and $r=1/2$, the two-dimensional interval is $[3/14,1/4]$.

## Reading the paper

Open `main.pdf` for the preprint. Section 1 states the oracle assumptions and Theorem 1. Section 2 gives the multiscale lower bound. Sections 3 and 4 prove the uniform upper bound. Section 5 treats the line. Section 6 discusses the remaining gap. Appendix A gives an auxiliary packing argument without convexity, with joint probabilities computed using a seeded run fed zero replies.

## Reproduce the checks

From this directory, use Python 3.9 or later with assertions enabled.

```sh
python3 -I -B verify.py
```

The standalone script uses only the standard library. It reads no data files and requires no network access. A successful run exits with status 0 and ends with `PASS - finite checks only, not a formal proof`.

| Check | Cases |
| --- | ---: |
| Rational exponent identities and strict inequalities | 3,200 |
| Finite dimension witnesses | 90 |
| Seed, center and coin paths in the packing comparison | 20,468 |
| Two-dimensional oracle leaves | 1,296 |
| Adaptive and static record leaves | 15,625 each |
| Projected and frozen potential transitions | 776 and 184 |
| Spatial grid and offset counts | 27,020 |
| Log-scale block parameters | 630 |

The record examples use synthetic costs with enlarged test rates. The script also retains auxiliary regression checks for deterministic steps, refresh budgets, median updates, momentum and contraction. These checks test finite identities and examples. The proofs in the paper establish the general claims.

## Build and integrity

The self-contained LaTeX source is `main.tex`. It uses the article class and the geometry, amsmath, amssymb, amsthm, booktabs and hyperref packages. To build a separate copy using Tectonic with its bundle cached locally, run

```sh
mkdir -p build
SOURCE_DATE_EPOCH=1798488000 tectonic -C --keep-logs -o build main.tex
```

The release PDF was compiled with Tectonic 0.17.0. Other TeX installations may produce different PDF bytes. Check the supplied files before making edits.

```sh
shasum -a 256 -c SHA256SUMS.txt
```

The manifest covers the five visible release files other than the manifest itself. The hidden Zenodo metadata file is excluded. Use `CITATION.cff` for citation metadata and `.zenodo.json` for preprint metadata.
