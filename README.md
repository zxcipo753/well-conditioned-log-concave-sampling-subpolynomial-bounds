# Quantitative Subpolynomial Query Bounds for Well-Conditioned Log-Concave Sampling

Peiwei Wu and Qian Peng (corresponding author: qianpeng@student.unimelb.edu.au)  
December 20, 2026 · Release `1.0.0`

## Results

Let $N$ be the least worst-case number of exact value-and-gradient queries needed for one draw from a density proportional to $e^{-V}$, given the mode. The potential is 1-strongly convex with $\kappa$-Lipschitz gradient. The cap holds on every execution; computation between queries is unrestricted. Error refers to the output law, averaged over all randomness.

For each fixed $\kappa>1$, at error $1/4$ and all sufficiently large $d$, writing $L=\log d$,

$$
\exp\!\left(c\sqrt{L/\log L}\right)\le N\le
\exp\!\left(C_\kappa L^{2/3}(\log L)^{1/3}\right).
$$

The bounds apply separately to total variation, either orientation of KL divergence, and unnormalized Euclidean $W_2$.

- **Theorem 1.** The lower bound holds for smooth potentials even with both mode and mean given and one draw from an unknown law whose density ratio to the target is at most 3.
- **Theorem 2.** One gradient-only sampler for $C^{1,1}$ potentials attains all four errors at most $\varepsilon$ for $0<\varepsilon\le1/4$, with $L=\log(d/\varepsilon)$ in the upper bound. A known radius $D_0$ from the mode instead of the mode costs an additional $O_\kappa(1+\log(1+D_0))$ queries.

Without a location bound or a warm draw, no finite uniform cap suffices even in dimension one at $\kappa=2$. The two logarithmic powers in the localized problem remain distinct.

## Reproduce

Run from the repository root:

```sh
python3 -I -B verify.py
tectonic main.tex
```

The verifier uses only the Python 3.8+ standard library. It checks finite examples and identities for gate curvature, polynomial filters, tensor spans, warm-start constants, Gaussian flows, and recursive noise and cost accounting. It does not certify the asymptotic proofs or implement the full sampler. The default run is deterministic; `--seconds 60` extends the rotated-frame experiment.

Tectonic builds [main.pdf](main.pdf) from [main.tex](main.tex), with references included in the source. A first build may download TeX resources. Citation metadata is in [CITATION.cff](CITATION.cff).
