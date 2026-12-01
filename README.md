# Half-distance walk on spheres

**English** · [简体中文](README.zh-CN.md)

From an interior point of a bounded domain, take each step in an independent uniform direction and give it length equal to half the current distance to the boundary. Let $`N_\varepsilon`$ be the first step index at distance at most $`\varepsilon`$, and put $`L=\log(\delta_0/\varepsilon)`$, where $`\delta_0`$ is the initial distance.

On every bounded $`C^1`$ domain in dimensions $`2\le d\le5`$, the normalized step count $`(N_\varepsilon-L/m)/\sqrt L`$ converges to $`\mathcal N(0,s^2/m^3)`$. The convergence is mixing with respect to the walk's direction sequence, so the Gaussian limit is independent of the boundary exit point. Here $`m`$ and $`s^2`$ are the mean and variance of the half-space log-distance increment $`-\log(1+U_d/2)`$ for a uniform sphere direction $`U`$. In dimensions $`d\ge6`$, there are bounded $`C^1`$ domains with a positive-probability delay larger than the Gaussian scale. A quantitative continuity condition on the boundary normal, satisfied by every $`C^{1,\alpha}`$ boundary with $`0\lt \alpha\le1`$, gives the same Gaussian limit in every dimension $`d\ge2`$.

For every fixed interior start in a bounded $`C^1`$ domain of dimension five, $`\mathbb E N_\varepsilon=L/m+o(\sqrt L)`$ and $`\mathrm{Var}N_\varepsilon=(s^2/m^3)L+o(L)`$. [Five-dimensional moment proof](proofs/wos-d5-moments.md)

## Proofs

- [Dimension classification and first-passage proof](proofs/wos-classification.md)
- [Four-step density and occupation estimate](proofs/wos-fourstep.md)
- [High-dimensional counterexamples](proofs/wos-c1-counterexample.md)
