# Leading mean and variance in dimension five

**English** · [简体中文](wos-d5-moments.zh-CN.md) · [Overview](../README.md)

This supplement uses §§2–4 of the classification manuscript with $`p=d-1=4`$. The deterministic choice of charts and planes in §4 is kept fixed for all starting points. Write

```math
A_n=\sum_{i\lt n}|e_i|.
```

We prove $`\sup_{x\in D}\mathbb E_x A_n\le C\sqrt n`$ and $`\mathbb E_{x_0}A_n=o(\sqrt n)`$ at each fixed interior $`x_0`$. The Markov property then gives the required mean-square estimate.

Fix a bounded connected $`C^1`$ domain in $`\mathbb R^5`$. For each state use the Borel plane assignment of the classification proof, and a fixed unit vector outside its charts. With $`\delta_i=\mathrm{dist}(X_i,\partial D)`$ and adapted unit normal $`\nu(X_i)`$, the signed error is $`e_i=\log(\delta_i/\delta_{i+1})-Y_{i+1}`$, where $`Y_{i+1}=-\log(1+\nu(X_i)\cdot U_{i+1}/2)`$. Both ratios are between $`1/2`$ and $`3/2`$, so $`|e_i|\le\log 3`$. Write $`m=\mathbb E Y_1`$, $`s^2=\mathrm{Var}Y_1`$, $`L=\log(\delta_0/\varepsilon)`$ and $`N_\varepsilon=\inf\{i:\delta_i\le\varepsilon\}`$. We prove the mean and variance formulas at the end for every fixed interior start. [Classification, §§2–5](wos-classification.md)

## Unrestricted occupation and the pole scale

For either endpoint of a step assigned to a fixed cell $`Q`$ of side $`h`$, summing (A) or (B) using (C) in the four-step supplement gives occupation bounded by $`C h^{-5}\omega^x(\Delta_Q)\,dy`$ for all step indices $`i\ge4`$. The cap $`\Delta_Q`$ has radius $`C_0h`$, where $`C_0`$ depends only on the atlas and the domain. The four-step kernel is uniform in its source. At the first visit to the predecessor set, the chance to land in the cap is at least one half and the expected number of subsequent visits to its depth band is bounded. This proves (C) with the current pole $`x`$ and uniform constants. The same assignment event is retained for the second endpoint. Normal integration over length $`O(h)`$ gives $`Ch^{-4}\omega^x(\Delta_Q)\,dz`$ on a fixed enlargement in affine base coordinates. The first four steps cost at most $`4\log 3`$. [Four-step estimates (A)–(C)](wos-fourstep.md)

Fix a reference pole $`x_*`$. For a sufficiently small boundary cap $`\Delta`$ of radius $`r\le\min(\delta(x),\delta(x_*))`$, change of pole compares the normalized restrictions of $`\omega^x`$ and $`\omega^{x_*}`$ to this same cap on all Borel sets. A bounded connected Lipschitz domain is a uniform domain. Both poles have distance at least $`r`$ from the boundary portion, so the change-of-pole estimate applies. Taking densities transfers the fixed-pole reverse Hölder inequality to
```math
\|k_x\|_{L^2(\Delta,d\sigma)}\le C r^{-2}\omega^x(\Delta),\qquad k_x=d\omega^x/d\sigma,
```
using $`\sigma(\Delta)\asymp r^4`$. The constant is independent of $`x,r`$. [Mourgoglou–Tolsa, Theorem 1.3](https://arxiv.org/pdf/1509.08386) · [Dahlberg, Estimates of harmonic measure](https://doi.org/10.1007/BF00280445)

Choose a uniform atlas radius $`r_*\gt 0`$ within the trimmed chart buffers. Let $`b`$ be the largest dyadic length at most $`\min(\delta(x),\delta(x_*),r_*)/H`$, where $`H`$ exceeds all root-cap enlargement constants used below. Take $`r_*`$ within the fixed-pole reverse Hölder scale. For steps outside the chart decomposition or assigned to $`h\gt b`$, the starting depth is at least $`b`$ (decrease $`r_*`$ once if needed). By (2.2) their expected count is at most $`C(\delta(x)/b)^a\sum_i q_0^i`$. The ratio is bounded by $`2H\max(1,\mathrm{diam}(D)/\min(\delta(x_*),r_*))`$. These steps contribute $`O(1)`$ uniformly.

## Weighted geometric estimates

Write $`z`$ for the affine horizontal coordinate in each enlarged cell, and let $`H_Q`$ be a fixed enlargement of the horizontal cube $`Q`$ covering those $`z`$.

For each endpoint use its own horizontal integration variable with the same $`Q`$. For the sum $`F_Q^{\rm near}(z)`$ of the near terms of §4.4, define

```math
c_Q^{\rm near}=B_{j,Q}^2+h^{-p}\int_{H_Q}|F_Q^{\rm near}(z)|^2\,dz,
\qquad
c_{Q,K}^{\rm far}=\frac{t_K^2}{h^p}
\left|\{z\in H_Q:\eta_{j,Q}^{\rm far}(z)\gt t_K\}\right|.
```

Both arrays satisfy $`\sum_{Q\subset Q_0}|Q|c_Q\le C|Q_0|`$ with a constant uniform in the threshold index $`K`$. For the near term, repeat its square estimate in §4.4 with Lebesgue measure in place of the occupation estimate and retain $`Q\subset Q_0`$. A detail cube at each fixed lag belongs to only a bounded number of coarse enlarged cubes $`CQ`$, and the factor $`2^{-2k}`$ makes weighted Cauchy summable. For the far term, the geometric bound in §4.4 gives

```math
|Q|c_{Q,K}^{\rm far}
\le C\sum_{k=0}^K 2^{-(2-2\theta)(K-k)}
\sum_{\substack{P:\,\ell(P)=2^{-k}h\\ P\cap CQ\ne\varnothing}}
|P|b_{j+k,P}^2 .
```

The coarse estimates and both detail estimates for $`Q\subset Q_0`$ are localized exactly as in §4.5. Cut off $`f-f(c_{Q_0})`$ on a fixed dilation large enough to contain each contributing $`P`$ and its mollifier neighborhoods. Its gradient has squared $`L^2`$ norm bounded by $`C|Q_0|`$ and (4.3) applies. Summing each geometrically decaying factor, using bounded multiplicity for fixed lag and summing over detail levels, proves the claimed Carleson bounds.

To turn the Carleson bounds into uniform weighted bounds, group cells $`Q`$ by their dyadic roots $`R`$ of side $`b`$. In each root enlarge the coefficients to a bounded number of adjacent grid cubes at the same scale to cover the horizontal projection of $`\Delta_Q`$, then sum the corresponding indicator functions weighted by $`c_Q`$. For a dyadic test cube $`I`$, contributing source cubes of size at most $`\ell(I)`$ lie in finitely many neighbors of $`I`$ of size $`\ell(I)`$, and the transfer multiplicity is bounded. Thus the transferred array retains the Carleson bound. The resulting nonnegative potential $`F_R`$ is supported in a fixed dilation of $`R`$. The Carleson moment estimate in §4.5 gives $`\|F_R\|_{L^2(dz)}\le Cb^{p/2}`$, since finitely many roots at that scale cover the enlarged support. A boundary cap $`\widetilde\Delta_R`$ of radius $`Cb`$ covers that support, with $`Cb`$ small enough for the change-of-pole estimate above. Thus

```math
\sum_{Q\subset R}c_Q\omega^x(\Delta_Q)
\le C\|F_R\|_2\|k_x\|_{L^2(\widetilde\Delta_R,d\sigma)}
\le C\omega^x(\widetilde\Delta_R).
```

For each active root center take the boundary graph point above its center, using the chart buffer. The projections of these centers form a grid of spacing $`b`$. Each point therefore belongs to at most $`C`$ of the radius-$`Cb`$ caps for a fixed chart, so summing gives a bound uniform in $`x`$ for each array. In particular the expected sum of counted near and coarse squares is bounded uniformly. The expected far count above level $`t_K`$ is bounded by $`C t_K^{-2}`$, uniformly over $`x`$ and $`K`$. On the first $`n`$ steps the far count is also bounded by $`Cn`$. Dyadic layer cake of $`\min(n,Ct_K^{-2})`$ gives an expected absolute far sum at most $`C\sqrt n`$. The absolute near and coarse sums have the same bound by Cauchy–Schwarz. This proves $`\sup_{x\in D}\mathbb E_x A_n\le C\sqrt n`$ for $`n\ge1`$.

## Fixed-pole improvement and stopping

Put $`a_i=|e_i|`$. The errors for times $`i+1,\ldots,n-1`$ are functions of the chain restarted at $`X_{i+1}`$ and its future independent directions because the plane assignment is fixed as a function of state. As $`a_i`$ is $`\mathcal F_{i+1}`$-measurable and bounded, expansion of the square and conditioning each off-diagonal sum at $`\mathcal F_{i+1}`$ give

```math
\mathbb E_{x_0} A_n^2
\le (\log 3+2\sup_x\mathbb E_x A_n)\mathbb E_{x_0} A_n.
```

First use this inequality at every pole with the uniform first-moment bound. It gives $`\sup_x\mathbb E_x A_n^2\le Cn`$. Hence $`A_n/\sqrt n`$ is uniformly integrable. At each fixed $`x_0`$, (4.6) of the classification gives $`A_n/\sqrt n\to0`$ in probability for this very choice of normals. Uniform integrability gives $`\mathbb E_{x_0}A_n=o(\sqrt n)`$. Applying the same inequality at the fixed pole now gives $`\mathbb E_{x_0}A_n^2=o(n)`$.

For $`n=\lceil A L\rceil`$ with fixed sufficiently large $`A`$, the exponential tail $`\mathbb P(N_\varepsilon\gt j)\le C e^{aL}q_0^j`$ from §2 gives, on summing $`n^2\mathbb P(N_\varepsilon\gt n)+\sum_{j\ge n}(2j+1)\mathbb P(N_\varepsilon\gt j)`$, $`\mathbb E[N_\varepsilon^2 1_{\{N_\varepsilon\gt n\}}]=o(L)`$. On $`\{N_\varepsilon\gt n\}`$ the absolute error sum is at most $`C N_\varepsilon`$ and on its complement it is at most $`A_n`$. Thus $`\|\sum_{i\lt N_\varepsilon}e_i\|_2=o(\sqrt L)`$. With $`N=N_\varepsilon`$ and $`M_j=\sum_{i=1}^j(Y_i-m)`$, we have $`mN-L=O-\sum_{i\lt N}e_i-M_N`$, where $`0\le O\le\log 2`$. Conditional rotation invariance gives conditional mean zero and variance $`s^2`$ for the martingale increments. Since $`\mathbb E N\lt \infty`$, the stopped sums converge in $`L^2`$ by martingale isometry, giving $`\mathbb E M_N=0`$ and $`\mathbb E M_N^2=s^2\mathbb E N`$. Taking expectations first and then using Cauchy–Schwarz for the covariance gives

```math
\mathbb E N_\varepsilon=L/m+o(\sqrt L),\qquad
\mathrm{Var}N_\varepsilon=(s^2/m^3)L+o(L).
```
