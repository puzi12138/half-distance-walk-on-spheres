# Failure of the flat-centered walk-on-spheres limit in $`C^1`$ domains

**English** · [简体中文](wos-c1-counterexample.zh-CN.md) · [Overview](../README.md)

For every $`d\ge 6`$ there is a bounded $`C^1`$ domain in $`\mathbb R^d`$ on which the half-distance walk on spheres has a positive-probability delay larger than its predicted Gaussian fluctuation scale. The example uses a graph containing small, narrow upward bumps at every dyadic height scale. Their horizontal footprints have summable total volume. Each bump influences step radii over a wider region.

Binder and Braverman analyze the order of the step count for a fractional-radius walk on spheres. Here the radius is exactly half the distance to the boundary, and the question is the fluctuation around the flat-model center. [Binder and Braverman, *The rate of convergence of the walk on spheres algorithm*](https://www.cs.toronto.edu/~mbraverm/Papers/BBlocaldim.pdf)

## 1. Statement

Let $`\delta(x)=\mathrm{dist}(x,\partial\Omega)`$. From a fixed $`X_0\in\Omega`$, use independent directions $`U_j`$ uniform on $`S^{d-1}`$ and define

```math
X_{j+1}=X_j+\tfrac12\delta(X_j) U_{j+1},
\qquad N_\varepsilon=\inf\{j\ge0:\delta(X_j)\le\varepsilon\}.
```

Write $`m=\mathbb E[-\log(1+U_{1,d}/2)]\gt 0`$, where $`U_{1,d}`$ is the last coordinate of $`U_1`$, and $`L_\varepsilon=\log(\delta(X_0)/\varepsilon)`$.

**Theorem.** Fix $`d\ge 6`$ and $`2/(d-1)\lt p\lt 1/2`$. There exists a bounded $`C^1`$ domain $`\Omega\subset\mathbb R^d`$ with the following property for every $`X_0\in\Omega`$. With positive probability, for all sufficiently small $`\varepsilon`$,

```math
N_\varepsilon-\frac{L_\varepsilon}{m}\ \ge\ c L_\varepsilon^{1-p}
```

for a deterministic $`c=c(d,p)\gt 0`$. In particular, the laws of $`(N_\varepsilon-L_\varepsilon/m)/\sqrt{L_\varepsilon}`$ are not tight as $`\varepsilon\downarrow0`$. On the event used in the proof, the limiting exit point lies on the portion of the graph at height zero.

## 2. The boundary graph

Set $`k=d-1`$. Choose $`\gamma\gt 0`$ and $`q\gt 1`$ such that

```math
k(p/2-\gamma)\gt 1,\qquad q\gamma\gt 1.
```

For integers $`n\ge n_0`$ write

```math
r_n=2^{-n},\quad a_n=n^{-p},\quad h_n=a_nr_n,\quad
\ell_n=n^{-\gamma},\quad w_n=h_n/\ell_n,\quad R_n=\tfrac12\sqrt{h_nr_n}.
```

Use the centers $`c_{n,l}`$ of the lattice of spacing $`R_n/\sqrt{k}`$ in $`[-3/2,3/2]^k`$. For all large $`n_0`$, every point of $`[-1,1]^k`$ is within $`R_n`$ of one center at scale $`n`$. The number of centers is at most $`C_k R_n^{-k}`$. Take a smooth nonnegative function $`\phi`$ supported in the open unit ball, with $`0\le\phi\le1`$ and $`\phi(0)=1`$, and put

```math
g_n(x')=h_n\sum_l \phi\!\left(\frac{x'-c_{n,l}}{w_n}\right),
\qquad f(x')=\left(\sum_{n\ge n_0} g_n(x')^q\right)^{1/q}.
```

Since $`w_n/R_n=2n^{-(p/2-\gamma)}\to0`$, we may take $`n_0`$ so large that the bumps of any single scale have disjoint supports and all supports lie in $`(-2,2)^k`$. Then $`0\le g_n\le h_n`$ and $`\|\nabla g_n\|_\infty\le C\ell_n`$. Also,

**(1)**

```math
\sum_{n,l}w_n^k\le C\sum_{n\ge n_0}(w_n/R_n)^k\lt \infty.
```

The right-hand tail tends to zero with $`n_0`$.

The map $`G\colon x'\mapsto(g_n(x'))_{n\ge n_0}`$ is $`C^1`$ with values in $`\ell^q`$. Indeed, the finite-coordinate truncations and their derivatives converge uniformly in the relevant norms by $`\sum h_n^q\lt \infty`$ and $`\sum\ell_n^q\lt \infty`$. The $`\ell^q`$ norm is continuously Fréchet differentiable off zero, with derivative of operator norm one. At any $`x'`$ with $`G(x')=0`$, every nonnegative $`g_n`$ has derivative zero, so $`DG(x')=0`$. The bound $`\big|\|G(x'+v)\|_q-\|G(x')\|_q\big|\le\|G(x'+v)-G(x')\|_q`$ gives $`Df(x')=0`$ there. The estimate $`\|Df\|\le\|DG\|`$ and continuity of $`DG`$ establish continuity of $`Df`$ across the zero set. Thus $`f\in C^1`$. On increasing $`n_0`$ we can ensure $`\|\nabla f\|_\infty\le1`$, $`\|f\|_\infty\lt 1/2`$, and $`\ell_n\le 1/2`$ for every $`n\ge n_0`$.

Choose a bounded smooth domain $`\Omega_0`$ in $`\{H\gt 0\}`$, where $`H`$ is the last coordinate, with flat bottom $`\{H=0\}`$ on a patch containing $`[-2,2]^k`$ in its interior. One explicit choice, for $`R\gt 2\sqrt{k}+2`$, is

```math
\Omega_0=\{(x',H):(H-R)^2+R^2\chi((|x'|^2-R^2)/R^2)\lt R^2\},
```

where $`\chi(s)=0`$ for $`s\le 0`$ and $`\chi(s)=\int_0^s e^{-1/u}\,du`$ for $`s\gt 0`$. The defining gradient is nonzero on the level surface. Its $`H`$-component is nonzero when $`H\ne R`$, and when $`H=R`$ the radial component is nonzero because $`\chi=1`$, $`\chi'\gt 0`$, and $`|x'|\gt R`$. Thus $`\partial\Omega_0`$ is smooth and $`\Omega_0`$ contains the cylinder $`\{|x'|\lt R,\ 0\lt H\lt 2R\}`$. We will choose $`R`$ sufficiently large in Section 4. Define

```math
\Omega=\Omega_0\cap\{(x',H):H\gt f(x')\}.
```

The modification lies in the flat bottom patch, where the boundary becomes the $`C^1`$ graph of $`f`$. The domain is connected because each nonempty vertical section meets the horizontal disk at height $`R`$, which is connected. Set

```math
E=\big\{(x',0): x'\in[-1/2,1/2]^k,\ f(x')=0\big\}\subset\partial\Omega.
```

## 3. A uniform distance deficit at each height

For every $`x=(x',H)\in\Omega`$ we have $`\delta(x)\le H`$, since the vertical segment from $`x`$ to the plane $`H=0`$ meets the boundary. Suppose $`x'\in[-1,1]^k`$ and $`r_n\le H\lt 2r_n`$. Then

**(2)**

```math
\frac{\delta(x)}H\le 1-\frac{h_n}{2H}\le 1-\frac{a_n}{4}.
```

If $`f(x')\ge h_n`$, the vertical segment to the graph gives $`\delta(x)\le H-h_n`$. Otherwise, a center within distance $`R_n`$ has $`f(c_{n,l})\ge g_n(c_{n,l})=h_n`$. Continuity gives a point $`b'`$ on the segment from $`x'`$ to that center with $`f(b')=h_n`$. Therefore

```math
\delta(x)^2\le(H-h_n)^2+R_n^2\le(H-h_n/2)^2,
```

where the second inequality uses $`R_n^2=h_nr_n/4\le h_nH/4`$ and $`h_n\le H`$. These two cases give (2).

## 4. Positive probability of a flat exit

We use Brownian motion with continuous paths. For a starting point $`x`$ in the half-space $`H\gt 0`$, let $`\tau_0`$ denote the first hit of the plane $`H=0`$. Its horizontal exit location has the half-space Poisson density

```math
y'\longmapsto C_d\,\frac{H}{(|y'-x'|^2+H^2)^{d/2}}.
```

The formula follows by mixing the horizontal Gaussian density at time $`t`$ with the first-passage-time density $`H e^{-H^2/(2t)}/(\sqrt{2\pi}t^{3/2})`$ of the independent vertical Brownian coordinate.

Use the reference pole $`x_*=(0,1)`$, with horizontal coordinate $`0\in\mathbb R^k`$. The event that the half-space Brownian motion exits into $`[-1/2,1/2]^k`$ has positive probability by the density formula. The sample path is bounded on the almost surely finite interval $`[0,\tau_0]`$. Thus by choosing $`R`$ large we get, with probability $`b\gt 0`$, exit into that box with the path in $`\Omega_0`$ throughout $`[0,\tau_0)`$. Fix such $`R`$.

All the points removed from $`\Omega_0`$ by the graph lie in the union of upper half-balls $`B((c_{n,l},0),2w_n)\cap\{H\gt 0\}`$. In fact, if $`f(x')\gt 0`$, take the first $`n`$ such that $`g_n(x')\gt 0`$. The heights satisfy $`h_{j+1}\le h_j/2`$, so

```math
f(x')\le \left(\sum_{j\ge n}h_j^q\right)^{1/q}\le 2h_n.
```

There is a center $`c_{n,l}`$ within $`w_n`$ of $`x'`$. Then $`0\lt H\le f(x')\le2h_n\le w_n`$ places $`(x',H)`$ in the claimed half-ball.

For each such half-ball, a half-space Brownian path starting at $`x_*`$ has probability at most $`C_d' w_n^k`$ of hitting its closure before $`\tau_0`$. To see this, stop at the first such hit. The height there is at most $`2w_n`$ and the horizontal coordinate is within $`2w_n`$ of $`c_{n,l}`$. By the same Poisson density and scaling, the conditional probability of exiting in the disk of radius $`4w_n`$ about $`c_{n,l}`$ is at least a dimension-dependent constant. The strong Markov property then bounds the hitting probability by a constant times the original half-space exit probability of that disk. At the pole $`x_*`$, the density is bounded, giving the claimed $`C_d' w_n^k`$ bound.

By (1) and a union bound, choose $`n_0`$ so large that the probability of hitting any of these half-balls before $`\tau_0`$ is below $`b/2`$. With probability at least $`b/2`$, Brownian motion stays in $`\Omega_0`$ up to its plane hit in the inner box and avoids all the removed points before that hit. By continuity the exit has $`f(x')=0`$, so it belongs to $`E`$. Consequently $`\omega_\Omega^{x_*}(E)\gt 0`$, where $`\omega_\Omega^x`$ denotes the law of the Brownian exit from $`x`$. The function $`x\mapsto\omega_\Omega^x(E)`$ is nonnegative and harmonic by the strong Markov property in interior balls. The strong maximum principle and connectedness give $`\omega_\Omega^x(E)\gt 0`$ for every $`x\in\Omega`$.

## 5. Near a flat exit, height and distance are comparable

Let $`x=(x',H)\in\Omega`$ be sufficiently close to $`E`$, let $`\delta=\delta(x)`$, and choose any closest boundary point $`b_x`$. Such a point exists by compactness. It belongs to the graph patch, since $`\delta\le H`$ and the patch contains an open neighborhood of $`E`$ in $`\partial\Omega`$. There are constants $`C,\alpha\gt 0`$ with

**(3)**

```math
\omega_\Omega^x(E)\le C\,(\delta/H)^\alpha.
```

For $`\delta/H\ge 1/4`$ the bound follows by enlarging $`C`$. Otherwise the height of $`b_x`$ exceeds $`3H/4`$, so an exit at $`E`$ requires leaving $`B(b_x,H/2)`$ before hitting $`\partial\Omega`$. For $`r\gt 0`$, the $`1`$-Lipschitz property of $`f`$ gives an exterior ball $`B(b_x-r e_d,r/4)`$, where $`e_d`$ is the vertical unit vector. Every Brownian starting point in $`B(b_x,r)`$, or on its boundary, is within distance $`2r`$ of the exterior ball's center. The concentric annulus formula gives probability at least

```math
p_d=\frac{2^{2-d}-3^{2-d}}{(1/4)^{2-d}-3^{2-d}}\gt 0
```

of hitting the closed exterior ball of radius $`r/4`$ before leaving the ball of radius $`3r`$ about the same center. The latter ball lies in $`B(b_x,4r)`$. Hence for each scale $`r=\delta,4\delta,4^2\delta,\ldots`$ with $`4r\le H/2`$, a path surviving to radius $`r`$ about $`b_x`$ has conditional probability at most $`1-p_d`$ of surviving to radius $`4r`$. Multiplying these estimates by the strong Markov property gives (3), with $`\alpha=-\log(1-p_d)/\log4`$.

To apply (3), couple the walk with Brownian motion $`B`$ by taking $`T_0=0`$, $`X_j=B_{T_j}`$, and $`T_{j+1}`$ the first exit after $`T_j`$ from $`B(X_j,\delta(X_j)/2)`$. By the strong Markov property and rotational invariance, each direction is uniform and independent of the preceding directions. The increasing times converge to the exit time $`\tau_\Omega`$. Indeed they are bounded by $`\tau_\Omega\lt \infty`$ almost surely, and a limit strictly smaller than $`\tau_\Omega`$ would give $`\delta(X_j)`$ bounded away from zero by continuity. That contradicts $`|X_{j+1}-X_j|=\delta(X_j)/2\to0`$, which follows from Brownian continuity at the limit of the times. Hence $`X_j\to X_\infty=B_{\tau_\Omega}`$. For the walk filtration $`\mathcal F_j=\sigma(X_0,\ldots,X_j)`$,

```math
\mathbb P(X_\infty\in E\mid\mathcal F_j)=\omega_\Omega^{X_j}(E)\longrightarrow\mathbf1_{\{X_\infty\in E\}}\quad\text{a.s.}
```

The equality follows from the Markov property and the limit from the upward martingale convergence theorem, since $`X_\infty`$ is measurable with respect to $`\sigma(\bigcup_j\mathcal F_j)`$. By (3) there is a deterministic $`\lambda_*\gt 0`$ such that on $`\{X_\infty\in E\}`$ we have $`\delta(X_j)/H_j\ge\lambda_*`$ eventually almost surely, where $`H_j`$ is the height of $`X_j`$.

## 6. The delay at the first boundary crossing

Set $`\lambda_j=\delta(X_j)/H_j\in(0,1]`$ and $`A_j=\log(H_0/H_j)`$. The last coordinate of the walk obeys the exact relation

```math
H_{j+1}=H_j(1+\lambda_j U_{j+1,d}/2).
```

By symmetry, the conditional mean increment of $`A_j`$ is

```math
m(\lambda_j),\qquad m(\lambda)=-\tfrac12\,\mathbb E\log(1-\lambda^2U_{1,d}^2/4),\qquad m=m(1).
```

Integrating the derivative of $`-\log(1-t U_{1,d}^2/4)`$ over $`t\in[\lambda^2,1]`$, and using $`\mathbb E U_{1,d}^2=1/d`$, gives

**(4)**

```math
m-m(\lambda)\ge \frac{1-\lambda^2}{8d}.
```

The martingale $`M_j=A_j-\sum_{i\lt j}m(\lambda_i)`$ has bounded differences. For each $`\eta\gt 0`$, the Azuma–Hoeffding bound gives $`\mathbb P(|M_j|\gt \eta j^{1-p})\le 2\exp(-c_\eta j^{1-2p})`$. These bounds are summable, hence $`M_j=o(j^{1-p})`$ almost surely.

On $`\{X_\infty\in E\}`$, eventually $`H_j\to0`$ and $`X_j'\in[-1,1]^k`$. Choose $`n(j)`$ with $`H_j\in[r_{n(j)},2r_{n(j)})`$. Since $`H_j\ge 2^{-j}H_0`$, we have $`n(j)\le j+O(1)`$. By (2) and (4), for some deterministic $`c_1\gt 0`$ the drift deficit is at least $`c_1(j+1)^{-p}`$ eventually on this event. By summation and the martingale estimate there is $`c_2\gt 0`$ such that, eventually almost surely on the event,

**(5)**

```math
A_j\le mj-c_2j^{1-p}.
```

The step-count stopping times $`N_\varepsilon`$ are finite almost surely since $`X_j\to\partial\Omega`$. The $`1`$-Lipschitz property of $`\delta`$ gives $`\delta(X_{j+1})\ge\delta(X_j)/2`$, so $`N_\varepsilon\ge L_\varepsilon/\log 2`$. In particular $`N_\varepsilon\to\infty`$ as $`\varepsilon\downarrow0`$. On $`\{X_\infty\in E\}`$, for all sufficiently small $`\varepsilon`$ we have $`\lambda_{N_\varepsilon}\ge\lambda_*`$ and therefore $`H_{N_\varepsilon}\le\varepsilon/\lambda_*`$. It follows that

```math
A_{N_\varepsilon}\ge \log(H_0/\varepsilon)+\log\lambda_*=L_\varepsilon+O(1).
```

Apply (5) at this first crossing and use $`N_\varepsilon\ge L_\varepsilon/\log 2`$ to obtain $`N_\varepsilon-L_\varepsilon/m\ge c L_\varepsilon^{1-p}`$ eventually. As $`1-p\gt 1/2`$, the centered and scaled count tends to $`+\infty`$ on an event of positive probability. More explicitly, for each $`K\gt 0`$,

```math
\liminf_{\varepsilon\downarrow0}\mathbb P\!\left(\frac{N_\varepsilon-L_\varepsilon/m}{\sqrt{L_\varepsilon}}\gt K\right)\ge \omega_\Omega^{X_0}(E)\gt 0.
```

This proves the asserted failure of tightness. The construction uses $`k\gt 4`$ to make the total footprint in (1) summable while keeping the drift deficit in (5) larger than the Gaussian scale.
