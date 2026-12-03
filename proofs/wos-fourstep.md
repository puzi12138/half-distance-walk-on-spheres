# Four-step density and cell occupation for the half-distance walk on spheres

**English** · [简体中文](wos-fourstep.zh-CN.md) · [Overview](../README.md)

This supplement proves a four-step transition density bound, its transfer to both endpoints of a step assigned to a deterministic Whitney cell, and a first-passage mean criterion at a fixed interior starting point. The density and occupation bounds work in every ambient dimension $`d\ge3`$.

## 1. Four-step smoothing

**Lemma 1.** Suppose $`d\ge3`$. Let $`r:\mathbb R^d\to[at,bt]`$ be $`1/2`$-Lipschitz, where $`0\lt a\lt b`$ and $`t\gt 0`$. Let $`K`$ be the one-step kernel of $`x\mapsto x+r(x)U`$, where $`U`$ is uniform on the unit sphere and the directions at different steps are independent. In the sense of domination of Borel measures,

**(1)**

```math
K^4(x,dz)\le C(d,a,b)t^{-d}\,dz,\qquad
\int_{\mathbb R^d} K(x,dz)\,dx\le2\,dz .
```
The first law is supported in the ball of radius $`4bt`$ about $`x`$.

Rescale to $`t=1`$. For $`0\lt \eta\lt a/10`$, perturb each step radius by an independent variable of density $`\lambda_\eta(s)=\eta^{-1}\lambda(s/\eta)`$, where $`\lambda`$ is a bounded probability density on $`[-1,1]`$. The perturbed one-step density is

**(2)**

```math
K_\eta(x,z)=\frac{\lambda_\eta(|z-x|-r(x))}{\sigma_{d-1}|z-x|^{d-1}},
```
where $`\sigma_{d-1}`$ is the area of the unit sphere. On a ray $`x=z+\rho\theta`$, the map $`\rho\mapsto\rho-r(z+\rho\theta)`$ is increasing with lower slope $`1/2`$ in difference quotients. Polar coordinates therefore give $`\int K_\eta(x,z)\,dx\le2`$. Both $`\mu_x(du)=K_\eta(x,u)\,du`$ and $`\nu_z(du)=K_\eta(u,z)\,du`$ give every ball of radius $`s`$ mass at most $`Cs^{d-1}`$. For small $`s`$, radially project the part of the ball in the supporting annulus onto the unit sphere. Its angular diameter is $`O(s)`$ since the radius is at least $`a-\eta`$. The radial integrals on each direction are at most $`1`$ and $`2`$, respectively, and the total mass bound handles large $`s`$. In particular the energies of these measures for the kernel $`|u-v|^{-1}`$ are bounded uniformly in $`\eta`$. For each fixed $`u`$ the contribution of $`2^{-j-1}\lt |u-v|\le2^{-j}`$ to the potential is at most $`C2^{-(d-2)j}`$. The measures are absolutely continuous, so the diagonal contributes zero.

For the forward overlap, let $`\ell=|x-x'|\gt 0`$. Center cylindrical coordinates on the axis through $`x,x'`$. If $`s`$ is the axial coordinate, $`\rho`$ the transverse radius, and $`u,v`$ the distances to the two centers, the absolute Jacobian of $`(s,\rho)\mapsto(u,v)`$ is $`\ell\rho/(uv)`$. The change of variables is one-to-one off the axis, with image given by the strict triangle inequalities. The factor $`\rho^{d-3}`$ left in the volume element is bounded on the annuli for $`d\ge3`$. The two radial densities each integrate to one, so

**(3)**

```math
\int K_\eta(x,z)K_\eta(x',z)\,dz\le C/\ell .
```

For the backward overlap, fix a spherical cap $`Q`$ of Euclidean diameter at most $`a/(100b)`$, and restrict $`K_\eta`$ to directions in $`Q`$, writing $`K_{\eta,Q}`$. Let $`\ell=|y-z|\gt 0`$. If $`\ell\le100\eta`$, the pointwise bound $`C/\eta`$ and the backward mass bound give overlap at most $`C/\ell`$. If $`\ell\gt 100\eta`$ and both factors are nonzero, put $`A=|x-y|`$, $`B=|x-z|`$, and $`D=A-B`$. Then $`|D|\le2\eta`$ and
$`\ell\le 2\eta+(b+\eta)\mathrm{diam}Q`$, so $`\ell\le a/20`$. Write $`x=(y+z)/2+sE+\rho\theta`$ with $`E=(z-y)/\ell`$ and $`\theta\in S^{d-2}\subset E^\perp`$. Here $`A=\sqrt{(s+\ell/2)^2+\rho^2}`$ and $`B=\sqrt{(s-\ell/2)^2+\rho^2}`$. For $`\rho\gt 0`$ the equation $`A-B=D`$ is invertible in $`s`$, with

**(4)**

```math
s(\rho,D)=D\sqrt{\tfrac14+\frac{\rho^2}{\ell^2-D^2}},\qquad
|\partial_\rho s|\le \frac{|D|}{\sqrt{\ell^2-D^2}} .
```
Since $`|D|\le \ell/50`$, we have $`|s|\le |D|/2+0.021\rho`$. On the support, $`A,B\in[a-\eta,b+\eta]`$, so $`\rho\in[a/2,2b]`$. In fact, $`\rho\lt a/2`$ would give $`|s+\ell/2|\lt 0.037a`$ and $`A\lt 0.51a`$. On the entire interval $`[a/2,2b]`$, $`|s\pm\ell/2|/\rho\lt 0.1`$ and $`|\partial_\rho s|\lt 0.021`$. The identity
```math
\partial_s D=\int_{s-\ell/2}^{s+\ell/2}\frac{\rho^2}{(w^2+\rho^2)^{3/2}}\,dw
```
gives $`\partial_sD\ge c\ell`$ there. With $`D,\theta`$ fixed, $`A(s(\rho,D),\rho)`$ has derivative at least $`9/10`$. The function $`r((y+z)/2+s(\rho,D)E+\rho\theta)`$ has Lipschitz constant at most $`3/5`$ in $`\rho`$. Thus $`F(\rho)=A-r(x)`$ has lower slope $`3/10`$, and the changes of variables $`s\mapsto D`$ and $`\rho\mapsto F(\rho)`$ are valid for the Lipschitz radius. The volume factor $`\rho^{d-2}`$ and both inverse radial denominator factors in (2) are bounded on the integration region. It follows that

**(5)**

```math
B_{\eta,Q}(y,z):=\int K_{\eta,Q}(x,y)K_{\eta,Q}(x,z)\,dx
\le \frac C\ell\int_{\mathbb R}\int_{\mathbb R}
\lambda_\eta(u)\lambda_\eta(u-D)\,du\,dD
=\frac C\ell .
```

By (3) and the energy bound on $`\mu_x`$, the forward two-step density $`K_\eta^{(2)}(x,\cdot)`$ has uniformly bounded $`L^2`$ norm. To get the backward $`L^2`$ bound, cover the sphere by finitely many caps of the chosen diameter. For each cap put $`f_Q(y)=\int K_{\eta,Q}(y,u)\,\nu_z(du)`$. Its $`L^2`$ norm squared is the pairing of $`B_{\eta,Q}(u,v)`$ with $`\nu_z(du)\nu_z(dv)`$, bounded by (5) and the energy estimate. Since $`K_\eta^{(2)}(\cdot,z)\le\sum_Q f_Q`$, the triangle inequality gives the backward $`L^2`$ bound using only same-cap overlaps. Cauchy–Schwarz applied to the two kernels then gives $`K_\eta^{(4)}(x,z)\le C`$. Under coupling with the same directions, the difference between the positions at step $`j+1`$ is at most $`3/2`$ times their difference at step $`j`$, plus $`\eta`$. Thus it is at most $`C_j\eta`$ through each fixed step $`j`$. The four-step density bound passes to the weak limit. For the backward mass, test against a nonnegative compactly supported continuous function of $`z`$ and integrate in $`x`$. Only a bounded set of $`x`$ contributes, so dominated convergence passes the bound $`2`$ to the exact measure. Rescaling proves (1). The support bound follows from summing the four step lengths.

## 2. Depth decay and boundary shadows

Let $`D\subset\mathbb R^d`$ be a bounded $`C^1`$ domain and let $`\delta(x)=\mathrm{dist}(x,\partial D)`$. The half-distance walk has kernel $`P`$ defined by $`X_{n+1}=X_n+\delta(X_n)U_{n+1}/2`$, filtration $`\mathcal F_n=\sigma(U_1,\ldots,U_n)`$, and $`\delta_n=\delta(X_n)`$. The distance is $`1`$-Lipschitz and $`\delta_{n+1}/\delta_n\in[1/2,3/2]`$. For some $`0\lt \alpha\lt 1`$, $`0\lt q\lt 1`$ and $`C\lt \infty`$, uniformly over interior starts,

**(6)**

```math
\mathbb E_x\delta_n^\alpha\le Cq^n\delta(x)^\alpha,\qquad
\mathbb E_x|\xi-x|^\alpha\le C\delta(x)^\alpha .
```
Here $`\xi`$ is the limiting boundary point and has law $`\omega^x`$, the harmonic measure with pole $`x`$.

For the first assertion, put $`s=\delta(x)`$ and take a nearest boundary point $`b`$ with inward normal $`\nu_b`$. For small $`s`$, $`x=b+s\nu_b`$. The uniform $`C^1`$ tangent approximation bounds the graph height relative to this tangent plane by $`o(s)`$ within distance $`3s`$ of $`b`$. The vertical graph point at the foot of $`x+su/2`$ gives the upper distance estimate. For the lower estimate every nearest boundary point to $`x+su/2`$ lies within $`3s`$ of $`b`$ by the triangle inequality. Thus $`\delta(x+su/2)/s=1+\langle \nu_b,u\rangle/2+o(1)`$ uniformly. Strict concavity gives a one-step contraction of $`\delta^\alpha`$ in a collar $`\{\delta\le s_0\}`$, with factor $`\rho\lt 1`$. The function $`v(x)=\min(1,(\delta(x)/s_0)^\alpha)`$ satisfies $`Pv\le v`$. Until the first entrance into $`\{\delta\le s_0/2\}`$, each step has conditional second moment at least $`s_0^2/16`$. The stopped squared-increment identity for the bounded martingale $`X_n`$ gives a uniform finite bound on the expected entrance time. Choose $`T`$ so that entrance by $`T`$ has probability at least $`1/2`$ from every start. Inside the collar $`P^Tv\le Pv\le\rho v`$. Outside it, superharmonicity after entrance gives $`P^Tv\le1-(1-2^{-\alpha})/2`$. Iteration and comparability of $`v`$ with $`\delta^\alpha`$ prove the first bound in (6).

By summing the expected $`\alpha`$-powers of the step lengths, the chain converges almost surely and the limit lies on the boundary. Subadditivity gives the second bound in (6). Realize the directions by Brownian exits from the walk's successive balls. The exit times increase to a time at most the exit time of $`D`$. Continuity and the limiting boundary point force equality, which identifies the law of $`\xi`$.

For fixed $`c,C_1\gt 0`$, (6) gives a uniform bound on $`\mathbb E_x\sum_{j\ge0}1_{\{ch\le\delta_j\le C_1h\}}`$ for starts with $`\delta(x)\le C_1h`$. Indeed, each term is at most $`Cq^j(C_1/c)^\alpha`$. The same bound on subsequent visits holds after a first entrance to any subset of this band by the strong Markov property.

## 3. Occupation of both endpoints

Fix a starting point $`x_0\in D`$, and write $`\omega=\omega^{x_0}`$. Let $`Q`$ be a deterministic dyadic cube of side $`h`$ in a buffered boundary graph chart. An assigned region $`W_Q`$ can be any Borel set in $`\{c_-h\le\delta\le c_+h\}\cap B(y_Q,C_0h)`$ for a boundary center $`y_Q`$ and positive fixed constants. Define $`W_Q^*`$ to be the region in $`D`$ of depth between $`(2/3)^4c_-h`$ and $`16c_+h`$, within $`(C_0+15c_+)h`$ of $`y_Q`$. Define $`W_Q^+`$ to have depth between $`c_-h/2`$ and $`3c_+h/2`$, within $`(C_0+c_+/2)h`$ of $`y_Q`$. This includes $`W_Q`$ and every one-step endpoint from $`W_Q`$. Chart buffers allow these fixed enlargements at all sufficiently small $`h`$.

If $`X_n\in W_Q`$ and $`n\ge4`$, then $`X_{n-4}\in W_Q^*`$. The depth bounds follow from the four ratios, and the four step lengths sum to at most $`(1+2+4+8)c_+h`$. From any start in $`W_Q^*`$, all radii along the next four steps agree with the globally $`1/2`$-Lipschitz function obtained by clamping $`\delta/2`$ to

**(7)**

```math
\left[2^{-4}(2/3)^4c_-h,\ (3/2)^3\,16c_+h/2\right].
```
Indeed the radii used are at times $`0,1,2,3`$ after this start. Thus (1) gives the conditional estimate, for every nonnegative Borel function $`H`$,

**(A)**

```math
\mathbb E_{x_0}\!\left[1_{\{X_n\in W_Q\}}H(X_n)\mid\mathcal F_{n-4}\right]
\le C h^{-d}1_{\{X_{n-4}\in W_Q^*\}}\int_{W_Q}H(z)\,dz .
```
To bound the other endpoint, compose the restricted law on $`W_Q`$ with the one-step kernel. On $`W_Q`$ this kernel agrees with the clamped kernel in (7). The reverse mass estimate in (1) bounds its integral over starting points in $`W_Q`$ by $`2\,dz`$. Hence

**(B)**

```math
\mathbb E_{x_0}\!\left[1_{\{X_n\in W_Q\}}H(X_{n+1})\mid\mathcal F_{n-4}\right]
\le C h^{-d}1_{\{X_{n-4}\in W_Q^*\}}\int_{W_Q^+}H(z)\,dz .
```
In particular both estimates apply to functions indexed by the assigned cell. A cell can be fixed before conditioning, followed by summation over the countable grid.

Choose a constant $`R`$ such that every start in $`W_Q^*`$ has probability at least $`1/2`$ to land in $`\Delta_Q=B(y_Q,Rh)\cap\partial D`$. This follows from the displacement bound in (6) and the bounded depth and distance to $`y_Q`$ in $`W_Q^*`$. At the first entrance into $`W_Q^*`$, the strong Markov property gives a probability of entrance at most $`2\omega(\Delta_Q)`$. Thereafter the expected number of visits to its depth band is bounded as above. Consequently,

**(C)**

```math
\mathbb E_{x_0}\sum_{k\ge0}1_{\{X_k\in W_Q^*\}}\le C\omega(\Delta_Q).
```
Summing (A) and (B) over $`n\ge4`$ gives for either endpoint the measure bound $`C h^{-d}\omega(\Delta_Q)\,dz`$ on its respective region, with the event $`X_n\in W_Q`$ in both sums. The starting point and the first three later states can be handled as a finite prefix. For bounded step errors the total cost is $`O(1)`$, and those four states cannot occur in $`W_Q`$ if $`c_+h\lt 2^{-3}\delta(x_0)`$.

In dimension five the coefficient against full volume is $`h^{-5}`$. In coordinates $`z=(s,A_Q(s))+v\nu_Q`$ around a fixed affine graph, the Jacobian is $`\sqrt{1+|\nabla A_Q|^2}`$ and the normal coordinate ranges over a set of length $`O(h)`$ in the enlarged cell. Thus if $`H(z)`$ is a nonnegative function $`\Psi(s)`$ of the horizontal coordinate, the bound is

**(8)**

```math
C h^{-4}\omega(\Delta_Q)\int_{CQ}\Psi(s)\,ds .
```
Here $`CQ`$ is a fixed horizontal enlargement containing the projected cell, as for the affine planes fitted in the chart. At each point only a bounded number of enlarged cells contribute because depth restricts the grid to a bounded number of scales, with bounded overlap within each scale.

### Eligible visits

By Dahlberg's theorem, $`\omega\ll\sigma`$, where $`\sigma`$ is surface measure on $`\partial D`$. For $`M\ge1`$ let $`E_M=\{d\omega/d\sigma\le M\}`$ for a Borel representative, and set $`p_M(x)=\mathbb P_x(\xi\in E_M)`$. Call a visit at time $`n\ge4`$ eligible if $`p_M(X_{n-4})\ge3/4`$. [Dahlberg, *Estimates of harmonic measure*](https://doi.org/10.1007/BF00280445)

Multiply (A) and (B) by this $`\mathcal F_{n-4}`$-measurable indicator. At an eligible source state in $`W_Q^*`$ the conditional probability of $`\xi\in E_M\cap\Delta_Q`$ is at least $`1/4`$. Applying the first-entrance argument to eligible source states bounds their expected visits by $`C\omega(E_M\cap\Delta_Q)\le CM h^{d-1}`$. For either endpoint the eligible occupation is therefore bounded by $`CM h^{-1}\,dz`$ on the corresponding region. The conditional probabilities $`p_M(X_k)=\mathbb E_{x_0}[1_{\{\xi\in E_M\}}\mid\mathcal F_k]`$ converge almost surely to $`1_{\{\xi\in E_M\}}`$. On $`\{\xi\in E_M\}`$ all sufficiently late visits are eligible simultaneously for all cells. The events $`\{\xi\in E_M\}`$ exhaust a set of full probability as $`M\to\infty`$.

## 4. An $`L^1`$ criterion for the first-passage mean

Let $`D_n=\log(\delta(x_0)/\delta_n)`$ and $`L=\log(\delta(x_0)/\varepsilon)`$, and write $`N_\varepsilon=\inf\{n:D_n\ge L\}`$. For any $`\mathcal F_i`$-measurable unit normals $`\nu_i`$, put

**(9)**

```math
Y_{i+1}=-\log(1+\langle U_{i+1},\nu_i\rangle/2),\quad
m=\mathbb E Y_1\gt 0,\quad
e_i=D_{i+1}-D_i-Y_{i+1}.
```
The $`Y_i`$ are identically distributed and independent of the preceding filtration by rotation invariance. Strict convexity of $`-\log`$ gives $`m\gt 0`$. The distance ratios bound $`|e_i|`$ uniformly. Assume that at this fixed pole,

**(10)**

```math
\mathbb E_{x_0}\sum_{i\lt n}|e_i|=o(\sqrt n).
```
By (6), $`\mathbb P_{x_0}(N_\varepsilon\gt n)\le C e^{\alpha L}q^n`$. For sufficiently large fixed $`A`$, putting $`n_L=\lceil AL\rceil`$ and summing this bound gives $`\mathbb E_{x_0}[N_\varepsilon1_{\{N_\varepsilon\gt n_L\}}]=O((1+L)e^{-cL})`$. On $`\{N_\varepsilon\le n_L\}`$ the stopped absolute error sum is bounded by the sum through $`n_L`$, and on the complement it is $`O(N_\varepsilon)`$. Thus $`\mathbb E_{x_0}|\sum_{i\lt N_\varepsilon}e_i|=o(\sqrt L)`$. At the first crossing the overshoot is in $`[0,\log2]`$. The centered sum of the $`Y_i`$ through $`N_\varepsilon`$ has mean zero by optional sampling, since the increments are bounded and $`\mathbb E_{x_0}N_\varepsilon\lt \infty`$. Taking expectations in the crossing identity yields

**(11)**

```math
\mathbb E_{x_0}N_\varepsilon=L/m+o(\sqrt L).
```
