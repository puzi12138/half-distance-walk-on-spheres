# Boundary step-count fluctuations of the half-distance walk on spheres

**English** · [简体中文](wos-classification.zh-CN.md) · [Overview](../README.md)

The flat-model Gaussian law holds on every bounded $`C^1`$ domain in ambient dimensions two through five. In each dimension six and above, a bounded $`C^1`$ graph domain gives a positive-probability delay larger than the Gaussian scale. A quantitative continuity condition on the normal, satisfied in particular by $`C^{1,\alpha}`$ boundaries, gives the flat law in every dimension.

## 1. The classification

Fix an integer $`d\ge2`$, a bounded connected open set $`D\subset\mathbb R^d`$ with $`C^1`$ boundary, and an interior point $`X_0=x_0`$. Write $`\delta(x)=\mathrm{dist}(x,\partial D)`$. Let $`U_i`$ be independent uniform directions on $`S^{d-1}`$ and set

```math
X_{i+1}=X_i+\tfrac12\delta_i U_{i+1},\qquad
\delta_i=\delta(X_i),\quad
N_\varepsilon=\inf\{i\ge0:\delta_i\le\varepsilon\},\quad
L=\log(\delta_0/\varepsilon).
```

For a uniform sphere direction $`U`$, put $`Y=-\log(1+U_d/2)`$, $`m=\mathbb E Y`$, $`s^2=\mathrm{Var}Y`$. Strict Jensen inequality gives $`m\gt 0`$, and the coordinate distribution is nonconstant, so $`s^2\gt 0`$. Let $`\mathcal F_n=\sigma(U_1,\ldots,U_n)`$, $`\mathcal F_\infty=\sigma(\bigcup_n\mathcal F_n)`$, and $`Z\sim\mathcal N(0,s^2/m^3)`$.

**Theorem.** As $`\varepsilon\downarrow0`$, the following conclusions hold.

**1.** In every dimension, the walk converges almost surely to a boundary point $`\xi`$ with harmonic measure from $`x_0`$, and $`N_\varepsilon/L\to1/m`$ almost surely.

**2.** If $`2\le d\le5`$, every such domain satisfies

```math
T_\varepsilon=(N_\varepsilon-L/m)/\sqrt L\ \Longrightarrow\ Z.
```

The convergence is mixing with respect to $`\mathcal F_\infty`$. For every bounded $`\mathcal F_\infty`$-measurable $`W`$ and bounded continuous $`\psi`$, $`\mathbb E[W\psi(T_\varepsilon)]\to\mathbb EW\,\mathbb E\psi(Z)`$. In particular $`(T_\varepsilon,\xi)`$ and $`(T_\varepsilon,X_{N_\varepsilon})`$ converge to the product of the Gaussian and harmonic measures. For $`2\le d\le4`$ we also have $`\mathbb E N_\varepsilon=L/m+o(\sqrt L)`$ and $`\mathrm{Var}N_\varepsilon=(s^2/m^3)L+o(L)`$.

For every fixed interior start in a bounded $`C^1`$ domain of dimension five, $`\mathbb E N_\varepsilon=L/m+o(\sqrt L)`$ and $`\mathrm{Var}N_\varepsilon=(s^2/m^3)L+o(L)`$. [Five-dimensional moment proof](wos-d5-moments.md)

**3.** In every dimension the same conclusion holds if the inward unit normal has a uniform nondecreasing modulus $`\vartheta`$ satisfying

**(1.1)**

```math
\int_{e^{-t}}^1\vartheta(u)\,\frac{du}{u}=o(\sqrt t)\qquad(t\to\infty).
```

Only small distances matter in this definition. Extend the modulus boundedly up to one if necessary. Under (1.1), $`\mathbb E N_\varepsilon=L/m+o(\sqrt L)`$ and $`\mathrm{Var}N_\varepsilon=(s^2/m^3)L+o(L)`$. A Dini modulus, $`\int_0^1\vartheta(u)\,du/u\lt \infty`$, gives $`\mathbb E N_\varepsilon=L/m+O(1)`$ and a variance remainder $`O(\sqrt L)`$. This covers every $`C^{1,\alpha}`$ boundary with $`0\lt \alpha\le1`$.

**4.** If $`d\ge6`$, for each $`2/(d-1)\lt \beta\lt 1/2`$ there exists a bounded $`C^1`$ domain in which, from every interior point, an event of positive probability satisfies $`N_\varepsilon-L/m\ge c L^{1-\beta}`$ for all sufficiently small $`\varepsilon`$. The normalized laws are not tight. [Counterexample and proof](wos-c1-counterexample.md)

Binder and Braverman studied the dependence of the order of the walk length on domain geometry. Here the radius is exactly $`\delta/2`$, the center is the half-space center $`L/m`$, and the quantity in question is its second-order fluctuation. [Binder and Braverman, *The rate of convergence of the walk on spheres algorithm*](https://www.cs.toronto.edu/~mbraverm/Papers/BBlocaldim.pdf)

The common comparison is a sum of independent flat increments. In §2 a quantitative normal modulus controls its error along a path. For a general $`C^1`$ boundary, §3 estimates how often the walk samples a region near the boundary, and §4 combines this estimate with the quadratic cost of a horizontal displacement to a nearest point. The horizontal volume of a ball in four boundary dimensions is the limiting case of the resulting summation. Section 5 passes from log-distance to the first crossing. Section 6 explains how the same geometry yields a counterexample in higher dimensions.

## 2. Tangent approximation, decay of the distance and the quantitative case

The distance is 1-Lipschitz, so $`\delta_{i+1}/\delta_i\in[1/2,3/2]`$. For $`x\in D`$, choose a nearest boundary point $`b=b(x)`$ measurably. For example, the compact-valued minimizer set has closed graph in $`D\times\partial D`$ and admits a Borel selector by the measurable selection theorem (its intersections with open sets have Borel projections by compact exhaustion). At a minimizer the segment from $`b`$ to $`x`$ is perpendicular to its tangent plane. Near the boundary its direction is the inward normal $`\nu_b`$, since the open segment is inside $`B(x,\delta(x))\subset D`$.

Write $`r=\delta(x)`$, $`y=x+ru/2`$. Use the tangent chart at $`b`$ with vertical axis $`\nu_b`$. By compactness of the $`C^1`$ boundary a fixed finite collection of chart neighborhoods and a common smaller radius suffice. Within $`Cr`$ the graph has height at most $`Cr\vartheta(Cr)`$ from this plane, by integrating its gradient from $`b`$. All nearest points to $`y`$ are within $`3r`$ of $`b`$. The graph point vertically above the plane foot gives an upper distance bound, and comparison with any minimizing graph point gives the lower bound. The signed height of $`y`$ is $`r(1+u\cdot\nu_b/2)\ge r/2`$. Consequently, uniformly for small $`r`$ and all $`u`$,

**(2.1)**

```math
\left|\delta(y)/r-(1+u\cdot\nu_b/2)\right|\le C\vartheta(Cr).
```

This estimate holds for each minimizing point. More generally, for any $`\mathcal F_i`$-measurable choice of unit vectors $`\nu_i`$, the variables $`Y_{i+1}=-\log(1+U_{i+1}\cdot\nu_i/2)`$ are independent with common law $`Y`$. Their conditional laws given $`\mathcal F_i`$ are fixed by rotation invariance. Iteration also makes every finite block after time $`j`$ independent of $`\mathcal F_j`$. Let $`e_i=-\log(\delta_{i+1}/\delta_i)-Y_{i+1}`$.

For any fixed $`0\lt a\lt 1`$, strict concavity gives $`\mathbb E(1+U_d/2)^a\lt 1`$. Formula (2.1) gives a collar $`r\le r_0`$ on which $`\mathbb E_x\delta_1^a\le\rho r^a`$ for some $`\rho\lt 1`$. In fact there are $`C\lt \infty`$ and $`q_0\lt 1`$ such that, uniformly over all interior starts,

**(2.2)**

```math
\mathbb E_x\delta_n^a\le Cq_0^n\delta(x)^a.
```

Indeed, $`v(x)=\min(1,(\delta(x)/r_0)^a)`$ satisfies $`Pv\le v`$ for the one-step transition $`P`$. Up to entrance in $`\{\delta\le r_0/2\}`$, each conditional mean squared displacement is at least $`r_0^2/16`$. Applying the squared-increment identity to the bounded vector martingale stopped at entrance or after $`n`$ steps gives an expected entrance time at most $`16\mathrm{diam}(D)^2/r_0^2`$. Choose $`T`$ so that entrance by $`T`$ has probability at least $`1/2`$ from all starts. In the collar $`P^T v\le Pv\le\rho v`$. Outside it, superharmonicity after entrance yields $`P^T v\le1-(1-2^{-a})/2`$. Iteration and comparability of $`v`$ to $`\delta^a`$ prove (2.2).

The $`a`$-powers of all step lengths have finite expected sum. The walk thus converges almost surely, with boundary limit $`\xi`$, and subadditivity gives

**(2.3)**

```math
\mathbb E_x|\xi-x|^a\le C\delta(x)^a.
```

Realize the steps by successively stopping Brownian motion on the spheres of radius $`\delta_i/2`$. Their exit times increase to a limit at most the exit time from $`D`$, which is finite almost surely. Brownian continuity and $`\xi\in\partial D`$ force equality. This proves the assertion about harmonic measure and also gives $`X_{N_\varepsilon}\to\xi`$ almost surely since $`N_\varepsilon\ge L/\log2`$.

For the nearest-point choice of $`\nu_i`$, (2.1) and Lipschitz continuity of the logarithm on $`[1/2,3/2]`$ imply $`e_i\to0`$ almost surely. The strong law for the $`Y_i`$ gives $`\log(\delta_0/\delta_n)/n\to m`$. This implies the asserted first-passage law of large numbers even when the distance increases on some steps. For every $`0\lt \eta\lt m`$, the log-distance lies between $`(m-\eta)n`$ and $`(m+\eta)n`$ for all sufficiently large $`n`$. Once $`L`$ exceeds the finite initial maximum, these two lines bound its first-passage time between $`L/(m+\eta)`$ and $`\lceil L/(m-\eta)\rceil`$.

For the quantitative assertion, choose $`\lambda\gt 0`$ small so that (2.2) gives $`\mathbb P(\delta_n\gt e^{-\lambda n})\le C e^{-cn}`$. There is an index $`J`$ with exponential upper tail beyond which $`\delta_n\le e^{-\lambda n}`$ and (2.1) applies. Thus

**(2.4)**

```math
\sum_{i\lt n}|e_i|\le C J+C\sum_{i\lt n}\vartheta(Ce^{-\lambda i}).
```

The deterministic sum is $`o(\sqrt n)`$ under (1.1), by monotonicity and the integral test, and bounded under the Dini condition. Moreover $`\mathbb P(N_\varepsilon\gt n)\le\mathbb P(\delta_n\gt \varepsilon)\le C\exp(aL-cn)`$, so $`\mathbb E N_\varepsilon^v=O((1+L)^v)`$ for each $`v\gt 0`$. For $`N=N_\varepsilon`$, (2.4) yields $`\|\sum_{i\lt N}e_i\|_2=o(\sqrt L)`$ under (1.1), since the deterministic sum is bounded by $`C_\eta+\eta\sqrt n`$ for every $`\eta\gt 0`$. Its norm is $`O(1)`$ under Dini.

At the crossing the overshoot $`O=\log(\delta_0/\delta_N)-L`$ lies in $`[0,\log2]`$. Write $`M_n=\sum_{i=1}^n(Y_i-m)`$. Then $`mN-L=O-\sum_{i\lt N}e_i-M_N`$. Optional sampling, justified by the bounded increments and $`\mathbb E N\lt \infty`$, gives $`\mathbb E M_N=0`$ and $`\mathbb E M_N^2=s^2\mathbb EN`$. Taking expectations and then variances, with Cauchy–Schwarz for the covariance, proves the moment assertions of §1. The distributional inversion is given in §5.

## 3. Occupation at both endpoints

Write $`p=d-1`$ and $`\omega=\omega^{x_0}`$. The number of visits to any band $`ch\le\delta\le Ch`$ after its first entrance has uniformly bounded expectation by (2.2), summed over future steps. For $`d\ge3`$, the four-step kernel from a possible predecessor of a cell of depth $`h`$ has volume density at most $`C h^{-d}`$, by clamping the radius on the range needed for four steps. In the reverse two-step estimate one first bounds each spherical cap in $`L^2`$ by its same-cap energy and then uses the triangle inequality over finitely many caps. The first four starting states contribute bounded total error. [Full kernel and occupation proof](wos-fourstep.md)

Let $`E_M=\{d\omega/d\sigma\le M\}`$ and $`p_M(x)=\omega^x(E_M)`$, where $`\sigma`$ is surface measure. For $`i\ge4`$ a regular step satisfies $`p_M(X_{i-4})\ge3/4`$. Fix its candidate cell $`Q`$ before conditioning. A predecessor four steps earlier has depth comparable to $`h`$ and lies within $`Ch`$ of the cell. By (2.3) its conditional probability of landing in an enlarged boundary cap $`\Delta_Q`$ exceeds $`1/2`$. At the first regular source in this predecessor region the conditional probability of landing in $`E_M\cap\Delta_Q`$ is at least $`1/4`$. Multiplying the entrance probability by the uniform band visit bound gives expected source occupation at most $`C\omega(E_M\cap\Delta_Q)\le CMh^p`$. The regularity indicator is measurable before smoothing. Thus, for either endpoint $`X_{i+b}`$, $`b=0,1`$, the expected occupation restricted to regular steps assigned to $`Q`$ is dominated by $`CMh^{-1}\,dx`$ on its enlarged cell. For $`b=1`$ this uses the reverse one-step mass bound $`2\,dx`$ after restricting $`X_i`$ to the cell. On $`\{\xi\in E_M\}`$, martingale convergence makes every sufficiently late step regular. These events exhaust full probability by absolute continuity of harmonic measure. For $`d=2`$ we use the direct one-step estimate of §4.5.

## 4. Comparison of distances to affine planes

Take one graph chart $`x_d=f(x')`$, with the domain above the graph and local slope small. Take nested chart buffers with compact inner cores covering the boundary. For a sufficiently shallow start, assign the first chart whose core contains a nearest boundary point. The assignment is Borel because the test is equality of distance to a compact core and distance to the whole boundary. Use the half-open base cube containing the horizontal coordinate in this chart. The larger trimmed subchart contains both endpoints for all sufficiently shallow steps and is used for the occupation lemma. Use a smooth cutoff to extend $`f`$ to a compactly supported $`C^1`$ function, equal to the given graph on the ambient part used in the estimates. Let $`\varphi`$ be a nonnegative compactly supported smooth even mollifier of mass one and $`f_h=f*\varphi_h`$, using $`h=2^{-j}`$. For the dyadic depth $`h\le\delta(X_n)\lt 2h`$ and $`X_n'\in Q`$, let $`A_Q`$ be the affine Taylor polynomial of $`f_h`$ at the center of $`Q`$. Let $`\nu_Q`$ be its upward unit normal, and write $`H_Q(x)`$ for the normal height and $`z_Q(x)`$ for the horizontal coordinate of the orthogonal projection of $`x`$ onto its graph.

Both endpoints lie in an enlarged cell $`W_Q^+`$ with $`h/2\le\delta(x)\lt 3h`$ and with $`x'`$ within $`Ch`$ of $`Q`$, for an absolute enlargement constant $`C`$. For all $`x\in W_Q^+`$, the vertical difference $`x_d-f(x')`$ lies between $`\delta(x)`$ and $`(1+\mathrm{Lip}f)\delta(x)`$ using only the local slope. Also $`|f(x')-A_Q(x')|\le C\mathrm{Lip}(f)h`$ using only that slope, as each averaging point lies in the chart when $`h`$ is small. Thus $`H_Q(x)\asymp h`$ is positive in the sufficiently small slope chart. The base projections $`z_Q(x)`$ lie within $`Ch`$ of $`Q`$. Nearest points $`(y,f(y))`$ have $`|y-z_Q(x)|\le Ch`$.

For $`b(y)=f(y)-A_Q(y)`$ and $`z=z_Q(x)`$, expanding the squared distance gives
```math
 |x-(y,f(y))|^2
 =H_Q(x)^2+|(y,A_Q(y))-(z,A_Q(z))|^2
   -2b(y)(x_d-A_Q(y))+b(y)^2.
```
For the nearest point, $`|x_d-A_Q(y)|\le Ch`$. This bounds the possible shortening in $`\delta(x)/h`$ relative to $`H_Q(x)/h`$ by a multiple of
```math
 \sup_{|y-z|\le Ch}
 \left(\frac{|f(y)-A_Q(y)|}{h}-c\frac{|y-z|^2}{h^2}\right)_+ .
```
Taking the graph point above $`z`$ bounds the possible lengthening by $`|f(z)-A_Q(z)|/h`$, covered by the same supremum. Write $`D_l=f_{2^{-l-1}}-f_{2^{-l}}`$ for $`l\ge j`$. Set
```math
 B_{j,Q}=h\sup_{y\in CQ}|D^2 f_h(y)|,\qquad
 \eta_{j,Q}(x)=\sup_{|y-z|\le Ch}
 \left(C\sum_{k\ge0}|D_{j+k}(y)|/h-c|y-z|^2/h^2\right)_+ .
```
Here $`CQ`$ is a fixed dilate covering all $`y`$ under consideration. The telescoping expansion $`f=f_h+\sum_{k\ge0}D_{j+k}`$ converges uniformly. Taylor's formula gives

**(4.1)**

```math
 |\delta(x)-H_Q(x)|/h\le C B_{j,Q}+C \eta_{j,Q}(x).
```
The affine identity $`H_Q(X_{n+1})-H_Q(X_n)=\delta(X_n)\nu_Q\cdot U_{n+1}/2`$ and the lower bound $`1/2`$ on the flat and true distance ratios show that the absolute log-increment error is bounded by

**(4.2)**

```math
 C\big(B_{j,Q}+\eta_{j,Q}(X_n)+\eta_{j,Q}(X_{n+1})\big).
```
For deep steps one can use an arbitrary adapted unit vector. Such steps are almost surely finite in number by the exponential tail estimate for $`\delta(X_n)`$.

### 4.1 Dyadic square energies

With $`w=2^{-l}`$, let $`P`$ range over the $`w`$-cubes and put $`b_{l,P}=w^{-1}\sup_P |D_l|`$ and $`E_l=\sum_P w^p b_{l,P}^2`$. Then

**(4.3)**

```math
 \sum_{l\ge0} E_l+\sum_{j\ge0}\sum_Q h^p B_{j,Q}^2
 \le C \|\nabla f\|_2^2.
```
For the first sum, scaled local $`W^{s,2}`$ embedding for any integer $`s\gt p/2`$ bounds $`w^p b_{l,P}^2`$ by $`C\sum_{|\alpha|\le s}w^{2|\alpha|-2}\int_P|\partial^\alpha D_l|^2`$. The Fourier multiplier of $`D_l`$ is $`\widehat\varphi(w\xi/2)-\widehat\varphi(w\xi)`$, of order $`O(|w\xi|^2)`$ at zero by evenness and rapidly decaying at infinity. After factoring $`|\xi|^2`$, the sum of the scaled squared multipliers in $`l`$ is uniformly bounded by geometric series at $`|w\xi|\lessgtr1`$. For the second sum, apply the same local embedding to $`D^2f_h`$ on $`CQ`$, using bounded overlap. Here the factored multiplier squared is bounded by $`C|h\xi|^{2|\alpha|+2}|\widehat\varphi(h\xi)|^2`$, again dyadically summable. Plancherel proves (4.3).

### 4.2 Occupation in affine coordinates

For each assigned cell $`Q`$ keep its deterministic plane fixed at both endpoints. The coordinates $`x=(z,A_Q(z))+v\nu_Q`$ have bounded Jacobian, and the normal coordinate spans an interval of length $`O(h)`$. In dimension five this integration changes the unrestricted factor $`h^{-5}`$ to $`h^{-4}`$, and the regular bound $`CM/h`$ to $`CM`$ against horizontal volume. In §§4.3–4.4 every occupation sum is over steps assigned to $`Q`$, with the regularity event at time $`i-4`$ and either endpoint evaluated in this same plane. For $`p=1`$ the square-summability conclusion of §4.3 follows directly from §4.5. The occupation calculation in §4.3 applies for $`p=2,3`$.

### 4.3 Boundary dimension $`p\lt 4`$

Choose positive weights $`\lambda_k\asymp 2^{-\theta k}`$ of sum one, with $`\theta\gt 0`$ small. The supremum defining $`\eta`$ is bounded by the sum of the envelopes at each $`k`$, each with the quadratic penalty multiplied by $`\lambda_k`$. For $`l=j+k`$ the contribution for $`y\in P`$ is at most $`a_P=C2^{-k}b_{l,P}`$ and can occur only within distance $`R=C h(a_P/\lambda_k)^{1/2}`$ of $`P`$, so its squared integral in $`z`$ is at most $`Ca_P^2(w^p+R^p)`$. In addition $`a_P\le C2^{-k}`$, with the chart Lipschitz constant absorbed into $`C`$. Each $`P`$ can occur in at most $`C`$ cells $`Q`$ at fixed $`j`$, due to the restriction $`|y-z|\le Ch`$ and the position of $`z`$ near $`Q`$. Summing the measure estimate over $`Q,P`$ gives an expected square bound for the $`k`$-envelope of
```math
 CM\left(2^{-2k}+2^{-(2-p/2)k}\lambda_k^{-p/2}\right)E_{j+k}.
```
Since $`p\lt 4`$, take $`\theta`$ small enough for the parentheses to decay geometrically, and apply Cauchy's inequality across $`k`$ with a weight whose inverse growth is slower than that decay. Then sum over $`j,k`$ using (4.3). The result is a finite expected sum of squared errors over all regular visits, including the coarse $`B_{j,Q}`$ term. On $`\{\xi\in E_M\}`$, late visits are regular. Taking the countable union of $`E_M`$ gives square summability along almost every path. Dropping a finite prefix and applying Cauchy–Schwarz to the tail gives

**(4.4)**

```math
\sum_{i\lt n}|e_i|=o(\sqrt n)\quad\text{almost surely}.
```

### 4.4 Critical boundary dimension $`p=4`$


At each $`k`$, call the contribution near when $`|y-z|\le C_0 w`$ and far otherwise, with $`C_0\gt 0`$ fixed. The near sum is bounded by $`\sum_{k\ge0}\max_{P:\mathrm{dist}(z,P)\le C_0w} a_P`$. Its $`k`$-term has expected square occupation, summed over $`Q`$ at fixed $`j`$, at most $`CM2^{-2k}E_{j+k}`$. Cauchy's inequality across $`k`$ with geometrically decaying weights gives a finite square sum over $`j`$, as does (4.3) for the coarse term. For the far envelope keep the same penalty as in $`\eta`$ and restrict the term at $`k`$ by $`1_{\{|y-z|\gt C_0w\}}`$.

Let $`t_K=C_1 2^{-K}`$ with $`C_1`$ large enough that the uniform tail from $`k\gt K`$ is at most $`t_K/4`$ and the whole envelope is bounded by $`t_0`$. If the far envelope exceeds $`t_K`$, then some $`0\le k\le K`$ and $`w`$-cube $`P`$ containing $`y`$ satisfy
```math
 a_P\gt \gamma_{K-k}\left(t_K/2+c|y-z|^2/h^2\right),
 \qquad |y-z|\gt C_0 w,
```
where $`\gamma_s\asymp 2^{-\theta s}`$ has sum one and $`0\lt \theta\lt 1`$. This follows by summing the displayed inequalities with the reverse signs if each fails for the given $`y`$. The possible $`z`$ lie within distance $`R=C h(a_P/\gamma_{K-k})^{1/2}`$ of $`P`$, and any nonempty contribution requires $`R\ge C_0 w`$. Since $`p=4`$, the measure of those $`z`$ is at most
```math
 C R^4
 \le C w^4 b_{l,P}^2\,2^{2K-(2-2\theta)(K-k)} .
```
As above each $`P`$ only occurs for at most $`C`$ choices of $`Q`$ at fixed $`j`$. Sum over $`Q,P`$, then $`j\ge J`$ and $`0\le k\le K`$, using the density bound and the geometric factor. Writing $`\mathcal E_J=\sum_{l\ge J}E_l`$, the expected total regular occupation above $`t_K`$ at scales $`j\ge J`$ is at most $`CM2^{2K}\mathcal E_J`$. Restricting to the first $`n`$ steps also bounds the count by $`Cn`$ by overlap. For each assigned step let $`Q_i`$ be its cube and $`j_i=-\log_2\ell(Q_i)`$.
For either endpoint $`b=0,1`$, layer cake on these dyadic thresholds yields

**(4.5)**

```math
 \mathbb E\sum_{\substack{i\lt n,\ j=j_i\ge J\\Q=Q_i\\ \text{regular}}}
 \eta^{\rm far}_{j,Q}(X_{i+b})
 \le C\sum_{K\ge0}2^{-K}\min(n,M2^{2K}\mathcal E_J)
 \le C\sqrt{n M \mathcal E_J}.
```
For fixed $`M`$, the normalized tail can therefore be made arbitrarily small in probability by increasing $`J`$. Finite $`j\lt J`$ give almost surely finitely many visits, and irregular visits are eventually absent on $`\{\xi\in E_M\}`$. Taking $`M`$ large gives unconditional convergence of the normalized sum to zero in probability because $`\mathbb P(\xi\notin E_M)\to0`$. The near and coarse terms are negligible pathwise. Applying this argument to each endpoint with the common regularity event proves

**(4.6)**

```math
\sum_{i\lt n}|e_i|=o_{\mathbb P}(\sqrt n).
```

### 4.5 Mean and variance when $`p\le3`$

For these dimensions, a one-step angular estimate and the reverse Hölder conclusion of Dahlberg's theorem give $`\mathbb E\sum_i e_i^2\lt \infty`$. This integrable bound allows the errors to be controlled at $`N_\varepsilon`$ in mean square.

For a scale $`h=2^{-j}`$ cell $`Q`$, fix the plane $`A_Q`$ from §4. On the enlarged cell, the $`k`$-th envelope in §4.3 is bounded by the maximum of $`a_P=C2^{-k}b_{j+k,P}`$ over the $`w=2^{-k}h`$ cubes $`P`$ that meet $`CQ`$ and whose distance from $`z_Q(x)`$ is at most $`Ch\sqrt{a_P/\lambda_k}`$. Use this expression as an upper bound on the cell and extend the expression to every $`x`$. The horizontal affine foot $`z_Q(x)`$ is the orthogonal projection onto a fixed plane followed by a uniformly bounded change of coordinates. Hence if $`x`$ is uniform on any sphere of radius comparable to $`h`$, the probability that this projected point belongs to a ball of radius $`R`$ is at most $`C\min(1,(R/h)^{p-1/2})`$. At unit radius the projected density is proportional to $`(1-|z|^2)^{-1/2}`$. For $`0\lt r\le1/2`$, a ball of radius $`r`$ in the part of depth at least $`r`$ in the projected unit ball has mass $`O(r^p r^{-1/2})`$. In the boundary part, the intersection has shell area $`O(r^{p-1})`$ at each depth $`t\lt r`$. Integrating $`t^{-1/2}`$ gives the same bound.

Choose $`\lambda_k\asymp2^{-k/20}`$ with sum one, and apply weighted Cauchy–Schwarz across the $`k`$ envelopes. Squaring their maxima and summing over the possible $`P`$ bounds the expected square of the extended $`B_{j,Q}+\eta_{j,Q}`$ majorant by $`C A_Q^{\mathrm{sq}}`$, where, for some $`c\gt 0`$,

```math
A_Q^{\mathrm{sq}}
=B_{j,Q}^2+h^{-p}\sum_{k\ge0}2^{-ck}
\sum_{\substack{P:\,\ell(P)=2^{-k}h\\ P\cap CQ\ne\varnothing}}
   |P|\,b_{j+k,P}^2.
```

To see the decay, write $`a=p-1/2`$. After multiplying by $`h^p/(|P|b_{j+k,P}^2)`$, the two parts of the ball bound for radius $`C(w+h\sqrt{a_P/\lambda_k})`$ give factors bounded respectively by

```math
C\lambda_k^{-1}(w/h)^{3/2},\qquad
C\lambda_k^{-1-a/2}(w/h)^{7/4-p/2}.
```

Here $`a_P\le Cw/h`$. Both factors decay geometrically for $`p\le3`$.

These coefficients satisfy the Carleson bound $`\sum_{Q\subset Q_0}|Q|A_Q^{\mathrm{sq}}\le C|Q_0|`$ for every dyadic $`Q_0`$. For this local claim, first apply the energy proof (4.3) after multiplying $`f-f(c_{Q_0})`$ by a cutoff equal to one on a sufficiently large fixed dilate of $`Q_0`$. The localized gradient has squared $`L^2`$ norm at most $`C|Q_0|`$, by the Lipschitz bound and a cutoff with derivative $`O(\ell(Q_0)^{-1})`$. Compact support of the mollifier leaves all coarse and detail coefficients for the displayed sum unchanged. For each fixed $`k`$, a fine cube $`P`$ contributes to only a bounded number of $`Q`$ at its corresponding scale. Summing the geometric factor proves the Carleson bound.

Let $`\Delta_Q`$ be a boundary cap of radius $`Ch`$ about $`(c_Q,f(c_Q))`$, with $`C`$ large enough for the following argument. The assigned states in $`Q`$, and their possible predecessors, lie within $`O(h)`$ of that center and have depth comparable to $`h`$ by the step-size and distance-ratio bounds. For either region, (2.3) gives conditional probability at least $`1/2`$ of exit in $`\Delta_Q`$ at the first visit, for sufficiently large $`C`$. The band visit estimate from §3, now used for unrestricted visits, bounds the expected subsequent number of visits by a constant. The total expected occupation of either region is therefore at most $`C\omega(\Delta_Q)`$.

We have $`\sum_Q A_Q^{\mathrm{sq}}\omega(\Delta_Q)\lt \infty`$ in every chart. To verify this, enlarge each $`Q`$ to a bounded union of neighboring grid cubes at its own scale so that it contains the horizontal projection of $`\Delta_Q`$. Transfer $`A_Q^{\mathrm{sq}}`$ to those cubes. The resulting coefficients satisfy the same Carleson bound up to a constant. Cubes that contribute to a fixed testing cube arise from only a fixed dilate of it and have bounded multiplicity. On each root cube, the nonnegative sum $`B=\sum_R A_R^{\mathrm{enl}}1_R`$ belongs to all finite $`L^q`$ spaces. For integer $`q`$, expand $`B^q`$, first over finitely many cubes, order the contributing intersecting cubes by inclusion, and successively apply the Carleson bound to the innermost sums. This gives $`\int B^q\le q!C^q|\mathrm{root}|`$. Finitely many roots cover the charts at the scales in use. The graph area element is bounded and Dahlberg's theorem places the fixed-pole Poisson kernel in $`L^r(\partial D,d\sigma)`$ for some $`r\gt 1`$. Hölder's inequality gives the asserted finite sum. [Dahlberg, *Estimates of harmonic measure*](https://doi.org/10.1007/BF00280445)

For the $`X_{i+1}`$ term in (4.2), condition on $`X_i`$ assigned to $`Q`$ and use the projected-sphere bound. For the $`X_i`$ term when $`i\ge1`$, fix $`Q`$ first and condition on $`\mathcal F_{i-1}`$. If $`X_i`$ is assigned to $`Q`$, its predecessor is in the region just estimated. Drop the assignment indicator after using the extended majorant and apply the same spherical bound. Summing in $`i,Q`$ gives a bound by $`C\sum_Q A_Q^{\mathrm{sq}}\omega(\Delta_Q)`$. The initial step is bounded, as are the individual errors outside the charts. Expected visits outside the charts are finite by (2.2). We have proved $`\mathbb E\sum_i e_i^2\lt \infty`$.

For a deterministic $`n`$ and any fixed $`J`$, bounded errors and Cauchy–Schwarz give

```math
\left\|\sum_{i\lt n}|e_i|\right\|_2
\le C J+\sqrt n\left(\mathbb E\sum_{i\ge J}e_i^2\right)^{1/2}.
```

Let $`n\to\infty`$ and then $`J\to\infty`$ to obtain $`o(\sqrt n)`$ in $`L^2`$. Take $`n=\lceil A L\rceil`$ with sufficiently large fixed $`A`$. The tail bound in §2 gives $`\mathbb E[N_\varepsilon^2 1_{\{N_\varepsilon\gt n\}}]=o(L)`$. On this event use $`|\sum_{i\lt N_\varepsilon}e_i|\le C N_\varepsilon`$, and on its complement use the deterministic error sum through $`n`$. Thus the stopped error is $`o_{L^2}(\sqrt L)`$. The overshoot identity and stopped martingale calculation in §2 now give $`\mathbb E N_\varepsilon=L/m+o(\sqrt L)`$ and $`\mathrm{Var}N_\varepsilon=(s^2/m^3)L+o(L)`$.

## 5. First passage and independence at the critical dimension

Use the adapted normals constructed in §4 for $`2\le d\le5`$, or the nearest-point normals from §2 under (1.1). Define $`S_0=0`$, $`S_n=\sum_{i=1}^nY_i`$, and $`D_n=\log(\delta_0/\delta_n)`$. In all these cases

**(5.1)**

```math
\left|\max_{0\le j\le n}D_j-\max_{0\le j\le n}S_j\right|
\le\max_{j\le n}|D_j-S_j|
\le\sum_{i\lt n}|e_i|=o_{\mathbb P}(\sqrt n).
```

The absolute error sum through deterministic $`n`$ in §4 is what permits (5.1) in dimension five. The maximum of the i.i.d. sum can itself be replaced by its last value on this scale. By reversing the first $`n`$ increments,

**(5.2)**

```math
\max_{0\le j\le n}S_j-S_n\ \stackrel{\rm law}{=}\ \max_{0\le j\le n}(-S_j)
\le \sup_{j\ge0}(-S_j)\lt \infty\quad\text{almost surely on the right}.
```

The last inequality follows from positive drift and the strong law. Thus the difference on the left is tight uniformly in $`n`$.

Fix $`t\in\mathbb R`$ and put $`n_L=\lfloor L/m+t\sqrt L\rfloor`$. For large $`L`$, $`\{T_\varepsilon\le t\}=\{\max_{j\le n_L}D_j\ge L\}`$. By (5.1) and (5.2), the maximum minus $`S_{n_L}`$ is $`o_{\mathbb P}(\sqrt L)`$. Moreover

```math
\frac{L-mn_L}{s\sqrt{n_L}}\ \longrightarrow\ -\frac{m^{3/2}}s\,t.
```

The central limit theorem for the i.i.d. sum and continuity of the normal distribution give $`\mathbb P(T_\varepsilon\le t)\to\Phi(m^{3/2}t/s)`$. This argument accommodates backwards steps in $`D_j`$ and uses deterministic comparison times throughout.

For the mixing assertion, let $`W`$ be bounded and $`\mathcal F_\infty`$-measurable. First replace it by $`W_b=\mathbb E[W\mid\mathcal F_b]`$. For fixed $`b`$, the sum from $`b+1`$ through $`n_L`$ is independent of $`\mathcal F_b`$ by conditional rotation invariance. Dropping the first $`b`$ terms costs $`o(1)`$ after normalization. For each fixed $`t`$ this gives $`\mathbb E[W_b\,1_{\{T_\varepsilon\le t\}}]\to\mathbb E W_b\,\Phi(m^{3/2}t/s)`$, since the error in (5.1) vanishes in probability after normalization and the Gaussian gives arbitrarily little mass to arbitrarily short intervals. Now $`W_b\to W`$ in $`L^1`$. Weighted distribution-function convergence for nonnegative $`W`$ extends to bounded continuous tests by weak convergence of finite measures, and decomposition into positive and negative parts covers all bounded $`W`$. Taking $`W`$ to be a bounded function of $`\xi`$ and using $`X_{N_\varepsilon}\to\xi`$ proves the two product limits.

### 5.1 A terminal-time criterion

For $`u\gt 0`$, $`D_j-D_n=\log(\delta_n/\delta_j)`$. Conditional Markov inequality and (2.2) bound the probability of $`D_j-D_n\gt u`$ given $`\mathcal F_j`$ by $`C e^{-au}q_0^{n-j}`$. Summing over $`j\lt n`$ gives
```math
\sup_n\mathbb P\{\max_{j\le n}D_j-D_n\gt u\}\le C' e^{-au}.
```
Consequently, for each fixed $`t`$, the single signed estimate $`D_{n_L}-S_{n_L}=o_{\mathbb P}(\sqrt L)`$ suffices in the preceding crossing and mixing proof.

## 6. Why dimension six is different

Here is the construction behind part 4, with its complete proof in the linked manuscript. In horizontal dimension $`p=d-1\gt 4`$ choose $`2/p\lt \beta\lt 1/2`$. At dyadic height $`r_k=2^{-k}`$ put upward bumps of height $`a_k r_k`$, $`a_k=k^{-\beta}`$, at grid spacing $`c\sqrt{a_k}\,r_k`$, with widths $`a_k r_k k^\gamma`$. Choose $`\gamma\gt 0`$ with $`p(\beta/2-\gamma)\gt 1`$. The volume fractions of the footprints have a summable bound proportional to $`k^{-p(\beta/2-\gamma)}`$. Combining the graphs with an $`\ell^v`$ norm for $`v\gamma\gt 1`$, $`v\gt 1`$, preserves $`C^1`$ regularity and retains every crest. Insert the graph into the flat lower face of a smooth bounded domain in the upper half-space. Half-space Poisson estimates on the small balls covering the bumps leave positive harmonic measure on the zero set.

If the height $`H`$ lies between $`r_k`$ and $`2r_k`$ in the inner patch, a nearby bump forces $`\delta/H\le1-ca_k`$ throughout the patch. Globally $`\delta/H\le1`$. The exact mean log-height decrement is $`m(\delta/H)`$, where $`m(u)=-\tfrac12\mathbb E\log(1-u^2 U_d^2/4)`$ and $`m(1)-m(u)\ge(1-u^2)/(8d)`$. On paths exiting at the zero set, the total drift deficit by time $`n`$ grows at least as $`c n^{1-\beta}`$ because $`H_n\ge2^{-n}H_0`$. Bounded martingale fluctuations are $`o(n^{1-\beta})`$ almost surely. An exterior-ball estimate on the conditional exit probability into the zero set bounds $`\delta/H`$ away from zero eventually on these paths. Evaluating the height deficit at $`N_\varepsilon`$ gives $`N_\varepsilon-L/m\ge c L^{1-\beta}`$ eventually. [Detailed construction and proof](wos-c1-counterexample.md)

**Scope of the estimates.** The dimension classification concerns weak convergence with flat-model centering and its joint limit with the exit point. Under (1.1), and for every $`C^1`$ domain when $`2\le d\le4`$, the actual variance divided by $`L`$ also converges to $`s^2/m^3`$. For a general $`C^1`$ domain in dimension five, (4.6) controls the accumulated error in probability. The moment supplement gives the leading mean and actual variance for each fixed interior start. [Five-dimensional moment proof](wos-d5-moments.md)

The high-dimensional construction is an existence statement within the $`C^1`$ class.
