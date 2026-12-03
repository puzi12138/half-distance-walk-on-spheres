# $`C^1`$ 区域中球面游走的平面中心化极限可以失效

[English](wos-c1-counterexample.md) · **简体中文** · [总览](../README.zh-CN.md)

对每个 $`d\ge6`$，存在一个有界 $`C^1`$ 区域，使步长取边界距离一半的球面游走在正概率事件上产生超过高斯波动尺度的延迟。构造在每个二进制高度尺度上放置一组细小的向上凸起。凸起底部的水平占地总体积可求和，它们影响步长的水平范围则更大。

Binder 和 Braverman 研究了按边界距离的固定比例取半径的球面游走的步数阶。本文取精确的半距离步长，研究步数绕平面模型中心的波动。 [Binder 和 Braverman，*The rate of convergence of the walk on spheres algorithm*](https://www.cs.toronto.edu/~mbraverm/Papers/BBlocaldim.pdf)

## 1. 定理

设 $`\delta(x)=\mathrm{dist}(x,\partial\Omega)`$。固定起点 $`X_0\in\Omega`$，令 $`U_j`$ 独立且均匀分布于 $`S^{d-1}`$，并定义

```math
X_{j+1}=X_j+\tfrac12\delta(X_j)U_{j+1},
\qquad N_\varepsilon=\inf\{j\ge0:\delta(X_j)\le\varepsilon\}.
```

记 $`m=\mathbb E[-\log(1+U_{1,d}/2)]\gt 0`$，其中 $`U_{1,d}`$ 是 $`U_1`$ 的最后一个坐标，再记 $`L_\varepsilon=\log(\delta(X_0)/\varepsilon)`$。

**定理。** 固定 $`d\ge6`$ 和 $`2/(d-1)\lt p\lt 1/2`$。存在有界 $`C^1`$ 区域 $`\Omega\subset\mathbb R^d`$，使得对每个 $`X_0\in\Omega`$，以正概率对所有充分小的 $`\varepsilon`$ 同时成立

```math
N_\varepsilon-\frac{L_\varepsilon}{m}\ \ge\ c L_\varepsilon^{1-p},
```

其中 $`c=c(d,p)\gt 0`$ 为确定常数。特别地，当 $`\varepsilon\downarrow0`$ 时，$`(N_\varepsilon-L_\varepsilon/m)/\sqrt{L_\varepsilon}`$ 的分布族不紧。证明中使用的正概率事件上，最终靠岸点落在高度为零的图形部分。

## 2. 边界图形

设 $`k=d-1`$。选取 $`\gamma\gt 0`$ 与 $`q\gt 1`$，使

```math
k(p/2-\gamma)\gt 1,\qquad q\gamma\gt 1.
```

对整数 $`n\ge n_0`$ 定义

```math
r_n=2^{-n},\quad a_n=n^{-p},\quad h_n=a_nr_n,\quad
\ell_n=n^{-\gamma},\quad w_n=h_n/\ell_n,\quad R_n=\tfrac12\sqrt{h_nr_n}.
```

取间距为 $`R_n/\sqrt{k}`$ 的格点中落在 $`[-3/2,3/2]^k`$ 内的点，记为 $`c_{n,l}`$。当 $`n_0`$ 充分大时，$`[-1,1]^k`$ 中每一点与尺度 $`n`$ 的某个格点相距至多 $`R_n`$。格点数至多为 $`C_kR_n^{-k}`$。取支撑在开单位球内的光滑函数 $`\phi`$，使 $`0\le\phi\le1`$ 且 $`\phi(0)=1`$，并设

```math
g_n(x')=h_n\sum_l\phi\!\left(\frac{x'-c_{n,l}}{w_n}\right),
\qquad f(x')=\left(\sum_{n\ge n_0}g_n(x')^q\right)^{1/q}.
```

因为 $`w_n/R_n=2n^{-(p/2-\gamma)}\to0`$，增大 $`n_0`$ 后，同一尺度的凸起支撑互不相交，所有凸起的支撑都在 $`(-2,2)^k`$ 内。因此 $`0\le g_n\le h_n`$，且 $`\|\nabla g_n\|_\infty\le C\ell_n`$。此外，

**(1)**

```math
\sum_{n,l} w_n^k\le C\sum_{n\ge n_0}(w_n/R_n)^k\lt \infty.
```

右侧的级数尾部随 $`n_0`$ 增大趋于零。

映射 $`G\colon x'\mapsto(g_n(x'))_{n\ge n_0}`$ 取值于 $`\ell^q`$，且为 $`C^1`$。这是因为 $`\sum h_n^q\lt \infty`$ 与 $`\sum\ell_n^q\lt \infty`$ 保证有限坐标截断及其导数在相应范数下一致收敛。 $`\ell^q`$ 范数在非零点连续 Fréchet 可微，且导数的算子范数为一。如果 $`G(x')=0`$，则每个非负的 $`g_n`$ 都在 $`x'`$ 取到最小值，故 $`DG(x')=0`$。不等式

```math
\big|\|G(x'+v)\|_q-\|G(x')\|_q\big|\le\|G(x'+v)-G(x')\|_q
```

给出这些点处 $`Df(x')=0`$。再由 $`\|Df\|\le\|DG\|`$ 和 $`DG`$ 的连续性，得到 $`Df`$ 在零点也连续。因此 $`f\in C^1`$。增大 $`n_0`$ 可使 $`\|\nabla f\|_\infty\le1`$、$`\|f\|_\infty\lt 1/2`$，并使每个 $`n\ge n_0`$ 都满足 $`\ell_n\le1/2`$。

记最后一个坐标为 $`H`$。取一个位于 $`\{H\gt 0\}`$ 内的有界光滑区域 $`\Omega_0`$，其平底部分 $`\{H=0\}`$ 的内部包含 $`[-2,2]^k`$。可具体取 $`R\gt 2\sqrt{k}+2`$ 和

```math
\Omega_0=\{(x',H):(H-R)^2+R^2\chi((|x'|^2-R^2)/R^2)\lt R^2\},
```

其中 $`\chi(s)=0`$ 对 $`s\le0`$ 成立，$`\chi(s)=\int_0^s e^{-1/u}\,du`$ 对 $`s\gt 0`$ 成立。定义函数的梯度在边界上处处非零。若 $`H\ne R`$，则竖直分量非零。若 $`H=R`$，则 $`\chi=1`$、$`\chi'\gt 0`$ 且 $`|x'|\gt R`$，故径向分量非零。因此 $`\partial\Omega_0`$ 光滑，且 $`\Omega_0`$ 包含圆柱 $`\{|x'|\lt R,\ 0\lt H\lt 2R\}`$。第 4 节会取充分大的 $`R`$。定义

```math
\Omega=\Omega_0\cap\{(x',H):H\gt f(x')\}.
```

边界只在平底片内被修改为 $`C^1`$ 图形。每条非空竖直截面都与高度 $`R`$ 处的水平圆盘相交，且该圆盘连通，故 $`\Omega`$ 连通。令

```math
E=\big\{(x',0):x'\in[-1/2,1/2]^k,\ f(x')=0\big\}\subset\partial\Omega.
```

## 3. 各高度尺度上的一致距离亏损

对每个 $`x=(x',H)\in\Omega`$，从 $`x`$ 竖直走到平面 $`H=0`$ 的线段与边界相交，故 $`\delta(x)\le H`$。如果 $`x'\in[-1,1]^k`$ 且 $`r_n\le H\lt 2r_n`$，则

**(2)**

```math
\frac{\delta(x)}H\le1-\frac{h_n}{2H}\le1-\frac{a_n}{4}.
```

若 $`f(x')\ge h_n`$，竖直走到图形即得 $`\delta(x)\le H-h_n`$。若 $`f(x')\lt h_n`$，则距离 $`R_n`$ 内的一个格点满足 $`f(c_{n,l})\ge g_n(c_{n,l})=h_n`$。连续性给出连接 $`x'`$ 与该格点的线段上一点 $`b'`$，使 $`f(b')=h_n`$。所以

```math
\delta(x)^2\le(H-h_n)^2+R_n^2\le(H-h_n/2)^2,
```

末项使用了 $`R_n^2=h_nr_n/4\le h_nH/4`$ 和 $`h_n\le H`$。两种情形都得到 (2)。

## 4. 在平坦部分靠岸的概率为正

考虑路径连续的布朗运动。对半空间 $`H\gt 0`$ 内的起点 $`x=(x',H)`$，记 $`\tau_0`$ 为第一次命中平面 $`H=0`$ 的时刻。靠岸点的水平坐标具有半空间 Poisson 密度

```math
y'\longmapsto C_d\,\frac{H}{(|y'-x'|^2+H^2)^{d/2}}.
```

将水平布朗运动在时刻 $`t`$ 的高斯密度，与独立的竖直坐标的首次命中零点的时间密度 $`H e^{-H^2/(2t)}/(\sqrt{2\pi}t^{3/2})`$ 混合即可得到此式。

取参考起点 $`x_*=(0,1)`$，其中水平坐标 $`0\in\mathbb R^k`$。由密度公式，半空间布朗运动在 $`[-1/2,1/2]^k`$ 内命中平面的概率为正。几乎处处 $`\tau_0`$ 有限，路径在 $`[0,\tau_0]`$ 上有界。因此可选充分大的 $`R`$，使布朗运动以某个概率 $`b\gt 0`$ 命中上述内盒，并在 $`[0,\tau_0)`$ 内始终留在 $`\Omega_0`$。固定该 $`R`$。

图形从 $`\Omega_0`$ 中移除的所有点包含在上半球体 $`B((c_{n,l},0),2w_n)\cap\{H\gt 0\}`$ 的并集内。事实上，若 $`f(x')\gt 0`$，取使 $`g_n(x')\gt 0`$ 的首个 $`n`$。由于 $`h_{j+1}\le h_j/2`$，

```math
f(x')\le\left(\sum_{j\ge n}h_j^q\right)^{1/q}\le2h_n.
```

此时 $`x'`$ 与某个 $`c_{n,l}`$ 相距至多 $`w_n`$。若 $`0\lt H\le f(x')\le2h_n\le w_n`$，则 $`(x',H)`$ 在上述上半球体内。

从 $`x_*`$ 开始的半空间布朗运动在 $`\tau_0`$ 之前命中任一指定上半球体闭包的概率至多为 $`C_d' w_n^k`$。为证明此式，在首次命中该闭包时停下。此时高度至多为 $`2w_n`$，水平坐标离 $`c_{n,l}`$ 至多 $`2w_n`$。由 Poisson 密度和尺度变换，随后在以 $`c_{n,l}`$ 为中心、半径为 $`4w_n`$ 的圆盘内命中平面的条件概率至少为一个只依赖于维数的正数。强马尔可夫性于是把命中上半球体的概率控制在从原起点靠岸于该圆盘的概率的常数倍内。起点 $`x_*`$ 的 Poisson 密度有界，因此得到 $`C_d' w_n^k`$ 的上界。

由 (1) 和并集界可取 $`n_0`$ 充分大，使布朗运动在 $`\tau_0`$ 之前命中任一上半球体的概率低于 $`b/2`$。于是，以至少 $`b/2`$ 的概率，布朗路径在内盒中命中平面，在此之前始终留在 $`\Omega_0`$ 且避开所有移除点。由连续性，靠岸处 $`f(x')=0`$，所以靠岸点属于 $`E`$。记 $`\omega_\Omega^x`$ 为从 $`x`$ 出发的布朗运动在 $`\Omega`$ 上的调和测度，上述结论即 $`\omega_\Omega^{x_*}(E)\gt 0`$。由区域内部球上的强马尔可夫性质，$`x\mapsto\omega_\Omega^x(E)`$ 是非负调和函数。强最大值原理与连通性给出每个 $`x\in\Omega`$ 都有 $`\omega_\Omega^x(E)\gt 0`$。

## 5. 在平坦部分靠岸的路径上，高度与边界距离可比

设 $`x=(x',H)\in\Omega`$ 充分接近 $`E`$，记 $`\delta=\delta(x)`$，并任取一个最近边界点 $`b_x`$。紧致性保证最近点存在。由于 $`\delta\le H`$，且图形部分在边界上包含 $`E`$ 的一个开邻域，$`b_x`$ 属于该图形。存在常数 $`C,\alpha\gt 0`$，使

**(3)**

```math
\omega_\Omega^x(E)\le C\,(\delta/H)^\alpha.
```

当 $`\delta/H\ge1/4`$ 时，增大 $`C`$ 即可。其余情形下，$`b_x`$ 的高度大于 $`3H/4`$，故布朗运动要在 $`E`$ 靠岸，就须在碰到 $`\partial\Omega`$ 之前离开 $`B(b_x,H/2)`$。对 $`r\gt 0`$，由 $`f`$ 的 Lipschitz 常数至多为一，得到区域外的球 $`B(b_x-r e_d,r/4)`$，其中 $`e_d`$ 为竖直单位向量。若布朗运动从 $`B(b_x,r)`$ 内或其球面开始，则起点与外部球球心相距至多 $`2r`$。同心环域的命中概率公式给出在离开同心的半径 $`3r`$ 球之前命中半径 $`r/4`$ 闭球的概率至少为

```math
p_d=\frac{2^{2-d}-3^{2-d}}{(1/4)^{2-d}-3^{2-d}}\gt 0.
```

半径 $`3r`$ 的球包含在 $`B(b_x,4r)`$ 内。因此对每一级满足 $`4r\le H/2`$ 的 $`r=\delta,4\delta,4^2\delta,\ldots`$，到达半径 $`r`$ 且尚未靠岸的路径继续到达半径 $`4r`$ 而仍未靠岸的条件概率至多为 $`1-p_d`$。利用强马尔可夫性相乘，得到 (3)，其中 $`\alpha=-\log(1-p_d)/\log4`$。

为沿球面游走使用 (3)，将步进嵌入布朗运动 $`B`$。取 $`T_0=0`$、$`X_j=B_{T_j}`$，令 $`T_{j+1}`$ 为 $`T_j`$ 后首次离开 $`B(X_j,\delta(X_j)/2)`$ 的时刻。由强马尔可夫性与旋转不变性，每步方向均匀分布，且独立于此前的方向。递增的 $`T_j`$ 收敛到区域的退出时刻 $`\tau_\Omega`$。确实，这些时刻都不超过几乎处处有限的 $`\tau_\Omega`$。若极限严格小于 $`\tau_\Omega`$，连续性就保证 $`\delta(X_j)`$ 有正下界。这与布朗路径在极限时刻连续所给出的 $`|X_{j+1}-X_j|=\delta(X_j)/2\to0`$ 矛盾。所以 $`X_j\to X_\infty=B_{\tau_\Omega}`$。对游走的滤过 $`\mathcal F_j=\sigma(X_0,\ldots,X_j)`$，有

```math
\mathbb P(X_\infty\in E\mid\mathcal F_j)=\omega_\Omega^{X_j}(E)\longrightarrow\mathbf1_{\{X_\infty\in E\}}\quad\text{a.s.}
```

等式来自马尔可夫性。极限来自向上鞅收敛定理，因为 $`X_\infty`$ 对 $`\sigma(\bigcup_j\mathcal F_j)`$ 可测。由 (3)，存在确定的 $`\lambda_*\gt 0`$，使得在 $`\{X_\infty\in E\}`$ 上，几乎处处对所有充分大的 $`j`$ 都有 $`\delta(X_j)/H_j\ge\lambda_*`$，其中 $`H_j`$ 为 $`X_j`$ 的高度。

## 6. 首次越过边界距离阈值的延迟

记 $`\lambda_j=\delta(X_j)/H_j\in(0,1]`$ 与 $`A_j=\log(H_0/H_j)`$。游走的竖直坐标精确满足

```math
H_{j+1}=H_j(1+\lambda_j U_{j+1,d}/2).
```

由方向分布的对称性，$`A_j`$ 的条件期望增量为

```math
m(\lambda_j),\qquad m(\lambda)=-\tfrac12\,\mathbb E\log(1-\lambda^2U_{1,d}^2/4),\qquad m=m(1).
```

对 $`-\log(1-t U_{1,d}^2/4)`$ 的导数在 $`t\in[\lambda^2,1]`$ 上积分，再使用 $`\mathbb E U_{1,d}^2=1/d`$，得到

**(4)**

```math
m-m(\lambda)\ge\frac{1-\lambda^2}{8d}.
```

鞅 $`M_j=A_j-\sum_{i\lt j}m(\lambda_i)`$ 的增量有界。对任意 $`\eta\gt 0`$，Azuma–Hoeffding 不等式给出 $`\mathbb P(|M_j|\gt \eta j^{1-p})\le2\exp(-c_\eta j^{1-2p})`$。右侧可求和，因此几乎处处 $`M_j=o(j^{1-p})`$。

在 $`\{X_\infty\in E\}`$ 上，$`H_j\to0`$，且当 $`j`$ 充分大时 $`X_j'\in[-1,1]^k`$。取 $`n(j)`$ 使 $`H_j\in[r_{n(j)},2r_{n(j)})`$。由 $`H_j\ge2^{-j}H_0`$ 得 $`n(j)\le j+O(1)`$。根据 (2) 与 (4)，在该事件上，当 $`j`$ 充分大时，漂移亏损至少为 $`c_1(j+1)^{-p}`$，其中 $`c_1\gt 0`$ 为确定常数。求和并应用鞅估计，得到某个 $`c_2\gt 0`$，使得在该事件上几乎处处最终有

**(5)**

```math
A_j\le mj-c_2j^{1-p}.
```

因为 $`X_j\to\partial\Omega`$，步数停止时刻 $`N_\varepsilon`$ 几乎处处有限。由 $`\delta`$ 的 Lipschitz 常数为一可得 $`\delta(X_{j+1})\ge\delta(X_j)/2`$，从而 $`N_\varepsilon\ge L_\varepsilon/\log 2`$。特别地，$`\varepsilon\downarrow0`$ 时 $`N_\varepsilon\to\infty`$。在 $`\{X_\infty\in E\}`$ 上，对所有充分小的 $`\varepsilon`$ 有 $`\lambda_{N_\varepsilon}\ge\lambda_*`$，于是 $`H_{N_\varepsilon}\le\varepsilon/\lambda_*`$。所以

```math
A_{N_\varepsilon}\ge\log(H_0/\varepsilon)+\log\lambda_*=L_\varepsilon+O(1).
```

在首次过线时刻应用 (5)，再由 $`N_\varepsilon\ge L_\varepsilon/\log 2`$，得到最终 $`N_\varepsilon-L_\varepsilon/m\ge cL_\varepsilon^{1-p}`$。由于 $`1-p\gt 1/2`$，中心化和缩放后的步数在正概率事件上趋向 $`+\infty`$。具体地，对每个 $`K\gt 0`$，

```math
\liminf_{\varepsilon\downarrow0}\mathbb P\!\left(\frac{N_\varepsilon-L_\varepsilon/m}{\sqrt{L_\varepsilon}}\gt K\right)\ge\omega_\Omega^{X_0}(E)\gt 0.
```

这给出所称的非紧性。构造利用 $`k\gt 4`$ 使 (1) 中的总占地体积可求和，同时使 (5) 中的漂移亏损超过高斯尺度，因而适用于 $`d\ge6`$。
