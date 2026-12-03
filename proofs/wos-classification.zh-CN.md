# 边界半距离球面游走的步数波动

[English](wos-classification.md) · **简体中文** · [总览](../README.zh-CN.md)

在空间维数二至五，所有有界 $`C^1`$ 区域都服从平面模型的步数高斯极限。从六维起，每一维都存在有界 $`C^1`$ 区域，使步数以正概率比平面中心多出超过高斯尺度的量。如果对边界法向的连续模稍加定量控制，平面结论在所有维数成立，特别适用于 $`C^{1,\alpha}`$ 区域。

## 1. 分类定理

固定整数 $`d\ge2`$、边界为 $`C^1`$ 的有界连通开集 $`D\subset\mathbb R^d`$ 以及内部起点 $`X_0=x_0`$。令 $`\delta(x)=\mathrm{dist}(x,\partial D)`$，$`U_i`$ 为 $`S^{d-1}`$ 上独立均匀方向，定义

```math
X_{i+1}=X_i+\tfrac12\delta_i U_{i+1},\qquad
\delta_i=\delta(X_i),\quad
N_\varepsilon=\inf\{i\ge0:\delta_i\le\varepsilon\},\quad
L=\log(\delta_0/\varepsilon).
```

对均匀球面方向 $`U`$，设 $`Y=-\log(1+U_d/2)`$、$`m=\mathbb E Y`$、$`s^2=\mathrm{Var}Y`$。严格 Jensen 不等式给出 $`m\gt 0`$，$`U_d`$ 不是常数，故 $`s^2\gt 0`$。记 $`\mathcal F_n=\sigma(U_1,\dots,U_n)`$、$`\mathcal F_\infty=\sigma(\bigcup_n\mathcal F_n)`$，并令 $`Z\sim\mathcal N(0,s^2/m^3)`$。

**定理。** 当 $`\varepsilon\downarrow0`$ 时有以下结论。

**1.** 在所有维数，游走几乎必然收敛到边界点 $`\xi`$，其分布是从 $`x_0`$ 出发的调和测度，且 $`N_\varepsilon/L\to1/m`$ 几乎必然成立。

**2.** 若 $`2\le d\le5`$，每个这样的区域均满足

```math
T_\varepsilon=(N_\varepsilon-L/m)/\sqrt L\ \Longrightarrow\ Z.
```

收敛相对于 $`\mathcal F_\infty`$ 具有混合性。具体地，对每个有界 $`\mathcal F_\infty`$-可测随机变量 $`W`$ 及有界连续函数 $`\psi`$，均有 $`\mathbb E[W\psi(T_\varepsilon)]\to\mathbb EW\,\mathbb E\psi(Z)`$。因此，$`(T_\varepsilon,\xi)`$ 和 $`(T_\varepsilon,X_{N_\varepsilon})`$ 的极限都是高斯分布与调和测度的乘积。在 $`2\le d\le4`$ 时还有 $`\mathbb E N_\varepsilon=L/m+o(\sqrt L)`$、$`\mathrm{Var}N_\varepsilon=(s^2/m^3)L+o(L)`$。

在任意五维有界 $`C^1`$ 区域中，对每个固定内部起点，$`\mathbb E N_\varepsilon=L/m+o(\sqrt L)`$，$`\mathrm{Var}N_\varepsilon=(s^2/m^3)L+o(L)`$。[五维矩的证明](wos-d5-moments.zh-CN.md)

**3.** 在任意维数，如果内单位法向量有非减的一致连续模 $`\vartheta`$，满足

**(1.1)**

```math
\int_{e^{-t}}^1\vartheta(u)\,\frac{du}{u}=o(\sqrt t)\qquad(t\to\infty),
```

同样的高斯极限与渐近独立性成立。此处仅小距离的变化有影响，可将连续模有界地延拓至一。在 (1.1) 下，$`\mathbb E N_\varepsilon=L/m+o(\sqrt L)`$ 且 $`\mathrm{Var}N_\varepsilon=(s^2/m^3)L+o(L)`$。若满足 Dini 条件 $`\int_0^1\vartheta(u)\,du/u\lt \infty`$，则 $`\mathbb E N_\varepsilon=L/m+O(1)`$，方差余项为 $`O(\sqrt L)`$。所有 $`C^{1,\alpha}`$ 边界（$`0\lt \alpha\le1`$）均满足此条件。

**4.** 当 $`d\ge6`$ 时，对每个 $`2/(d-1)\lt \beta\lt 1/2`$，都存在一个有界 $`C^1`$ 区域，使任意内部起点都有一个正概率事件，在该事件上对所有充分小的 $`\varepsilon`$ 成立 $`N_\varepsilon-L/m\ge cL^{1-\beta}`$。中心化、缩放后的步数分布族不紧。[反例构造及证明](wos-c1-counterexample.zh-CN.md)

Binder 与 Braverman 研究了游走步数的阶如何依赖区域几何。本文固定步长为精确边界距离的一半，以半空间模型的 $`L/m`$ 为中心，考察二阶波动。[Binder 与 Braverman 原文](https://www.cs.toronto.edu/~mbraverm/Papers/BBlocaldim.pdf)

证明的共同比较对象是一串相互独立的平面增量。第 2 节用定量法向连续模控制沿游走路径累计的误差。对一般 $`C^1`$ 边界，第 3 节估计游走访问边界附近各小区域的次数，第 4 节结合寻找最近点时水平偏移的平方距离代价，对几何误差求和。边界维数为四时水平球体积的四次幂恰对应求和的临界情形。第 5 节由对数距离推出首次通过定律，第 6 节说明同一种几何现象如何在高维产生反例。

## 2. 切平面逼近、距离衰减与定量正则情形

距离函数是 1-Lipschitz 的，故 $`\delta_{i+1}/\delta_i\in[1/2,3/2]`$。对 $`x\in D`$，可测地选一个最近边界点 $`b=b(x)`$。例如，极小点组成非空紧集，其图在 $`D\times\partial D`$ 中闭。用紧集穷尽第二个变量中的开集，可知极小点集与任一开集相交的参数集合是 Borel 集，故可应用可测选择定理。在极小点处，$`b`$ 至 $`x`$ 的线段垂直于切平面。靠近边界时，其方向是内法向 $`\nu_b`$，因为开线段包含于 $`B(x,\delta(x))\subset D`$。

记 $`r=\delta(x)`$、$`y=x+ru/2`$。在 $`b`$ 取以 $`\nu_b`$ 为竖轴的切平面坐标。边界紧，故有限个图形邻域可给出统一的较小坐标半径。在距 $`b`$ 为 $`Cr`$ 的范围内，沿图形基面从 $`b`$ 积分梯度，得到边界偏离切平面的高度至多 $`Cr\vartheta(Cr)`$。$`y`$ 的任意最近边界点距 $`b`$ 至多 $`3r`$。取切平面投影正上方的图形点，可得距离上界，和任一最近点比较则得下界。$`y`$ 到切平面的带符号高度为 $`r(1+u\cdot\nu_b/2)\ge r/2`$。因此对充分小的 $`r`$ 及一切 $`u`$ 一致有

**(2.1)**

```math
\left|\delta(y)/r-(1+u\cdot\nu_b/2)\right|\le C\vartheta(Cr).
```

每个最近点都满足这一估计。更一般地，对任意 $`\mathcal F_i`$-可测的单位向量 $`\nu_i`$，$`Y_{i+1}=-\log(1+U_{i+1}\cdot\nu_i/2)`$ 相互独立且同分布于 $`Y`$。旋转不变性保证给定 $`\mathcal F_i`$ 的条件分布固定，迭代取条件期望还说明，从 $`j`$ 以后开始的任意有限段都独立于 $`\mathcal F_j`$。记 $`e_i=-\log(\delta_{i+1}/\delta_i)-Y_{i+1}`$。

固定 $`0\lt a\lt 1`$。由严格凹性，$`\mathbb E(1+U_d/2)^a\lt 1`$，故 (2.1) 给出 $`r_0\gt 0`$、$`\rho\lt 1`$，使得 $`r\le r_0`$ 时 $`\mathbb E_x\delta_1^a\le\rho r^a`$。实际上，存在 $`C\lt \infty`$、$`q_0\lt 1`$，对所有内部起点一致有

**(2.2)**

```math
\mathbb E_x\delta_n^a\le Cq_0^n\delta(x)^a.
```

为证此式，设 $`v(x)=\min(1,(\delta(x)/r_0)^a)`$，$`P`$ 为一步转移算子，则 $`Pv\le v`$。在首次进入 $`\{\delta\le r_0/2\}`$ 前，每步的条件均方位移至少为 $`r_0^2/16`$。将有界向量鞅的平方增量恒等式用于此进入时刻与 $`n`$ 的较小者，得到期望进入时间至多 $`16\mathrm{diam}(D)^2/r_0^2`$。因此存在固定的 $`T`$，使任一起点在 $`T`$ 步内进入的概率至少为 $`1/2`$。若起点在 $`\{\delta\le r_0\}`$ 内，则 $`P^T v\le Pv\le\rho v`$。若在其外，则进入后用超调和性，得到 $`P^T v\le1-(1-2^{-a})/2`$。迭代此式，结合 $`v`$ 与 $`\delta^a`$ 一致可比，即得 (2.2)。

所有步长的 $`a`$ 次方之和期望有限，故游走几乎必然收敛到某个边界点 $`\xi`$，而且次可加性给出

**(2.3)**

```math
\mathbb E_x|\xi-x|^a\le C\delta(x)^a.
```

把布朗运动在相继的半径为 $`\delta_i/2`$ 的球面上停下，就得到该游走。各停时递增且以区域的几乎必然有限的退出时刻为上界。由路径连续性及 $`\xi\in\partial D`$，停时的极限恰为退出时刻。这证明了调和测度的结论。又因 $`N_\varepsilon\ge L/\log2`$，有 $`X_{N_\varepsilon}\to\xi`$ 几乎必然成立。

取最近点法向 $`\nu_i`$，由 (2.1) 及对数在 $`[1/2,3/2]`$ 上的 Lipschitz 性有 $`e_i\to0`$ 几乎必然成立。对 $`Y_i`$ 用强大数定律，得 $`\log(\delta_0/\delta_n)/n\to m`$。虽然 $`\delta_i`$ 可以增加，步数的大数定律仍可由此反演。给定 $`0\lt \eta\lt m`$，从某步起对数距离介于 $`(m-\eta)n`$ 和 $`(m+\eta)n`$ 之间。一旦 $`L`$ 超过早期有限步的最大值，首次通过时刻就介于 $`L/(m+\eta)`$ 和 $`\lceil L/(m-\eta)\rceil`$ 之间。

证明定量情形时，取充分小的 $`\lambda\gt 0`$，由 (2.2) 得 $`\mathbb P(\delta_n\gt e^{-\lambda n})\le C e^{-cn}`$。存在上尾指数衰减的随机指标 $`J`$，使 $`n\ge J`$ 时 $`\delta_n\le e^{-\lambda n}`$，且 (2.1) 适用。于是

**(2.4)**

```math
\sum_{i\lt n}|e_i|\le C J+C\sum_{i\lt n}\vartheta(Ce^{-\lambda i}).
```

由单调性和积分判别，右侧确定性和在 (1.1) 下为 $`o(\sqrt n)`$，在 Dini 条件下有界。另外 $`\mathbb P(N_\varepsilon\gt n)\le\mathbb P(\delta_n\gt \varepsilon)\le C\exp(aL-cn)`$，所以对每个 $`v\gt 0`$ 都有 $`\mathbb E N_\varepsilon^v=O((1+L)^v)`$。若 $`N=N_\varepsilon`$，则 (1.1) 下 (2.4) 给出 $`\|\sum_{i\lt N}e_i\|_2=o(\sqrt L)`$，因为对每个 $`\eta\gt 0`$，确定性和都被 $`C_\eta+\eta\sqrt n`$ 控制。Dini 条件下此范数为 $`O(1)`$。

首次通过的过冲量 $`O=\log(\delta_0/\delta_N)-L`$ 属于 $`[0,\log2]`$。记 $`M_n=\sum_{i=1}^n(Y_i-m)`$，则 $`mN-L=O-\sum_{i\lt N}e_i-M_N`$。由于增量有界且 $`\mathbb E N\lt \infty`$，可选停止给出 $`\mathbb E M_N=0`$、$`\mathbb E M_N^2=s^2\mathbb E N`$。先取期望，再取方差并用 Cauchy–Schwarz 控制协方差，即得第 1 节的矩结论。分布收敛的首次通过论证见第 5 节。

## 3. 一步两端的占据估计

记 $`p=d-1`$，$`\omega=\omega^{x_0}`$。在首次进入深度带 $`ch\le\delta\le Ch`$ 后，对 (2.2) 按后续步数求和，得到带内访问次数的一致期望界。当 $`d\ge3`$，从深度为 $`h`$ 的单元的可能前驱出发，将半径截断在随后四步所需的范围，四步核的体积密度至多为 $`Ch^{-d}`$。反向两步估计先以同帽能量控制每个球帽的 $`L^2`$ 范数，再对有限个球帽使用三角不等式。最初四个起步时刻的误差总量有界。[转移核与占据界的完整证明](wos-fourstep.zh-CN.md)

取 $`E_M=\{d\omega/d\sigma\le M\}`$、$`p_M(x)=\omega^x(E_M)`$，其中 $`\sigma`$ 为表面测度。称 $`i\ge4`$ 的步在 $`p_M(X_{i-4})\ge3/4`$ 时正规。作条件期望前先固定候选单元 $`Q`$。其四步前驱深度与 $`h`$ 相当，距单元至多 $`Ch`$。由 (2.3)，从前驱落入扩大边界截片 $`\Delta_Q`$ 的概率至少为 $`1/2`$。首次访问前驱区域中的合格源点时，落入 $`E_M\cap\Delta_Q`$ 的条件概率至少为 $`1/4`$。结合深度带访问界，合格源点的期望访问次数至多为 $`C\omega(E_M\cap\Delta_Q)\le CMh^p`$。正规性指标在四步平滑之前可测。因此对 $`b=0,1`$，将步限制为分配至 $`Q`$ 的正规步，端点 $`X_{i+b}`$ 的期望占据均受扩大单元上的 $`CMh^{-1}\,dx`$ 支配。第二端点使用一步反向质量界 $`2\,dx`$，且保留 $`X_i`$ 属于单元的限制。在 $`\{\xi\in E_M\}`$ 上，鞅收敛给出充分晚的每一步均正规。由调和测度的绝对连续性，这些事件穷尽满概率集。$`d=2`$ 时使用第 4.5 节的直接一步估计。

## 4. 距离与仿射平面的比较

令每个坐标图的紧内核有较大的内层图作为缓冲。对每个充分浅的出发位置 $`X_i`$，从固定次序中取第一个包含其某个最近边界点的紧内核，再按水平半开网格分配边长为 $`h`$ 的立方体 $`Q`$，其中 $`h\le\delta(X_i)\lt 2h`$。此选择可测，因为“紧内核含有最近点”等价于到紧内核的距离等于 $`\delta(X_i)`$。同一步的两个端点、它们的最近点及下述投影均位于该选中图内并有固定余量。对未分配图的步，取固定单位向量作为法向。由 (2.2) 及 Borel–Cantelli 引理，此类步几乎必然只有有限次。

在一个图内将 $`f`$ 延拓为紧支撑 $`C^1`$ 函数，使其与所用图形在较大邻域内一致。选非负、偶对称、光滑且紧支撑的积分为一的核 $`\varphi`$，令 $`f_h=\varphi_h*f`$，其中 $`\varphi_h(x')=h^{-p}\varphi(x'/h)`$。用 $`A_Q`$ 表示 $`f_h`$ 在立方体 $`Q`$ 中心的一阶 Taylor 多项式，用 $`\nu_Q`$ 表示其图形平面朝上的单位法向。对点 $`x`$，令 $`H_Q(x)`$ 为其相对于该平面的有符号垂直距离，$`z_Q(x)`$ 为其正交投影的水平坐标。

两个端点均落在扩大单元 $`W_Q^+`$ 内。该单元位于图的较大内层，深度在 $`[h/2,3h]`$ 内，水平坐标距 $`Q`$ 至多 $`Ch`$。对于 $`x\in W_Q^+`$，令 $`z=z_Q(x)`$。竖直高度 $`x_d-f(x')`$ 介于 $`\delta(x)`$ 与 $`(1+\mathrm{Lip}f)\delta(x)`$ 之间，且 $`|f(x')-A_Q(x')|\le C\mathrm{Lip}(f)h`$，这里用的是图中的局部斜率。因此在充分平缓的图中，$`H_Q(x)\gt 0`$ 且 $`H_Q(x)\asymp h`$。$`z`$ 距 $`Q`$ 至多 $`Ch`$，各最近边界点的水平坐标 $`y`$ 也满足 $`|y-z|\le Ch`$，增大固定常数即可。

记 $`b(y)=f(y)-A_Q(y)`$。有恒等式
```math
\begin{aligned}
|x-(y,f(y))|^2
={}&H_Q(x)^2+|(y,A_Q(y))-(z,A_Q(z))|^2\\[0pt]
&-2b(y)(x_d-A_Q(y))+b(y)^2 .
\end{aligned}
```
在最近边界点处，$`|x_d-A_Q(y)|\le Ch`$。利用此恒等式并除以 $`h(\delta(x)+H_Q(x))\asymp h^2`$，得到对 $`(H_Q(x)-\delta(x))_+/h`$ 的上界
```math
C\sup_{|y-z|\le Ch}
\left(\frac{|f(y)-A_Q(y)|}{h}
      -c\frac{|y-z|^2}{h^2}\right)_+ .
```
另取水平坐标为 $`z`$ 的边界点，用三角不等式得 $`(\delta(x)-H_Q(x))_+\le |f(z)-A_Q(z)|`$，同样由该上界控制。

记 $`D_l=f_{2^{-l-1}}-f_{2^{-l}}`$。对于 $`h=2^{-j}`$，$`f=f_h+\sum_{k\ge0}D_{j+k}`$ 一致成立。令
```math
B_{j,Q}=h\sup_{y\in CQ}|D^2f_h(y)|,\qquad
\eta_{j,Q}(x)=
\sup_{|y-z_Q(x)|\le Ch}
\left(C\sum_{k\ge0}\frac{|D_{j+k}(y)|}{h}
      -c\frac{|y-z_Q(x)|^2}{h^2}\right)_+ ,
```
其中 $`CQ`$ 是包含所需水平邻域的固定倍数扩大立方体。由 Taylor 公式，

**(4.1)**

```math
\frac{|\delta(x)-H_Q(x)|}{h}
\le C\big(B_{j,Q}+\eta_{j,Q}(x)\big).
```
取 $`\nu_i=\nu_Q`$，令 $`Y_{i+1}=-\log(1+U_{i+1}\cdot\nu_i/2)`$，并记 $`e_i=-\log(\delta(X_{i+1})/\delta(X_i))-Y_{i+1}`$。利用同一平面上的仿射恒等式
```math
H_Q(X_{i+1})-H_Q(X_i)
=\tfrac12\delta(X_i)U_{i+1}\cdot\nu_i
```
与 $`\log`$ 在 $`[1/2,3/2]`$ 上的 Lipschitz 界，得到

**(4.2)**

```math
|e_i|
\le C\big(B_{j,Q}+\eta_{j,Q}(X_i)+\eta_{j,Q}(X_{i+1})\big).
```

### 4.1 各尺度的平方能量

令 $`w=2^{-l}`$，让 $`P`$ 遍历边长为 $`w`$ 的网格立方体。定义
```math
b_{l,P}=\frac{\sup_P|D_l|}{w},\qquad E_l=\sum_P w^p b_{l,P}^2 .
```
由 $`f`$ 的 Lipschitz 性，所有 $`b_{l,P}`$ 一致有界。在每个图内有如下全局平方估计

**(4.3)**

```math
\sum_{l\ge0}E_l+\sum_{j\ge0}\sum_Q h^pB_{j,Q}^2
\le C\|\nabla f\|_{L^2(\mathbb R^p)}^2 .
```
具体地，取整数 $`s\gt p/2`$，缩放后的局部 Sobolev 嵌入将 $`w^p b_{l,P}^2`$ 控制在
$`C\sum_{|\alpha|\le s} w^{2|\alpha|-2}\int_P|\partial^\alpha D_l|^2`$
之内。$`D_l`$ 的 Fourier 乘子是
$`\widehat\varphi(w\zeta/2)-\widehat\varphi(w\zeta)`$。
由偶对称性，它在 $`w|\zeta|`$ 小时为 $`O((w|\zeta|)^2)`$，在 $`w|\zeta|`$ 大时快速衰减。从各阶导数的乘子平方提取 $`|\zeta|^2`$ 后，对所有 $`l`$ 求和的剩余因子由两个几何级数一致控制。第二项同样对 $`D^2f_h`$ 使用局部嵌入与固定尺度的有界重叠。提取 $`|\zeta|^2`$ 后剩余因子至多为 $`C(h|\zeta|)^{2|\alpha|+2}|\widehat\varphi(h\zeta)|^2`$，也能二进求和。Plancherel 定理即给出 (4.3)。

### 4.2 仿射坐标下的占据

对每个指派单元 $`Q`$，两个端点使用同一个确定的平面。坐标 $`x=(z,A_Q(z))+v\nu_Q`$ 的 Jacobian 有界，法向坐标所在区间长 $`O(h)`$。五维时法向积分将无限制体积因子 $`h^{-5}`$ 变为水平因子 $`h^{-4}`$，将正规占据因子 $`CM/h`$ 变为相对于水平体积的 $`CM`$。第 4.3 至 4.4 节中，占据求和均限于指派给 $`Q`$ 的步，采用 $`i-4`$ 时刻的正规性指标，两端均在同一平面计算。$`p=1`$ 时第 4.3 节的平方可和结论直接由第 4.5 节得到；第 4.3 节的占据计算适用于 $`p=2,3`$。

### 4.3 边界维数 $`p\lt 4`$

取正权重 $`\lambda_k\asymp2^{-\theta k}`$，使 $`\sum_k\lambda_k=1`$ 且 $`\theta\gt 0`$ 充分小。将 $`\eta_{j,Q}`$ 中的二次项按这些权重分给各尺度，对各项分别取正部与上确界，即得到 $`\eta_{j,Q}`$ 的上界。对 $`l=j+k`$，一个边长为 $`w=2^{-l}`$ 的立方体 $`P`$ 中，第 $`k`$ 项的正部至多为 $`a_P=C2^{-k}b_{l,P}`$，且只有在 $`z_Q(x)`$ 距 $`P`$ 不超过 $`R=Ch\sqrt{a_P/\lambda_k}`$ 时才有贡献。因此它的平方的水平体积积分至多为 $`Ca_P^2(w^p+R^p)`$。使用 $`a_P\le C2^{-k}`$，再使用 $`w=2^{-k}h`$，得到
```math
a_P^2(w^p+R^p)
\le C w^p b_{l,P}^2
\left(2^{-2k}+2^{-(2-p/2)k}\lambda_k^{-p/2}\right).
```
固定 $`j`$ 时，每个 $`P`$ 至多出现在有界多个 $`Q`$ 的估计中，因为 $`y\in P`$ 只在距投影 $`z_Q(x)`$ 至多 $`Ch`$ 时参与，后者又距 $`Q`$ 至多 $`Ch`$。平方上确界可由各立方体的平方之和控制。结合占据估计，尺度 $`j,k`$ 的贡献对正规占据的平方积分，至多为上式括号乘 $`CM E_{j+k}`$。$`p\lt 4`$ 时可选 $`\theta`$ 使括号几何衰减。对 $`k`$ 作带几何权重的 Cauchy–Schwarz，再对 $`j,k`$ 求和，由 (4.3) 得到所有正规访问的误差平方和期望有限。粗尺度项 $`B_{j,Q}`$ 直接由 (4.3) 和扩大单元的占据界控制。

$`E_M`$ 的可数并覆盖几乎所有靠岸点。对每个相应的轨道，充分晚的访问正规，故 $`\sum_i e_i^2\lt \infty`$ 几乎必然成立。先去掉有限前缀，再对尾部使用 Cauchy–Schwarz，得到

**(4.4)**

```math
\sum_{i\lt n}|e_i|=o(\sqrt n)\quad\text{几乎必然}.
```

### 4.4 边界维数 $`p=4`$ 的临界估计


对第 $`k`$ 项，以 $`|y-z_Q(x)|\le C_0w`$ 和 $`|y-z_Q(x)|\gt C_0w`$ 为界，分别考虑近处与远处的贡献，其中 $`C_0\gt 0`$ 固定。近处部分可用
$`\sum_k\max_{P:\mathrm{dist}(z_Q(x),P)\le C_0w}a_P`$
控制。其第 $`k`$ 项的平方对尺度 $`j`$ 正规占据的积分，至多为 $`CM2^{-2k}E_{j+k}`$。带权 Cauchy–Schwarz 与 (4.3) 给出有限的总平方积分，正如粗尺度项。

在远处部分的上确界 $`\eta_{j,Q}^{\mathrm{far}}`$ 中，保留原来的完整二次项，第 $`k`$ 项只在 $`|y-z_Q(x)|\gt C_0w`$ 时计入。令 $`t_K=C_1 2^{-K}`$，$`C_1`$ 取充分大，使 $`k\gt K`$ 的项之和一致至多为 $`t_K/4`$，也使整个上确界至多为 $`t_0`$。若 $`\eta_{j,Q}^{\mathrm{far}}(x)\gt t_K`$，选取使上确界表达式超过 $`t_K`$ 的一个 $`y`$。取权重 $`\gamma_s\asymp2^{-\theta s}`$，满足 $`\sum_{s\ge0}\gamma_s=1`$ 与 $`0\lt \theta\lt 1`$。则对某个 $`0\le k\le K`$ 和含 $`y`$ 的立方体 $`P`$，
```math
a_P\gt \gamma_{K-k}\left(t_K/2+c|y-z_Q(x)|^2/h^2\right),
\qquad |y-z_Q(x)|\gt C_0 w .
```
否则把反向不等式对 $`k\le K`$ 相加，再加上 $`k\gt K`$ 的尾部，便与所选 $`y`$ 的性质矛盾。投影 $`z_Q(x)`$ 必须位于 $`P`$ 的 $`R=Ch\sqrt{a_P/\gamma_{K-k}}`$ 邻域内。远处条件保证只有 $`R\ge C_0w`$ 时才可能有贡献。因此当 $`p=4`$，该邻域体积至多为
```math
C R^4
\le C w^4 b_{l,P}^2\,
       2^{2K-(2-2\theta)(K-k)} .
```
同样，每个 $`P`$ 在固定 $`j`$ 时只涉及有界多个 $`Q`$。对 $`Q,P`$、$`j\ge J`$ 和 $`0\le k\le K`$ 求和。对每个固定的 $`l=j+k`$，最后一个指数中的衰减因子对 $`k`$ 的和有统一上界。令 $`\mathcal E_J=\sum_{l\ge J}E_l`$，则尺度 $`j\ge J`$、远处上确界超过 $`t_K`$ 的正规占据总次数的期望，至多为 $`CM2^{2K}\mathcal E_J`$。

只计前 $`n`$ 个访问指标时，扩大单元的有界重叠还给出确定上界 $`Cn`$。记第 $`i`$ 个已指派步的单元为 $`Q_i`$，令 $`j_i=-\log_2\ell(Q_i)`$。
对任一端点 $`b=0,1`$，按二进阈值分层积分，得到

**(4.5)**

```math
\mathbb E\sum_{\substack{i\lt n,\ j=j_i\ge J\\ Q=Q_i,\ i\ {\rm 正规}}}
\eta_{j,Q}^{\rm far}(X_{i+b})
\le C\sum_{K\ge0}2^{-K}\min\{n,M2^{2K}\mathcal E_J\}
\le C\sqrt{nM\mathcal E_J} .
```
最后一步在 $`2^{2K}\asymp n/(M\mathcal E_J)`$ 处分成两个几何级数。对有限个图可分别使用 (4.5)，并对所得上界求和。

由 (4.3)，$`\mathcal E_J\to0`$。固定 $`M,J`$，粗尺度访问几乎必然有限，在 $`\{\xi\in E_M\}`$ 上非正规步也几乎必然有限。近场及粗糙度项的平方和在该事件上有限。先令 $`n\to\infty`$，再令 $`J\to\infty`$，由 (4.5) 和 Markov 不等式，远场尾部除以 $`\sqrt n`$ 依概率消失于该事件上。最后令 $`M\to\infty`$。对两个端点使用相同的正规性指标并应用 (4.2)，得到

**(4.6)**

```math
\sum_{i\lt n}|e_i|=o_{\mathbb P}(\sqrt n).
```

### 4.5 边界维数 $`p\le3`$ 时的均值与方差

在这些维数，单步球面投影估计与 Dahlberg 定理的反 Hölder 结论给出 $`\mathbb E\sum_i e_i^2\lt \infty`$。由此可在 $`N_\varepsilon`$ 处对误差作均方控制。

对尺度 $`h=2^{-j}`$ 的单元 $`Q`$，固定第 4 节的平面 $`A_Q`$。在扩大单元内，第 4.3 节第 $`k`$ 项的上确界可用下列量控制。在边长 $`w=2^{-k}h`$、与 $`CQ`$ 相交且到 $`z_Q(x)`$ 的距离至多为 $`Ch\sqrt{a_P/\lambda_k}`$ 的立方体 $`P`$ 中，取 $`a_P=C2^{-k}b_{j+k,P}`$ 的最大值。把这一表达式延拓到所有 $`x`$，作为单元内的上界。水平投影 $`z_Q(x)`$ 是先到固定平面作正交投影，再作一致有界的坐标变换。若 $`x`$ 均匀分布在半径与 $`h`$ 相当的球面上，则投影落入半径 $`R`$ 的球的概率至多为 $`C\min(1,(R/h)^{p-1/2})`$。取单位半径时，投影密度正比于 $`(1-|z|^2)^{-1/2}`$。对 $`0\lt r\le1/2`$，半径 $`r`$ 的球在投影单位球内深度至少为 $`r`$ 的部分，其概率质量为 $`O(r^p r^{-1/2})`$。在边界部分，其与深度 $`t\lt r`$ 的各球壳相交的面积为 $`O(r^{p-1})`$，对 $`t^{-1/2}`$ 积分即得同样的界。

取 $`\lambda_k\asymp2^{-k/20}`$ 且 $`\sum_k\lambda_k=1`$，对各尺度的上确界用带权 Cauchy–Schwarz，再将最大值的平方用所有候选 $`P`$ 的平方和控制。延拓后的 $`B_{j,Q}+\eta_{j,Q}`$ 上界的期望平方至多为 $`C A_Q^{\mathrm{sq}}`$，其中对某个 $`c\gt 0`$ 有

```math
A_Q^{\mathrm{sq}}
=B_{j,Q}^2+h^{-p}\sum_{k\ge0}2^{-ck}
\sum_{\substack{P:\,\ell(P)=2^{-k}h\\ P\cap CQ\ne\varnothing}}
   |P|\,b_{j+k,P}^2.
```

令 $`a=p-1/2`$。半径 $`C(w+h\sqrt{a_P/\lambda_k})`$ 的球的概率界可分成两项。乘以 $`h^p/(|P|b_{j+k,P}^2)`$ 后，所得因子分别由下列两式控制

```math
C\lambda_k^{-1}(w/h)^{3/2},\qquad
C\lambda_k^{-1-a/2}(w/h)^{7/4-p/2}.
```

这里用了 $`a_P\le Cw/h`$。在 $`p\le3`$ 时，两个因子都随 $`k`$ 几何衰减。

这些系数满足 Carleson 估计，对每个二进立方体 $`Q_0`$ 有 $`\sum_{Q\subset Q_0}|Q|A_Q^{\mathrm{sq}}\le C|Q_0|`$。为得到局部界，将 $`f-f(c_{Q_0})`$ 乘以一个截断函数。截断函数在 $`Q_0`$ 的充分大固定倍放大上等于一，其导数为 $`O(\ell(Q_0)^{-1})`$。由 Lipschitz 界，局部化后的梯度的 $`L^2`$ 范数平方至多为 $`C|Q_0|`$。光滑核紧支撑，故该和用到的粗尺度与细尺度系数均未改变。对截断后的函数应用 (4.3)，再注意固定 $`k`$ 时每个细立方体 $`P`$ 只对对应尺度的有界多个 $`Q`$ 有贡献，对几何衰减因子求和即得该界。

以 $`(c_Q,f(c_Q))`$ 为中心，取半径 $`Ch`$ 的边界截片 $`\Delta_Q`$，其中 $`C`$ 充分大。分配至 $`Q`$ 的位置及其可能的前一步位置，距该中心均为 $`O(h)`$，深度也与 $`h`$ 相当。这由步长及相邻深度比的界得到。对两类位置的任一个区域，由 (2.3)，首次访问时以后靠岸于 $`\Delta_Q`$ 的条件概率至少为 $`1/2`$。第 3 节的深度带访问估计对全部访问适用，给出首次访问后访问次数的统一期望界。因此任一类区域的总访问次数的期望至多为 $`C\omega(\Delta_Q)`$。

在每个坐标图内，$`\sum_Q A_Q^{\mathrm{sq}}\omega(\Delta_Q)\lt \infty`$。证明时，将各 $`Q`$ 扩大成同一尺度上有界多个相邻网格立方体的并，以包含 $`\Delta_Q`$ 的水平投影。将 $`A_Q^{\mathrm{sq}}`$ 分配给这些立方体。所得系数仍满足 Carleson 估计，常数至多增大一个固定倍数，因为向固定检验立方体内分配系数的原立方体都在其固定扩大内，且分配的重数有统一上界。在每个根立方体内，非负和 $`B=\sum_R A_R^{\mathrm{enl}}1_R`$ 属于所有有限指数的 $`L^q`$。整数 $`q`$ 时，先对有限和展开 $`B^q`$，将相交的立方体按包含关系排序，对内层求和逐次用 Carleson 估计，即得 $`\int B^q\le q!C^q|\mathrm{根立方体}|`$。有限个根立方体覆盖图中所用尺度。图形面积元有界，且由 Dahlberg 定理，从固定起点出发的 Poisson 核属于某个 $`L^r(\partial D,d\sigma)`$，其中 $`r\gt 1`$。用 Hölder 不等式即得所需的加权和有限。[Dahlberg，*Estimates of harmonic measure*](https://doi.org/10.1007/BF00280445)

对 (4.2) 中的 $`X_{i+1}`$ 项，给定分配至 $`Q`$ 的 $`X_i`$，使用球面投影界。对 $`i\ge1`$ 时的 $`X_i`$ 项，先固定 $`Q`$，再给定 $`\mathcal F_{i-1}`$。如果 $`X_i`$ 分配至 $`Q`$，则 $`X_{i-1}`$ 必在刚才估计过的前一步区域内。使用延拓后的上界即可去掉分配至 $`Q`$ 的限制，再用同一球面投影界。对 $`i,Q`$ 求和，得到 $`C\sum_Q A_Q^{\mathrm{sq}}\omega(\Delta_Q)`$ 控制。第零步的误差有界，图外各步的误差也一致有界，且由 (2.2) 图外访问次数期望有限。故 $`\mathbb E\sum_i e_i^2\lt \infty`$。

对确定的 $`n`$ 及任意固定的 $`J`$，由误差有界及 Cauchy–Schwarz 不等式，

```math
\left\|\sum_{i\lt n}|e_i|\right\|_2
\le C J+\sqrt n\left(\mathbb E\sum_{i\ge J}e_i^2\right)^{1/2}.
```

先令 $`n\to\infty`$，再令 $`J\to\infty`$，可知此 $`L^2`$ 范数为 $`o(\sqrt n)`$。取 $`n=\lceil A L\rceil`$，其中固定的 $`A`$ 充分大。第 2 节的尾界给出 $`\mathbb E[N_\varepsilon^2 1_{\{N_\varepsilon\gt n\}}]=o(L)`$。在此事件上使用 $`|\sum_{i\lt N_\varepsilon}e_i|\le C N_\varepsilon`$，在补事件上使用前 $`n`$ 步误差绝对值之和。故停止误差为 $`o_{L^2}(\sqrt L)`$。第 2 节的过冲恒等式及停止鞅计算给出 $`\mathbb E N_\varepsilon=L/m+o(\sqrt L)`$ 以及 $`\mathrm{Var}N_\varepsilon=(s^2/m^3)L+o(L)`$。

## 5. 临界维数的首次通过与渐近独立性

在 $`2\le d\le5`$ 时取第 4 节的适应法向；在 (1.1) 下也可取第 2 节的最近点法向。令 $`S_0=0`$、$`S_n=\sum_{i=1}^nY_i`$、$`D_n=\log(\delta_0/\delta_n)`$。以上各情形均满足

**(5.1)**

```math
\left|\max_{0\le j\le n}D_j-\max_{0\le j\le n}S_j\right|
\le\max_{j\le n}|D_j-S_j|
\le\sum_{i\lt n}|e_i|=o_{\mathbb P}(\sqrt n).
```

第 4 节控制了截至确定步数 $`n`$ 的误差绝对值之和，这正是五维时 (5.1) 所需的估计。独立同分布和的最大值在这个尺度上又可用末值替换。将前 $`n`$ 个增量反序，得到

**(5.2)**

```math
\max_{0\le j\le n}S_j-S_n\ \stackrel{\rm law}{=}\ \max_{0\le j\le n}(-S_j)
\le\sup_{j\ge0}(-S_j)\lt \infty\quad\text{（右侧几乎必然）}.
```

末项的有限性来自正漂移与强大数定律。因此左侧之差关于 $`n`$ 一致紧。

固定 $`t\in\mathbb R`$，取 $`n_L=\lfloor L/m+t\sqrt L\rfloor`$。对大 $`L`$ 有精确的事件恒等式 $`\{T_\varepsilon\le t\}=\{\max_{j\le n_L}D_j\ge L\}`$。由 (5.1) 与 (5.2)，最大值减去 $`S_{n_L}`$ 为 $`o_{\mathbb P}(\sqrt L)`$。同时

```math
\frac{L-mn_L}{s\sqrt{n_L}}\ \longrightarrow\ -\frac{m^{3/2}}s\,t.
```

由独立同分布和的中心极限定理及正态分布函数的连续性，$`\mathbb P(T_\varepsilon\le t)\to\Phi(m^{3/2}t/s)`$。该论证允许 $`D_j`$ 回落，全程仅在确定时刻进行比较。

为证混合收敛，取有界 $`\mathcal F_\infty`$-可测变量 $`W`$，先用 $`W_b=\mathbb E[W\mid\mathcal F_b]`$ 代替。固定 $`b`$ 时，由条件旋转不变性，从 $`b+1`$ 至 $`n_L`$ 的增量和独立于 $`\mathcal F_b`$。舍去前 $`b`$ 项对归一化和的影响为 $`o(1)`$。故对每个固定 $`t`$，$`\mathbb E[W_b\,1_{\{T_\varepsilon\le t\}}]\to\mathbb EW_b\,\Phi(m^{3/2}t/s)`$，这里用到了 (5.1) 的归一化误差依概率消失，以及高斯分布对任意短区间的质量可任意小。再用 $`W_b\to W`$ 的 $`L^1`$ 收敛。若 $`W\ge0`$，加权分布函数收敛由有限测度的弱收敛推广到有界连续检验函数，对一般 $`W`$ 可分正负部。取 $`W`$ 为 $`\xi`$ 的有界函数，再用 $`X_{N_\varepsilon}\to\xi`$，即得两个乘积极限。

### 5.1 确定末时刻的首次到达判据

对 $`u\gt 0`$，有 $`D_j-D_n=\log(\delta_n/\delta_j)`$。由条件 Markov 不等式和 (2.2)，给定 $`\mathcal F_j`$ 时，$`D_j-D_n\gt u`$ 的概率至多为 $`Ce^{-au}q_0^{n-j}`$。对 $`j\lt n`$ 求和得到
```math
\sup_n\mathbb P\{\max_{j\le n}D_j-D_n\gt u\}\le C'e^{-au}.
```
因此对每个固定的 $`t`$，只要末时刻的带符号误差满足 $`D_{n_L}-S_{n_L}=o_{\mathbb P}(\sqrt L)`$，上述首次到达及混合收敛证明即适用。

## 6. 六维开始出现的延迟

第 1 节第 4 项的构造如下，详细推导见所附反例证明。令水平维数 $`p=d-1\gt 4`$，取 $`2/p\lt \beta\lt 1/2`$。在二进高度 $`r_k=2^{-k}`$，于间距 $`c\sqrt{a_k}\,r_k`$ 的网格点设置高 $`a_kr_k`$、宽 $`a_k r_k k^\gamma`$ 的光滑凸起，其中 $`a_k=k^{-\beta}`$。取 $`\gamma\gt 0`$ 使 $`p(\beta/2-\gamma)\gt 1`$。各尺度的占地体积分数被 $`k^{-p(\beta/2-\gamma)}`$ 的常数倍控制，故可求和。取满足 $`v\gt 1`$、$`v\gamma\gt 1`$ 的 $`\ell^v`$ 范数合并各尺度图形，所得边界为 $`C^1`$ 且保留每个峰顶。在上半空间内一个有界光滑区域的平底置入该图形。用半空间 Poisson 核估计命中覆盖凸起的小球的概率，可知零高度点集仍有正调和测度。

在内部图形片，若高度 $`H`$ 在 $`r_k`$ 与 $`2r_k`$ 之间，附近凸起使 $`\delta/H\le1-ca_k`$ 在整片成立。全区域内有 $`\delta/H\le1`$。对数高度下降量的精确条件均值为 $`m(\delta/H)`$，其中 $`m(u)=-\tfrac12\mathbb E\log(1-u^2U_d^2/4)`$ 且 $`m(1)-m(u)\ge(1-u^2)/(8d)`$。对靠岸于零点集的路径，因 $`H_n\ge2^{-n}H_0`$，截至第 $`n`$ 步的漂移亏损至少为 $`c n^{1-\beta}`$。有界增量鞅的波动几乎必然为 $`o(n^{1-\beta})`$。由外部球估计控制命中零点集的条件概率，可知沿这些路径 $`\delta/H`$ 最终有正下界。在 $`N_\varepsilon`$ 处代入高度亏损，得对所有充分小的 $`\varepsilon`$ 成立 $`N_\varepsilon-L/m\ge cL^{1-\beta}`$。[反例的完整证明](wos-c1-counterexample.zh-CN.md)

**结论范围。** 维数分类针对平面模型中心化后步数的分布极限及其与靠岸点的联合极限。在条件 (1.1) 下，以及在 $`2\le d\le4`$ 的所有有界 $`C^1`$ 区域上，实际步数方差除以 $`L`$ 也收敛到 $`s^2/m^3`$。对一般五维 $`C^1`$ 区域，(4.6) 给出累计误差的依概率控制。矩补篇对每个固定内部起点给出步数均值和实际方差的渐近主项。[五维矩的证明](wos-d5-moments.zh-CN.md)

高维反例给出的是 $`C^1`$ 区域类中的存在性。
