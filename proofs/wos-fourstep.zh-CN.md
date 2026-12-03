# 半距离球面游走的四步密度与单元占据界

[English](wos-fourstep.md) · **简体中文** · [总览](../README.zh-CN.md)

本补件证明四步转移密度界、给定确定性 Whitney 单元时一步两端的占据界，以及固定内部起点的首次到达均值判据。密度与占据估计适用于任意环境维数 $`d\ge3`$。

## 1. 四步密度估计

**引理 1。** 设 $`d\ge3`$，$`r:\mathbb R^d\to[at,bt]`$ 是 $`1/2`$-Lipschitz 函数，其中 $`0\lt a\lt b`$、$`t\gt 0`$。记 $`K`$ 为 $`x\mapsto x+r(x)U`$ 的一步转移核，其中 $`U`$ 在单位球面上均匀分布，各步方向独立。在 Borel 测度支配的意义下，

**(1)**

```math
K^4(x,dz)\le C(d,a,b)t^{-d}\,dz,\qquad
\int_{\mathbb R^d} K(x,dz)\,dx\le2\,dz .
```
四步分布的支撑位于以 $`x`$ 为中心、半径 $`4bt`$ 的球内。

缩放至 $`t=1`$。取 $`0\lt \eta\lt a/10`$，给各步半径添加独立扰动，密度为 $`\lambda_\eta(s)=\eta^{-1}\lambda(s/\eta)`$，其中 $`\lambda`$ 是支撑于 $`[-1,1]`$ 的有界概率密度。扰动后的一步密度为

**(2)**

```math
K_\eta(x,z)=\frac{\lambda_\eta(|z-x|-r(x))}{\sigma_{d-1}|z-x|^{d-1}},
```
其中 $`\sigma_{d-1}`$ 为单位球面的面积。在射线 $`x=z+\rho\theta`$ 上，$`\rho\mapsto\rho-r(z+\rho\theta)`$ 严格递增，差商下界为 $`1/2`$。极坐标变换给出 $`\int K_\eta(x,z)\,dx\le2`$。对 $`\mu_x(du)=K_\eta(x,u)\,du`$ 和 $`\nu_z(du)=K_\eta(u,z)\,du`$，半径 $`s`$ 的任意球的质量至多为 $`Cs^{d-1}`$。当 $`s`$ 足够小时，将该球与支撑环带的交集沿径向投影到单位球面。由于径向距离至少为 $`a-\eta`$，投影的角直径为 $`O(s)`$。每方向上的径向积分分别至多为 $`1`$ 和 $`2`$。较大的 $`s`$ 直接用总质量界。两种测度关于核 $`|u-v|^{-1}`$ 的能量因而对 $`\eta`$ 一致有界。对固定 $`u`$，环带 $`2^{-j-1}\lt |u-v|\le2^{-j}`$ 对势的贡献至多为 $`C2^{-(d-2)j}`$。两种测度均绝对连续，对角线的贡献为零。

先估计正向重叠。令 $`\ell=|x-x'|\gt 0`$，取过 $`x,x'`$ 的轴为柱坐标轴。记 $`s`$ 为轴向坐标、$`\rho`$ 为横向半径、$`u,v`$ 为到两个中心的距离。变换 $`(s,\rho)\mapsto(u,v)`$ 的绝对 Jacobian 为 $`\ell\rho/(uv)`$。去掉轴线后变换一一对应，其像由严格三角不等式给出。体积元中余下的因子 $`\rho^{d-3}`$ 在环带上有界，这里用到 $`d\ge3`$。两个径向密度的积分均为一，故

**(3)**

```math
\int K_\eta(x,z)K_\eta(x',z)\,dz\le C/\ell .
```

再估计反向重叠。固定欧氏直径至多为 $`a/(100b)`$ 的球帽 $`Q`$，将 $`K_\eta`$ 限制为方向落在 $`Q`$ 的部分，记为 $`K_{\eta,Q}`$。令 $`\ell=|y-z|\gt 0`$。若 $`\ell\le100\eta`$，逐点上界 $`C/\eta`$ 和反向总质量界给出重叠至多为 $`C/\ell`$。若 $`\ell\gt 100\eta`$ 且两因子均非零，记 $`A=|x-y|`$、$`B=|x-z|`$、$`D=A-B`$。此时 $`|D|\le2\eta`$，且 $`\ell\le 2\eta+(b+\eta)\mathrm{diam}Q`$，故 $`\ell\le a/20`$。写成 $`x=(y+z)/2+sE+\rho\theta`$，其中 $`E=(z-y)/\ell`$、$`\theta\in S^{d-2}\subset E^\perp`$。此时 $`A=\sqrt{(s+\ell/2)^2+\rho^2}`$、$`B=\sqrt{(s-\ell/2)^2+\rho^2}`$。对 $`\rho\gt 0`$，方程 $`A-B=D`$ 关于 $`s`$ 可逆，且

**(4)**

```math
s(\rho,D)=D\sqrt{\tfrac14+\frac{\rho^2}{\ell^2-D^2}},\qquad
|\partial_\rho s|\le \frac{|D|}{\sqrt{\ell^2-D^2}} .
```
由于 $`|D|\le \ell/50`$，有 $`|s|\le |D|/2+0.021\rho`$。在积分支撑上，$`A,B\in[a-\eta,b+\eta]`$，故 $`\rho\in[a/2,2b]`$。事实上，若 $`\rho\lt a/2`$，则 $`|s+\ell/2|\lt 0.037a`$，从而 $`A\lt 0.51a`$。在整个区间 $`[a/2,2b]`$ 上，$`|s\pm\ell/2|/\rho\lt 0.1`$ 且 $`|\partial_\rho s|\lt 0.021`$。恒等式
```math
\partial_s D=\int_{s-\ell/2}^{s+\ell/2}\frac{\rho^2}{(w^2+\rho^2)^{3/2}}\,dw
```
给出 $`\partial_sD\ge c\ell`$。固定 $`D,\theta`$ 后，$`A(s(\rho,D),\rho)`$ 关于 $`\rho`$ 的导数至少为 $`9/10`$。函数 $`r((y+z)/2+s(\rho,D)E+\rho\theta)`$ 关于 $`\rho`$ 的 Lipschitz 常数至多为 $`3/5`$。于是 $`F(\rho)=A-r(x)`$ 的差商下界为 $`3/10`$，两次换元 $`s\mapsto D`$ 和 $`\rho\mapsto F(\rho)`$ 对 Lipschitz 半径成立。在积分区域内，体积因子 $`\rho^{d-2}`$ 与式 (2) 的两个径向分母的倒数均有界。由此得到

**(5)**

```math
B_{\eta,Q}(y,z):=\int K_{\eta,Q}(x,y)K_{\eta,Q}(x,z)\,dx
\le \frac C\ell\int_{\mathbb R}\int_{\mathbb R}
\lambda_\eta(u)\lambda_\eta(u-D)\,du\,dD
=\frac C\ell .
```

由 (3) 和 $`\mu_x`$ 的能量界，正向两步密度 $`K_\eta^{(2)}(x,\cdot)`$ 的 $`L^2`$ 范数一致有界。为得反向 $`L^2`$ 界，用有限个上述直径的球帽覆盖球面，每帽定义 $`f_Q(y)=\int K_{\eta,Q}(y,u)\,\nu_z(du)`$。其 $`L^2`$ 范数平方为 $`B_{\eta,Q}(u,v)`$ 与 $`\nu_z(du)\nu_z(dv)`$ 的积分，由 (5) 和能量界控制。由于 $`K_\eta^{(2)}(\cdot,z)\le\sum_Q f_Q`$，用 $`L^2`$ 三角不等式即可从同帽重叠得到反向 $`L^2`$ 界。再对正反两步核用 Cauchy–Schwarz 不等式，得到 $`K_\eta^{(4)}(x,z)\le C`$。用同一方向序列耦合，第 $`j+1`$ 步两位置的距离至多为第 $`j`$ 步距离的 $`3/2`$ 倍再加 $`\eta`$。因此到任一固定的第 $`j`$ 步，两位置相差至多 $`C_j\eta`$。四步密度界传到弱极限。对反向质量，用 $`z`$ 上非负、紧支撑的连续函数检验，再对 $`x`$ 积分。只有有界集合上的 $`x`$ 有贡献，故由控制收敛将上界 $`2`$ 传到原测度。缩放得到 (1)，支撑界来自四步步长之和。

## 2. 深度衰减与边界影子

设 $`D\subset\mathbb R^d`$ 为有界 $`C^1`$ 域，$`\delta(x)=\mathrm{dist}(x,\partial D)`$。半距离球面游走的转移核记为 $`P`$，递推为 $`X_{n+1}=X_n+\delta(X_n)U_{n+1}/2`$，滤过为 $`\mathcal F_n=\sigma(U_1,\ldots,U_n)`$，记 $`\delta_n=\delta(X_n)`$。距离函数是 $`1`$-Lipschitz，且 $`\delta_{n+1}/\delta_n\in[1/2,3/2]`$。存在 $`0\lt \alpha\lt 1`$、$`0\lt q\lt 1`$ 及 $`C\lt \infty`$，对域内所有起点一致有

**(6)**

```math
\mathbb E_x\delta_n^\alpha\le Cq^n\delta(x)^\alpha,\qquad
\mathbb E_x|\xi-x|^\alpha\le C\delta(x)^\alpha .
```
这里 $`\xi`$ 是游走的极限边界点，其分布为以 $`x`$ 为极点的调和测度 $`\omega^x`$。

为证第一式，记 $`s=\delta(x)`$，取一最近边界点 $`b`$，其内法向为 $`\nu_b`$。当 $`s`$ 足够小时，$`x=b+s\nu_b`$。一致的 $`C^1`$ 切平面逼近表明，在距 $`b`$ 至多 $`3s`$ 处，图形相对切平面的高度为 $`o(s)`$。在 $`x+su/2`$ 的平面投影处取图形上的点，得到距离上界。由三角不等式，$`x+su/2`$ 的所有最近边界点距 $`b`$ 至多为 $`3s`$，据此得到下界。因而 $`\delta(x+su/2)/s=1+\langle \nu_b,u\rangle/2+o(1)`$ 一致成立。严格凹性给出薄层 $`\{\delta\le s_0\}`$ 内 $`\delta^\alpha`$ 的一步收缩，收缩因子为 $`\rho\lt 1`$。函数 $`v(x)=\min(1,(\delta(x)/s_0)^\alpha)`$ 满足 $`Pv\le v`$。到首次进入 $`\{\delta\le s_0/2\}`$ 为止，每一步的条件二阶位移矩至少为 $`s_0^2/16`$。对有界鞅 $`X_n`$ 应用停时平方增量恒等式，得到首次进入时间期望的一致上界。选取 $`T`$，使从任意起点出发在 $`T`$ 步内进入的概率至少为 $`1/2`$。薄层内 $`P^Tv\le Pv\le\rho v`$。薄层外，由首次进入后保持超调和，$`P^Tv\le1-(1-2^{-\alpha})/2`$。迭代并利用 $`v`$ 与 $`\delta^\alpha`$ 的可比性，即得 (6) 第一式。

对各步步长的 $`\alpha`$ 次幂取期望后求和，可知游走几乎必然收敛，且极限在边界上。由次可加性得到 (6) 第二式。用布朗运动依次退出步进所用的球来实现每步方向。退出时刻递增，其极限至多为布朗运动退出 $`D`$ 的时刻。布朗路径连续且极限位于边界，故这两个时刻相等，所得落点分布即为调和测度。

固定 $`c,C_1\gt 0`$。对 $`\delta(x)\le C_1h`$ 的起点，(6) 给出 $`\mathbb E_x\sum_{j\ge0}1_{\{ch\le\delta_j\le C_1h\}}`$ 的一致上界，因为第 $`j`$ 项至多为 $`Cq^j(C_1/c)^\alpha`$。由强马尔可夫性质，首次进入此深度带任一子集后，预期后续访问次数也有同一上界。

## 3. 一步两端的占据估计

固定起点 $`x_0\in D`$，记 $`\omega=\omega^{x_0}`$。设 $`Q`$ 为带缓冲边界图中的确定性二进立方体，边长为 $`h`$。被指派区域 $`W_Q`$ 可为 $`\{c_-h\le\delta\le c_+h\}\cap B(y_Q,C_0h)`$ 内的任意 Borel 集，其中 $`y_Q`$ 在边界上，常数固定为正。令 $`W_Q^*`$ 为 $`D`$ 内深度介于 $`(2/3)^4c_-h`$ 与 $`16c_+h`$ 之间、距 $`y_Q`$ 不超过 $`(C_0+15c_+)h`$ 的区域。令 $`W_Q^+`$ 为深度介于 $`c_-h/2`$ 与 $`3c_+h/2`$ 之间、距 $`y_Q`$ 不超过 $`(C_0+c_+/2)h`$ 的域内区域。它包含 $`W_Q`$ 及从其中出发的一步终点。对足够小的 $`h`$，图的缓冲区容许这些固定倍数的放大。

如果 $`X_n\in W_Q`$ 且 $`n\ge4`$，则 $`X_{n-4}\in W_Q^*`$。深度界由四步的比值推出，四步步长之和至多为 $`(1+2+4+8)c_+h`$。对 $`W_Q^*`$ 内任一起点，随后四步的半径均与把 $`\delta/2`$ 截断到下列区间所得到的全局 $`1/2`$-Lipschitz 函数一致。

**(7)**

```math
\left[2^{-4}(2/3)^4c_-h,\ (3/2)^3\,16c_+h/2\right].
```
这里用到的半径对应起步后的时刻 $`0,1,2,3`$。故由 (1)，对任意非负 Borel 函数 $`H`$，

**(A)**

```math
\mathbb E_{x_0}\!\left[1_{\{X_n\in W_Q\}}H(X_n)\mid\mathcal F_{n-4}\right]
\le C h^{-d}1_{\{X_{n-4}\in W_Q^*\}}\int_{W_Q}H(z)\,dz .
```
为控制另一个端点，将限制到 $`W_Q`$ 的分布与一步转移核复合。后者在 $`W_Q`$ 上与 (7) 截断后的核一致。由 (1) 的反向质量界，对 $`W_Q`$ 内的起点积分后得到的测度受 $`2\,dz`$ 支配。因此

**(B)**

```math
\mathbb E_{x_0}\!\left[1_{\{X_n\in W_Q\}}H(X_{n+1})\mid\mathcal F_{n-4}\right]
\le C h^{-d}1_{\{X_{n-4}\in W_Q^*\}}\int_{W_Q^+}H(z)\,dz .
```
两式都适用于随指派单元而变的函数。先固定单元再作条件期望，最后在可数网格上求和。

选择常数 $`R`$，使从 $`W_Q^*`$ 内任一点出发，以至少 $`1/2`$ 的概率落入 $`\Delta_Q=B(y_Q,Rh)\cap\partial D`$。这由 (6) 的位移界及 $`W_Q^*`$ 内的深度和距 $`y_Q`$ 的距离界得到。对首次进入 $`W_Q^*`$ 的时间使用强马尔可夫性质，进入概率至多为 $`2\omega(\Delta_Q)`$。首次进入后，同深度带的预期访问数一致有界。因此

**(C)**

```math
\mathbb E_{x_0}\sum_{k\ge0}1_{\{X_k\in W_Q^*\}}\le C\omega(\Delta_Q).
```
对 $`n\ge4`$ 求和，(A) 和 (B) 给出两端各自在相应区域上的占据测度界 $`C h^{-d}\omega(\Delta_Q)\,dz`$。两式都保留条件事件 $`X_n\in W_Q`$。起始的四个时刻可作为有限前缀单独处理。有界单步误差由此增加 $`O(1)`$，且当 $`c_+h\lt 2^{-3}\delta(x_0)`$ 时，这四个时刻均不会落在 $`W_Q`$ 中。

五维体积积分带有 $`h^{-5}`$。在固定仿射图附近写成 $`z=(s,A_Q(s))+v\nu_Q`$，Jacobian 为 $`\sqrt{1+|\nabla A_Q|^2}`$，放大单元内的法向坐标所在区间长度为 $`O(h)`$。因此当 $`H(z)`$ 是水平坐标上的非负函数 $`\Psi(s)`$ 时，估计化为

**(8)**

```math
C h^{-4}\omega(\Delta_Q)\int_{CQ}\Psi(s)\,ds .
```
这里 $`CQ`$ 是包住投影单元的固定倍数水平放大区，适用于图中拟合的仿射平面。对每个点，深度只容许有界个网格尺度，而每个尺度的重叠有界，故参与估计的放大单元数一致有界。

### 合格访问

由 Dahlberg 定理，$`\omega\ll\sigma`$，其中 $`\sigma`$ 是 $`\partial D`$ 上的表面积测度。对 $`M\ge1`$，取 Borel 版本的密度，定义 $`E_M=\{d\omega/d\sigma\le M\}`$ 及 $`p_M(x)=\mathbb P_x(\xi\in E_M)`$。若 $`p_M(X_{n-4})\ge3/4`$，则称时刻 $`n\ge4`$ 的访问合格。[Dahlberg，《Estimates of harmonic measure》](https://doi.org/10.1007/BF00280445)

将 (A) 和 (B) 乘以这一 $`\mathcal F_{n-4}`$ 可测的指标。对 $`W_Q^*`$ 内的合格源状态，落点属于 $`E_M\cap\Delta_Q`$ 的条件概率至少为 $`1/4`$。对首次进入合格源集的时间作上述估计，得到对该集合的预期访问数至多为 $`C\omega(E_M\cap\Delta_Q)\le CM h^{d-1}`$。于是两端各自在相应区域上的合格占据测度受 $`CM h^{-1}\,dz`$ 支配。条件概率 $`p_M(X_k)=\mathbb E_{x_0}[1_{\{\xi\in E_M\}}\mid\mathcal F_k]`$ 几乎必然趋于 $`1_{\{\xi\in E_M\}}`$。在 $`\{\xi\in E_M\}`$ 上，对所有单元同时有充分晚的访问均合格。当 $`M\to\infty`$ 时，这些落点事件穷尽一个满概率集。

## 4. 首次到达均值的 $`L^1`$ 判据

令 $`D_n=\log(\delta(x_0)/\delta_n)`$、$`L=\log(\delta(x_0)/\varepsilon)`$，记 $`N_\varepsilon=\inf\{n:D_n\ge L\}`$。对任意 $`\mathcal F_i`$ 可测的单位法向 $`\nu_i`$，设

**(9)**

```math
Y_{i+1}=-\log(1+\langle U_{i+1},\nu_i\rangle/2),\quad
m=\mathbb E Y_1\gt 0,\quad
e_i=D_{i+1}-D_i-Y_{i+1}.
```
由旋转不变性，$`Y_i`$ 同分布且与此前的滤过独立。$`-\log`$ 的严格凸性给出 $`m\gt 0`$。距离比值界给出 $`|e_i|`$ 的一致上界。假定在该固定极点，

**(10)**

```math
\mathbb E_{x_0}\sum_{i\lt n}|e_i|=o(\sqrt n).
```
由 (6)，$`\mathbb P_{x_0}(N_\varepsilon\gt n)\le C e^{\alpha L}q^n`$。取足够大的固定常数 $`A`$，令 $`n_L=\lceil AL\rceil`$，对该尾界求和得到 $`\mathbb E_{x_0}[N_\varepsilon1_{\{N_\varepsilon\gt n_L\}}]=O((1+L)e^{-cL})`$。在 $`\{N_\varepsilon\le n_L\}`$ 上，停时前的绝对误差和由截至 $`n_L`$ 的和控制。在补事件上，它是 $`O(N_\varepsilon)`$。因此 $`\mathbb E_{x_0}|\sum_{i\lt N_\varepsilon}e_i|=o(\sqrt L)`$。首次越过阈值的过冲在 $`[0,\log2]`$ 内。由于增量有界且 $`\mathbb E_{x_0}N_\varepsilon\lt \infty`$，可选停止给出截至 $`N_\varepsilon`$ 的 $`Y_i`$ 居中和期望为零。对越过阈值时的恒等式取期望，得到

**(11)**

```math
\mathbb E_{x_0}N_\varepsilon=L/m+o(\sqrt L).
```
