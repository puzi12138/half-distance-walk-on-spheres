# 五维半距离球面游走步数的均值和方差

[English](wos-d5-moments.md) · **简体中文** · [总览](../README.zh-CN.md)

**定理。** 设 $`D\subset\mathbb R^5`$ 为有界连通 $`C^1`$ 区域，$`X_0=x_0`$ 为任意固定内部点，$`\delta_i=\mathrm{dist}(X_i,\partial D)`$。每步沿独立均匀球面方向 $`U_{i+1}`$ 前进 $`\delta_i/2`$。令 $`N_\varepsilon=\inf\{i:\delta_i\le\varepsilon\}`$、$`L=\log(\delta_0/\varepsilon)`$。若 $`m,s^2`$ 分别为 $`-\log(1+U_{1,5}/2)`$ 的均值和方差，则
```math
\mathbb E_{x_0}N_\varepsilon=L/m+o(\sqrt L),\qquad
\mathrm{Var}_{x_0} N_\varepsilon=(s^2/m^3)L+o(L).
```

对所有起点固定同一套可测的平面指派规则。浅层取分类稿第 4 节在状态 $`X_i`$ 指派的平面法向 $`\nu(X_i)`$，深处取固定单位向量。记 $`Y_{i+1}=-\log(1+\nu(X_i)\cdot U_{i+1}/2)`$、$`e_i=\log(\delta_i/\delta_{i+1})-Y_{i+1}`$、$`A_n=\sum_{i\lt n}|e_i|`$。两个距离比均在 $`[1/2,3/2]`$，故 $`|e_i|\le\log 3`$。下文先证 $`\sup_x\mathbb E_x A_n\le C\sqrt n`$，然后用已证的固定起点分布估计加强为二阶矩小量。[分类证明，第 2–5 节](wos-classification.zh-CN.md)

## 两个端点的占据与换极点的尺度

固定边长 $`h`$ 的指派单元 $`Q`$，记 $`\Delta_Q`$ 为半径 $`C_0h`$ 的边界帽。从任意内部点 $`x`$ 出发，对 $`i\ge4`$，把四步补件的 (A) 或 (B) 用 (C) 求和，得分配至 $`Q`$ 的步的任一端点占据测度受 $`Ch^{-5}\omega^x(\Delta_Q)\,dy`$ 支配。常数对 $`x`$ 一致，因为从前驱集合首次进入点落入帽的概率至少为一半，此后对其深度带的期望访问数一致有界，四步核常数亦与极点无关。第二端点仍保留起步状态分配至 $`Q`$ 的事件。两端在同一平面取坐标，对长度为 $`O(h)`$ 的法向区间积分，得到相对于水平坐标 $`z`$ 的密度界 $`Ch^{-4}\omega^x(\Delta_Q)`$。前四步给 $`A_n`$ 的贡献至多为 $`4\log 3`$。[四步占据证明，式 (A)–(C)](wos-fourstep.zh-CN.md)

固定内部参考点 $`x_*`$。对半径充分小且 $`r\le\min(\delta(x),\delta(x_*))`$ 的边界帽 $`\Delta`$，有界连通 Lipschitz 区域是一致域，两个极点到帽中边界的距离均至少为 $`r`$。换极点定理给出两极点调和测度在 $`\Delta`$ 上归一化后的双边比较，适用于帽中一切 Borel 集。取密度后，用固定极点的反向 Hölder 不等式及 $`\sigma(\Delta)\asymp r^4`$，得到
```math
\|k_x\|_{L^2(\Delta,d\sigma)}\le Cr^{-2}\omega^x(\Delta),
\qquad k_x=d\omega^x/d\sigma .
```
常数对 $`r,x`$ 一致。[Mourgoglou–Tolsa，定理 1.3](https://arxiv.org/pdf/1509.08386) · [Dahlberg，Estimates of harmonic measure](https://doi.org/10.1007/BF00280445)

令 $`r_*`$ 小于图的统一缓冲尺度、浅层指派的深度阈值及参考极点反向 Hölder 估计的尺度。令 $`H`$ 大于下文所有根帽扩大常数，$`b`$ 为不超过 $`\min(\delta(x),\delta(x_*),r_*)/H`$ 的最大二进边长。无图步以及指派到 $`h\gt b`$ 的步的起步深度均至少为 $`b`$。由分类稿 (2.2)，其期望步数至多为 $`C(\delta(x)/b)^a\sum_i q_0^i`$。其中 $`\delta(x)/b\le 2H\max(1,\mathrm{diam}(D)/\min(\delta(x_*),r_*))`$。因而较深各带合计对期望绝对误差贡献 $`O(1)`$，对所有起点一致。

## 从图上的能量估计到起点一致界

沿用分类稿第 4 节的记号。边界维数 $`p=4`$，$`h=2^{-j}`$，$`H_Q`$ 为覆盖仿射水平投影的固定倍数扩大立方体。以 $`F_Q`$ 表示第 4.4 节近场各尺度上界的和，以 $`B_{j,Q}`$ 表示第 4.1 节粗尺度项，以 $`\eta_Q^{\rm far}`$ 表示保留同一二次惩罚的远场包络。取 $`t_K=C_12^{-K}`$，按分类稿选 $`C_1`$。设
```math
c_Q=B_{j,Q}^2+h^{-4}\int_{H_Q} F_Q^2\,dz,\qquad
c_{Q,K}=t_K^2 h^{-4}|\{z\in H_Q:\eta_Q^{\rm far}(z)\gt t_K\}|.
```
计算包络时只计入距原单元 $`O(h)`$ 的细立方体。两族系数均满足 $`\sum_{Q\subset I}|Q|c\le C|I|`$，且常数对 $`K`$ 一致。具体地，把近场第 $`k`$ 项平方积分，对所有 $`Q\subset I`$ 按固定粗尺度求和，系数为 $`C2^{-2k}`$ 乘对应局部细尺度能量。用权重 $`2^{-k}`$ 作 Cauchy–Schwarz 后仍有可和的几何衰减。对远场，四维影响球体积界逐个 $`Q`$ 给出
```math
|Q|c_{Q,K}\le C\sum_{k=0}^K 2^{-(2-2\theta)(K-k)}
\sum_{\substack{\ell(P)=2^{-k}h\\P\cap CQ\ne\varnothing}}|P| b_{j+k,P}^2,
\qquad 0\lt \theta\lt 1.
```
固定 $`k`$ 时每个 $`P`$ 只涉及有界多个 $`Q`$。在 $`I`$ 的充分大固定倍数扩大区将 $`f-f(c_I)`$ 截断，截断函数在各项及其卷积所需范围恒为一。局部化函数的梯度平方积分至多为 $`C|I|`$，减常数不影响细节系数及 Hessian。用 (4.3) 对全部细尺度求和，再对几何权重求和，即得上述两族的 Carleson 界。粗尺度项直接使用同一个局部化的 (4.3)。

按边长 $`b`$ 的网格根 $`R`$ 对 $`h\le b`$ 的 $`Q`$ 分组。在每个根内，将每个系数复制给同一尺度有界多个邻格，以覆盖 $`\Delta_Q`$ 的水平投影。对任一测试立方体 $`I`$，转入其子格的原 $`Q`$ 边长至多为 $`\ell(I)`$，落在 $`I`$ 同尺度的有限个邻格内，复制重数有界。因此转移后的系数仍满足相同形式的 Carleson 界。记这些系数乘以各自格的指标函数再求和为 $`V_R`$。其支集由有限个边长 $`b`$ 的根覆盖。对有限部分和展开平方，只有嵌套格相交；先对内格用 Carleson 界，再对外格用同一界，得 $`\|V_R\|_2\le C b^2`$，由单调收敛推至全和。

在活跃根中心上方的真实图点作半径 $`C b`$ 的帽 $`\widetilde\Delta_R`$，覆盖根中所有 $`\Delta_Q`$ 及所用投影的图面。图的缓冲和 $`b`$ 的选取保证这仍在换极点估计的尺度内。图的面积元与水平测度可比，故对任一上述系数族 $`c`$，
```math
\sum_{Q\subset R}c\,\omega^x(\Delta_Q)
\le C\|V_R\|_2\|k_x\|_{L^2(\widetilde\Delta_R,d\sigma)}
\le C\omega^x(\widetilde\Delta_R).
```
在同一图内根帽中心的投影有间距 $`b`$，帽的重叠数一致有界。对根及有限个图求和，得到与 $`x`$ 无关的常数界。

将该界与两端各自的水平占据估计结合，得到近场及粗尺度项的期望平方和为 $`O(1)`$。截至 $`n`$ 步，其期望绝对和由 Cauchy–Schwarz 控制为 $`O(\sqrt n)`$。每个端点的远场超过 $`t_K`$ 的期望次数至多为 $`C t_K^{-2}`$，且截至 $`n`$ 步次数至多为 $`n`$。以二进阈值分层积分，在 $`t_K\asymp n^{-1/2}`$ 处分割，得期望绝对和至多为 $`C\sum_K t_K\min(n,t_K^{-2})\le C'\sqrt n`$。结合首四步、较深带和 (4.2)，即得 $`\sup_x\mathbb E_x A_n\le C\sqrt n`$。

## 固定起点的二阶矩与首次到达

令 $`a_i=|e_i|`$。$`a_i`$ 在 $`\mathcal F_{i+1}`$ 可测，此后的误差服从从 $`X_{i+1}`$ 重新起步的同一规则。展开 $`A_n^2`$，对交叉项先在 $`\mathcal F_{i+1}`$ 取条件期望，对对角项用 $`a_i^2\le(\log 3)a_i`$，得到
```math
\mathbb E_x A_n^2\le (\log 3+2\sup_z\mathbb E_z A_n)\mathbb E_x A_n .
```
首次代入一致的一阶界得到 $`\sup_x\mathbb E_x A_n^2\le Cn`$。因此 $`A_n/\sqrt n`$ 一致可积。由分类稿 (4.6)，固定 $`x_0`$ 时该量依概率趋零，故 $`\mathbb E_{x_0}A_n=o(\sqrt n)`$。再次应用上式即得 $`\mathbb E_{x_0}A_n^2=o(n)`$。

取充分大的固定 $`B`$ 及 $`n=\lceil BL\rceil`$。由 (2.2)，$`\mathbb P_{x_0}(N_\varepsilon\gt j)\le Ce^{aL}q_0^j`$。将 $`n^2\mathbb P(N_\varepsilon\gt n)`$ 与 $`\sum_{j\ge n}(2j+1)\mathbb P(N_\varepsilon\gt j)`$ 相加，得 $`\mathbb E[N_\varepsilon^2 1_{\{N_\varepsilon\gt n\}}]=o(L)`$。写 $`N=N_\varepsilon`$；在 $`N\le n`$ 上停时误差的绝对值至多为 $`A_n`$，其余情形至多为 $`N\log 3`$。于是 $`\|\sum_{i\lt N} e_i\|_2=o(\sqrt L)`$。过冲 $`O=\log(\delta_0/\delta_N)-L`$ 属于 $`[0,\log 2]`$，并有
```math
mN-L=O-\sum_{i\lt N}e_i-M_N,\qquad M_j=\sum_{i=1}^j(Y_i-m).
```
旋转不变性给出每一步的条件中心矩为零、条件方差为 $`s^2`$。因 $`\mathbb E N\lt \infty`$，停鞅在 $`L^2`$ 收敛，故 $`\mathbb E M_N=0`$、$`\mathbb E M_N^2=s^2\mathbb E N`$。先取期望得所述均值，再取方差，交叉项由 Cauchy–Schwarz 为 $`o(L)`$，即得所述实际方差。
