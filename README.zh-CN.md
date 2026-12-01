# 半距离球面游走

[English](README.md) · **简体中文**

从有界区域的内部一点出发，每步沿独立均匀选取的方向前进，步长为当前位置到边界距离的一半。记 $`N_\varepsilon`$ 为首次到达距边界至多 $`\varepsilon`$ 的步数，令 $`L=\log(\delta_0/\varepsilon)`$，其中 $`\delta_0`$ 为起点到边界的距离。

在 $`2\le d\le5`$ 维的每个有界 $`C^1`$ 区域中，归一化步数 $`(N_\varepsilon-L/m)/\sqrt L`$ 收敛于 $`\mathcal N(0,s^2/m^3)`$。该收敛相对于游走的方向序列是混合收敛，因而极限高斯变量与靠岸点独立。这里的 $`m`$ 和 $`s^2`$ 是半空间对数距离增量 $`-\log(1+U_d/2)`$ 的均值和方差，$`U`$ 为均匀球面方向。在 $`d\ge6`$ 维，存在有界 $`C^1`$ 区域，使步数以正概率产生超过高斯尺度的延迟。边界法向满足文中的定量连续条件时，同一高斯极限在每个 $`d\ge2`$ 维成立，这涵盖 $`0\lt \alpha\le1`$ 的 $`C^{1,\alpha}`$ 边界。

在任意五维有界 $`C^1`$ 区域中，对每个固定内部起点，$`\mathbb E N_\varepsilon=L/m+o(\sqrt L)`$，$`\mathrm{Var}N_\varepsilon=(s^2/m^3)L+o(L)`$。[五维矩的证明](proofs/wos-d5-moments.zh-CN.md)

## 证明

- [维数分类与首次到达极限的证明](proofs/wos-classification.zh-CN.md)
- [四步密度与单元占据界](proofs/wos-fourstep.zh-CN.md)
- [高维反例](proofs/wos-c1-counterexample.zh-CN.md)
