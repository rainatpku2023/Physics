# Majorana 双线性型的 P、T、C 推导 2026.12.08（Deepseek）

## Majorana 双线性型的 P、T、C 推导

配套文档：。 本文按檀时钠讲义的定义 $`C_5=C^0C^1C^2C^3`$ 重写。约定与主笔记一致：Srednicki 记号，度规 $`-+++`$。

## 0. 约定

Majorana 场：

```math
\bar\varphi=\varphi^T iC^0.
```

Clifford 矩阵：

```math
\frac12\{C^\mu,C^\nu\}=\eta^{\mu\nu}, \qquad (C^0)^2=-1, \qquad (C^0)^T=-C^0.
```

手征矩阵：

```math
\boxed{ C_5 \equiv C^0C^1C^2C^3. }
```

它满足

```math
\boxed{ C_5^2=-1, \qquad \{C_5,C^\mu\}=0. }
```

张量：

```math
S^{\mu\nu} = -\frac{i}{4}[C^\mu,C^\nu].
```

## 0.1 $`U`$ 与 c-number 的区别

$`U(G)`$ 是 Hilbert 空间上的算符。c-number 和 c-number 矩阵不带 Hilbert 空间指标，所以：

- $`G=P,C`$ 线性：

```math
U(G)^{-1}c\,U(G)=c, \qquad U(G)^{-1}\Gamma U(G)=\Gamma.
```

- $`G=T`$ 反线性：

```math
U(T)^{-1}c\,U(T)=c^*, \qquad U(T)^{-1}\Gamma U(T)=\Gamma^*.
```

场算符不是 c-number，它的变换

```math
U(G)^{-1}\varphi(x)U(G)
```

是具体的场变换，由 $`P,T,C`$ 的规则给出。

---

## 第一部分：空间反演 P

## 1. 场的变换

```math
\boxed{ U(P)^{-1}\varphi(x)U(P) = \sigma_P C^0\varphi(Px), \qquad \sigma_P=\pm1. }
```

共轭场：

```math
\boxed{ U(P)^{-1}\bar\varphi(x)U(P) = -\sigma_P\bar\varphi(Px)C^0. }
```

负号来自转置 $`C^0`$：

```math
(C^0)^T=-C^0.
```

## 2. 双线性型的一般形式

记

```math
B_\Gamma = \bar\varphi\Gamma\varphi.
```

在 $`P`$ 下：

```math
\begin{aligned} U(P)^{-1}B_\Gamma(x)U(P) &= \bar\varphi(Px)(-\sigma_P C^0) \Gamma (\sigma_P C^0\varphi(Px))\\ &= -\bar\varphi(Px) C^0\Gamma C^0 \varphi(Px). \end{aligned}
```

下面逐项计算。

## 3. 标量

$`\Gamma=1`$：

```math
C^0\,1\,C^0=(C^0)^2=-1.
```

因此

```math
\boxed{ \bar\varphi\varphi \to +\bar\varphi\varphi. }
```

## 4. 赝标量

$`\Gamma=C_5`$：

```math
C^0C_5C^0 = -C_5(C^0)^2 = +C_5.
```

因此

```math
\boxed{ \bar\varphi C_5\varphi \to -\bar\varphi C_5\varphi. }
```

## 5. 轴矢量

$`\Gamma=C^\mu C_5`$。

对 $`\mu=0`$：

```math
C^0C^0C_5C^0 = -C_5C^0 = +C^0C_5.
```

对 $`\mu=i`$：

```math
C^0C^iC_5C^0 = +C^iC_5C^0 = -C^iC^0C_5.
```

再乘上前面的负号：

```math
\boxed{ \bar\varphi C^\mu C_5\varphi \to -P^\mu{}_\nu \bar\varphi C^\nu C_5\varphi. }
```

## 6. 矢量和张量

对单个 Majorana 场：

```math
\boxed{ \bar\varphi iC^\mu\varphi = \begin{cases} 2\delta^\mu{}_0\delta(0), & \text{hermitian operators},\\ 0, & \text{real Grassmann variables}, \end{cases} }
```

```math
\boxed{ \bar\varphi S^{\mu\nu}\varphi=0. }
```

所以矢量和张量不是独立的物理双线性型；它们不参与下面的 P/T/C 表。

**说明**：如果体系中有两个或更多 Majorana 场，$`\bar\varphi iC^\mu\varphi'`$ 和 $`\bar\varphi S^{\mu\nu}\varphi'`$ 才可能是非零的。

## 7. P 的汇总

| 双线性型 | $`P`$ |
| --- | --- |
| $`\bar\varphi\varphi`$ | $`+`$ |
| $`\bar\varphi C_5\varphi`$ | $`-`$ |
| $`\bar\varphi C^\mu C_5\varphi`$ | $`-P^\mu{}_\nu`$ |

---

## 第二部分：时间反演 T

## 8. 场的变换

```math
\boxed{ U(T)^{-1}\varphi(x)U(T) = \sigma_T C^0C_5\varphi(Tx), \qquad \sigma_T=\pm1. }
```

共轭场：

```math
\boxed{ U(T)^{-1}\bar\varphi(x)U(T) = -\sigma_T\bar\varphi(Tx)C^0C_5. }
```

## 9. 双线性型的一般形式

在 $`T`$ 下：

```math
\begin{aligned} U(T)^{-1}B_\Gamma(x)U(T) &= \bar\varphi(Tx)(-\sigma_T C^0C_5) \Gamma (\sigma_T C^0C_5\varphi(Tx))\\ &= -\bar\varphi(Tx) C^0C_5\Gamma C^0C_5 \varphi(Tx). \end{aligned}
```

## 10. 标量

$`\Gamma=1`$：

```math
(C^0C_5)^2 = C^0C_5C^0C_5 = -C^0C^0C_5^2 = -(-1)(-1) = -1.
```

因此

```math
\boxed{ \bar\varphi\varphi \to +\bar\varphi\varphi. }
```

## 11. 赝标量

$`\Gamma=C_5`$：

```math
C^0C_5C_5C^0C_5 = C^0C_5^2C^0C_5 = -C^0C^0C_5 = +C_5.
```

再乘以前面的负号：

```math
\boxed{ \bar\varphi C_5\varphi \to -\bar\varphi C_5\varphi. }
```

## 12. 轴矢量

$`\Gamma=C^\mu C_5`$：

```math
C^0C_5C^\mu C_5C^0C_5.
```

利用 $`C_5C^\mu=-C^\mu C_5`$ 和 $`C_5^2=-1`$：

```math
C_5C^\mu C_5 = -C^\mu C_5^2 = +C^\mu.
```

所以

```math
C^0C_5C^\mu C_5C^0C_5 = C^0C^\mu C^0C_5.
```

对 $`\mu=0`$：

```math
C^0C^0C^0C_5 = -C^0C_5.
```

对 $`\mu=i`$：

```math
C^0C^iC^0C_5 = +C^iC_5.
```

再乘以前面的负号：

```math
\boxed{ \bar\varphi C^\mu C_5\varphi \to -T^\mu{}_\nu \bar\varphi C^\nu C_5\varphi. }
```

## 13. T 的汇总

| 双线性型 | $`T`$ |
| --- | --- |
| $`\bar\varphi\varphi`$ | $`+`$ |
| $`\bar\varphi C_5\varphi`$ | $`-`$ |
| $`\bar\varphi C^\mu C_5\varphi`$ | $`-T^\mu{}_\nu`$ |

---

## 第三部分：电荷共轭 C

## 14. 场的变换

Majorana 场是自身反粒子，所以 $`C`$ 只给一个相位：

```math
\boxed{ U(C)^{-1}\varphi(x)U(C) = \sigma_C\varphi(x), \qquad \sigma_C=\pm1. }
```

共轭场：

```math
\boxed{ U(C)^{-1}\bar\varphi(x)U(C) = \sigma_C\bar\varphi(x). }
```

## 15. 双线性型

在 $`C`$ 下：

```math
\begin{aligned} U(C)^{-1}B_\Gamma(x)U(C) &= (\sigma_C\bar\varphi) \Gamma (\sigma_C\varphi)\\ &= \sigma_C^2 \bar\varphi\Gamma\varphi\\ &= B_\Gamma. \end{aligned}
```

所以对三个非平凡双线性型都有

```math
\boxed{ \bar\varphi\Gamma\varphi \to +\bar\varphi\Gamma\varphi. }
```

## 16. C 的汇总

| 双线性型 | $`C`$ |
| --- | --- |
| $`\bar\varphi\varphi`$ | $`+`$ |
| $`\bar\varphi C_5\varphi`$ | $`+`$ |
| $`\bar\varphi C^\mu C_5\varphi`$ | $`+`$ |

---

## 第四部分：总表

## 17. 三个非平凡双线性型

| 双线性型 | $`P`$ | $`T`$ | $`C`$ |
| --- | --- | --- | --- |
| $`\bar\varphi\varphi`$ | $`+`$ | $`+`$ | $`+`$ |
| $`\bar\varphi C_5\varphi`$ | $`-`$ | $`-`$ | $`+`$ |
| $`\bar\varphi C^\mu C_5\varphi`$ | $`-P^\mu{}_\nu`$ | $`-T^\mu{}_\nu`$ | $`+`$ |

## 18. 与 CPT 的一致性

CPT 是 $`C P T`$ 的组合：

- 标量：$`(+)(+)(+)=+`$；

- 赝标量：$`(-)(-)(+)=+`$；

- 轴矢量：$`(-P)(-T)(+)=+PT`$，即

```math
\bar\varphi C^\mu C_5\varphi \to +P^\mu{}_\rho T^\nu{}_\sigma \bar\varphi C^\rho C_5\varphi?
```

更直接地，按檀时钠讲义的结果：

```math
\boxed{ (CPT)^{-1} \bar\varphi\varphi (CPT) = +\bar\varphi\varphi(-x), }
```

```math
\boxed{ (CPT)^{-1} \bar\varphi C_5\varphi (CPT) = +\bar\varphi C_5\varphi(-x), }
```

```math
\boxed{ (CPT)^{-1} \bar\varphi C^\mu C_5\varphi (CPT) = -\bar\varphi C^\mu C_5\varphi(-x). }
```

## 19. 关键点

1. $`C_5=C^0C^1C^2C^3`$，所以 $`C_5^2=-1`$，不是 $`+1`$。

2. $`P`$ 的负号来自 $`\bar\varphi`$ 变换中的 $`-\sigma_P C^0`$。

3. $`T`$ 的负号来自 $`\bar\varphi`$ 变换中的 $`-\sigma_T C^0C_5`$，以及 $`C_5^2=-1`$。

4. 对单个 Majorana 场，只有 $`\bar\varphi\varphi`$、$`\bar\varphi C_5\varphi`$、$`\bar\varphi C^\mu C_5\varphi`$ 三个非平凡双线性型；矢量和张量分别是接触项和零。

5. $`C`$ 只是相位，所以三个非平凡双线性型都是 C-even。

---

## 参考

- 檀时钠：《QFT 笔记》第 85–97 页。

- 合并后的 QFT 讲义，离散对称性部分。

- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007, Ch. 60–61.
