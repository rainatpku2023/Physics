# 离散对称变换总表：P、T、C、CPT 2026.12.08（DeepSeek）

配套文档：。  
本文把 $`U(G)^{-1}\mathcal O U(G)`$ 的变换集中列成表，其中 $`G=P,T,C,CPT`$，$`\mathcal O`$ 可以是基本场、Clifford 矩阵、导数、费米子双线性型或电磁量。约定与主笔记一致：Srednicki 记号，度规 $`-+++`$。

## 0. 约定

### 0.1 场与矩阵

Dirac 场：

```math
\bar\Psi=\Psi^\dagger iC^0.
```

Clifford 矩阵：

```math
\frac12\{C^\mu,C^\nu\}=\eta^{\mu\nu}.
```

手征矩阵：

```math
C_5 \equiv C^0C^1C^2C^3, \qquad C_5^2=-1, \qquad \{C_5,C^\mu\}=0.
```

洛伦兹转动生成元：

```math
S^{\mu\nu} = -\frac{i}{4}[C^\mu,C^\nu].
```

### 0.2 坐标变换

空间反演：

```math
Px=(t,-\vec x), \qquad P^\mu{}_\nu = \operatorname{diag}(1,-1,-1,-1)^\mu{}_\nu.
```

时间反演：

```math
Tx=(-t,\vec x), \qquad T^\mu{}_\nu = \operatorname{diag}(-1,1,1,1)^\mu{}_\nu.
```

CPT：

```math
x\to -x.
```

### 0.3 线性与反线性

- $`P`$：线性幺正；

- $`C`$：线性幺正；

- $`T`$：反线性反幺正；

- $`CPT`$：反线性反幺正。

因此

```math
P i P^{-1}=i, \qquad C i C^{-1}=i,
```

```math
T i T^{-1}=-i, \qquad (CPT)i(CPT)^{-1}=-i.
```

---

## 第一部分：基本场

## 1. 实标量场

```math
\boxed{ \begin{aligned} P:\quad U(P)^{-1}\phi(x)U(P) &= \eta_P\,\phi(Px),\\ T:\quad U(T)^{-1}\phi(x)U(T) &= \eta_T\,\phi(Tx),\\ C:\quad U(C)^{-1}\phi(x)U(C) &= \eta_C\,\phi(x),\\ CPT:\quad (CPT)^{-1}\phi(x)(CPT) &= \eta_{CPT}\,\phi(-x). \end{aligned} }
```

其中 $`\eta_P,\eta_T,\eta_C=\pm1`$。

## 2. 复标量场

```math
\boxed{ \begin{aligned} P:\quad U(P)^{-1}\phi(x)U(P) &= \eta_P\,\phi(Px),\\ T:\quad U(T)^{-1}\phi(x)U(T) &= \eta_T\,\phi^*(Tx),\\ C:\quad U(C)^{-1}\phi(x)U(C) &= \eta_C\,\phi^\dagger(x),\\ CPT:\quad (CPT)^{-1}\phi(x)(CPT) &= \eta_{CPT}\,\phi^\dagger(-x). \end{aligned} }
```

其中 $`|\eta_P|=|\eta_T|=|\eta_C|=1`$。

**注意**：时间反演是反线性的，所以 $`\phi\to\phi^*`$，不能漏掉复共轭。

## 3. Majorana 场

```math
\boxed{ \begin{aligned} P:\quad U(P)^{-1}\varphi(x)U(P) &= \eta_P\,C^0\varphi(Px),\\ T:\quad U(T)^{-1}\varphi(x)U(T) &= \eta_T\,C^0C_5\varphi(Tx),\\ C:\quad U(C)^{-1}\varphi(x)U(C) &= \eta_C\,\varphi(x). \end{aligned} }
```

其中 $`\eta_P,\eta_T,\eta_C=\pm1`$。

**说明**：单个 Majorana 场的整体 $`\eta_P`$ 没有物理意义，因为 $`\varphi\to-\varphi`$ 是拉氏量的对称变换；只有相对宇称有物理意义。

## 4. Dirac 场

```math
\boxed{ \begin{aligned} P:\quad U(P)^{-1}\Psi(x)U(P) &= \eta_P\,C^0\Psi(Px),\\ T:\quad U(T)^{-1}\Psi(x)U(T) &= \eta_T\,C^0C_5\Psi(Tx),\\ C:\quad U(C)^{-1}\Psi(x)U(C) &= \eta_C\,C\bar\Psi^T(x). \end{aligned} }
```

共轭场：

```math
\boxed{ \begin{aligned} P:\quad U(P)^{-1}\bar\Psi(x)U(P) &= \bar\Psi(Px)(-\eta_P C^0),\\ T:\quad U(T)^{-1}\bar\Psi(x)U(T) &= \bar\Psi(Tx)(-\eta_T C^0C_5),\\ C:\quad U(C)^{-1}\bar\Psi(x)U(C) &= -\eta_C^*\,\Psi^T(x)C^{-1}. \end{aligned} }
```

**说明**：$`\bar\Psi`$ 的 C 变换中的负号来自费米子交换。

**说明**：费米场本身的 CPT 变换依赖具体表示矩阵；物理上更常用的是双线性型，下面直接列出双线性型的 CPT 变换。

## 5. 电磁场

四维势：

```math
\boxed{ \begin{aligned} P:\quad U(P)^{-1}A^\mu(x)U(P) &= P^\mu{}_\nu A^\nu(Px),\\ T:\quad U(T)^{-1}A^\mu(x)U(T) &= -T^\mu{}_\nu A^\nu(Tx),\\ C:\quad U(C)^{-1}A^\mu(x)U(C) &= -A^\mu(x),\\ CPT:\quad (CPT)^{-1}A^\mu(x)(CPT) &= -A^\mu(-x). \end{aligned} }
```

场强张量：

```math
\boxed{ \begin{aligned} P:\quad U(P)^{-1}F^{\mu\nu}(x)U(P) &= P^\mu{}_\rho P^\nu{}_\sigma F^{\rho\sigma}(Px),\\ T:\quad U(T)^{-1}F^{\mu\nu}(x)U(T) &= -T^\mu{}_\rho T^\nu{}_\sigma F^{\rho\sigma}(Tx),\\ C:\quad U(C)^{-1}F^{\mu\nu}(x)U(C) &= -F^{\mu\nu}(x),\\ CPT:\quad (CPT)^{-1}F^{\mu\nu}(x)(CPT) &= +F^{\mu\nu}(-x). \end{aligned} }
```

电场和磁场：

```math
\boxed{ \begin{aligned} P:\quad &\vec E\to-\vec E(Px), \qquad \vec B\to+\vec B(Px),\\ T:\quad &\vec E\to+\vec E(Tx), \qquad \vec B\to-\vec B(Tx),\\ C:\quad &\vec E\to-\vec E(x), \qquad \vec B\to-\vec B(x),\\ CPT:\quad &\vec E\to+\vec E(-x), \qquad \vec B\to+\vec B(-x). \end{aligned} }
```

---

## 第二部分：Clifford 矩阵与导数

## 6. $`C^0,C^i,C_5,i`$

| 对象 | $`P`$ | $`T`$ | $`C`$（Majorana） | $`CPT`$ |
| --- | --- | --- | --- | --- |
| $`C^0`$ | $`+C^0`$ | $`-C^0`$ | $`+C^0`$ | $`-C^0`$ |
| $`C^i`$ | $`-C^i`$ | $`+C^i`$ | $`+C^i`$ | $`-C^i`$ |
| $`C_5`$ | $`-C_5`$ | $`-C_5`$ | $`+C_5`$ | $`+C_5`$ |
| $`i`$ | $`+i`$ | $`-i`$ | $`+i`$ | $`-i`$ |
| $`S^{\mu\nu}`$ | $`P^\mu{}_\rho P^\nu{}_\sigma S^{\rho\sigma}`$ | $`-T^\mu{}_\rho T^\nu{}_\sigma S^{\rho\sigma}`$ | $`-S^{\mu\nu}`$ | $`+S^{\mu\nu}`$ |

**Dirac 场的 C 变换**：表中 C 列是 Majorana 情形。对 Dirac 场，用

```math
C^{-1}C^{\mu T}C=-C^\mu, \qquad C^{-1}C_5^T C=C_5.
```

## 7. 导数与 $`C^\mu\partial_\mu`$

| 对象 | $`P`$ | $`T`$ | $`C`$ | $`CPT`$ |
| --- | --- | --- | --- | --- |
| $`\partial_0`$ | $`+\partial_0`$ | $`-\partial_0`$ | $`+\partial_0`$ | $`-\partial_0`$ |
| $`\partial_i`$ | $`-\partial_i`$ | $`+\partial_i`$ | $`+\partial_i`$ | $`-\partial_i`$ |
| $`C^0\partial_0`$ | $`+`$ | $`+`$ | $`+`$ | $`+`$ |
| $`C^i\partial_i`$ | $`+`$ | $`+`$ | $`+`$ | $`+`$ |
| $`C^\mu\partial_\mu`$ | $`+`$ | $`+`$ | $`+`$ | $`+`$ |

因此

```math
\boxed{ (CPT)^{-1} C^\mu\partial_\mu (CPT) = C^\mu\partial_\mu. }
```

---

## 第三部分：费米子双线性型

## 8. Dirac 双线性型

| 双线性型 | $`P`$ | $`T`$ | $`C`$ | $`CPT`$ |
| --- | --- | --- | --- | --- |
| $`\bar\Psi\Psi`$ | $`+`$ | $`+`$ | $`+`$ | $`+`$ |
| $`\bar\Psi C_5\Psi`$ | $`-`$ | $`-`$ | $`+`$ | $`+`$ |
| $`\bar\Psi iC^\mu\Psi`$ | $`P^\mu{}_\nu`$ | $`-T^\mu{}_\nu`$ | $`-`$ | $`-`$ |
| $`\bar\Psi C^\mu C_5\Psi`$ | $`-P^\mu{}_\nu`$ | $`-T^\mu{}_\nu`$ | $`+`$ | $`-`$ |
| $`\bar\Psi S^{\mu\nu}\Psi`$ | $`P^\mu{}_\rho P^\nu{}_\sigma`$ | $`-T^\mu{}_\rho T^\nu{}_\sigma`$ | $`-`$ | $`+`$ |

## 9. Majorana 双线性型

| 双线性型 | $`P`$ | $`T`$ | $`C`$ | $`CPT`$ |
| --- | --- | --- | --- | --- |
| $`\bar\varphi\varphi`$ | $`+`$ | $`+`$ | $`+`$ | $`+`$ |
| $`\bar\varphi C_5\varphi`$ | $`-`$ | $`-`$ | $`+`$ | $`+`$ |
| $`\bar\varphi C^\mu C_5\varphi`$ | $`-P^\mu{}_\nu`$ | $`-T^\mu{}_\nu`$ | $`+`$ | $`-`$ |

对单个 Majorana 场，矢量和张量是平凡的：

```math
\bar\varphi iC^\mu\varphi = \begin{cases} 2\delta^\mu{}_0\delta(0), & \text{hermitian operators},\\ 0, & \text{Grassmann variables}, \end{cases}
```

```math
\bar\varphi S^{\mu\nu}\varphi=0.
```

## 10. 电磁流

```math
\boxed{ \begin{aligned} P:\quad U(P)^{-1}J^\mu(x)U(P) &= P^\mu{}_\nu J^\nu(Px),\\ T:\quad U(T)^{-1}J^\mu(x)U(T) &= -T^\mu{}_\nu J^\nu(Tx),\\ C:\quad U(C)^{-1}J^\mu(x)U(C) &= -J^\mu(x),\\ CPT:\quad (CPT)^{-1}J^\mu(x)(CPT) &= -J^\mu(-x). \end{aligned} }
```

分量形式：

```math
\boxed{ \begin{aligned} P:\quad &J^0\to J^0(Px), \qquad J^i\to -J^i(Px),\\ T:\quad &J^0\to J^0(Tx), \qquad J^i\to -J^i(Tx),\\ C:\quad &J^0\to -J^0(x), \qquad J^i\to -J^i(x),\\ CPT:\quad &J^0\to -J^0(-x), \qquad J^i\to -J^i(-x). \end{aligned} }
```

**检查**：CPT 对 $`J^0`$ 和 $`J^i`$ 的符号看起来不同，是因为 $`J^\mu\to-J^\mu(-x)`$ 与 $`P,T,C`$ 的指标矩阵共同作用。

---

## 第四部分：组合规则

## 11. 怎么用这些表

### 11.1 基本场

先从表中查到 $`\Psi,\bar\Psi,\phi,A^\mu`$ 的变换，再代入。

### 11.2 双线性型

对 $`\bar\Psi\Gamma\Psi`$：

1. 查 $`\bar\Psi`$ 和 $`\Psi`$ 的变换；

2. 把 $`\Gamma`$ 的变换也乘进去；

3. 用 $`C^\mu`$ 的交换关系化简。

### 11.3 导数

导数只通过坐标变换作用：

```math
P:\ \partial_0\to\partial_0,\quad \partial_i\to-\partial_i,
```

```math
T:\ \partial_0\to-\partial_0,\quad \partial_i\to\partial_i,
```

```math
CPT:\ \partial_\mu\to-\partial_\mu.
```

### 11.4 电磁场

$`A^\mu`$ 和 $`F^{\mu\nu}`$ 的变换已经包含指标矩阵，直接查表即可。

---

## 第五部分：一致性检查

## 12. 两次变换

对标量场：

```math
P^2=1, \qquad T^2=1, \qquad C^2=1.
```

对费米子：

```math
P^2=(-1)^F, \qquad T^2=(-1)^F, \qquad C^2=1.
```

因此费米子在两次 $`P`$ 或两次 $`T`$ 后会多一个负号。

## 13. CPT 的不变性

对标量：

```math
(CPT)^{-1}\phi(x)(CPT)=\phi^\dagger(-x).
```

对矢量：

```math
(CPT)^{-1}A^\mu(x)(CPT)=-A^\mu(-x).
```

对场强：

```math
(CPT)^{-1}F^{\mu\nu}(x)(CPT)=+F^{\mu\nu}(-x).
```

对费米子双线性型：

```math
(CPT)^{-1}\bar\Psi\Psi(CPT)=+\bar\Psi\Psi(-x),
```

```math
(CPT)^{-1}\bar\Psi iC^\mu\Psi(CPT) = -\bar\Psi iC^\mu\Psi(-x).
```

这些结果与“带 $`n`$ 个矢量指标的算符给 $`(-1)^n`$”的规则一致。

## 14. QED 的检查

QED 拉氏量：

```math
\mathcal L = -\bar\Psi(C^\mu D_\mu+m)\Psi - \frac14F_{\mu\nu}F^{\mu\nu}.
```

- $`P`$：不变；

- $`T`$：不变；

- $`C`$：不变；

- $`CPT`$：不变。

---

## 第六部分：速查表

## 15. 场

| 场 | $`P`$ | $`T`$ | $`C`$ |
| --- | --- | --- | --- |
| 实标量 $`\phi`$ | $`\eta_P\phi(Px)`$ | $`\eta_T\phi(Tx)`$ | $`\eta_C\phi(x)`$ |
| 复标量 $`\phi`$ | $`\eta_P\phi(Px)`$ | $`\eta_T\phi^*(Tx)`$ | $`\eta_C\phi^\dagger(x)`$ |
| Majorana $`\varphi`$ | $`\eta_P C^0\varphi(Px)`$ | $`\eta_T C^0C_5\varphi(Tx)`$ | $`\eta_C\varphi(x)`$ |
| Dirac $`\Psi`$ | $`\eta_P C^0\Psi(Px)`$ | $`\eta_T C^0C_5\Psi(Tx)`$ | $`\eta_C C\bar\Psi^T(x)`$ |
| Dirac $`\bar\Psi`$ | $`\bar\Psi(Px)(-\eta_P C^0)`$ | $`\bar\Psi(Tx)(-\eta_T C^0C_5)`$ | $`-\eta_C^*\Psi^T(x)C^{-1}`$ |
| $`A^\mu`$ | $`P^\mu{}_\nu A^\nu(Px)`$ | $`-T^\mu{}_\nu A^\nu(Tx)`$ | $`-A^\mu(x)`$ |
| $`F^{\mu\nu}`$ | $`P^\mu{}_\rho P^\nu{}_\sigma F^{\rho\sigma}(Px)`$ | $`-T^\mu{}_\rho T^\nu{}_\sigma F^{\rho\sigma}(Tx)`$ | $`-F^{\mu\nu}(x)`$ |

## 16. 矩阵与导数

| 对象 | $`P`$ | $`T`$ | $`C`$ | $`CPT`$ |
| --- | --- | --- | --- | --- |
| $`C^0`$ | $`+`$ | $`-`$ | $`+`$ | $`-`$ |
| $`C^i`$ | $`-`$ | $`+`$ | $`+`$ | $`-`$ |
| $`C_5`$ | $`+`$ | $`-`$ | $`+`$ | $`-`$ |
| $`i`$ | $`+`$ | $`-`$ | $`+`$ | $`-`$ |
| $`\partial_0`$ | $`+`$ | $`-`$ | $`+`$ | $`-`$ |
| $`\partial_i`$ | $`-`$ | $`+`$ | $`+`$ | $`-`$ |
| $`C^\mu\partial_\mu`$ | $`+`$ | $`+`$ | $`+`$ | $`+`$ |

**注意**：表中 $`C_5`$ 行是矩阵相似变换。赝标量双线性型 $`\bar\Psi C_5\Psi`$ 的符号不同：在 $`P,T`$ 下都是负号，见第 17 节。

## 17. 双线性型

| 双线性型 | $`P`$ | $`T`$ | $`C`$ | $`CPT`$ |
| --- | --- | --- | --- | --- |
| $`\bar\Psi\Psi`$ | $`+`$ | $`+`$ | $`+`$ | $`+`$ |
| $`\bar\Psi C_5\Psi`$ | $`-`$ | $`-`$ | $`+`$ | $`+`$ |
| $`\bar\Psi iC^\mu\Psi`$ | $`P^\mu{}_\nu`$ | $`-T^\mu{}_\nu`$ | $`-`$ | $`-`$ |
| $`\bar\Psi C^\mu C_5\Psi`$ | $`-P^\mu{}_\nu`$ | $`-T^\mu{}_\nu`$ | $`+`$ | $`-`$ |
| $`\bar\Psi S^{\mu\nu}\Psi`$ | $`P^\mu{}_\rho P^\nu{}_\sigma`$ | $`-T^\mu{}_\rho T^\nu{}_\sigma`$ | $`-`$ | $`+`$ |

---

## 参考

- 檀时钠：《QFT 笔记》第 85–97 页。

- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007, Ch. 60–61.
