# phi-3理论：Wick 转动、Wick 定理与 Feynman 图规则 2026.10.12（Deepseek）

## $`\phi^3`$ 理论：Wick 转动、Wick 定理与 Feynman 图规则

本文整理 $`\phi^3`$ 理论中从 Wick 转动到 Feynman 图计算规则的完整逻辑，重点说明：

1. 路径积分如何化为经典热力系综；

2. 如何从正规序和生成泛函推出 Wick 定理；

3. 分子、分母中真空图如何相消；

4. Feynman 图规则与对称因子；

5. 为什么对称性高会导致同一种 Wick 收缩被重复计算，重复次数正好是对称因子。

---

## 0. 符号与约定

度规取

```math
\eta_{\mu\nu}=\mathrm{diag}(-1,+1,+1,+1).
```

Wick 转动取

```math
t=-i\tau,\qquad x^4_E=\tau.
```

本文主要采用标准稳定质量的 Minkowski 拉格朗日量

```math
\mathcal L = -\frac12\partial_\mu\phi\partial^\mu\phi -\frac12 m^2\phi^2 -\frac{g}{3!}\phi^3 -\gamma\phi .
```

对应欧氏作用为

```math
S_E[\phi] = \int d^4x_E\left[ \frac12(\partial_E\phi)^2 +\frac12 m^2\phi^2 +\frac{g}{3!}\phi^3 +\gamma\phi \right].
```

若严格采用题面中的

```math
\mathcal L = -\frac12\partial_\mu\phi\partial^\mu\phi +\frac12 m^2\phi^2 +\frac{g}{3!}\phi^3 +\gamma\phi ,
```

则只需在下面所有结果中作替换

```math
m^2\to -m^2,\qquad g\to -g,\qquad \gamma\to -\gamma .
```

此时 Minkowski 传播子分母变为

```math
k^2-m^2+i\epsilon,
```

传播子为

```math
\frac{i}{k^2-m^2+i\epsilon}.
```

下文为清晰起见，先按稳定质量项符号讨论；最后给出题面符号的对应关系。

---

## 1. Wick 转动：路径积分化为经典热力系综

Minkowski 路径积分为

```math
Z=\int\mathcal D\phi\,e^{iS_M}, \qquad S_M=\int d^4x_M\,\mathcal L .
```

Wick 转动：

```math
t=-i\tau,\qquad d^4x_M=dt\,d^3x=-i\,d\tau\,d^3x=-i\,d^4x_E.
```

标量场满足

```math
\partial_\mu\phi\partial^\mu\phi = -(\partial_0\phi)^2+(\nabla\phi)^2 = (\partial_4\phi)^2+(\nabla\phi)^2 = (\partial_E\phi)^2.
```

因此

```math
iS_M = i\int d^4x_M\,\mathcal L = i\int \mathcal L\,(-i d^4x_E) = \int d^4x_E\,\mathcal L .
```

于是

```math
Z = \int\mathcal D\phi\,e^{iS_M} = \int\mathcal D\phi\,e^{-S_E[\phi]},
```

其中

```math
S_E[\phi] = \int d^4x_E\left[ \frac12(\partial_E\phi)^2 +\frac12 m^2\phi^2 +\frac{g}{3!}\phi^3 +\gamma\phi \right].
```

这正是经典统计力学的配分函数形式：

```math
Z=\int\mathcal D\phi\,e^{-S_E[\phi]}, \qquad \langle O\rangle = \frac1Z\int\mathcal D\phi\,O\,e^{-S_E[\phi]}.
```

欧氏作用 $`S_E`$ 扮演“能量”的角色，$`\phi(x)`$ 是经典场构型，路径积分是对所有经典构型的热力学平均。

---

## 2. 自由场生成泛函与 Wick 定理

### 2.1 自由作用与生成泛函

自由部分为

```math
S_0[\phi] = \int d^4x\left[ \frac12(\partial\phi)^2+\frac12 m^2\phi^2 \right] = \frac12\int d^4x\, \phi(x)(-\partial^2+m^2)\phi(x).
```

引入外源 $`J(x)`$，定义

```math
Z_0[J] = \int\mathcal D\phi\, \exp\left[ -S_0[\phi]-\int d^4x\,J(x)\phi(x) \right].
```

完成平方后得到

```math
Z_0[J] = Z_0[0]\exp\left[ \frac12\int d^4x\,d^4y\, J(x)\Delta(x-y)J(y) \right].
```

因此

```math
\langle\phi(x_1)\cdots\phi(x_n)\rangle_0 = \frac1{Z_0[0]} \left. \frac{\delta^n Z_0[J]} {\delta J(x_1)\cdots\delta J(x_n)} \right|_{J=0}.
```

### 2.2 Minkowski 传播子

在 Minkowski 空间，自由 Feynman 传播子为

```math
\Delta_F(x-y) = \langle 0|T\phi(x)\phi(y)|0\rangle = \int\frac{d^4k}{(2\pi)^4} \frac{-i}{k^2+m^2-i\epsilon} e^{ik(x-y)}.
```

它满足

```math
(-\partial^2+m^2)\Delta_F(x-y) = -i\delta^{(4)}(x-y),
```

动量空间为

```math
\tilde\Delta_F(k) = \frac{-i}{k^2+m^2-i\epsilon}.
```

若采用题面中的质量项符号 $`+\frac12 m^2\phi^2`$，则等价于作替换 $`m^2\to -m^2`$，得到

```math
\tilde\Delta_F(k) = \frac{i}{k^2-m^2+i\epsilon}.
```

### 2.3 欧氏传播子

Wick 转动后，Minkowski 传播子化为欧氏传播子：

```math
\Delta_E(x-y) = \int\frac{d^4k_E}{(2\pi)^4} \frac{1}{k_E^2+m^2} e^{ik_E(x-y)_E}.
```

动量空间为

```math
\tilde\Delta_E(k_E) = \frac{1}{k_E^2+m^2}.
```

欧氏传播子没有 $`i`$，也没有 $`i\epsilon`$。

### 2.4 由生成泛函得到 Wick 定理

展开 $`Z_0[J]`$ 中的指数：

```math
\exp\left[ \frac12\int J\Delta J \right] = \sum_{n=0}^\infty \frac1{n!} \left( \frac12\int J\Delta J \right)^n.
```

对 $`J`$ 求泛函导数，只有完全配对项存活，于是得到 Wick 定理：

- 奇数个场为 0；

- 偶数个场等于所有完全配对传播子乘积之和：

```math
\langle\phi(x_1)\cdots\phi(x_{2n})\rangle_0 = \sum_{\text{所有完全配对}} \Delta(x_{i_1}-x_{j_1})\cdots \Delta(x_{i_n}-x_{j_n}).
```

例如

```math
\langle\phi(x_1)\phi(x_2)\rangle_0 = \Delta(x_1-x_2),
```

```math
\langle\phi(x_1)\phi(x_2)\phi(x_3)\phi(x_4)\rangle_0 = \Delta(x_1-x_2)\Delta(x_3-x_4) +\Delta(x_1-x_3)\Delta(x_2-x_4) +\Delta(x_1-x_4)\Delta(x_2-x_3).
```

---

## 3. 从正规序推出 Wick 定理

### 3.1 自由场正负频分解

自由标量场展开为

```math
\phi(x) = \int\widetilde{dk}\left( a_k e^{ikx}+a_k^\dagger e^{-ikx} \right), \qquad \widetilde{dk}=\frac{d^3k}{(2\pi)^3 2\omega_k},
```

其中

```math
[a_k,a_{k'}^\dagger] = (2\pi)^3 2\omega_k\,\delta^{(3)}(\mathbf k-\mathbf k').
```

把场分成正频部分和负频部分：

```math
\phi(x)=\phi^+(x)+\phi^-(x),
```

其中

```math
\phi^+(x)=\int\widetilde{dk}\,a_k e^{ikx}
```

只含湮灭算符，

```math
\phi^-(x)=\int\widetilde{dk}\,a_k^\dagger e^{-ikx}
```

只含产生算符。

### 3.2 正规序

正规序 $`:\cdots:`$ 的定义是：把所有的产生算符 $`\phi^-`$ 移到所有湮灭算符 $`\phi^+`$ 的左边。例如

```math
:\phi(x)\phi(y): = \phi^+(x)\phi^+(y) +\phi^+(x)\phi^-(y) +\phi^-(x)\phi^+(y) +\phi^-(x)\phi^-(y).
```

正规序的真空期望值为零：

```math
\langle 0|:O:|0\rangle=0.
```

### 3.3 收缩

两个场的收缩定义为它们的自由 Feynman 传播子：

```math
\Delta_F(x-y) = \langle 0|T\phi(x)\phi(y)|0\rangle.
```

在 Minkowski 空间，

```math
\Delta_F(x-y) = \int\frac{d^4k}{(2\pi)^4} \frac{-i}{k^2+m^2-i\epsilon} e^{ik(x-y)}.
```

收缩是一个 c 数，不是算符。

### 3.4 Wick 定理及证明思路

Wick 定理说：任意多个场的时间序乘积，等于所有可能收缩方式之和，每一项中未收缩的场保持正规序。用 $`\Delta_F(x_i-x_j)`$ 表示收缩，则

```math
\begin{aligned} T(\phi_1\cdots\phi_n) &= :\phi_1\cdots\phi_n: \\ &\quad+ \sum_{\text{单收缩}} \Delta_F(x_i-x_j) :\prod_{k\neq i,j}\phi_k: \\ &\quad+ \sum_{\text{双收缩}} \Delta_F(x_i-x_j)\Delta_F(x_k-x_l) :\prod_{\text{剩余}}\phi: \\ &\quad+\cdots \end{aligned}
```

其中 $`\phi_i\equiv\phi(x_i)`$。对真空期望值，正规序项贡献为零，只剩完全收缩项：

```math
\langle 0|T(\phi_1\cdots\phi_n)|0\rangle = \sum_{\text{完全收缩}} \prod_{\text{配对}} \Delta_F(x_i-x_j).
```

奇数个场时，没有完全收缩，结果为零。

**证明思路**： 把每个场写成 $`\phi=\phi^++\phi^-`$。时间序要求把较早的场放在右边。若两个场的时间顺序需要交换，就会产生对易子。对于自由场，非零对易子只出现在 $`\phi^+`$ 与 $`\phi^-`$ 之间：

```math
[\phi^+(x),\phi^-(y)] = \Delta_F(x-y) \quad (x^0>y^0).
```

把时间序乘积中所有产生算符移到左边时，每交换一对 $`\phi^+`$ 和 $`\phi^-`$，就产生一个收缩项。用归纳法即可得到 Wick 定理。

在路径积分中，Wick 定理表现为高斯积分对 $`J`$ 的泛函导数展开，结论相同。

---

## 4. 相互作用展开：分子与分母

相互作用部分为

```math
S_{\mathrm{int}}[\phi] = \int d^4x\left[ \frac{g}{3!}\phi^3+\gamma\phi \right].
```

配分函数为

```math
Z[0] = \int\mathcal D\phi\, e^{-S_0[\phi]-S_{\mathrm{int}}[\phi]}.
```

关联函数为

```math
\langle O\rangle = \frac1{Z[0]} \int\mathcal D\phi\, O\,e^{-S_0[\phi]-S_{\mathrm{int}}[\phi]}.
```

### 4.1 分子 $`Z[0]`$ 的级数展开

把相互作用指数展开：

```math
e^{-S_{\mathrm{int}}[\phi]} = \sum_{N=0}^{\infty}\frac{(-1)^N}{N!} \left[ \int d^4x\left( \frac{g}{3!}\phi^3(x)+\gamma\phi(x) \right) \right]^N.
```

因此

```math
Z[0] = \sum_{N=0}^{\infty}\frac{(-1)^N}{N!} \int\prod_{i=1}^N d^4x_i\, \left\langle \prod_{i=1}^N \left( \frac{g}{3!}\phi^3(x_i)+\gamma\phi(x_i) \right) \right\rangle_0.
```

利用 Wick 定理，每个完全收缩对应一张真空 Feynman 图：

```math
Z[0] = \sum_{\text{所有真空图 }G} \frac1{S_G}W_G.
```

其中 $`S_G`$ 是图的对称因子，$`W_G`$ 是图的积分权重。

### 4.2 分母的级数展开

分母就是同一个 $`Z[0]`$。在关联函数中，

```math
\langle\phi(x_1)\cdots\phi(x_n)\rangle = \frac1{Z[0]} \int\mathcal D\phi\, \phi(x_1)\cdots\phi(x_n)\, e^{-S_0-S_{\mathrm{int}}}.
```

分子可写为

```math
\left\langle \phi(x_1)\cdots\phi(x_n)\, e^{-S_{\mathrm{int}}} \right\rangle_0.
```

将其级数展开：

```math
\sum_{N=0}^{\infty}\frac{(-1)^N}{N!} \int\prod_{i=1}^N d^4y_i\, \left\langle \phi(x_1)\cdots\phi(x_n) \prod_{i=1}^N \left( \frac{g}{3!}\phi^3(y_i)+\gamma\phi(y_i) \right) \right\rangle_0.
```

分母 $`Z[0]`$ 展开为

```math
\sum_{N=0}^{\infty}\frac{(-1)^N}{N!} \int\prod_{i=1}^N d^4y_i\, \left\langle \prod_{i=1}^N \left( \frac{g}{3!}\phi^3(y_i)+\gamma\phi(y_i) \right) \right\rangle_0.
```

两者都用 Wick 定理展开成 Feynman 图。

### 4.3 分子、分母中不与外点相连的真空图相消

设分子中某张图由两部分组成：

```math
G=G_{\mathrm{ext}}\cup G_{\mathrm{vac}},
```

其中 $`G_{\mathrm{ext}}`$ 与所有外点相连，$`G_{\mathrm{vac}}`$ 是不含任何外点的真空图。由于自由场期望值对不相连部分因子化，

```math
\langle O_{\mathrm{ext}}O_{\mathrm{vac}}\rangle_0 = \langle O_{\mathrm{ext}}\rangle_0 \langle O_{\mathrm{vac}}\rangle_0.
```

积分也因子化：

```math
\int\prod_{i\in \mathrm{ext}} d^4y_i \int\prod_{j\in \mathrm{vac}} d^4y_j = \left(\int\prod_{i\in \mathrm{ext}} d^4y_i\right) \left(\int\prod_{j\in \mathrm{vac}} d^4y_j\right).
```

因此分子中所有图的求和可写成

```math
\text{分子} = \left(\sum_{\text{带外点图}}\right) \times \left(\sum_{\text{真空图}}\right) = \text{带外点图之和}\times Z[0].
```

而分母正是

```math
Z[0]=\sum_{\text{真空图}}.
```

所以

```math
\langle\phi(x_1)\cdots\phi(x_n)\rangle = \frac{\text{带外点图之和}\times Z[0]}{Z[0]} = \text{带外点图之和}.
```

更形式化地，若

```math
Z[J]=Z[0]\exp(E[J]),
```

其中 $`E[J]`$ 是带外源的连通图贡献，则

```math
\frac1{Z[0]} \left. \frac{\delta^n Z[J]} {\delta J(x_1)\cdots\delta J(x_n)} \right|_{J=0} = \left. \frac{\delta^n}{\delta J(x_1)\cdots\delta J(x_n)} \exp(E[J]) \right|_{J=0}.
```

可见所有不与外点相连的真空图整体因子 $`Z[0]`$ 被分母消掉。实际计算时，只需计算连通带外点图，或按指数展开后只保留恰好提供所需外源导数的图。

---

## 5. Feynman 图计算规则

相互作用部分：

```math
S_{\mathrm{int}} = \int d^4x\left[ \frac{g}{3!}\phi^3+\gamma\phi \right].
```

每个 $`\phi^3`$ 顶点给

```math
-\frac{g}{3!}\int d^4x,
```

每个 $`\gamma\phi`$ 顶点给

```math
-\gamma\int d^4x.
```

Wick 收缩把场两两连接，形成 Feynman 图。

### 5.1 坐标空间规则（Minkowski）

- 传播子：内部线

```math
\Delta_F(x-y) = \int\frac{d^4k}{(2\pi)^4} \frac{-i}{k^2+m^2-i\epsilon} e^{ik(x-y)}.
```

若采用题面质量项 $`+\frac12 m^2\phi^2`$，则

```math
\Delta_F(x-y) = \int\frac{d^4k}{(2\pi)^4} \frac{i}{k^2-m^2+i\epsilon} e^{ik(x-y)}.
```

- $`\phi^3`$ 顶点：因子

```math
-g\int d^4x.
```

- $`\gamma\phi`$ 顶点：因子

```math
-\gamma\int d^4x.
```

- 对每个顶点坐标积分。

- 对每条内部线乘传播子。

- 对给定图除以对称因子 $`S_G`$。

### 5.2 动量空间规则（Minkowski）

- 传播子：

```math
\frac{-i}{k^2+m^2-i\epsilon}
```

或采用题面符号时

```math
\frac{i}{k^2-m^2+i\epsilon}.
```

- $`\phi^3`$ 顶点：

```math
-g\,(2\pi)^4\delta^{(4)}\left(\sum_i k_i\right).
```

- $`\gamma\phi`$ 顶点：

```math
-\gamma\,(2\pi)^4\delta^{(4)}\left(\sum_i k_i\right).
```

- 每个独立内动量积分：

```math
\int\frac{d^4k}{(2\pi)^4}.
```

- 外线：若计算截腿振幅，外线不乘传播子；若直接计算关联函数，则每条外线对应一个传播子到外点。

- 对给定图乘

```math
\frac1{S_G}.
```

### 5.3 欧氏空间规则

Wick 转动后，动量空间传播子变为

```math
\frac{1}{k_E^2+m^2}.
```

顶点因子不变，但所有动量都是欧氏动量，积分测度为

```math
\int\frac{d^4k_E}{(2\pi)^4}.
```

欧氏规则常用于统计力学或数值计算。

---

## 6. 对称性因子

### 6.1 定义

设 $`G`$ 是一个给定 Feynman 图。对称因子定义为

```math
S_G=|\mathrm{Aut}(G)|,
```

即保持图的顶点集合、内线集合、外腿标记不变的自同构群的大小。

微扰展开自动给出：

```math
\text{图 }G\text{ 的权重} = \frac1{S_G} \prod_{\phi^3\text{顶点}}(-g)\int d^4x \prod_{\gamma\text{顶点}}(-\gamma)\int d^4x \prod_{\text{内线}}\Delta.
```

动量空间为

```math
\frac1{S_G} \prod_{\phi^3\text{顶点}} \left[-g(2\pi)^4\delta^{(4)}(\sum k)\right] \prod_{\gamma\text{顶点}} \left[-\gamma(2\pi)^4\delta^{(4)}(\sum k)\right] \prod_{\text{内线}}\tilde\Delta(k) \prod_{\text{内动量}}\int\frac{d^4k}{(2\pi)^4}.
```

其中 $`\tilde\Delta(k)`$ 在 Minkowski 空间为

```math
\frac{-i}{k^2+m^2-i\epsilon}
```

或

```math
\frac{i}{k^2-m^2+i\epsilon},
```

在欧氏空间为

```math
\frac{1}{k_E^2+m^2}.
```

### 6.2 内点：有标记但本质上不可区分

相互作用顶点来自

```math
\int d^4x_i\left( \frac{g}{3!}\phi^3(x_i)+\gamma\phi(x_i) \right).
```

展开中顶点标为 $`x_1,x_2,\dots,x_V`$，但每个 $`x_i`$ 都遍历全空间，积分区域完全相同。交换两个同类顶点 $`x_i\leftrightarrow x_j`$ 不产生新的物理图，只对应同一个积分。微扰展开中的 $`1/V!`$ 因子正是用来抵消这种顶点交换的重复计数。最终对给定图只剩下

```math
\frac1{S_G}.
```

### 6.3 外点：可以区分，不可交换

外点 $`x_1,\dots,x_n`$ 是带标记的，交换两个外点会改变关联函数的定义，因此外点可以区分，不可交换。在图形自同构的意义上，外腿是固定端点；自同构必须保持外点标记不变。因此外点不会像内点那样因为积分而自动产生交换因子。

例如，三点树图

```math
\langle\phi(x_1)\phi(x_2)\phi(x_3)\rangle
```

中，一个 $`\phi^3`$ 顶点接三条外腿。三条外腿分别连到 $`x_1,x_2,x_3`$，交换任意两条外腿都会交换外点标记，不是自同构，因此

```math
S=1.
```

于是

```math
\langle\phi(x_1)\phi(x_2)\phi(x_3)\rangle = -g\int d^4x\, \Delta(x-x_1)\Delta(x-x_2)\Delta(x-x_3).
```

动量空间为

```math
-g(2\pi)^4\delta^{(4)}(k_1+k_2+k_3) \prod_{i=1}^3\tilde\Delta(k_i).
```

### 6.4 不相同子图不会额外乘 2

设一张图包含两个子图 $`A`$ 和 $`B`$，并且两个外点分别位于 $`A`$ 和 $`B`$ 中。若 $`A`$ 与 $`B`$ 结构不同，则交换 $`A`$ 与 $`B`$ 会改变图的结构，例如把一个外点从一种连接方式换到另一种连接方式。这样的交换不是图的自同构，因此不会给对称因子乘 2。

即使两个子图结构相似，只要交换它们会交换两个可区分的外点，交换后的图就不再与原图相同，因此也不构成自同构。只有当两个子图完全相同且交换不涉及外点标记时，交换才可能贡献相应的阶乘因子。

例如：

- 三个完全相同的蝌蚪真空块，交换它们给出

```math
3!,
```

每个蝌蚪块自身还有 $`2`$，所以总对称因子为

```math
S=2^3\times 3!.
```

- 若两个子图结构不同，或交换会交换外点，则

```math
S\ \text{中不含这个 }2!.
```

### 6.5 对称因子与重复计数：两顶点三线真空图

考虑 $`\phi^3`$ 理论中的两顶点三线真空图。相互作用项为

```math
S_{\mathrm{int}}\supset \int d^4x\,\frac{g}{3!}\phi^3(x).
```

二阶项为

```math
\frac{1}{2!}\left(\frac{-g}{3!}\right)^2 \int d^4x_1\,d^4x_2\, \langle \phi^3(x_1)\phi^3(x_2)\rangle_0.
```

先用 Wick 定理计算自由场期望值：

```math
\langle \phi^3(x_1)\phi^3(x_2)\rangle_0 = 3!\,\Delta(x_1-x_2)^3 = 6\,\Delta(x_1-x_2)^3.
```

因子 $`3!`$ 来自：把 $`x_1`$ 处的三个场与 $`x_2`$ 处的三个场一一配对，共有 $`3!`$ 种配对方式。因此二阶贡献为

```math
\frac{1}{2!}\frac{(-g)^2}{(3!)^2} \cdot 6\,\Delta^3 = \frac{(-g)^2}{2\cdot 36}\cdot 6\,\Delta^3 = \frac{(-g)^2}{12}\,\Delta^3.
```

所以图权重为

```math
\frac{(-g)^2}{12} \int d^4x_1\,d^4x_2\, \Delta(x_1-x_2)^3.
```

分母中的 $`12`$ 就是这张两顶点三线真空图的对称因子。

现在看对称因子的来源。图有两个 $`\phi^3`$ 顶点，每个顶点有三条腿，三条腿两两相连。图的自同构群包括：

1. **两个顶点交换**：两个顶点结构完全相同，交换它们图不变，贡献 $`2!`$。

2. **每个顶点处的三条腿置换**：每个顶点有三条腿，可以任意置换，贡献 $`3!`$。但两个顶点的置换必须协同进行，以保持连线关系。因此总自同构数为

```math
S_G=2!\times 3!=12.
```

在微扰展开中，Wick 定理给出的 $`6=3!`$ 种收缩方式，加上顶点交换的 $`2!`$ 种方式，总重复计数为

```math
6\times 2=12.
```

这正是对称因子 $`S_G`$。因此，如果不除以 $`S_G`$，同一种图会被多算 $`12`$ 次。换句话说：

对称性越高，图的自同构群越大，微扰展开中同一种 Wick 收缩被重复计数的次数就越多，最终必须除以对称因子 $`S_G`$。

另一个更简单的例子是 $`\phi^3`$ 顶点带一个自环和一条外线。该图自环的两条腿可以交换，对称因子 $`S=2`$。Wick 收缩中，从三条腿中选一条接外线有 $`3`$ 种方式，但展开中的 $`1/3!`$ 因子抵消了腿的标记，最终只剩下因子 $`2`$ 在分母。这也说明：自环交换这种对称性会导致额外的重复计数 $`2`$。

### 6.6 常见例子

1. **两顶点三线真空图** 两个 $`\phi^3`$ 顶点，三条内线互相连接。 顶点交换：$`2!`$；三条线交换：$`3!`$。因此

```math
S=2!\times 3!=12.
```

权重为

```math
\frac{(-g)^2}{12} \int d^4x\,d^4y\, \Delta(x-y)^3.
```

2. **蝌蚪图** 一个 $`\phi^3`$ 顶点，两条线自收缩成环，另一条线接到 $`\gamma`$ 顶点。 顶点处两条成环线可交换，所以

```math
S=2.
```

权重为

```math
\frac{(-g)(-\gamma)}{2} \int d^4x\,d^4y\, \Delta(0)\Delta(x-y).
```

3. **三点树图** 一个 $`\phi^3`$ 顶点接三条外腿。外腿有标记，顶点处三条线不能随意交换，因此

```math
S=1.
```

4. **三个相同蝌蚪块组成的真空图** 每个蝌蚪块自身有 $`S=2`$，三个相同块交换给出 $`3!`$，所以总对称因子为

```math
S=2^3\times 3!.
```

---

## 7. 真空图与指数化

记所有连通真空图的贡献为 $`C_1,C_2,C_3,\dots`$。则所有真空图（可含多个不相连连通块）的生成函数为

```math
Z_{\mathrm{vac}} = \prod_i\sum_{h_i=0}^\infty \frac{C_i^{h_i}}{h_i!} = \exp\left(\sum_i C_i\right) = e^{C_1+C_2+C_3+\cdots}.
```

其中 $`h_i!`$ 正是交换 $`h_i`$ 个相同连通块的对称因子。因此

```math
\log Z_{\mathrm{vac}} = \sum_{\text{连通真空图}}\frac1{S_G}W_G.
```

例如

```math
C_1=\times\times,\qquad C_2=\bigcirc,\qquad C_3=\bigcirc\bigcirc,\dots
```

于是

```math
e^{C_1}e^{C_2}e^{C_3} = e^{C_1+C_2+C_3+\cdots}.
```

---

## 8. 总结

对 $`\phi^3`$ 理论：

1. Wick 转动把 Minkowski 路径积分化为欧氏统计配分函数

```math
Z=\int\mathcal D\phi\,e^{-S_E[\phi]}.
```

2. 自由场传播子：

- Minkowski 空间：

```math
\tilde\Delta_F(k)=\frac{-i}{k^2+m^2-i\epsilon}
```

```text
或采用题面质量项符号时
```

```math
\tilde\Delta_F(k)=\frac{i}{k^2-m^2+i\epsilon}.
```

- 欧氏空间：

```math
\tilde\Delta_E(k_E)=\frac{1}{k_E^2+m^2}.
```

3. 从正规序或生成泛函可推出 Wick 定理：自由场期望值等于所有完全配对传播子乘积之和。

4. 相互作用展开后，每个 $`\phi^3`$ 顶点给 $`-g(2\pi)^4\delta^{(4)}(\sum k)`$，每个 $`\gamma\phi`$ 顶点给 $`-\gamma(2\pi)^4\delta^{(4)}(\sum k)`$。

5. 分子中不与外点相连的真空图与分母 $`Z[0]`$ 整体相消，实际计算只需保留带外点图或连通图。

6. 对称因子

```math
S_G=|\mathrm{Aut}(G)|.
```

内点虽在展开中有标记，但积分后本质上不可区分；外点可以区分，不可交换。不同子图之间的交换若会交换外点，则不构成自同构，不会额外乘 2。

7. 图权重为

```math
\frac1{S_G} \prod_{\phi^3\text{顶点}}(-g)\int d^4x \prod_{\gamma\text{顶点}}(-\gamma)\int d^4x \prod_{\text{内线}}\Delta.
```

动量空间只需把顶点因子换成相应的 $`\delta`$ 函数，内线换成传播子，并对独立内动量积分。

8. 对称性越高，自同构群越大，微扰展开中同一种 Wick 收缩被重复计数的次数越多，因此必须除以更大的对称因子 $`S_G`$。
